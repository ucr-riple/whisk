//! How far unbalanced splits can push a mixer graph's targets off their concentrations.
//!
//! Error model (Poddar et al., "Error-oblivious sample preparation", TCAD 2019): a 1:1 mix
//! combines its two input droplets, of volumes v1 and v2, into volume V = v1 + v2 at the
//! volume-weighted concentration (v1 c1 + v2 c2) / V. Its split is off by a fraction delta, with
//! |delta| <= epsilon: one daughter gets V/2 (1 + delta), the other V/2 (1 - delta). A split never
//! changes a concentration by itself; the wrong volumes change the concentration of every later
//! mix they take part in. Dispenses are exact.
//!
//! For each target this reports the largest error any choice of split errors can cause, and the
//! first-order sensitivity to them.
//!
//! The largest error is found exactly by trying every split at +epsilon or -epsilon. That suffices:
//! with the other splits fixed, a target's concentration is a ratio of two functions linear in
//! one split's delta (every path from a split to the target passes through it once), so it is
//! monotone in that delta and its extremes over the box lie at corners.

use petgraph::graph::{DiGraph, NodeIndex};
use petgraph::visit::EdgeRef;
use std::collections::HashSet;

use crate::dot_parser::Node;

/// Try every sign pattern when a target depends on at most this many splits; past it, search
/// locally and report a lower bound.
const EXACT_SPLIT_LIMIT: usize = 20;

/// Step for the central differences giving the sensitivities. The concentration is a smooth
/// ratio in each delta, so the differences are accurate to far below any reported digit.
const GRADIENT_STEP: f64 = 1e-6;

/// The effect of unbalanced splits on one target.
#[derive(Debug, Clone, PartialEq)]
pub struct SplitError {
    /// The target's concentration when every split is balanced.
    pub concentration: f64,
    /// Mixes whose split can change this target: the mixes it is made from, not counting the mix
    /// that makes it (that split only changes the target's volume) or mixes whose two daughters
    /// go to the same mix (their volumes recombine).
    pub splits: usize,
    /// The largest |concentration error| over every choice of split errors within epsilon.
    pub worst: f64,
    /// Whether `worst` is exact. When false it is a lower bound found by local search.
    pub exact: bool,
    /// Sum over splits of |d concentration / d delta|: worst ~ epsilon * l1 for small epsilon.
    pub l1: f64,
    /// Euclidean norm of the same gradient: for independent zero-mean split errors with standard
    /// deviation sigma, the RMS error ~ sigma * l2.
    pub l2: f64,
}

#[derive(Debug, Clone, Copy)]
enum Kind {
    Dispense { concentration: f64, volume: f64 },
    Mix,
    Output,
}

/// A mixer graph prepared for evaluation under split errors.
struct Network {
    kind: Vec<Kind>,
    /// Every node, inputs before consumers.
    order: Vec<usize>,
    /// Incoming edges of each node.
    inputs: Vec<Vec<usize>>,
    /// Outgoing edges of each node, in edge order: a mix's first daughter (1 + delta) goes along
    /// the first, its second (1 - delta) along the second.
    outputs: Vec<Vec<usize>>,
    /// Source node of each edge.
    source: Vec<usize>,
}

impl Network {
    fn new(graph: &DiGraph<Node, String>) -> Result<Self, String> {
        let n = graph.node_count();
        let mut kind = Vec::with_capacity(n);
        for node in graph.node_indices() {
            kind.push(parse_kind(&graph[node].label)?);
        }
        let mut inputs = vec![Vec::new(); n];
        let mut outputs = vec![Vec::new(); n];
        let mut source = vec![0; graph.edge_count()];
        for edge in graph.edge_references() {
            let id = edge.id().index();
            source[id] = edge.source().index();
            inputs[edge.target().index()].push(id);
            outputs[edge.source().index()].push(id);
        }
        for node in 0..n {
            let (ins, outs) = (inputs[node].len(), outputs[node].len());
            match kind[node] {
                Kind::Mix if ins != 2 || outs > 2 => {
                    return Err(format!("mix {node} has {ins} inputs and {outs} consumers"))
                }
                Kind::Output if ins != 1 || outs != 0 => {
                    return Err(format!("output {node} has {ins} inputs and {outs} consumers"))
                }
                Kind::Dispense { .. } if ins != 0 => {
                    return Err(format!("dispense {node} has {ins} inputs"))
                }
                _ => {}
            }
        }
        let order = petgraph::algo::toposort(graph, None)
            .map_err(|_| "mixer graph has a cycle".to_string())?
            .into_iter()
            .map(NodeIndex::index)
            .collect();
        Ok(Self { kind, order, inputs, outputs, source })
    }

    /// Concentration of every node when mix m's split is off by `delta[m]` (nodes that are not
    /// mixes ignore their entry).
    fn evaluate(&self, delta: &[f64], concentration: &mut [f64], volume: &mut [f64]) {
        for &node in &self.order {
            match self.kind[node] {
                Kind::Dispense { concentration: c, volume: v } => {
                    concentration[node] = c;
                    for &e in &self.outputs[node] {
                        volume[e] = v;
                    }
                }
                Kind::Mix => {
                    let (mut total, mut amount) = (0.0, 0.0);
                    for &e in &self.inputs[node] {
                        total += volume[e];
                        amount += volume[e] * concentration[self.source[e]];
                    }
                    concentration[node] = amount / total;
                    let d = delta[node];
                    for (i, &e) in self.outputs[node].iter().enumerate() {
                        volume[e] = total / 2.0 * if i == 0 { 1.0 + d } else { 1.0 - d };
                    }
                }
                Kind::Output => {
                    concentration[node] = concentration[self.source[self.inputs[node][0]]];
                }
            }
        }
    }

    /// The node whose concentration is the target's: an output's producer, or a final mix.
    fn targets(&self) -> Vec<usize> {
        let outputs: Vec<usize> = (0..self.kind.len())
            .filter(|&n| matches!(self.kind[n], Kind::Output))
            .collect();
        if outputs.is_empty() {
            (0..self.kind.len())
                .filter(|&n| matches!(self.kind[n], Kind::Mix) && self.outputs[n].is_empty())
                .collect()
        } else {
            outputs
        }
    }

    /// Mixes whose split can change `target`'s concentration (see `SplitError::splits`).
    fn splits_of(&self, target: usize) -> Vec<usize> {
        let made_at = match self.kind[target] {
            Kind::Output => self.source[self.inputs[target][0]],
            _ => target,
        };
        let mut seen = HashSet::from([made_at]);
        let mut stack = vec![made_at];
        let mut splits = Vec::new();
        while let Some(node) = stack.pop() {
            for &e in &self.inputs[node] {
                let from = self.source[e];
                if seen.insert(from) {
                    stack.push(from);
                    if matches!(self.kind[from], Kind::Mix) && self.splits_matter(from) {
                        splits.push(from);
                    }
                }
            }
        }
        splits.sort_unstable();
        splits
    }

    /// A split matters unless both daughters go to the same mix, which recombines them.
    fn splits_matter(&self, mix: usize) -> bool {
        match self.outputs[mix].as_slice() {
            [a, b] => self.target_of(*a) != self.target_of(*b),
            _ => true,
        }
    }

    fn target_of(&self, edge: usize) -> Option<usize> {
        (0..self.inputs.len()).find(|&n| self.inputs[n].contains(&edge))
    }
}

fn parse_kind(label: &str) -> Result<Kind, String> {
    if label == "mix" {
        return Ok(Kind::Mix);
    }
    if label.starts_with("output") {
        return Ok(Kind::Output);
    }
    if let Some(rest) = label.strip_prefix("(fluid ") {
        let mut parts = rest.trim_end_matches(')').split_whitespace();
        let mut number = || -> Result<f64, String> {
            parts
                .next()
                .and_then(|p| p.parse().ok())
                .ok_or_else(|| format!("bad fluid label {label}"))
        };
        let concentration = number()?;
        let volume = number()?;
        return Ok(Kind::Dispense { concentration, volume });
    }
    Err(format!("unknown node label {label}"))
}

/// The effect of unbalanced splits, each off by at most `epsilon`, on every target of a mixer
/// graph: its `output` nodes, or when it has none, its final mixes. Targets are listed in node
/// order.
pub fn split_errors(graph: &DiGraph<Node, String>, epsilon: f64) -> Result<Vec<SplitError>, String> {
    let network = Network::new(graph)?;
    let n = network.kind.len();
    let mut delta = vec![0.0; n];
    let mut concentration = vec![0.0; n];
    let mut volume = vec![0.0; graph.edge_count()];
    network.evaluate(&delta, &mut concentration, &mut volume);
    let nominal = concentration.clone();

    let mut results = Vec::new();
    for target in network.targets() {
        let ideal = nominal[target];
        let splits = network.splits_of(target);
        let mut value = |delta: &[f64]| {
            network.evaluate(delta, &mut concentration, &mut volume);
            concentration[target]
        };

        let mut gradient = Vec::with_capacity(splits.len());
        for &m in &splits {
            delta[m] = GRADIENT_STEP;
            let up = value(&delta);
            delta[m] = -GRADIENT_STEP;
            let down = value(&delta);
            delta[m] = 0.0;
            gradient.push((up - down) / (2.0 * GRADIENT_STEP));
        }
        let l1 = gradient.iter().map(|g| g.abs()).sum();
        let l2 = gradient.iter().map(|g| g * g).sum::<f64>().sqrt();

        let exact = splits.len() <= EXACT_SPLIT_LIMIT;
        let worst = if exact {
            let mut worst: f64 = 0.0;
            for mask in 0u64..(1 << splits.len()) {
                for (i, &m) in splits.iter().enumerate() {
                    delta[m] = if mask >> i & 1 == 1 { epsilon } else { -epsilon };
                }
                worst = worst.max((value(&delta) - ideal).abs());
            }
            worst
        } else {
            // From the corner the gradient points to, and its opposite, flip single splits while
            // that increases the error.
            let mut worst: f64 = 0.0;
            for sign in [1.0, -1.0] {
                for (&m, g) in splits.iter().zip(&gradient) {
                    delta[m] = if sign * g >= 0.0 { epsilon } else { -epsilon };
                }
                let mut current = (value(&delta) - ideal).abs();
                loop {
                    let mut improved = false;
                    for &m in &splits {
                        delta[m] = -delta[m];
                        let next = (value(&delta) - ideal).abs();
                        if next > current {
                            current = next;
                            improved = true;
                        } else {
                            delta[m] = -delta[m];
                        }
                    }
                    if !improved {
                        break;
                    }
                }
                worst = worst.max(current);
            }
            worst
        };
        for &m in &splits {
            delta[m] = 0.0;
        }

        results.push(SplitError { concentration: ideal, splits: splits.len(), worst, exact, l1, l2 });
    }
    Ok(results)
}

/// First-order sensitivity of every target (same order as `split_errors`) to the splits it
/// depends on: (nominal concentration, l1, l2) as in `SplitError`, without the worst case.
pub fn split_sensitivities(graph: &DiGraph<Node, String>) -> Result<Vec<(f64, f64, f64)>, String> {
    let network = Network::new(graph)?;
    let n = network.kind.len();
    let mut delta = vec![0.0; n];
    let mut concentration = vec![0.0; n];
    let mut volume = vec![0.0; graph.edge_count()];
    network.evaluate(&delta, &mut concentration, &mut volume);
    let nominal = concentration.clone();
    let mut results = Vec::new();
    for target in network.targets() {
        let (mut l1, mut l2) = (0.0, 0.0);
        for m in network.splits_of(target) {
            delta[m] = GRADIENT_STEP;
            network.evaluate(&delta, &mut concentration, &mut volume);
            let up = concentration[target];
            delta[m] = -GRADIENT_STEP;
            network.evaluate(&delta, &mut concentration, &mut volume);
            let down = concentration[target];
            delta[m] = 0.0;
            let g: f64 = (up - down) / (2.0 * GRADIENT_STEP);
            l1 += g.abs();
            l2 += g * g;
        }
        results.push((nominal[target], l1, l2.sqrt()));
    }
    Ok(results)
}

/// Each target's error (same order as `split_errors`) when only mix `mix`'s split is off by
/// `delta`.
pub fn single_split_errors(
    graph: &DiGraph<Node, String>,
    mix: usize,
    delta: f64,
) -> Result<Vec<f64>, String> {
    let network = Network::new(graph)?;
    let n = network.kind.len();
    let mut deltas = vec![0.0; n];
    let mut concentration = vec![0.0; n];
    let mut volume = vec![0.0; graph.edge_count()];
    network.evaluate(&deltas, &mut concentration, &mut volume);
    let nominal = concentration.clone();
    deltas[mix] = delta;
    network.evaluate(&deltas, &mut concentration, &mut volume);
    Ok(network.targets().iter().map(|&t| (concentration[t] - nominal[t]).abs()).collect())
}

/// Measured split biases (Song et al., SASIMI 2019, as tabulated by Yoshida and Yamashita, IEICE
/// 2023, Table 1): (|delta|, occurrences in 100,000 splits). The 6 splits above 0.05 count as 0.06.
pub const MEASURED_SPLIT_BIAS: [(f64, u32); 7] = [
    (0.00, 49_502),
    (0.01, 32_256),
    (0.02, 13_692),
    (0.03, 3_784),
    (0.04, 682),
    (0.05, 78),
    (0.06, 6),
];

/// The expected effect of random split errors on one target.
#[derive(Debug, Clone, PartialEq)]
pub struct ExpectedSplitError {
    pub concentration: f64,
    /// Mean |concentration error| over the samples.
    pub mean: f64,
    /// Fraction of samples whose error stays under `tolerance`.
    pub within: f64,
}

/// Monte Carlo: every split independently draws |delta| from `bias` (pairs of value and weight)
/// and a random sign. Reports, per target (same order as `split_errors`), the mean absolute
/// error and the fraction of `samples` runs within `tolerance`. Deterministic for a given `seed`.
pub fn expected_split_errors(
    graph: &DiGraph<Node, String>,
    bias: &[(f64, u32)],
    samples: usize,
    tolerance: f64,
    seed: u64,
) -> Result<Vec<ExpectedSplitError>, String> {
    let network = Network::new(graph)?;
    let n = network.kind.len();
    let mut delta = vec![0.0; n];
    let mut concentration = vec![0.0; n];
    let mut volume = vec![0.0; graph.edge_count()];
    network.evaluate(&delta, &mut concentration, &mut volume);
    let nominal = concentration.clone();
    let targets = network.targets();
    let mixes: Vec<usize> = (0..n).filter(|&m| matches!(network.kind[m], Kind::Mix)).collect();
    let total: u64 = bias.iter().map(|&(_, w)| w as u64).sum();

    let mut state = seed;
    let mut next = || {
        // splitmix64
        state = state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    };
    let mut sum = vec![0.0; targets.len()];
    let mut within = vec![0usize; targets.len()];
    for _ in 0..samples {
        for &m in &mixes {
            let r = next();
            let mut pick = (r >> 1) % total;
            let mut value = 0.0;
            for &(v, w) in bias {
                if pick < w as u64 {
                    value = v;
                    break;
                }
                pick -= w as u64;
            }
            delta[m] = if r & 1 == 1 { value } else { -value };
        }
        network.evaluate(&delta, &mut concentration, &mut volume);
        for (i, &t) in targets.iter().enumerate() {
            let e = (concentration[t] - nominal[t]).abs();
            sum[i] += e;
            if e < tolerance {
                within[i] += 1;
            }
        }
    }
    Ok(targets
        .iter()
        .enumerate()
        .map(|(i, &t)| ExpectedSplitError {
            concentration: nominal[t],
            mean: sum[i] / samples as f64,
            within: within[i] as f64 / samples as f64,
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dot_parser::{build_petgraph, parse_dot};

    fn errors(dot: &str, epsilon: f64) -> Vec<SplitError> {
        split_errors(&build_petgraph(&parse_dot(dot).unwrap()), epsilon).unwrap()
    }

    /// mix(R, B): its only split makes the target, so nothing can go wrong.
    #[test]
    fn single_mix_is_exact() {
        let e = errors(
            r#"digraph {
    0 [ label = "mix"]
    1 [ label = "(fluid 1.0 1.0)"]
    2 [ label = "(fluid 0.0 1.0)"]
    1 -> 0 [ label = "()"]
    2 -> 0 [ label = "()"]
}"#,
            0.05,
        );
        assert_eq!(e.len(), 1);
        assert_eq!(e[0].concentration, 0.5);
        assert_eq!((e[0].splits, e[0].worst), (0, 0.0));
    }

    const CHAIN: &str = r#"digraph {
    0 [ label = "mix"]
    1 [ label = "mix"]
    2 [ label = "(fluid 1.0 1.0)"]
    3 [ label = "(fluid 0.0 1.0)"]
    4 [ label = "(fluid 0.0 1.0)"]
    2 -> 1 [ label = "()"]
    3 -> 1 [ label = "()"]
    1 -> 0 [ label = "()"]
    4 -> 0 [ label = "()"]
}"#;

    /// mix(mix(R, B), B) = 1/4. The inner split sends 1 + delta of a unit droplet at 1/2 on, so
    /// the target is (1 + delta) / 2 / (2 + delta): worst at delta = -epsilon.
    #[test]
    fn chain_worst_case_matches_closed_form() {
        let e = errors(CHAIN, 0.05);
        assert_eq!(e[0].concentration, 0.25);
        assert_eq!(e[0].splits, 1);
        let at = |d: f64| (1.0 + d) / 2.0 / (2.0 + d);
        let expected = (at(-0.05) - 0.25).abs().max((at(0.05) - 0.25).abs());
        assert!((e[0].worst - expected).abs() < 1e-12);
        assert!(e[0].exact);
        // d/d delta of (1 + delta) / (2 (2 + delta)) at 0 is 1/8.
        assert!((e[0].l1 - 0.125).abs() < 1e-6);
    }

    /// Explicit outputs: mix(R, B) feeds output 1/2 and mix(., B) feeds output 1/4. The shared
    /// split cannot change 1/2 but does change 1/4.
    #[test]
    fn outputs_are_targets() {
        let e = errors(
            r#"digraph {
    0 [ label = "mix"]
    1 [ label = "mix"]
    2 [ label = "(fluid 1.0 1.0)"]
    3 [ label = "(fluid 0.0 1.0)"]
    4 [ label = "(fluid 0.0 1.0)"]
    5 [ label = "output 0.5"]
    6 [ label = "output 0.25"]
    2 -> 1 [ label = "()"]
    3 -> 1 [ label = "()"]
    1 -> 5 [ label = "()"]
    1 -> 0 [ label = "()"]
    4 -> 0 [ label = "()"]
    0 -> 6 [ label = "()"]
}"#,
            0.05,
        );
        assert_eq!(e.len(), 2);
        assert_eq!((e[0].concentration, e[0].splits, e[0].worst), (0.5, 0, 0.0));
        assert_eq!((e[1].concentration, e[1].splits), (0.25, 1));
        assert!((e[1].worst - errors(CHAIN, 0.05)[0].worst).abs() < 1e-12);
    }

    /// mix(x, x) recombines both daughters of x, so x's split cannot matter.
    #[test]
    fn recombined_split_does_not_count() {
        let e = errors(
            r#"digraph {
    0 [ label = "mix"]
    1 [ label = "mix"]
    2 [ label = "(fluid 1.0 1.0)"]
    3 [ label = "(fluid 0.0 1.0)"]
    2 -> 1 [ label = "()"]
    3 -> 1 [ label = "()"]
    1 -> 0 [ label = "()"]
    1 -> 0 [ label = "()"]
}"#,
            0.05,
        );
        assert_eq!((e[0].concentration, e[0].splits, e[0].worst), (0.5, 0, 0.0));
    }

    /// 37/256 under reactant priority shares droplets between mixes. Sampling the whole box of
    /// split errors on a grid never beats the corners.
    #[test]
    fn corners_bound_the_whole_box() {
        let dot = r#"digraph {
    0 [ label = "mix"]
    1 [ label = "mix"]
    2 [ label = "mix"]
    3 [ label = "mix"]
    4 [ label = "mix"]
    5 [ label = "(fluid 0.0 1.0)"]
    6 [ label = "mix"]
    7 [ label = "(fluid 1.0 1.0)"]
    8 [ label = "mix"]
    9 [ label = "mix"]
    10 [ label = "(fluid 0.0 1.0)"]
    11 [ label = "(fluid 0.0 1.0)"]
    12 [ label = "(fluid 0.0 1.0)"]
    11 -> 4 [ label = "()"]
    7 -> 6 [ label = "()"]
    10 -> 3 [ label = "()"]
    6 -> 4 [ label = "()"]
    4 -> 3 [ label = "()"]
    5 -> 0 [ label = "()"]
    4 -> 9 [ label = "()"]
    3 -> 9 [ label = "()"]
    9 -> 8 [ label = "()"]
    6 -> 8 [ label = "()"]
    3 -> 2 [ label = "()"]
    8 -> 2 [ label = "()"]
    2 -> 1 [ label = "()"]
    8 -> 1 [ label = "()"]
    1 -> 0 [ label = "()"]
    12 -> 6 [ label = "()"]
}"#;
        let graph = build_petgraph(&parse_dot(dot).unwrap());
        let epsilon = 0.07;
        let e = split_errors(&graph, epsilon).unwrap();
        assert_eq!(e.len(), 1);
        assert!((e[0].concentration - 37.0 / 256.0).abs() < 1e-12);
        assert!(e[0].exact);

        let network = Network::new(&graph).unwrap();
        let target = network.targets()[0];
        let splits = network.splits_of(target);
        assert_eq!(splits.len(), e[0].splits);
        let mut delta = vec![0.0; network.kind.len()];
        let mut concentration = vec![0.0; network.kind.len()];
        let mut volume = vec![0.0; graph.edge_count()];
        let steps = [-1.0, -0.5, 0.0, 0.5, 1.0];
        let mut sampled: f64 = 0.0;
        for mut code in 0..steps.len().pow(splits.len() as u32) {
            for &m in &splits {
                delta[m] = steps[code % steps.len()] * epsilon;
                code /= steps.len();
            }
            network.evaluate(&delta, &mut concentration, &mut volume);
            sampled = sampled.max((concentration[target] - 37.0 / 256.0).abs());
        }
        assert!(sampled <= e[0].worst + 1e-15);
        assert!(sampled > 0.0);
    }
}
