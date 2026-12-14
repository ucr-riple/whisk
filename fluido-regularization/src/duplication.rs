//! Node duplication against unbalanced splits, after Yoshida and Yamashita ("Making general
//! dilution graphs robust to unbalanced-split errors on digital microfluidic biochips", IEICE
//! Trans. Fundamentals E106-A(2), 2023).
//!
//! Duplicating a mix C = mix(A, B) (their Fig. 7):
//!   1. keep C = mix(A, B);
//!   2. make C' = mix(A', B') from spare droplets A', B' of the same concentrations as A and B;
//!   3. make C'' = mix(C, C') and give C'' every consumer C had.
//! C'' has C's concentration, but the split errors that made A and B are averaged with the
//! independent ones that made A' and B'. When A' is the other daughter of A's own split, the two
//! errors cancel to first order.
//!
//! A spare droplet is the unused daughter of a mix (one with fewer than two consumers; a final
//! mix with none keeps one daughter as the target). When an input is a dispense, A' can be a
//! fresh dispense of the same fluid if `fresh` is allowed. Each duplication adds two mixes and
//! leaves one spare daughter on C and on C', which later duplications can use.
//!
//! Which mixes to duplicate:
//! - `Priority` follows the paper's Algorithm 1 (standard duplication): rank mixes by the target
//!   error a single split error of 0.01 at that mix causes, then duplicate in that order whenever
//!   spare droplets allow.
//! - `Greedy` duplicates, one at a time, the mix that lowers the targets' summed first-order RMS
//!   error (sum of l2) the most, and stops when none lowers it.

use petgraph::graph::{DiGraph, NodeIndex};

use crate::dot_parser::{build_petgraph, parse_dot, Node};
use crate::split_error::{single_split_errors, split_sensitivities};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DuplicationOrder {
    Priority,
    Greedy,
}

#[derive(Debug, Clone, Copy)]
pub struct DuplicationConfig {
    pub order: DuplicationOrder,
    /// Allow fresh dispenses for inputs that are dispenses.
    pub fresh: bool,
    /// At most this many duplications.
    pub budget: usize,
}

/// What duplication did to a graph.
#[derive(Debug, Clone, PartialEq)]
pub struct Duplication {
    pub dot: String,
    /// Mixes duplicated, in order (node ids of the input graph or of earlier duplicates).
    pub duplicated: Vec<usize>,
    pub added_mixes: usize,
    pub added_reactants: usize,
    pub added_buffers: usize,
}

#[derive(Debug, Clone)]
struct Graph {
    labels: Vec<String>,
    /// In order: a mix's first outgoing edge takes its first daughter.
    edges: Vec<(usize, usize)>,
}

impl Graph {
    fn parse(dot: &str) -> Result<Self, String> {
        let g = build_petgraph(&parse_dot(dot)?);
        Ok(Self {
            labels: g.node_indices().map(|n| g[n].label.clone()).collect(),
            edges: g
                .raw_edges()
                .iter()
                .map(|e| (e.source().index(), e.target().index()))
                .collect(),
        })
    }

    fn petgraph(&self) -> DiGraph<Node, String> {
        let mut g = DiGraph::new();
        for (id, label) in self.labels.iter().enumerate() {
            g.add_node(Node { id, label: label.clone() });
        }
        for &(a, b) in &self.edges {
            g.add_edge(NodeIndex::new(a), NodeIndex::new(b), "()".to_string());
        }
        g
    }

    fn dot(&self) -> String {
        let mut out = String::from("digraph {\n");
        for (id, label) in self.labels.iter().enumerate() {
            out.push_str(&format!("    {id} [ label = \"{label}\"]\n"));
        }
        for &(a, b) in &self.edges {
            out.push_str(&format!("    {a} -> {b} [ label = \"()\"]\n"));
        }
        out.push_str("}\n");
        out
    }

    fn is_mix(&self, n: usize) -> bool {
        self.labels[n] == "mix"
    }

    fn is_dispense(&self, n: usize) -> bool {
        self.labels[n].starts_with("(fluid")
    }

    fn consumers(&self, n: usize) -> usize {
        self.edges.iter().filter(|&&(a, _)| a == n).count()
    }

    fn inputs(&self, n: usize) -> Vec<usize> {
        self.edges.iter().filter(|&&(_, b)| b == n).map(|&(a, _)| a).collect()
    }

    /// Unused daughters of a mix: two minus its consumers, but a final mix keeps one as the
    /// target.
    fn spares(&self, n: usize) -> usize {
        if !self.is_mix(n) {
            return 0;
        }
        match self.consumers(n) {
            0 => 1,
            c => 2usize.saturating_sub(c),
        }
    }

    /// Nominal concentration of every node (balanced splits: every droplet has unit volume).
    fn concentrations(&self) -> Vec<f64> {
        let n = self.labels.len();
        let mut value: Vec<Option<f64>> = vec![None; n];
        let inputs: Vec<Vec<usize>> = (0..n).map(|v| self.inputs(v)).collect();
        fn eval(v: usize, g: &Graph, inputs: &[Vec<usize>], value: &mut [Option<f64>]) -> f64 {
            if let Some(x) = value[v] {
                return x;
            }
            let x = if let Some(rest) = g.labels[v].strip_prefix("(fluid ") {
                rest.split_whitespace().next().unwrap().parse().unwrap()
            } else {
                let ins = &inputs[v];
                ins.iter().map(|&i| eval(i, g, inputs, value)).sum::<f64>() / ins.len() as f64
            };
            value[v] = Some(x);
            x
        }
        (0..n).map(|v| eval(v, self, &inputs, &mut value)).collect()
    }

    fn reaches(&self, from: usize, to: usize) -> bool {
        let mut seen = vec![false; self.labels.len()];
        let mut stack = vec![from];
        while let Some(v) = stack.pop() {
            if v == to {
                return true;
            }
            for &(a, b) in &self.edges {
                if a == v && !seen[b] {
                    seen[b] = true;
                    stack.push(b);
                }
            }
        }
        false
    }

    /// Duplicates mix `c` if spare droplets (or, with `fresh`, fresh dispenses) can stand in for
    /// both its inputs. Returns the graph and the number of fresh reactant and buffer dispenses.
    fn duplicate(&self, c: usize, fresh: bool) -> Option<(Graph, usize, usize)> {
        if !self.is_mix(c) {
            return None;
        }
        let conc = self.concentrations();
        let mut spares: Vec<usize> = (0..self.labels.len()).map(|v| self.spares(v)).collect();
        let mut g = self.clone();
        let mut new_sources = Vec::new();
        let (mut reactants, mut buffers) = (0, 0);
        for x in self.inputs(c) {
            let source = if self.is_dispense(x) {
                if !fresh {
                    return None;
                }
                if conc[x] > 0.0 {
                    reactants += 1;
                } else {
                    buffers += 1;
                }
                g.labels.push(self.labels[x].clone());
                g.labels.len() - 1
            } else if spares[x] > 0 {
                // The other daughter of x's own split: their errors cancel.
                x
            } else {
                (0..self.labels.len())
                    .find(|&w| {
                        w != c
                            && self.is_mix(w)
                            && spares[w] > 0
                            && conc[w] == conc[x]
                            && !self.reaches(c, w)
                    })?
            };
            if source < self.labels.len() && self.is_mix(source) {
                spares[source] -= 1;
            }
            new_sources.push(source);
        }
        let c1 = g.labels.len();
        g.labels.push("mix".to_string());
        let c2 = g.labels.len();
        g.labels.push("mix".to_string());
        for e in g.edges.iter_mut() {
            if e.0 == c {
                e.0 = c2;
            }
        }
        for s in new_sources {
            g.edges.push((s, c1));
        }
        g.edges.push((c, c2));
        g.edges.push((c1, c2));
        Some((g, reactants, buffers))
    }

    fn rms_objective(&self) -> f64 {
        split_sensitivities(&self.petgraph())
            .map(|s| s.iter().map(|&(_, _, l2)| l2).sum())
            .unwrap_or(f64::INFINITY)
    }
}

/// Duplicates mixes of a mixer graph to make its targets less sensitive to unbalanced splits.
pub fn duplicate_for_split_errors(dot: &str, config: DuplicationConfig) -> Result<Duplication, String> {
    let mut g = Graph::parse(dot)?;
    let mut duplicated = Vec::new();
    let (mut reactants, mut buffers) = (0, 0);
    match config.order {
        DuplicationOrder::Priority => {
            let pg = g.petgraph();
            let mut ranked: Vec<(f64, usize)> = Vec::new();
            for m in (0..g.labels.len()).filter(|&m| g.is_mix(m)) {
                let effect: f64 = single_split_errors(&pg, m, 0.01)?.iter().sum();
                if effect > 0.0 {
                    ranked.push((effect, m));
                }
            }
            ranked.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
            for (_, m) in ranked {
                if duplicated.len() >= config.budget {
                    break;
                }
                if let Some((next, r, b)) = g.duplicate(m, config.fresh) {
                    g = next;
                    duplicated.push(m);
                    reactants += r;
                    buffers += b;
                }
            }
        }
        DuplicationOrder::Greedy => {
            let mut current = g.rms_objective();
            while duplicated.len() < config.budget {
                let mut best: Option<(f64, usize, Graph, usize, usize)> = None;
                for m in (0..g.labels.len()).filter(|&m| g.is_mix(m)) {
                    if let Some((next, r, b)) = g.duplicate(m, config.fresh) {
                        let objective = next.rms_objective();
                        if best.as_ref().map_or(true, |best| objective < best.0) {
                            best = Some((objective, m, next, r, b));
                        }
                    }
                }
                match best {
                    Some((objective, m, next, r, b)) if objective < current * (1.0 - 1e-9) => {
                        current = objective;
                        g = next;
                        duplicated.push(m);
                        reactants += r;
                        buffers += b;
                    }
                    _ => break,
                }
            }
        }
    }
    Ok(Duplication {
        dot: g.dot(),
        added_mixes: 2 * duplicated.len(),
        duplicated,
        added_reactants: reactants,
        added_buffers: buffers,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::split_error::split_errors;

    fn graph(dot: &str) -> DiGraph<Node, String> {
        build_petgraph(&parse_dot(dot).unwrap())
    }

    /// Bit scanning for 1/8: mix(mix(mix(R, B), B), B). Duplicating with fresh dispenses keeps
    /// every target concentration, stays a valid 1:1 graph, and lowers the RMS sensitivity.
    #[test]
    fn duplication_keeps_concentration_and_lowers_rms() {
        let dot = r#"digraph {
    0 [ label = "mix"]
    1 [ label = "mix"]
    2 [ label = "mix"]
    3 [ label = "(fluid 1.0 1.0)"]
    4 [ label = "(fluid 0.0 1.0)"]
    5 [ label = "(fluid 0.0 1.0)"]
    6 [ label = "(fluid 0.0 1.0)"]
    3 -> 2 [ label = "()"]
    4 -> 2 [ label = "()"]
    2 -> 1 [ label = "()"]
    5 -> 1 [ label = "()"]
    1 -> 0 [ label = "()"]
    6 -> 0 [ label = "()"]
}"#;
        let config = DuplicationConfig { order: DuplicationOrder::Greedy, fresh: true, budget: 10 };
        let d = duplicate_for_split_errors(dot, config).unwrap();
        assert!(!d.duplicated.is_empty());
        let before = split_errors(&graph(dot), 0.05).unwrap();
        let after = split_errors(&graph(&d.dot), 0.05).unwrap();
        assert_eq!(after.len(), 1);
        assert_eq!(after[0].concentration, before[0].concentration);
        assert!(after[0].l2 < before[0].l2);

        let g = Graph::parse(&d.dot).unwrap();
        for v in 0..g.labels.len() {
            if g.is_mix(v) {
                assert_eq!(g.inputs(v).len(), 2);
                assert!(g.consumers(v) <= 2);
            } else {
                assert_eq!(g.consumers(v), 1);
            }
        }
    }

    /// Without fresh dispenses a bit-scanning chain has spare droplets only from its mixes, whose
    /// concentrations no input needs, so nothing can be duplicated except where an input is a
    /// mix with its own spare daughter.
    #[test]
    fn spare_only_uses_own_daughters() {
        let dot = r#"digraph {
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
        let config = DuplicationConfig { order: DuplicationOrder::Priority, fresh: false, budget: 10 };
        let d = duplicate_for_split_errors(dot, config).unwrap();
        // Mix 0 has a dispense input; mix 1 has two; neither can be duplicated from spares.
        assert!(d.duplicated.is_empty());
    }
}
