//! Regression test: for every reachable target concentration `i / DENOMINATOR`, running the
//! search with reactant fetches free (`reactant_cost = 0`, selects the tree extractor, which
//! minimizes mix count and doesn't care how many reactants it uses) should never come out ahead
//! on reactant count versus running it with mixing free (`mixing_unit_cost = 0`, `reactant_cost`
//! nonzero, selects the DAG-aware extractor, which shares subexpressions to minimize reactant
//! fetches) — and vice versa for mix count. If either "wrong" config beats the "right" one on
//! its own optimized dimension, that's a correctness bug in the cost model, extractor, or
//! regularizer, not noise.
//!
//! Both configurations are run through the full pipeline (`search_mixer_design`), and counts are
//! taken from the *regularized* graph (`MixerDesign::regularized_dot`) — the graph that actually
//! obeys the 1:1 mixing invariant (fluido-regularization) — not the raw extracted expression.
//!
//! Ignored by default: this drives real equality-saturation searches (slow). Run explicitly with:
//!   cargo test -p fluido-core --test mix_reactant_tradeoff -- --ignored --nocapture
//! Override the sweep with env vars:
//!   FLUIDO_SWEEP_DENOMINATOR=256 FLUIDO_SWEEP_TIME_LIMIT=3 cargo test ... -- --ignored --nocapture

use fluido_core::{search_mixer_design, Config, LogConfig, MixerGenerationConfig, MixerGenerator};
use fluido_types::{
    cost::CostConfig,
    fluid::{Concentration, Fluid},
};
use std::collections::HashMap;
use std::sync::OnceLock;

const DEFAULT_DENOMINATOR: u64 = 16;
const DEFAULT_TIME_LIMIT: u64 = 2;
const INPUT_SPACE: [f64; 2] = [0.0, 1.0];

fn denominator() -> u64 {
    std::env::var("FLUIDO_SWEEP_DENOMINATOR")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(DEFAULT_DENOMINATOR)
}

fn time_limit() -> u64 {
    std::env::var("FLUIDO_SWEEP_TIME_LIMIT")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(DEFAULT_TIME_LIMIT)
}

fn count_label(dot: &str, needle: &str) -> usize {
    dot.lines().filter(|l| l.contains(needle)).count()
}

/// Parses a leaf label like `(fluid 0.375 1.0)` and returns its concentration.
fn parse_fluid_label(label: &str) -> f64 {
    let inner = label
        .strip_prefix("(fluid ")
        .and_then(|s| s.strip_suffix(')'))
        .unwrap_or_else(|| panic!("not a fluid leaf label: {label}"));
    inner.split_whitespace().next().unwrap().parse().unwrap()
}

/// Walks a regularized mixer-graph DOT string from its reactant leaves to its single root,
/// combining each `mix` node's two inputs the way MixLang defines `Mix` (a plain 1:1 average,
/// independent of volume — see the README), returning the concentration produced at the root.
fn evaluate_output_concentration(dot: &str) -> f64 {
    let mut labels: HashMap<usize, String> = HashMap::new();
    let mut edges: Vec<(usize, usize)> = Vec::new();

    for line in dot.lines() {
        let line = line.trim();
        if let Some((lhs, rhs)) = line.split_once("->") {
            let from: usize = lhs.trim().parse().expect("edge source id");
            let to: usize = rhs
                .trim()
                .split('[')
                .next()
                .unwrap()
                .trim()
                .parse()
                .expect("edge target id");
            edges.push((from, to));
        } else if let Some((id_part, rest)) = line.split_once('[') {
            if let Ok(id) = id_part.trim().parse::<usize>() {
                let label_start = rest.find('"').expect("quoted label") + 1;
                let label_end = rest[label_start..].find('"').unwrap() + label_start;
                labels.insert(id, rest[label_start..label_end].to_string());
            }
        }
    }

    let mut predecessors: HashMap<usize, Vec<usize>> = HashMap::new();
    let mut has_outgoing: HashMap<usize, bool> = HashMap::new();
    for &(from, to) in &edges {
        predecessors.entry(to).or_default().push(from);
        has_outgoing.insert(from, true);
    }

    let roots: Vec<usize> = labels
        .keys()
        .copied()
        .filter(|id| !has_outgoing.get(id).copied().unwrap_or(false))
        .collect();
    assert_eq!(roots.len(), 1, "expected exactly one root (sink) node, found {roots:?}");

    fn eval(
        node: usize,
        labels: &HashMap<usize, String>,
        predecessors: &HashMap<usize, Vec<usize>>,
        memo: &mut HashMap<usize, f64>,
    ) -> f64 {
        if let Some(&result) = memo.get(&node) {
            return result;
        }
        let label = &labels[&node];
        let result = if label == "mix" {
            let inputs = &predecessors[&node];
            assert_eq!(inputs.len(), 2, "mix node {node} has {} inputs", inputs.len());
            let c1 = eval(inputs[0], labels, predecessors, memo);
            let c2 = eval(inputs[1], labels, predecessors, memo);
            (c1 + c2) / 2.0
        } else {
            parse_fluid_label(label)
        };
        memo.insert(node, result);
        result
    }

    let mut memo = HashMap::new();
    eval(roots[0], &labels, &predecessors, &mut memo)
}

/// Runs the full pipeline for one target/cost combination and returns (mix_count,
/// reactant_count, achieved_concentration) from the regularized graph, or `None` if no valid
/// mixer was found.
fn run(target: f64, cost: CostConfig) -> Option<(usize, usize, f64)> {
    let input_space: Vec<Fluid> = INPUT_SPACE
        .iter()
        .map(|&c| Fluid::new(Concentration::from(c), 1.0.into()))
        .collect();
    let generation = MixerGenerationConfig::new(time_limit(), MixerGenerator::EqualitySaturation);
    let config = Config::new(generation, LogConfig::silent(), cost);

    let design = search_mixer_design(config, Concentration::from(target), &input_space).ok()?;
    let dot = design.regularized_dot();
    let mixes = count_label(dot, "label = \"mix\"");
    // A "reactant" is specifically the pure input droplet (concentration 1.0) — the precious
    // stock solution reactant_cost prices. The 0.0 diluent/buffer is a separate, free fluid and
    // must not be counted here, or this conflates "total dispenses" with "reactant usage".
    let reactants = count_label(dot, "label = \"(fluid 1.0 ");
    let achieved = evaluate_output_concentration(dot);
    Some((mixes, reactants, achieved))
}

#[derive(Debug, Clone)]
struct TargetResult {
    index: u64,
    target: f64,
    mixes_mix_priority: usize,
    reactants_mix_priority: usize,
    concentration_mix_priority: f64,
    mixes_reactant_priority: usize,
    reactants_reactant_priority: usize,
    concentration_reactant_priority: f64,
}

fn worker_count() -> usize {
    std::env::var("FLUIDO_SWEEP_WORKERS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1))
}

fn sweep_results() -> &'static Vec<TargetResult> {
    static RESULTS: OnceLock<Vec<TargetResult>> = OnceLock::new();
    RESULTS.get_or_init(|| {
        let denominator = denominator();
        // Mixing prioritized: reactants are free, so this activates the tree extractor, which
        // minimizes mix count and never shares. Storage cost is zero: `long_edge_benefit`
        // is a re-timing heuristic that has nothing to do with this comparison, so it's
        // switched off outright rather than left to (not) fire depending on lifetimes.
        let mix_priority = CostConfig::new(1.0, 0.0, 0.0);
        // Reactant prioritized: mixing is free, reactant fetches are costly, so this activates
        // the DAG-aware extractor, which shares subexpressions to minimize reactant fetches.
        // Storage cost is zero for the same reason as above.
        let reactant_priority = CostConfig::new(0.0, 1.0, 0.0);

        // Every target is an independent search, so run them across a worker pool instead of
        // one at a time — each search burns the full time budget regardless of outcome, so this
        // is the difference between a sweep taking hours and taking (hours / core count).
        let work_queue: std::sync::Mutex<std::vec::IntoIter<u64>> =
            std::sync::Mutex::new((1..denominator).collect::<Vec<_>>().into_iter());
        let raw_results: std::sync::Mutex<
            Vec<(u64, Option<(usize, usize, f64)>, Option<(usize, usize, f64)>)>,
        > = std::sync::Mutex::new(Vec::new());

        std::thread::scope(|scope| {
            for _ in 0..worker_count() {
                scope.spawn(|| loop {
                    let i = match work_queue.lock().unwrap().next() {
                        Some(i) => i,
                        None => break,
                    };
                    let target = i as f64 / denominator as f64;
                    let a = run(target, mix_priority);
                    let b = run(target, reactant_priority);
                    raw_results.lock().unwrap().push((i, a, b));
                });
            }
        });

        let mut raw = raw_results.into_inner().unwrap();
        raw.sort_by_key(|(i, _, _)| *i);

        let mut results = Vec::new();
        let mut skipped = Vec::new();

        for (i, a, b) in raw {
            let target = i as f64 / denominator as f64;
            match (a, b) {
                (Some((mixes_a, reactants_a, conc_a)), Some((mixes_b, reactants_b, conc_b))) => {
                    results.push(TargetResult {
                        index: i,
                        target,
                        mixes_mix_priority: mixes_a,
                        reactants_mix_priority: reactants_a,
                        concentration_mix_priority: conc_a,
                        mixes_reactant_priority: mixes_b,
                        reactants_reactant_priority: reactants_b,
                        concentration_reactant_priority: conc_b,
                    });
                }
                _ => skipped.push(i),
            }
        }

        if !skipped.is_empty() {
            eprintln!(
                "sweep_results: skipped {}/{} targets (no valid mixer found for at least one config): {skipped:?}",
                skipped.len(),
                denominator - 1
            );
        }

        results
    })
}

#[test]
#[ignore]
fn mix_optimized_never_uses_fewer_reactants_than_reactant_optimized() {
    let violations: Vec<&TargetResult> = sweep_results()
        .iter()
        .filter(|r| r.reactants_mix_priority < r.reactants_reactant_priority)
        .collect();

    assert!(
        violations.is_empty(),
        "mix-optimized used FEWER reactants than reactant-optimized for {} target(s) (denominator {}): {:#?}",
        violations.len(),
        denominator(),
        violations
    );
}

#[test]
#[ignore]
fn reactant_optimized_never_uses_fewer_mixes_than_mix_optimized() {
    let violations: Vec<&TargetResult> = sweep_results()
        .iter()
        .filter(|r| r.mixes_reactant_priority < r.mixes_mix_priority)
        .collect();

    assert!(
        violations.is_empty(),
        "reactant-optimized used FEWER mixes than mix-optimized for {} target(s) (denominator {}): {:#?}",
        violations.len(),
        denominator(),
        violations
    );
}

/// Regardless of which cost config drives the search, the regularized graph it produces must
/// actually evaluate (by walking mixes as 1:1 averages from the reactant leaves) to the target
/// concentration it was searched for. Tolerance is one `LimitedFloat` tick (1/256): the tightest
/// the search can represent, so anything looser is a genuine correctness bug, not quantization.
#[test]
#[ignore]
fn regularized_graphs_evaluate_to_their_target() {
    const TOLERANCE: f64 = fluido_types::number::LimitedFloat::EPSILON;

    let mut violations = Vec::new();
    for r in sweep_results() {
        if (r.concentration_mix_priority - r.target).abs() > TOLERANCE {
            violations.push((r.index, "mix_priority", r.target, r.concentration_mix_priority));
        }
        if (r.concentration_reactant_priority - r.target).abs() > TOLERANCE {
            violations.push((
                r.index,
                "reactant_priority",
                r.target,
                r.concentration_reactant_priority,
            ));
        }
    }

    assert!(
        violations.is_empty(),
        "{} regularized graph(s) evaluated to the wrong concentration (denominator {}): {:#?}",
        violations.len(),
        denominator(),
        violations
    );
}
