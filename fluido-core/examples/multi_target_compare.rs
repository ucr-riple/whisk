//! Compares three ways to make several target concentrations:
//! - separate: each target through the single-target pipeline (its own saturation, extraction
//!   and regularization), one graph per target;
//! - joint: one sub-DAG extracted for all targets together, built into one graph, regularized;
//! - merged: each target's own best design from the same e-graph, built into one graph (shared
//!   only where structurally identical), regularized.
//!
//! Separate graphs run one after another, so their storage is the largest any of them needs
//! (`storage_max`); `storage_sum` is what running them side by side would need. Their final cost
//! uses `storage_max`.
//!
//! Writes one CSV row per (target set, cost setting, approach) to the file given as the first
//! argument. Every joint and merged graph is checked to be a valid 1:1 mixing graph.
//!   cargo run --release -p fluido-core --example multi_target_compare -- out.csv
//! Env: FLUIDO_COMPARE_SETS (random sets, default 20), FLUIDO_COMPARE_TIME_LIMIT (default 3).

use fluido_core::{
    multi_target_candidates, regularized_cost, search_mixer_design, Config, LogConfig,
    MixerGenerationConfig, MixerGenerator,
};
use fluido_types::{
    cost::CostConfig,
    fluid::{Concentration, Fluid},
};
use std::collections::HashMap;
use std::fmt::Write as _;

fn env(key: &str, default: u64) -> u64 {
    std::env::var(key).ok().and_then(|v| v.parse().ok()).unwrap_or(default)
}

fn config(time_limit: u64, cost: CostConfig) -> Config {
    Config::new(
        MixerGenerationConfig::new(time_limit, MixerGenerator::EqualitySaturation),
        LogConfig::silent(),
        cost,
    )
}

/// Checks a regularized multi-target graph: every mix has two inputs and one or two consumers,
/// every dispense exactly one consumer, and there is one output per target receiving a droplet of
/// that target's concentration. Returns the problems found.
fn check(dot: &str, targets: &[f64]) -> Vec<String> {
    let mut labels: HashMap<usize, String> = HashMap::new();
    let mut inputs: HashMap<usize, Vec<usize>> = HashMap::new();
    let mut consumers: HashMap<usize, usize> = HashMap::new();
    for line in dot.lines().map(str::trim) {
        if let Some((from, rest)) = line.split_once(" -> ") {
            let from: usize = from.parse().unwrap();
            let to: usize = rest.split_whitespace().next().unwrap().parse().unwrap();
            inputs.entry(to).or_default().push(from);
            *consumers.entry(from).or_default() += 1;
        } else if let Some((id, rest)) = line.split_once(" [ label = ") {
            let label = rest.trim_end_matches(']').trim_matches('"').to_string();
            labels.insert(id.parse().unwrap(), label);
        }
    }
    fn value(
        n: usize,
        labels: &HashMap<usize, String>,
        inputs: &HashMap<usize, Vec<usize>>,
        memo: &mut HashMap<usize, f64>,
    ) -> f64 {
        if let Some(&v) = memo.get(&n) {
            return v;
        }
        let label = &labels[&n];
        let ins = inputs.get(&n).cloned().unwrap_or_default();
        let v = if let Some(rest) = label.strip_prefix("(fluid ") {
            rest.split_whitespace().next().unwrap().parse().unwrap()
        } else if label == "mix" {
            (value(ins[0], labels, inputs, memo) + value(ins[1], labels, inputs, memo)) / 2.0
        } else {
            value(ins[0], labels, inputs, memo)
        };
        memo.insert(n, v);
        v
    }

    let mut problems = Vec::new();
    let mut memo = HashMap::new();
    let mut outputs = Vec::new();
    for (&n, label) in &labels {
        let ins = inputs.get(&n).map_or(0, Vec::len);
        let outs = consumers.get(&n).copied().unwrap_or(0);
        if label == "mix" {
            if ins != 2 || !(1..=2).contains(&outs) {
                problems.push(format!("mix {n}: {ins} in, {outs} out"));
            }
        } else if label.starts_with("(fluid") {
            if ins != 0 || outs != 1 {
                problems.push(format!("dispense {n}: {ins} in, {outs} out"));
            }
        } else if let Some(c) = label.strip_prefix("output ") {
            let want: f64 = c.parse().unwrap();
            if ins != 1 || outs != 0 {
                problems.push(format!("output {n}: {ins} in, {outs} out"));
            } else if value(n, &labels, &inputs, &mut memo) != want {
                problems.push(format!("output {n} gets {}", value(n, &labels, &inputs, &mut memo)));
            }
            outputs.push(want);
        } else {
            problems.push(format!("unknown node {label}"));
        }
    }
    let mut want = targets.to_vec();
    want.sort_by(f64::total_cmp);
    outputs.sort_by(f64::total_cmp);
    if outputs != want {
        problems.push(format!("outputs {outputs:?}, targets {want:?}"));
    }
    problems
}

fn main() {
    let out = std::env::args().nth(1).expect("usage: multi_target_compare <out.csv>");
    let time_limit = env("FLUIDO_COMPARE_TIME_LIMIT", 3);
    let random_sets = env("FLUIDO_COMPARE_SETS", 20);

    let mut sets: Vec<Vec<u64>> = vec![vec![5, 31], vec![128, 64, 192], vec![1, 255]];
    let mut seed: u64 = 0x9e3779b97f4a7c15;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        1 + (seed >> 33) % 255
    };
    for _ in 0..random_sets {
        let n = 2 + (next() % 2) as usize;
        sets.push((0..n).map(|_| next()).collect());
    }
    let costs = [
        CostConfig::new(1.0, 1.0, 0.0),
        CostConfig::new(1.0, 0.0, 3.0),
        CostConfig::new(0.0, 1.0, 0.0),
        CostConfig::new(1.0, 1.0, 1.0),
    ];
    let input_space = [0.0, 1.0].map(|c| Fluid::new(Concentration::from(c), 1.0.into()));

    let mut csv = String::from(
        "targets,mix_cost,reactant_cost,storage_cost,approach,graph_cost,mixes,reactants,storage,storage_sum,total,valid\n",
    );
    for set in &sets {
        let targets: Vec<f64> = set.iter().map(|&k| k as f64 / 256.0).collect();
        let concentrations: Vec<Concentration> =
            targets.iter().map(|&t| Concentration::from(t)).collect();
        let name = set.iter().map(|k| format!("{k}/256")).collect::<Vec<_>>().join(" ");
        for cost in costs {
            let prefix = format!(
                "{name},{},{},{}",
                cost.mixing_unit_cost, cost.reactant_cost, cost.storage_unit_cost
            );

            // Separate: one pipeline run, one graph per target.
            let (mut graph_cost, mut mixes, mut reactants, mut storage_max, mut storage_sum) =
                (0.0, 0, 0, 0, 0);
            for c in &concentrations {
                let design = search_mixer_design(config(time_limit, cost), c.clone(), &input_space)
                    .expect("separate design");
                let priced = regularized_cost(design.regularized_dot(), &cost).unwrap();
                graph_cost += design.cost();
                mixes += priced.mixes;
                reactants += priced.reactants;
                storage_max = storage_max.max(priced.storage);
                storage_sum += priced.storage;
            }
            let total = mixes as f64 * cost.mixing_unit_cost
                + reactants as f64 * cost.reactant_cost
                + storage_max as f64 * cost.storage_unit_cost;
            writeln!(
                csv,
                "{prefix},separate,{graph_cost},{mixes},{reactants},{storage_max},{storage_sum},{total},"
            )
            .unwrap();

            for design in multi_target_candidates(config(time_limit, cost), &concentrations, &input_space)
                .expect("multi-target design")
            {
                let problems = check(&design.regularized_dot, &targets);
                if !problems.is_empty() {
                    eprintln!("INVALID {name} {cost:?} {:?}: {problems:?}", design.strategy);
                }
                let r = design.regularized_cost;
                writeln!(
                    csv,
                    "{prefix},{:?},{},{},{},{},{},{},{}",
                    design.strategy,
                    design.cost,
                    r.mixes,
                    r.reactants,
                    r.storage,
                    r.storage,
                    r.total,
                    problems.is_empty()
                )
                .unwrap();
            }
            std::fs::write(&out, &csv).unwrap();
            eprintln!("done {name} {cost:?}");
        }
    }
}
