//! Saves the regularized mixer graphs `multi_target_compare` compares, so other tools (for
//! example `split_error_sweep`) can measure them.
//!
//! For each target set (the same sets as `multi_target_compare`) and cost setting, writes into
//! `<out_dir>/<mix>_<reactant>_<storage>/`:
//! - `<set>_joint.dot` and `<set>_merged.dot`: the two multi-target designs, one `output` node
//!   per target;
//! - `<set>_separate_<k>.dot`: the single-target design of the set's k-th target.
//!
//! `<set>` is the targets' numerators over 256 joined by `-`, e.g. `5-31`.
//!   cargo run --release -p fluido-core --example multi_target_graphs -- out_dir
//! Env: FLUIDO_COMPARE_SETS (random sets, default 20), FLUIDO_COMPARE_TIME_LIMIT (default 3),
//! FLUIDO_SETS_FILE (one set per line, replaces the built-in sets), FLUIDO_COSTS (cost settings to
//! run as mix_reactant_storage weights, e.g. "1_1_0 0.01_1_0"; default the four multi_target_compare uses).

use fluido_core::{
    multi_target_candidates, search_mixer_design, Config, LogConfig, MixerGenerationConfig,
    MixerGenerator, MultiTargetStrategy,
};
use fluido_types::{
    cost::CostConfig,
    fluid::{Concentration, Fluid},
};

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

fn main() {
    let out = std::env::args().nth(1).expect("usage: multi_target_graphs <out_dir>");
    let time_limit = env("FLUIDO_COMPARE_TIME_LIMIT", 3);
    let random_sets = env("FLUIDO_COMPARE_SETS", 20);

    // The same sets as multi_target_compare, unless FLUIDO_SETS_FILE names a file with one set
    // per line (numerators over 256, separated by spaces or `-`).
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
    if let Ok(file) = std::env::var("FLUIDO_SETS_FILE") {
        sets = std::fs::read_to_string(&file)
            .unwrap_or_else(|e| panic!("{file}: {e}"))
            .lines()
            .filter(|l| !l.trim().is_empty())
            .map(|l| l.split(|c: char| c == '-' || c.is_whitespace()).filter(|s| !s.is_empty()).map(|s| s.parse().unwrap()).collect())
            .collect();
    }
    // Cost settings as mix_reactant_storage weights, e.g. FLUIDO_COSTS="1_1_0 0.01_1_0".
    let costs: Vec<CostConfig> = std::env::var("FLUIDO_COSTS")
        .unwrap_or_else(|_| "1_1_0 1_0_3 0_1_0 1_1_1".to_string())
        .split_whitespace()
        .map(|k| {
            let w: Vec<f64> = k.split('_').map(|x| x.parse().unwrap_or_else(|_| panic!("bad cost {k}"))).collect();
            assert_eq!(w.len(), 3, "cost {k} needs three weights");
            CostConfig::new(w[0], w[1], w[2])
        })
        .collect();
    let input_space = [0.0, 1.0].map(|c| Fluid::new(Concentration::from(c), 1.0.into()));

    for cost in costs {
        let key = format!("{}_{}_{}", cost.mixing_unit_cost, cost.reactant_cost, cost.storage_unit_cost);
        let dir = format!("{out}/{key}");
        std::fs::create_dir_all(&dir).unwrap();
        for set in &sets {
            let concentrations: Vec<Concentration> =
                set.iter().map(|&k| Concentration::from(k as f64 / 256.0)).collect();
            let name = set.iter().map(u64::to_string).collect::<Vec<_>>().join("-");
            for (k, c) in concentrations.iter().enumerate() {
                let design = search_mixer_design(config(time_limit, cost), c.clone(), &input_space)
                    .expect("separate design");
                std::fs::write(format!("{dir}/{name}_separate_{k}.dot"), design.regularized_dot())
                    .unwrap();
            }
            for design in
                multi_target_candidates(config(time_limit, cost), &concentrations, &input_space)
                    .expect("multi-target design")
            {
                let kind = match design.strategy {
                    MultiTargetStrategy::Joint => "joint",
                    MultiTargetStrategy::Merged => "merged",
                };
                std::fs::write(format!("{dir}/{name}_{kind}.dot"), &design.regularized_dot).unwrap();
            }
            eprintln!("done {dir} {name}");
        }
    }
}
