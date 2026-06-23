//! Minimal, bounded reproducer for the "invalid leaf concentration" bug.
//!
//! Saturating the full e-graph eats many GBs and minutes, which makes iterating on this bug
//! painful. This example runs a *bounded* saturation (cap nodes/iters via env vars) for a single
//! target + input space, then reports the extracted mixer and — crucially — every leaf
//! concentration that is NOT in the input space. Those out-of-input leaves are the bug.
//!
//! Usage:
//!   FLUIDO_NODE_LIMIT=200000 FLUIDO_TIME_LIMIT=10 \
//!     cargo run -p fluido-generation --example repro -- 0.2461 0.0 1.0
//!
//! Args: <target> <input_conc...>   (defaults: target 0.2461, inputs 0.0 1.0)
//!
//! Try a target on the 0.01 grid (e.g. 0.25) vs. just off it (e.g. 0.2461, == round(63/256)) to
//! see the difference: off-grid targets cannot reach {0,1} leaves through the ±0.01/±0.1 nudge
//! rules, so extraction is forced onto invalid near-input leaves.

use std::collections::HashSet;

use fluido_generation::{leaf_concentrations, saturate};
use fluido_types::fluid::{Concentration, Fluid, LimitedFloat};

fn main() -> anyhow::Result<()> {
    let mut args = std::env::args().skip(1);
    let target: f64 = args
        .next()
        .map(|s| s.parse().expect("target must be a float"))
        .unwrap_or(0.2461);
    let inputs: Vec<f64> = {
        let rest: Vec<f64> = args
            .map(|s| s.parse().expect("input must be a float"))
            .collect();
        if rest.is_empty() {
            vec![0.0, 1.0]
        } else {
            rest
        }
    };

    let time_limit: u64 = std::env::var("FLUIDO_TIME_LIMIT")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(10);

    let target_conc = Concentration::from(target);
    let input_space: Vec<Fluid> = inputs
        .iter()
        .map(|c| Fluid::new(Concentration::from(*c), 1.0.into()))
        .collect();
    let input_set: HashSet<LimitedFloat> =
        input_space.iter().map(|f| f.concentration().clone()).collect();

    println!(
        "target = {target} -> quantized {target_conc} (wrapped {}), inputs = {inputs:?}",
        target_conc.wrapped
    );
    println!(
        "target on 0.01 grid? {} (wrapped % 100 == {})",
        target_conc.wrapped % 100 == 0,
        target_conc.wrapped % 100
    );

    let seq = match saturate(target_conc.clone(), time_limit, &input_space) {
        Ok(seq) => seq,
        Err(e) => {
            // With the out-of-input-leaf fix, an unreachable target now fails loudly here
            // instead of returning a silently-wrong graph. That is the correct behavior.
            println!("\nsaturate rejected the target (hard failure, as intended):\n  {e}");
            return Ok(());
        }
    };

    println!("\nextracted (cost {}):\n  {}", seq.cost, seq.best_expr);

    let leaves = leaf_concentrations(&seq.best_expr);
    let invalid: Vec<_> = leaves
        .iter()
        .filter(|c| !input_set.contains(*c))
        .cloned()
        .collect();

    println!("\nleaf concentrations: {}", leaves.len());
    if invalid.is_empty() {
        println!("OK: all leaves are in the input space.");
    } else {
        println!("BUG: {} leaf concentration(s) NOT in input space:", invalid.len());
        for c in &invalid {
            println!("  {c}  (wrapped {})", c.wrapped);
        }
    }
    Ok(())
}
