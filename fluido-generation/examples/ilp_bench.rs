//! Full-set comparison of the egg tree extractor vs. the ILP DAG extractor.
//!
//! For every target k/256 (k = 1..=255, inputs {0.0, 1.0}) this saturates the e-graph once and
//! extracts with *both* extractors, writing one CSV row per target. The ILP solve is capped at
//! `FLUIDO_ILP_TIMEOUT` seconds (default 1800 = 30 min); if CBC cannot prove an optimum in that
//! budget the ILP cost is recorded as `NA` (no best-found incumbent is used).
//!
//! Rows are flushed as they are produced, so the CSV is a live, resumable log — kill the job at
//! any time and keep the partial results.
//!
//! Usage:
//!   cargo run --release -p fluido-generation --example ilp_bench --features ilp-cbc -- <out.csv>
//! Env:
//!   FLUIDO_ILP_TIMEOUT   per-target CBC cap in seconds (default 1800)
//!   FLUIDO_BENCH_START   first k (default 1)
//!   FLUIDO_BENCH_END     last k  (default 255)

use std::fs::OpenOptions;
use std::io::Write;

use fluido_generation::compare_extractors;
use fluido_types::fluid::{Concentration, Fluid};

fn env_u32(key: &str, default: u32) -> u32 {
    std::env::var(key).ok().and_then(|v| v.parse().ok()).unwrap_or(default)
}

fn main() -> anyhow::Result<()> {
    let out_path = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "ilp_vs_egg.csv".to_string());
    let ilp_timeout = env_u32("FLUIDO_ILP_TIMEOUT", 1800);
    let start = env_u32("FLUIDO_BENCH_START", 1);
    let end = env_u32("FLUIDO_BENCH_END", 255);

    let inputs = [
        Fluid::new(Concentration::from(0.0), 1.0.into()),
        Fluid::new(Concentration::from(1.0), 1.0.into()),
    ];

    let mut out = OpenOptions::new()
        .create(true)
        .append(true)
        .open(&out_path)?;
    // Header only when starting a fresh file at k=start=1.
    if start == 1 {
        writeln!(
            out,
            "k,target,egg_cost,egg_status,ilp_cost,ilp_status,ilp_secs,nodes,classes,agree"
        )?;
        out.flush()?;
    }

    eprintln!(
        "ilp_bench: k={start}..={end}, ilp_timeout={ilp_timeout}s, out={out_path}"
    );

    for k in start..=end {
        let target = Concentration::from(k as f64 / 256.0);
        let cmp = compare_extractors(target.clone(), 60, &inputs, ilp_timeout);

        // Build a CSV row. On saturation error (shouldn't happen for these targets) mark both NA.
        let row = match cmp {
            Ok(c) => {
                let egg_ok = c.egg_cost.is_finite() && c.egg_cost < f64::MAX;
                let (egg_cost, egg_status) = if egg_ok {
                    (format!("{}", c.egg_cost), "OK")
                } else {
                    ("NA".to_string(), "unreachable")
                };
                let (ilp_cost, ilp_status) = match c.ilp_cost {
                    Some(v) => (format!("{v}"), "OK"),
                    None => ("NA".to_string(), "NA"),
                };
                let agree = match (egg_ok, c.ilp_cost) {
                    (true, Some(v)) => {
                        if (v - c.egg_cost).abs() < 1e-9 {
                            "yes"
                        } else {
                            "NO"
                        }
                    }
                    _ => "-",
                };
                format!(
                    "{k},{target},{egg_cost},{egg_status},{ilp_cost},{ilp_status},{:.1},{},{},{agree}",
                    c.ilp_secs, c.egraph_nodes, c.egraph_classes
                )
            }
            Err(e) => format!("{k},{target},NA,error,NA,error,0.0,0,0,-  # {e}"),
        };

        writeln!(out, "{row}")?;
        out.flush()?;
        eprintln!("[{k}/{end}] {row}");
    }

    eprintln!("ilp_bench: done -> {out_path}");
    Ok(())
}
