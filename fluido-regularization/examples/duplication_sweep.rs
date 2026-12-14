//! Measures how Yoshida-style node duplication changes the split-error robustness of saved mixer
//! graphs.
//!
//! For every `*.dot` file in each directory given, measures the graph as saved and after
//! duplication with each order (priority, greedy), source of stand-in droplets (spare droplets
//! only, or spare droplets and fresh dispenses) and budget (1, 2, unlimited duplications). Writes
//! one CSV row per (graph, variant, target):
//! - cost: mixes, reactant and buffer dispenses, duplications made;
//! - worst case at epsilon = 5% (in steps of 1/256), whether exact, l1, l2;
//! - Monte Carlo under the measured split-bias distribution (Yoshida and Yamashita, Table 1):
//!   mean |error| in steps and the fraction of runs within half a step.
//!   cargo run --release -p fluido-regularization --example duplication_sweep -- out.csv dir...
//! Env: THREADS (default: all cores).

use fluido_regularization::{
    duplicate_for_split_errors_dot, expected_split_errors_dot, split_errors_dot, DuplicationConfig,
    DuplicationOrder, MEASURED_SPLIT_BIAS,
};
use std::fmt::Write as _;
use std::path::PathBuf;

const EPSILON: f64 = 0.05;
const STEP: f64 = 1.0 / 256.0;
const SAMPLES: usize = 20_000;

fn count(dot: &str, prefix: &str) -> usize {
    dot.matches(&format!("label = \"{prefix}")).count()
}

fn measure(dir: &str, file: &str, variant: &str, dot: &str, duplications: usize, csv: &mut String) {
    let worst = match split_errors_dot(dot, EPSILON) {
        Ok(w) => w,
        Err(e) => {
            eprintln!("{dir}/{file} {variant}: {e}");
            return;
        }
    };
    let expected = expected_split_errors_dot(dot, &MEASURED_SPLIT_BIAS, SAMPLES, 0.5 * STEP, 1).unwrap();
    let (mixes, reactants, buffers) =
        (count(dot, "mix\""), count(dot, "(fluid 1.0 "), count(dot, "(fluid 0.0 "));
    for (w, x) in worst.iter().zip(&expected) {
        writeln!(
            csv,
            "{dir},{file},{variant},{},{mixes},{reactants},{buffers},{duplications},{},{},{},{},{},{},{},{}",
            w.concentration,
            w.splits,
            w.worst / STEP,
            w.worst < 0.5 * STEP,
            w.exact,
            w.l1,
            w.l2,
            x.mean / STEP,
            x.within
        )
        .unwrap();
    }
}

fn graph_rows(dir: &str, path: &PathBuf) -> String {
    let dot = std::fs::read_to_string(path).unwrap();
    let file = path.file_name().unwrap().to_string_lossy().to_string();
    let mut csv = String::new();
    measure(dir, &file, "original", &dot, 0, &mut csv);
    for (order, order_name) in [(DuplicationOrder::Priority, "priority"), (DuplicationOrder::Greedy, "greedy")] {
        for (fresh, fresh_name) in [(false, "spare"), (true, "fresh")] {
            for (budget, budget_name) in [(1, "1"), (2, "2"), (usize::MAX, "all")] {
                let variant = format!("{order_name}_{fresh_name}_{budget_name}");
                match duplicate_for_split_errors_dot(&dot, DuplicationConfig { order, fresh, budget }) {
                    Ok(d) => measure(dir, &file, &variant, &d.dot, d.duplicated.len(), &mut csv),
                    Err(e) => eprintln!("{dir}/{file} {variant}: {e}"),
                }
            }
        }
    }
    csv
}

fn main() {
    let mut args = std::env::args().skip(1);
    let out = args.next().expect("usage: duplication_sweep <out.csv> <dir>...");
    let dirs: Vec<String> = args.collect();
    assert!(!dirs.is_empty(), "give at least one directory of .dot files");

    let mut jobs: Vec<(String, PathBuf)> = Vec::new();
    for dir in &dirs {
        let mut files: Vec<_> = std::fs::read_dir(dir)
            .unwrap_or_else(|e| panic!("{dir}: {e}"))
            .map(|entry| entry.unwrap().path())
            .filter(|path| path.extension().is_some_and(|ext| ext == "dot"))
            .collect();
        files.sort();
        jobs.extend(files.into_iter().map(|f| (dir.clone(), f)));
    }

    let threads = std::env::var("THREADS").ok().and_then(|t| t.parse().ok()).unwrap_or_else(|| {
        std::thread::available_parallelism().map_or(4, |n| n.get())
    });
    let next = std::sync::atomic::AtomicUsize::new(0);
    let mut results: Vec<String> = vec![String::new(); jobs.len()];
    let slots: Vec<std::sync::Mutex<&mut String>> = results.iter_mut().map(std::sync::Mutex::new).collect();
    std::thread::scope(|s| {
        for _ in 0..threads {
            s.spawn(|| loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                let Some((dir, path)) = jobs.get(i) else { break };
                let rows = graph_rows(dir, path);
                **slots[i].lock().unwrap() = rows;
                if i % 50 == 0 {
                    eprintln!("{i}/{}", jobs.len());
                }
            });
        }
    });
    drop(slots);

    let mut csv = String::from(
        "dir,file,variant,concentration,mixes,reactants,buffers,duplications,splits,worst_steps,robust,exact,l1,l2,mean_steps,within_half\n",
    );
    for rows in results {
        csv.push_str(&rows);
    }
    std::fs::write(&out, csv).unwrap();
}
