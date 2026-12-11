//! Measures how unbalanced splits move the targets of saved mixer graphs.
//!
//! For every `*.dot` file in each directory given (for example a `run_sweep.sh` output), and for
//! split errors of 3%, 5% and 7% (the values Poddar et al. use), writes one CSV row per target:
//! the graph's mixes and reactant dispenses, the splits the target depends on, the worst-case
//! concentration error (also in steps of 1/256), whether it is exact, and the first-order
//! sensitivities. A target is robust in Poddar's sense when its worst error stays under half a
//! step, 0.5/256.
//!   cargo run --release -p fluido-regularization --example split_error_sweep -- out.csv sweep_mix sweep_reactant

use fluido_regularization::split_errors_dot;
use std::fmt::Write as _;

const EPSILONS: [f64; 3] = [0.03, 0.05, 0.07];
const STEP: f64 = 1.0 / 256.0;

fn main() {
    let mut args = std::env::args().skip(1);
    let out = args.next().expect("usage: split_error_sweep <out.csv> <dir>...");
    let dirs: Vec<String> = args.collect();
    assert!(!dirs.is_empty(), "give at least one directory of .dot files");

    let mut csv = String::from(
        "dir,file,concentration,mixes,reactants,epsilon,splits,worst,worst_steps,robust,exact,l1,l2\n",
    );
    for dir in &dirs {
        let mut files: Vec<_> = std::fs::read_dir(dir)
            .unwrap_or_else(|e| panic!("{dir}: {e}"))
            .map(|entry| entry.unwrap().path())
            .filter(|path| path.extension().is_some_and(|ext| ext == "dot"))
            .collect();
        files.sort();
        for path in files {
            let dot = std::fs::read_to_string(&path).unwrap();
            let label = |name: &str| dot.matches(&format!("label = \"{name}")).count();
            let (mixes, reactants) = (label("mix\""), label("(fluid 1.0 "));
            let file = path.file_name().unwrap().to_string_lossy();
            for epsilon in EPSILONS {
                let errors = match split_errors_dot(&dot, epsilon) {
                    Ok(errors) => errors,
                    Err(e) => {
                        eprintln!("{}: {e}", path.display());
                        break;
                    }
                };
                for e in errors {
                    writeln!(
                        csv,
                        "{dir},{file},{},{mixes},{reactants},{epsilon},{},{},{},{},{},{},{}",
                        e.concentration,
                        e.splits,
                        e.worst,
                        e.worst / STEP,
                        e.worst < 0.5 * STEP,
                        e.exact,
                        e.l1,
                        e.l2
                    )
                    .unwrap();
                }
            }
        }
        eprintln!("done {dir}");
    }
    std::fs::write(&out, csv).unwrap();
}
