//! Storage needs of saved mixer graphs, for comparing designs from any source (Whisk or a
//! baseline) on the same footing as regularization's storage pricing.
//!
//! For every `*.dot` file under each directory given (recursively), writes one CSV row: the
//! directory, the file, and the storage bounds (lower, upper, exact minimum when cheap, and the
//! figure regularization prices: exact if known, else upper).
//!   cargo run --release -p fluido-regularization --example storage_sweep -- out.csv dir...

use fluido_regularization::storage_bounds_dot;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

fn dots(dir: &Path, out: &mut Vec<PathBuf>) {
    let mut entries: Vec<PathBuf> = std::fs::read_dir(dir)
        .unwrap_or_else(|e| panic!("{}: {e}", dir.display()))
        .map(|e| e.unwrap().path())
        .collect();
    entries.sort();
    for p in entries {
        if p.is_dir() {
            dots(&p, out);
        } else if p.extension().is_some_and(|x| x == "dot") {
            out.push(p);
        }
    }
}

fn main() {
    let mut args = std::env::args().skip(1);
    let out = args.next().expect("usage: storage_sweep <out.csv> <dir>...");
    let mut files = Vec::new();
    for dir in args {
        dots(Path::new(&dir), &mut files);
    }
    let mut csv = String::from("path,storage_lower,storage_upper,storage_exact,storage\n");
    for f in files {
        let dot = std::fs::read_to_string(&f).unwrap();
        let path = f.to_string_lossy().replace('\\', "/");
        match storage_bounds_dot(&dot) {
            Ok(b) => writeln!(
                csv,
                "{path},{},{},{},{}",
                b.lower,
                b.upper,
                b.exact.map_or(String::new(), |e| e.to_string()),
                b.measure()
            )
            .unwrap(),
            Err(e) => eprintln!("{path}: {e}"),
        }
    }
    std::fs::write(out, csv).unwrap();
}
