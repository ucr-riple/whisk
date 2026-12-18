# Sample-preparation baselines

Re-implementations of the baselines picked from the Sample Preparation bibliography, restricted to
Whisk's problem: dilute a sample (concentration 1) with buffer (0) by 1:1 mix-splits to targets
a/256. Every method writes graphs in Whisk's DOT format when they are 1:1 graphs, so the Rust tools
(`split_error_sweep`, `duplication_sweep`, `storage_sweep`) read them unchanged.

| Method | Paper | File | Notes |
|---|---|---|---|
| Bit-scanning (twoWayMix) | Thies et al. 2008 | `classic.py` | one chain per target |
| RSM | Hsieh, Ho, Chakrabarty, TCAD 2012 | `classic.py` | for two fluids its decomposition is bit-scanning; targets' graphs are unioned, sharing equal concentrations |
| MTC | Mitra et al., TCAD 2014 | `classic.py` | one chain, no storage; exact Held-Karp path instead of Lin-Kernighan; rounds targets (see below) |
| REMIA-H, multi-target | Liu, Chiang, Huang, TCAD 2015 | `classic.py` | skewed trees plus one shared exponential-dilution heap |
| NFM / XNFM | Dinh et al., ASP-DAC 2014; Fan et al., VLSI-DAT 2019 | `nfm.py` | ILP (SCIP), 300 s limit, mix count as a 1e-3 tie-break |
| LUTOSAP / LUTOSAP_m | Shao et al., GLSVLSI 2017 | `lutosap/` (Rust) | full 10-mix lookup table (9.5 M states) |
| Error-oblivious | Poddar et al., TCAD 2019 | `robust.py` | merges droplets (not 1:1) |
| Robust dilution chains | Zhong, Wille, Chakrabarty, ASP-DAC 2019 | `robust.py` | merges droplets in a reservoir (not 1:1) |
| Duplication | Yoshida, Yamashita, IEICE 2023 | `fluido-regularization/src/duplication.rs` | applied to any 1:1 graph |

WARA (Huang, Liu, Lin, TCAD 2013) is not in the bibliography folder, so it is not implemented;
the REMIA multi-target extension above is the version Liu 2015 describes.

`test_baselines.py` checks each method against its paper's worked example (Mitra's 5/16, 11/16,
14/16 for bit-scanning, RSM, REMIA and MTC; Fan's Fig. 1 for NFM/XNFM; Poddar's Example 7).
`check_sim.py` checks `splitsim.py` against the Rust split-error results.

## Reproducing

    pip install numpy highspy pyscipopt
    cargo build --release -p lutosap -p fluido-regularization --examples
    cd baselines
    python run.py sets
    python run.py generate <bench> <method> [--jobs N]   # bench: single s23 k5 grad
    python run.py generate <bench> lutosap
    python run.py measure                                 # graphs.csv, targets.csv
    cd .. && cargo run --release -p fluido-regularization --example storage_sweep -- \
        results/baselines/storage.csv results/baselines/graphs results/baselines/whisk
    cd baselines && python analyze.py                     # summary.md

Whisk's own designs (the three single-target sweeps and every multi-target bench and cost
setting) come from `./scripts/rerun_whisk_designs.sh [jobs]`, run from the repository root after
`cargo build --release -p fluido -p fluido-core --examples --bins`. It writes everything into
`results/baselines/whisk/`; the split-error graphs under `results/split_error/` are not touched.

## Things to know when reading the numbers

- **MTC rounds.** Its dilution graph keeps n bits, so each step drops the lowest bit and a
  delivered droplet can be up to 1/256 above its target with every split balanced. `splitsim`
  measures errors against the target, so this rounding is part of MTC's error.
- **The robustness baselines leave the 1:1 model.** Poddar's error-oblivious method merges both
  daughters of a critical step with fresh fluid and takes one unit droplet out; Zhong's method
  pours several chain droplets plus extra sample and buffer into a reservoir. Both need a chip that
  can merge more than two droplets. Both are designed here for 5% split errors (the papers use 7%)
  so they meet the same worst-case test as everything else.
- **LUTOSAP is exact for its table.** For one target it is the true optimum of its weighted cost
  among designs of at most 10 mix-splits, with intermediates down to 1/1024; Whisk stays on the 1/256
  grid. Pairs that need more than 10 mix-splits together fall back to two single-target chains.
