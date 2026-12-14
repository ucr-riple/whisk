# Split-error robustness results (2026-12-10)

Inputs and outputs of the split-error and duplication sweeps on branch
`vtovmasian/split-error-robustness`. Errors are in steps of 1/256.

- `split_sweep.csv`: `split_error_sweep` at epsilon = 3, 5, 7% on the single-target sweeps
  (`sweep_mix` = mix priority 1/0/0, `sweep_reactant` = reactant priority 0/1/0,
  `sweep_out` = balanced 1/1/1).
- `dup_single.csv`: `duplication_sweep` on the single-target graphs and on Flow graphs rebuilt
  from the flow-rs ILP solutions (`flow_ilp`; those graphs were not kept).
- `dup_multi.csv`: `duplication_sweep` on the joint, merged and separate multi-target designs.
- `graphs/single_mix`, `graphs/single_reactant`, `graphs/single_balanced`: the 255 single-target graphs
  measured above
  (the old `sweep_mix/`, `sweep_reactant/` and `sweep_out/` folders).
- `graphs/multi/<mix>_<reactant>_<storage>/`: multi-target designs from
  `fluido-core/examples/multi_target_graphs.rs`, one folder per cost setting.
- `scripts/`: the summary scripts used for the tables (`python scripts/dup_summ.py dup_single.csv`).
