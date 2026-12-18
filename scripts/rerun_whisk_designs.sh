#!/usr/bin/env bash
# Regenerate every Whisk design the baseline comparison measures, in parallel, into
# results/baselines/whisk/:
#   single_mix (1/0/0), single_reactant (0/1/0), single_balanced (1/1/1): target_<i>.dot, i = 1..255
#   s23, k5, grad: <mix>_<reactant>_<storage>/ from multi_target_graphs
#
# Usage: ./scripts/rerun_whisk_designs.sh [jobs]
# Env: BIN (default target/release), the folder holding fluido(.exe) and examples/multi_target_graphs.

set -euo pipefail

JOBS="${1:-6}"
BIN="${BIN:-target/release}"
OUT=results/baselines/whisk
COSTS="0_1_0 1_1_0 1_0_0 1_0_3 0.01_1_0 1_0_20"
export BIN OUT

single() {  # <subdir> <mix> <reactant> <storage> <i>
  local target
  target=$(awk -v n="$5" 'BEGIN { printf "%.10f", n / 256 }')
  "$BIN/fluido" --target-concentration "$target" --time-limit 5 \
    --input-space 0 --input-space 1 \
    --mixing-unit-cost "$2" --reactant-cost "$3" --storage-unit-cost "$4" --show-dot 2>/dev/null \
    | awk '/^digraph/{ found++ } found==2{ print }' > "$OUT/$1/target_$5.dot"
}
multi() {  # <bench> <cost>
  FLUIDO_SETS_FILE="results/baselines/sets/$1.whisk" FLUIDO_COSTS="$2" \
    "$BIN/examples/multi_target_graphs" "$OUT/$1" > "$OUT/logs/$1_$2.log" 2>&1
}
export -f single multi

mkdir -p "$OUT/logs"
for spec in "single_mix 1 0 0" "single_reactant 0 1 0" "single_balanced 1 1 1"; do
  set -- $spec
  mkdir -p "$OUT/$1"
  echo "reactant_cost=$3 storage_unit_cost=$4 time_limit=5s mixing_unit_cost=$2" > "$OUT/$1/params.txt"
done

{
  # Multi-target jobs first: they are the longest.
  for bench in k5 s23 grad; do
    for cost in $COSTS; do echo "multi $bench $cost"; done
  done
  for i in $(seq 1 255); do
    echo "single single_reactant 0 1 0 $i"
    echo "single single_mix 1 0 0 $i"
    echo "single single_balanced 1 1 1 $i"
  done
} | xargs -P "$JOBS" -I{} bash -c '{}'

echo "Done. Results in $OUT/"
