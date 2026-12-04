#!/usr/bin/env bash
# Run the full 1/256..255/256 sweep and save one regularized DOT file per target.
#
# Usage:
#   ./scripts/run_sweep.sh [outdir] [reactant_cost] [storage_unit_cost] [time_limit] [mixing_unit_cost]
#
# Defaults:
#   outdir          = sweep_out
#   reactant_cost   = 1
#   storage_unit_cost = 1
#   time_limit      = 5
#   mixing_unit_cost = 1 (the CLI's own default)

set -euo pipefail

OUTDIR="${1:-sweep_out}"
REACTANT_COST="${2:-1}"
STORAGE_UNIT_COST="${3:-1}"
TIME_LIMIT="${4:-5}"
MIXING_UNIT_COST="${5:-1}"
BINARY="./target/release/fluido"

if [[ ! -x "$BINARY" ]]; then
  echo "Binary not found — building with --release first..."
  source ~/.cargo/env
  cargo build --release --package fluido
fi

mkdir -p "$OUTDIR"
echo "reactant_cost=$REACTANT_COST storage_unit_cost=$STORAGE_UNIT_COST time_limit=${TIME_LIMIT}s mixing_unit_cost=$MIXING_UNIT_COST" \
  > "$OUTDIR/params.txt"

echo "Running 255 targets into $OUTDIR/ ..."

for i in $(seq 1 255); do
  target=$(awk -v n="$i" 'BEGIN { printf "%.10f", n / 256 }')

  # Capture full output; extract only the second digraph block (regularized graph).
  raw=$("$BINARY" \
    --target-concentration "$target" \
    --time-limit "$TIME_LIMIT" \
    --input-space 0 --input-space 1 \
    --reactant-cost "$REACTANT_COST" \
    --storage-unit-cost "$STORAGE_UNIT_COST" \
    --mixing-unit-cost "$MIXING_UNIT_COST" \
    --show-dot 2>/dev/null)

  echo "$raw" \
    | awk '/^digraph/{ found++ } found==2{ print }' \
    > "$OUTDIR/target_${i}.dot"

  # Print progress every 32 targets
  if (( i % 32 == 0 )); then
    echo "  done $i/255"
  fi
done

echo "Done. Results in $OUTDIR/"
