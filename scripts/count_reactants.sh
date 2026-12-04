#!/usr/bin/env bash
# Parse a sweep output directory and count concentration-1 reactant nodes per target.
#
# Usage:
#   ./scripts/count_reactants.sh [outdir]
#
# Expects target_1.dot .. target_255.dot inside outdir (produced by run_sweep.sh).
# Prints a TSV to stdout: index, concentration, reactant_1_count
# Also prints summary stats (total, average, min, max) to stderr.

set -euo pipefail

OUTDIR="${1:-sweep_out}"

if [[ ! -d "$OUTDIR" ]]; then
  echo "Directory not found: $OUTDIR" >&2
  exit 1
fi

echo -e "index\tconcentration\treactant_1_count"

total=0
min=999
max=0
count=0

for i in $(seq 1 255); do
  dot_file="$OUTDIR/target_${i}.dot"
  if [[ ! -f "$dot_file" ]]; then
    echo "WARNING: missing $dot_file, skipping" >&2
    continue
  fi

  conc=$(awk -v n="$i" 'BEGIN { printf "%.10f", n / 256 }')
  n=$(grep -c '(fluid 1.0 1.0)' "$dot_file" || true)

  echo -e "$i\t$conc\t$n"

  total=$((total + n))
  count=$((count + 1))
  (( n < min )) && min=$n
  (( n > max )) && max=$n
done

avg=$(awk -v t="$total" -v c="$count" 'BEGIN { printf "%.4f", t / c }')

echo "" >&2
echo "=== Summary ($count targets) ===" >&2
echo "  total : $total"  >&2
echo "  average: $avg"  >&2
echo "  min   : $min"   >&2
echo "  max   : $max"   >&2
