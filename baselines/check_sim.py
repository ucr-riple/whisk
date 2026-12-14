"""Checks splitsim against the Rust split-error results saved in results/split_error."""
import csv, sys, os
from graph import Graph
from splitsim import measure
ROOT = os.path.join(os.path.dirname(__file__), "..", "results", "split_error")
rust = {}
for r in csv.DictReader(open(os.path.join(ROOT, "split_sweep.csv"))):
    if r["epsilon"] == "0.05":
        rust[(r["dir"], r["file"])] = r
mc = {}
for r in csv.DictReader(open(os.path.join(ROOT, "dup_single.csv"))):
    if r["variant"] == "original":
        mc[(r["dir"], r["file"])] = r
worst_gap = l1_gap = mean_gap = 0.0
n = 0
for d, sub in (("sweep_mix", "single_mix"), ("sweep_reactant", "single_reactant")):
    for i in range(1, 256, int(sys.argv[1]) if len(sys.argv) > 1 else 1):
        f = f"target_{i}.dot"
        g = Graph.from_dot(open(os.path.join(ROOT, "graphs", sub, f)).read())
        row = measure(g)[0]
        r = rust[(d, f)]
        worst_gap = max(worst_gap, abs(row["worst_steps"] - float(r["worst_steps"])))
        l1_gap = max(l1_gap, abs(row["l1"] - float(r["l1"])))
        mean_gap = max(mean_gap, abs(row["mean_steps"] - float(mc[(d, f)]["mean_steps"])))
        n += 1
print(f"{n} graphs: max |worst diff| {worst_gap:.2e} steps, max |l1 diff| {l1_gap:.2e}, max |MC mean diff| {mean_gap:.3f} steps (different random draws)")
