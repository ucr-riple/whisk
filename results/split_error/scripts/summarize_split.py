import csv, sys, statistics as st
from collections import defaultdict

rows = list(csv.DictReader(open(sys.argv[1])))
names = {"sweep_mix": "mix priority 1/0/0", "sweep_reactant": "reactant priority 0/1/0", "sweep_out": "balanced 1/1/1"}

print("all exact:", all(r["exact"] == "true" for r in rows), " max splits:", max(int(r["splits"]) for r in rows))
by = defaultdict(list)
for r in rows:
    by[(r["dir"], r["epsilon"])].append(r)

print(f"{'design':26} {'eps':>5} {'mixes':>6} {'R':>5} {'splits':>6} {'worst(steps)':>12} {'max':>6} {'robust':>7} {'l1':>6}")
for d in names:
    for eps in ["0.03", "0.05", "0.07"]:
        g = by[(d, eps)]
        f = lambda k: st.mean(float(r[k]) for r in g)
        print(f"{names[d]:26} {eps:>5} {f('mixes'):6.2f} {f('reactants'):5.2f} {f('splits'):6.2f} {f('worst_steps'):12.3f} "
              f"{max(float(r['worst_steps']) for r in g):6.2f} {sum(r['robust']=='true' for r in g):4d}/255 {f('l1'):6.3f}")

# per-target head to head at 5%
e = "0.05"
pick = {(r["dir"], r["file"]): r for r in rows if r["epsilon"] == e}
files = sorted({r["file"] for r in rows})
def cmp(a, b):
    w = sum(float(pick[(a, f)]["worst"]) < float(pick[(b, f)]["worst"]) - 1e-12 for f in files)
    l = sum(float(pick[(a, f)]["worst"]) > float(pick[(b, f)]["worst"]) + 1e-12 for f in files)
    print(f"{names[a]} vs {names[b]} at 5%: lower worst on {w}, higher on {l}, tie {len(files)-w-l}")
cmp("sweep_reactant", "sweep_mix")
cmp("sweep_out", "sweep_mix")

# how well does a simple count predict worst error?
g = [r for r in rows if r["epsilon"] == e]
xs = [float(r["splits"]) for r in g]; ys = [float(r["worst"]) for r in g]; ls = [float(r["l1"]) * 0.05 for r in g]
print("corr(splits, worst) =", round(st.correlation(xs, ys), 3), " corr(eps*l1, worst) =", round(st.correlation(ls, ys), 4))
print("max rel gap |eps*l1 - worst|/worst =", round(max(abs(l - y) / y for l, y in zip(ls, ys) if y > 0), 4))

# worst targets at 5%
print("worst 8 at 5% (all designs):")
for r in sorted(g, key=lambda r: -float(r["worst_steps"]))[:8]:
    print("  ", names[r["dir"]], r["file"], "c=%.4f" % float(r["concentration"]), "mixes", r["mixes"], "splits", r["splits"], "worst %.3f steps" % float(r["worst_steps"]))
