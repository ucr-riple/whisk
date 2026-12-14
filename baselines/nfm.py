"""NFM (Dinh, Yamashita and Ho, ASP-DAC 2014) and XNFM (Fan, Yamashita and Huang, VLSI-DAT 2019).

Network: level l holds the concentrations reachable in l mix-splits (numerators over 2**d that are
multiples of 2**(d-l)); Source feeds buffer and sample into level 0. Arcs: a pass-through from
(l, c) to (l+1, c), and for every ci < cj at level l with ck = (ci + cj) / 2 an arc pair
(l, ci) -> (l+1, ck), (l, cj) -> (l+1, ck) carrying equal flow f (f mixes, 2f droplets of ck).
The top level sends exactly the demanded droplets to Sink and the rest to Waste; flow is conserved
everywhere else. XNFM adds ``extra`` levels on top, each a copy of level d with the same two arc
kinds, so two odd-numerator droplets can be mixed. Minimise cost_s * samples + cost_b * buffers.

Tie-break: both papers price only the inputs, so zero-cost mixes are free and an ILP solver may
return needless ones. We add ``mix_weight`` per mix (default 1e-3, below one droplet for any
instance here) so the solution is input-optimal first and then uses the fewest mixes.

Flow to graph: droplets are tracked one by one through the levels (FIFO per node); every unit of
pair flow is one 1:1 mix of one droplet from each side.
"""

from __future__ import annotations

from collections import deque
from fractions import Fraction

import highspy
import numpy as np

from graph import Graph


def build(targets: list[Fraction], d: int = 8, extra: int = 0, demand: int = 1,
          cost_s: float = 1.0, cost_b: float = 0.0, mix_weight: float = 1e-3):
    """The network as an ILP: (levels, var_kind, cost, lower, upper, rows); rows are flow
    conservation as {var: coefficient} = 0, and every variable is a non-negative integer.

    One sound pruning (it does not change the optimum): at the top level a mix only helps if it
    makes a target, since everything else made there goes straight to Waste, so pair arcs into a
    non-target top-level node are left out."""
    top = 1 << d
    nums = [int(t * top) for t in targets]
    assert all(Fraction(x, top) == t for x, t in zip(nums, targets))
    levels = [sorted({0, top})]
    for l in range(1, d + 1):
        step = 1 << (d - l)
        levels.append(list(range(0, top + 1, step)))
    for _ in range(extra):
        levels.append(list(range(0, top + 1)))
    L = len(levels) - 1
    var_kind, lower, upper, cost = [], [], [], []

    def new_var(kind, c=0.0, lo=0.0, hi=float("inf")):
        var_kind.append(kind)
        lower.append(lo)
        upper.append(hi)
        cost.append(c)
        return len(var_kind) - 1

    rows: dict[tuple[int, int], dict[int, float]] = {}

    def arc(frm, to, v, coef=1.0):
        if frm is not None:
            r = rows.setdefault(frm, {})
            r[v] = r.get(v, 0.0) - coef
        if to is not None:
            r = rows.setdefault(to, {})
            r[v] = r.get(v, 0.0) + coef

    arc(None, (0, 0), new_var(("source", 0), cost_b))
    arc(None, (0, top), new_var(("source", top), cost_s))
    for l in range(L):
        nxt = set(levels[l + 1])
        for c in levels[l]:
            if c in nxt:
                arc((l, c), (l + 1, c), new_var(("pass", l, c)))
        vals = levels[l]
        for i, ci in enumerate(vals):
            for cj in vals[i + 1:]:
                if (ci + cj) % 2 == 0 and (ci + cj) // 2 in nxt:
                    ck = (ci + cj) // 2
                    if l + 1 == L and ck not in nums:
                        continue
                    # One variable f for the pair: f droplets from each side, 2f into ck.
                    v = new_var(("pair", l, ci, cj, ck), mix_weight)
                    arc((l, ci), None, v)
                    arc((l, cj), None, v)
                    arc(None, (l + 1, ck), v, 2.0)
    for c in levels[L]:
        if c in nums:
            k = nums.count(c) * demand
            arc((L, c), None, new_var(("sink", c), 0.0, k, k))
        arc((L, c), None, new_var(("waste", c)))
    return levels, var_kind, cost, lower, upper, rows


def _solve_highs(cost, lower, upper, rows, time_limit, start=None, fixed=None):
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("time_limit", float(time_limit))
    h.setOptionValue("mip_rel_gap", 0.0)
    n = len(cost)
    lp = highspy.HighsLp()
    lp.num_col_ = n
    lp.col_cost_ = np.array(cost)
    lp.col_lower_ = np.array(lower)
    lp.col_upper_ = np.array([highspy.kHighsInf if u == float("inf") else u for u in upper])
    starts, index, value = [0], [], []
    all_rows = list(rows.values()) + ([fixed[0]] if fixed else [])
    for r in all_rows:
        for v, c in r.items():
            if c:
                index.append(v)
                value.append(c)
        starts.append(len(index))
    lp.num_row_ = len(all_rows)
    lo = np.zeros(len(all_rows))
    if fixed:
        lo[-1] = fixed[1]
    lp.row_lower_ = lo
    lp.row_upper_ = lo.copy()
    lp.a_matrix_.format_ = highspy.MatrixFormat.kRowwise
    lp.a_matrix_.start_ = np.array(starts, dtype=np.int32)
    lp.a_matrix_.index_ = np.array(index, dtype=np.int32)
    lp.a_matrix_.value_ = np.array(value)
    lp.integrality_ = [highspy.HighsVarType.kInteger] * n
    h.passModel(lp)
    if start is not None:
        sol = highspy.HighsSolution()
        sol.col_value = [float(x) for x in start]
        sol.value_valid = True
        h.setSolution(sol)
    h.run()
    status = h.modelStatusToString(h.getModelStatus())
    x = np.round(np.array(h.getSolution().col_value)).astype(int)
    return x, status, h.getInfo().mip_gap, h.getInfo().mip_dual_bound


def _solve_scip(cost, lower, upper, rows, time_limit, start=None, fixed=None):
    import pyscipopt
    m = pyscipopt.Model()
    m.hideOutput()
    m.setParam("limits/time", float(time_limit))
    m.setParam("limits/gap", 0.0)
    xs = [m.addVar(vtype="I", lb=lo, ub=None if hi == float("inf") else hi, obj=c)
          for c, lo, hi in zip(cost, lower, upper)]
    for r in rows.values():
        m.addCons(pyscipopt.quicksum(c * xs[v] for v, c in r.items() if c) == 0)
    if fixed:
        m.addCons(pyscipopt.quicksum(c * xs[v] for v, c in fixed[0].items()) == fixed[1])
    if start is not None:
        s = m.createSol()
        for v, val in zip(xs, start):
            m.setSolVal(s, v, float(val))
        m.addSol(s)
    m.optimize()
    x = np.round(np.array([m.getVal(v) for v in xs])).astype(int)
    return x, m.getStatus(), m.getGap(), m.getDualbound()


def solve(targets: list[Fraction], d: int = 8, extra: int = 0, demand: int = 1,
          cost_s: float = 1.0, cost_b: float = 0.0, mix_weight: float = 1e-3,
          time_limit: float = 600.0, solver: str = "highs", two_phase: bool = False):
    """Solves NFM (extra = 0) or XNFM. With ``two_phase``, first minimise the input cost alone,
    then fix it and minimise mixes from that solution (each phase gets ``time_limit``)."""
    levels, var_kind, cost, lower, upper, rows = build(targets, d, extra, demand, cost_s, cost_b,
                                                       0.0 if two_phase else mix_weight)
    run = _solve_highs if solver == "highs" else _solve_scip
    x, status, gap, bound = run(cost, lower, upper, rows, time_limit)
    info = dict(status=str(status), gap=gap, bound=bound, variables=len(cost), constraints=len(rows))
    if two_phase:
        inputs = {v: c for v, c in enumerate(cost) if c}
        best = int(round(sum(c * x[v] for v, c in inputs.items())))
        mix_cost = [1.0 if k[0] == "pair" else 0.0 for k in var_kind]
        x2, status2, gap2, _ = run(mix_cost, lower, upper, rows, time_limit, start=x,
                                fixed=(inputs, best))
        if sum(x2[v] for v, k in enumerate(var_kind) if k[0] == "pair") <=                 sum(x[v] for v, k in enumerate(var_kind) if k[0] == "pair") and                 int(round(sum(c * x2[v] for v, c in inputs.items()))) == best:
            x = x2
        info.update(status2=str(status2), gap2=gap2)
    info["samples"] = int(sum(x[v] for v, k in enumerate(var_kind) if k == ("source", 1 << d)))
    return _graph(levels, var_kind, x, targets, demand, 1 << d).pruned(), info


def _graph(levels, var_kind, sol, targets, demand, top) -> Graph:
    g = Graph()
    L = len(levels) - 1
    queues: dict[tuple[int, int], deque[int]] = {}

    def q(l, c):
        return queues.setdefault((l, c), deque())

    def take(l, c):
        x = q(l, c).popleft()
        return g.dispense(x[1]) if isinstance(x, tuple) else x

    for v, kind in enumerate(var_kind):
        if kind[0] == "source":
            for _ in range(sol[v]):
                # A dispense is only created when something consumes it: with free buffer the
                # solver may send unused input droplets straight to Waste.
                q(0, kind[1]).append(("dispense", Fraction(kind[1], top)))
    by_level: dict[int, list] = {}
    for v, kind in enumerate(var_kind):
        if kind[0] in ("pass", "pair") and sol[v] > 0:
            by_level.setdefault(kind[1], []).append((kind, sol[v]))
    for l in range(L):
        moves = by_level.get(l, [])
        nxt: dict[int, list[int]] = {}
        # Mixes first, then pass-throughs take what is left.
        for kind, f in sorted(moves, key=lambda m: m[0][0] != "pair"):
            if kind[0] == "pair":
                _, _, ci, cj, ck = kind
                for _ in range(f):
                    m = g.mix(take(l, ci), take(l, cj))
                    nxt.setdefault(ck, []).extend([m, m])
            else:
                for _ in range(f):
                    nxt.setdefault(kind[2], []).append(q(l, kind[2]).popleft())
        for c, drops in nxt.items():
            q(l + 1, c).extend(drops)
    for t in targets:
        c = int(t * top)
        for _ in range(demand):
            g.output(take(L, c), t)
    return g
