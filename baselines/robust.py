"""The two split-error robustness baselines. Neither stays inside the 1:1 two-droplet model: both
merge several droplets in one place (Graph.mix(..., split=False)), so they are measured with
splitsim, not with the Rust tools, and are not written as Whisk DOT.

Error-oblivious sample preparation (Poddar, Wille, Rahaman and Bhattacharya, TCAD 2019):
- start from the twoWayMix (bit-scanning) chain O1..Ok for the target;
- find a largest set of steps whose split errors, in every sign combination, keep the target
  within tolerance (``tolerance`` = half a step); the paper's Algorithm 2 searches subsets from
  the largest down, as we do, after a single-error prefilter with signs from an empirical rule;
  we check both signs of every error, which is at least as strict;
- every other ("critical") step is rolled forward: both daughters continue through identical
  steps, and at the next non-critical step all droplets of that level are merged and one unit
  droplet is taken out (their footnote 2), so the critical split's error cancels.
The paper treats that take-out as exact; ``extract_error`` in splitsim measures it as a split.

Robust dilution chains (Zhong, Wille and Chakrabarty, ASP-DAC 2019):
- Type-A chain: x1 = mix(R, B), x2 = mix(x1, B), then x_j = mix(x_{j-2}, x_{j-1}) using the
  other daughter of x_{j-2}; one reagent and two buffers, tends to 1/3. Type-B swaps R and B in
  the second step (two reagents, one buffer), tends to 2/3. Both daughters of every node are used,
  so volume errors stay bounded.
- Up to N chains (each stopped at some node j <= M, taken whole (2X) or split (1X)) are merged in a
  reservoir with Vr reagent and Vb buffer droplets. An ILP picks the chains and Vr, Vb so the
  merged concentration stays in [C - kappa R/2, C + kappa R/2] even with every chain at its
  concentration bound, minimising Wb * buffers + Wr * reagents. The outer loop over N <= 5,
  the volume combinations and kappa in 1.0..1.5 keeps the design with the lowest amortised cost
  (cost / probability of success), the probability from Monte Carlo with uniform split errors.
The paper designs for uniform errors of up to 7%; we use ``eps`` (5% here, our evaluation level)
for the bounds and the Monte Carlo, and (Wr, Wb) = (1, 0.1), one of their four settings.
"""

from __future__ import annotations

import itertools
from fractions import Fraction

import highspy
import numpy as np

from graph import Graph
from splitsim import Sim, STEP


# ----- error-oblivious --------------------------------------------------------------------------

def two_way_bits(t: Fraction) -> list[int]:
    """Bits mixed in at steps O2..Ok (O1 mixes sample and buffer), least significant first."""
    n = t.denominator.bit_length() - 1
    a = t.numerator
    bits = [(a >> i) & 1 for i in range(n)]  # bits[0] is the lowest (always 1)
    return bits[1:]


def _chain_value(t: Fraction, eps_at: dict[int, float]) -> float:
    """twoWayMix chain value with split errors eps_at[i] on the kept daughter after step i."""
    c, v = 0.5, 1.0  # after O1: value, kept daughter volume relative to a unit droplet
    v = 1.0 + eps_at.get(1, 0.0)
    for i, b in enumerate(two_way_bits(t), start=2):
        c = (v * c + b) / (v + 1.0)
        v = (v + 1.0) / 2.0 * (1.0 + eps_at.get(i, 0.0))
    return c


def noncritical_steps(t: Fraction, eps: float, tolerance: float) -> list[int]:
    k = 1 + len(two_way_bits(t))
    steps = list(range(1, k))  # an error at Ok only changes the delivered volume
    target = float(t)
    for size in range(len(steps), -1, -1):
        for subset in itertools.combinations(steps, size):
            ok = True
            for signs in itertools.product((eps, -eps), repeat=size):
                if abs(_chain_value(t, dict(zip(subset, signs))) - target) > tolerance:
                    ok = False
                    break
            if ok:
                return list(subset)
    return []


def error_oblivious(t: Fraction, eps: float = 0.05, tolerance: float = 0.5 * STEP) -> Graph:
    g = Graph()
    bits = two_way_bits(t)  # step i >= 2 mixes in bits[i - 2]; step 1 mixes sample and buffer
    k = 1 + len(bits)
    safe = set(noncritical_steps(t, eps, tolerance))

    def merge(level):
        for m in level:
            g.nodes[m].split = False  # each mix hands its whole droplet to the merge
        return g.extract(g.mix(*level, split=False))

    level = [g.mix(g.dispense(1), g.dispense(0))]
    for i in range(1, k):
        if i not in safe:
            inputs = [m for m in level for _ in (0, 1)]  # roll forward: both daughters continue
        elif len(level) > 1:
            inputs = [merge(level)]
        else:
            inputs = level
        level = [g.mix(x, g.dispense(bits[i - 1])) for x in inputs]
    g.output(merge(level) if len(level) > 1 else level[0], t)
    return g


# ----- Zhong dilution chains --------------------------------------------------------------------

M_NODES = 9


def _chain(g: Graph, kind: str, j: int, whole: bool) -> int:
    """Builds a Type-A/B chain up to node j; returns the node handing its droplet on."""
    r, b = (1, 0) if kind == "A" else (0, 1)
    # x1 = mix(R, B); x2 = mix(x1, b-fluid) with A: buffer, B: reagent.
    x = [None, g.mix(g.dispense(1), g.dispense(0))]
    if j >= 2:
        x.append(g.mix(x[1], g.dispense(0 if kind == "A" else 1)))
    for i in range(3, j + 1):
        x.append(g.mix(x[i - 2], x[i - 1]))
    last = x[j]
    g.nodes[last].split = not whole
    return last


def _chain_bounds(eps: float):
    """Nominal value and lower/upper gaps of every chain node under splits within eps (exact)."""
    table = {}
    for kind in "AB":
        for j in range(1, M_NODES + 1):
            g = Graph()
            last = _chain(g, kind, j, whole=False)
            out = g.output(last, 0)
            sim = Sim(g)
            nominal = sim.conc0[last]
            splits = sim.splits_of(out)
            if splits:
                idx = np.arange(1 << len(splits))
                deltas = {m: np.where((idx >> bit) & 1, eps, -eps) for bit, m in enumerate(splits)}
                vals = sim.evaluate(out, deltas, len(idx))
            else:
                vals = np.array([nominal])
            table[(kind, j)] = (nominal, nominal - vals.min(), vals.max() - nominal)
    return table


def _ilp(target, res, kappa, volumes, table, wr, wb):
    """One ILP of the paper's inner loop. Returns (choices [(kind, j)], vr, vb) or None."""
    options = [(k, j) for k in "AB" for j in range(1, M_NODES + 1)]
    N = len(volumes)
    nvar = N * len(options) + 2
    VR, VB = nvar - 2, nvar - 1
    cost = np.zeros(nvar)
    for i in range(N):
        for o, (k, j) in enumerate(options):
            reag, buf = (1, 2) if k == "A" else (2, 1)
            cost[i * len(options) + o] = wr * reag + wb * buf
    cost[VR], cost[VB] = wr, wb
    rows, lo, hi = [], [], []
    for i in range(N):
        rows.append({i * len(options) + o: 1.0 for o in range(len(options))})
        lo.append(1.0)
        hi.append(1.0)
    upper_c = target + kappa * res / 2
    lower_c = target - kappa * res / 2
    vsum = sum(volumes)
    # Vr + sum (C + U) V <= upper_c (Vr + Vb + sum V)  ->  (1 - u) Vr - u Vb + sum (C+U) V a <= u sum V
    r1 = {VR: 1 - upper_c, VB: -upper_c}
    r2 = {VR: 1 - lower_c, VB: -lower_c}
    for i, v in enumerate(volumes):
        for o, key in enumerate(options):
            c, gl, gu = table[key]
            r1[i * len(options) + o] = (c + gu) * v
            r2[i * len(options) + o] = (c - gl) * v
    rows += [r1, r2]
    lo += [-highspy.kHighsInf, lower_c * vsum]
    hi += [upper_c * vsum, highspy.kHighsInf]
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    lp = highspy.HighsLp()
    lp.num_col_ = nvar
    lp.col_cost_ = cost
    lp.col_lower_ = np.zeros(nvar)
    ub = np.ones(nvar)
    ub[VR] = ub[VB] = 64
    lp.col_upper_ = ub
    starts, index, value = [0], [], []
    for r in rows:
        for v, c in r.items():
            index.append(v)
            value.append(c)
        starts.append(len(index))
    lp.num_row_ = len(rows)
    lp.row_lower_ = np.array(lo)
    lp.row_upper_ = np.array(hi)
    lp.a_matrix_.format_ = highspy.MatrixFormat.kRowwise
    lp.a_matrix_.start_ = np.array(starts, dtype=np.int32)
    lp.a_matrix_.index_ = np.array(index, dtype=np.int32)
    lp.a_matrix_.value_ = np.array(value)
    lp.integrality_ = [highspy.HighsVarType.kInteger] * nvar
    h.passModel(lp)
    h.run()
    if h.modelStatusToString(h.getModelStatus()) != "Optimal":
        return None
    x = np.round(np.array(h.getSolution().col_value)).astype(int)
    choices = [options[o] for i in range(N) for o in range(len(options)) if x[i * len(options) + o]]
    return choices, int(x[VR]), int(x[VB])


def _zhong_graph(target, choices, volumes, vr, vb) -> Graph:
    g = Graph()
    parts = [_chain(g, k, j, whole=(v == 2)) for (k, j), v in zip(choices, volumes)]
    parts += [g.dispense(1) for _ in range(vr)] + [g.dispense(0) for _ in range(vb)]
    src = parts[0] if len(parts) == 1 else g.mix(*parts, split=False)
    g.output(src, target)
    return g


def _pos(g: Graph, eps: float, samples: int, rng) -> float:
    sim = Sim(g)
    out = g.outputs()[0]
    splits = sim.splits_of(out)
    deltas = {m: rng.uniform(-eps, eps, samples) for m in splits}
    err = np.abs(sim.evaluate(out, deltas, samples) - float(g.nodes[out].target))
    return float(np.mean(err <= 0.5 * STEP))


_TABLES: dict[float, dict] = {}


def zhong(target: Fraction, eps: float = 0.05, res: float = STEP, wr: float = 1.0, wb: float = 0.1,
          n_max: int = 5, kappas=(1.0, 1.1, 1.2, 1.3, 1.4, 1.5), samples: int = 2000,
          seed: int = 7) -> tuple[Graph, dict]:
    if eps not in _TABLES:
        _TABLES[eps] = _chain_bounds(eps)
    table = _TABLES[eps]
    rng = np.random.default_rng(seed)
    best = None
    tried = 0
    for kappa in kappas:
        for N in range(1, n_max + 1):
            for twos in range(N + 1):
                volumes = [2] * twos + [1] * (N - twos)
                sol = _ilp(float(target), res, kappa, volumes, table, wr, wb)
                tried += 1
                if sol is None:
                    continue
                choices, vr, vb = sol
                g = _zhong_graph(target, choices, volumes, vr, vb)
                c = g.counts()
                cost = wr * c["sample"] + wb * c["buffer"]
                pos = _pos(g, eps, samples, rng)
                if pos == 0:
                    continue
                amortised = cost / pos
                if best is None or amortised < best[0]:
                    best = (amortised, g, dict(kappa=kappa, chains=choices, volumes=volumes,
                                               vr=vr, vb=vb, pos=pos, ilps=tried))
    if best is None:
        raise ValueError(f"no Zhong design for {target}")
    best[2]["ilps"] = tried
    return best[1], best[2]
