"""Split-error evaluation for any baseline graph, including reservoir merges.

Same model as fluido-regularization/src/split_error.rs (Poddar et al., TCAD 2019): a splitting
mix of total volume V gives its first consumer V/2 (1 + delta) and its second V/2 (1 - delta),
|delta| <= epsilon; concentrations are volume-weighted averages; dispenses are exact. A mix whose
two daughters go to the same consumer recombines them, so its delta does not matter. Extensions
for the robustness baselines: a mix with ``split=False`` hands its whole volume on, and an
``extract`` takes a unit droplet, exactly or (``extract_error=True``) off by its own delta.

Errors are measured against each output's *target*, so a graph that rounds (MTC) carries its
rounding error into every number here. ``offset`` reports that rounding alone.

- worst case: the largest |error| over every delta in [-epsilon, epsilon]. Exact by trying every
  corner when at most 20 deltas matter (the concentration is monotone in each delta, see the Rust
  module), otherwise a local search from the gradient's corner, which gives a lower bound.
- Monte Carlo: every delta drawn independently from the measured bias distribution (Song et al.,
  SASIMI 2019, via Yoshida and Yamashita, IEICE 2023, Table 1) with a random sign.
"""

from __future__ import annotations

import numpy as np

from graph import Graph

STEP = 1.0 / 256.0
EXACT_LIMIT = 20
CHUNK = 1 << 16
MEASURED_SPLIT_BIAS = [(0.00, 49_502), (0.01, 32_256), (0.02, 13_692), (0.03, 3_784),
                       (0.04, 682), (0.05, 78), (0.06, 6)]


class Sim:
    def __init__(self, g: Graph, extract_error: bool = False):
        self.g = g
        self.extract_error = extract_error
        self.n = len(g.nodes)
        self.conc0 = [float(c) for c in g.values()]

    def _random(self, idx: int) -> bool:
        """Whether node idx carries a delta that can matter."""
        n = self.g.nodes[idx]
        cons = self.g.consumers[idx]
        if n.kind == "mix" and n.split:
            return not (len(cons) == 2 and cons[0] == cons[1])
        return n.kind == "extract" and self.extract_error

    def ancestors(self, idx: int) -> list[int]:
        seen, stack = {idx}, [idx]
        while stack:
            for j in self.g.nodes[stack.pop()].inputs:
                if j not in seen:
                    seen.add(j)
                    stack.append(j)
        return sorted(seen)

    def splits_of(self, out: int) -> list[int]:
        producer = self.g.nodes[out].inputs[0]
        return [i for i in self.ancestors(producer) if i != producer and self._random(i)]

    def evaluate(self, out: int, deltas: dict[int, np.ndarray], size: int) -> np.ndarray:
        """Concentration of output ``out`` for ``size`` delta assignments."""
        g = self.g
        nodes = self.ancestors(g.nodes[out].inputs[0])
        conc: dict[int, np.ndarray] = {}
        vol: dict[tuple[int, int], np.ndarray] = {}
        one = np.ones(size)
        for idx in nodes:
            n = g.nodes[idx]
            if n.kind == "dispense":
                c, base = np.full(size, float(n.conc)), one
            elif n.kind == "mix":
                total = np.zeros(size)
                amount = np.zeros(size)
                # vol holds the summed volume each source sends here, so visit each source once
                # even when both daughters of one mix come in.
                for i in dict.fromkeys(n.inputs):
                    total = total + vol[(i, idx)]
                    amount = amount + vol[(i, idx)] * conc[i]
                c = amount / total
                base = total / 2 if n.split else total
            else:  # extract, output
                c, base = conc[n.inputs[0]], one
            conc[idx] = c
            d = deltas.get(idx)
            for k, j in enumerate(g.consumers[idx]):
                if n.kind == "mix" and n.split and d is not None:
                    v = base * (1.0 + (d if k == 0 else -d))
                elif n.kind == "extract" and d is not None:
                    v = base * (1.0 + d)
                else:
                    v = base
                vol[(idx, j)] = vol[(idx, j)] + v if (idx, j) in vol else v
        return conc[g.nodes[out].inputs[0]]

    def worst(self, out: int, eps: float) -> dict:
        target = float(self.g.nodes[out].target)
        splits = self.splits_of(out)
        k = len(splits)
        grad = self.gradient(out, splits)
        if k <= EXACT_LIMIT:
            worst = 0.0
            total = 1 << k
            for start in range(0, total, CHUNK):
                idx = np.arange(start, min(total, start + CHUNK), dtype=np.int64)
                deltas = {m: np.where((idx >> b) & 1, eps, -eps) for b, m in enumerate(splits)}
                c = self.evaluate(out, deltas, len(idx)) if k else self.evaluate(out, {}, 1)
                worst = max(worst, float(np.max(np.abs(c - target))))
            exact = True
        else:
            worst = 0.0
            for sign in (1.0, -1.0):
                cur = np.array([eps if sign * gv >= 0 else -eps for gv in grad])
                cur_err = self._err_at(out, splits, cur[None, :], target)[0]
                while True:
                    flips = np.repeat(cur[None, :], k, axis=0)
                    flips[np.arange(k), np.arange(k)] *= -1
                    errs = self._err_at(out, splits, flips, target)
                    best = int(np.argmax(errs))
                    if errs[best] > cur_err + 1e-15:
                        cur, cur_err = flips[best], errs[best]
                    else:
                        break
                worst = max(worst, cur_err)
            exact = False
        return dict(splits=k, worst=worst, exact=exact, l1=float(np.sum(np.abs(grad))),
                    l2=float(np.sqrt(np.sum(grad ** 2))))

    def _err_at(self, out, splits, matrix, target):
        deltas = {m: matrix[:, i] for i, m in enumerate(splits)}
        return np.abs(self.evaluate(out, deltas, matrix.shape[0]) - target)

    def gradient(self, out: int, splits: list[int], h: float = 1e-6) -> np.ndarray:
        k = len(splits)
        if not k:
            return np.zeros(0)
        m = np.zeros((2 * k, k))
        m[np.arange(k), np.arange(k)] = h
        m[k + np.arange(k), np.arange(k)] = -h
        deltas = {s: m[:, i] for i, s in enumerate(splits)}
        c = self.evaluate(out, deltas, 2 * k)
        return (c[:k] - c[k:]) / (2 * h)

    def monte_carlo(self, out: int, samples: int = 20_000, seed: int = 1,
                    bias=MEASURED_SPLIT_BIAS) -> dict:
        target = float(self.g.nodes[out].target)
        splits = self.splits_of(out)
        rng = np.random.default_rng(seed)
        values = np.array([b for b, _ in bias])
        weights = np.array([w for _, w in bias], dtype=float)
        weights /= weights.sum()
        deltas = {m: rng.choice(values, size=samples, p=weights) * rng.choice([-1.0, 1.0], size=samples)
                  for m in splits}
        err = np.abs(self.evaluate(out, deltas, samples) - target)
        return dict(mean=float(err.mean()), within=float(np.mean(err < 0.5 * STEP)))

    def offset(self, out: int) -> float:
        producer = self.g.nodes[out].inputs[0]
        return abs(self.conc0[producer] - float(self.g.nodes[out].target))


def measure(g: Graph, eps: float = 0.05, extract_error: bool = False, samples: int = 20_000) -> list[dict]:
    sim = Sim(g, extract_error)
    rows = []
    for out in g.outputs():
        w = sim.worst(out, eps)
        mc = sim.monte_carlo(out, samples)
        rows.append(dict(target=float(g.nodes[out].target), offset_steps=sim.offset(out) / STEP,
                         splits=w["splits"], worst_steps=w["worst"] / STEP, exact=w["exact"],
                         robust=w["worst"] < 0.5 * STEP, l1=w["l1"], l2=w["l2"],
                         mean_steps=mc["mean"] / STEP, within_half=mc["within"]))
    return rows
