"""Bit-scanning, RSM, MTC and REMIA (single and multi-target), restricted to dilution: a sample
(concentration 1) diluted with buffer (0) by 1:1 mix-splits, targets a / 2**d.

References (all in the Sample Preparation bibliography):
- BS / twoWayMix: Thies et al., Natural Computing 2008 (as described in Mitra TCAD 2014 and
  Poddar TCAD 2019).
- RSM: Hsieh, Ho and Chakrabarty, TCAD 2012. With two reagents its ratio decomposition reduces to
  the bit-scanning recursion for each target; its mixing graph is the union of the targets' graphs,
  so identical intermediate concentrations are shared. A shared mix has two daughters, so a
  concentration needed k times takes ceil(k / 2) mixes. This reproduces RSM's numbers in Mitra's
  worked example (8 steps, 5 sample, 4 buffer for 5/16, 11/16, 14/16).
- MTC: Mitra et al., TCAD 2014. One mix-split chain, no storage: start from a buffer droplet and
  walk the dilution graph D(2, n) (each step mixes the current droplet with sample or buffer); a
  target's spare daughter is delivered when the walk is at that target. The visiting order solves
  an asymmetric TSP over shortest-path distances. D(2, n) drops the lowest bit at each step, so the
  delivered droplet can be up to 1/2**n above its target; we keep the exact values and report it.
- REMIA-H: Liu, Chiang and Huang, TCAD 2015 (journal version of Huang ICCAD 2012). A skewed
  interpolated dilution tree per target whose leaves are powers of 1/2, then a Huffman-like
  exponential dilution forest that makes those leaves. The multi-target extension shares one heap
  of leaves across targets; it reproduces REMIA's numbers in Mitra's example (9, 5, 4).
"""

from __future__ import annotations

import heapq
import itertools
from collections import deque
from fractions import Fraction

from graph import Graph


# ----- shared helpers ---------------------------------------------------------------------------

class Droplets:
    """Daughters of each concentration still free, built on demand from a recipe."""

    def __init__(self, g: Graph, recipe):
        self.g = g
        self.recipe = recipe  # concentration -> (parent, parent), each a Fraction
        self.free: dict[Fraction, deque[int]] = {}

    def take(self, c: Fraction) -> int:
        if c in (0, 1):
            return self.g.dispense(c)
        q = self.free.setdefault(c, deque())
        if not q:
            a, b = self.recipe(c)
            m = self.g.mix(self.take(a), self.take(b))
            q.extend([m, m])
        return q.popleft()


def bs_parents(c: Fraction) -> tuple[Fraction, Fraction]:
    """Bit-scanning: c = (p + b) / 2 with b the most significant bit, so p = 2c - b."""
    if c == Fraction(1, 2):
        return Fraction(1), Fraction(0)
    b = Fraction(1) if c > Fraction(1, 2) else Fraction(0)
    return 2 * c - b, b


# ----- BS and RSM ------------------------------------------------------------------------------

def bit_scanning(targets: list[Fraction]) -> Graph:
    """Repeated twoWayMix: an independent chain per target, nothing shared."""
    g = Graph()
    for t in targets:
        g.output(Droplets(g, bs_parents).take(t), t)
    return g


def rsm(targets: list[Fraction]) -> Graph:
    """RSM for dilution: the union of the bit-scanning graphs, identical concentrations shared."""
    g = Graph()
    pool = Droplets(g, bs_parents)
    # Request deeper targets first so a shared intermediate is made once for all its users.
    for t in sorted(targets, key=lambda c: -c.denominator):
        g.output(pool.take(t), t)
    return g


# ----- MTC -------------------------------------------------------------------------------------

def _dilution_graph_paths(n: int):
    """All-pairs shortest paths in D(2, n): node x goes to (b << (n-1)) | (x >> 1)."""
    size = 1 << n

    def succ(x):
        return [(x >> 1, 0), ((1 << (n - 1)) | (x >> 1), 1)]

    dist, prev = {}, {}
    for s in range(size):
        d, p = {s: 0}, {s: None}
        q = deque([s])
        while q:
            x = q.popleft()
            for y, b in succ(x):
                if y not in d:
                    d[y], p[y] = d[x] + 1, (x, b)
                    q.append(y)
        dist[s], prev[s] = d, p
    return dist, prev


_PATHS: dict[int, tuple] = {}


def _paths(n):
    if n not in _PATHS:
        _PATHS[n] = _dilution_graph_paths(n)
    return _PATHS[n]


def _bits_between(prev, s, t):
    """Bits (sample = 1, buffer = 0) along the shortest path s -> t, in order."""
    if s == t:
        return []
    bits, x = [], t
    while x != s:
        x, b = prev[s][x]
        bits.append(b)
    return bits[::-1]


def _atsp_path(dist, nodes: list[int]) -> list[int]:
    """Cheapest path from 0 through every node (exact Held-Karp up to 13 nodes, else nearest
    neighbour plus or-opt). The paper uses Lin-Kernighan on the cycle; an exact path is no worse."""
    k = len(nodes)
    if k <= 13:
        best = {}
        for i, v in enumerate(nodes):
            best[(1 << i, i)] = (dist[0][v], None)
        for mask in range(1, 1 << k):
            for i in range(k):
                if (mask >> i) & 1 and (mask, i) in best:
                    cost = best[(mask, i)][0]
                    for j in range(k):
                        if not (mask >> j) & 1:
                            key = (mask | 1 << j, j)
                            c = cost + dist[nodes[i]][nodes[j]]
                            if key not in best or c < best[key][0]:
                                best[key] = (c, i)
        full = (1 << k) - 1
        last = min(range(k), key=lambda i: best[(full, i)][0])
        order, mask = [], full
        while last is not None:
            order.append(nodes[last])
            _, p = best[(mask, last)]
            mask ^= 1 << last
            last = p
        return order[::-1]
    # Heuristic for large sets.
    left, order, cur = set(nodes), [], 0
    while left:
        nxt = min(left, key=lambda v: (dist[cur][v], v))
        order.append(nxt)
        left.remove(nxt)
        cur = nxt

    def cost(o):
        return dist[0][o[0]] + sum(dist[a][b] for a, b in zip(o, o[1:]))

    improved = True
    while improved:
        improved = False
        for i in range(len(order)):
            for j in range(len(order)):
                if i == j:
                    continue
                o = order[:i] + order[i + 1:]
                o.insert(j, order[i])
                if cost(o) < cost(order):
                    order, improved = o, True
    return order


def mtc(targets: list[Fraction], n: int = 8) -> Graph:
    dist, prev = _paths(n)
    nums = sorted({int(t * (1 << n)) for t in targets})
    assert all(Fraction(x, 1 << n) in targets for x in nums)
    order = _atsp_path(dist, nums)
    g = Graph()
    cur = g.dispense(0)  # the walk starts from a buffer droplet
    pos = 0
    for x in order:
        for b in _bits_between(prev, pos, x):
            cur = g.mix(cur, g.dispense(b))
        # cur is a mix (x != 0); its spare daughter is delivered, the other continues.
        g.output(cur, Fraction(x, 1 << n))
        pos = x
    return g


# ----- REMIA -----------------------------------------------------------------------------------

def _is_pcv(c: Fraction) -> bool:
    return c.numerator == 1 and (c.denominator & (c.denominator - 1)) == 0


def _idt_leaves(c: Fraction) -> list[tuple[Fraction, Fraction]]:
    """REMIA-H skewed tree: [(left leaf, parent value)] from the root down, plus the last right
    leaf. Each step: left = twice the most significant set bit of c, right = 2c - left."""
    steps = []
    while not _is_pcv(c) and c != 1:
        msb = Fraction(1, 1 << (c.denominator.bit_length() - 1))
        while msb * 2 <= c:
            msb *= 2
        left = 2 * msb
        right = 2 * c - left
        steps.append((left, c))
        c = right
    return steps, c


def remia(targets: list[Fraction], shared: bool = True) -> Graph:
    """REMIA-H; ``shared`` is the multi-target extension (one heap of leaves for all targets)."""
    g = Graph()
    groups = [targets] if shared else [[t] for t in targets]
    for group in groups:
        trees = [_idt_leaves(t) for t in group]
        leaves = [leaf for steps, last in trees for leaf in [l for l, _ in steps] + [last]]
        # Exponential dilution forest (Fig. 9): returns, for each leaf value, a queue of droplets.
        counter = itertools.count()
        heap = [(v, next(counter), ("leaf", v)) for v in leaves]
        heapq.heapify(heap)
        children: dict[int, list] = {}
        roots = []
        nodes = {}
        while heap:
            v, i, x = heapq.heappop(heap)
            nodes[i] = (v, x)
            if v == 1:
                roots.append(i)
                continue
            z = next(counter)
            kids = [i]
            if heap and heap[0][0] == v:
                _, j, y = heapq.heappop(heap)
                nodes[j] = (v, y)
                kids.append(j)
            children[z] = kids
            heapq.heappush(heap, (2 * v, z, ("edt", 2 * v)))
        # Materialise: a root is a sample dispense; a branch dilutes its droplet with buffer and
        # hands the two daughters to its children.
        leaf_drops: dict[Fraction, deque[int]] = {}

        def make(i, droplet):
            v, x = nodes[i]
            if x[0] == "leaf":
                leaf_drops.setdefault(v, deque()).append(droplet)
                return
            m = g.mix(droplet, g.dispense(0))
            for kid in children[i]:
                make(kid, m)

        for r in roots:
            make(r, g.dispense(1))
        # Interpolated dilution trees, bottom-up.
        for t, (steps, last) in zip(group, trees):
            cur = leaf_drops[last].popleft()
            for left, value in reversed(steps):
                cur = g.mix(leaf_drops[left].popleft(), cur)
            if g.nodes[cur].kind == "dispense":  # impossible for 0 < t < 1, kept for safety
                raise ValueError("target is an input")
            g.output(cur, t)
    return g
