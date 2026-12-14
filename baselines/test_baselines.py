"""Checks the baselines against the worked examples in their papers. Run: python test_baselines.py"""

from fractions import Fraction as F

import classic
import nfm
import robust
from graph import Graph
from splitsim import measure


def counts(g):
    c = g.counts()
    return c["mixes"], c["sample"], c["buffer"]


def test_mitra_example():
    # Mitra et al., TCAD 2014, Section III-B4 / Fig. 6: targets 5/16, 11/16, 14/16, one droplet each.
    # Paper: RTWM 11 steps, 8 sample, 6 buffer; REMIA 9, 5, 4; RSM 8, 5, 4; MTC 6, 4, 3.
    t = [F(5, 16), F(11, 16), F(14, 16)]
    assert counts(classic.bit_scanning(t)) == (11, 8, 6)
    assert counts(classic.remia(t)) == (9, 5, 4)
    assert counts(classic.rsm(t)) == (8, 5, 4)
    g = classic.mtc(t, 4)
    assert counts(g) == (6, 4, 3)
    # MTC's dilution graph rounds down: two of the three are delivered high (by 1/32 and 3/64).
    assert sorted(g.target_errors()) == [0, F(1, 32), F(3, 64)]


def test_xnfm_example():
    # Fan et al., VLSI-DAT 2019, Fig. 1: d = 2, targets 1, 2, 3 (over 4), one droplet each, sample
    # cost 1: NFM uses 3 sample and 3 buffer; one extra layer saves one of each.
    t = [F(1, 4), F(2, 4), F(3, 4)]
    g0, _ = nfm.solve(t, d=2, extra=0)
    g1, _ = nfm.solve(t, d=2, extra=1)
    assert (g0.counts()["sample"], g0.counts()["buffer"]) == (3, 3)
    assert (g1.counts()["sample"], g1.counts()["buffer"]) == (2, 2)
    for g in (g0, g1):
        assert not g.check() and all(e == 0 for e in g.target_errors())


def test_error_oblivious_example():
    # Poddar et al., TCAD 2019, Example 7: 25/128 at 7% split error, tolerance 0.5/128: the
    # largest noncritical set is {O1, O2, O3} (the paper notes {O1, O2, O4} also exists).
    assert robust.noncritical_steps(F(25, 128), 0.07, 0.5 / 128) in ([1, 2, 3], [1, 2, 4])
    # The construction meets its tolerance at its design error.
    for a in (25, 51, 151, 203):
        g = robust.error_oblivious(F(a, 256), eps=0.05)
        assert not g.check()
        assert measure(g, eps=0.05)[0]["worst_steps"] <= 0.5 + 1e-9


def test_remia_tree():
    # Liu et al., TCAD 2015, Fig. 7: REMIA-H's tree for 607/1024 has 7 leaves (one per set bit).
    steps, last = classic._idt_leaves(F(607, 1024))
    assert len(steps) + 1 == 7


def test_round_trip():
    g = classic.rsm([F(5, 16), F(11, 16)])
    h = Graph.from_dot(g.to_dot())
    assert counts(g) == counts(h) and h.target_errors() == g.target_errors()


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            f()
            print("ok", name)
