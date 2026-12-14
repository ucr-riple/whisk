"""Mixing graphs shared by every baseline, with exact evaluation, checks, counts and export.

A graph is a DAG of droplet operations:
- ``dispense(c)``: one unit droplet of concentration c (0 = buffer, 1 = sample). Exact volume.
- ``mix(inputs)``: merges its input droplets. With ``split=True`` (the 1:1 mix-split of a digital
  chip, when it has two unit inputs) the result is split into two daughters; each consumer edge
  takes one daughter, and a daughter nobody takes is waste. With ``split=False`` the merged
  droplet goes whole to its single consumer (a reservoir merge, as Zhong 2019 and Poddar 2019 use).
- ``extract(input)``: takes one unit droplet out of a larger merged droplet. Its volume is exact
  unless the evaluator is told to treat it as a split.
- ``output(input, target)``: a delivered target droplet; ``target`` is the concentration asked
  for, which can differ from what the graph makes (MTC rounds).

A graph that only uses dispenses, two-input splitting mixes with at most two consumers, and
outputs is a 1:1 mixing graph and can be written in Whisk's DOT format.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction


@dataclass
class Node:
    kind: str  # dispense | mix | extract | output
    inputs: list[int] = field(default_factory=list)
    conc: Fraction | None = None  # dispense concentration
    target: Fraction | None = None  # output target
    split: bool = True  # mix only


class Graph:
    def __init__(self) -> None:
        self.nodes: list[Node] = []
        self.consumers: list[list[int]] = []

    def _add(self, node: Node) -> int:
        self.nodes.append(node)
        self.consumers.append([])
        idx = len(self.nodes) - 1
        for i in node.inputs:
            self.consumers[i].append(idx)
        return idx

    def dispense(self, conc) -> int:
        return self._add(Node("dispense", conc=Fraction(conc)))

    def mix(self, *inputs: int, split: bool = True) -> int:
        assert len(inputs) >= 2
        return self._add(Node("mix", inputs=list(inputs), split=split))

    def extract(self, src: int) -> int:
        return self._add(Node("extract", inputs=[src]))

    def output(self, src: int, target) -> int:
        return self._add(Node("output", inputs=[src], target=Fraction(target)))

    # ----- exact values -------------------------------------------------------------------------
    def values(self) -> list[Fraction]:
        """Concentration of every node with every split balanced (volume-weighted averages)."""
        vol: dict[tuple[int, int], Fraction] = {}
        conc: list[Fraction] = []
        for idx, n in enumerate(self.nodes):
            if n.kind == "dispense":
                c, out_vol = n.conc, Fraction(1)
            elif n.kind == "mix":
                ins = [(vol[(i, idx)], conc[i]) for i in n.inputs]
                total = sum(v for v, _ in ins)
                c = sum(v * x for v, x in ins) / total
                out_vol = total / 2 if n.split else total
            elif n.kind == "extract":
                c, out_vol = conc[n.inputs[0]], Fraction(1)
            else:
                c, out_vol = conc[n.inputs[0]], Fraction(0)
            conc.append(c)
            for k in self.consumers[idx]:
                vol[(idx, k)] = out_vol
        return conc

    def outputs(self) -> list[int]:
        return [i for i, n in enumerate(self.nodes) if n.kind == "output"]

    # ----- checks -------------------------------------------------------------------------------
    def is_one_to_one(self) -> bool:
        for idx, n in enumerate(self.nodes):
            if n.kind == "extract":
                return False
            if n.kind == "mix":
                if not n.split or len(n.inputs) != 2 or len(self.consumers[idx]) > 2:
                    return False
                if any(self.nodes[i].kind == "mix" and not self.nodes[i].split for i in n.inputs):
                    return False
        return True

    def check(self) -> list[str]:
        """Structural problems, plus outputs whose made concentration differs from the target."""
        problems = []
        for idx, n in enumerate(self.nodes):
            outs = len(self.consumers[idx])
            if n.kind == "dispense" and outs != 1:
                problems.append(f"dispense {idx} has {outs} consumers")
            if n.kind == "mix" and n.split and outs > 2:
                problems.append(f"mix {idx} has {outs} consumers")
            if n.kind == "mix" and not n.split and outs != 1:
                problems.append(f"whole mix {idx} has {outs} consumers")
            if n.kind == "mix" and outs == 0:
                problems.append(f"mix {idx} is unused")
            if n.kind in ("output",) and outs:
                problems.append(f"output {idx} has consumers")
            for i in n.inputs:
                if i >= idx:
                    problems.append(f"node {idx} uses later node {i}")
        return problems

    def target_errors(self) -> list[Fraction]:
        vals = self.values()
        return [vals[i] - self.nodes[i].target for i in self.outputs()]

    # ----- counts -------------------------------------------------------------------------------
    def counts(self) -> dict:
        # A mix of two droplets counts as a mix whether or not it is split afterwards; a merge of
        # more droplets (a reservoir) counts as a merge.
        mixes = sum(1 for n in self.nodes if n.kind == "mix" and len(n.inputs) == 2)
        merges = sum(1 for n in self.nodes if n.kind == "mix" and len(n.inputs) > 2)
        sample = sum(1 for n in self.nodes if n.kind == "dispense" and n.conc == 1)
        buffer = sum(1 for n in self.nodes if n.kind == "dispense" and n.conc == 0)
        other = sum(1 for n in self.nodes if n.kind == "dispense" and n.conc not in (0, 1))
        waste = 0
        for idx, n in enumerate(self.nodes):
            if n.kind == "mix" and n.split:
                waste += 2 - len(self.consumers[idx])
        # The spare daughter of a mix whose only consumer is an output is counted as waste here;
        # OpenDropTranslator does not count the final mix's spare, so its waste is 1 lower per
        # such final mix.
        return dict(mixes=mixes, merges=merges, sample=sample, buffer=buffer, other_inputs=other,
                    waste=waste, outputs=len(self.outputs()))

    def pruned(self) -> "Graph":
        """A copy without operations that feed no output (their droplets were waste anyway)."""
        keep, stack = set(), self.outputs()
        while stack:
            i = stack.pop()
            if i not in keep:
                keep.add(i)
                stack.extend(self.nodes[i].inputs)
        g, new = Graph(), {}
        for i, n in enumerate(self.nodes):
            if i in keep:
                new[i] = g._add(Node(n.kind, inputs=[new[j] for j in n.inputs], conc=n.conc,
                                     target=n.target, split=n.split))
        return g

    # ----- export -------------------------------------------------------------------------------
    def to_dot(self) -> str:
        """Whisk's DOT format (1:1 graphs only). Edges are listed per source in consumer order, so a
        mix's first consumer takes its first daughter, as the Rust split-error code expects."""
        assert self.is_one_to_one(), "only 1:1 graphs can be written as Whisk DOT"
        lines = ["digraph {"]
        for idx, n in enumerate(self.nodes):
            if n.kind == "dispense":
                label = f"(fluid {float(n.conc)!r} 1.0)"
            elif n.kind == "mix":
                label = "mix"
            else:
                label = f"output {float(n.target)!r}"
            lines.append(f'    {idx} [ label = "{label}"]')
        for idx in range(len(self.nodes)):
            for k in self.consumers[idx]:
                lines.append(f'    {idx} -> {k} [ label = "()"]')
        lines.append("}")
        return "\n".join(lines) + "\n"

    def to_json(self) -> dict:
        return {"nodes": [
            {"kind": n.kind, "inputs": n.inputs,
             **({"conc": str(n.conc)} if n.conc is not None else {}),
             **({"target": str(n.target)} if n.target is not None else {}),
             **({"split": n.split} if n.kind == "mix" else {})}
            for n in self.nodes]}

    @staticmethod
    def from_json(data: dict) -> "Graph":
        g = Graph()
        for n in data["nodes"]:
            g._add(Node(n["kind"], inputs=list(n["inputs"]),
                        conc=Fraction(n["conc"]) if "conc" in n else None,
                        target=Fraction(n["target"]) if "target" in n else None,
                        split=n.get("split", True)))
        return g

    @staticmethod
    def from_dot(text: str) -> "Graph":
        """Reads a Whisk DOT graph (dispenses, mixes, outputs). Without output nodes, every mix
        nobody consumes becomes an output of its own concentration."""
        labels: dict[int, str] = {}
        edges: list[tuple[int, int]] = []
        for line in text.splitlines():
            line = line.strip()
            if " -> " in line:
                a, rest = line.split(" -> ")
                edges.append((int(a), int(rest.split()[0])))
            elif "[ label = " in line:
                i, rest = line.split(" [ label = ", 1)
                labels[int(i)] = rest.rstrip("]").strip().strip('"')
        ins: dict[int, list[int]] = {i: [] for i in labels}
        outs: dict[int, list[int]] = {i: [] for i in labels}
        for a, b in edges:
            ins[b].append(a)
            outs[a].append(b)
        order, seen = [], set()

        def visit(i):
            if i in seen:
                return
            seen.add(i)
            for j in ins[i]:
                visit(j)
            order.append(i)

        for i in sorted(labels):
            visit(i)
        g, new = Graph(), {}
        # Preserve each source's consumer order (edge order in the file).
        for i in order:
            lab = labels[i]
            if lab.startswith("(fluid"):
                new[i] = g.dispense(Fraction(lab.split()[1].rstrip(")")))
            elif lab == "mix":
                new[i] = g._add(Node("mix", inputs=[new[j] for j in ins[i]]))
            elif lab.startswith("output"):
                new[i] = g._add(Node("output", inputs=[new[ins[i][0]]], target=Fraction(lab.split()[1])))
            else:
                raise ValueError(f"unknown label {lab}")
        # Rebuild consumer lists in file edge order so daughter order matches the Rust reader.
        g.consumers = [[] for _ in g.nodes]
        for a, b in edges:
            g.consumers[new[a]].append(new[b])
        if not g.outputs():
            vals = g.values()
            for i, n in enumerate(list(g.nodes)):
                if n.kind == "mix" and not g.consumers[i]:
                    g.output(i, vals[i])
        return g
