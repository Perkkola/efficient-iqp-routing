"""Architecture-aware phase polynomial synthesis (Meijer-van de Griend & Duncan,
"Architecture-Aware Synthesis of Phase Polynomials for NISQ Devices", QPL 2022,
arXiv:2004.06052), Figure 1 and Appendix A.

The phase polynomial is a matrix P whose columns are the parities to realise
(sets of wires) with an angle each.  Placing CNOT(control, target) on the
frontier is the row operation  row[control] += row[target]; a column reduced to
a single wire is realised by an Rz on that wire and removed.  The recursion
picks a non-cutting vertex of the (induced) architecture graph whose row has the
most ones or zeroes, splits the columns on it, recurses on the zero part without
that vertex, and clears the one part through the vertex's neighbours.

Differences from the paper: ReduceColumns runs at the start of every step (a
column can become trivial through CNOTs placed in a sibling branch), and the
final basis transform is not synthesised.  For the IQP use the transform is free
(see `phase_polynomial.common`); for a general phase polynomial append a routed
CNOT synthesis of A·P'^{-1} (Steiner-Gauss) to the returned ops.

    ops = aa_gray_synth(graph, {col: {wires}}, {col: angle})
"""

from __future__ import annotations

import networkx as nx

Op = tuple


def non_cutting_vertices(graph: nx.Graph, qubits: set[int]) -> list[int]:
    """Vertices of the induced subgraph whose removal keeps it connected."""
    h = graph.subgraph(qubits)
    if h.number_of_nodes() <= 2:
        return sorted(h.nodes)
    cut = set(nx.articulation_points(h))
    return sorted(v for v in h.nodes if v not in cut)


def aa_gray_synth(graph: nx.Graph, columns: dict[int, set[int]], angles: dict[int, float]) -> list[Op]:
    P = {c: set(s) for c, s in columns.items()}
    ops: list[Op] = []

    def reduce_columns(cols: list[int]) -> list[int]:
        keep = []
        for c in cols:
            if c in P and len(P[c]) == 1:
                ops.append(("rz", next(iter(P[c])), angles[c]))
                del P[c]
            elif c in P:
                keep.append(c)
        return keep

    def place_cnot(control: int, target: int) -> None:
        ops.append(("cx", control, target))
        for s in P.values():
            if target in s:
                s ^= {control}

    def split(cols: list[int], row: int) -> tuple[list[int], list[int]]:
        return [c for c in cols if row not in P[c]], [c for c in cols if row in P[c]]

    def base_step(cols: list[int], qubits: set[int]) -> None:
        cols = reduce_columns(cols)
        if not qubits or not cols:
            return
        rows = non_cutting_vertices(graph, qubits)
        chosen = max(rows, key=lambda r: (max(sum(1 for c in cols if r in P[c]),
                                              sum(1 for c in cols if r not in P[c])), -r))
        cols0, cols1 = split(cols, chosen)
        base_step(cols0, qubits - {chosen})
        ones_step(cols1, qubits, chosen)

    def ones_step(cols: list[int], qubits: set[int], chosen: int) -> None:
        cols = reduce_columns(cols)
        if not cols:
            return
        neighbours = [q for q in graph[chosen] if q in qubits]
        if not neighbours:
            raise RuntimeError("induced subgraph disconnected: no neighbour to clear through")
        n_ = max(neighbours, key=lambda q: (sum(1 for c in cols if q in P[c]), -q))
        if any(n_ in P[c] for c in cols):
            place_cnot(chosen, n_)
            cols = reduce_columns(cols)
        else:
            place_cnot(n_, chosen)
            place_cnot(chosen, n_)
        cols0, cols1 = split(cols, chosen)
        base_step(cols0, qubits - {chosen})
        ones_step(cols1, qubits, chosen)

    base_step(list(P), set(graph.nodes))
    assert not P, "columns left unsynthesised"
    return ops
