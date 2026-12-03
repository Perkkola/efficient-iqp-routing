"""IQP interaction patterns and circuit construction (paper Sec. IV-A).

All patterns are k=2 (pairwise) IQP instances

    U_IQP = H^{⊗n} exp(i Σ_s θ_s Z_s) H^{⊗n},   |s| ∈ {1, 2},

built as Qiskit circuits: a Hadamard layer, optional single-qubit Rz terms, one RZZ
gate per interaction edge (in the natural ordered-pair order), a Hadamard layer and
a computational-basis measurement (without a barrier: with a barrier pytket counts
one extra depth layer on some gate sets and the paper's baselines are not matched).

Patterns
--------
dense   all C(n, 2) pairs                                   (n=32 -> 496 terms)
sparse  Erdős–Rényi random subset of pairs with density 0.4 (n=32 -> ~198 terms)
local   nearest-neighbour pairs on a 1D chain               (n=32 -> 31 terms)
rhg     edges of a Raussendorf–Harrington–Goyal lattice;    n ∈ {18, 44, 90, 127}
        qubits sit on the edges and faces of an Lx×Ly×Lz block of cubic unit cells
        and two qubits interact when they are adjacent (each face qubit touches the
        four edge qubits bounding it), giving 4·(#faces) = O(n) interactions.
"""

from __future__ import annotations

from itertools import combinations, product

import networkx as nx
import numpy as np
from qiskit import QuantumCircuit

PATTERNS = ["dense", "sparse", "local", "rhg"]
SPARSE_DENSITY = 0.4

# RHG block sizes (unit cells per axis) realising the qubit counts used in the paper.
RHG_CELLS: dict[int, tuple[int, int, int]] = {18: (1, 1, 1), 44: (1, 1, 3), 90: (2, 2, 2), 127: (2, 2, 3)}
RHG_SIZES = sorted(RHG_CELLS)


# --------------------------------------------------------------------------------------
# Interaction edge sets
# --------------------------------------------------------------------------------------
def dense_interactions(n: int) -> list[tuple[int, int]]:
    return list(combinations(range(n), 2))


def sparse_interactions(n: int, density: float = SPARSE_DENSITY, seed: int | None = None) -> list[tuple[int, int]]:
    """Each of the C(n,2) pairs is included independently with probability `density`."""
    rng = np.random.default_rng(seed)
    return [(i, j) for i, j in combinations(range(n), 2) if rng.random() < density]


def local_interactions(n: int) -> list[tuple[int, int]]:
    return [(i, i + 1) for i in range(n - 1)]


def rhg_lattice(cells: tuple[int, int, int]) -> nx.Graph:
    """RHG cluster-state lattice on a block of `cells` cubic unit cells.

    Lattice points (x, y, z) ∈ [0, 2Lx]×[0, 2Ly]×[0, 2Lz] with exactly one odd
    coordinate are edge qubits, exactly two odd coordinates are face qubits; the
    remaining points (vertices and cube centres) carry no qubit.  Adjacent qubits
    (unit distance apart) interact.  Node labels are integers; the 3D coordinate
    is stored as the node attribute "coord".
    """
    lx, ly, lz = cells
    points = [
        p for p in product(range(2 * lx + 1), range(2 * ly + 1), range(2 * lz + 1))
        if sum(c % 2 for c in p) in (1, 2)
    ]
    index = {p: i for i, p in enumerate(points)}
    g = nx.Graph()
    for p, i in index.items():
        g.add_node(i, coord=p)
    for (x, y, z), i in index.items():
        for q in ((x + 1, y, z), (x, y + 1, z), (x, y, z + 1)):
            if q in index:
                g.add_edge(i, index[q])
    return g


def rhg_interactions(n: int) -> list[tuple[int, int]]:
    if n not in RHG_CELLS:
        raise ValueError(f"no RHG block with {n} qubits; valid sizes: {RHG_SIZES}")
    g = rhg_lattice(RHG_CELLS[n])
    assert g.number_of_nodes() == n
    return sorted(tuple(sorted(e)) for e in g.edges())


def interactions(pattern: str, n: int, seed: int | None = None) -> list[tuple[int, int]]:
    """Pairwise interaction list of `pattern` on n qubits (seed only matters for 'sparse')."""
    if pattern == "dense":
        return dense_interactions(n)
    if pattern == "sparse":
        return sparse_interactions(n, seed=seed)
    if pattern == "local":
        return local_interactions(n)
    if pattern == "rhg":
        return rhg_interactions(n)
    raise KeyError(f"unknown pattern {pattern!r}; known: {PATTERNS}")


def interaction_graph(pattern: str, n: int, seed: int | None = None) -> nx.Graph:
    g = nx.Graph()
    g.add_nodes_from(range(n))
    g.add_edges_from(interactions(pattern, n, seed))
    return g


# --------------------------------------------------------------------------------------
# Circuit construction
# --------------------------------------------------------------------------------------
def iqp_circuit(
    pattern: str,
    n: int,
    seed: int | None = None,
    single_qubit_terms: bool = False,
    measure: bool = True,
) -> QuantumCircuit:
    """Random-angle k=2 IQP circuit for `pattern` on n qubits.

    The random seed fixes both the sparse-pattern edge subset and the angles θ_s,
    which are drawn uniformly from [0, 2π).  Single-qubit Z terms are off by default:
    with them off the fully connected depths of the paper (66 dense, 36 local at
    n=32 on FC_1) are reproduced exactly, with them on each is one layer deeper.
    """
    edges = interactions(pattern, n, seed)
    rng = np.random.default_rng(None if seed is None else seed + 1_000_003)
    qc = QuantumCircuit(n, n if measure else 0, name=f"iqp_{pattern}_n{n}_s{seed}")
    qc.h(range(n))
    if single_qubit_terms:
        for q in range(n):
            qc.rz(float(rng.uniform(0, 2 * np.pi)), q)
    for i, j in edges:
        qc.rzz(float(rng.uniform(0, 2 * np.pi)), i, j)
    qc.h(range(n))
    if measure:
        qc.measure(range(n), range(n))
    return qc


def summary() -> str:
    rows = [f"{'pattern':8s} {'n':>4s} {'terms':>6s}"]
    for n in (32,):
        for p in ("dense", "sparse", "local"):
            rows.append(f"{p:8s} {n:4d} {len(interactions(p, n, seed=0)):6d}")
    for n in RHG_SIZES:
        rows.append(f"{'rhg':8s} {n:4d} {len(interactions('rhg', n)):6d}")
    return "\n".join(rows)


if __name__ == "__main__":
    print(summary())
