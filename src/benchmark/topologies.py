"""Hardware connectivity graphs used in the routing benchmark (paper Fig. 3 and Fig. 6).

Seven hardware-grounded models plus four idealised reference topologies:

======  =====  =========================================================  ================
name    N      structure                                                  2Q error proxy
======  =====  =========================================================  ================
FC_1    98     all-to-all (trapped-ion, Helios-like)                      7.9e-4
FC_2    36     all-to-all (trapped-ion, Forte-like)                       4.0e-3
SC_1    105    tapered triangular lattice (Willow-like)                   3.3e-3
SC_2    53     staggered nearest-neighbour lattice (Sycamore-like)        6.0e-3
SC_3    127    heavy-hex (IBM Eagle snapshot, two couplers absent)       1.146e-2
SC_4    82     defected 7x12 rectangular grid (Ankaa-like)                1.94e-2
SC_5    32     sparse near-planar 4x8 brick lattice (generic proxy)       4.6e-2
SIM_L   n      1D nearest-neighbour chain                                 --
SIM_R   n      ring (periodic chain)                                      --
SIM_D   n      ladder (two-rail quasi-1D lattice)                         --
FC      n      fully connected reference                                  --
======  =====  =========================================================  ================

The SC_1, SC_2, SC_4 and SC_5 node/edge sets were reconstructed from the figure
in the paper (node and coupler positions extracted from the rendered graphs);
SC_3 is the public IBM Eagle coupling map with the two couplers that are absent
in the paper's figure removed (142 of 144 couplers, as in the FakeWashingtonV2
snapshot).  Native gate sets follow Sec. IV-A of the paper, with two caveats
documented at GATESETS: SC_4 uses a CX-type entangler by default, and the
reference topologies (no published gate set) use the CX-based set.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from itertools import combinations
from typing import Callable

import networkx as nx

# --------------------------------------------------------------------------------------
# Native gate sets (names of pytket OpTypes), paper Sec. IV-A.
#
# SC_4 is listed in the paper as {Rz, RX, ISWAP}.  pytket has no rebase to a
# parametrised ISWAP; its ISWAPMax rebase (CX -> 2 iSWAP + many 1q gates) makes the
# fully connected baseline ~5x deeper (973 vs the paper's 186 for dense n=32), whereas
# a CX-type entangler reproduces the paper's SC_4 baselines (190 vs 186, 3 layers per
# ZZ term, exactly like SC_3).  The default therefore uses {Rz, Rx, CX}; the literal
# iSWAP variant is available as SC_4_ISWAP_GATESET (``get_topology("SC_4", gateset=...)``).
# --------------------------------------------------------------------------------------
GATESETS: dict[str, frozenset[str]] = {
    "FC_1": frozenset({"Rz", "PhasedX", "ZZPhase"}),
    "FC_2": frozenset({"GPI", "GPI2", "ZZPhase"}),
    "SC_1": frozenset({"Rz", "PhasedX", "CZ"}),
    "SC_2": frozenset({"Rz", "PhasedX", "CZ"}),
    "SC_3": frozenset({"Rz", "SX", "X", "CX"}),
    "SC_4": frozenset({"Rz", "Rx", "CX"}),
    "SC_5": frozenset({"Rz", "SX", "ECR"}),
}
SC_4_ISWAP_GATESET: frozenset[str] = frozenset({"Rz", "Rx", "ISWAPMax"})
REFERENCE_GATESET: frozenset[str] = frozenset({"Rz", "SX", "X", "CX"})

# Effective-noise proxies p_eff(H): reported two-qubit gate error rates (paper Sec. IV-A).
TWO_QUBIT_ERROR: dict[str, float] = {
    "FC_1": 7.9e-4,
    "FC_2": 4.0e-3,
    "SC_1": 3.3e-3,
    "SC_2": 6.0e-3,
    "SC_3": 1.146e-2,
    "SC_4": 1.94e-2,
    "SC_5": 4.6e-2,
}

# Single-qubit gate errors of the devices the models follow.  The paper does not use them;
# they enter the error-weighted depth and the fidelity estimate (`compile.gate_metrics`).
#   FC_1  Quantinuum Helios data sheet, typical single-qubit infidelity 3e-5
#   FC_2  IonQ Forte, single-qubit randomized-benchmarking error about 0.02 %
#   SC_1  Willow spec sheet (error-correction chip): 0.035 %, next to 0.33 % for CZ
#   SC_2  Sycamore 2019, simultaneous operation: 0.16 %, next to 0.62 % two-qubit
#   SC_3  ibm_washington, median SX error 2.87e-4 in the snapshot of arXiv:2308.01427
#   SC_4  Ankaa-2, 99.86 % median single-qubit RB fidelity (8-qubit sublattice, arXiv:2410.05202)
#   SC_5  generic proxy without a device: a tenth of its two-qubit error
SINGLE_QUBIT_ERROR: dict[str, float] = {
    "FC_1": 3.0e-5,
    "FC_2": 2.0e-4,
    "SC_1": 3.5e-4,
    "SC_2": 1.6e-3,
    "SC_3": 2.9e-4,
    "SC_4": 1.4e-3,
    "SC_5": 4.6e-3,
}
# Ratio single-qubit / two-qubit error assumed for the reference topologies, which have no device.
REFERENCE_ERROR_RATIO = 0.1

DEVICE_NAMES = ["FC_1", "FC_2", "SC_1", "SC_2", "SC_3", "SC_4", "SC_5"]
REFERENCE_NAMES = ["FC", "SIM_L", "SIM_R", "SIM_D"]
ALL_NAMES = DEVICE_NAMES + REFERENCE_NAMES


@dataclass(frozen=True)
class Topology:
    """A hardware connectivity graph together with its compilation model."""

    name: str
    graph: nx.Graph  # nodes are 0..N-1, with a "pos" attribute for drawing
    gateset: frozenset[str]
    two_qubit_error: float | None
    description: str
    fully_connected: bool = False
    single_qubit_error: float | None = None

    @property
    def num_qubits(self) -> int:
        return self.graph.number_of_nodes()

    @property
    def error_ratio(self) -> float:
        """Single-qubit error in units of the two-qubit error (the weight of a
        single-qubit gate in the error-weighted depth)."""
        if self.single_qubit_error is None or self.two_qubit_error is None:
            return REFERENCE_ERROR_RATIO
        return self.single_qubit_error / self.two_qubit_error

    @property
    def edges(self) -> list[tuple[int, int]]:
        return [(int(u), int(v)) for u, v in self.graph.edges()]

    @property
    def positions(self) -> dict[int, tuple[float, float]]:
        return nx.get_node_attributes(self.graph, "pos")

    def fits(self, n: int) -> bool:
        return n <= self.num_qubits


def _from_coords(
    coords: list[tuple[float, float]],
    edges: list[tuple[tuple[float, float], tuple[float, float]]],
) -> nx.Graph:
    """Build an integer-labelled graph from 2D lattice coordinates."""
    index = {c: i for i, c in enumerate(coords)}
    g = nx.Graph()
    for c, i in index.items():
        g.add_node(i, pos=(float(c[0]), float(-c[1])))  # flip y so row 0 is on top
    for a, b in edges:
        g.add_edge(index[a], index[b])
    return g


# --------------------------------------------------------------------------------------
# Fully connected models
# --------------------------------------------------------------------------------------
def complete_graph(n: int) -> nx.Graph:
    g = nx.complete_graph(n)
    pos = nx.circular_layout(g)
    nx.set_node_attributes(g, {i: (float(p[0]), float(p[1])) for i, p in pos.items()}, "pos")
    return g


# --------------------------------------------------------------------------------------
# SC_1: 105-qubit tapered triangular lattice (Fig. 3c).
# Rows of a square lattice with horizontal, vertical and (+1,+1) diagonal couplers;
# the column range of each row is listed (inclusive).
# --------------------------------------------------------------------------------------
SC_1_ROWS: list[tuple[int, int]] = [
    (6, 8), (5, 8), (4, 10), (3, 10), (2, 12), (1, 12), (0, 14),
    (2, 13), (2, 12), (4, 11), (4, 10), (6, 9), (6, 8),
]


def sc1_graph() -> nx.Graph:
    nodes = [(x, y) for y, (lo, hi) in enumerate(SC_1_ROWS) for x in range(lo, hi + 1)]
    present = set(nodes)
    edges = []
    for x, y in nodes:
        for dx, dy in ((1, 0), (0, 1), (1, 1)):
            if (x + dx, y + dy) in present:
                edges.append(((x, y), (x + dx, y + dy)))
    return _from_coords(nodes, edges)


# --------------------------------------------------------------------------------------
# SC_2: 53-qubit staggered lattice (Fig. 3d).  The 54-site Sycamore checkerboard
# (9 rows x 12 columns, sites with r + c even) with the top-middle qubit removed.
# --------------------------------------------------------------------------------------
SC_2_MISSING = {(0, 6)}  # (row, col)


def sc2_graph() -> nx.Graph:
    nodes = [(c, r) for r in range(9) for c in range(12) if (r + c) % 2 == 0 and (r, c) not in SC_2_MISSING]
    present = set(nodes)
    edges = []
    for c, r in nodes:
        for dc in (-1, 1):
            if (c + dc, r + 1) in present:
                edges.append(((c, r), (c + dc, r + 1)))
    return _from_coords(nodes, edges)


# --------------------------------------------------------------------------------------
# SC_3: 127-qubit heavy-hex (IBM Eagle layout, e.g. ibm_washington / FakeWashingtonV2).
# The paper's figure lacks two of Eagle's 144 couplers: (8, 9) in the top row and
# (109, 114), the lower half of the bottom-left connector.  Both are removed here.
# --------------------------------------------------------------------------------------
SC_3_MISSING_EDGES = {(8, 9), (109, 114)}


def sc3_graph() -> nx.Graph:
    g = nx.Graph()
    # (first qubit index, first column, number of qubits) of the seven horizontal rows
    rows = [(0, 0, 14), (18, 0, 15), (37, 0, 15), (56, 0, 15), (75, 0, 15), (94, 0, 15), (113, 1, 14)]
    # connector qubits between row i and i+1 and the columns they attach to
    connectors = [(14, (0, 4, 8, 12)), (33, (2, 6, 10, 14)), (52, (0, 4, 8, 12)),
                  (71, (2, 6, 10, 14)), (90, (0, 4, 8, 12)), (109, (2, 6, 10, 14))]
    qubit_at: dict[tuple[int, int], int] = {}
    for r, (q0, c0, count) in enumerate(rows):
        for k in range(count):
            q = q0 + k
            qubit_at[(r, c0 + k)] = q
            g.add_node(q, pos=(float(c0 + k), float(-2 * r)))
            if k > 0:
                g.add_edge(q - 1, q)
    for r, (q0, cols) in enumerate(connectors):
        for k, c in enumerate(cols):
            q = q0 + k
            g.add_node(q, pos=(float(c), float(-2 * r - 1)))
            g.add_edge(qubit_at[(r, c)], q)
            g.add_edge(q, qubit_at[(r + 1, c)])
    assert g.number_of_nodes() == 127 and g.number_of_edges() == 144
    g.remove_edges_from(SC_3_MISSING_EDGES)
    return g


# --------------------------------------------------------------------------------------
# SC_4: 82-qubit defected 7x12 rectangular grid (Fig. 3f).
# Two qubits and three couplers are absent.
# --------------------------------------------------------------------------------------
SC_4_SHAPE = (7, 12)  # (rows, cols)
SC_4_MISSING_NODES = {(0, 5), (6, 5)}  # (row, col)
SC_4_MISSING_EDGES = {((1, 5), (2, 5)), ((3, 2), (4, 2)), ((6, 7), (6, 8))}  # (row, col) pairs


def sc4_graph() -> nx.Graph:
    rows, cols = SC_4_SHAPE
    nodes = [(c, r) for r in range(rows) for c in range(cols) if (r, c) not in SC_4_MISSING_NODES]
    present = set(nodes)
    missing = {tuple(sorted(e)) for e in SC_4_MISSING_EDGES}
    edges = []
    for c, r in nodes:
        for dc, dr in ((1, 0), (0, 1)):
            if (c + dc, r + dr) in present and tuple(sorted(((r, c), (r + dr, c + dc)))) not in missing:
                edges.append(((c, r), (c + dc, r + dr)))
    return _from_coords(nodes, edges)


# --------------------------------------------------------------------------------------
# SC_5: 32-qubit sparse near-planar lattice (Fig. 3g).  4 rows x 8 columns, every
# horizontal coupler present and vertical couplers in a brick (staggered) pattern.
# --------------------------------------------------------------------------------------
SC_5_SHAPE = (4, 8)


def sc5_graph() -> nx.Graph:
    rows, cols = SC_5_SHAPE
    nodes = [(c, r) for r in range(rows) for c in range(cols)]
    edges = []
    for r in range(rows):
        for c in range(cols - 1):
            edges.append(((c, r), (c + 1, r)))
    for r in range(rows - 1):
        for c in range(cols):
            if (c + r) % 2 == 1:  # rows 0->1 and 2->3 at odd columns, row 1->2 at even columns
                edges.append(((c, r), (c, r + 1)))
    return _from_coords(nodes, edges)


# --------------------------------------------------------------------------------------
# Reference topologies (Fig. 6), sized to the circuit.
# --------------------------------------------------------------------------------------
def line_graph(n: int) -> nx.Graph:
    g = nx.path_graph(n)
    nx.set_node_attributes(g, {i: (float(i), 0.0) for i in g}, "pos")
    return g


def ring_graph(n: int) -> nx.Graph:
    g = nx.cycle_graph(n) if n >= 3 else nx.path_graph(n)
    pos = nx.circular_layout(g)
    nx.set_node_attributes(g, {i: (float(p[0]), float(p[1])) for i, p in pos.items()}, "pos")
    return g


def ladder_graph(n: int) -> nx.Graph:
    """Two rails of ceil(n/2) nodes joined by rungs; for odd n the last node is dropped."""
    length = (n + 1) // 2
    g = nx.ladder_graph(length)  # nodes 0..L-1 top rail, L..2L-1 bottom rail
    if n % 2 == 1:
        g.remove_node(2 * length - 1)
    nx.set_node_attributes(g, {v: (float(v % length), float(-(v // length))) for v in g}, "pos")
    return g


# --------------------------------------------------------------------------------------
# Registry
# --------------------------------------------------------------------------------------
_DEVICE_BUILDERS: dict[str, Callable[[], nx.Graph]] = {
    "FC_1": lambda: complete_graph(98),
    "FC_2": lambda: complete_graph(36),
    "SC_1": sc1_graph,
    "SC_2": sc2_graph,
    "SC_3": sc3_graph,
    "SC_4": sc4_graph,
    "SC_5": sc5_graph,
}
_DESCRIPTIONS = {
    "FC_1": "98 qubits, all-to-all",
    "FC_2": "36 qubits, all-to-all",
    "SC_1": "105 qubits, tapered triangular lattice",
    "SC_2": "53 qubits, staggered nearest-neighbor lattice",
    "SC_3": "127 qubits, heavy-hex connectivity",
    "SC_4": "82 qubits, defected rectangular grid",
    "SC_5": "32 qubits, approx. sparse near-planar lattice",
    "FC": "fully connected reference",
    "SIM_L": "1D nearest-neighbor chain",
    "SIM_R": "ring, periodic 1D chain",
    "SIM_D": "ladder, quasi-1D two-rail lattice",
}
_REFERENCE_BUILDERS: dict[str, Callable[[int], nx.Graph]] = {
    "FC": complete_graph,
    "SIM_L": line_graph,
    "SIM_R": ring_graph,
    "SIM_D": ladder_graph,
}


@lru_cache(maxsize=None)
def get_topology(name: str, n: int | None = None, gateset: frozenset[str] | None = None) -> Topology:
    """Return the topology `name`.  Reference topologies need the qubit count `n`;
    `gateset` overrides the native gate set (e.g. SC_4_ISWAP_GATESET)."""
    if name in _DEVICE_BUILDERS:
        return Topology(
            name=name,
            graph=_DEVICE_BUILDERS[name](),
            gateset=gateset or GATESETS[name],
            two_qubit_error=TWO_QUBIT_ERROR[name],
            description=_DESCRIPTIONS[name],
            fully_connected=name.startswith("FC"),
            single_qubit_error=SINGLE_QUBIT_ERROR[name],
        )
    if name in _REFERENCE_BUILDERS:
        if n is None:
            raise ValueError(f"reference topology {name!r} needs a qubit count n")
        return Topology(
            name=name,
            graph=_REFERENCE_BUILDERS[name](n),
            gateset=gateset or REFERENCE_GATESET,
            two_qubit_error=None,
            description=_DESCRIPTIONS[name],
            fully_connected=(name == "FC"),
        )
    raise KeyError(f"unknown topology {name!r}; known: {ALL_NAMES}")


def device_topologies() -> list[Topology]:
    return [get_topology(name) for name in DEVICE_NAMES]


def summary() -> str:
    lines = [f"{'name':6s} {'qubits':>6s} {'edges':>6s} {'maxdeg':>6s}  {'p_eff':>8s}  description"]
    for name in DEVICE_NAMES:
        t = get_topology(name)
        deg = max(d for _, d in t.graph.degree())
        p = f"{t.two_qubit_error:.3e}" if t.two_qubit_error else "-"
        lines.append(f"{name:6s} {t.num_qubits:6d} {t.graph.number_of_edges():6d} {deg:6d}  {p:>8s}  {t.description}")
    return "\n".join(lines)


if __name__ == "__main__":
    print(summary())
