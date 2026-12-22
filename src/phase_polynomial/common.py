"""Shared machinery for synthesising the diagonal layer of an IQP circuit as a
phase polynomial on a device.

A k=2 IQP layer exp(-i Σ θ_ab Z_a Z_b / 2) is the phase polynomial
f(x) = Σ θ_ab (x_a ⊕ x_b): one parity per edge of the interaction graph.  A
CNOT+Rz circuit implements it once every edge parity has appeared on some wire
and received its Rz.  The linear basis transform the CNOTs leave behind never
has to be undone: a CNOT circuit U_A in front of the final Hadamard layer is a
CNOT circuit U_{A^{-T}} behind it, i.e. an F2-linear relabelling of the measured
bitstrings (`verify_network` checks this).  So every method here stops at its
last Rz, which saves the usual basis-restoration cost.

Circuits are handled as plain op lists on physical qubit indices:
    ("cx", control, target)   ("swap", a, b)   ("rz", qubit, angle)
"""

from __future__ import annotations

import math
from itertools import combinations

import networkx as nx
import numpy as np
from qiskit import QuantumCircuit, qasm2
from qiskit.transpiler import CouplingMap, PassManager, generate_preset_pass_manager
from qiskit.transpiler.passes import VF2Layout
from qiskit.transpiler.passes.layout.vf2_layout import VF2LayoutStopReason
from pytket import OpType
from pytket.predicates import CompilationUnit

from benchmark.compile import VF2_CALL_LIMIT, gate_metrics, mapping_pass, rebase_pass, to_pytket, with_suffix
from benchmark.interactions import iqp_circuit
from benchmark.topologies import Topology

Pair = tuple[int, int]
Op = tuple

# --------------------------------------------------------------------------- instances


def pattern_angles(qc: QuantumCircuit) -> dict[Pair, float]:
    angles: dict[Pair, float] = {}
    for inst in qc.data:
        if inst.operation.name == "rzz":
            a, b = (qc.find_bit(q).index for q in inst.qubits)
            angles[(min(a, b), max(a, b))] = float(inst.operation.params[0])
    return angles


def instance(pattern: str, n: int, seed: int) -> tuple[QuantumCircuit, dict[Pair, float]]:
    qc = iqp_circuit(pattern, n, seed)
    return qc, pattern_angles(qc)


# --------------------------------------------------------------------------- op lists


def ops_from_qiskit(qc: QuantumCircuit) -> list[Op]:
    ops: list[Op] = []
    for inst in qc.data:
        name = inst.operation.name
        qs = [qc.find_bit(q).index for q in inst.qubits]
        if name == "cx":
            ops.append(("cx", qs[0], qs[1]))
        elif name == "swap":
            ops.append(("swap", qs[0], qs[1]))
        elif name == "rz":
            ops.append(("rz", qs[0], float(inst.operation.params[0])))
        elif name in ("barrier", "measure"):
            continue
        else:
            raise ValueError(f"unsupported gate in parity network: {name}")
    return ops


def ops_from_pytket(circ) -> list[Op]:
    ops: list[Op] = []
    for cmd in circ.get_commands():
        t = cmd.op.type
        qs = [q.index[0] for q in cmd.args]
        if t == OpType.CX:
            ops.append(("cx", qs[0], qs[1]))
        elif t == OpType.SWAP:
            ops.append(("swap", qs[0], qs[1]))
        elif t == OpType.BRIDGE:                     # CX(a -> c) through b, as pytket decomposes it
            a, b, c = qs
            ops += [("cx", b, c), ("cx", a, b), ("cx", b, c), ("cx", a, b)]
        elif t == OpType.Rz:
            ops.append(("rz", qs[0], float(cmd.op.params[0]) * math.pi))
        elif t in (OpType.Barrier, OpType.Measure):
            continue
        else:
            raise ValueError(f"unsupported gate in parity network: {t}")
    return ops


def truncate_after_last_rz(ops: list[Op]) -> list[Op]:
    """Drop everything after the last Rz: the remaining CNOTs/SWAPs only change the
    basis, which is free (see module docstring)."""
    last = max((i for i, op in enumerate(ops) if op[0] == "rz"), default=-1)
    return ops[: last + 1]


def cx_count(ops: list[Op]) -> int:
    return sum(3 if op[0] == "swap" else 1 for op in ops if op[0] != "rz")


def wires_used(ops: list[Op]) -> set[int]:
    return {q for op in ops for q in (op[1:3] if op[0] != "rz" else op[1:2])}


# --------------------------------------------------------------------------- F2 tracking


def linear_part(ops: list[Op], layout: dict[int, int], n: int) -> np.ndarray:
    """Parity held by every wire at the end, as a matrix A[wire, logical] over F2,
    given the initial layout wire -> logical variable (other wires start empty).
    A layout value may also be a tuple of logical variables: the wire then starts
    with their parity (a network whose start is free, `swapnet.triangle_network`)."""
    width = 1 + max(list(layout) + list(wires_used(ops)))
    A = np.zeros((width, n), dtype=np.uint8)
    for w, q in layout.items():
        A[w, list(q) if isinstance(q, tuple) else q] = 1
    for op in ops:
        if op[0] == "cx":
            A[op[2]] ^= A[op[1]]
        elif op[0] == "swap":
            A[[op[1], op[2]]] = A[[op[2], op[1]]]
    return A


def data_wires(ops: list[Op], layout: dict[int, int], n: int) -> list[int]:
    """Wires holding a non-zero parity at the end (routing may have moved data onto
    qubits outside the initial layout; those must be measured too)."""
    A = linear_part(ops, layout, n)
    return [w for w in range(A.shape[0]) if A[w].any()]


def iqp_physical_circuit(ops: list[Op], layout: dict[int, int], num_qubits: int, n: int,
                         measure: bool = True) -> QuantumCircuit:
    """H on the wires of the layout, the network, H on every wire that holds data at
    the end, and (optionally) a measurement of those wires.  The classical bits are
    post-processed with the F2 map of `linear_part`."""
    out = data_wires(ops, layout, n)
    qc = QuantumCircuit(num_qubits, len(out) if measure else 0)
    qc.h(sorted(layout))
    for op in ops:
        if op[0] == "cx":
            qc.cx(op[1], op[2])
        elif op[0] == "swap":
            qc.swap(op[1], op[2])
        else:
            qc.rz(op[2], op[1])
    qc.h(out)
    if measure:
        for i, w in enumerate(out):
            qc.measure(w, i)
    return qc


def verify_network(ops: list[Op], layout: dict[int, int], angles: dict[Pair, float], n: int,
                   label: str = "") -> None:
    """Statevector check (n ≤ ~12): the measured distribution over the data wires M,
    pulled back through y = A_Mᵀ y', is the ideal IQP distribution; with |M| > n the
    2^{|M|−n} outcomes of a fibre share the probability equally."""
    from qiskit.quantum_info import Statevector

    wires = sorted(set(layout) | wires_used(ops))
    pos = {w: i for i, w in enumerate(wires)}
    compact = [(op[0], pos[op[1]], pos[op[2]]) if op[0] != "rz" else ("rz", pos[op[1]], op[2]) for op in ops]
    clayout = {pos[w]: q for w, q in layout.items()}
    width = len(wires)
    qc = iqp_physical_circuit(compact, clayout, width, n, measure=False)
    probs = Statevector(qc).probabilities()
    A = linear_part(compact, clayout, n)                   # A[wire, logical]
    M = [w for w in range(width) if A[w].any()]
    ideal = QuantumCircuit(n)
    ideal.h(range(n))
    for (a, b), th in angles.items():
        ideal.rzz(th, a, b)
    ideal.h(range(n))
    p_ideal = Statevector(ideal).probabilities()
    idx = np.arange(1 << width)
    bits = (idx[:, None] >> np.arange(width)) & 1          # bits[y', wire]
    logical = (bits @ A) & 1                              # y = Aᵀ y'
    y = (logical << np.arange(n)).sum(axis=1)
    off = [w for w in range(width) if w not in M]
    clean = ~bits[:, off].any(axis=1) if off else np.ones(len(idx), dtype=bool)
    expected = np.where(clean, p_ideal[y] * 2.0 ** (n - len(M)), 0.0)
    assert np.allclose(probs, expected), f"{label}: output distribution differs after relabelling"


# --------------------------------------------------------------------------- parity matrix


def parity_columns(edges: list[Pair]) -> dict[int, set[int]]:
    """Column id -> set of logical qubits in the parity (one column per edge)."""
    return {i: {a, b} for i, (a, b) in enumerate(edges)}


def parity_matrix_lists(edges: list[Pair], n: int) -> list[list[int]]:
    """Rows = qubits, columns = edges, as GraySynth expects."""
    return [[1 if q in e else 0 for e in edges] for q in range(n)]


# --------------------------------------------------------------------------- placement


def region_select(graph: nx.Graph, n: int, exact_limit: int = 50_000) -> list[int]:
    """Physical qubits for the circuit: the n-node set with the smallest sum of
    pairwise distances (Perkkola et al., Sec. III-A), exactly when C(|V|, n) is
    small, otherwise greedily from the edge with the best closeness."""
    dist = dict(nx.all_pairs_shortest_path_length(graph))
    nodes = list(graph.nodes)
    if n >= len(nodes):
        return nodes
    if math.comb(len(nodes), n) <= exact_limit:
        return list(min(combinations(nodes, n),
                        key=lambda s: sum(dist[u][v] for u, v in combinations(s, 2))))
    u, v = min(graph.edges, key=lambda e: sum(dist[e[0]][w] + dist[e[1]][w] for w in nodes))
    region = [u, v]
    inside = {u, v}
    while len(region) < n:
        best = min((w for w in nodes if w not in inside and any(x in inside for x in graph[w])),
                   key=lambda w: (sum(dist[w][r] for r in region), w))
        region.append(best)
        inside.add(best)
    return region


def assign_qubits(edges: list[Pair], n: int, region: list[int], dist: dict, rng: np.random.Generator,
                  iters: int = 100_000) -> dict[int, int]:
    """Logical -> physical assignment on `region` minimising Σ_edges d(π(a), π(b)) by
    simulated annealing (ties are irrelevant for the dense pattern)."""
    A = np.array([a for a, _ in edges])
    B = np.array([b for _, b in edges])
    D = np.array([[dist[u][v] for v in region] for u in region], dtype=float)
    where = rng.permutation(n)                          # logical -> index into region

    def score(w):
        return float(D[w[A], w[B]].sum())

    c = score(where)
    best, bc = where.copy(), c
    t0, t1 = 2.0, 0.01
    for it in range(iters):
        T = t0 * (t1 / t0) ** (it / iters)
        i, j = rng.integers(n, size=2)
        if i == j:
            continue
        cand = where.copy()
        cand[i], cand[j] = cand[j], cand[i]
        cc = score(cand)
        if cc <= c or rng.random() < math.exp((c - cc) / T):
            where, c = cand, cc
            if c < bc:
                best, bc = where.copy(), c
    return {q: region[k] for q, k in enumerate(best)}


# --------------------------------------------------------------------------- routing all-to-all networks


def route_sabre(net: QuantumCircuit, topology: Topology, seed: int = 0) -> tuple[list[Op], dict[int, int]]:
    """Route an all-to-all parity network with VF2 (exact embedding) else SabreLayout,
    then SabreSwap.  Returns physical ops and the initial layout wire -> logical."""
    edges = topology.edges
    cm = CouplingMap(couplinglist=edges + [(b, a) for a, b in edges])   # undirected, as in the baseline
    vf2 = PassManager([VF2Layout(coupling_map=cm, seed=seed, call_limit=VF2_CALL_LIMIT)])
    vf2.run(net)
    layout = vf2.property_set.get("layout")
    kwargs = dict(optimization_level=0, coupling_map=cm, routing_method="sabre", seed_transpiler=seed)
    if layout is not None and vf2.property_set.get("VF2Layout_stop_reason") == VF2LayoutStopReason.SOLUTION_FOUND:
        pm = generate_preset_pass_manager(initial_layout=layout, **kwargs)
    else:
        pm = generate_preset_pass_manager(layout_method="sabre", **kwargs)
    routed = pm.run(net)
    init = routed.layout.initial_index_layout(filter_ancillas=True)   # logical -> physical
    return ops_from_qiskit(routed), {p: q for q, p in enumerate(init)}


def route_pytket(net: QuantumCircuit, topology: Topology) -> tuple[list[Op], dict[int, int]]:
    """Route with pytket's DefaultMappingPass (GraphPlacement + LexiRoute)."""
    cu = CompilationUnit(to_pytket(net))
    mapping_pass(topology).apply(cu)
    layout = {node.index[0]: q.index[0] for q, node in cu.initial_map.items() if q.index[0] < net.num_qubits}
    return ops_from_pytket(cu.circuit), layout


# --------------------------------------------------------------------------- measurement


def measure(ops: list[Op], layout: dict[int, int], topology: Topology, n: int) -> dict:
    """H + network + H + measure after the baseline's pytket rebase, in both depth
    conventions of `benchmark.compile.gate_metrics` (depth_h, depth_w_h, ...)."""
    qc = iqp_physical_circuit(ops, layout, topology.num_qubits, n)
    circ = to_pytket(qc)
    rebase_pass(topology.gateset).apply(circ)
    return dict(with_suffix(gate_metrics(circ, topology), "h"), cx=cx_count(ops))
