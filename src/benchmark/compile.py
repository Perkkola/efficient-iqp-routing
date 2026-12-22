"""Compilation of IQP circuits to hardware models (paper Sec. IV-A.1).

For a hardware target H we compute

    D_FC  depth of the ideal circuit rebased to H's native gate set with no
          connectivity constraint (native fully connected baseline), and
    D_H   depth after placement + routing on H's coupling graph, rebasing to the
          native gate set and removing redundancies.

Two routers are available; both feed the same pytket rebase so that only the
placement/routing step differs:

    pytket  LexiRoute from two initial placements, GraphPlacement (what pytket's
            ``DefaultMappingPass`` and the paper use) and LinePlacement; the
            shallower result is kept (see ``tket_candidates``)
    sabre   Qiskit's VF2Layout (exact subgraph embedding when one exists, as
            GraphPlacement does) falling back to SabreLayout, then SabreSwap
            (stochastic; seeded per instance)

The Qiskit circuit is handed to pytket through OpenQASM 2 (the pytket-qiskit
converter is not used so that the project does not depend on qiskit-ibm-runtime).

Every compiled circuit is measured in two conventions (``gate_metrics``):

    paper     depth is pytket's ``Circuit.depth()`` after rebase + RemoveRedundancies,
              the compile step of the paper.  Every native gate counts as a layer,
              and the paper multiplies this depth by the two-qubit error.
    weighted  neighbouring single-qubit gates are merged first.  The depth is then
              the longest chain of gates in which a two-qubit gate counts 1, a
              physical single-qubit gate counts e1/e2 (its error in units of the
              two-qubit error) and Rz counts nothing (a change of frame).  Idle time
              is not charged.  The two-qubit depth (single-qubit gates count 0) and
              the gate counts for a fidelity estimate are recorded as well.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

from pytket import OpType
from pytket.architecture import Architecture
from pytket.circuit import Circuit
from pytket.passes import (AutoRebase, AutoSquash, BasePass, DefaultMappingPass, DelayMeasures, PlacementPass,
                           RemoveRedundancies, RoutingPass, SequencePass)
from pytket.placement import GraphPlacement, LinePlacement
from pytket.qasm import circuit_from_qasm_str
from qiskit import QuantumCircuit, qasm2
from qiskit.transpiler import CouplingMap, PassManager, generate_preset_pass_manager
from qiskit.transpiler.passes import VF2Layout
from qiskit.transpiler.passes.layout.vf2_layout import VF2LayoutStopReason

from .topologies import Topology

ROUTERS = ("pytket", "sabre")


@dataclass(frozen=True)
class CompileResult:
    topology: str
    pattern: str
    n: int
    seed: int
    depth_fc: int  # D_FC
    depth_h: int  # D_H
    two_qubit_fc: int  # native 2Q gate count, fully connected baseline
    two_qubit_h: int  # native 2Q gate count after routing
    swaps: int  # SWAP gates inserted by routing (before rebasing)
    router: str = "pytket"
    placement: str = ""  # pytket router: the initial placement that gave the kept result
    # weighted convention (single-qubit gates merged, see the module docstring)
    depth_w_fc: float = 0.0  # error-weighted depth, fully connected baseline
    depth_w_h: float = 0.0  # error-weighted depth after routing
    depth_2q_fc: int = 0  # two-qubit depth
    depth_2q_h: int = 0
    two_qubit_m_fc: int = 0  # two-qubit gates after merging
    two_qubit_m_h: int = 0
    single_fc: int = 0  # physical single-qubit gates (not Rz) after merging
    single_h: int = 0
    placement_w: str = ""  # pytket router: the placement kept in the weighted convention

    @property
    def overhead(self) -> int:  # ΔD(H) = D_H − D_FC, Eq. (4)
        return self.depth_h - self.depth_fc

    @property
    def efficiency(self) -> float:  # η_H = D_FC / D_H
        return self.depth_fc / self.depth_h

    def to_dict(self) -> dict:
        return asdict(self)


def to_pytket(qc: QuantumCircuit) -> Circuit:
    return circuit_from_qasm_str(qasm2.dumps(qc), maxwidth=max(32, qc.num_qubits))


def gateset_optypes(gateset: frozenset[str]) -> set[OpType]:
    return {getattr(OpType, name) for name in gateset}


def rebase_pass(gateset: frozenset[str]) -> BasePass:
    return SequencePass([AutoRebase(gateset_optypes(gateset)), RemoveRedundancies()])


def mapping_pass(topology: Topology) -> BasePass:
    return DefaultMappingPass(Architecture(topology.edges))


# ------------------------------------------------------------------ the two conventions
FRAME_OPS = (OpType.Rz, OpType.Measure, OpType.Barrier)      # no pulse: free in the weighted convention


def squash_pass(gateset: frozenset[str]) -> BasePass:
    """Merge neighbouring single-qubit gates into the device's own single-qubit gates."""
    single = {getattr(OpType, g) for g in gateset if g not in TWO_QUBIT_NAMES}
    return SequencePass([AutoSquash(single), RemoveRedundancies()])


TWO_QUBIT_NAMES = {"CZ", "CX", "ECR", "ZZPhase", "ISWAPMax"}


def merged(circ: Circuit, gateset: frozenset[str]) -> Circuit:
    """Copy of a rebased circuit with its single-qubit gates merged.  Gate sets pytket
    cannot squash to (GPI/GPI2 of FC_2) are left as they are."""
    c = circ.copy()
    try:
        squash_pass(gateset).apply(c)
    except Exception:           # noqa: BLE001  (pytket raises a plain RuntimeError for unsupported sets)
        return circ.copy()
    return c


def weighted_depth(circ: Circuit, ratio: float) -> float:
    """Longest chain of gates with weight 1 per two-qubit gate and `ratio` per physical
    single-qubit gate (Rz, measurement: 0)."""
    t: dict = {}
    depth = 0.0
    for cmd in circ.get_commands():
        if cmd.op.type in FRAME_OPS:
            continue
        qs = cmd.qubits
        end = max(t.get(q, 0.0) for q in qs) + (1.0 if len(qs) == 2 else ratio)
        for q in qs:
            t[q] = end
        if end > depth:
            depth = end
    return depth


def gate_metrics(circ: Circuit, topology: Topology) -> dict:
    """Both conventions for a circuit that is already rebased with ``rebase_pass``."""
    m = merged(circ, topology.gateset)
    single = sum(1 for cmd in m.get_commands() if len(cmd.qubits) == 1 and cmd.op.type not in FRAME_OPS)
    return {"depth": circ.depth(), "two_qubit": count_two_qubit(circ),
            "depth_w": round(weighted_depth(m, topology.error_ratio), 4), "depth_2q": m.depth_2q(),
            "two_qubit_m": count_two_qubit(m), "single": single}


def with_suffix(metrics: dict, suffix: str) -> dict:
    """gate_metrics keys as record fields: depth -> depth_h, two_qubit_m -> two_qubit_m_h, ..."""
    return {f"{k}_{suffix}": v for k, v in metrics.items()}


def fully_connected_metrics(qc: QuantumCircuit, topology: Topology) -> dict:
    """The baseline fields (depth_fc, depth_w_fc, ...) of a record, for the methods that do
    not go through ``compile_instance``."""
    return with_suffix(gate_metrics(compile_fully_connected(to_pytket(qc), topology.gateset), topology), "fc")


# pytket's DefaultMappingPass places with GraphPlacement under a one-second budget and
# silently falls back to LinePlacement when the search does not finish in time, so its
# result depends on the machine load: dense n=32 on SC_3 routes at depth 1028 when the
# search completes and at 444 from the fallback.  Both placements are therefore run
# explicitly (the graph search with a budget it always meets) and the better result kept.
TKET_PLACEMENTS = ("graph", "line")
PLACEMENT_BUDGET_MS = 600_000


def tket_mapping_pass(topology: Topology, placement: str) -> BasePass:
    """Placement + LexiRoute + delayed measurements, i.e. DefaultMappingPass with the
    placement method made explicit."""
    arc = Architecture(topology.edges)
    if placement == "graph":
        place = GraphPlacement(arc, timeout=PLACEMENT_BUDGET_MS)
    elif placement == "line":
        place = LinePlacement(arc)
    else:
        raise ValueError(f"unknown placement {placement!r}; known: {TKET_PLACEMENTS}")
    return SequencePass([PlacementPass(place), RoutingPass(arc), DelayMeasures()])


def tket_candidates(circ: Circuit, topology: Topology) -> dict[str, tuple[Circuit, int]]:
    """Route `circ` from each placement and rebase: placement -> (circuit, #SWAPs)."""
    out = {}
    for placement in TKET_PLACEMENTS:
        c = circ.copy()
        tket_mapping_pass(topology, placement).apply(c)
        swaps = c.n_gates_of_type(OpType.SWAP)
        rebase_pass(topology.gateset).apply(c)
        out[placement] = (c, swaps)
    return out


def best_candidate(candidates: dict[str, tuple[Circuit, int]]) -> str:
    """The placement with the smallest depth (ties: fewer two-qubit gates, then 'graph')."""
    return min(candidates, key=lambda p: (candidates[p][0].depth(), count_two_qubit(candidates[p][0]),
                                          TKET_PLACEMENTS.index(p)))


def count_two_qubit(circ: Circuit) -> int:
    return sum(1 for cmd in circ.get_commands() if len(cmd.qubits) == 2 and cmd.op.type != OpType.Barrier)


def compile_fully_connected(circ: Circuit, gateset: frozenset[str]) -> Circuit:
    """Native fully connected baseline: rebase only."""
    c = circ.copy()
    rebase_pass(gateset).apply(c)
    return c


VF2_CALL_LIMIT = 1_000_000


def sabre_route(qc: QuantumCircuit, topology: Topology, seed: int) -> tuple[Circuit, int]:
    """Layout + routing with Qiskit passes only (no basis translation), then conversion
    to pytket.  An exact embedding of the interaction graph is tried first (VF2Layout);
    otherwise SabreLayout picks the initial layout.  Returns (routed circuit, #SWAPs)."""
    edges = topology.edges
    coupling = CouplingMap(couplinglist=edges + [(b, a) for a, b in edges])
    vf2 = PassManager([VF2Layout(coupling, seed=seed, call_limit=VF2_CALL_LIMIT)])
    vf2.run(qc)
    exact = vf2.property_set.get("VF2Layout_stop_reason") == VF2LayoutStopReason.SOLUTION_FOUND
    options = dict(optimization_level=0, coupling_map=coupling, routing_method="sabre", seed_transpiler=seed)
    if exact:
        options["initial_layout"] = vf2.property_set["layout"]
    else:
        options["layout_method"] = "sabre"
    routed = generate_preset_pass_manager(**options).run(qc)
    swaps = routed.count_ops().get("swap", 0)
    return to_pytket(routed), swaps


def compile_on_topology(circ: Circuit, topology: Topology, router: str = "pytket",
                        qc: QuantumCircuit | None = None, seed: int = 0) -> tuple[Circuit, int, str]:
    """Place, route, rebase and clean up on `topology`; returns (circuit, #SWAPs inserted,
    placement).  The pytket router keeps the shallower of its two placements and names it;
    the Sabre router works from the Qiskit circuit `qc`."""
    if router not in ROUTERS:
        raise ValueError(f"unknown router {router!r}; known: {ROUTERS}")
    if topology.fully_connected:
        c, swaps = circ.copy(), 0  # no routing needed on a complete graph: D_H = D_FC by construction
    elif router == "pytket":
        candidates = tket_candidates(circ, topology)
        placement = best_candidate(candidates)
        return (*candidates[placement], placement)
    else:
        if qc is None:
            raise ValueError("the sabre router needs the Qiskit circuit")
        c, swaps = sabre_route(qc, topology, seed)
    rebase_pass(topology.gateset).apply(c)
    return c, swaps, ""


def compile_instance(qc: QuantumCircuit, topology: Topology, pattern: str, seed: int,
                     router: str = "pytket") -> CompileResult:
    n = qc.num_qubits
    if not topology.fits(n):
        raise ValueError(f"{topology.name} has {topology.num_qubits} qubits, circuit needs {n}")
    circ = to_pytket(qc)
    fc = gate_metrics(compile_fully_connected(circ, topology.gateset), topology)
    if router == "pytket" and not topology.fully_connected:
        # both placements, and the better one kept separately in each convention
        candidates = {p: (gate_metrics(c, topology), swaps) for p, (c, swaps) in tket_candidates(circ, topology).items()}
        order = TKET_PLACEMENTS.index
        placement = min(candidates, key=lambda p: (candidates[p][0]["depth"], candidates[p][0]["two_qubit"], order(p)))
        placement_w = min(candidates, key=lambda p: (candidates[p][0]["depth_w"], candidates[p][0]["two_qubit_m"], order(p)))
        (paper, swaps), (weighted, _) = candidates[placement], candidates[placement_w]
    else:
        routed, swaps, placement = compile_on_topology(circ, topology, router, qc, seed)
        paper = weighted = gate_metrics(routed, topology)
        placement_w = placement
    return CompileResult(
        topology=topology.name,
        pattern=pattern,
        n=n,
        seed=seed,
        depth_fc=fc["depth"],
        depth_h=paper["depth"],
        two_qubit_fc=fc["two_qubit"],
        two_qubit_h=paper["two_qubit"],
        swaps=swaps,
        router=router,
        placement=placement,
        depth_w_fc=fc["depth_w"],
        depth_w_h=weighted["depth_w"],
        depth_2q_fc=fc["depth_2q"],
        depth_2q_h=weighted["depth_2q"],
        two_qubit_m_fc=fc["two_qubit_m"],
        two_qubit_m_h=weighted["two_qubit_m"],
        single_fc=fc["single"],
        single_h=weighted["single"],
        placement_w=placement_w,
    )
