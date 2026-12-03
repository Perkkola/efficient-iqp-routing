"""Compilation of IQP circuits to hardware models (paper Sec. IV-A.1).

For a hardware target H we compute

    D_FC  depth of the ideal circuit rebased to H's native gate set with no
          connectivity constraint (native fully connected baseline), and
    D_H   depth after placement + routing on H's coupling graph, rebasing to the
          native gate set and removing redundancies.

Two routers are available; both feed the same pytket rebase so that only the
placement/routing step differs:

    pytket  pytket's ``DefaultMappingPass`` (GraphPlacement + LexiRoute), as in the paper
    sabre   Qiskit's VF2Layout (exact subgraph embedding when one exists, as
            GraphPlacement does) falling back to SabreLayout, then SabreSwap
            (stochastic; seeded per instance)

The Qiskit circuit is handed to pytket through OpenQASM 2 (the pytket-qiskit
converter is not used so that the project does not depend on qiskit-ibm-runtime).
Depth is pytket's ``Circuit.depth()`` of the final compiled circuit.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

from pytket import OpType
from pytket.architecture import Architecture
from pytket.circuit import Circuit
from pytket.passes import AutoRebase, BasePass, DefaultMappingPass, RemoveRedundancies, SequencePass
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
                        qc: QuantumCircuit | None = None, seed: int = 0) -> tuple[Circuit, int]:
    """Place, route, rebase and clean up on `topology`; returns (circuit, #SWAPs inserted).
    The Sabre router works from the Qiskit circuit `qc`."""
    if router not in ROUTERS:
        raise ValueError(f"unknown router {router!r}; known: {ROUTERS}")
    if topology.fully_connected:
        c, swaps = circ.copy(), 0  # no routing needed on a complete graph: D_H = D_FC by construction
    elif router == "pytket":
        c = circ.copy()
        mapping_pass(topology).apply(c)
        swaps = c.n_gates_of_type(OpType.SWAP)
    else:
        if qc is None:
            raise ValueError("the sabre router needs the Qiskit circuit")
        c, swaps = sabre_route(qc, topology, seed)
    rebase_pass(topology.gateset).apply(c)
    return c, swaps


def compile_instance(qc: QuantumCircuit, topology: Topology, pattern: str, seed: int,
                     router: str = "pytket") -> CompileResult:
    n = qc.num_qubits
    if not topology.fits(n):
        raise ValueError(f"{topology.name} has {topology.num_qubits} qubits, circuit needs {n}")
    circ = to_pytket(qc)
    fc = compile_fully_connected(circ, topology.gateset)
    routed, swaps = compile_on_topology(circ, topology, router, qc, seed)
    return CompileResult(
        topology=topology.name,
        pattern=pattern,
        n=n,
        seed=seed,
        depth_fc=fc.depth(),
        depth_h=routed.depth(),
        two_qubit_fc=count_two_qubit(fc),
        two_qubit_h=count_two_qubit(routed),
        swaps=swaps,
        router=router,
    )
