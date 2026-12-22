"""Fused swap-network compilation of dense IQP circuits.

The dense k=2 IQP layer  exp(-i Σ_{a<b} θ_ab Z_a Z_b / 2)  is routed onto a line of
physical qubits with the odd-even transposition network: n rounds, in round r the
positions (k, k+1) with k ≡ r (mod 2) are swapped.  Every pair of logical qubits is
adjacent exactly once, at the moment it is swapped, and the swap carries that pair's
ZZ rotation for free:

    SWAP · ZZ(θ)  =  CX(a,b) · Rz_b(θ) · CX(b,a) · CX(a,b)      (3 CX, time order)

so the whole dense layer costs 3·n(n−1)/2 CX in n two-qubit rounds.  The network
ends in the reversal permutation, which commutes with the final Hadamard layer and
is absorbed into the measurement wiring (physical qubit i holds logical n−1−i).

The line is embedded in the device as a simple path found by depth-first search.
Depths are measured with the same pytket rebase used for the baseline in
`benchmark.compile`, so D_H here is directly comparable to the routed depths of
pytket and Sabre in `benchmark/results/*.json`.

Two fully connected references are reported:
  depth_fc     the paper's D_FC (natural i<j gate order, as in `benchmark`)
  depth_fc_rr  the same circuit with the ZZ gates in round-robin (circle method)
               order, which is the depth-optimal schedule of K_n: n−1 ZZ layers
               instead of 2n−3.

Run from the repository root:

    uv run python -m swapnet.swapnet_iqp --verify
    uv run python -m swapnet.swapnet_iqp --topologies SC_1 SC_3 SC_4 --sizes 8 16 32
"""

from __future__ import annotations

import argparse
import json
from itertools import combinations
from pathlib import Path

import networkx as nx
import numpy as np
from qiskit import QuantumCircuit

from benchmark.compile import compile_fully_connected, count_two_qubit, fully_connected_metrics, gate_metrics, rebase_pass, to_pytket, with_suffix
from benchmark.interactions import iqp_circuit
from benchmark.run_benchmark import RESULTS_DIR, SCALING_SIZES, load_results
from benchmark.topologies import DEVICE_NAMES, REFERENCE_NAMES, Topology, get_topology

import matplotlib.pyplot as plt

Pair = tuple[int, int]

# --------------------------------------------------------------------------- angles


def dense_angles(qc: QuantumCircuit) -> dict[Pair, float]:
    """Read the ZZ angles θ_ab out of a `benchmark.interactions.iqp_circuit` instance,
    so the swap network compiles exactly the same instance as the baseline."""
    angles: dict[Pair, float] = {}
    for inst in qc.data:
        if inst.operation.name == "rzz":
            a, b = (qc.find_bit(q).index for q in inst.qubits)
            angles[(min(a, b), max(a, b))] = float(inst.operation.params[0])
    return angles


def random_dense_angles(n: int, seed: int | None = None) -> dict[Pair, float]:
    return dense_angles(iqp_circuit("dense", n, seed, measure=False))


# --------------------------------------------------------------------------- blocks


def fused_block(qc: QuantumCircuit, a: int, b: int, theta: float) -> None:
    """Append SWAP·ZZ(θ) on physical qubits (a, b) as three CX and one Rz.

    ZZ(θ) = CX(a,b) Rz_b(θ) CX(a,b) followed by SWAP = CX(a,b) CX(b,a) CX(a,b);
    the two middle CX(a,b) cancel.
    """
    qc.cx(a, b)
    qc.rz(theta, b)
    qc.cx(b, a)
    qc.cx(a, b)


def odd_even_rounds(n: int) -> list[list[int]]:
    """Positions k (swap (k, k+1)) for each of the n rounds of the transposition network."""
    return [list(range(r % 2, n - 1, 2)) for r in range(n)]


# --------------------------------------------------------------------------- network


def dense_swap_network(
    angles: dict[Pair, float],
    path: list[int] | None = None,
    num_qubits: int | None = None,
    measure: bool = True,
) -> tuple[QuantumCircuit, list[int]]:
    """Dense IQP circuit compiled with the fused swap network on `path`.

    `path[k]` is the physical qubit at line position k.  Returns the circuit on
    `num_qubits` physical qubits (default: enough for the path) and the final
    layout `pos` with `pos[k]` = logical qubit at position k.  With `measure`,
    position k is measured into classical bit `pos[k]`, so the classical register
    is indexed by logical qubit exactly as in the baseline circuits.
    """
    n = 1 + max(max(p) for p in angles)
    if len(angles) != n * (n - 1) // 2:
        raise ValueError("dense_swap_network needs all n(n-1)/2 pair angles")
    if path is None:
        path = list(range(n))
    if len(path) != n:
        raise ValueError(f"path has {len(path)} qubits, circuit needs {n}")
    width = num_qubits or (max(path) + 1)
    qc = QuantumCircuit(width, n if measure else 0, name=f"swapnet_dense_n{n}")
    qc.h(path)
    pos = list(range(n))
    for ks in odd_even_rounds(n):
        for k in ks:
            a, b = pos[k], pos[k + 1]
            fused_block(qc, path[k], path[k + 1], angles[(min(a, b), max(a, b))])
            pos[k], pos[k + 1] = pos[k + 1], pos[k]
    qc.h(path)
    if measure:
        for k in range(n):
            qc.measure(path[k], pos[k])
    return qc, pos


def round_robin_pairs(n: int) -> list[Pair]:
    """All pairs of K_n in circle-method order: n−1 perfect matchings (n odd: n near-matchings)."""
    players = list(range(n)) + ([None] if n % 2 else [])
    m = len(players)
    pairs: list[Pair] = []
    for _ in range(m - 1):
        for i in range(m // 2):
            a, b = players[i], players[m - 1 - i]
            if a is not None and b is not None:
                pairs.append((min(a, b), max(a, b)))
        players = [players[0]] + [players[-1]] + players[1:-1]
    return pairs


def dense_round_robin_circuit(angles: dict[Pair, float], measure: bool = True) -> QuantumCircuit:
    """The dense IQP circuit with its ZZ gates in round-robin order (fully connected reference)."""
    n = 1 + max(max(p) for p in angles)
    qc = QuantumCircuit(n, n if measure else 0, name=f"iqp_dense_rr_n{n}")
    qc.h(range(n))
    for a, b in round_robin_pairs(n):
        qc.rzz(angles[(a, b)], a, b)
    qc.h(range(n))
    if measure:
        qc.measure(range(n), range(n))
    return qc


# --------------------------------------------------------------------------- embedding


def find_path(graph: nx.Graph, n: int, budget: int = 200_000, max_starts: int | None = None) -> list[int]:
    """A simple path of n nodes in `graph`, by depth-first search with Warnsdorff's
    rule (extend towards the neighbour with fewest unvisited neighbours first).
    Tries every start node (or the first `max_starts`), lowest degree first, with
    `budget` expansions each."""
    if n > graph.number_of_nodes():
        raise ValueError(f"graph has {graph.number_of_nodes()} nodes, path needs {n}")
    if n == 1:
        return [min(graph.nodes)]
    starts = sorted(graph.nodes, key=lambda v: (graph.degree(v), v))[:max_starts]
    for start in starts:
        path = [start]
        visited = {start}

        def options(v: int) -> list[int]:
            cand = [u for u in graph[v] if u not in visited]
            return sorted(cand, key=lambda u: (sum(1 for w in graph[u] if w not in visited), u))

        stack = [options(start)]
        expansions = 0
        while stack and expansions < budget:
            if len(path) == n:
                return path
            if stack[-1]:
                v = stack[-1].pop(0)
                path.append(v)
                visited.add(v)
                stack.append(options(v))
                expansions += 1
            else:
                stack.pop()
                visited.discard(path.pop())
    raise RuntimeError(f"no simple path of {n} nodes found within budget")


# --------------------------------------------------------------------------- compile


def compile_swapnet(n: int, topology: Topology, seed: int = 0) -> dict:
    """Compile one dense instance with the swap network on `topology`; depths via the
    baseline's pytket rebase.  Fully connected devices use the identity path."""
    if not topology.fits(n):
        raise ValueError(f"{topology.name} has {topology.num_qubits} qubits, circuit needs {n}")
    path = list(range(n)) if topology.fully_connected else find_path(topology.graph, n)
    angles = random_dense_angles(n, seed)
    for a, b in zip(path, path[1:]):
        assert topology.graph.has_edge(a, b), "path is not a path"

    natural = iqp_circuit("dense", n, seed)
    fc_rr = compile_fully_connected(to_pytket(dense_round_robin_circuit(angles)), topology.gateset)

    qc, _ = dense_swap_network(angles, path, topology.num_qubits)
    routed = to_pytket(qc)
    rebase_pass(topology.gateset).apply(routed)
    return dict(
        topology=topology.name,
        pattern="dense",
        n=n,
        seed=seed,
        router="swapnet",
        **fully_connected_metrics(natural, topology),          # depth_fc, depth_w_fc, ... (both conventions)
        depth_fc_rr=fc_rr.depth(),
        two_qubit_fc_rr=count_two_qubit(fc_rr),
        **with_suffix(gate_metrics(routed, topology), "h"),    # depth_h, depth_w_h, ...
        cx=3 * n * (n - 1) // 2,
        path=path,
    )


# --------------------------------------------------------------------------- verification


def _ideal_circuit(n: int, angles: dict[Pair, float]) -> QuantumCircuit:
    qc = QuantumCircuit(n)
    qc.h(range(n))
    for (a, b), th in angles.items():
        qc.rzz(th, a, b)
    qc.h(range(n))
    return qc


def verify(n: int = 5, seed: int = 0) -> None:
    """Check the fused block, the network unitary (= P·D) and the measured distribution."""
    from qiskit.quantum_info import Operator, Statevector

    # fused block
    th = 0.7
    blk = QuantumCircuit(2)
    fused_block(blk, 0, 1, th)
    ref = QuantumCircuit(2)
    ref.rzz(th, 0, 1)
    ref.swap(0, 1)
    assert Operator(blk).equiv(Operator(ref)), "fused block != SWAP·ZZ"

    angles = random_dense_angles(n, seed)
    qc, pos = dense_swap_network(angles, measure=False)
    ideal = _ideal_circuit(n, angles)
    perm = QuantumCircuit(n)
    for i in range(n // 2):
        perm.swap(i, n - 1 - i)
    assert pos == list(range(n))[::-1], "final layout is not the reversal"
    assert Operator(qc).equiv(Operator(ideal).compose(Operator(perm))), "network != P·D"

    # measured distribution, with the classical wiring of dense_swap_network(measure=True)
    qm, pos = dense_swap_network(angles, measure=True)
    probs_phys = Statevector(qm.remove_final_measurements(inplace=False)).probabilities()
    # relabel: physical position k -> logical pos[k]
    dist = np.zeros(2 ** n)
    for x in range(2 ** n):
        y = 0
        for k in range(n):
            if (x >> k) & 1:
                y |= 1 << pos[k]
        dist[y] += probs_phys[x]
    assert np.allclose(dist, Statevector(ideal).probabilities()), "measured distribution differs"
    print(f"verify n={n}: fused block, network unitary and output distribution all match")


# --------------------------------------------------------------------------- driver


def baseline_means(router: str) -> dict[tuple[str, int], float]:
    """Mean routed dense depth per (topology, n) from the baseline scaling run, if present."""
    path = RESULTS_DIR / ("scaling.json" if router == "pytket" else f"scaling_{router}.json")
    if not path.exists():
        return {}
    acc: dict[tuple[str, int], list[int]] = {}
    for r in load_results(path):
        if r["pattern"] == "dense":
            acc.setdefault((r["topology"], r["n"]), []).append(r["depth_h"])
    return {k: float(np.mean(v)) for k, v in acc.items()}


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--topologies", nargs="*", default=None,
                    help="default: all devices and references except the fully connected ones")
    ap.add_argument("--sizes", nargs="*", type=int, default=SCALING_SIZES["dense"])
    ap.add_argument("--instances", type=int, default=1,
                    help="instances per size (the depth does not depend on the angles)")
    ap.add_argument("--verify", action="store_true", help="run the correctness checks and exit")
    ap.add_argument("--draw", type=int, metavar="N", default=None,
                    help="save a drawing of the n=N dense swap network (identity path) to plots/dense_swapnet_n<N>.png and exit")
    ap.add_argument("--out", type=Path, default=RESULTS_DIR / "swapnet.json")
    args = ap.parse_args(argv)
    if args.verify:
        verify()
        return
    if args.draw:
        qc, _ = dense_swap_network(random_dense_angles(args.draw, 0))
        out = RESULTS_DIR.parent / "plots" / f"dense_swapnet_n{args.draw}.png"
        qc.draw(output="mpl", filename=str(out), fold=-1)
        print(f"wrote {out}")
        return

    names = args.topologies or [t for t in DEVICE_NAMES + REFERENCE_NAMES if not t.startswith("FC")]
    base = {r: baseline_means(r) for r in ("pytket", "sabre")}
    records: list[dict] = []
    print(f"{'topology':8s} {'n':>3s} {'D_FC':>5s} {'D_FC_rr':>7s} {'D_swapnet':>9s} {'pytket':>7s} {'sabre':>7s}  2q_fc 2q_h")
    for name in names:
        for n in args.sizes:
            topo = get_topology(name, n)
            if not topo.fits(n):
                continue
            for seed in range(args.instances):
                rec = compile_swapnet(n, topo, seed)
                records.append(rec)
                if seed == 0:
                    pk = base["pytket"].get((name, n))
                    sb = base["sabre"].get((name, n))
                    print(f"{name:8s} {n:3d} {rec['depth_fc']:5d} {rec['depth_fc_rr']:7d} {rec['depth_h']:9d} "
                          f"{'-' if pk is None else round(pk):>7} {'-' if sb is None else round(sb):>7}  "
                          f"{rec['two_qubit_fc']:5d} {rec['two_qubit_h']:4d}")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(records, indent=1))
    print(f"\nwrote {len(records)} records to {args.out}")


if __name__ == "__main__":
    main()
