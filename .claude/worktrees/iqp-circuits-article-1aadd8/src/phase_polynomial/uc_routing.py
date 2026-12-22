"""Phase-polynomial synthesis of IQP layers on a device, three ways, and the
comparison with the swap networks and the baseline routers.

  uc           the uniformly-controlled-gate routing of Perkkola, Meijer-van de
               Griend and Nurminen ("Architecture-aware unitary synthesis",
               arXiv:2604.23777) adapted to k=2 phase polynomials: placement by
               pairwise distance, brackets, a Gray-code-like term order, a swap
               test for the target, and long-range CNOT ladders with the "leg"
               heuristic.  For k=2 every parity has weight two, so a bracket is
               the star of the wire with the most remaining terms (n−1, n−2, …
               terms for the dense pattern instead of 2^{n−1}, 2^{n−2}, …), and
               a term is realised by merging the two wires of its column with
               the cheapest CNOT ladder.  Everything is tracked on the parity
               matrix as in GraySynth, so a ladder may stop early as soon as the
               column is reduced (the leg heuristic) and whatever it leaves on
               the intermediate wires is accounted for.
  aa_gray      the architecture-aware GraySynth of Meijer-van de Griend and
               Duncan (`utils.aa_gray_synth`) on the same placement.
  gray+sabre   the all-to-all GraySynth (`utils.gray_synth`, from Qiskit),
  gray+pytket  stopped at its last Rz and routed by Sabre / pytket.

None of the methods restores the basis (see `phase_polynomial.common`).

    uv run python -m phase_polynomial.uc_routing --verify
    uv run python -m phase_polynomial.uc_routing --patterns dense sparse rhg
    uv run python -m phase_polynomial.uc_routing --draw 4 --patterns dense --topologies SC_3
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import networkx as nx
import numpy as np
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister

from benchmark.compile import compile_fully_connected, to_pytket
from benchmark.interactions import RHG_SIZES
from benchmark.run_benchmark import RESULTS_DIR, SCALING_SIZES, load_results
from benchmark.topologies import DEVICE_NAMES, Topology, get_topology
from phase_polynomial.common import (Op, Pair, assign_qubits, cx_count, data_wires, instance, measure,
                                     ops_from_qiskit, parity_columns, parity_matrix_lists, region_select,
                                     route_pytket, route_sabre, truncate_after_last_rz, verify_network,
                                     wires_used)
from utils.aa_gray_synth import aa_gray_synth
from utils.gray_synth import synth_cnot_phase_aam

METHODS = ("uc", "aa_gray", "gray+sabre", "gray+pytket")


# --------------------------------------------------------------------------- ladders


def long_range_cnot_ops(path: list[int]) -> list[Op]:
    """CNOT(path[0] -> path[-1]) through the intermediate qubits of `path`: 4k−4
    nearest-neighbour CNOTs for distance k > 1 (Perkkola et al., Eq. 10)."""
    k = len(path) - 1
    if k == 1:
        return [("cx", path[0], path[1])]
    ops: list[Op] = []
    ops += [("cx", path[i], path[i + 1]) for i in range(k)]                 # leg down: target gets u0⊕…⊕u_{k−1}
    ops += [("cx", path[i], path[i + 1]) for i in range(k - 2, -1, -1)]     # restore u1…u_{k−1}
    ops += [("cx", path[i], path[i + 1]) for i in range(1, k)]              # cancel u1⊕…⊕u_{k−1} on the target
    ops += [("cx", path[i], path[i + 1]) for i in range(k - 2, 0, -1)]      # restore u2…u_{k−1}
    return ops


def ladder_cost(k: int) -> int:
    return 4 * k - 4 if k > 1 else (1 if k == 1 else 0)


# --------------------------------------------------------------------------- UC routing


def uc_route(graph: nx.Graph, columns: dict[int, set[int]], angles: dict[int, float],
             swap_test: bool = True) -> list[Op]:
    """Synthesise the parities `columns` (sets of physical wires of `graph`) with the
    bracket / Gray-order / swap-test / ladder policy; returns physical ops."""
    dist = dict(nx.all_pairs_shortest_path_length(graph))
    paths = dict(nx.all_pairs_shortest_path(graph))
    P = {c: set(s) for c, s in columns.items()}
    ops: list[Op] = []

    def reduce() -> None:
        for c in [c for c, s in P.items() if len(s) == 1]:
            ops.append(("rz", next(iter(P[c])), angles[c]))
            del P[c]

    def place_cnot(control: int, target: int) -> None:
        ops.append(("cx", control, target))
        for s in P.values():
            if target in s:
                s ^= {control}

    def swap_wires(u: int, v: int) -> None:
        place_cnot(u, v)
        place_cnot(v, u)
        place_cnot(u, v)

    def bracket_cost(t: int, bracket: list[int], at: int) -> int:
        """Ladder cost of the bracket if the target wire t were moved to wire `at`."""
        total = 0
        for c in bracket:
            wires = (P[c] - {t}) | {at}
            total += sum(ladder_cost(dist[at][s]) for s in wires if s != at)
        return total

    while P:
        reduce()
        if not P:
            break
        counts = {w: sum(1 for s in P.values() if w in s) for w in graph.nodes}
        t = max(graph.nodes, key=lambda w: (counts[w], -sum(dist[w][s] for s in P.values() for s in s), -w))
        bracket = [c for c, s in P.items() if t in s]
        if swap_test:                                   # move the target wire towards its partners
            for _ in range(len(graph)):
                here = bracket_cost(t, bracket, t)
                u = min(graph[t], key=lambda u: (bracket_cost(t, bracket, u), u))
                if bracket_cost(t, bracket, u) + 3 < here:
                    swap_wires(t, u)
                    t = u
                else:
                    break
        order = sorted(bracket, key=lambda c: (sum(dist[t][s] for s in P[c] if s != t), c))
        for c in order:
            if c not in P:                               # already realised as a side effect
                continue
            while c in P and len(P[c]) > 1:
                wires = sorted(P[c])
                # merge the closest pair of the column; into the target wire when it is one of them
                u, v = min(((a, b) for a in wires for b in wires if a != b),
                           key=lambda p: (dist[p[0]][p[1]], p[1] != t, p))
                for op in long_range_cnot_ops(paths[u][v]):
                    place_cnot(op[1], op[2])
                    reduce()
                    if c not in P:
                        break
    return ops


# --------------------------------------------------------------------------- the methods


def physical_columns(edges: list[Pair], assign: dict[int, int]) -> dict[int, set[int]]:
    return {i: {assign[a], assign[b]} for i, (a, b) in enumerate(edges)}


def gray_synth_network(edges: list[Pair], angles: dict[Pair, float], n: int) -> QuantumCircuit:
    """All-to-all GraySynth, stopped at its last Rz (its basis restoration is free here)."""
    qc = synth_cnot_phase_aam(parity_matrix_lists(edges, n), [angles[e] for e in edges])
    ops = truncate_after_last_rz(ops_from_qiskit(qc))
    net = QuantumCircuit(n)
    for op in ops:
        if op[0] == "cx":
            net.cx(op[1], op[2])
        else:
            net.rz(op[2], op[1])
    return net


def synthesize(method: str, edges: list[Pair], angles: dict[Pair, float], n: int, topology: Topology,
               seed: int = 0, iters: int = 100_000) -> tuple[list[Op], dict[int, int]]:
    """Physical ops and the initial layout (wire -> logical) for `method` on `topology`."""
    if method in ("gray+sabre", "gray+pytket"):
        net = gray_synth_network(edges, angles, n)
        ops, layout = route_sabre(net, topology, seed) if method == "gray+sabre" else route_pytket(net, topology)
        return truncate_after_last_rz(ops), layout
    region = region_select(topology.graph, n)
    sub = topology.graph.subgraph(region).copy()
    assert nx.is_connected(sub), "placement region is not connected"
    dist = dict(nx.all_pairs_shortest_path_length(sub))
    assign = assign_qubits(edges, n, region, dist, np.random.default_rng(seed), iters)
    cols = physical_columns(edges, assign)
    col_angles = {i: angles[e] for i, e in enumerate(edges)}
    ops = aa_gray_synth(sub, cols, col_angles) if method == "aa_gray" else uc_route(sub, cols, col_angles)
    return truncate_after_last_rz(ops), {p: q for q, p in assign.items()}


# --------------------------------------------------------------------------- drawing


def compact_circuit(ops: list[Op], layout: dict[int, int], n: int) -> QuantumCircuit:
    """The IQP circuit of `ops` (H, network, H, measure) on the physical wires it
    touches only, each wire labelled by its device qubit index."""
    out = data_wires(ops, layout, n)
    wires = sorted(set(layout) | wires_used(ops) | set(out))
    idx = {w: i for i, w in enumerate(wires)}
    qc = QuantumCircuit(*[QuantumRegister(1, f"q{w}") for w in wires], ClassicalRegister(len(out), "c"))
    qc.h([idx[w] for w in sorted(layout)])
    for op in ops:
        if op[0] == "cx":
            qc.cx(idx[op[1]], idx[op[2]])
        elif op[0] == "swap":
            qc.swap(idx[op[1]], idx[op[2]])
        else:
            qc.rz(op[2], idx[op[1]])
    qc.h([idx[w] for w in out])
    for i, w in enumerate(out):
        qc.measure(idx[w], i)
    return qc


def draw_examples(pattern: str, n: int, topology: str, plots_dir: Path, seed: int = 0) -> list[Path]:
    """Save a drawing of the all-to-all GraySynth network and of every method's physical
    circuit for one instance of `pattern` at size n on `topology`."""
    import matplotlib.pyplot as plt

    _, angles = instance(pattern, n, seed)
    edges = sorted(angles)
    topo = get_topology(topology, n)
    plots_dir.mkdir(parents=True, exist_ok=True)
    print(f"{pattern} n={n} on {topology}: edges {edges}")
    files = []
    net = gray_synth_network(edges, angles, n)
    print(f"  {'gray (all-to-all)':20s} {net.count_ops().get('cx', 0):4d} CX")
    files.append(plots_dir / f"pp_gray_all2all_{pattern}_n{n}.png")
    fig = net.draw(output="mpl", fold=-1)
    fig.suptitle(f"all-to-all GraySynth, {pattern} n={n} (stopped at the last Rz)")
    fig.savefig(files[-1], bbox_inches="tight", dpi=150)
    plt.close(fig)
    for method in METHODS:
        ops, layout = synthesize(method, edges, angles, n, topo, seed, iters=20_000)
        m = measure(ops, layout, topo, n)
        qc = compact_circuit(ops, layout, n)
        tag = method.replace("+", "_")
        files.append(plots_dir / f"pp_{tag}_{pattern}_n{n}_{topology}.png")
        fig = qc.draw(output="mpl", fold=-1)
        fig.suptitle(f"{method}, {pattern} n={n} on {topology}: {m['cx']} CX, depth {m['depth_h']} "
                     f"(layout wire->logical {dict(sorted(layout.items()))})")
        fig.savefig(files[-1], bbox_inches="tight", dpi=150)
        plt.close(fig)
        print(f"  {method:20s} {m['cx']:4d} CX, depth {m['depth_h']:4d}, layout {dict(sorted(layout.items()))}")
    for f in files:
        print(f"wrote {f}")
    return files


# --------------------------------------------------------------------------- verification


def verify(n: int = 6) -> None:
    from phase_polynomial.common import linear_part

    # the ladder really is a long-range CNOT
    for k in (1, 2, 3, 5):
        A = linear_part(long_range_cnot_ops(list(range(k + 1))), {i: i for i in range(k + 1)}, k + 1)
        expect = np.eye(k + 1, dtype=np.uint8)
        expect[k, 0] = 1
        assert np.array_equal(A, expect), f"ladder k={k} is not CNOT(0->{k})"
    print(f"ladders: CNOT(u0->uk) with 4k-4 CNOTs verified for k=1,2,3,5")
    for pattern in ("dense", "sparse"):
        qc, angles = instance(pattern, n, 1)
        edges = sorted(angles)
        for name in ("SC_3", "SC_4"):
            topo = get_topology(name, n)
            for method in METHODS:
                ops, layout = synthesize(method, edges, angles, n, topo, seed=1, iters=2000)
                verify_network(ops, layout, angles, n, label=f"{method} {pattern} {name}")
                print(f"verify {pattern} n={n} {name} {method:12s}: {cx_count(ops):3d} CX: distribution matches after relabelling")


# --------------------------------------------------------------------------- driver


def reference_depths(pattern: str) -> dict[str, dict[tuple[str, int], float]]:
    """Mean routed depth per (topology, n) of the baseline routers and the swap networks."""
    refs: dict[str, dict[tuple[str, int], list[int]]] = {"pytket": {}, "sabre": {}, "swapnet": {}}
    for router in ("pytket", "sabre"):
        path = RESULTS_DIR / ("scaling.json" if router == "pytket" else "scaling_sabre.json")
        if path.exists():
            for r in load_results(path):
                if r["pattern"] == pattern:
                    refs[router].setdefault((r["topology"], r["n"]), []).append(r["depth_h"])
    for fname in ("swapnet.json", "swapnet_patterns.json", "swapnet_local.json"):
        path = RESULTS_DIR / fname
        if path.exists():
            for r in json.loads(path.read_text()):
                if r["pattern"] == pattern and r.get("depth_h") is not None:
                    refs["swapnet"].setdefault((r["topology"], r["n"]), []).append(r["depth_h"])
    return {k: {kk: float(np.mean(v)) for kk, v in d.items()} for k, d in refs.items()}


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--patterns", nargs="*", default=["dense", "sparse", "rhg"])
    ap.add_argument("--sizes", nargs="*", type=int, default=None)
    ap.add_argument("--topologies", nargs="*", default=[t for t in DEVICE_NAMES if not t.startswith("FC")])
    ap.add_argument("--methods", nargs="*", default=list(METHODS), choices=list(METHODS))
    ap.add_argument("--instances", type=int, default=3, help="instances per size for the sparse pattern")
    ap.add_argument("--iters", type=int, default=100_000, help="placement annealing iterations")
    ap.add_argument("--out", type=Path, default=RESULTS_DIR / "phase_polynomial.json")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--draw", type=int, metavar="N", default=None,
                    help="draw the circuits of every method for one n=N instance of the first pattern on the "
                         "first topology (plots/pp_<method>_<pattern>_n<N>_<topology>.png) and exit")
    args = ap.parse_args(argv)
    if args.verify:
        verify()
        return
    if args.draw:
        draw_examples(args.patterns[0], args.draw, args.topologies[0], RESULTS_DIR.parent / "plots")
        return

    records: list[dict] = []
    for pattern in args.patterns:
        sizes = args.sizes or (RHG_SIZES if pattern == "rhg" else SCALING_SIZES[pattern])
        refs = reference_depths(pattern)
        instances = 1 if pattern in ("rhg", "dense") else args.instances
        head = " ".join(f"{m:>11s}" for m in args.methods)
        print(f"\n{pattern}: depth D_H (CX count) per method, mean over {instances} instance(s)")
        print(f"{'topology':8s} {'n':>3s} {'D_FC':>5s} {'swapnet':>8s} {'pytket':>7s} {'sabre':>7s} {head}")
        for n in sizes:
            t0 = time.time()
            insts = [instance(pattern, n, seed) for seed in range(instances)]
            for name in args.topologies:
                topo = get_topology(name, n)
                if not topo.fits(n):
                    continue
                dfc = [compile_fully_connected(to_pytket(qc), topo.gateset).depth() for qc, _ in insts]
                cells = []
                for method in args.methods:
                    depths, cxs = [], []
                    for seed, (qc, angles) in enumerate(insts):
                        edges = sorted(angles)
                        ops, layout = synthesize(method, edges, angles, n, topo, seed, args.iters)
                        m = measure(ops, layout, topo, n)
                        depths.append(m["depth_h"])
                        cxs.append(m["cx"])
                        records.append(dict(method=method, topology=name, pattern=pattern, n=n, seed=seed,
                                            depth_fc=dfc[seed], **m))
                    cells.append(f"{np.mean(depths):5.0f}({np.mean(cxs):4.0f})")
                sw, pk, sb = (refs[k].get((name, n)) for k in ("swapnet", "pytket", "sabre"))
                fmt = lambda v: f"{v:7.0f}" if v is not None else "      -"
                print(f"{name:8s} {n:3d} {np.mean(dfc):5.0f} {fmt(sw):>8s} {fmt(pk)} {fmt(sb)} {' '.join(cells)}")
            print(f"   [{time.time() - t0:.0f} s]")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(records, indent=1))
    print(f"\nwrote {len(records)} records to {args.out}")


if __name__ == "__main__":
    main()
