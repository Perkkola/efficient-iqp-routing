"""Recompile every method with single-qubit merging.

The benchmark compiles with the paper's pass, AutoRebase + RemoveRedundancies.
That pass leaves runs of single-qubit gates unmerged, for instance the two
Hadamards between two CNOTs onto the same target on a CZ device, and the
reported depth counts them.  This script recompiles the methods of the
comparison table, once with the benchmark pass and once with a single-qubit
squash added (`AutoSquash` to the device's own single-qubit gates, then
RemoveRedundancies), on the same routed circuits:

  all-to-all   the natural-order circuit, no connectivity constraint
  tket         LexiRoute from graph placement and from line placement, the better kept
  qiskit       VF2Layout / SabreLayout + SabreSwap
  swap         fused swap network (annealed labelling for sparse / RHG)
  pair         pair network (annealed labelling for sparse / RHG)

The squash can also lower the two-qubit count: once the single-qubit gates
between two identical two-qubit gates have merged to nothing, the two cancel.
Both counts are recorded.  The run ends with a comparison of the depths under
the benchmark pass with the stored benchmark results.

The merged circuit is also measured the way a gate-error estimate needs it
(`physical_counts`): two-qubit depth and physical single-qubit gates.  Since
the port of the free start the benchmark records these for every method
itself (`benchmark.compile.gate_metrics`), and `experiments.fidelity_compare`
reads the benchmark results; this script remains as the experiment that
compared the variants of the pair network before the port.  For the RHG pattern the two networks are
also built with the labelling search of `experiments.labelling_compare`
(methods "swap new" and "pair new").  Every pair network is also compiled
without its bootstrap (`experiments.free_start`: a CNOT onto a qubit that is
still in |+> does nothing), as methods "pair free" and "pair new free".

Tket is routed from both of its placements, as in the benchmark
(`benchmark.compile.tket_candidates`), and the better one is kept separately
for each compile step: the placement that is shallower under the benchmark
pass is not always the shallower one after merging.

    uv run python -m experiments.merged_compile            # dense 32, sparse 32, RHG 90 on SC_1..SC_5 (~12 min)
    uv run python -m experiments.merged_compile --only networks   # keep the stored router records
    uv run python -m experiments.merged_compile --topologies SC_1 SC_3
"""
from __future__ import annotations

import argparse
import json
import time
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from pytket import OpType
from pytket.circuit import Circuit
from pytket.passes import AutoSquash, RemoveRedundancies, SequencePass

from benchmark.compile import (compile_fully_connected, compile_on_topology, count_two_qubit, rebase_pass,
                               tket_candidates, to_pytket)
from benchmark.interactions import iqp_circuit
from benchmark.run_benchmark import RESULTS_DIR
from benchmark.topologies import get_topology
from phase_polynomial.common import iqp_physical_circuit
from swapnet.pattern_swapnet import annealed_network, network_circuit, odd_even_network, pattern_angles
from swapnet.swapnet_iqp import dense_swap_network, find_path, random_dense_angles
from swapnet.triangle_network import cx_layers, free_start, network_for, on_device
from experiments.ladder_finish import cut_network

RESULTS = Path(__file__).parent / "results" / "merged_compile.json"
TWO_QUBIT = {"CZ", "CX", "ECR", "ZZPhase", "ISWAPMax"}
CASES = [("dense", 32), ("sparse", 32), ("rhg", 90)]
METHODS = ["all-to-all", "tket", "qiskit", "swap", "pair", "pair free", "swap new", "pair new", "pair new free"]
NETWORK_METHODS = METHODS[3:]
NEW_LABELLING = ("rhg",)      # patterns for which the labelling search of labelling_compare is also run


def squash_pass(gateset: frozenset[str]) -> SequencePass:
    single = {getattr(OpType, g) for g in gateset if g not in TWO_QUBIT}
    return SequencePass([AutoSquash(single), RemoveRedundancies()])


def physical_counts(circ: Circuit) -> dict:
    """What a gate-error estimate needs from a compiled circuit.  Rz is a change of
    reference frame on these devices (no pulse) and the final measurement is the same
    for every method, so both are left out:

      depth_2q     layers of two-qubit gates (longest chain of two-qubit gates)
      single_phys  single-qubit gates other than Rz
    """
    single = sum(1 for cmd in circ.get_commands()
                 if len(cmd.qubits) == 1 and cmd.op.type not in (OpType.Rz, OpType.Measure, OpType.Barrier))
    return {"depth_2q": circ.depth_2q(), "single_phys": single}


def both_depths(circ: Circuit, gateset: frozenset[str]) -> dict:
    """`circ` is already rebased with the benchmark pass."""
    merged = circ.copy()
    squash_pass(gateset).apply(merged)
    return {"depth": circ.depth(), "depth_merged": merged.depth(),
            "two_qubit": count_two_qubit(circ), "two_qubit_merged": count_two_qubit(merged),
            **physical_counts(merged)}


def router_job(job) -> list[dict]:
    pattern, n, seed, name = job
    topo = get_topology(name, n)
    qc = iqp_circuit(pattern, n, seed)
    circ = to_pytket(qc)
    base = {"pattern": pattern, "n": n, "seed": seed, "topology": name}
    out = [{**base, "method": "all-to-all", **both_depths(compile_fully_connected(circ, topo.gateset), topo.gateset)}]
    by = {p: both_depths(c, topo.gateset) for p, (c, _) in tket_candidates(circ, topo).items()}
    plain = min(by, key=lambda p: (by[p]["depth"], by[p]["two_qubit"]))
    merged = min(by, key=lambda p: (by[p]["depth_merged"], by[p]["two_qubit_merged"]))
    out.append({**base, "method": "tket", **by[merged], "depth": by[plain]["depth"], "two_qubit": by[plain]["two_qubit"],
                "placement": plain, "placement_merged": merged, "by_placement": by})
    routed, _, _ = compile_on_topology(circ, topo, "sabre", qc, seed)
    out.append({**base, "method": "qiskit", **both_depths(routed, topo.gateset)})
    return out


def network_job(job) -> list[dict]:
    pattern, n, seed, names, iters, new = job
    qc = iqp_circuit(pattern, n, seed)
    if pattern == "dense":
        angles = random_dense_angles(n, seed)
        swap = None
    else:
        angles = pattern_angles(qc)
        swap = annealed_network(sorted(angles), n, seed, iters)
    edges = sorted(angles)
    ops, layout, _ = network_for(pattern, edges, angles, n, seed=seed, iters=iters)
    out = []
    for name in names:
        topo = get_topology(name, n)
        if not topo.fits(n):
            continue
        try:
            path = find_path(topo.graph, n, budget=300_000, max_starts=30)
        except RuntimeError:
            continue
        base = {"pattern": pattern, "n": n, "seed": seed, "topology": name}
        sq = dense_swap_network(angles, path, topo.num_qubits)[0] if swap is None else \
            network_circuit(swap, angles, path, topo.num_qubits)
        c = to_pytket(sq)
        rebase_pass(topo.gateset).apply(c)
        out.append({**base, "method": "swap", **both_depths(c, topo.gateset)})
        out += pair_records(base, "pair", ops, layout, n, topo)
        if new:
            c = to_pytket(network_circuit(odd_even_network(edges, n, new["swap"]), angles, path, topo.num_qubits))
            rebase_pass(topo.gateset).apply(c)
            out.append({**base, "method": "swap new", "labelling": new["swap"], **both_depths(c, topo.gateset)})
            new_ops, new_layout, _ = cut_network(edges, angles, n, new["pair"], None)
            out += pair_records({**base, "labelling": new["pair"]}, "pair new", new_ops, new_layout, n, topo)
    return out


def pair_records(base: dict, method: str, ops, layout: dict[int, int], n: int, topo) -> list[dict]:
    """The pair network as built, and with the CNOTs onto untouched |+> qubits removed."""
    phys, play, _ = on_device(ops, layout, n, topo)
    c = to_pytket(iqp_physical_circuit(phys, play, topo.num_qubits, n))
    rebase_pass(topo.gateset).apply(c)
    out = [{**base, "method": method, "cx_layers": cx_layers(ops), **both_depths(c, topo.gateset)}]
    fops, start = free_start(ops, layout)
    phys, pstart, _ = on_device(fops, start, n, topo)
    c = to_pytket(iqp_physical_circuit(phys, pstart, topo.num_qubits, n))
    rebase_pass(topo.gateset).apply(c)
    out.append({**base, "method": method + " free", "cx_layers": cx_layers(fops), **both_depths(c, topo.gateset)})
    return out


def stored_labellings(records: list[dict], pattern: str, n: int, seed: int) -> dict[str, list[int]] | None:
    found = {r["method"].split()[0]: r["labelling"] for r in records
             if (r["pattern"], r["n"], r["seed"]) == (pattern, n, seed) and r["method"] in ("swap new", "pair new")}
    return found if set(found) == {"swap", "pair"} else None


def new_labellings(pool: Pool, pattern: str, n: int, seed: int, args) -> dict[str, list[int]]:
    """Labellings from the threshold-cost search (best of `--chains` chains), for both networks."""
    from experiments.ladder_finish import annealed_labelling
    from experiments.labelling_compare import best_labelling
    angles = pattern_angles(iqp_circuit(pattern, n, seed))
    edges = sorted(angles)
    swap_old = annealed_network(edges, n, seed, args.iters)
    pair_old = annealed_labelling(edges, n, angles, seed, args.iters)
    return {"swap": best_labelling(pool, "swap", pattern, n, seed, list(swap_old.labelling), args.chains, args.iters_new)[0],
            "pair": best_labelling(pool, "pair", pattern, n, seed, pair_old, args.chains, args.iters_new)[0]}


def check(records: list[dict]) -> None:
    """Depths under the benchmark pass against the stored benchmark results."""
    stored: dict[tuple, int] = {}
    for method, file in (("tket", "phase.json"), ("qiskit", "phase_sabre.json"), ("swap", "swapnet.json"),
                         ("swap", "swapnet_patterns_softmax.json"), ("pair", "triangle_bootstrap.json")):
        if not (RESULTS_DIR / file).exists():
            continue
        for r in json.loads((RESULTS_DIR / file).read_text()):
            if "depth_h" in r:
                stored[(method, r["topology"], r["pattern"], r["n"], r["seed"])] = r["depth_h"]
                if method == "tket":
                    stored[("all-to-all", r["topology"], r["pattern"], r["n"], r["seed"])] = r["depth_fc"]
    stats = defaultdict(lambda: [0, 0, 0])
    for r in records:
        key = (r["method"], r["topology"], r["pattern"], r["n"], r["seed"])
        if key in stored:
            s = stats[r["method"]]
            s[0] += 1
            s[1] += int(stored[key] == r["depth"])
            s[2] = max(s[2], abs(stored[key] - r["depth"]))
    print("\ncheck against the stored benchmark results (benchmark pass):")
    for m in METHODS:
        if m in stats:
            total, same, worst = stats[m]
            print(f"  {m:<11} {same} of {total} depths identical, largest difference {worst}")
    by_config: dict[tuple, list[tuple[int, int]]] = defaultdict(list)
    for r in records:
        key = (r["method"], r["topology"], r["pattern"], r["n"], r["seed"])
        if key in stored:
            by_config[(r["method"], r["pattern"], r["n"], r["topology"])].append((stored[key], r["depth"]))
    for (m, pattern, n, top), pairs in sorted(by_config.items()):
        a, b = np.mean([p[0] for p in pairs]), np.mean([p[1] for p in pairs])
        if abs(a - b) > 0.5:
            print(f"  differs: {m} {pattern} n={n} {top}: stored mean {a:.0f}, now {b:.0f} ({len(pairs)} instances)")


def report(records: list[dict]) -> None:
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for r in records:
        groups[(r["pattern"], r["n"], r["topology"], r["method"])].append(r)
    for pattern, n in CASES:
        tops = sorted({k[2] for k in groups if k[:2] == (pattern, n)})
        if not tops:
            continue
        print(f"\n{pattern} n={n}: depth -> depth with merging (two-qubit gates -> with merging)")
        print(f"  {'device':<6} " + " ".join(f"{m:>28}" for m in METHODS))
        for t in tops:
            cells = []
            for m in METHODS:
                rs = groups.get((pattern, n, t, m))
                if not rs:
                    cells.append("-")
                    continue
                cells.append(f"{np.mean([r['depth'] for r in rs]):.0f} -> {np.mean([r['depth_merged'] for r in rs]):.0f} "
                             f"({np.mean([r['two_qubit'] for r in rs]):.0f} -> "
                             f"{np.mean([r['two_qubit_merged'] for r in rs]):.0f})")
            print(f"  {t:<6} " + " ".join(f"{c:>28}" for c in cells))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--topologies", nargs="*", default=["SC_1", "SC_2", "SC_3", "SC_4", "SC_5"])
    ap.add_argument("--patterns", nargs="*", default=[p for p, _ in CASES])
    ap.add_argument("--instances", type=int, default=20, help="router instances per configuration")
    ap.add_argument("--net-instances", type=int, default=3, help="network instances for the sparse pattern")
    ap.add_argument("--iters", type=int, default=200_000, help="labelling iterations (pipeline default)")
    ap.add_argument("--chains", type=int, default=20, help="chains of the labelling search (methods 'swap new', 'pair new')")
    ap.add_argument("--iters-new", type=int, default=100_000, help="iterations per target round of that search")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--out", type=Path, default=RESULTS)
    ap.add_argument("--report", action="store_true", help="only print the stored results")
    ap.add_argument("--only", choices=["networks", "routers"], help="rerun one half and keep the stored records of the other")
    ap.add_argument("--fresh-labellings", action="store_true", help="rerun the labelling search instead of reusing stored labellings")
    args = ap.parse_args()
    if args.report:
        records = json.loads(args.out.read_text())
        report(records)
        check(records)
        return
    router_jobs, net_jobs = [], []
    for pattern, n in CASES:
        if pattern not in args.patterns:
            continue
        names = [t for t in args.topologies if get_topology(t, n).fits(n)]
        router_jobs += [(pattern, n, seed, t) for t in names for seed in range(args.instances)]
        net_jobs += [(pattern, n, seed, names, args.iters, pattern in NEW_LABELLING)
                     for seed in range(args.net_instances if pattern == "sparse" else 1)]
    old = json.loads(args.out.read_text()) if args.out.exists() else []
    records, t0 = [], time.time()
    if args.only == "networks":
        records, router_jobs = [r for r in old if r["method"] not in NETWORK_METHODS], []
    elif args.only == "routers":
        records, net_jobs = [r for r in old if r["method"] in NETWORK_METHODS], []
    with Pool(args.workers) as pool:
        for i, (pattern, n, seed, names, iters, new) in enumerate(net_jobs):
            if new:
                labels = None if args.fresh_labellings else stored_labellings(old, pattern, n, seed)
                net_jobs[i] = (pattern, n, seed, names, iters, labels or new_labellings(pool, pattern, n, seed, args))
                print(f"labellings {pattern} n={n} seed {seed}: {'stored' if labels else 'searched'} ({time.time() - t0:.0f} s)", flush=True)
        for i, res in enumerate(pool.imap_unordered(network_job, net_jobs), 1):
            records += res
            print(f"networks {i}/{len(net_jobs)} ({time.time() - t0:.0f} s)", flush=True)
        for i, res in enumerate(pool.imap_unordered(router_job, router_jobs), 1):
            records += res
            if i % 20 == 0 or i == len(router_jobs):
                print(f"routers {i}/{len(router_jobs)} ({time.time() - t0:.0f} s)", flush=True)
                args.out.parent.mkdir(parents=True, exist_ok=True)
                args.out.write_text(json.dumps(records, indent=1))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(records, indent=1))
    report(records)
    check(records)


if __name__ == "__main__":
    main()
