"""Truncated odd-even swap network for arbitrary IQP interaction patterns (sparse, RHG, ...).

A k=2 IQP layer is a set of edges E, each needing one ZZ(θ) between its two logical
qubits, which on a line of physical qubits must be adjacent at that moment.  The
dense odd-even transposition network of `swapnet_iqp` brings every pair together
once in n rounds; for a sparser pattern it is run under a labelling chosen so that
every edge meets early, and stopped as soon as the last edge is covered:

  * the labelling (logical qubit -> starting position) is found by the search of
    `swapnet.labelling`: a threshold cost on the rounds in which the edges meet,
    lowered one round at a time, best of many chains (`searched_network`); the
    older soft-maximum annealing (`annealed_network`, `--softmax`) is kept for
    comparison;
  * swaps on edges carry the ZZ (fused block, 3 CX), swaps on non-edges are bare
    (3 CX) and are dropped when neither qubit has an uncovered partner left;
  * edges adjacent at the start on the wrong parity, which round 1 would pull
    apart, get a standalone ZZ (2 CX) first, and so do all edges still uncovered
    once they are all adjacent.

The network ends in some permutation of the line, which commutes with the final
Hadamard layer and is absorbed into the measurement wiring.

    uv run python -m swapnet.pattern_swapnet --verify
    uv run python -m swapnet.pattern_swapnet --patterns sparse rhg
    uv run python -m swapnet.pattern_swapnet --patterns local --out src/benchmark/results/swapnet_local.json
    uv run python -m swapnet.pattern_swapnet --softmax     # the older labelling -> results/swapnet_patterns_softmax.json
"""

from __future__ import annotations

import argparse
import json
import math
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit

from multiprocessing import Pool

from benchmark.compile import fully_connected_metrics, gate_metrics, rebase_pass, to_pytket, with_suffix
from benchmark.interactions import RHG_SIZES, iqp_circuit
from benchmark.run_benchmark import RESULTS_DIR, SCALING_SIZES, load_results
from benchmark.topologies import DEVICE_NAMES, REFERENCE_NAMES, Topology, get_topology
from swapnet.swapnet_iqp import find_path, fused_block

Pair = tuple[int, int]
Op = tuple  # ("fused", k, a, b) | ("bare", k) | ("zz", k, a, b): positions k, k+1; logical a, b


# --------------------------------------------------------------------------- instances


def pattern_angles(qc: QuantumCircuit) -> dict[Pair, float]:
    angles: dict[Pair, float] = {}
    for inst in qc.data:
        if inst.operation.name == "rzz":
            a, b = (qc.find_bit(q).index for q in inst.qubits)
            angles[(min(a, b), max(a, b))] = float(inst.operation.params[0])
    return angles


def instance(pattern: str, n: int, seed: int) -> tuple[QuantumCircuit, list[Pair]]:
    qc = iqp_circuit(pattern, n, seed)
    return qc, sorted(pattern_angles(qc))


# --------------------------------------------------------------------------- network


@dataclass
class Network:
    n: int
    labelling: list[int]        # initial position -> logical qubit
    rounds: list[list[Op]]
    final: list[int]            # final position -> logical qubit

    @property
    def swaps(self) -> int:
        return sum(1 for r in self.rounds for op in r if op[0] in ("fused", "bare"))

    @property
    def bare_swaps(self) -> int:
        return sum(1 for r in self.rounds for op in r if op[0] == "bare")

    @property
    def swap_rounds(self) -> int:
        return sum(1 for r in self.rounds if any(op[0] in ("fused", "bare") for op in r))

    @property
    def cx(self) -> int:
        return sum({"fused": 3, "bare": 3, "zz": 2}[op[0]] for r in self.rounds for op in r)


class _State:
    """Arrangement plus the uncovered edge set."""

    def __init__(self, edges: list[Pair], n: int, labelling: list[int]):
        self.n = n
        self.pos = list(labelling)                  # position -> logical
        self.partners: list[set[int]] = [set() for _ in range(n)]
        for a, b in edges:
            self.partners[a].add(b)
            self.partners[b].add(a)
        self.uncovered = len(edges)

    def apply(self, ops: list[Op]) -> None:
        for op in ops:
            if op[0] in ("fused", "zz"):
                self.partners[op[2]].discard(op[3])
                self.partners[op[3]].discard(op[2])
                self.uncovered -= 1
            if op[0] in ("fused", "bare"):
                k = op[1]
                self.pos[k], self.pos[k + 1] = self.pos[k + 1], self.pos[k]

    def adjacent_uncovered(self) -> list[int]:
        return [k for k in range(self.n - 1) if self.pos[k + 1] in self.partners[self.pos[k]]]


def odd_even_network(edges: list[Pair], n: int, labelling: list[int] | None = None) -> Network:
    """The odd-even transposition network under `labelling`, stopped once every edge is covered."""
    labelling = list(labelling) if labelling is not None else list(range(n))
    st = _State(edges, n, labelling)
    rounds: list[list[Op]] = []
    r = 0
    while st.uncovered:
        adj = st.adjacent_uncovered()
        if len(adj) == st.uncovered:                      # everything left is adjacent: finish with ZZs
            ops = [("zz", k, st.pos[k], st.pos[k + 1]) for k in adj]
            st.apply(ops)
            rounds.append(ops)
            break
        # adjacent uncovered edges of the other parity would be pulled apart by this
        # round and only meet again at the far end: cover them standalone first
        pre = [("zz", k, st.pos[k], st.pos[k + 1]) for k in adj if k % 2 != r % 2]
        if pre:
            st.apply(pre)
            rounds.append(pre)
        ops = []
        for k in range(r % 2, n - 1, 2):
            a, b = st.pos[k], st.pos[k + 1]
            if b in st.partners[a]:
                ops.append(("fused", k, a, b))
            elif st.partners[a] or st.partners[b]:
                ops.append(("bare", k))
        st.apply(ops)
        rounds.append(ops)
        r += 1
        if r > n + 1:
            raise RuntimeError("odd-even network did not cover the pattern")
    return Network(n, labelling, rounds, list(st.pos))


# --------------------------------------------------------------------------- labelling


def meet_round_table(n: int) -> np.ndarray:
    """M[i, j]: round of the odd-even network in which the elements starting at
    positions i and j are swapped (0 for initially adjacent positions)."""
    M = np.zeros((n, n), dtype=int)
    arr = list(range(n))
    for r in range(1, n + 1):
        for k in range((r - 1) % 2, n - 1, 2):
            a, b = arr[k], arr[k + 1]
            if abs(a - b) != 1 and M[a, b] == 0:
                M[a, b] = M[b, a] = r
            arr[k], arr[k + 1] = arr[k + 1], arr[k]
    return M


def anneal_labelling(edges: list[Pair], n: int, rng: np.random.Generator, iters: int = 200_000,
                     tau: float = 1.5, t0: float = 3.0, t1: float = 0.01,
                     start: list[int] | None = None, fixed: dict[int, int] | None = None) -> list[int]:
    """Simulated annealing over labellings, minimising the soft maximum
    τ·ln Σ_edges exp(M[w(a)][w(b)]/τ) of the meeting rounds.  Moves exchange the
    positions of two qubits; the temperature decays geometrically from t0 to t1.
    `start` is an initial labelling (position -> logical), random by default;
    `fixed` pins logical qubits to positions (never moved).
    Returns the labelling as position -> logical qubit."""
    M = meet_round_table(n)
    A = np.array([a for a, _ in edges])
    B = np.array([b for _, b in edges])

    def score(where: np.ndarray) -> float:
        return float(tau * np.log(np.exp(M[where[A], where[B]] / tau).sum()))

    where = rng.permutation(n)                  # logical -> position
    if start is not None:
        for k, q in enumerate(start):
            where[q] = k
    pinned = set()
    for q, k in (fixed or {}).items():          # put q at k by exchanging with the occupant
        other = int(np.flatnonzero(where == k)[0])
        where[other], where[q] = where[q], k
        pinned.add(q)
    c = score(where)
    best, bc = where.copy(), c
    for it in range(iters):
        T = t0 * (t1 / t0) ** (it / iters)
        i, j = rng.integers(n, size=2)
        if i == j or i in pinned or j in pinned:
            continue
        cand = where.copy()
        cand[i], cand[j] = cand[j], cand[i]
        cc = score(cand)
        if cc <= c or rng.random() < math.exp((c - cc) / T):
            where, c = cand, cc
            if c < bc:
                best, bc = where.copy(), c
    labelling = [0] * n
    for q, k in enumerate(best):
        labelling[k] = q
    return labelling


def annealed_network(edges: list[Pair], n: int, seed: int = 0, iters: int = 200_000) -> Network:
    """Best of three annealing runs: from the identity labelling, from a reverse
    Cuthill–McKee ordering of the interaction graph (a bandwidth heuristic that
    already places chains and lattices well), and from a random labelling."""
    import networkx as nx

    rng = np.random.default_rng(seed)
    g = nx.Graph(edges)
    g.add_nodes_from(range(n))
    starts = [list(range(n)), list(nx.utils.reverse_cuthill_mckee_ordering(g)), None]
    best: Network | None = None
    for start in starts:
        net = odd_even_network(edges, n, anneal_labelling(edges, n, rng, iters, start=start))
        if best is None or (len(net.rounds), net.cx) < (len(best.rounds), best.cx):
            best = net
    assert best is not None
    return best


# --------------------------------------------------------------------------- circuits


def network_circuit(net: Network, angles: dict[Pair, float], path: list[int] | None = None,
                    num_qubits: int | None = None, measure: bool = True) -> QuantumCircuit:
    n = net.n
    path = path or list(range(n))
    qc = QuantumCircuit(num_qubits or (max(path) + 1), n if measure else 0)
    qc.h(path)
    for ops in net.rounds:
        for op in ops:
            k = op[1]
            p, q = path[k], path[k + 1]
            if op[0] == "fused":
                fused_block(qc, p, q, angles[(min(op[2], op[3]), max(op[2], op[3]))])
            elif op[0] == "bare":
                qc.cx(p, q)
                qc.cx(q, p)
                qc.cx(p, q)
            else:
                qc.rzz(angles[(min(op[2], op[3]), max(op[2], op[3]))], p, q)
    qc.h(path)
    if measure:
        for k in range(n):
            qc.measure(path[k], net.final[k])
    return qc


def compile_network(net: Network, angles: dict[Pair, float], topology: Topology, path: list[int]) -> dict:
    """Depth and gate counts in both conventions of `benchmark.compile.gate_metrics`."""
    qc = network_circuit(net, angles, path, topology.num_qubits)
    circ = to_pytket(qc)
    rebase_pass(topology.gateset).apply(circ)
    return with_suffix(gate_metrics(circ, topology), "h")


def searched_network(edges: list[Pair], n: int, seed: int = 0, chains: int = 20, iters: int | None = None,
                     pool: Pool | None = None) -> Network:
    """The network under the labelling of `swapnet.labelling.search` (threshold cost, best of `chains` chains)."""
    from swapnet.labelling import search

    lab, _, _ = search("swap", edges, n, seed, chains, iters, pool)
    return odd_even_network(edges, n, lab)


# --------------------------------------------------------------------------- verification


def _permutation_circuit(src: list[int], dst: list[int]) -> QuantumCircuit:
    """Swaps turning arrangement `src` (position -> logical) into `dst`."""
    n = len(src)
    arr = list(src)
    qc = QuantumCircuit(n)
    for k in range(n):
        j = arr.index(dst[k])
        if j != k:
            qc.swap(k, j)
            arr[k], arr[j] = arr[j], arr[k]
    return qc


def verify(pattern: str = "sparse", n: int = 7, seed: int = 1, searched: bool = True) -> None:
    """n ≤ 8: full unitary check against P·D; larger n: output distribution check."""
    from qiskit.quantum_info import Operator, Statevector

    qc_ideal, edges = instance(pattern, n, seed)
    angles = pattern_angles(qc_ideal)
    net = searched_network(edges, n, seed, chains=6, iters=4000) if searched else annealed_network(edges, n, seed, iters=5000)
    covered = {tuple(sorted((op[2], op[3]))) for r in net.rounds for op in r if op[0] != "bare"}
    assert covered == set(edges), "covered edges differ"
    qc = network_circuit(net, angles, measure=False)
    if n <= 8:
        where = {q: k for k, q in enumerate(net.labelling)}
        ref = QuantumCircuit(n)
        ref.h(range(n))
        for (a, b), th in angles.items():
            ref.rzz(th, where[a], where[b])
        ref.h(range(n))
        perm = _permutation_circuit(net.labelling, net.final)
        assert Operator(qc).equiv(Operator(ref).compose(Operator(perm))), "circuit != P·D"
        how = "circuit equals P·D"
    else:
        probs = Statevector(qc).probabilities()
        ideal = Statevector(qc_ideal.remove_final_measurements(inplace=False)).probabilities()
        idx = np.arange(len(probs))
        relabelled = np.zeros_like(idx)
        for k in range(n):                       # physical position k holds logical final[k]
            relabelled |= ((idx >> k) & 1) << net.final[k]
        dist = np.zeros_like(probs)
        np.add.at(dist, relabelled, probs)
        assert np.allclose(dist, ideal), "output distribution differs"
        how = "output distribution matches"
    print(f"verify {pattern} n={n} ({'searched' if searched else 'soft-maximum'} labelling): {len(net.rounds)} rounds, "
          f"{net.swaps} swaps: {how}")


# --------------------------------------------------------------------------- driver


def baseline_means(router: str, pattern: str) -> dict[tuple[str, int], float]:
    path = RESULTS_DIR / ("scaling.json" if router == "pytket" else f"scaling_{router}.json")
    if not path.exists():
        return {}
    acc: dict[tuple[str, int], list[int]] = {}
    for r in load_results(path):
        if r["pattern"] == pattern:
            acc.setdefault((r["topology"], r["n"]), []).append(r["depth_h"])
    return {k: float(np.mean(v)) for k, v in acc.items()}


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--patterns", nargs="*", default=["sparse", "rhg"])
    ap.add_argument("--sizes", nargs="*", type=int, default=None)
    ap.add_argument("--topologies", nargs="*", default=[t for t in DEVICE_NAMES + REFERENCE_NAMES if not t.startswith("FC")],
                    help="default: the superconducting devices and the reference chain, ring and ladder")
    ap.add_argument("--instances", type=int, default=3, help="instances per size for the sparse pattern")
    ap.add_argument("--chains", type=int, default=20, help="chains of the labelling search")
    ap.add_argument("--iters", type=int, default=None,
                    help="iterations of one anneal (default: 3000 per qubit, at most 100000; with --softmax 200000)")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--softmax", action="store_true",
                    help="the older soft-maximum labelling (default out: swapnet_patterns_softmax.json)")
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args(argv)
    if args.verify:
        for searched in (True, False):
            verify("sparse", 7, 1, searched)
            verify("sparse", 12, 2, searched)
            verify("rhg", 18, 0, searched)
        return
    out = args.out or RESULTS_DIR / ("swapnet_patterns_softmax.json" if args.softmax else "swapnet_patterns.json")

    records: list[dict] = []
    paths: dict[tuple[str, int], list[int] | None] = {}
    with Pool(args.workers) as pool:
        for pattern in args.patterns:
            sizes = args.sizes or (RHG_SIZES if pattern == "rhg" else SCALING_SIZES[pattern])
            base = {r: baseline_means(r, pattern) for r in ("pytket", "sabre")}
            instances = args.instances if pattern == "sparse" else 1
            print(f"\n{pattern}: depth D_H (mean over {instances} instance(s))")
            print(f"{'topology':8s} {'n':>3s} {'D_FC':>5s} {'swapnet':>8s} {'weighted':>8s} {'pytket':>7s} {'sabre':>7s}  rounds swaps(bare)")
            for n in sizes:
                if pattern == "rhg" and n not in RHG_SIZES:
                    continue
                t0 = time.time()
                nets = {}
                for seed in range(instances):
                    qc, edges = instance(pattern, n, seed)
                    nets[seed] = (qc, annealed_network(edges, n, seed, args.iters or 200_000) if args.softmax
                                  else searched_network(edges, n, seed, args.chains, args.iters, pool))
                for name in args.topologies:
                    topo = get_topology(name, n)
                    if not topo.fits(n):
                        continue
                    if (name, n) not in paths:
                        try:
                            paths[(name, n)] = find_path(topo.graph, n, budget=300_000, max_starts=30)
                        except RuntimeError:
                            paths[(name, n)] = None
                    path = paths[(name, n)]
                    depths: list[int] = []
                    weighted: list[float] = []
                    dfc: list[int] = []
                    for seed, (qc, net) in nets.items():
                        angles = pattern_angles(qc)
                        rec = dict(method="swapnet", labelling="softmax" if args.softmax else "search", topology=name,
                                   pattern=pattern, n=n, seed=seed, **fully_connected_metrics(qc, topo),
                                   rounds=len(net.rounds), swap_rounds=net.swap_rounds, swaps=net.swaps,
                                   bare_swaps=net.bare_swaps, cx=net.cx, path=path, order=list(net.labelling))
                        dfc.append(rec["depth_fc"])
                        if path is not None:
                            rec.update(compile_network(net, angles, topo, path))
                            depths.append(rec["depth_h"])
                            weighted.append(rec["depth_w_h"])
                        records.append(rec)
                    pk, sb = base["pytket"].get((name, n)), base["sabre"].get((name, n))
                    ex = nets[0][1]
                    print(f"{name:8s} {n:3d} {np.mean(dfc):5.0f} {np.mean(depths) if depths else float('nan'):8.0f} "
                          f"{np.mean(weighted) if weighted else float('nan'):8.1f} "
                          f"{'-' if pk is None else round(pk):>7} {'-' if sb is None else round(sb):>7}  "
                          f"{len(ex.rounds):4d}  {ex.swaps}({ex.bare_swaps})"
                          + ("" if path else "   (no path of this length in the device)"), flush=True)
                print(f"   [{time.time() - t0:.0f} s]", flush=True)
                out.parent.mkdir(parents=True, exist_ok=True)
                out.write_text(json.dumps(records, indent=1))
    print(f"\nwrote {len(records)} records to {out}")


if __name__ == "__main__":
    main()
