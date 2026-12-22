"""Free pairs of the left-movers: alternate the order of the two CNOT layers.

In a round of the pair network every target wire receives two CNOTs, one from
each neighbour.  After the first of them it holds, for a moment, the pair of
two tokens that are two positions apart, and a term between them can have its
Rz there at no cost.  With the rightward CNOTs first (what `PairNetwork` does)
these are pairs of two right-movers; with the leftward CNOTs first they are
pairs of two left-movers.  The order cannot be chosen per wire without adding
depth: a control wire serves both its neighbours, one per layer, so if one
target takes its left CNOT first, so must the next one, all along the line.
It can be chosen per round.  `AlternatingPairNetwork` puts the right layer
first in even rounds and the left layer first in odd rounds, so both kinds of
free pair are available.

The experiment compares the two networks on the same instances: the new
labelling search of `labelling_compare` (threshold cost, the network's own
realisation table, best of `--chains` chains), then compilation on the devices.

    uv run python -m experiments.free_pairs --verify
    uv run python -m experiments.free_pairs                 # RHG 18/44/90 and sparse 32 (~15 min)
"""
from __future__ import annotations

import argparse
import json
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from benchmark.topologies import get_topology
from experiments.labelling_compare import PATIENCE, start_labelling
from experiments.ladder_finish import anneal_cut_aware, annealed_labelling, cut_network
from experiments.term_dropping import meeting_rounds
from phase_polynomial.common import instance, measure, verify_network
from swapnet.triangle_network import PairNetwork, on_device

RESULTS = Path(__file__).parent / "results" / "free_pairs.json"


class AlternatingPairNetwork(PairNetwork):
    """Right layer first in even rounds, left layer first in odd rounds."""

    def run_round(self, r: int) -> None:
        ks = list(range(r % 2, self.W, 2))

        def right() -> None:
            for k in ks:
                if k + 1 <= self.W - 1:
                    self.cx(k, k + 1)
            self.step(f"round {r} right")

        def left() -> None:
            for k in ks:
                if k >= 1:
                    self.cx(k, k - 1)
            self.step(f"round {r} left")

        for layer in ((right, left) if r % 2 == 0 else (left, right)):
            layer()
        for k in ks:
            self.v[k], self.v[k + 1] = self.v[k + 1], self.v[k]
        self.check()
        self.round_end.append(len(self.ops))


NETWORKS = {"right first": PairNetwork, "alternating": AlternatingPairNetwork}


def chain(job) -> tuple[tuple, list[int]]:
    """One walk of the target round downwards (as in `labelling_compare.chain`)."""
    variant, pattern, n, seed, old, kind, chain_seed, iters = job
    network = NETWORKS[variant]
    _, angles = instance(pattern, n, seed)
    edges = sorted(angles)
    rng = np.random.default_rng(10_000 * (seed + 1) + chain_seed)
    lab = start_labelling(kind, edges, n, old, rng)
    table = meeting_rounds(n, network)

    def score(l: list[int]) -> tuple[int, int]:
        res = cut_network(edges, angles, n, l, None, network=network)[2]
        return res["layers"], res["cx"]

    where = {q: k for k, q in enumerate(lab)}
    first = max(int(table[where[a], where[b]]) for a, b in edges) - 1
    best, warm, fails = (score(lab), lab), lab, 0
    for rounds in range(first, -1, -1):
        warm, cost = anneal_cut_aware(edges, n, warm, rounds, rng, iters, table)
        if cost == 0:
            fails = 0
            s = score(warm)
            if s < best[0]:
                best = (s, warm)
        else:
            fails += 1
            if fails > PATIENCE:
                break
    return best


def run(pool: Pool, pattern: str, n: int, seed: int, args) -> list[dict]:
    _, angles = instance(pattern, n, seed)
    edges = sorted(angles)
    old = annealed_labelling(edges, n, angles, seed, args.iters_old)
    kinds = (["old", "rcm"] + ["random"] * args.chains)[:args.chains]
    records = []
    for variant, network in NETWORKS.items():
        results = pool.map(chain, [(variant, pattern, n, seed, old, kind, c, args.iters) for c, kind in enumerate(kinds)])
        scores = sorted(r[0] for r in results)
        _, lab = min(results, key=lambda r: r[0])
        ops, layout, res = cut_network(edges, angles, n, lab, None, network=network)
        table = meeting_rounds(n, network)
        plain = meeting_rounds(n, PairNetwork) if variant != "right first" else table
        where = {q: k for k, q in enumerate(lab)}
        rec = {"pattern": pattern, "n": n, "seed": seed, "terms": len(edges), "variant": variant,
               "rounds": res["rounds"], "layers": res["layers"], "cx": res["cx"],
               "best_chain": scores[0], "median_chain": scores[len(scores) // 2], "worst_chain": scores[-1]}
        for name in args.topologies:
            topo = get_topology(name, n)
            if not topo.fits(n):
                continue
            try:
                phys, play, _ = on_device(ops, layout, n, topo)
            except RuntimeError:
                continue
            m = measure(phys, play, topo, n)
            rec[name] = [m["depth_h"], m["two_qubit_h"]]
        records.append(rec)
    return records


def report(records: list[dict], topologies: list[str]) -> None:
    for pattern, n in sorted({(r["pattern"], r["n"]) for r in records}):
        rs = [r for r in records if (r["pattern"], r["n"]) == (pattern, n)]
        seeds = len({r["seed"] for r in rs})
        print(f"\n{pattern} n={n} ({seeds} instance{'s' if seeds > 1 else ''})")
        print(f"  {'variant':<12} {'rounds':>6} {'layers':>7} {'CNOTs':>6} {'median chain':>13} "
              + " ".join(f"{t + ' depth / 2q':>18}" for t in topologies))
        for variant in NETWORKS:
            sel = [r for r in rs if r["variant"] == variant]
            mean = lambda k: float(np.mean([r[k] for r in sel]))
            cells = []
            for t in topologies:
                s = [r[t] for r in sel if t in r]
                cells.append(f"{np.mean([x[0] for x in s]):.0f} / {np.mean([x[1] for x in s]):.0f}" if s else "-")
            med = float(np.mean([r["median_chain"][0] for r in sel]))
            print(f"  {variant:<12} {mean('rounds'):>6.1f} {mean('layers'):>7.1f} {mean('cx'):>6.0f} {med:>13.1f} "
                  + " ".join(f"{c:>18}" for c in cells))


def verify() -> None:
    for pattern, n, seed in (("rhg", 18, 1), ("sparse", 8, 1), ("sparse", 10, 2), ("sparse", 12, 3), ("dense", 7, 0), ("dense", 8, 0)):
        _, angles = instance(pattern, n, seed)
        edges = sorted(angles)
        table = meeting_rounds(n, AlternatingPairNetwork)
        rng = np.random.default_rng(seed)
        for trial in range(4):
            lab = [int(q) for q in rng.permutation(n)]
            if trial:
                where = {q: k for k, q in enumerate(lab)}
                last = max(int(table[where[a], where[b]]) for a, b in edges)
                lab, _ = anneal_cut_aware(edges, n, lab, max(0, last - 1 - trial), rng, 3000, table)
            ops, layout, res = cut_network(edges, angles, n, lab, None, network=AlternatingPairNetwork)
            verify_network(ops, layout, angles, n, label=f"alternating {pattern} n={n} trial {trial}")
            # the table predicts the round of the last term exactly
            where = {q: k for k, q in enumerate(lab)}
            assert res["rounds"] == max(int(table[where[a], where[b]]) for a, b in edges), "table disagrees with the network"
        both = (meeting_rounds(n, AlternatingPairNetwork) < meeting_rounds(n, PairNetwork)).sum() // 2
        print(f"verify {pattern:6s} n={n}: alternating network matches the ideal distribution (4 labellings); "
              f"{both} position pairs are realised earlier than with the right layer always first")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--patterns", nargs="*", default=["rhg", "sparse"])
    ap.add_argument("--sizes", nargs="*", type=int, default=None, help="default: 18 44 90 for rhg, 32 for sparse")
    ap.add_argument("--seeds", type=int, default=3, help="instances for the sparse pattern")
    ap.add_argument("--topologies", nargs="*", default=["SC_1", "SC_3"])
    ap.add_argument("--chains", type=int, default=20)
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--iters-old", type=int, default=200_000)
    ap.add_argument("--iters", type=int, default=100_000, help="iterations per target round")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--out", type=Path, default=RESULTS)
    args = ap.parse_args()
    if args.verify:
        verify()
        return
    records, t0 = [], time.time()
    with Pool(args.workers) as pool:
        for pattern in args.patterns:
            for n in args.sizes or ([18, 44, 90] if pattern == "rhg" else [32]):
                for seed in range(1 if pattern == "rhg" else args.seeds):
                    records += run(pool, pattern, n, seed, args)
                    print(f"done {pattern} n={n} seed {seed} ({time.time() - t0:.0f} s)", flush=True)
                    args.out.parent.mkdir(parents=True, exist_ok=True)
                    args.out.write_text(json.dumps(records, indent=1))
    report(records, args.topologies)


if __name__ == "__main__":
    main()
