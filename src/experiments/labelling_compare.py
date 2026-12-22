"""Old against new labelling cost, for the swap network and the pair network.

The pipeline's labelling (`pattern_swapnet.anneal_labelling`) minimises a soft
maximum of the meeting rounds of the swap network.  The threshold cost of
`ladder_finish` instead charges every term that meets after a target round,
and the target is lowered one round at a time, each anneal starting from the
previous labelling.  For the pair network it uses the network's own
realisation table, which also contains the pairs that appear for free between
the two layers of a round (two right-movers two positions apart); the swap
network has no such pairs.

A single chain of anneals is unreliable (RHG n=90: anything from 19 to 38
rounds depending on the start and the random stream), so `--chains` chains are
run in parallel from different starts (the old labelling, a reverse
Cuthill-McKee order, random orders) and the best network is kept.

  swap network   old labelling | new labelling
  pair network   old labelling | new labelling | new labelling + ladders

Both networks are compiled on the devices with the benchmark's own measure.

    uv run python -m experiments.labelling_compare                 # RHG 18/44/90 and sparse 32 (~8 min)
    uv run python -m experiments.labelling_compare --patterns rhg --sizes 90
"""
from __future__ import annotations

import argparse
import json
import time
from multiprocessing import Pool
from pathlib import Path

import networkx as nx
import numpy as np

from benchmark.topologies import get_topology
from experiments.ladder_finish import (anneal_cut_aware, anneal_threshold, annealed_labelling, cut_network,
                                       positions_after)
from experiments.term_dropping import meeting_rounds
from phase_polynomial.common import instance, measure
from swapnet.pattern_swapnet import annealed_network, compile_network, meet_round_table, odd_even_network
from swapnet.swapnet_iqp import find_path
from swapnet.triangle_network import on_device

RESULTS = Path(__file__).parent / "results" / "labelling_compare.json"
PATIENCE = 8


def start_labelling(kind: str, edges, n: int, old: list[int], rng: np.random.Generator) -> list[int]:
    if kind == "old":
        return list(old)
    if kind == "rcm":
        g = nx.Graph(edges)
        g.add_nodes_from(range(n))
        return list(nx.utils.reverse_cuthill_mckee_ordering(g))
    return [int(q) for q in rng.permutation(n)]


def chain(job) -> tuple[tuple, list[int], int]:
    """One walk of the target round downwards.  A target that still has late terms
    does not end the walk (the next one often succeeds again); it ends after
    PATIENCE failures in a row.  Returns (score, labelling, target) of the best
    labelling with no late term, scored on the real network."""
    network, pattern, n, seed, old, kind, chain_seed, iters = job
    _, angles = instance(pattern, n, seed)
    edges = sorted(angles)
    rng = np.random.default_rng(10_000 * (seed + 1) + chain_seed)
    lab = start_labelling(kind, edges, n, old, rng)
    if network == "pair":
        table = meeting_rounds(n)
        anneal = lambda start, rounds: anneal_cut_aware(edges, n, start, rounds, rng, iters, table)
        score = lambda l: (lambda r: (r["layers"], r["cx"]))(cut_network(edges, angles, n, l, None)[2])
    else:
        # two qubits swapped in round r are adjacent after round r−1, where a plain ZZ finishes them
        table = np.maximum(meet_round_table(n) - 1, 0)
        anneal = lambda start, rounds: anneal_threshold(edges, n, start, rounds, table,
                                                        positions_after(n, rounds), rng, iters)
        score = lambda l: (lambda net: (len(net.rounds), net.cx))(odd_even_network(edges, n, l))
    where = {q: k for k, q in enumerate(lab)}
    first = max(int(table[where[a], where[b]]) for a, b in edges) - 1
    best, warm, fails = (score(lab), lab, first + 1), lab, 0
    for rounds in range(first, -1, -1):
        warm, cost = anneal(warm, rounds)
        if cost == 0:
            fails = 0
            s = score(warm)
            if s < best[0]:
                best = (s, warm, rounds)
        else:
            fails += 1
            if fails > PATIENCE:
                break
    return best


def best_labelling(pool: Pool, network: str, pattern: str, n: int, seed: int, old: list[int],
                   chains: int, iters: int) -> tuple[list[int], int, list[tuple]]:
    kinds = ["old", "rcm"] + ["random"] * max(0, chains - 2)
    jobs = [(network, pattern, n, seed, old, kind, c, iters) for c, kind in enumerate(kinds[:chains])]
    results = pool.map(chain, jobs)
    score, lab, target = min(results, key=lambda r: r[0])
    return lab, target, sorted(r[0] for r in results)


def run(pool: Pool, pattern: str, n: int, seed: int, args) -> list[dict]:
    _, angles = instance(pattern, n, seed)
    edges = sorted(angles)
    base = {"pattern": pattern, "n": n, "seed": seed, "terms": len(edges)}

    swap_old = annealed_network(edges, n, seed, args.iters_old)
    lab, _, spread_swap = best_labelling(pool, "swap", pattern, n, seed, list(swap_old.labelling), args.chains, args.iters_new)
    swaps = {"old": swap_old, "new": odd_even_network(edges, n, lab)}

    lab_old = annealed_labelling(edges, n, angles, seed, args.iters_old)
    lab, target, spread_pair = best_labelling(pool, "pair", pattern, n, seed, lab_old, args.chains, args.iters_new)
    pairs = {"old": cut_network(edges, angles, n, lab_old, None), "new": cut_network(edges, angles, n, lab, None)}
    best, warm = pairs["new"], lab                          # then cut further, late terms finished by ladders
    table, rng = meeting_rounds(n), np.random.default_rng(seed + 1)
    for rounds in range(min(target, best[2]["rounds"]) - 1, max(-1, target - 1 - args.extra_cuts), -1):
        warm, _ = anneal_cut_aware(edges, n, warm, rounds, rng, args.iters_new, table)
        for shape in ("pair", "star"):
            cand = cut_network(edges, angles, n, warm, rounds, shape)
            if (cand[2]["layers"], cand[2]["cx"]) < (best[2]["layers"], best[2]["cx"]):
                best = cand
    pairs["new+ladders"] = best
    print(f"  {pattern} n={n} seed {seed}: chains (steps or layers, CNOTs) swap {spread_swap[0]}..{spread_swap[-1]}, "
          f"pair {spread_pair[0]}..{spread_pair[-1]}", flush=True)

    records = []
    for name in args.topologies:
        topo = get_topology(name, n)
        if not topo.fits(n):
            continue
        try:
            path = find_path(topo.graph, n, budget=300_000, max_starts=30)
        except RuntimeError:
            continue
        for label, net in swaps.items():
            records.append({**base, "network": "swap", "labelling": label, "topology": name,
                            "rounds": net.swap_rounds, "cx": net.cx, **compile_network(net, angles, topo, path),
                            "chain_spread": spread_swap if label == "new" else None})
        for label, (ops, layout, res) in pairs.items():
            phys, play, _ = on_device(ops, layout, n, topo)
            m = measure(phys, play, topo, n)
            records.append({**base, "network": "pair", "labelling": label, "topology": name, "rounds": res["rounds"],
                            "late": res["late"], "layers": res["layers"], "cx": res["cx"],
                            "depth_h": m["depth_h"], "two_qubit_h": m["two_qubit_h"],
                            "chain_spread": spread_pair if label == "new" else None})
    return records


def report(records: list[dict]) -> None:
    order = [("swap", "old"), ("swap", "new"), ("pair", "old"), ("pair", "new"), ("pair", "new+ladders")]
    tops = sorted({r["topology"] for r in records})
    for pattern, n in sorted({(r["pattern"], r["n"]) for r in records}):
        rs = [r for r in records if (r["pattern"], r["n"]) == (pattern, n)]
        seeds = len({r["seed"] for r in rs})
        print(f"\n{pattern} n={n} ({seeds} instance{'s' if seeds > 1 else ''}), depth / two-qubit gates after compilation")
        print(f"  {'network':<8} {'labelling':<12} {'rounds':>6} " + " ".join(f"{t:>14}" for t in tops))
        for net, lab in order:
            sel = [r for r in rs if r["network"] == net and r["labelling"] == lab]
            if not sel:
                continue
            cells = []
            for t in tops:
                s = [r for r in sel if r["topology"] == t]
                cells.append(f"{np.mean([r['depth_h'] for r in s]):.0f} / {np.mean([r['two_qubit_h'] for r in s]):.0f}" if s else "-")
            print(f"  {net:<8} {lab:<12} {np.mean([r['rounds'] for r in sel]):>6.1f} " + " ".join(f"{c:>14}" for c in cells))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--patterns", nargs="*", default=["rhg", "sparse"])
    ap.add_argument("--sizes", nargs="*", type=int, default=None, help="default: 18 44 90 for rhg, 32 for sparse")
    ap.add_argument("--seeds", type=int, default=3, help="instances for the sparse pattern")
    ap.add_argument("--topologies", nargs="*", default=["SC_1", "SC_3"])
    ap.add_argument("--chains", type=int, default=20, help="parallel anneal chains per network")
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--iters-old", type=int, default=200_000, help="iterations of the usual annealer (pipeline default)")
    ap.add_argument("--iters-new", type=int, default=100_000, help="iterations per target round of the new one")
    ap.add_argument("--extra-cuts", type=int, default=6, help="rounds to cut further with ladders (pair network)")
    ap.add_argument("--out", type=Path, default=RESULTS)
    args = ap.parse_args()
    records, t0 = [], time.time()
    with Pool(args.workers) as pool:
        for pattern in args.patterns:
            for n in args.sizes or ([18, 44, 90] if pattern == "rhg" else [32]):
                for seed in range(1 if pattern == "rhg" else args.seeds):
                    records += run(pool, pattern, n, seed, args)
                    print(f"done {pattern} n={n} seed {seed} ({time.time() - t0:.0f} s)", flush=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(records, indent=1))
    report(records)


if __name__ == "__main__":
    main()
