"""Cut the pair network early and finish the late terms with CNOT ladders.

In the pair network wire k holds the XOR of the tokens at virtual positions k
and k+1, so the XOR of all wires between two tokens is exactly their pair: the
tokens in between cancel.  A term whose qubits are d positions apart can
therefore be produced at any time by a ladder of d−1 CNOTs, without moving
anything.  Two tokens that meet in round M are 2k+1 positions apart k rounds
earlier, so instead of running the network to the last meeting it can be cut
after round R and every term that has not met yet finished with a ladder.

    network to round R  ->  ladders for the late terms  ->  (basis left as is)

After a ladder the wires it used no longer hold adjacent pairs, so it is
undone before the next ladder runs; the usual backward pass then deletes every
undo step that nothing reads.  Two ladder shapes are tried for every cut:

  pair   one term at a time, shortest gap first, the ladder running from both
         ends of the gap into the middle (depth ≈ half the gap);
  star   one qubit at a time, a single ladder sweeping from the qubit to its
         farthest late partner, which passes through the pairs with all its
         nearer partners on the way.

Any needed pair that appears on a wire along the way gets its Rz for free.

The usual labelling minimises the round of the last meeting and does not care
how many terms meet just before it, so the tail it leaves is dense.  `--aware`
re-anneals the labelling for every cut with a cost that describes the ladder
phase instead: the terms later than the cut are intervals on the line, and the
cost is the largest total ladder length stacked on any one wire (a proxy for
the depth of the queued ladders) plus a small charge per ladder CNOT.

    uv run python -m experiments.ladder_finish --verify
    uv run python -m experiments.ladder_finish                    # RHG 18/44/90 and sparse 32
    uv run python -m experiments.ladder_finish --patterns rhg --sizes 90 --max-cut 20
    uv run python -m experiments.ladder_finish --aware            # with the cut-aware labelling (~5 min)
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import networkx as nx
import numpy as np

from experiments.term_dropping import meeting_rounds
from phase_polynomial.common import Op, Pair, instance, verify_network
from swapnet.pattern_swapnet import anneal_labelling
from swapnet.triangle_network import GHOST, PairNetwork, cx_layers, delay_rz, ghost_arrangement, live_slice, pair_network

RESULTS = Path(__file__).parent / "results" / "ladder_finish.json"


# ------------------------------------------------------------- labelling ----
def annealed_labelling(edges: list[Pair], n: int, angles: dict[Pair, float], seed: int, iters: int) -> list[int]:
    """The labelling `annealed_pair_network` would use (best of three starts)."""
    rng = np.random.default_rng(seed)
    graph = nx.Graph(edges)
    graph.add_nodes_from(range(n))
    ghost_pos = ghost_arrangement(list(range(n))).index(GHOST)
    best = None
    for start in (list(range(n)), list(nx.utils.reverse_cuthill_mckee_ordering(graph)), None):
        s = None
        if start is not None:
            s = [n if t == GHOST else t for t in ghost_arrangement(start)]
        lab = [q for q in anneal_labelling(edges, n + 1, rng, iters, start=s, fixed={n: ghost_pos}) if q < n]
        ops, _, net = pair_network(edges, angles, n, lab)
        key = (net.rounds_used, sum(op[0] == "cx" for op in ops))
        if best is None or key < best[0]:
            best = (key, lab)
    return best[1]


# ------------------------------------------------- cut-aware labelling ----
def positions_after(tokens: int, rounds: int) -> np.ndarray:
    """out[s]: virtual position after `rounds` rounds of the token that starts at s."""
    arr = list(range(tokens))
    for r in range(rounds):
        for k in range(r % 2, tokens - 1, 2):
            arr[k], arr[k + 1] = arr[k + 1], arr[k]
    out = np.empty(tokens, dtype=int)
    out[arr] = np.arange(tokens)
    return out


def anneal_threshold(edges: list[Pair], n: int, start: list[int], rounds: int, table: np.ndarray,
                     at_cut: np.ndarray, rng: np.random.Generator, iters: int) -> tuple[list[int], float]:
    """Labelling (line order) for a network cut after `rounds` rounds.
    `table[i, j]` is the step at which the qubits at line positions i and j meet
    and `at_cut[i]` the position at the cut of the qubit that starts at i.
    Terms that have met by then cost nothing; every later term is the interval
    of wires between its two qubits at the cut, of length d.  Cost: max over
    wires of the summed d of the intervals covering it, plus 0.05 per ladder
    CNOT; zero exactly when no term is late.  Starts from `start`; a move
    exchanges two qubits."""
    A = np.array([a for a, _ in edges])
    B = np.array([b for _, b in edges])
    width = int(at_cut.max()) + 2

    def cost(where: np.ndarray) -> float:
        i, j = where[A], where[B]
        late = table[i, j] > rounds
        if not late.any():
            return 0.0
        pa, pb = at_cut[i[late]], at_cut[j[late]]
        lo, hi = np.minimum(pa, pb), np.maximum(pa, pb)
        d = hi - lo
        diff = np.zeros(width)
        np.add.at(diff, lo, d)
        np.add.at(diff, hi, -d)
        return float(np.cumsum(diff).max() + 0.05 * (d - 1).sum())

    where = np.empty(n, dtype=int)
    where[np.array(start)] = np.arange(n)                     # logical -> line position
    c = cost(where)
    best, bc = where.copy(), c
    t0, t1 = 2.0, 0.02
    for it in range(iters):
        if bc == 0.0:
            break
        temp = t0 * (t1 / t0) ** (it / iters)
        a, b = rng.integers(n, size=2)
        if a == b:
            continue
        where[a], where[b] = where[b], where[a]
        cc = cost(where)
        if cc <= c or rng.random() < np.exp((c - cc) / temp):
            c = cc
            if c < bc:
                best, bc = where.copy(), c
        else:
            where[a], where[b] = where[b], where[a]
    lab = [0] * n
    for q, k in enumerate(best):
        lab[int(k)] = q
    return lab, bc


def anneal_cut_aware(edges: list[Pair], n: int, start: list[int], rounds: int, rng: np.random.Generator,
                     iters: int, table: np.ndarray | None = None) -> tuple[list[int], float]:
    """`anneal_threshold` for the pair network: the ghost sits in the middle of
    the virtual row, and `table` is the pair network's own realisation table."""
    T = meeting_rounds(n) if table is None else table
    vpos = np.array([i for i, tok in enumerate(ghost_arrangement(list(range(n)))) if tok != GHOST])
    at_cut = positions_after(n + 1, rounds)[vpos]             # line position -> virtual position at the cut
    return anneal_threshold(edges, n, start, rounds, T, at_cut, rng, iters)


# ---------------------------------------------------------------- ladders ----
def ladder_pair(net: PairNetwork, i: int, j: int) -> list[tuple[int, int]]:
    """Tokens at virtual positions i < j: fold wires i..j−1 into the middle wire
    from both ends.  Returns the CNOTs applied (for the undo)."""
    lo, hi = i, j - 1
    mid = (lo + hi) // 2
    seq = [(k, k + 1) for k in range(lo, mid)]                  # wire mid ends as XOR(lo..mid)
    seq += [(k, k - 1) for k in range(hi, mid + 1, -1)]         # wire mid+1 ends as XOR(mid+1..hi)
    if hi > mid:
        seq.append((mid + 1, mid))
    return seq


def ladder_star(i: int, j: int) -> list[tuple[int, int]]:
    """A one-sided sweep from the token at position i to the token at position j.
    Going right, wire k+1 becomes the pair of token i with token k+2, so every
    token between i and j is paired with token i on the way; likewise leftwards."""
    if i < j:
        return [(k, k + 1) for k in range(i, j - 1)]
    return [(k, k - 1) for k in range(i - 1, j, -1)]


def run_ladder(net: PairNetwork, seq: list[tuple[int, int]]) -> None:
    for c, t in seq:
        net.cx(c, t)
    for c, t in reversed(seq):                                   # restore the path state
        net.cx(c, t)


def finish(net: PairNetwork, shape: str) -> None:
    """Realise every term that is still missing with ladders on the current arrangement."""
    pos = {t: k for k, t in enumerate(net.v) if t != GHOST}

    def missing() -> list[tuple[int, int, int]]:                # (gap, position a, position b)
        out = []
        for m in net.need:
            if m not in net.done:
                a, b = [q for q in range(net.n) if m >> q & 1]
                i, j = sorted((pos[a], pos[b]))
                out.append((j - i, i, j))
        return sorted(out)

    while True:
        todo = missing()
        if not todo:
            return
        if shape == "pair":
            _, i, j = todo[0]
            run_ladder(net, ladder_pair(net, i, j))
        else:
            # the token with the most missing partners on one side; sweep to the farthest of them
            reach: dict[tuple[int, int], list[int]] = {}
            for _, i, j in todo:
                reach.setdefault((i, +1), []).append(j)
                reach.setdefault((j, -1), []).append(i)
            (c, side), partners = max(reach.items(), key=lambda kv: (len(kv[1]), -max(abs(p - kv[0][0]) for p in kv[1])))
            far = max(partners) if side > 0 else min(partners)
            run_ladder(net, ladder_star(c, far))


# ------------------------------------------------------------ the network ----
def cut_network(edges: list[Pair], angles: dict[Pair, float], n: int, labelling: list[int],
                rounds: int | None, shape: str = "pair",
                network: type[PairNetwork] = PairNetwork) -> tuple[list[Op], dict[int, int], dict]:
    """Pair network run for `rounds` rounds (None: until every term has met), then
    finished with ladders.  Returns the op list, the layout and the counts."""
    net = network(edges, angles, n, ghost_arrangement(list(labelling)))
    net.bootstrap()
    r = 0
    while len(net.done) < len(net.need) and (rounds is None or r < rounds):
        net.run_round(r)
        r += 1
    late = len(net.need) - len(net.done)
    before = len(net.ops)
    finish(net, shape)
    assert len(net.done) == len(net.need)
    ops = delay_rz(live_slice(net.ops))
    kept_tail = len(live_slice(net.ops)) - len(live_slice(net.ops[:before])) if late else 0
    return ops, net.layout, {"rounds": r, "late": late, "cx": sum(op[0] == "cx" for op in ops),
                             "layers": cx_layers(ops), "tail_ops": kept_tail}


def scan(pattern: str, n: int, seed: int, iters: int, max_cut: int, aware: bool = False) -> list[dict]:
    _, angles = instance(pattern, n, seed)
    edges = sorted(angles)
    lab = annealed_labelling(edges, n, angles, seed, iters)
    _, _, full = cut_network(edges, angles, n, lab, None)
    base = {"pattern": pattern, "n": n, "seed": seed, "terms": len(edges)}
    out = [{**base, "cut": 0, "shape": "none", **full}]
    table = meeting_rounds(n) if aware else None
    rng = np.random.default_rng(seed + 1)
    warm = lab                                   # each cut starts from the previous cut's labelling
    for k in range(1, min(max_cut, full["rounds"]) + 1):
        rounds = full["rounds"] - k
        for shape in ("pair", "star"):
            _, _, res = cut_network(edges, angles, n, lab, rounds, shape)
            out.append({**base, "cut": k, "shape": shape, **res})
        if aware:
            warm, proxy = anneal_cut_aware(edges, n, warm, rounds, rng, iters, table)
            for shape in ("pair", "star"):
                _, _, res = cut_network(edges, angles, n, warm, rounds, shape)
                out.append({**base, "cut": k, "shape": "aware-" + shape, "proxy": proxy, **res})
    return out


def report(records: list[dict]) -> None:
    keys = sorted({(r["pattern"], r["n"], r["seed"]) for r in records})
    for pattern, n, seed in keys:
        rs = [r for r in records if (r["pattern"], r["n"], r["seed"]) == (pattern, n, seed)]
        full = next(r for r in rs if r["cut"] == 0)
        print(f"\n{pattern} n={n} seed {seed}: {full['terms']} terms; full network {full['rounds']} rounds, "
              f"{full['cx']} CNOTs, {full['layers']} CNOT layers")
        aware = any(r["shape"].startswith("aware") for r in rs)
        head = f"  {'rounds cut':>10} {'late terms':>10} | {'pair: CNOTs':>12} {'layers':>7} | {'star: CNOTs':>12} {'layers':>7}"
        if aware:
            head += f" || {'aware: late':>11} {'CNOTs':>6} {'layers':>7} {'shape':>5}"
        print(head)
        for k in sorted({r["cut"] for r in rs} - {0}):
            p = next(r for r in rs if r["cut"] == k and r["shape"] == "pair")
            s = next(r for r in rs if r["cut"] == k and r["shape"] == "star")
            line = f"  {k:>10} {p['late']:>10} | {p['cx']:>12} {p['layers']:>7} | {s['cx']:>12} {s['layers']:>7}"
            if aware:
                a = min((r for r in rs if r["cut"] == k and r["shape"].startswith("aware")),
                        key=lambda r: (r["layers"], r["cx"]))
                line += f" || {a['late']:>11} {a['cx']:>6} {a['layers']:>7} {a['shape'][6:]:>5}"
            print(line)
        cand = [r for r in rs if r["layers"] <= full["layers"]]
        best_cx = min(cand, key=lambda r: (r["cx"], r["layers"]))
        best_depth = min(rs, key=lambda r: (r["layers"], r["cx"]))
        print(f"  shallowest: cut {best_depth['cut']} ({best_depth['shape']}): {best_depth['layers']} layers "
              f"({100 * (1 - best_depth['layers'] / full['layers']):.1f}% less), {best_depth['cx']} CNOTs "
              f"({100 * (1 - best_depth['cx'] / full['cx']):.1f}% less)")
        print(f"  fewest CNOTs at no extra depth: cut {best_cx['cut']} ({best_cx['shape']}): {best_cx['cx']} CNOTs "
              f"({100 * (1 - best_cx['cx'] / full['cx']):.1f}% less), {best_cx['layers']} layers")


def verify() -> None:
    cases = [("rhg", 18, 1), ("sparse", 8, 1), ("sparse", 10, 2), ("sparse", 12, 3), ("dense", 7, 0)]
    for pattern, n, seed in cases:
        _, angles = instance(pattern, n, seed)
        edges = sorted(angles)
        lab = annealed_labelling(edges, n, angles, seed, 5000)
        full = cut_network(edges, angles, n, lab, None)[2]
        for rounds in range(full["rounds"] + 1):
            for shape in ("pair", "star"):
                ops, layout, res = cut_network(edges, angles, n, lab, rounds, shape)
                verify_network(ops, layout, angles, n, label=f"{pattern} n={n} rounds={rounds} {shape}")
                lab2, _ = anneal_cut_aware(edges, n, lab, rounds, np.random.default_rng(rounds), 2000)
                ops, layout, res = cut_network(edges, angles, n, lab2, rounds, shape)
                verify_network(ops, layout, angles, n, label=f"{pattern} n={n} rounds={rounds} aware {shape}")
        print(f"verify {pattern:6s} n={n}: every cut from 0 to {full['rounds']} rounds, both ladder shapes, "
              f"usual and cut-aware labelling: distribution matches after relabelling")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--patterns", nargs="*", default=["rhg", "sparse"])
    ap.add_argument("--sizes", nargs="*", type=int, default=None, help="default: 18 44 90 for rhg, 32 for sparse")
    ap.add_argument("--seeds", type=int, default=3, help="instances for the sparse pattern")
    ap.add_argument("--iters", type=int, default=100000)
    ap.add_argument("--max-cut", type=int, default=12, help="largest number of rounds to cut")
    ap.add_argument("--aware", action="store_true", help="also re-anneal the labelling for every cut")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()
    if args.verify:
        verify()
        return
    records, t0 = [], time.time()
    for pattern in args.patterns:
        sizes = args.sizes or ([18, 44, 90] if pattern == "rhg" else [32])
        for n in sizes:
            for seed in range(1 if pattern == "rhg" else args.seeds):
                records += scan(pattern, n, seed, args.iters, args.max_cut, args.aware)
                print(f"done {pattern} n={n} seed {seed} ({time.time() - t0:.0f} s)", flush=True)
    out = args.out or (RESULTS.with_name("ladder_finish_aware.json") if args.aware else RESULTS)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(records, indent=1))
    report(records)


if __name__ == "__main__":
    main()
