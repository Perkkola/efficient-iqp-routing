"""Minimum number of adjacent transpositions on a line such that every pair of
elements is adjacent at some moment ("pair cover").

Why it matters: a dense IQP layer routed on a line costs 2·m + s CX, where
m = n(n−1)/2 pairs each need a ZZ (2 CX) and s swaps cost one extra CX each
(SWAP·ZZ fuses into 3 CX).  The odd-even transposition network uses s = m.  A
swap can create two never-seen adjacencies, so s ≥ ⌈(m − n + 1)/2⌉; this script
finds the true minimum s(n) exactly.

State canonicalisation: relabel the elements by their current position.  The
arrangement is then always the identity and the state is the set S of position
pairs that have met, which always contains the n−1 adjacent pairs.  A swap at
(k, k+1) acts as  S ← σ_k(S) ∪ {(i, i+1)}  with σ_k the transposition of
positions k and k+1.  The reachable space has at most 2^(m−n+1) states, which a
vectorised BFS handles exactly for n ≤ 9.

    uv run python -m swapnet.pair_cover_search --max-n 8
"""

from __future__ import annotations

import argparse
import time
from itertools import combinations

import numpy as np


class PairCover:
    def __init__(self, n: int):
        self.n = n
        self.m = n * (n - 1) // 2
        adjacent = [(i, i + 1) for i in range(n - 1)]
        others = [p for p in combinations(range(n), 2) if p not in adjacent]
        # non-adjacent pairs occupy the low bits: the state index is just those bits
        self.pairs = others + adjacent
        self.index = {p: i for i, p in enumerate(self.pairs)}
        self.free_bits = len(others)
        self.adj_mask = np.uint64(sum(1 << self.index[p] for p in adjacent))
        self.goal = (1 << self.free_bits) - 1
        self.chunks = (self.m + 7) // 8
        # byte lookup tables for the bit permutation induced by each swap
        self.tables = []
        for k in range(n - 1):
            sigma = {i: i for i in range(n)}
            sigma[k], sigma[k + 1] = k + 1, k
            bitmap = [self.index[tuple(sorted((sigma[a], sigma[b])))] for a, b in self.pairs]
            per_chunk = []
            for c in range(self.chunks):
                tab = np.zeros(256, dtype=np.uint64)
                for byte in range(256):
                    out = 0
                    for bit in range(8):
                        src = 8 * c + bit
                        if src < self.m and byte >> bit & 1:
                            out |= 1 << bitmap[src]
                    tab[byte] = out
                per_chunk.append(tab)
            self.tables.append(per_chunk)

    def step(self, states: np.ndarray, k: int) -> np.ndarray:
        """Apply swap k to an array of full-mask states (adjacent bits included)."""
        out = np.zeros_like(states)
        for c, tab in enumerate(self.tables[k]):
            out |= tab[((states >> np.uint64(8 * c)) & np.uint64(255)).astype(np.int64)]
        return out | self.adj_mask

    def solve(self) -> tuple[int, np.ndarray]:
        """BFS from the start state; returns (min swaps, dist array over state indices)."""
        dist = np.full(1 << self.free_bits, -1, dtype=np.int8)
        low = np.uint64(self.goal)
        frontier = np.array([self.adj_mask], dtype=np.uint64)
        dist[0] = 0
        d = 0
        while True:
            if dist[self.goal] >= 0:
                return int(dist[self.goal]), dist
            nxt = np.unique(np.concatenate([self.step(frontier, k) for k in range(self.n - 1)]))
            idx = (nxt & low).astype(np.int64)
            fresh = dist[idx] < 0
            d += 1
            dist[idx[fresh]] = d
            frontier = nxt[fresh]
            if frontier.size == 0:
                raise RuntimeError("goal unreachable")

    def sequence(self, dist: np.ndarray) -> list[int]:
        """Walk back from the goal along decreasing distance to recover an optimal swap list."""
        low = np.uint64(self.goal)
        state = np.uint64(self.goal) | self.adj_mask
        seq: list[int] = []
        d = int(dist[self.goal])
        while d > 0:
            found = False
            for k in range(self.n - 1):
                # predecessors p satisfy step(p, k) == state, i.e. p ⊆ σ_k(state), p ⊇ adjacent
                base = self.step(np.array([state]), k)[0]            # σ_k(state) | adj
                moved = self.step(np.array([self.adj_mask]), k)[0] & ~self.adj_mask  # bits adj maps onto
                opts = [b for b in range(self.m) if moved >> np.uint64(b) & np.uint64(1)]
                for drop in range(1 << len(opts)):
                    p = base
                    for i, b in enumerate(opts):
                        if drop >> i & 1:
                            p &= ~np.uint64(1 << b)
                    if dist[int(p & low)] == d - 1 and self.step(np.array([p]), k)[0] == state:
                        seq.append(k)
                        state, d, found = p, d - 1, True
                        break
                if found:
                    break
            assert found, "no predecessor"
        return seq[::-1]


def check(n: int, seq: list[int]) -> tuple[bool, int]:
    """Simulate the swaps on 0..n−1; return (all pairs met, number of parallel swap layers)."""
    arr = list(range(n))
    seen = {tuple(sorted(p)) for p in zip(arr, arr[1:])}
    for k in seq:
        arr[k], arr[k + 1] = arr[k + 1], arr[k]
        seen |= {tuple(sorted(p)) for p in zip(arr, arr[1:])}
    # as-soon-as-possible layering: a swap waits for earlier swaps touching its positions
    ready = [0] * n
    layers = 0
    for k in seq:
        t = max(ready[k], ready[k + 1]) + 1
        ready[k] = ready[k + 1] = t
        layers = max(layers, t)
    return len(seen) == n * (n - 1) // 2, layers


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-n", type=int, default=3)
    ap.add_argument("--max-n", type=int, default=8)
    args = ap.parse_args(argv)
    print(f"{'n':>2} {'m':>3} {'bound':>5} {'s(n)':>4} {'oddeven':>7} {'layers':>6} {'CX 2m+s':>7} {'3m':>4} {'states':>9} {'sec':>6}  sequence")
    for n in range(args.min_n, args.max_n + 1):
        t0 = time.time()
        pc = PairCover(n)
        s, dist = pc.solve()
        seq = pc.sequence(dist)
        ok, layers = check(n, seq)
        assert ok and len(seq) == s
        m = pc.m
        bound = -(-(m - n + 1) // 2)
        print(f"{n:2d} {m:3d} {bound:5d} {s:4d} {m:7d} {layers:6d} {2*m+s:7d} {3*m:4d} "
              f"{int((dist >= 0).sum()):9d} {time.time()-t0:6.1f}  {seq}")


if __name__ == "__main__":
    main()
