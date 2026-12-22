"""Labelling search for the line networks: threshold cost, many chains.

Both line networks run a fixed schedule, so the round in which the tokens that
start at positions i and j get their term is known in advance (`swap_table`,
`pair_table`).  What can be chosen is which logical qubit starts where.  The
search looks for a labelling whose last needed round is as early as possible:

  * for a target round R, every term that is realised later than R is *late*;
    `anneal_threshold` minimises a cost that is zero exactly when no term is
    late (simulated annealing, a move exchanges two tokens);
  * a chain (`walk`) lowers R one round at a time, each anneal starting from the
    previous labelling, and scores every labelling without late terms on the
    real network; it stops after `patience` targets in a row that it could not
    meet;
  * one chain is unreliable (RHG n=90: anything from 19 to 38 rounds), so
    `search` runs many chains from different starts (identity, reverse
    Cuthill-McKee, random) and keeps the best network.

For the pair network the tokens are the n qubits and the ghost.  The ghost is
an ordinary token of the search: since the bootstrap is not run (see
`triangle_network`), it does not have to sit in the middle of the line.  The
pair network's table also contains the pairs that appear between the two CNOT
layers of a round.

This replaces the soft-maximum annealing of `pattern_swapnet.anneal_labelling`
in the pipeline; `experiments.labelling_compare` has the comparison.
"""
from __future__ import annotations

from multiprocessing.pool import Pool

import networkx as nx
import numpy as np

Pair = tuple[int, int]
PATIENCE = 8


# --------------------------------------------------------------------------- tables


def positions_after(tokens: int, rounds: int) -> np.ndarray:
    """out[s]: position after `rounds` rounds of the odd-even schedule of the token that starts at s."""
    arr = list(range(tokens))
    for r in range(rounds):
        for k in range(r % 2, tokens - 1, 2):
            arr[k], arr[k + 1] = arr[k + 1], arr[k]
    out = np.empty(tokens, dtype=int)
    out[arr] = np.arange(tokens)
    return out


def swap_table(n: int) -> np.ndarray:
    """T[i, j]: round after which the qubits starting at positions i and j of the swap
    network are adjacent, so that a ZZ can finish them (0: adjacent at the start).  Two
    qubits swapped in round r are adjacent after round r−1."""
    from swapnet.pattern_swapnet import meet_round_table

    return np.maximum(meet_round_table(n) - 1, 0)


def pair_table(tokens: int) -> np.ndarray:
    """T[i, j]: round of the pair network on `tokens` virtual positions in which the tokens
    starting at i and j first share a wire (0: they start on one).  Wire k holds the tokens
    at positions k and k+1; a round sends a CNOT from every swapped wire to its right
    neighbour, then to its left neighbour, and both layers count as that round."""
    content = [(1 << k) | (1 << (k + 1)) for k in range(tokens - 1)]
    T = np.full((tokens, tokens), -1, dtype=int)
    np.fill_diagonal(T, 0)
    for k in range(tokens - 1):
        T[k, k + 1] = T[k + 1, k] = 0
    wires = tokens - 1
    r = 0
    while (T < 0).any():
        r += 1
        assert r <= 2 * tokens, "the pair network did not bring every pair together"
        ks = range((r - 1) % 2, wires, 2)
        for side in (+1, -1):
            for k in ks:
                t = k + side
                if 0 <= t < wires:
                    content[t] ^= content[k]
                    m = content[t]
                    if m.bit_count() == 2:
                        a = (m & -m).bit_length() - 1
                        b = m.bit_length() - 1
                        if T[a, b] < 0:
                            T[a, b] = T[b, a] = r
    return T


# --------------------------------------------------------------------------- one anneal


def anneal_threshold(edges: list[Pair], start: list[int], rounds: int, table: np.ndarray, at_cut: np.ndarray,
                     rng: np.random.Generator, iters: int) -> tuple[list[int], float]:
    """Labelling (position -> token) for a network stopped after `rounds` rounds.
    `table[i, j]` is the round in which the tokens at positions i and j get their term and
    `at_cut[i]` the position after `rounds` rounds of the token that starts at i.  A term
    realised by then costs nothing.  A later term is the interval between its two tokens
    at the cut, of length d, and the cost is the largest total d stacked on one wire plus
    0.05 per unit of interval length beyond one: zero exactly when no term is late, and
    otherwise smaller the closer the late terms are to meeting.  A move exchanges two
    tokens; tokens without a term (the ghost) move like any other."""
    tokens = len(start)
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

    where = np.empty(tokens, dtype=int)
    where[np.array(start)] = np.arange(tokens)                 # token -> position
    c = cost(where)
    best, bc = where.copy(), c
    t0, t1 = 2.0, 0.02
    for it in range(iters):
        if bc == 0.0:
            break
        temp = t0 * (t1 / t0) ** (it / iters)
        a, b = rng.integers(tokens, size=2)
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
    lab = [0] * tokens
    for q, k in enumerate(best):
        lab[int(k)] = q
    return lab, bc


# --------------------------------------------------------------------------- chains


def last_round(edges: list[Pair], lab: list[int], table: np.ndarray) -> int:
    where = {q: k for k, q in enumerate(lab)}
    return max((int(table[where[a], where[b]]) for a, b in edges), default=0)


def walk(edges: list[Pair], start: list[int], table: np.ndarray, score, rng: np.random.Generator,
         iters: int, patience: int = PATIENCE) -> tuple[tuple, list[int]]:
    """One chain: lower the target round from just below the start's last round to 0.
    `score(labelling)` is the cost of the real network (smaller is better).  Returns the
    best (score, labelling) among the start and every labelling without a late term."""
    tokens = len(start)
    best, warm, fails = (score(start), list(start)), list(start), 0
    for rounds in range(last_round(edges, start, table) - 1, -1, -1):
        warm, cost = anneal_threshold(edges, warm, rounds, table, positions_after(tokens, rounds), rng, iters)
        if cost == 0:
            fails = 0
            s = score(warm)
            if s < best[0]:
                best = (s, warm)
        else:
            fails += 1
            if fails > patience:
                break
    return best


def score_swap(edges: list[Pair], n: int, lab: list[int]) -> tuple[int, int]:
    from swapnet.pattern_swapnet import odd_even_network

    net = odd_even_network(edges, n, lab)
    return len(net.rounds), net.cx


def score_pair(edges: list[Pair], n: int, lab: list[int]) -> tuple[int, int]:
    """(CNOT layers, CNOTs) of the pair network without bootstrap; the ghost is token n."""
    from swapnet.triangle_network import GHOST, cx_layers, free_pair_network

    ops, _, _ = free_pair_network(edges, {e: 1.0 for e in edges}, n, [GHOST if t == n else t for t in lab])
    return cx_layers(ops), sum(op[0] == "cx" for op in ops)


def start_labellings(network: str, edges: list[Pair], n: int, chains: int, rng: np.random.Generator) -> list[list[int]]:
    """Identity and reverse Cuthill-McKee orders first, then random ones.  For the pair
    network the ghost (token n) starts at the end of the line, in the middle, or at random."""
    g = nx.Graph(edges)
    g.add_nodes_from(range(n))
    orders = [list(range(n)), [int(q) for q in nx.utils.reverse_cuthill_mckee_ordering(g)]]
    if network == "swap":
        starts = orders + [[int(q) for q in rng.permutation(n)] for _ in range(chains)]
    else:
        starts = [o + [n] for o in orders] + [o[:(n + 1) // 2] + [n] + o[(n + 1) // 2:] for o in orders]
        starts += [[int(q) for q in rng.permutation(n + 1)] for _ in range(chains)]
    return starts[:max(chains, 1)]


def _chain(job) -> tuple[tuple, list[int]]:
    network, edges, n, start, seed, iters, patience = job
    rng = np.random.default_rng(seed)
    if network == "swap":
        return walk(edges, start, swap_table(n), lambda l: score_swap(edges, n, l), rng, iters, patience)
    return walk(edges, start, pair_table(n + 1), lambda l: score_pair(edges, n, l), rng, iters, patience)


def search(network: str, edges: list[Pair], n: int, seed: int = 0, chains: int = 20, iters: int | None = None,
           pool: Pool | None = None, patience: int = PATIENCE) -> tuple[list[int], tuple, list[tuple]]:
    """Best labelling over `chains` chains for the 'swap' or the 'pair' network.  Returns
    (labelling, its score, the sorted scores of all chains).  The swap labelling lists the
    qubits by starting position; the pair labelling lists the n+1 tokens by virtual
    position, the ghost being token n.  `iters` is the length of one anneal
    (default 3000 per token, at most 100 000)."""
    if not edges:
        lab = list(range(n)) + ([n] if network == "pair" else [])
        return lab, (0, 0), [(0, 0)]
    tokens = n + (network == "pair")
    iters = iters or min(100_000, 3000 * tokens)
    rng = np.random.default_rng(1_000_003 * (seed + 1) + (network == "pair"))
    starts = start_labellings(network, edges, n, chains, rng)
    jobs = [(network, edges, n, s, int(rng.integers(2 ** 31)), iters, patience) for s in starts]
    results = pool.map(_chain, jobs) if pool is not None else [_chain(j) for j in jobs]
    score, lab = min(results, key=lambda r: (r[0], r[1]))
    return lab, score, sorted(r[0] for r in results)
