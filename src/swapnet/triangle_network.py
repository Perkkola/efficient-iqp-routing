"""Triangle-rule CNOT network on a line (the "pair network").

A wire may hold any parity of the qubits.  When two neighbouring wires hold
x_a⊕x_b and x_b⊕x_c, one CNOT between them turns one of them into x_a⊕x_c (the
triangle rule), so a network whose wires hold *pairs* realises a new ZZ term
with a single CNOT instead of a fused SWAP·ZZ block of three.

The network embeds the odd-even transposition network of `swapnet.pattern_swapnet`
into pair-holding wires.  Take n+1 virtual elements, the n qubits and one
"ghost" ∗ whose parity is zero, on virtual positions 0..n, and let wire k hold
the pair {v_k, v_{k+1}} of the elements at positions k and k+1 (a pair with the
ghost is a single qubit x_a).  A virtual swap of positions (k, k+1) leaves wire k
alone and updates its two neighbours with one CNOT each from wire k:
{v_{k−1}, v_k} ⊕ {v_k, v_{k+1}} = {v_{k−1}, v_{k+1}} and likewise on the right.
Every pair of elements is adjacent in some round of the odd-even network, so
every ZZ term appears on some wire exactly when its qubits become virtually
adjacent, and the Rz is applied there.  A round costs two CNOT layers (all
rightward CNOTs, then all leftward ones) and about n CNOTs, against three CNOT
layers and 3n/2 CNOTs for the fused swap network: two CNOTs per pair instead of
three.  The ghost sits in the middle, so the initial state (the pairs of the
identity arrangement) is built by two staircases of ⌈n/2⌉ layers that run
inward from the ends.

As with the swap networks nothing is restored at the end: the parity basis the
network leaves is absorbed into the measurement relabelling (see
`phase_polynomial.common`).  The network is cut after the last needed round and
every CNOT that feeds no Rz is removed by a backward liveness pass.  Each Rz is
delayed to just before its wire is next a CNOT target (it commutes past the
CNOTs that use the wire as a control), which lets it merge into an existing
single-qubit layer.

Nothing has to be prepared at the start either.  The diagonal layer of an IQP
circuit acts on |+>^n, and a CNOT whose target is still in |+>, untouched since
its Hadamard, is the identity (X|+> = |+>).  `strip_start` removes every such
CNOT and records the parity its target is thereby *declared* to start with.
Every CNOT of the bootstrap is of this kind, so the pipeline's network
(`free_pair_network`) has no bootstrap: the wires start with the pairs of the
virtual row.  The ghost then no longer has to sit in the middle, and for
sparse patterns the virtual row, ghost included, is chosen by the labelling
search of `swapnet.labelling`.  This needs a diagonal layer without
single-qubit Z terms that acts directly on |+>^n, which holds for the benchmark
circuits; `pair_network` / `annealed_pair_network` keep the bootstrap and the
older soft-maximum labelling (`--bootstrap`).

    uv run python -m swapnet.triangle_network --verify
    uv run python -m swapnet.triangle_network --layers        # abstract layer / CNOT counts
    uv run python -m swapnet.triangle_network --draw 5        # step-by-step drawing with barriers
    uv run python -m swapnet.triangle_network                 # on the devices (~1 h with the labelling search)
    uv run python -m swapnet.triangle_network --bootstrap     # the network with bootstrap -> results/triangle_bootstrap.json
"""

from __future__ import annotations

import argparse
import json
import time
from multiprocessing import Pool
from pathlib import Path

import networkx as nx
import numpy as np

from benchmark.compile import fully_connected_metrics
from benchmark.interactions import RHG_SIZES
from benchmark.run_benchmark import RESULTS_DIR, SCALING_SIZES
from benchmark.topologies import DEVICE_NAMES, REFERENCE_NAMES, Topology, get_topology
from phase_polynomial.common import Op, Pair, cx_count, instance, measure, verify_network
from phase_polynomial.uc_routing import reference_depths
from swapnet.pattern_swapnet import anneal_labelling
from swapnet.swapnet_iqp import find_path

GHOST = -1


# --------------------------------------------------------------------------- the network


class PairNetwork:
    """Wires 0..W−1 hold the adjacent pairs of the virtual arrangement `v` (the n
    qubits and g ≥ 1 GHOST entries, W = n+g−1).  A pair with a ghost is a single
    qubit; a ghost–ghost pair is the zero parity.  The n data wires start with
    their own qubit, the g−1 ancilla wires with 0; `ops` is the emitted op list."""

    def __init__(self, edges: list[Pair], angles: dict[Pair, float], n: int, arrangement: list[int]):
        g = arrangement.count(GHOST)
        assert g >= 1 and len(arrangement) == n + g
        self.n, self.g = n, g
        self.v = list(arrangement)
        self.row0 = list(arrangement)             # the virtual row at the start
        self.W = n + g - 1
        self.need = {(1 << a) | (1 << b): angles[(a, b)] for a, b in edges}
        self.done: set[int] = set()
        self.ops: list[Op] = []
        self.round_end: list[int] = []            # len(ops) after each round
        self.steps: list[tuple[str, int, list[int]]] = []   # (label, len(ops), wire contents) per layer
        self.content = [0] * self.W
        self.layout: dict[int, int] = {}          # data wire -> logical qubit held initially
        self.boot_ops: list[tuple[int, int]] = [] # bootstrap CNOTs (control, target) in a valid order
        self._plan_bootstrap()

    def _plan_bootstrap(self) -> None:
        """Blocks of qubits between ghosts / line ends.  In a block the staircase
        must run towards a ghost (each wire absorbs its neighbour's qubit while that
        neighbour is still a single qubit), so an end block runs from the line end
        to its ghost, and a block between two ghosts runs from an ancilla wire in
        its middle towards both ghosts (the ancilla first copies the qubit at the
        junction).  Convention R: wire k holds x_{v_k} and absorbs x_{v_{k+1}};
        convention L: wire k holds x_{v_{k+1}} and absorbs x_{v_k}."""
        v, W = self.v, self.W
        ghosts = [i for i, t in enumerate(v) if t == GHOST]
        bounds = [-1] + ghosts + [len(v)]
        for lo, hi in zip(bounds, bounds[1:]):     # qubits at positions lo+1 .. hi-1
            if hi - lo <= 1:
                continue
            first, last = lo + 1, hi - 1
            if lo == -1:                           # left end block: wires first..last, R
                for k in range(first, last + 1):
                    self.content[k] = 1 << v[k]; self.layout[k] = v[k]
                self.boot_ops += [(k + 1, k) for k in range(first, last)]
            elif hi == len(v):                     # right end block: wires first-1..last-1, L
                for k in range(first - 1, last):
                    self.content[k] = 1 << v[k + 1]; self.layout[k] = v[k + 1]
                self.boot_ops += [(k - 1, k) for k in range(last - 1, first - 1, -1)]
            else:                                  # middle block: wires first-1..last, ancilla at q+1
                q = (first - 1 + last) // 2
                for k in range(first - 1, q + 1):  # L part
                    self.content[k] = 1 << v[k + 1]; self.layout[k] = v[k + 1]
                for k in range(q + 2, last + 1):   # R part
                    self.content[k] = 1 << v[k]; self.layout[k] = v[k]
                self.boot_ops.append((q, q + 1))   # ancilla copies x_{v_{q+1}}
                self.boot_ops += [(k - 1, k) for k in range(q, first - 1, -1)]
                self.boot_ops += [(k + 1, k) for k in range(q + 1, last)]
        assert len(self.layout) == self.n and sorted(self.layout.values()) == list(range(self.n))

    def cx(self, c: int, t: int) -> None:
        if self.content[c] == 0:                  # a ghost–ghost wire: the CNOT does nothing
            return
        self.ops.append(("cx", c, t))
        self.content[t] ^= self.content[c]
        m = self.content[t]
        if m in self.need and m not in self.done:
            self.done.add(m)
            self.ops.append(("rz", t, self.need[m]))

    def step(self, label: str) -> None:
        self.steps.append((label, len(self.ops), list(self.content)))

    def check(self) -> None:
        for k in range(self.W):
            want = sum(1 << q for q in (self.v[k], self.v[k + 1]) if q != GHOST)
            assert self.content[k] == want, f"wire {k} holds {self.content[k]:b}, expected {want:b}"

    def bootstrap(self) -> None:
        """Emit the planned staircases in ASAP layers (ops on disjoint wires share a layer)."""
        pending = list(self.boot_ops)
        j = 0
        while pending:
            busy: set[int] = set()
            layer, rest = [], []
            done_targets: set[int] = set()
            for c, t in pending:
                # keep the per-block order: an op must wait if an earlier pending op touches its wires
                if c in busy or t in busy or c in done_targets:
                    rest.append((c, t)); busy.update((c, t)); continue
                layer.append((c, t)); busy.update((c, t)); done_targets.add(t)
            for c, t in layer:
                self.cx(c, t)
            pending = rest
            j += 1
            self.step(f"bootstrap {j}")
        self.check()
        self.round_end.append(len(self.ops))

    def run_round(self, r: int) -> None:
        ks = list(range(r % 2, self.W, 2))        # virtual swaps (k, k+1), k+1 <= W
        for k in ks:                              # rightward layer
            if k + 1 <= self.W - 1:
                self.cx(k, k + 1)
        self.step(f"round {r} right")
        for k in ks:                              # leftward layer
            if k >= 1:
                self.cx(k, k - 1)
        self.step(f"round {r} left")
        for k in ks:
            self.v[k], self.v[k + 1] = self.v[k + 1], self.v[k]
        self.check()
        self.round_end.append(len(self.ops))

    def build(self) -> "PairNetwork":
        self.bootstrap()
        for r in range(self.W + 1):
            self.run_round(r)
            if len(self.done) == len(self.need):
                break
        return self

    @property
    def rounds_used(self) -> int:
        """Rounds (after the bootstrap) up to the one realising the last term."""
        last = max((i for i, op in enumerate(self.ops) if op[0] == "rz"), default=-1)
        return sum(1 for e in self.round_end[1:] if e - 1 <= last and e > self.round_end[0]) if last >= 0 else 0


def ghost_arrangement(labelling: list[int], ghosts: int = 1) -> list[int]:
    """Insert `ghosts` ghost tokens into the labelling: one in the middle, or, for
    g ≥ 2, end blocks of ≈ n/(2g) qubits and middle blocks of ≈ n/g (a middle block
    bootstraps from its centre, an end block from the line end)."""
    n = len(labelling)
    if ghosts == 1:
        g = (n + 1) // 2
        return labelling[:g] + [GHOST] + labelling[g:]
    e = max(1, round(n / (2 * ghosts)))
    middle = n - 2 * e
    sizes = [e] + [middle // (ghosts - 1) + (1 if i < middle % (ghosts - 1) else 0) for i in range(ghosts - 1)] + [e]
    out, pos = [], 0
    for i, size in enumerate(sizes):
        out += labelling[pos:pos + size]; pos += size
        if i < len(sizes) - 1:
            out.append(GHOST)
    return out


def live_slice(ops: list[Op]) -> list[Op]:
    """Drop every CNOT whose target is not read again by a kept op (an Rz or a kept
    CNOT): backward liveness over the wires."""
    live: set[int] = set()
    kept: list[Op] = []
    for op in reversed(ops):
        if op[0] == "rz":
            live.add(op[1])
            kept.append(op)
        elif op[2] in live:
            live.add(op[1])
            kept.append(op)
    kept.reverse()
    return kept


def delay_rz(ops: list[Op]) -> list[Op]:
    """Move every Rz to just before its wire is next a CNOT target (or to the end).
    An Rz commutes with the CNOTs that use its wire as a control, and on the
    CZ-based devices it then merges into the single-qubit layer that the target's
    Hadamards occupy anyway, which lowers the measured depth."""
    pending: dict[int, list[Op]] = {}
    out: list[Op] = []
    for op in ops:
        if op[0] == "rz":
            pending.setdefault(op[1], []).append(op)
        else:
            out.extend(pending.pop(op[2], []))
            out.append(op)
    for q in sorted(pending):
        out.extend(pending[q])
    return out


def cx_layers(ops: list[Op]) -> int:
    """ASAP CNOT depth of an op list (Rz ignored)."""
    t: dict[int, int] = {}
    depth = 0
    for op in ops:
        if op[0] == "cx":
            layer = max(t.get(op[1], 0), t.get(op[2], 0)) + 1
            t[op[1]] = t[op[2]] = layer
            depth = max(depth, layer)
    return depth


def pair_network(edges: list[Pair], angles: dict[Pair, float], n: int,
                 labelling: list[int] | None = None, ghosts: int = 1) -> tuple[list[Op], dict[int, int], PairNetwork]:
    """Ops on wires 0..n+ghosts−2 and the initial data-wire -> logical map.
    `labelling` lists the logical qubits in virtual-position order (ghosts
    excluded); identity by default.  `ghosts` > 1 uses ghosts−1 ancilla wires."""
    lab = list(range(n)) if labelling is None else list(labelling)
    net = PairNetwork(edges, angles, n, ghost_arrangement(lab, ghosts)).build()
    assert len(net.done) == len(net.need), "not every term was realised"
    return delay_rz(live_slice(net.ops)), net.layout, net


def annealed_pair_network(edges: list[Pair], n: int, angles: dict[Pair, float], seed: int = 0,
                          iters: int = 200_000, ghosts: int = 1) -> tuple[list[Op], dict[int, int], PairNetwork]:
    """Labelling by annealing over the n+g virtual positions with the ghosts pinned
    (the meeting-round table of n+g elements), best of identity / reverse
    Cuthill–McKee / random starts by (rounds used, CNOTs)."""
    rng = np.random.default_rng(seed)
    graph = nx.Graph(edges)
    graph.add_nodes_from(range(n))
    rcm = list(nx.utils.reverse_cuthill_mckee_ordering(graph))
    template = ghost_arrangement(list(range(n)), ghosts)
    ghost_pos = [i for i, t in enumerate(template) if t == GHOST]
    fixed = {n + i: pos for i, pos in enumerate(ghost_pos)}      # ghost tokens n, n+1, ...
    starts = [list(range(n)), rcm, None]
    best = None
    for start in starts:
        s = None
        if start is not None:
            s = ghost_arrangement(start, ghosts)
            s = [n + ghost_pos.index(i) if t == GHOST else t for i, t in enumerate(s)]
        lab = anneal_labelling(edges, n + ghosts, rng, iters, start=s, fixed=fixed)
        lab = [q for q in lab if q < n]
        ops, layout, net = pair_network(edges, angles, n, lab, ghosts)
        key = (net.rounds_used, cx_count(ops))
        if best is None or key < best[0]:
            best = (key, ops, layout, net)
    assert best is not None
    return best[1], best[2], best[3]


def network_for(pattern: str, edges: list[Pair], angles: dict[Pair, float], n: int, seed: int = 0,
                iters: int = 200_000, ghosts: int = 1) -> tuple[list[Op], dict[int, int], PairNetwork]:
    """The network with its bootstrap and the soft-maximum labelling (before the free start)."""
    if pattern == "dense":
        return pair_network(edges, angles, n, ghosts=ghosts)
    return annealed_pair_network(edges, n, angles, seed, iters, ghosts)


# --------------------------------------------------------------------------- the free start

Start = dict[int, tuple[int, ...]]      # wire -> the logical qubits whose parity it starts with


def strip_start(ops: list[Op], start: Start) -> tuple[list[Op], Start]:
    """Drop every CNOT whose target is still fresh, i.e. in |+> since its Hadamard: it has
    had no Rz and has not been the control of a kept CNOT.  Such a CNOT is the identity
    on the state; only the parity its target is said to hold changes.  Returns the kept
    ops and the parities the wires must be declared to start with."""
    label = {w: sum(1 << q for q in qs) for w, qs in start.items()}    # every CNOT applied
    begin = dict(label)                                                # when the wire stops being fresh
    fresh = set(start)
    kept: list[Op] = []
    for op in ops:
        if op[0] == "rz":
            fresh.discard(op[1])
            kept.append(op)
            continue
        _, c, t = op
        label[t] ^= label[c]
        if t in fresh:
            begin[t] = label[t]
        else:
            fresh.discard(c)
            kept.append(op)
    return kept, {w: tuple(q for q in range(m.bit_length()) if m >> q & 1) for w, m in begin.items()}


def free_start(ops: list[Op], layout: dict[int, int]) -> tuple[list[Op], Start]:
    """`strip_start` and the backward liveness pass, repeated until neither removes a gate."""
    start: Start = {w: (q,) for w, q in layout.items()}
    while True:
        kept, start = strip_start(ops, start)
        kept = delay_rz(live_slice(kept))
        if len(kept) == len(ops):
            return kept, start
        ops = kept


def check_terms(ops: list[Op], start: Start, angles: dict[Pair, float]) -> None:
    """Bookkeeping check at any size: follow the parities from `start` through the kept
    CNOTs; every Rz must sit on a wire that holds the pair of a term, with that term's
    angle, and every term must be met exactly once.  (That the kept circuit acts like
    the full one is the statevector check of `verify`.)"""
    label = {w: sum(1 << q for q in qs) for w, qs in start.items()}
    want = {(1 << a) | (1 << b): th for (a, b), th in angles.items()}
    seen: set[int] = set()
    for op in ops:
        if op[0] == "cx":
            label[op[2]] ^= label[op[1]]
        else:
            m = label[op[1]]
            assert m in want and m not in seen and want[m] == op[2], f"Rz on wire {op[1]} does not match a term"
            seen.add(m)
    assert len(seen) == len(want), f"{len(want) - len(seen)} terms without an Rz"


def free_pair_network(edges: list[Pair], angles: dict[Pair, float], n: int, arrangement: list[int],
                      network: type[PairNetwork] = PairNetwork) -> tuple[list[Op], Start, PairNetwork]:
    """The pair network for the virtual row `arrangement` (the n qubits and one GHOST, in
    any order), run until every term is realised, without its bootstrap.  Returns the op
    list, the parities the wires start with, and the network (for its counters)."""
    assert arrangement.count(GHOST) == 1 and len(arrangement) == n + 1
    net = network(edges, angles, n, list(arrangement))
    net.bootstrap()
    r = 0
    while len(net.done) < len(net.need):
        net.run_round(r)
        r += 1
    ops, start = free_start(delay_rz(live_slice(net.ops)), net.layout)
    check_terms(ops, start, angles)
    return ops, start, net


def dense_free_network(edges: list[Pair], angles: dict[Pair, float], n: int) -> tuple[list[Op], Start, PairNetwork]:
    """Dense pattern: the labelling does not matter, only where the ghost sits; every
    position is tried and the one with the fewest CNOT layers, then CNOTs, kept."""
    best = None
    for ghost in range(n + 1):
        row = list(range(ghost)) + [GHOST] + list(range(ghost, n))
        cand = free_pair_network(edges, angles, n, row)
        key = (cx_layers(cand[0]), cx_count(cand[0]))
        if best is None or key < best[0]:
            best = (key, cand)
    return best[1]


def searched_free_network(edges: list[Pair], angles: dict[Pair, float], n: int, seed: int = 0, chains: int = 20,
                          iters: int | None = None, pool: Pool | None = None) -> tuple[list[Op], Start, PairNetwork]:
    """The virtual row from the labelling search of `swapnet.labelling` (threshold cost,
    best of `chains` chains, the ghost an ordinary token)."""
    from swapnet.labelling import search

    lab, _, _ = search("pair", edges, n, seed, chains, iters, pool)
    return free_pair_network(edges, angles, n, [GHOST if t == n else t for t in lab])


def free_network_for(pattern: str, edges: list[Pair], angles: dict[Pair, float], n: int, seed: int = 0, chains: int = 20,
                     iters: int | None = None, pool: Pool | None = None) -> tuple[list[Op], Start, PairNetwork]:
    """The pipeline's pair network: no bootstrap, ghost and labelling chosen for the pattern."""
    if pattern == "dense":
        return dense_free_network(edges, angles, n)
    return searched_free_network(edges, angles, n, seed, chains, iters, pool)


# --------------------------------------------------------------------------- devices


def on_device(ops: list[Op], layout: dict[int, int], n: int, topology: Topology,
              budget: int = 300_000, max_starts: int = 30) -> tuple[list[Op], dict[int, int], list[int]]:
    """Map wire k to the k-th node of a simple path of the device."""
    wires = 1 + max(max(layout), max(max(op[1], op[2]) if op[0] == "cx" else op[1] for op in ops))
    path = find_path(topology.graph, wires, budget=budget, max_starts=max_starts)
    phys = [("cx", path[op[1]], path[op[2]]) if op[0] == "cx" else ("rz", path[op[1]], op[2]) for op in ops]
    return phys, {path[k]: q for k, q in layout.items()}, path


def draw_steps(n: int, out: Path, pattern: str = "dense", ghosts: int = 1) -> None:
    """Draw the un-pruned network for one instance with a labelled barrier after
    every layer, and print the wire contents after each layer."""
    from qiskit import QuantumCircuit, QuantumRegister

    _, angles = instance(pattern, n, 0)
    edges = sorted(angles)
    net = PairNetwork(edges, angles, n, ghost_arrangement(list(range(n)), ghosts)).build()
    W = net.W
    name = lambda m: ("x" + "".join(str(q) for q in range(n) if m >> q & 1)) if m else "0"
    print(f"{pattern} n={n}, ghosts at virtual positions {[i for i, t in enumerate(ghost_arrangement(list(range(n)), ghosts)) if t == GHOST]}; "
          f"wire k holds the pair of virtual positions (k, k+1)")
    print(f"{'layer':16s} " + " ".join(f"{'w' + str(k):>6s}" for k in range(W)) + "   new terms")
    print(f"{'start':16s} " + " ".join(f"{name(net.steps[0][2][k] if False else (1 << net.layout[k] if k in net.layout else 0)):>6s}" for k in range(W)))
    prev, seen = 0, set()
    for label, end, content in net.steps:
        new = [name(op_mask) for op_mask in
               [sum(1 << q for q in (a, b)) for a, b in edges]
               if op_mask not in seen and any(op[0] == "rz" and op[1] is not None and
                                              (content[op[1]] == op_mask) for op in net.ops[prev:end])]
        seen.update(sum(1 << q for q in (a, b)) for a, b in edges if name(sum(1 << q for q in (a, b))) in new)
        print(f"{label:16s} " + " ".join(f"{name(c):>6s}" for c in content) + "   " + " ".join(new))
        prev = end
    qc = QuantumCircuit(*[QuantumRegister(1, f"w{k}") for k in range(W)])
    prev = 0
    for label, end, _ in net.steps:
        for op in net.ops[prev:end]:
            if op[0] == "cx":
                qc.cx(op[1], op[2])
            else:
                qc.rz(op[2], op[1])
        qc.barrier(label=label)
        prev = end
    out.parent.mkdir(parents=True, exist_ok=True)
    fig = qc.draw(output="mpl", fold=-1)
    fig.suptitle(f"pair network, {pattern} n={n}: wire k holds the pair of virtual positions (k, k+1); "
                 f"{cx_count(net.ops)} CNOTs before pruning")
    fig.savefig(out, bbox_inches="tight", dpi=150)
    print(f"wrote {out}")


def verify(sizes=(4, 5, 6, 7, 8)) -> None:
    for pattern in ("dense", "sparse", "rhg"):
        for n in sizes:
            if pattern == "rhg" and n not in RHG_SIZES:
                continue
            qc, angles = instance(pattern, n, 1)
            edges = sorted(angles)
            ops, layout, net = network_for(pattern, edges, angles, n, seed=1, iters=5000)
            verify_network(ops, layout, angles, n, label=f"triangle {pattern} n={n}")
            print(f"verify {pattern:6s} n={n}: {len(edges):3d} terms, {cx_count(ops):4d} CX, "
                  f"{cx_layers(ops):3d} CX layers, {net.rounds_used:2d} rounds: distribution matches after relabelling")
    # the virtual embedding itself, for larger n (the check() asserts inside build)
    for n in (16, 32, 64):
        _, angles = instance("dense", n, 0)
        pair_network(sorted(angles), angles, n)
    print("embedding invariant holds up to n=64")
    # the pipeline's network: no bootstrap, ghost and labelling searched
    for pattern in ("dense", "sparse", "local", "rhg"):
        for n in sizes + (10, 12, 18):
            if (pattern == "rhg") != (n in RHG_SIZES):
                continue
            _, angles = instance(pattern, n, 1)
            edges = sorted(angles)
            ops, start, net = free_network_for(pattern, edges, angles, n, seed=1, chains=6, iters=4000)
            verify_network(ops, start, angles, n, label=f"free start {pattern} n={n}")
            print(f"verify free start {pattern:6s} n={n:2d}: {len(edges):3d} terms, {cx_count(ops):4d} CX, {cx_layers(ops):3d} CX layers"
                  ": distribution matches after relabelling")


def layer_report(sizes, ghosts: int = 1) -> None:
    print(f"{'n':>3s} {'pairs':>5s} | {'no bootstrap':>14s} {'CX/pair':>7s} | {'with bootstrap':>14s} | {'swap network':>14s}   (CX / layers; bootstrap with ghosts={ghosts})")
    for n in sizes:
        _, angles = instance("dense", n, 0)
        edges = sorted(angles)
        ops, _, _ = pair_network(edges, angles, n, ghosts=ghosts)
        fops, _, _ = dense_free_network(edges, angles, n)
        m = n * (n - 1) // 2
        print(f"{n:3d} {m:5d} | {cx_count(fops):8d} / {cx_layers(fops):3d} {cx_count(fops) / m:7.2f} | {cx_count(ops):8d} / {cx_layers(ops):3d} | {3 * m:8d} / {3 * n:3d}")


# --------------------------------------------------------------------------- driver


def swapnet_refs(pattern: str) -> dict[tuple[str, int], tuple[float, float]]:
    out: dict[tuple[str, int], list[tuple[int, int]]] = {}
    for fname in ("swapnet.json", "swapnet_patterns.json", "swapnet_local.json"):
        path = RESULTS_DIR / fname
        if path.exists():
            for r in json.loads(path.read_text()):
                if r["pattern"] == pattern and r.get("depth_h") is not None:
                    out.setdefault((r["topology"], r["n"]), []).append((r["depth_h"], r.get("cx") or r.get("two_qubit_h")))
    return {k: (float(np.mean([d for d, _ in v])), float(np.mean([c for _, c in v]))) for k, v in out.items()}


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--patterns", nargs="*", default=["dense", "sparse", "local", "rhg"])
    ap.add_argument("--sizes", nargs="*", type=int, default=None)
    ap.add_argument("--topologies", nargs="*", default=[t for t in DEVICE_NAMES + REFERENCE_NAMES if not t.startswith("FC")],
                    help="default: the superconducting devices and the reference chain, ring and ladder")
    ap.add_argument("--instances", type=int, default=3, help="instances per size for the sparse pattern")
    ap.add_argument("--chains", type=int, default=20, help="chains of the labelling search")
    ap.add_argument("--iters", type=int, default=None,
                    help="iterations of one anneal (default: 3000 per token, at most 100000; with --bootstrap 200000)")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--bootstrap", action="store_true",
                    help="the network with its bootstrap and the soft-maximum labelling (default out: triangle_bootstrap.json)")
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--layers", action="store_true", help="print abstract layer and CNOT counts for the dense network")
    ap.add_argument("--ghosts", type=int, default=1, help="--bootstrap: ghost tokens (ghosts−1 ancilla wires); shortens the bootstrap")
    ap.add_argument("--draw", type=int, metavar="N", default=None,
                    help="draw the n=N dense network with bootstrap step by step (plots/pair_network_n<N>.png) and exit")
    args = ap.parse_args(argv)
    if args.draw:
        draw_steps(args.draw, RESULTS_DIR.parent / "plots" / f"pair_network_n{args.draw}.png", ghosts=args.ghosts)
        return
    if args.verify:
        verify()
        return
    if args.layers:
        layer_report(args.sizes or [4, 5, 6, 8, 12, 16, 24, 32, 48, 64], args.ghosts)
        return
    out = args.out or RESULTS_DIR / ("triangle_bootstrap.json" if args.bootstrap else "triangle.json")

    records: list[dict] = []
    with Pool(args.workers) as pool:
        for pattern in args.patterns:
            if args.bootstrap and pattern == "local":
                continue
            sizes = args.sizes or (RHG_SIZES if pattern == "rhg" else SCALING_SIZES[pattern])
            refs = reference_depths(pattern)
            sw = swapnet_refs(pattern)
            instances = args.instances if pattern == "sparse" else 1
            print(f"\n{pattern}: depth D_H (CX count), mean over {instances} instance(s)")
            print(f"{'topology':8s} {'n':>3s} {'swapnet':>12s} {'pair':>12s} {'weighted':>8s} {'pytket':>7s} {'sabre':>7s}  rounds  CX layers")
            for n in sizes:
                if pattern == "rhg" and n not in RHG_SIZES:
                    continue
                t0 = time.time()
                nets = []
                for seed in range(instances):
                    qc, angles = instance(pattern, n, seed)
                    edges = sorted(angles)
                    if args.bootstrap:
                        net = network_for(pattern, edges, angles, n, seed, args.iters or 200_000, args.ghosts)
                    else:
                        net = free_network_for(pattern, edges, angles, n, seed, args.chains, args.iters, pool)
                    nets.append((qc, net))
                for name in args.topologies:
                    topo = get_topology(name, n)
                    if not topo.fits(n):
                        continue
                    depths, weighted, cxs = [], [], []
                    try:
                        for seed, (qc, (ops, layout, net)) in enumerate(nets):
                            phys, playout, path = on_device(ops, layout, n, topo)
                            m = measure(phys, playout, topo, n)
                            depths.append(m["depth_h"])
                            weighted.append(m["depth_w_h"])
                            cxs.append(m["cx"])
                            records.append(dict(method="triangle", start="bootstrap" if args.bootstrap else "free",
                                                ghosts=args.ghosts, topology=name, pattern=pattern, n=n, seed=seed,
                                                rounds=net.rounds_used, cx_layers=cx_layers(ops), path=path,
                                                row=None if args.bootstrap else net.row0,
                                                **fully_connected_metrics(qc, topo), **m))
                    except RuntimeError:
                        print(f"{name:8s} {n:3d}   (no path of this length in the device)")
                        continue
                    s_ = sw.get((name, n))
                    fmt = lambda v: f"{v:7.0f}" if v is not None else "      -"
                    swtxt = f"{s_[0]:5.0f}({s_[1]:5.0f})" if s_ else "           -"
                    print(f"{name:8s} {n:3d} {swtxt:>12s} {np.mean(depths):5.0f}({np.mean(cxs):5.0f}) {np.mean(weighted):8.1f} "
                          f"{fmt(refs['pytket'].get((name, n)))} {fmt(refs['sabre'].get((name, n)))}  "
                          f"{np.mean([net.rounds_used for _, (_, _, net) in nets]):5.1f}  {np.mean([cx_layers(o) for _, (o, _, _) in nets]):5.1f}",
                          flush=True)
                print(f"   [{time.time() - t0:.0f} s]", flush=True)
                out.parent.mkdir(parents=True, exist_ok=True)
                out.write_text(json.dumps(records, indent=1))
    print(f"\nwrote {len(records)} records to {out}")


if __name__ == "__main__":
    main()
