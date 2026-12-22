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
`phase_polynomial.common`).  For sparse patterns the labelling of the qubits on
the virtual positions is annealed (`pattern_swapnet.anneal_labelling`, with the
ghost pinned), the network is cut after the last needed round, and every CNOT
that feeds no Rz is removed by a backward liveness pass.  Each Rz is delayed to
just before its wire is next a CNOT target (it commutes past the CNOTs that use
the wire as a control), which lets it merge into an existing single-qubit layer.

    uv run python -m swapnet.triangle_network --verify
    uv run python -m swapnet.triangle_network --layers        # abstract layer / CNOT counts
    uv run python -m swapnet.triangle_network --draw 5        # step-by-step drawing with barriers
    uv run python -m swapnet.triangle_network                 # on the devices, vs the swap networks
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import networkx as nx
import numpy as np

from benchmark.interactions import RHG_SIZES
from benchmark.run_benchmark import RESULTS_DIR, SCALING_SIZES
from benchmark.topologies import DEVICE_NAMES, Topology, get_topology
from phase_polynomial.common import Op, Pair, cx_count, instance, measure, verify_network
from phase_polynomial.uc_routing import reference_depths
from swapnet.pattern_swapnet import anneal_labelling
from swapnet.swapnet_iqp import find_path

GHOST = -1


# --------------------------------------------------------------------------- the network


class PairNetwork:
    """Wires 0..n−1 hold the adjacent pairs of the virtual arrangement `v`
    (n+1 entries, one of them GHOST).  `ops` is the emitted op list on wires."""

    def __init__(self, edges: list[Pair], angles: dict[Pair, float], n: int, arrangement: list[int]):
        assert len(arrangement) == n + 1 and arrangement.count(GHOST) == 1
        self.n = n
        self.v = list(arrangement)
        self.g = self.v.index(GHOST)
        self.need = {(1 << a) | (1 << b): angles[(a, b)] for a, b in edges}
        self.done: set[int] = set()
        self.ops: list[Op] = []
        self.round_end: list[int] = []            # len(ops) after each round
        self.steps: list[tuple[str, int, list[int]]] = []   # (label, len(ops), wire contents) per layer
        self.content = [0] * n
        self.layout: dict[int, int] = {}          # wire -> logical qubit held initially
        for k in range(n):
            q = self.v[k] if k < self.g else self.v[k + 1]
            self.content[k] = 1 << q
            self.layout[k] = q

    def cx(self, c: int, t: int) -> None:
        self.ops.append(("cx", c, t))
        self.content[t] ^= self.content[c]
        m = self.content[t]
        if m in self.need and m not in self.done:
            self.done.add(m)
            self.ops.append(("rz", t, self.need[m]))

    def step(self, label: str) -> None:
        self.steps.append((label, len(self.ops), list(self.content)))

    def check(self) -> None:
        for k in range(self.n):
            want = sum(1 << q for q in (self.v[k], self.v[k + 1]) if q != GHOST)
            assert self.content[k] == want, f"wire {k} holds {self.content[k]:b}, expected {want:b}"

    def bootstrap(self) -> None:
        """Two staircases running inward from the ends: wire k < g gets x_{v_k}⊕x_{v_{k+1}}
        from its right neighbour, wire k > g gets it from its left neighbour."""
        g, n = self.g, self.n
        for j in range(max(g - 1, n - 1 - g)):
            if j <= g - 2:
                self.cx(j + 1, j)
            if n - 1 - j >= g + 1:
                self.cx(n - 2 - j, n - 1 - j)
            self.step(f"bootstrap {j + 1}")
        self.check()
        self.round_end.append(len(self.ops))

    def run_round(self, r: int) -> None:
        ks = list(range(r % 2, self.n, 2))        # virtual swaps (k, k+1), k+1 <= n
        for k in ks:                              # rightward layer
            if k + 1 <= self.n - 1:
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
        for r in range(self.n + 1):
            self.run_round(r)
            if len(self.done) == len(self.need):
                break
        return self

    @property
    def rounds_used(self) -> int:
        """Rounds (after the bootstrap) up to the one realising the last term."""
        last = max((i for i, op in enumerate(self.ops) if op[0] == "rz"), default=-1)
        return sum(1 for e in self.round_end[1:] if e - 1 <= last and e > self.round_end[0]) if last >= 0 else 0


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
                 labelling: list[int] | None = None) -> tuple[list[Op], dict[int, int], PairNetwork]:
    """Ops on wires 0..n−1 and the initial wire -> logical map.  `labelling` lists the
    logical qubits in virtual-position order (ghost excluded); identity by default."""
    lab = list(range(n)) if labelling is None else list(labelling)
    g = (n + 1) // 2
    net = PairNetwork(edges, angles, n, lab[:g] + [GHOST] + lab[g:]).build()
    assert len(net.done) == len(net.need), "not every term was realised"
    return delay_rz(live_slice(net.ops)), net.layout, net


def annealed_pair_network(edges: list[Pair], n: int, angles: dict[Pair, float], seed: int = 0,
                          iters: int = 200_000) -> tuple[list[Op], dict[int, int], PairNetwork]:
    """Labelling by annealing over the n+1 virtual positions with the ghost pinned in
    the middle (the meeting-round table of n+1 elements), best of identity / reverse
    Cuthill–McKee / random starts by (rounds used, CNOTs)."""
    rng = np.random.default_rng(seed)
    ghost, g = n, (n + 1) // 2
    graph = nx.Graph(edges)
    graph.add_nodes_from(range(n))
    rcm = list(nx.utils.reverse_cuthill_mckee_ordering(graph))
    starts = [list(range(n)), rcm, None]
    best = None
    for start in starts:
        s = None if start is None else start[:g] + [ghost] + start[g:]
        lab = anneal_labelling(edges, n + 1, rng, iters, start=s, fixed={ghost: g})
        lab = [q for q in lab if q != ghost]
        ops, layout, net = pair_network(edges, angles, n, lab)
        key = (net.rounds_used, cx_count(ops))
        if best is None or key < best[0]:
            best = (key, ops, layout, net)
    assert best is not None
    return best[1], best[2], best[3]


def network_for(pattern: str, edges: list[Pair], angles: dict[Pair, float], n: int, seed: int = 0,
                iters: int = 200_000) -> tuple[list[Op], dict[int, int], PairNetwork]:
    if pattern == "dense":
        return pair_network(edges, angles, n)
    return annealed_pair_network(edges, n, angles, seed, iters)


# --------------------------------------------------------------------------- devices


def on_device(ops: list[Op], layout: dict[int, int], n: int, topology: Topology,
              budget: int = 300_000, max_starts: int = 30) -> tuple[list[Op], dict[int, int], list[int]]:
    """Map wire k to the k-th node of a simple path of the device."""
    path = find_path(topology.graph, n, budget=budget, max_starts=max_starts)
    phys = [("cx", path[op[1]], path[op[2]]) if op[0] == "cx" else ("rz", path[op[1]], op[2]) for op in ops]
    return phys, {path[k]: q for k, q in layout.items()}, path


def draw_steps(n: int, out: Path, pattern: str = "dense") -> None:
    """Draw the un-pruned network for one instance with a labelled barrier after
    every layer, and print the wire contents after each layer."""
    from qiskit import QuantumCircuit, QuantumRegister

    _, angles = instance(pattern, n, 0)
    edges = sorted(angles)
    g = (n + 1) // 2
    net = PairNetwork(edges, angles, n, list(range(g)) + [GHOST] + list(range(g, n))).build()
    name = lambda m: "x" + "".join(str(q) for q in range(n) if m >> q & 1)
    print(f"{pattern} n={n}, ghost at virtual position {g}; wire k holds the pair of virtual positions (k, k+1)")
    print(f"{'layer':16s} " + " ".join(f"{'w' + str(k):>6s}" for k in range(n)) + "   new terms")
    print(f"{'start':16s} " + " ".join(f"{name(1 << net.layout[k]):>6s}" for k in range(n)))
    prev, seen = 0, set()
    for label, end, content in net.steps:
        new = [name(op_mask) for op_mask in
               [sum(1 << q for q in (a, b)) for a, b in edges]
               if op_mask not in seen and any(op[0] == "rz" and op[1] is not None and
                                              (content[op[1]] == op_mask) for op in net.ops[prev:end])]
        seen.update(sum(1 << q for q in (a, b)) for a, b in edges if name(sum(1 << q for q in (a, b))) in new)
        print(f"{label:16s} " + " ".join(f"{name(c):>6s}" for c in content) + "   " + " ".join(new))
        prev = end
    qc = QuantumCircuit(*[QuantumRegister(1, f"w{k}") for k in range(n)])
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


def layer_report(sizes) -> None:
    print(f"{'n':>3s} {'pairs':>5s} {'CX':>5s} {'CX/pair':>7s} {'layers':>6s} {'swapnet CX':>10s} {'swapnet layers':>14s}")
    for n in sizes:
        _, angles = instance("dense", n, 0)
        ops, _, _ = pair_network(sorted(angles), angles, n)
        m = n * (n - 1) // 2
        print(f"{n:3d} {m:5d} {cx_count(ops):5d} {cx_count(ops) / m:7.2f} {cx_layers(ops):6d} {3 * m:10d} {3 * n:14d}")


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
    ap.add_argument("--patterns", nargs="*", default=["dense", "sparse", "rhg"])
    ap.add_argument("--sizes", nargs="*", type=int, default=None)
    ap.add_argument("--topologies", nargs="*", default=[t for t in DEVICE_NAMES if not t.startswith("FC")])
    ap.add_argument("--instances", type=int, default=3, help="instances per size for the sparse pattern")
    ap.add_argument("--iters", type=int, default=200_000, help="labelling annealing iterations")
    ap.add_argument("--out", type=Path, default=RESULTS_DIR / "triangle.json")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--layers", action="store_true", help="print abstract layer and CNOT counts for the dense network")
    ap.add_argument("--draw", type=int, metavar="N", default=None,
                    help="draw the n=N dense network step by step (plots/pair_network_n<N>.png) and exit")
    args = ap.parse_args(argv)
    if args.draw:
        draw_steps(args.draw, RESULTS_DIR.parent / "plots" / f"pair_network_n{args.draw}.png")
        return
    if args.verify:
        verify()
        return
    if args.layers:
        layer_report(args.sizes or [4, 5, 6, 8, 12, 16, 24, 32, 48, 64])
        return

    records: list[dict] = []
    for pattern in args.patterns:
        sizes = args.sizes or (RHG_SIZES if pattern == "rhg" else SCALING_SIZES[pattern])
        refs = reference_depths(pattern)
        sw = swapnet_refs(pattern)
        instances = 1 if pattern in ("rhg", "dense") else args.instances
        print(f"\n{pattern}: depth D_H (CX count), mean over {instances} instance(s)")
        print(f"{'topology':8s} {'n':>3s} {'swapnet':>12s} {'triangle':>12s} {'pytket':>7s} {'sabre':>7s}  rounds  CX layers")
        for n in sizes:
            t0 = time.time()
            nets = []
            for seed in range(instances):
                _, angles = instance(pattern, n, seed)
                nets.append((angles, network_for(pattern, sorted(angles), angles, n, seed, args.iters)))
            for name in args.topologies:
                topo = get_topology(name, n)
                if not topo.fits(n):
                    continue
                depths, cxs = [], []
                try:
                    for seed, (angles, (ops, layout, net)) in enumerate(nets):
                        phys, playout, path = on_device(ops, layout, n, topo)
                        m = measure(phys, playout, topo, n)
                        depths.append(m["depth_h"])
                        cxs.append(m["cx"])
                        records.append(dict(method="triangle", topology=name, pattern=pattern, n=n, seed=seed,
                                            rounds=net.rounds_used, cx_layers=cx_layers(ops), path=path, **m))
                except RuntimeError:
                    print(f"{name:8s} {n:3d}   (no path of this length in the device)")
                    continue
                s = sw.get((name, n))
                fmt = lambda v: f"{v:7.0f}" if v is not None else "      -"
                swtxt = f"{s[0]:5.0f}({s[1]:5.0f})" if s else "           -"
                print(f"{name:8s} {n:3d} {swtxt:>12s} {np.mean(depths):5.0f}({np.mean(cxs):5.0f}) "
                      f"{fmt(refs['pytket'].get((name, n)))} {fmt(refs['sabre'].get((name, n)))}  "
                      f"{np.mean([net.rounds_used for _, (_, _, net) in nets]):5.1f}  {np.mean([cx_layers(o) for _, (o, _, _) in nets]):5.1f}")
            print(f"   [{time.time() - t0:.0f} s]")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(records, indent=1))
    print(f"\nwrote {len(records)} records to {args.out}")


if __name__ == "__main__":
    main()
