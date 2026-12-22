"""The start of an IQP circuit is free: the pair network without its bootstrap.

The diagonal layer of an IQP circuit acts on |+>^n.  A CNOT whose target qubit
is still in |+>, untouched since its Hadamard, is the identity, whatever the
state of the control: it applies X to the target, and X|+> = |+>.  Such a CNOT
can be removed from the circuit.  Only its bookkeeping remains: the wire is
declared to hold the parity the CNOT would have given it.  In other words the
wires may start with any invertible labelling at no cost, just as they may end
with any (`phase_polynomial.common`: the final CNOTs are a relabelling of the
measured bits).

`strip_start` (now in the pipeline, `swapnet.triangle_network`) applies this to an op list.  A wire is *fresh* until it receives
an Rz or serves as the control of a CNOT that is kept; a CNOT onto a fresh
target is dropped and the target's starting label updated.  For the pair
network of `swapnet.triangle_network` this removes the whole bootstrap, the two
staircases of ⌈n/2⌉ layers that turn single qubits into neighbouring pairs, and
for sparse patterns also the first CNOTs onto wires whose pair is not a term.
The ghost no longer has to sit in the middle (that only shortened the
bootstrap), so its position becomes a free choice.

The same depth, 2n−2 CNOT layers for all pairs on a line, is reported by Klaver
et al., "SWAP-less implementation of quantum algorithms" (arXiv:2408.10907),
for parity labels tracked through the CNOTs of a linear chain.

The compiled depths on the devices are produced by `experiments.merged_compile`
(methods "pair free" and "pair new free").

    uv run python -m experiments.free_start --verify
    uv run python -m experiments.free_start --layers           # abstract CNOT layers, dense pattern
    uv run python -m experiments.free_start --variants         # ghost position / swap parity / layer order, n = 4..10 (~8 min)
    uv run python -m experiments.free_start                    # dense 32, sparse 32, RHG 18/44/90 with and without bootstrap
"""
from __future__ import annotations

import argparse

import numpy as np
from qiskit import QuantumCircuit

from phase_polynomial.common import Op, Pair, cx_count, instance, iqp_physical_circuit, linear_part, verify_network
from swapnet.triangle_network import (GHOST, PairNetwork, Start, cx_layers, delay_rz, free_start, live_slice,
                                      network_for)


# --------------------------------------------------------------------------- helpers
# `strip_start` and `free_start` are part of the pipeline now (`swapnet.triangle_network`).


def with_ghost_at(labelling: list[int], ghost: int) -> list[int]:
    return list(labelling[:ghost]) + [GHOST] + list(labelling[ghost:])


def pair_network_at(edges: list[Pair], angles: dict[Pair, float], n: int, labelling: list[int], ghost: int,
                    network: type[PairNetwork] = PairNetwork) -> tuple[list[Op], dict[int, int]]:
    """Pair network with its bootstrap and the ghost at virtual position `ghost` (0..n)."""
    net = network(edges, angles, n, with_ghost_at(labelling, ghost)).build()
    assert len(net.done) == len(net.need)
    return delay_rz(live_slice(net.ops)), net.layout


def best_ghost(edges: list[Pair], angles: dict[Pair, float], n: int, labelling: list[int],
               network: type[PairNetwork] = PairNetwork) -> tuple[list[Op], Start, int]:
    """Free-start network for the ghost position with the fewest CNOT layers (then CNOTs)."""
    best = None
    for ghost in range(n + 1):
        ops, start = free_start(*pair_network_at(edges, angles, n, labelling, ghost, network))
        key = (cx_layers(ops), cx_count(ops))
        if best is None or key < best[0]:
            best = (key, ops, start, ghost)
    return best[1], best[2], best[3]


def verify_free(ops: list[Op], start: Start, angles: dict[Pair, float], n: int, label: str = "") -> None:
    """Statevector check (n ≤ ~12): the output distribution of the stripped circuit, pulled
    back through y = Aᵀ y', is the ideal IQP distribution."""
    assert sorted(start) == list(range(n)), "expects the wires 0..n-1"
    assert round(abs(np.linalg.det(linear_part(ops, start, n).astype(float)))) % 2 == 1, f"{label}: labelling not invertible"
    verify_network(ops, start, angles, n, label)


def verify() -> None:
    from benchmark.interactions import RHG_SIZES
    from experiments.free_pairs import AlternatingPairNetwork

    checked = 0
    for pattern in ("dense", "sparse", "rhg"):
        for n in (4, 5, 6, 7, 8, 9, 10, 11, 12, 18):
            if (pattern == "rhg") != (n in RHG_SIZES) or (pattern != "rhg" and n > 12):
                continue
            _, angles = instance(pattern, n, 1)
            edges = sorted(angles)
            ops, layout, net = network_for(pattern, edges, angles, n, seed=1, iters=5000)
            labelling = net_labelling(net)
            for network in (PairNetwork, AlternatingPairNetwork):
                rows = []
                for ghost in range(n + 1):
                    full, lay = pair_network_at(edges, angles, n, labelling, ghost, network)
                    fops, start = free_start(full, lay)
                    if n <= 12:
                        verify_free(fops, start, angles, n, f"{pattern} n={n} ghost {ghost} {network.__name__}")
                        checked += 1
                    rows.append((cx_layers(full), cx_count(full), cx_layers(fops), cx_count(fops)))
                mid = (n + 1) // 2
                best = min(range(n + 1), key=lambda g: rows[g][2:])
                print(f"{pattern:6s} n={n:2d} {network.__name__:22s} with bootstrap {rows[mid][0]:3d} layers / {rows[mid][1]:4d} CX"
                      f"   free start {rows[mid][2]:3d} / {rows[mid][3]:4d}   best ghost position {best}: {rows[best][2]:3d} / {rows[best][3]:4d}")
    print(f"{checked} stripped circuits reproduce the ideal output distribution (n ≤ 12, every ghost position, both layer orders)")
    verify_compiled()


def verify_compiled() -> None:
    """The same check after the compile steps of the comparison: the stripped network on a
    line, rebased to a device's native gates and with single-qubit gates merged."""
    from benchmark.compile import rebase_pass, to_pytket
    from benchmark.topologies import GATESETS, get_topology
    from experiments.merged_compile import squash_pass
    from qiskit.quantum_info import Statevector
    from swapnet.triangle_network import on_device

    cases = 0
    for pattern in ("dense", "sparse"):
        for n in (6, 9):
            _, angles = instance(pattern, n, 2)
            ops, layout, _ = network_for(pattern, sorted(angles), angles, n, seed=2, iters=5000)
            topo = get_topology("SIM_L", n)
            phys, start, _ = on_device(*free_start(ops, layout), n, topo)
            ideal = QuantumCircuit(n)
            ideal.h(range(n))
            for (a, b), th in angles.items():
                ideal.rzz(th, a, b)
            ideal.h(range(n))
            p_ideal = Statevector(ideal).probabilities()
            A = linear_part(phys, start, n)
            idx = np.arange(1 << n)
            y = (((((idx[:, None] >> np.arange(n)) & 1) @ A) & 1) << np.arange(n)).sum(axis=1)
            for device in ("SC_1", "SC_3", "SC_5"):
                c = to_pytket(iqp_physical_circuit(phys, start, n, n, measure=False))
                rebase_pass(GATESETS[device]).apply(c)
                squash_pass(GATESETS[device]).apply(c)
                assert [q.index[0] for q in c.qubits] == list(range(n))
                big_endian = np.abs(c.get_statevector()) ** 2            # pytket: qubit 0 is the most significant bit
                little = sum(((idx >> (n - 1 - q)) & 1) << q for q in range(n))
                probs = np.zeros(1 << n)
                probs[little] = big_endian
                assert np.allclose(probs, p_ideal[y], atol=1e-9), f"compiled {pattern} n={n} {device}"
                cases += 1
    print(f"{cases} compiled circuits (native gates of SC_1, SC_3, SC_5, single-qubit gates merged) reproduce it as well")


def net_labelling(net: PairNetwork) -> list[int]:
    """Qubits in the order of the network's initial virtual arrangement, ghost left out.
    A wire left of the ghost starts with the qubit at its own position, a wire right of
    it with the qubit one position further, so the layout in wire order is that order."""
    assert net.g == 1
    return [net.layout[k] for k in range(net.n)]


# --------------------------------------------------------------------------- reports


def layer_report(sizes: list[int]) -> None:
    """Dense pattern: CNOT layers / CNOTs with the bootstrap, without it (ghost in the
    middle), and without it for the best ghost position."""
    print(f"{'n':>3s} {'pairs':>5s} | {'with bootstrap':>15s} | {'free start':>11s} | {'best ghost':>17s} | {'2n-2':>4s} {'(n-1)^2':>7s}")
    for n in sizes:
        _, angles = instance("dense", n, 0)
        edges = sorted(angles)
        lab = list(range(n))
        full, lay = pair_network_at(edges, angles, n, lab, (n + 1) // 2)
        fops, _ = free_start(full, lay)
        bops, _, ghost = best_ghost(edges, angles, n, lab)
        print(f"{n:3d} {len(edges):5d} | {cx_layers(full):6d} / {cx_count(full):6d} | {cx_layers(fops):4d} / {cx_count(fops):4d} |"
              f" {cx_layers(bops):4d} / {cx_count(bops):4d} (g={ghost:2d}) | {2 * n - 2:4d} {(n - 1) ** 2:7d}")


class Variant(PairNetwork):
    """Odd-even network with a chosen swap parity and, per round, a chosen first CNOT layer."""
    offset = 0
    order = ""               # per round: 'R' rightward CNOTs first, 'L' leftward first

    def run_round(self, r: int) -> None:
        ks = list(range((r + self.offset) % 2, self.W, 2))
        first = self.order[r] if r < len(self.order) else "R"
        for side in ("RL" if first == "R" else "LR"):
            for k in ks:
                if side == "R" and k + 1 <= self.W - 1:
                    self.cx(k, k + 1)
                if side == "L" and k >= 1:
                    self.cx(k, k - 1)
        for k in ks:
            if k + 1 <= self.W:
                self.v[k], self.v[k + 1] = self.v[k + 1], self.v[k]
        self.round_end.append(len(self.ops))


def variant_report(sizes: list[int]) -> None:
    """Dense pattern, free start: the best of every ghost position, both swap parities and
    every choice of the first CNOT layer in each round (2^(n+1) orders, so small n only)."""
    from itertools import product

    for n in sizes:
        _, angles = instance("dense", n, 0)
        edges = sorted(angles)
        best = None
        for ghost, offset, order in product(range(n + 1), (0, 1), ("".join(o) for o in product("RL", repeat=n + 1))):
            net = Variant(edges, angles, n, with_ghost_at(list(range(n)), ghost))
            net.offset, net.order = offset, order
            net.bootstrap()
            r = 0
            while len(net.done) < len(net.need) and r < 3 * n:
                net.run_round(r)
                r += 1
            if len(net.done) < len(net.need):
                continue
            ops, _ = free_start(delay_rz(live_slice(net.ops)), net.layout)
            key = (cx_layers(ops), cx_count(ops))
            if best is None or key < best[0]:
                best = (key, ghost, offset, order[:r])
        print(f"n={n:2d}: best {best[0][0]} layers / {best[0][1]} CNOTs (2n-2 = {2 * n - 2}); ghost at {best[1]}, "
              f"swap parity {best[2]}, first layers {best[3]}", flush=True)


def pattern_report(iters: int) -> None:
    """Abstract CNOT layers / CNOTs of the pipeline's networks with and without the bootstrap."""
    print(f"{'pattern':8s} {'n':>3s} {'seed':>4s} | {'with bootstrap':>15s} | {'free start':>11s}")
    for pattern, n, seeds in (("dense", 32, 1), ("sparse", 32, 3), ("rhg", 18, 1), ("rhg", 44, 1), ("rhg", 90, 1)):
        for seed in range(seeds):
            _, angles = instance(pattern, n, seed)
            ops, layout, _ = network_for(pattern, sorted(angles), angles, n, seed=seed, iters=iters)
            fops, _ = free_start(ops, layout)
            print(f"{pattern:8s} {n:3d} {seed:4d} | {cx_layers(ops):6d} / {cx_count(ops):6d} | {cx_layers(fops):4d} / {cx_count(fops):4d}", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--layers", action="store_true", help="abstract CNOT layers and counts of the dense network")
    ap.add_argument("--variants", action="store_true", help="brute force over ghost position, swap parity and layer order (dense, small n)")
    ap.add_argument("--sizes", nargs="*", type=int, default=None)
    ap.add_argument("--iters", type=int, default=200_000, help="labelling iterations (pipeline default)")
    args = ap.parse_args()
    if args.verify:
        verify()
    elif args.layers:
        layer_report(args.sizes or [4, 5, 6, 7, 8, 12, 16, 24, 32, 48, 64])
    elif args.variants:
        variant_report(args.sizes or [4, 5, 6, 7, 8, 9, 10])
    else:
        pattern_report(args.iters)


if __name__ == "__main__":
    main()
