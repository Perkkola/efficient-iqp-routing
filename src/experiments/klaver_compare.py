"""Comparison with Klaver et al., "SWAP-less implementation of quantum algorithms",
Phys. Rev. A 113, 012443 (2026), arXiv:2408.10907.

Their problem unitary U_P on a chain (Fig. 4(a)) tracks a "spanning line" of the
extended LHZ code.  Written with tokens, a spanning line is a row of the n qubits
and one empty element (our ghost): the wire between two neighbouring row
positions holds the parity of the two tokens.  One of their rounds applies one
CNOT on every nearest-neighbour edge, the odd wires controlling the even ones,
then the other way round; that is a round of virtual odd-even swaps on the row,
the construction of `swapnet.triangle_network`.  This module rebuilds their
circuit from the figure and compares it gate by gate with the pipeline's.

`row_network` is the common builder: the odd-even network of virtual swaps on any
token row, with or without a ghost.  Without a ghost the row holds n logical
qubits on n−1 wires.  That is the remark under their Table II: a circuit that
realises all pairs and all single-qubit terms of n qubits also realises all pairs
of n+1 qubits without single-qubit terms.  For an IQP circuit with ZZ terms only
the output has even parity, so one qubit can serve as the reference: its bit is
the parity of the others (`reference_network`).

The paper puts its Rz gates only on complete rows, after every second round.
That does not change the CNOTs, but in the depth convention that counts every
native gate as a layer it changes the depth: on a CX device the Rz gates then
share few layers, on a CZ device the pipeline's placement (as soon as a parity
appears, then delayed into the Hadamard layers) is shallower.  `rows_variant`
and `slotted` build the paper's placement for any row.

    uv run python -m experiments.klaver_compare --verify      # figure labels, counts, output distributions
    uv run python -m experiments.klaver_compare               # CNOT / layer table
    uv run python -m experiments.klaver_compare --devices     # n=32 on the devices, both depth conventions
    uv run python -m experiments.klaver_compare --rz          # where the Rz gates go: sparse and RHG rows of the benchmark
    uv run python -m experiments.klaver_compare --draw        # results/klaver_compare_n5.png
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path

import numpy as np

from benchmark.topologies import get_topology
from phase_polynomial.common import Op, Pair, cx_count, instance, iqp_physical_circuit, linear_part, measure
from swapnet.triangle_network import GHOST, Start, cx_layers, delay_rz, dense_free_network, live_slice, on_device, strip_start

RESULTS = Path(__file__).parent / "results"
Need = dict[int, float]                      # parity mask -> angle


def mask(tokens) -> int:
    return sum(1 << t for t in tokens if t != GHOST)


def members(m: int) -> tuple[int, ...]:
    return tuple(q for q in range(m.bit_length()) if m >> q & 1)


def pair_need(angles: dict[Pair, float]) -> Need:
    return {mask(e): th for e, th in angles.items()}


# --------------------------------------------------------------------------- the common builder


def row_network(row: list[int], need: Need, rounds: int | None = None, first: int = 0, up_first: bool = False,
                rz: str = "asap") -> tuple[list[Op], Start, list[list[int]]]:
    """Odd-even network of virtual swaps on the token row.  Wire k holds the parity of
    the tokens at positions k and k+1.  In round r the swaps are (k, k+1) for
    k ≡ first + r (mod 2); each is one CNOT from wire k onto either neighbour, the
    downward ones (k → k+1) in one layer and the upward ones in the other.  `rz`:
    "asap" puts an Rz on a needed parity as soon as a wire holds it (also between the
    two layers of a round), "lines" only reads complete rows after every second round
    and after the last one, as the paper does.  Runs `rounds` rounds, or until every
    needed parity has had its Rz.  Returns the ops, the parities the wires start with
    and the row after every round."""
    row = list(row)
    W = len(row) - 1
    content = [mask((row[k], row[k + 1])) for k in range(W)]
    start: Start = {k: members(content[k]) for k in range(W)}
    ops: list[Op] = []
    done: set[int] = set()

    def read(wires) -> None:
        for w in wires:
            m = content[w]
            if m in need and m not in done:
                done.add(m)
                ops.append(("rz", w, need[m]))

    read(range(W))
    rows = [list(row)]
    r = 0
    while (r < rounds) if rounds is not None else (len(done) < len(need)):
        assert r <= 4 * W + 8, "the network does not realise every needed parity"
        ks = range((first + r) % 2, W, 2)
        for d in ((-1, 1) if up_first else (1, -1)):
            touched = []
            for k in ks:
                if 0 <= k + d < W:
                    ops.append(("cx", k, k + d))
                    content[k + d] ^= content[k]
                    touched.append(k + d)
            if rz == "asap":
                read(touched)
        for k in ks:
            row[k], row[k + 1] = row[k + 1], row[k]
        assert content == [mask((row[k], row[k + 1])) for k in range(W)]
        r += 1
        rows.append(list(row))
        if rz == "lines" and (r % 2 == 0 or r == rounds):
            read(range(W))
    return ops, start, rows


def trimmed(ops: list[Op], start: Start) -> tuple[list[Op], Start]:
    """The pipeline's clean-up: CNOTs onto a wire still in |+> are dropped (`strip_start`),
    CNOTs that feed no Rz are dropped (`live_slice`), each Rz is delayed; to a fixpoint."""
    while True:
        kept, start = strip_start(ops, start)
        kept = delay_rz(live_slice(kept))
        if len(kept) == len(ops):
            return kept, start
        ops = kept


def check(ops: list[Op], start: Start, need: Need) -> None:
    """Every Rz sits on a wire that holds a needed parity, with its angle, once each."""
    label = {w: mask(qs) for w, qs in start.items()}
    seen: set[int] = set()
    for op in ops:
        if op[0] == "cx":
            label[op[2]] ^= label[op[1]]
        else:
            m = label[op[1]]
            assert m in need and m not in seen and need[m] == op[2], f"Rz on wire {op[1]} does not match a term"
            seen.add(m)
    assert len(seen) == len(need), f"{len(need) - len(seen)} terms without an Rz"


def verify_distribution(ops: list[Op], start: Start, need: Need, n: int) -> None:
    """Statevector check.  The wires are measured after a Hadamard; with B[wire, qubit] the
    parities the wires hold at the end, outcome m of the wires is outcome s = Bᵀm of the
    qubits.  The measured distribution must be the ideal one of H·D·H|0>, and the strings
    that are not of the form Bᵀm must have probability zero.  (With n−1 wires for n qubits
    Bᵀ reaches exactly the strings of even parity.)"""
    from qiskit import QuantumCircuit
    from qiskit.quantum_info import Statevector

    W = len(start)
    probs = Statevector(iqp_physical_circuit(ops, start, W, n, measure=False)).probabilities()
    B = linear_part(ops, start, n)
    ideal = QuantumCircuit(n)
    ideal.h(range(n))
    for m, th in need.items():
        qs = members(m)
        if len(qs) == 2:
            ideal.rzz(th, *qs)
        else:
            ideal.rz(th, qs[0])
    ideal.h(range(n))
    p_ideal = Statevector(ideal).probabilities()
    idx = np.arange(1 << W)
    bits = (idx[:, None] >> np.arange(W)) & 1
    s = (((bits @ B) & 1) << np.arange(n)).sum(axis=1)
    assert len(set(s.tolist())) == len(s), "Bᵀ is not injective"
    assert np.allclose(probs, p_ideal[s]), "output distribution differs"
    assert math.isclose(p_ideal[s].sum(), 1.0, abs_tol=1e-9), "probability outside the image of Bᵀ"


# --------------------------------------------------------------------------- the three circuits


def zigzag(n: int) -> list[int]:
    """The starting row of Fig. 4(a), written for any n: n=5 gives 2 3 1 4 0 and the
    empty element at the end (labels 23, 13, 14, 04, 0)."""
    c = (n - 1) // 2
    row = [c]
    for d in range(1, n):
        row += [t for t in (c + d, c - d) if 0 <= t < n]
    return row + [GHOST]


def full_need(angles: dict[Pair, float], n: int) -> Need:
    """All pairs and all single-qubit terms (the paper's U_P includes the local fields)."""
    need = pair_need(angles)
    need.update({1 << a: 0.1 * (a + 1) for a in range(n)})
    return need


def klaver_up(n: int, need: Need, first: int = 0, rz: str = "lines") -> tuple[list[Op], Start, list[list[int]]]:
    """U_P of Fig. 4(a): n−1 rounds from the zigzag row, the upward CNOTs of a round first."""
    return row_network(zigzag(n), need, rounds=n - 1, first=first, up_first=True, rz=rz)


def pipeline_network(angles: dict[Pair, float], n: int) -> tuple[list[Op], Start, list[int]]:
    ops, start, net = dense_free_network(sorted(angles), angles, n)
    return ops, start, net.row0


def reference_network(angles: dict[Pair, float], n: int) -> tuple[list[Op], Start, tuple[int, bool]]:
    """All pairs of n qubits on n−1 wires: the row holds the n qubits and no ghost.  Both
    round parities and both layer orders are tried."""
    need = pair_need(angles)
    best = None
    for first, up_first in itertools.product((0, 1), (False, True)):
        ops, start, _ = row_network(list(range(n)), need, first=first, up_first=up_first)
        ops, start = trimmed(ops, start)
        check(ops, start, need)
        key = (cx_layers(ops), cx_count(ops))
        if best is None or key < best[0]:
            best = (key, ops, start, (first, up_first))
    return best[1], best[2], best[3]


def rows_variant(row: list[int], need: Need, first: int = 0, up_first: bool = False) -> tuple[list[Op], Start]:
    """The network on `row` with the paper's Rz placement: only on complete rows (after
    every second round and after the last), for the smallest number of rounds that covers
    every needed parity.  CNOTs that feed no Rz are removed; nothing is delayed."""
    for rounds in range(1, 4 * len(row)):
        ops, start, _ = row_network(row, need, rounds=rounds, first=first, up_first=up_first, rz="lines")
        try:
            check(ops, start, need)
        except AssertionError:
            continue
        return live_slice(ops), start
    raise RuntimeError("no number of rounds covers every needed parity")


def slotted(row: list[int], need: Need, rounds: int, first: int = 0, up_first: bool = False,
            prefer: tuple[str, ...] = ("even", "odd", "mid")) -> tuple[list[Op], Start]:
    """`rounds` rounds on `row`; each needed parity gets its Rz at one of the places where a
    wire holds it: on a complete row after an even number of rounds, after an odd number,
    or between the two layers of a round, in the order of `prefer` (earliest within a kind)."""
    def run(emit) -> tuple[list[Op], Start]:
        r_ = list(row)
        W = len(r_) - 1
        content = [mask((r_[k], r_[k + 1])) for k in range(W)]
        start = {k: members(m) for k, m in enumerate(content)}
        ops: list[Op] = []
        emit(ops, content, ("even", 0))
        for r in range(rounds):
            ks = range((first + r) % 2, W, 2)
            for i, d in enumerate((-1, 1) if up_first else (1, -1)):
                for k in ks:
                    if 0 <= k + d < W:
                        ops.append(("cx", k, k + d))
                        content[k + d] ^= content[k]
                if i == 0:
                    emit(ops, content, ("mid", r))
            emit(ops, content, ("even" if (r + 1) % 2 == 0 else "odd", r + 1))
        return ops, start

    seen: dict[int, list] = {}
    run(lambda ops, content, slot: [seen.setdefault(m, []).append((slot, w)) for w, m in enumerate(content) if m in need])
    assert len(seen) == len(need), f"{len(need) - len(seen)} terms never appear in {rounds} rounds"
    choice: dict[tuple, list] = {}
    for m, slots in seen.items():
        slot, w = min(slots, key=lambda sw: (prefer.index(sw[0][0]), sw[0][1]))
        choice.setdefault(slot, []).append((w, m))
    ops, start = run(lambda ops, content, slot: ops.extend(("rz", w, need[m]) for w, m in choice.get(slot, [])))
    ops = live_slice(ops)
    check(ops, start, need)
    return ops, start


def mirrored(ops: list[Op], W: int) -> list[Op]:
    return [(op[0], W - 1 - op[1], W - 1 - op[2]) if op[0] == "cx" else (op[0], W - 1 - op[1], op[2]) for op in ops]


def layers_of(ops: list[Op]) -> list[list[tuple[int, int]]]:
    """CNOTs grouped by ASAP layer."""
    t: dict[int, int] = {}
    out: list[list[tuple[int, int]]] = []
    for op in ops:
        if op[0] == "cx":
            layer = max(t.get(op[1], 0), t.get(op[2], 0)) + 1
            t[op[1]] = t[op[2]] = layer
            while len(out) < layer:
                out.append([])
            out[layer - 1].append((op[1], op[2]))
    return out


# --------------------------------------------------------------------------- reports


FIG4A_LINES = [[(2, 3), (1, 3), (1, 4), (0, 4), (0,)],
               [(3, 4), (2, 4), (2,), (1,), (0, 1)],
               [(4,), (3,), (0, 3), (0, 2), (1, 2)]]
FIG4A_LAYERS = ["2>1 4>3", "0>1 2>3", "1>0 3>2", "1>2 3>4"] * 2      # read off the figure, wires 0..4 from the top


def verify() -> None:
    # 1. the figure: labels on the three spanning lines and the eight CNOT layers
    _, angles = instance("dense", 5, 0)
    need = full_need(angles, 5)
    ops, start, rows = klaver_up(5, need)
    lines = [[tuple(sorted(t for t in (row[k], row[k + 1]) if t != GHOST)) for k in range(5)] for row in rows[::2]]
    assert lines == FIG4A_LINES, lines
    assert [" ".join(f"{c}>{t}" for c, t in sorted(L)) for L in layers_of(ops)] == FIG4A_LAYERS
    check(ops, start, need)
    print("Fig. 4(a), n=5: the rebuilt circuit has the figure's labels on all three spanning lines and its 8 CNOT layers")

    # 2. the paper's counts, and that n-1 rounds cover every pair and every single-qubit term
    for n in range(3, 41):
        _, angles = instance("dense", n, 0)
        need = full_need(angles, n)
        ok = []
        for first in (0, 1):
            try:
                ops, start, _ = klaver_up(n, need, first)
                check(ops, start, need)
                assert cx_count(ops) == (n - 1) ** 2 and cx_layers(ops) == 2 * n - 2
                ok.append(first)
            except AssertionError:
                pass
        assert ok, f"n={n}: n-1 rounds do not cover every label"
        if n in (5, 6, 7, 8) or len(ok) < 2:
            print(f"  n={n:2d}: (n-1)^2 = {(n - 1) ** 2:4d} CNOTs, 2n-2 = {2 * n - 2:2d} layers, all {n * (n + 1) // 2} labels on the "
                  f"spanning lines; first round with controls on wires {' or '.join('0,2,..' if f == 0 else '1,3,..' for f in ok)}")
    print("paper's U_P: (n-1)^2 CNOTs in 2n-2 layers and every pair and single-qubit label, n = 3..40")

    # 3. the same network as the pipeline's: mirrored, their gate list is `row_network` in our layer order
    for n in range(3, 20):
        _, angles = instance("dense", n, 0)
        need = full_need(angles, n)
        theirs, _, _ = klaver_up(n, need, rz="asap")
        W = n
        ours, _, _ = row_network(zigzag(n)[::-1], need, rounds=n - 1, first=(W - 1) % 2, up_first=False)
        assert [sorted(L) for L in layers_of(mirrored(theirs, W))] == [sorted(L) for L in layers_of(ours)]
    print("mirrored, the paper's CNOT layers are the pipeline's round rule on the reversed row, layer by layer (n = 3..19)")

    # 4. the pipeline's network is `row_network` + `trimmed` on its row
    for n in (4, 5, 6, 7, 8, 12, 16, 32):
        _, angles = instance("dense", n, 0)
        need = pair_need(angles)
        ops, start, row = pipeline_network(angles, n)
        mine, _ = trimmed(*row_network(row, need)[:2])
        cx = lambda o: [op for op in o if op[0] == "cx"]
        rz = lambda o: sorted(op for op in o if op[0] == "rz")
        assert cx(mine) == cx(ops) and rz(mine) == rz(ops), f"n={n}: builder and pipeline differ"
    print("pipeline's dense network = row_network + trimming on its row: same CNOT list, same Rz gates (n = 4..32)")

    # 5. output distributions
    for n in (4, 5, 6, 7, 8, 9):
        _, angles = instance("dense", n, 1)
        need = full_need(angles, n)
        for kind in ("lines", "asap"):
            ops, start, _ = klaver_up(n, need, rz=kind)
            check(ops, start, need)
            verify_distribution(ops, start, need, n)
        pairs = pair_need(angles)
        ops, start, _ = pipeline_network(angles, n)
        verify_distribution(ops, start, pairs, n)
        ops, start, _ = reference_network(angles, n)
        assert len(start) == n - 1
        verify_distribution(ops, start, pairs, n)
        print(f"  n={n}: distributions match (paper's U_P with local fields; pipeline; reference qubit on {n - 1} wires)")
    # sparse pattern on n-1 wires, to see that the reference trick is not special to the dense case
    for n in (6, 8, 10):
        _, angles = instance("sparse", n, 2)
        pairs = pair_need(angles)
        ops, start, _ = row_network(list(range(n)), pairs)
        ops, start = trimmed(ops, start)
        check(ops, start, pairs)
        verify_distribution(ops, start, pairs, n)
    print("  sparse n = 6, 8, 10 on n-1 wires: distributions match")


def table(sizes: list[int]) -> list[dict]:
    print(f"{'n':>3s} {'pairs':>5s} | {'paper U_P':>12s} | {'paper, pairs only':>17s} | {'pipeline':>12s} {'ghost':>5s} | "
          f"{'reference qubit':>15s}    (CNOTs / CNOT layers)")
    out = []
    for n in sizes:
        _, angles = instance("dense", n, 0)
        pairs = pair_need(angles)
        full = full_need(angles, n)
        pub = None
        for first in (0, 1):
            ops, start, _ = klaver_up(n, full, first)
            try:
                check(ops, start, full)
                pub = (ops, start, first)
                break
            except AssertionError:
                continue
        assert pub is not None
        # the published CNOT sequence used for the pairs alone, with our clean-up
        best = None
        for first in (0, 1):
            ops, start, _ = row_network(zigzag(n), pairs, rounds=n - 1, first=first, up_first=True)
            try:
                ops, start = trimmed(ops, start)
                check(ops, start, pairs)
            except AssertionError:
                continue
            key = (cx_layers(ops), cx_count(ops))
            best = key if best is None or key < best else best
        ours, _, row = pipeline_network(angles, n)
        ref, rstart, _ = reference_network(angles, n)
        rec = dict(n=n, pairs=len(pairs), paper=(cx_count(pub[0]), cx_layers(pub[0])), paper_pairs_trimmed=(best[1], best[0]),
                   pipeline=(cx_count(ours), cx_layers(ours)), ghost=row.index(GHOST), reference=(cx_count(ref), cx_layers(ref)),
                   reference_wires=len(rstart))
        out.append(rec)
        print(f"{n:3d} {len(pairs):5d} | {rec['paper'][0]:6d} / {rec['paper'][1]:3d} | {best[1]:11d} / {best[0]:3d} | "
              f"{rec['pipeline'][0]:6d} / {rec['pipeline'][1]:3d} {rec['ghost']:5d} | {rec['reference'][0]:9d} / {rec['reference'][1]:3d}")
    return out


def on_devices(circuits: dict[str, tuple[list[Op], Start]], n: int, names: list[str], tag: str = "") -> list[dict]:
    out = []
    for name in names:
        topo = get_topology(name, n)
        if not topo.fits(n):
            continue
        e2, e1 = topo.two_qubit_error, topo.single_qubit_error
        for label, (ops, start) in circuits.items():
            phys, playout, _ = on_device(ops, start, n, topo)
            m = measure(phys, playout, topo, n)
            errors = -m["two_qubit_m_h"] * math.log1p(-e2) - m["single_h"] * math.log1p(-e1)
            out.append(dict(case=tag, topology=name, circuit=label, wires=len(start), cx_layers=cx_layers(ops), errors=errors, **m))
            print(f"  {tag:14s} {name:5s} {label:36s} {len(start):3d} wires {cx_count(ops):5d} CX {cx_layers(ops):3d} layers: "
                  f"{m['depth_h']:4d} / {m['depth_w_h']:6.1f} / {m['two_qubit_m_h']:4d} / {m['single_h']:4d} / {errors:5.2f}", flush=True)
    return out


def devices(n: int, names: list[str]) -> list[dict]:
    """Dense pattern: the paper's circuit, the pipeline's and the reference-qubit one, each
    with the Rz gates where the pipeline puts them and on complete rows."""
    _, angles = instance("dense", n, 0)
    pairs = pair_need(angles)
    circuits = {}
    ops, start, _ = row_network(zigzag(n), pairs, rounds=n - 1, first=0, up_first=True, rz="lines")
    check(ops, start, pairs)
    circuits["paper U_P, as published"] = (ops, start)
    ops, start, row = pipeline_network(angles, n)
    circuits["pipeline"] = (ops, start)
    circuits["pipeline row, Rz on rows"] = rows_variant(row, pairs)
    ops, start, (first, up_first) = reference_network(angles, n)
    circuits["reference qubit"] = (ops, start)
    circuits["reference qubit, Rz on rows"] = rows_variant(list(range(n)), pairs, first, up_first)
    print(f"\ndense n={n}: paper depth / weighted depth / two-qubit gates / single-qubit gates / expected gate errors")
    return on_devices(circuits, n, names, f"dense {n}")


def rz_report(names: list[str]) -> list[dict]:
    """Sparse and RHG rows of the benchmark (results/triangle.json, no search rerun): the
    pipeline's Rz placement against Rz on complete rows where a row holds the parity."""
    from benchmark.run_benchmark import RESULTS_DIR
    from swapnet.triangle_network import free_pair_network

    stored = {(r["pattern"], r["n"], r["seed"]): r["row"] for r in json.loads((RESULTS_DIR / "triangle.json").read_text()) if r.get("row")}
    out = []
    print("paper depth / weighted depth / two-qubit gates / single-qubit gates / expected gate errors")
    for pattern, n, seed in (("dense", 32, 0), ("sparse", 32, 0), ("sparse", 32, 1), ("sparse", 32, 2), ("rhg", 44, 0), ("rhg", 90, 0)):
        _, angles = instance(pattern, n, seed)
        need = pair_need(angles)
        row = stored[(pattern, n, seed)]
        ops, start, net = free_pair_network(sorted(angles), angles, n, row)
        circuits = {"pipeline": (ops, start), "Rz on rows where possible": slotted(row, need, len(net.round_end) - 1)}
        out += on_devices(circuits, n, names, f"{pattern} {n} s{seed}")
    return out


# --------------------------------------------------------------------------- drawing


def draw(n: int, out: Path) -> None:
    """The paper's U_P, the pipeline's circuit and the reference-qubit circuit for n qubits.
    Circle = parity a wire starts with, box = Rz on the parity written in it."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    _, angles = instance("dense", n, 0)
    pairs = pair_need(angles)
    full = full_need(angles, n)
    name = lambda m: "".join(str(q) for q in members(m))
    panels = []
    ops, start, _ = klaver_up(n, full)
    panels.append((f"Klaver et al., Fig. 4(a): {cx_count(ops)} CNOTs in {cx_layers(ops)} layers",
                   "all pairs and all single-qubit terms; Rz only on complete rows", ops, start, None, True))
    ops, start, row = pipeline_network(angles, n)
    panels.append((f"This repo's pipeline: {cx_count(ops)} CNOTs in {cx_layers(ops)} layers",
                   f"pairs only; same rounds, mirrored; empty element at row position {row.index(GHOST)}; unused CNOTs removed",
                   ops, start, None, False))
    ops, start, _ = reference_network(angles, n)
    panels.append((f"Qubit {n - 1} as reference: {cx_count(ops)} CNOTs in {cx_layers(ops)} layers on {n - 1} wires",
                   f"pairs only; a label written a stands for the pair a{n - 1}; qubit {n - 1} is not on the chip", ops, start, n - 1, False))

    INK, MUTED, PAIR, SINGLE, WIRE = "#1f2328", "#6b7280", "#008a17", "#257de0", "#9aa0a6"
    unit = 0.6                                               # inches per layer and per wire
    x0, x1 = -1.5, max(cx_layers(p[2]) for p in panels) + 1.4
    spans = [len(p[3]) + 1.9 for p in panels]                # vertical extent of a panel in wire units
    gap, foot = 0.1, 0.6                                     # inches: space above a panel, legend lines at the bottom
    fig_w, fig_h = (x1 - x0) * unit, sum(spans) * unit + gap * len(panels) + foot
    fig = plt.figure(figsize=(fig_w, fig_h))
    top = fig_h
    for (title, subtitle, ops, start, ref, columns), span in zip(panels, spans):
        top -= gap
        ax = fig.add_axes((0, (top - span * unit) / fig_h, 1, span * unit / fig_h))
        top -= span * unit
        W = len(start)
        show = (lambda m: name(m ^ (1 << ref)) if bin(m).count("1") == 2 and m >> ref & 1 else name(m)) if ref is not None else name
        label = {w: mask(qs) for w, qs in start.items()}
        used = {q for op in ops for q in (op[1:3] if op[0] == "cx" else op[1:2])}
        t: dict[int, int] = {}
        made: dict[int, int] = {}                            # layer of the CNOT that gave the wire its present parity
        for w in range(W):
            ax.plot([-0.45, x1 - 0.5], [w, w], color=WIRE, lw=1.0, zorder=1)
            ax.text(-0.75, w, f"w{w}", ha="right", va="center", fontsize=8, color=MUTED)
            ax.add_patch(plt.Circle((0, w), 0.3, facecolor="white", edgecolor=INK, lw=1.0, zorder=3))
            ax.text(0, w, show(label[w]), ha="center", va="center", fontsize=8, color=INK, zorder=4)
            if w not in used:
                ax.text(0.5, w - 0.2, "no gate on this wire", ha="left", va="center", fontsize=7.5, color=MUTED)
        for op in ops:
            if op[0] == "cx":
                c, tg = op[1], op[2]
                x = max(t.get(c, 0), t.get(tg, 0)) + 1
                t[c] = t[tg] = x
                made[tg] = x
                label[tg] ^= label[c]
                ax.plot([x, x], [c, tg], color=INK, lw=1.2, zorder=2)
                ax.plot([x], [c], marker="o", ms=5, color=INK, zorder=3)
                ax.add_patch(plt.Circle((x, tg), 0.17, facecolor="white", edgecolor=INK, lw=1.2, zorder=3))
                ax.plot([x - 0.17, x + 0.17], [tg, tg], color=INK, lw=1.2, zorder=4)
                ax.plot([x, x], [tg - 0.17, tg + 0.17], color=INK, lw=1.2, zorder=4)
            else:
                w = op[1]
                x = (max(t.values(), default=0) if columns else made.get(w, 0)) + 0.5
                m = label[w]
                single = bin(m).count("1") == 1 and ref is None
                ax.add_patch(plt.Rectangle((x - 0.25, w - 0.25), 0.5, 0.5, facecolor=SINGLE if single else PAIR, edgecolor="none", zorder=5))
                ax.text(x, w, show(m), ha="center", va="center", fontsize=7.5, color="white", zorder=6, fontweight="bold")
        for layer in range(1, max(t.values(), default=0) + 1):
            ax.text(layer, W - 0.42, str(layer), ha="center", va="center", fontsize=7, color=MUTED)
        ax.text(0, W - 0.42, "layer", ha="center", va="center", fontsize=7, color=MUTED)
        ax.text(x0 + 0.25, -1.35, title, ha="left", va="center", fontsize=10.5, color=INK, fontweight="bold")
        ax.text(x0 + 0.25, -0.88, subtitle, ha="left", va="center", fontsize=8.5, color=MUTED)
        ax.set_xlim(x0, x1)
        ax.set_ylim(W - 0.15, -1.75)
        ax.set_aspect("equal")
        ax.axis("off")
    fig.text(0.25 * unit / fig_w, 0.3 / fig_h, "circle: parity the wire starts with (free)      digits: the qubits whose parity the wire holds\n"
             "green box: Rz on a pair      blue box: Rz on a single-qubit term      top panel drawn as in the paper",
             fontsize=8, color=MUTED, ha="left", va="center", linespacing=1.5)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150, facecolor="white")
    plt.close(fig)
    print(f"wrote {out}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--devices", action="store_true")
    ap.add_argument("--draw", action="store_true")
    ap.add_argument("--rz", action="store_true", help="Rz placement on the stored sparse and RHG rows")
    ap.add_argument("--sizes", nargs="*", type=int, default=[4, 5, 6, 7, 8, 12, 16, 24, 32, 48, 64])
    ap.add_argument("--n", type=int, default=32)
    ap.add_argument("--topologies", nargs="*", default=["SC_1", "SC_2", "SC_3", "SC_4", "SC_5"])
    args = ap.parse_args()
    if args.verify:
        verify()
        return
    if args.draw:
        draw(5, RESULTS / "klaver_compare_n5.png")
        return
    path = RESULTS / "klaver_compare.json"
    stored = json.loads(path.read_text()) if path.exists() else {}
    if args.devices:
        stored["devices"] = devices(args.n, args.topologies)
    elif args.rz:
        stored["rz"] = rz_report(args.topologies)
    else:
        stored["table"] = table(args.sizes)
    path.write_text(json.dumps(stored, indent=1))
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
