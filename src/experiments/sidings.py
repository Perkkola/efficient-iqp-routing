"""Qubits off the line: a first test of "parking" for devices without an n-qubit path.

The pair network keeps a row of tokens on a line; the wire between two row
positions holds the parity of the two tokens.  A qubit next to the line (a
"siding", attached to line wire j) can hold the parity of a parked token u and
a row token x that is on wire j.  Two moves, both between neighbouring qubits
and both keeping every wire on a pair of tokens:

  hop       CNOT(j -> siding) when wire j holds {x, y} and the siding {u, x}:
            the siding now holds {u, y}.  One CNOT, one new pair with u.
  exchange  with wires j-1 = {a, b}, j = {b, c} and the siding = {u, b}:
            CNOT(j -> j-1), CNOT(siding -> j), CNOT(j -> j-1) leaves
            j-1 = {a, u}, j = {u, c}, siding = {u, b}: u has taken b's place
            in the row and b is parked.  Three CNOTs, pairs {a,c}, {u,c}, {a,u}.

`siding_network` is the simplest use: a line of W wires with one siding, the
row runs the usual odd-even rounds and the parked token hops onto every token
that arrives at wire j.  The device is T-shaped and has no path through all of
its qubits.  All pairs of the W+2 tokens are realised (one token plays the
reference of `experiments.klaver_compare`, so nothing is wasted on a ghost).

    uv run python -m experiments.sidings            # checks, then CNOTs and layers against a line
    uv run python -m experiments.sidings --draw     # results/sidings_moves.png, results/sidings_sc3.png
"""
from __future__ import annotations

import argparse
import itertools
from pathlib import Path

from experiments.klaver_compare import check, mask, members, reference_network, trimmed, verify_distribution
from phase_polynomial.common import Op, cx_count
from swapnet.triangle_network import Start, cx_layers

Need = dict[int, float]
RESULTS = Path(__file__).parent / "results"
INK, MUTED, WIRE = "#1f2328", "#6b7280", "#9aa0a6"
BLUE, AMBER, GREEN = "#257de0", "#f2a600", "#008a17"


def all_pairs(tokens: int) -> Need:
    return {mask(e): 0.2 + 0.07 * i for i, e in enumerate(itertools.combinations(range(tokens), 2))}


def moves() -> None:
    """The two moves, on parities written as token sets."""
    a, b, c, u, x, y = (1 << i for i in range(6))
    siding, wire = u | x, x | y
    assert siding ^ wire == u | y                                  # hop
    left, mid, siding = a | b, b | c, u | b                        # exchange
    left ^= mid;    assert left == a | c
    mid ^= siding;  assert mid == u | c
    left ^= mid;    assert left == a | u
    assert (left, mid, siding) == (a | u, u | c, u | b)
    print("hop: 1 CNOT, {u,x} -> {u,y}.   exchange: 3 CNOTs, row a b c -> a u c with b parked; new pairs {a,c}, {u,c}, {a,u}")


def siding_network(W: int, j: int, need: Need, first: int = 0, up_first: bool = False) -> tuple[list[Op], Start]:
    """Line wires 0..W-1 with the row 0..W, one siding (wire W) next to line wire j, parked
    token W+1.  The row runs odd-even rounds until every needed parity has had its Rz; the
    siding hops onto each token that arrives at wire j, and hops ahead when its present
    partner is about to leave."""
    row = list(range(W + 1))
    u, s = W + 1, W
    content = [mask((row[k], row[k + 1])) for k in range(W)] + [mask((u, row[j]))]
    start: Start = {k: members(m) for k, m in enumerate(content)}
    anchor = row[j]
    ops: list[Op] = []
    done: set[int] = set()

    def read(wires) -> None:
        for w in wires:
            m = content[w]
            if m in need and m not in done:
                done.add(m)
                ops.append(("rz", w, need[m]))

    def hop(force: bool = False) -> None:
        nonlocal anchor
        other = content[j] ^ (1 << anchor)                         # the token of wire j that is not the anchor
        assert content[j] >> anchor & 1 and bin(other).count("1") == 1
        if force or ((1 << u) | other in need and (1 << u) | other not in done):
            ops.append(("cx", j, s))
            content[s] ^= content[j]
            anchor = other.bit_length() - 1
            read([s])

    read(range(W + 1))
    hop()
    r = 0
    while len(done) < len(need):
        assert r <= 8 * W + 16, "the network does not realise every needed parity"
        ks = range((first + r) % 2, W, 2)
        for d in ((-1, 1) if up_first else (1, -1)):
            for k in ks:
                t = k + d
                if not 0 <= t < W:
                    continue
                if t == j and content[k] >> anchor & 1:            # the anchor is the token that leaves wire j
                    hop(force=True)
                ops.append(("cx", k, t))
                content[t] ^= content[k]
                read([t])
                if t == j:
                    hop()                                          # onto the token that has just arrived
        for k in ks:
            row[k], row[k + 1] = row[k + 1], row[k]
        assert content[:W] == [mask((row[k], row[k + 1])) for k in range(W)] and content[s] == mask((u, anchor))
        r += 1
    return ops, start


def sc3_line() -> tuple[list[int], list[int]]:
    """A line through the rows of SC_3 (the paper's ibm_washington graph, which lacks the
    couplers 8-9 and 109-114) and the qubits it leaves out."""
    from benchmark.topologies import get_topology

    g = get_topology("SC_3", 127).graph
    row = lambda a, b: list(range(a, b + 1))
    line = (row(113, 126) + [112] + row(94, 108)[::-1] + [90] + row(75, 89) + [74] + row(56, 70)[::-1] + [52] + row(37, 51)
            + [36] + row(18, 32)[::-1] + [14] + row(0, 8))
    assert len(set(line)) == len(line) and all(g.has_edge(a, b) for a, b in zip(line, line[1:]))
    return line, sorted(q for q in g.nodes if q not in set(line))


def draw_moves(out: Path) -> None:
    """The hop and the exchange as small circuits, the parity of every wire written after each CNOT."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    def circuit(ax, title, note, wires, start, gates):
        labels = list(start)
        ax.text(-1.35, -1.25, title, fontsize=10.5, fontweight="bold", color=INK, ha="left", va="center")
        ax.text(-1.35, -0.8, note, fontsize=8.5, color=MUTED, ha="left", va="center")
        for w, name in enumerate(wires):
            ax.plot([-0.1, 2 * len(gates) + 1.1], [w, w], color=WIRE, lw=1.0, zorder=1)
            ax.text(-0.25, w, name, ha="right", va="center", fontsize=8.5, color=MUTED)
            ax.text(0.45, w - 0.3, labels[w], ha="center", va="center", fontsize=9, color=INK)
        for i, (c, t, new, fresh) in enumerate(gates):
            x = 2 * i + 1.3
            ax.plot([x, x], [c, t], color=INK, lw=1.2, zorder=2)
            ax.plot([x], [c], marker="o", ms=5, color=INK, zorder=3)
            ax.add_patch(plt.Circle((x, t), 0.17, facecolor="white", edgecolor=INK, lw=1.2, zorder=3))
            ax.plot([x - 0.17, x + 0.17], [t, t], color=INK, lw=1.2, zorder=4)
            ax.plot([x, x], [t - 0.17, t + 0.17], color=INK, lw=1.2, zorder=4)
            labels[t] = new
            for w in range(len(wires)):
                changed = w == t
                ax.text(x + 1.0, w - 0.3, labels[w], ha="center", va="center", fontsize=9, color=INK,
                        fontweight="bold" if changed else "normal",
                        bbox=dict(boxstyle="round,pad=0.25", facecolor="#d9f2de" if changed and fresh else "none", edgecolor="none"))
        ax.set_xlim(-1.5, 8.2)
        ax.set_ylim(len(wires) - 0.4, -1.6)
        ax.set_aspect("equal")
        ax.axis("off")

    fig, axes = plt.subplots(2, 1, figsize=(7.6, 5.6), gridspec_kw={"height_ratios": [3.2, 4.2]})
    circuit(axes[0], "Hop: 1 CNOT", "the parked token u changes partner from x to y; the row is untouched",
            ["line wire j", "siding"], ["{x, y}", "{u, x}"], [(0, 1, "{u, y}", True)])
    circuit(axes[1], "Exchange: 3 CNOTs", "row  a b c  with u parked   becomes   a u c  with b parked",
            ["line wire j-1", "line wire j", "siding"], ["{a, b}", "{b, c}", "{u, b}"],
            [(1, 0, "{a, c}", True), (2, 1, "{u, c}", True), (1, 0, "{a, u}", True)])
    fig.text(0.03, 0.02, "{p, q}: the wire holds the parity of tokens p and q.  Green: a pair that is new on that wire (an Rz can go there).",
             fontsize=8, color=MUTED)
    fig.subplots_adjust(left=0.02, right=0.98, top=0.99, bottom=0.07, hspace=0.05)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150, facecolor="white")
    plt.close(fig)
    print(f"wrote {out}")


def draw_sc3(out: Path) -> None:
    """SC_3 with the line and the qubits off it."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from benchmark.topologies import get_topology

    topo = get_topology("SC_3", 127)
    g, pos = topo.graph, topo.positions
    line, off = sc3_line()
    on = set(line)
    contacts = {q: [x for x in g.neighbors(q) if x in on] for q in off}
    kinds = {"bridge with two contacts": ([q for q in off if len(contacts[q]) == 2], BLUE, "o"),
             "qubit with one contact": ([q for q in off if len(contacts[q]) == 1 and all(x in on for x in g.neighbors(q))], AMBER, "s"),
             "branch of six qubits": ([q for q in off if any(x not in on for x in g.neighbors(q))], GREEN, "D")}
    fig, ax = plt.subplots(figsize=(9.6, 7.4))
    step = set(zip(line, line[1:])) | set(zip(line[1:], line))
    for a, b in g.edges():
        if (a, b) not in step:
            ax.plot(*zip(pos[a], pos[b]), color="#c9ced6", lw=1.2, zorder=1)
    ax.plot(*zip(*(pos[q] for q in line)), color=INK, lw=2.4, zorder=2, solid_joinstyle="round")
    ax.scatter(*zip(*(pos[q] for q in line)), s=16, color=INK, zorder=3)
    for name, (qs, colour, marker) in kinds.items():
        ax.scatter(*zip(*(pos[q] for q in qs)), s=90, color=colour, marker=marker, edgecolor="white", linewidth=1.5, zorder=4,
                   label=f"{name} ({len(qs)})")
    for q, text, dx, dy, ha in ((line[0], "line starts", -0.2, -0.55, "center"), (line[-1], "line ends", -0.1, 0.55, "right"),
                                (30, "junction", 0.0, -0.55, "center")):
        ax.text(pos[q][0] + dx, pos[q][1] + dy, text, fontsize=8.5, color=INK, ha=ha, va="center")
    ax.text(8.35, 0.55, "missing coupler", fontsize=8.5, color=MUTED, ha="left", va="center")
    ax.text(pos[109][0] + 0.25, pos[109][1] - 0.5, "missing coupler", fontsize=8.5, color=MUTED, ha="left", va="center")
    ax.plot([], [], color=INK, lw=2.4, label=f"line of {len(line)} qubits")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=2, frameon=False, fontsize=9)
    ax.set_title(f"SC_3 (127 qubits): no line through all qubits; {len(off)} qubits are next to the line or behind a junction",
                 fontsize=10.5, loc="left", color=INK)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(out, dpi=150, facecolor="white")
    plt.close(fig)
    print(f"wrote {out}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--draw", action="store_true")
    if ap.parse_args().draw:
        draw_moves(RESULTS / "sidings_moves.png")
        draw_sc3(RESULTS / "sidings_sc3.png")
        return
    moves()
    print(f"\n{'line':>5s} {'siding at':>9s} {'tokens':>6s} {'pairs':>5s} | {'T-shape':>12s} | {'line of the same size':>21s}   (CNOTs / CNOT layers)")
    for W in (4, 5, 6, 7, 8, 12, 16, 24, 31):
        tokens = W + 2
        need = all_pairs(tokens)
        best = None
        for j, first, up in itertools.product(range(W), (0, 1), (False, True)):
            ops, start = trimmed(*siding_network(W, j, need, first, up))
            check(ops, start, need)
            key = (cx_layers(ops), cx_count(ops), j)
            if best is None or key < best[0]:
                best = (key, ops, start)
        (layers, cx, j), ops, start = best
        if tokens <= 10:
            verify_distribution(ops, start, need, tokens)
        angles = {tuple(members(m)): th for m, th in need.items()}
        ref, _, _ = reference_network(angles, tokens)
        print(f"{W:5d} {j:9d} {tokens:6d} {len(need):5d} | {cx:6d} / {layers:3d} | {cx_count(ref):15d} / {cx_layers(ref):3d}"
              + ("   output distribution checked" if tokens <= 10 else ""))


if __name__ == "__main__":
    main()
