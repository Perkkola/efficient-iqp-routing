"""All CNOT-optimal "pair cover" schedules on a line, and drawings of them.

A schedule is a sequence of nearest-neighbour CNOTs on n wires (wire i starts
with x_i) after which every parity x_a⊕x_b has appeared on some wire; with an
Rz at each first appearance it implements any dense IQP layer up to a free
final basis change.  `results/exact/enum_all.c` enumerates every minimum-length
schedule, one per commutation class (gates on disjoint edges commute); this
module validates them, groups mirror images (wire i <-> n−1−i), and draws one
circuit per mirror class with the parity realised after each CNOT marked.

    cc -O3 -o src/benchmark/results/exact/enum_all src/benchmark/results/exact/enum_all.c
    src/benchmark/results/exact/enum_all 7 24 > src/benchmark/circuits/raw_n7.txt
    uv run python -m swapnet.exact_line            # validate, group, draw, index

Minimum-DEPTH circuits (`results/exact/layers.c`, two-stage layer search):
every ASAP-layered circuit of minimum depth is enumerated, those from which a
single CNOT can be removed without losing the cover are dropped (irredundant
circuits only), mirror images are grouped, and each is drawn with a barrier
after every layer, in `circuits/depth_n<n>/`:

    src/benchmark/results/exact/layers 6 10 enum > src/benchmark/circuits/rawdepth_n6.txt
    uv run python -m swapnet.exact_line --kind depth

For n = 7 only the minimum depth is known (14: `layers 7 13 find` exhausts with
no circuit); enumerating depth 14 is out of reach, see `DEPTH_ONLY`.
"""

from __future__ import annotations

import argparse
import itertools
import json
from multiprocessing import Pool
from pathlib import Path

CIRCUITS_DIR = Path(__file__).resolve().parents[1] / "benchmark" / "circuits"
OPTIMUM = {4: 6, 5: 10, 6: 16, 7: 24, 8: 32}
MIN_DEPTH = {4: 5, 5: 8, 6: 10}            # extended by main() from the raw files
Gate = tuple[int, int]


def parse(line: str) -> list[Gate]:
    return [tuple(map(int, tok.split(">"))) for tok in line.split()]


def replay(seq: list[Gate], n: int) -> list[tuple[int, int, bool]]:
    """(control, target, new pair?) per gate, asserting nearest-neighbour gates."""
    pairs = {(1 << a) | (1 << b) for a, b in itertools.combinations(range(n), 2)}
    w = [1 << i for i in range(n)]
    seen, out = set(), []
    for c, t in seq:
        assert abs(c - t) == 1, f"not nearest-neighbour: {c}->{t}"
        w[t] ^= w[c]
        new = w[t] in pairs and w[t] not in seen
        seen.add(w[t]) if new else None
        out.append((c, t, new))
    assert seen == pairs, f"covers {len(seen)} of {len(pairs)} pairs"
    return out


def contents(seq: list[Gate], n: int) -> list[list[int]]:
    """Wire contents (bit masks) after each gate."""
    w = [1 << i for i in range(n)]
    hist = []
    for c, t in seq:
        w[t] ^= w[c]
        hist.append(list(w))
    return hist


def canonical(seq: list[Gate]) -> tuple[Gate, ...]:
    """Lexicographic normal form of the commutation class: no adjacent commuting
    pair in decreasing edge order (on a line this is a complete normal form)."""
    s = list(seq)
    changed = True
    while changed:
        changed = False
        for i in range(len(s) - 1):
            a, b = min(s[i]), min(s[i + 1])
            if abs(a - b) >= 2 and a > b:
                s[i], s[i + 1] = s[i + 1], s[i]
                changed = True
    return tuple(s)


def mirror(seq: list[Gate], n: int) -> tuple[Gate, ...]:
    return canonical([(n - 1 - c, n - 1 - t) for c, t in seq])


def depth(seq: list[Gate]) -> int:
    t: dict[int, int] = {}
    d = 0
    for c, tg in seq:
        layer = max(t.get(c, 0), t.get(tg, 0)) + 1
        t[c] = t[tg] = layer
        d = max(d, layer)
    return d


def max_weight(seq: list[Gate], n: int) -> int:
    return max(bin(m).count("1") for row in contents(seq, n) for m in row)


def analyse(n: int, raw: Path) -> list[dict]:
    seqs = [parse(l) for l in raw.read_text().splitlines() if l.strip()]
    classes = {canonical(s) for s in seqs}
    assert len(classes) == len(seqs), "two lines are the same commutation class"
    assert all(len(s) == OPTIMUM[n] for s in seqs), "a schedule has the wrong length"
    groups: dict[tuple, list[tuple]] = {}
    for s in seqs:
        replay(s, n)
        cs, cm = canonical(s), mirror(s, n)
        groups.setdefault(min(cs, cm), []).append(cs)
    out = []
    for rep, members in groups.items():
        members = sorted(set(members))
        rep = min(members, key=lambda s: (min(s[0]), s))     # prefer the member starting on the left
        rows = replay(list(rep), n)
        out.append(dict(n=n, gates=[list(g) for g in rep], cnots=len(rep), depth=depth(list(rep)),
                        waste=sum(1 for *_, new in rows if not new), max_weight=max_weight(list(rep), n),
                        self_mirror=len(members) == 1, members=len(members)))
    out.sort(key=lambda r: (r["depth"], r["max_weight"], r["gates"]))
    for i, r in enumerate(out, 1):
        r["id"] = i
    return out


def parse_layers(line: str) -> list[list[Gate]]:
    return [[tuple(map(int, tok.split(">"))) for tok in L.split()] for L in line.split("|") if L.strip()]


def asap_layers(seq: list[Gate]) -> tuple[tuple[Gate, ...], ...]:
    """Unique ASAP layering of a gate sequence (each gate one layer after the
    latest gate on either of its wires), gates sorted within a layer."""
    t: dict[int, int] = {}
    layers: dict[int, list[Gate]] = {}
    for c, tg in seq:
        L = max(t.get(c, 0), t.get(tg, 0)) + 1
        t[c] = t[tg] = L
        layers.setdefault(L, []).append((c, tg))
    return tuple(tuple(sorted(layers[L])) for L in sorted(layers))


def covers(seq: list[Gate], n: int) -> bool:
    pairs = {(1 << a) | (1 << b) for a, b in itertools.combinations(range(n), 2)}
    w = [1 << i for i in range(n)]
    seen = set()
    for c, t in seq:
        w[t] ^= w[c]
        if w[t] in pairs:
            seen.add(w[t])
    return seen == pairs


def analyse_depth(n: int, raw: Path) -> list[dict]:
    circuits = [parse_layers(l) for l in raw.read_text().splitlines() if l.strip()]
    D = len(circuits[0])
    assert all(len(c) == D for c in circuits), "circuits of different depth in one file"
    groups: dict[tuple, list[tuple]] = {}
    for layers in circuits:
        seq = [g for L in layers for g in L]
        assert asap_layers(seq) == tuple(tuple(sorted(L)) for L in layers), "not ASAP-layered"
        assert covers(seq, n), "does not cover all pairs"
        if any(covers(seq[:i] + seq[i + 1:], n) for i in range(len(seq))):
            continue                                            # redundant: a CNOT can be dropped
        canon = asap_layers(seq)
        mir = asap_layers([(n - 1 - c, n - 1 - t) for c, t in seq])
        groups.setdefault(min(canon, mir), []).append(canon)
    out = []
    for key, members in groups.items():
        members = sorted(set(members))
        rep = min(members, key=lambda L: (min(L[0][0]), L))
        seq = [g for L in rep for g in L]
        rows = replay_cover(seq, n)
        out.append(dict(n=n, kind="depth", layers=[[list(g) for g in L] for L in rep], gates=[list(g) for g in seq],
                        cnots=len(seq), depth=len(rep), waste=sum(1 for new in rows if not new),
                        max_weight=max_weight(seq, n), self_mirror=len(members) == 1, members=len(members)))
    out.sort(key=lambda r: (r["cnots"], r["max_weight"], r["gates"]))
    for i, r in enumerate(out, 1):
        r["id"] = i
    return out


def replay_cover(seq: list[Gate], n: int) -> list[bool]:
    """New pair per gate (no completeness assertion)."""
    pairs = {(1 << a) | (1 << b) for a, b in itertools.combinations(range(n), 2)}
    w = [1 << i for i in range(n)]
    seen, out = set(), []
    for c, t in seq:
        w[t] ^= w[c]
        new = w[t] in pairs and w[t] not in seen
        if new:
            seen.add(w[t])
        out.append(new)
    return out


def draw(args: tuple[dict, Path]) -> str:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from qiskit import QuantumCircuit, QuantumRegister
    from qiskit.circuit import Gate as QGate

    r, out = args
    n, seq = r["n"], [tuple(g) for g in r["gates"]]
    qc = QuantumCircuit(*[QuantumRegister(1, f"w{k}") for k in range(n)])
    w = [1 << i for i in range(n)]
    pairs = {(1 << a) | (1 << b) for a, b in itertools.combinations(range(n), 2)}
    seen = set()
    layers = [[tuple(g) for g in L] for L in r["layers"]] if r.get("kind") == "depth" else [[g] for g in seq]
    for L in layers:
        made = []
        for c, t in L:                                   # gates in a layer act on disjoint wires
            qc.cx(c, t)
            w[t] ^= w[c]
            if w[t] in pairs and w[t] not in seen:
                seen.add(w[t])
                made.append((t, w[t]))
        for t, m in made:
            a, b = (q for q in range(n) if m >> q & 1)
            qc.append(QGate(name="zz", num_qubits=1, params=[], label=f"{a}{b}"), [t])
        if r.get("kind") == "depth":
            qc.barrier()
    style = {"displaycolor": {"zz": ("#1baf7a", "#ffffff")}}
    fig = qc.draw(output="mpl", fold=-1, style=style, plot_barriers=True)
    sym = "self-mirror" if r["self_mirror"] else "plus its mirror image"
    tag = f"#{r['id']}" if isinstance(r["id"], int) else f"({r['id']})"
    what = "minimum-depth circuit" if r.get("kind") == "depth" else "CNOT optimum"
    sep = "; dashed line = end of a layer" if r.get("kind") == "depth" else ""
    fig.suptitle(f"n={n} {what} {tag}: {r['cnots']} CNOTs ({r['waste']} without a new pair), "
                 f"CNOT depth {r['depth']}, max parity weight {r['max_weight']}, {sym}; green box = pair x_a⊕x_b realised (Rz here){sep}",
                 fontsize=9)
    fig.savefig(out, bbox_inches="tight", dpi=110)
    plt.close(fig)
    return out.name


def write_index(all_results: dict[int, list[dict]]) -> None:
    lines = ["# All CNOT-optimal pair-cover schedules on a line, n = 4..7", "",
             "Each schedule is a sequence of nearest-neighbour CNOTs on n wires (wire i starts",
             "with x_i) after which every parity x_a⊕x_b has appeared on some wire, so an Rz",
             "there (green box) implements any dense IQP layer up to a free final basis change.",
             "Schedules are counted up to commuting gates on disjoint edges; one drawing per",
             "mirror class (wire i ↔ n−1−i). Enumerated by `results/exact/enum_all.c`,",
             "checked against an unrestricted brute force for n ≤ 6, every schedule replayed;",
             "regenerate with `uv run python -m swapnet.exact_line`.", "",
             "| n | optimum CNOTs | schedules | mirror classes | self-mirror | CNOT depth (min–max) | max parity weight (min–max) |",
             "|---|---|---|---|---|---|---|"]
    for n, res in sorted(all_results.items()):
        lines.append(f"| {n} | {OPTIMUM[n]} | {sum(r['members'] for r in res)} | {len(res)} | "
                     f"{sum(r['self_mirror'] for r in res)} | {min(r['depth'] for r in res)}–{max(r['depth'] for r in res)} | "
                     f"{min(r['max_weight'] for r in res)}–{max(r['max_weight'] for r in res)} |")
    lines += ["", "Per-n lists (sorted by CNOT depth, then max parity weight):", ""]
    lines += [f"- [n = {n}](n{n}/index.md)" for n in sorted(all_results)]
    (CIRCUITS_DIR / "README.md").write_text("\n".join(lines) + "\n")
    for n, res in all_results.items():
        rows = [f"# n = {n}: {len(res)} mirror classes of {OPTIMUM[n]}-CNOT schedules", "",
                "| # | depth | waste | max weight | mirror | gates (control>target) | drawing |", "|---|---|---|---|---|---|---|"]
        for r in res:
            g = " ".join(f"{c}>{t}" for c, t in r["gates"])
            rows.append(f"| {r['id']} | {r['depth']} | {r['waste']} | {r['max_weight']} | "
                        f"{'self' if r['self_mirror'] else 'pair'} | `{g}` | [png](n{n}_{r['id']:04d}.png) |")
        (CIRCUITS_DIR / f"n{n}" / "index.md").write_text("\n".join(rows) + "\n")


# Sizes where the minimum depth is proven but the circuits are not enumerated:
# n -> (minimum depth, how the depth below was excluded, one circuit of that depth).
DEPTH_ONLY = {7: (14, "`layers 7 13 find`, two workers, 19 CPU-days, no circuit",
                  "1>0 | 2>1 | 0>1 3>2 | 2>3 | 2>1 4>3 | 3>2 5>4 | 2>1 3>4 6>5 | 0>1 2>3 5>4 | 1>2 4>3 | 1>0 3>2 4>5 | 2>1 3>4 | 0>1 2>3 5>4 | 1>2 4>3 | 2>3")}


def depth_only_record(n: int) -> dict:
    """The stored example of a size in `DEPTH_ONLY`, in the form `draw` takes."""
    d, _, example = DEPTH_ONLY[n]
    layers = parse_layers(example)
    seq = [g for L in layers for g in L]
    assert len(layers) == d and covers(seq, n) and asap_layers(seq) == tuple(tuple(sorted(L)) for L in layers)
    mir = asap_layers([(n - 1 - c, n - 1 - t) for c, t in seq])
    return dict(n=n, kind="depth", id="example", layers=[[list(g) for g in L] for L in layers], gates=[list(g) for g in seq],
                cnots=len(seq), depth=d, waste=sum(1 for new in replay_cover(seq, n) if not new),
                max_weight=max_weight(seq, n), self_mirror=mir == asap_layers(seq), members=1)


def write_depth_index(all_results: dict[int, list[dict]]) -> None:
    lines = ["# All minimum-depth pair-cover circuits on a line", "",
             "Same problem as the CNOT optima in `README.md`, but minimising CNOT layers (gates on",
             "disjoint wires share a layer) at any CNOT count. Found by the two-stage layer search",
             "`results/exact/layers.c` (layer topologies enumerated, CNOT directions solved per",
             "topology prefix, after Li et al. arXiv:2607.24195). Every ASAP-layered circuit of",
             "minimum depth is enumerated; circuits from which one CNOT can be removed while still",
             "covering every pair are dropped; one drawing per mirror class, with a barrier after",
             "every layer. Regenerate with `uv run python -m swapnet.exact_line --kind depth`.", "",
             "| n | minimum depth | pair network depth | circuits | mirror classes | CNOTs (min–max) | max parity weight (min–max) |",
             "|---|---|---|---|---|---|---|"]
    pair_depth = {4: 7, 5: 10, 6: 12, 7: 15, 8: 17}
    for n, res in sorted(all_results.items()):
        lines.append(f"| {n} | {res[0]['depth']} | {pair_depth.get(n, '')} | {sum(r['members'] for r in res)} | {len(res)} | "
                     f"{min(r['cnots'] for r in res)}–{max(r['cnots'] for r in res)} | "
                     f"{min(r['max_weight'] for r in res)}–{max(r['max_weight'] for r in res)} |")
    for n, (d, proof, example) in sorted(DEPTH_ONLY.items()):
        if n in all_results:
            continue
        r = depth_only_record(n)
        lines += ["", f"n = {n}: minimum depth {d} (pair network {pair_depth[n]}). Depth {d - 1} is excluded by exhaustive search",
                  f"({proof}); the depth-{d} circuits are not enumerated, as that needs the whole",
                  f"depth-{d} space. One example, {r['cnots']} CNOTs (not necessarily the fewest at this depth),",
                  f"max parity weight {r['max_weight']}, drawn in [depth_n{n}/depth_n{n}_example.png](depth_n{n}/depth_n{n}_example.png):", "",
                  f"    {example}"]
    lines += ["", "Per-n lists (sorted by CNOT count, then max parity weight):", ""]
    lines += [f"- [n = {n}](depth_n{n}/index.md)" for n in sorted(all_results)]
    (CIRCUITS_DIR / "DEPTH.md").write_text("\n".join(lines) + "\n")
    for n, res in all_results.items():
        rows = [f"# n = {n}: {len(res)} mirror classes of depth-{res[0]['depth']} circuits", "",
                "| # | CNOTs | waste | max weight | mirror | layers (control>target, '|' between layers) | drawing |",
                "|---|---|---|---|---|---|---|"]
        for r in res:
            g = " \\| ".join(" ".join(f"{c}>{t}" for c, t in L) for L in r["layers"])
            rows.append(f"| {r['id']} | {r['cnots']} | {r['waste']} | {r['max_weight']} | "
                        f"{'self' if r['self_mirror'] else 'pair'} | `{g}` | [png](depth_n{n}_{r['id']:04d}.png) |")
        (CIRCUITS_DIR / f"depth_n{n}" / "index.md").write_text("\n".join(rows) + "\n")


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sizes", nargs="*", type=int, default=[4, 5, 6, 7])
    ap.add_argument("--no-draw", action="store_true")
    ap.add_argument("--workers", type=int, default=7)
    ap.add_argument("--kind", choices=["cnot", "depth"], default="cnot",
                    help="cnot: all CNOT-count optima (raw_n<n>.txt); depth: all minimum-depth circuits (rawdepth_n<n>.txt)")
    args = ap.parse_args(argv)
    if args.kind == "depth":
        results = {}
        for n in args.sizes:
            raw = CIRCUITS_DIR / f"rawdepth_n{n}.txt"
            if not raw.exists():
                print(f"n={n}: no {raw.name}, skipped")
                continue
            res = analyse_depth(n, raw)
            results[n] = res
            (CIRCUITS_DIR / f"depth_n{n}").mkdir(parents=True, exist_ok=True)
            (CIRCUITS_DIR / f"depth_n{n}" / "solutions.json").write_text(json.dumps(res, indent=0))
            print(f"n={n}: depth {res[0]['depth']}, {sum(r['members'] for r in res)} irredundant circuits, "
                  f"{len(res)} mirror classes, CNOTs {min(r['cnots'] for r in res)}-{max(r['cnots'] for r in res)}")
        write_depth_index(results)
        if not args.no_draw:
            jobs = [(r, CIRCUITS_DIR / f"depth_n{n}" / f"depth_n{n}_{r['id']:04d}.png") for n, res in results.items() for r in res]
            for n in DEPTH_ONLY:
                if n not in results and n in args.sizes:
                    (CIRCUITS_DIR / f"depth_n{n}").mkdir(parents=True, exist_ok=True)
                    jobs.append((depth_only_record(n), CIRCUITS_DIR / f"depth_n{n}" / f"depth_n{n}_example.png"))
            with Pool(args.workers) as pool:
                for _ in pool.imap_unordered(draw, jobs, chunksize=4):
                    pass
            print(f"drew {len(jobs)} circuits under {CIRCUITS_DIR}")
        return
    results = {}
    for n in args.sizes:
        res = analyse(n, CIRCUITS_DIR / f"raw_n{n}.txt")
        results[n] = res
        (CIRCUITS_DIR / f"n{n}").mkdir(parents=True, exist_ok=True)
        (CIRCUITS_DIR / f"n{n}" / "solutions.json").write_text(json.dumps(res, indent=0))
        print(f"n={n}: {sum(r['members'] for r in res)} schedules, {len(res)} mirror classes, "
              f"depth {min(r['depth'] for r in res)}-{max(r['depth'] for r in res)}, all valid")
    write_index(results)
    if not args.no_draw:
        jobs = [(r, CIRCUITS_DIR / f"n{n}" / f"n{n}_{r['id']:04d}.png") for n, res in results.items() for r in res]
        with Pool(args.workers) as pool:
            for k, _ in enumerate(pool.imap_unordered(draw, jobs, chunksize=8), 1):
                if k % 250 == 0:
                    print(f"  drew {k}/{len(jobs)}", flush=True)
        print(f"drew {len(jobs)} circuits under {CIRCUITS_DIR}")


if __name__ == "__main__":
    main()
