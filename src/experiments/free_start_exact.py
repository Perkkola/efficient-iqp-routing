"""Exact minimum CNOT depth of the dense pair cover when the start is free.

In an IQP circuit the diagonal layer acts on |+>^n, and a CNOT whose target is
still in |+> is the identity.  The wires may therefore start with any
invertible labelling at no cost (see `experiments.free_start`), and the depth
question becomes: over all initial labellings, what is the smallest number of
nearest-neighbour CNOT layers after which every pair x_a⊕x_b has been on some
wire?

Here the initial labellings are the *tree* labellings: every wire starts with a
pair x_a⊕x_b or a single x_a (a pair with the "ghost" 0), n linearly independent
ones, i.e. the n edges of a spanning tree on the n qubits and the ghost, put on
the wires in some order.  They are generated up to renaming the qubits and
mirroring the line, and `results/exact/free_layers.c` (the two-stage layer
search of `layers.c` with an arbitrary start) finds the minimum depth from each.

For n ≤ 5 the search can also run over *every* invertible labelling (`--shape
all`: 20 160 for n=4, 9 999 360 for n=5), which shows that nothing outside the
tree labellings is better there.

    uv run python -m experiments.free_start_exact --sizes 4 5 6          # tree labellings (~1.5 min)
    uv run python -m experiments.free_start_exact --sizes 4 5 --shape all --max-depth 4   # all labellings (~1 min)
    uv run python -m experiments.free_start_exact --sizes 7 --shape collector --time-limit 900   # depth 2n-5 = 9 from the collector labellings (~35 min)
    uv run python -m experiments.free_start_exact --sizes 7 --shape collector --time-limit 3600  # again, only the starts left undecided
    uv run python -m experiments.free_start_exact --draw                 # one minimum-depth circuit for n = 4, 5, 6
"""
from __future__ import annotations

import argparse
import json
import subprocess
import time
from multiprocessing import Pool
from pathlib import Path

EXACT_DIR = Path(__file__).resolve().parents[1] / "benchmark" / "results" / "exact"
BINARY = EXACT_DIR / "free_layers"
RESULTS = Path(__file__).parent / "results" / "free_start_exact.json"
GHOST = -1
Edge = tuple[int, int]


def binary() -> Path:
    src = EXACT_DIR / "free_layers.c"
    if not BINARY.exists() or BINARY.stat().st_mtime < src.stat().st_mtime:
        subprocess.run(["cc", "-O3", "-o", str(BINARY), str(src)], check=True)
    return BINARY


# --------------------------------------------------------------------------- initial labellings


def relabel(seq: tuple[Edge, ...]) -> tuple[Edge, ...]:
    """Smallest renaming of the qubits by order of first appearance along the line
    (an edge that introduces two new qubits can name them either way)."""
    best = None

    def rec(i: int, names: dict[int, int], out: list[Edge]) -> None:
        nonlocal best
        if i == len(seq):
            t = tuple(out)
            if best is None or t < best:
                best = t
            return
        a, b = seq[i]
        new = [v for v in (a, b) if v != GHOST and v not in names]
        orders = [new, new[::-1]] if len(new) == 2 else [new]
        for order in orders:
            nm = dict(names)
            for v in order:
                nm[v] = len(nm)
            e = tuple(sorted(GHOST if v == GHOST else nm[v] for v in (a, b)))
            rec(i + 1, nm, out + [e])

    rec(0, {}, [])
    return best


def canonical(seq: tuple[Edge, ...]) -> tuple[Edge, ...]:
    return min(relabel(seq), relabel(seq[::-1]))


def tree_starts(n: int, shape: str = "tree") -> list[tuple[Edge, ...]]:
    """Spanning trees on {ghost, 0..n-1} with their n edges in a line order, up to
    renaming and mirroring.  shape 'path' keeps the trees that are paths whose
    edges lie on the wires in path order (the pair-network labellings), 'walk'
    those in which neighbouring wires always share a qubit or the ghost."""
    out: set[tuple[Edge, ...]] = set()

    def rec(edges: list[Edge], m: int, comp: dict[int, int]) -> None:
        left = n - len(edges)
        if left == 0:
            if m == n:
                out.add(canonical(tuple(edges)))
            return
        if n - m > 2 * left:
            return
        verts = [GHOST] + list(range(m))
        options: list[tuple[int, int, int]] = []
        for i, u in enumerate(verts):
            for v in verts[i + 1:]:
                if comp[u] != comp[v]:
                    options.append((u, v, m))
        if m < n:
            options += [(u, m, m + 1) for u in verts]
        if m + 1 < n:
            options.append((m, m + 1, m + 2))
        for u, v, m2 in options:
            if shape in ("walk", "path") and edges and not set(edges[-1]) & {u, v}:
                continue
            c2 = dict(comp)
            for x in (u, v):
                c2.setdefault(x, x + 1000)
            a, b = c2[u], c2[v]
            for x in c2:
                if c2[x] == b:
                    c2[x] = a
            rec(edges + [(u, v)], m2, c2)

    rec([], 0, {GHOST: GHOST})
    res = sorted(out)
    if shape == "path":
        def is_path(seq):
            deg: dict[int, int] = {}
            for a, b in seq:
                deg[a] = deg.get(a, 0) + 1
                deg[b] = deg.get(b, 0) + 1
            return max(deg.values()) <= 2 and all(set(seq[i]) & set(seq[i + 1]) for i in range(len(seq) - 1))
        res = [s for s in res if is_path(s)]
    return res


def collector_starts(n: int) -> list[tuple[Edge, ...]]:
    """The labellings of the collector structure that every optimal circuit for n ≤ 6 has:
    wire 0 = (ghost, a), wire 1 = the fixed pair (a, b), wire 2 = (b, y1), and wires 3..n-1 a
    spanning tree on the remaining qubits y1..y_{n-2} in any order (up to renaming y2, y3, ...)."""
    from itertools import combinations, permutations

    a, b, ys = 0, 1, list(range(2, n))
    base = [(GHOST, a), (a, b), (b, ys[0])]
    out: dict[tuple[Edge, ...], None] = {}
    for combo in combinations(list(combinations(ys, 2)), n - 3):
        comp = {v: v for v in ys}
        acyclic = True
        for u, v in combo:
            if comp[u] == comp[v]:
                acyclic = False
                break
            cu, cv = comp[u], comp[v]
            comp = {x: (cu if c == cv else c) for x, c in comp.items()}
        if not acyclic:
            continue
        for order in permutations(combo):
            names, fresh, seq = {ys[0]: ys[0]}, iter(ys[1:]), []
            for u, v in order:
                for x in (u, v):
                    if x not in names:
                        names[x] = next(fresh)
                seq.append(tuple(sorted((names[u], names[v]))))
            out[tuple(base + seq)] = None
    return list(out)


def run_one(job) -> tuple[tuple[Edge, ...], str]:
    n, depth, limit, start = job
    text = " ".join(map(str, masks(start))) + "\n"
    try:
        out = subprocess.run([str(BINARY), str(n), str(depth), "from", str(depth)], input=text, capture_output=True,
                             text=True, timeout=limit).stdout.strip()
    except subprocess.TimeoutExpired:
        out = "TIMEOUT"
    return start, out


def collector_search(n: int, depth: int, limit: float, pool: Pool, previous: dict | None = None) -> dict:
    """Is there a circuit of exactly `depth` layers from a collector labelling?  Each start
    gets `limit` seconds; a start that times out is neither confirmed nor excluded.  With
    `previous` (an earlier result) only its undecided starts are run again."""
    starts = collector_starts(n)
    todo = [tuple(tuple(e) for e in u) for u in previous["undecided"]] if previous else starts
    found = list(previous["found"]) if previous else []
    excluded = previous["excluded"] if previous else 0
    undecided = []
    for start, out in pool.imap_unordered(run_one, [(n, depth, limit, s) for s in todo]):
        if out.startswith("FOUND"):
            found.append({"start": [list(e) for e in start], "masks": masks(start), "circuit": out.split(" ", 2)[2].strip()})
        elif out.startswith("NONE"):
            excluded += 1
        else:
            undecided.append([list(e) for e in start])
    return {"n": n, "shape": "collector", "depth": depth, "starts": len(starts), "time_limit": limit,
            "with_circuit": len(found), "excluded": excluded, "timed_out": len(undecided), "found": found,
            "undecided": sorted(undecided)}


def masks(seq: tuple[Edge, ...]) -> list[int]:
    return [sum(1 << v for v in e if v != GHOST) for e in seq]


def label(seq: tuple[Edge, ...]) -> str:
    return " ".join("".join(str(v) for v in e if v != GHOST) or "0" for e in seq)


# --------------------------------------------------------------------------- search


def run_chunk(job) -> list[tuple[tuple[Edge, ...], str]]:
    n, depth, start_depth, chunk = job
    text = "".join(" ".join(map(str, masks(s))) + "\n" for s in chunk)
    out = subprocess.run([str(BINARY), str(n), str(depth), "from", str(start_depth)], input=text,
                         capture_output=True, text=True, check=True).stdout.splitlines()
    assert len(out) == len(chunk), (len(out), len(chunk))
    return list(zip(chunk, out))


def minimum_depth(n: int, starts: list[tuple[Edge, ...]], pool: Pool, max_depth: int, chunk: int = 8,
                  log=print) -> tuple[int | None, list[tuple[tuple[Edge, ...], str]]]:
    """Smallest d ≤ max_depth for which some start has a depth-d circuit, with all such starts."""
    pairs = n * (n - 1) // 2
    for d in range(0, max_depth + 1):
        t0 = time.time()
        live = [s for s in starts if pairs - sum(1 for e in s if GHOST not in e) <= d * (n // 2)]
        if not live:
            continue
        jobs = [(n, d, d, live[i:i + chunk]) for i in range(0, len(live), chunk)]
        found = []
        for res in pool.imap_unordered(run_chunk, jobs):
            found += [(s, line) for s, line in res if line.startswith("FOUND")]
        log(f"  n={n} depth {d}: {len(live)} starts tried, {len(found)} with a circuit ({time.time() - t0:.0f} s)")
        if found:
            return d, sorted(found)
    return None, []


def all_labellings(n: int, max_depth: int, workers: int) -> dict[str, int]:
    """Minimum depth (up to `max_depth`) from every ordered basis of F_2^n, streamed to
    `workers` copies of the search.  Returns how many labellings have which minimum."""
    import threading

    def span_add(span: int, v: int) -> int:        # span as a bit set over the 2^n vectors
        out, i = span, 0
        while span >> i:
            if span >> i & 1:
                out |= 1 << (i ^ v)
            i += 1
        return out

    def bases(rows: tuple[int, ...], span: int):
        if len(rows) == n:
            yield rows
            return
        for v in range(1, 1 << n):
            if not span >> v & 1:
                yield from bases(rows + (v,), span_add(span, v))

    procs = [subprocess.Popen([str(BINARY), str(n), str(max_depth)], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                              text=True, bufsize=1 << 22) for _ in range(workers)]
    counts: list[dict[str, int]] = [{} for _ in procs]

    def reader(k: int) -> None:
        for line in procs[k].stdout:
            key = f"depth {line.split()[1]}" if line.startswith("FOUND") else f"none up to {max_depth}"
            counts[k][key] = counts[k].get(key, 0) + 1

    threads = [threading.Thread(target=reader, args=(k,)) for k in range(workers)]
    for t in threads:
        t.start()
    for i, b in enumerate(bases((), 1)):
        procs[i % workers].stdin.write(" ".join(map(str, b)) + "\n")
    for pr in procs:
        pr.stdin.close()
    for t in threads:
        t.join()
    total: dict[str, int] = {}
    for c in counts:
        for key, v in c.items():
            total[key] = total.get(key, 0) + v
    return dict(sorted(total.items()))


# One minimum-depth circuit per size, all of the same form: wire 1 keeps the pair 01, wire 2
# is the collector, and the gates alternate between (1>2, 4>3) and (3>2, 5>4).  The circuit
# for n contains the one for n-1 as its first layers on the first n-1 wires.
EXAMPLES = {
    4: ([1, 3, 6, 12], "1>2 | 3>2 | 1>2"),
    5: ([1, 3, 6, 12, 20], "1>2 | 3>2 | 1>2 4>3 | 3>2 | 1>2"),
    6: ([1, 3, 6, 12, 20, 40], "1>2 4>5 | 3>2 | 1>2 4>3 | 3>2 5>4 | 1>2 4>3 | 3>2 5>4 | 1>2 4>3"),
}


def draw_example(n: int, out: Path) -> None:
    """Draw `EXAMPLES[n]`: grey box = parity a wire starts with, green box = pair realised
    for the first time (Rz here), barrier = end of a CNOT layer."""
    import itertools

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from qiskit import QuantumCircuit, QuantumRegister
    from qiskit.circuit import Gate as QGate

    start, text = EXAMPLES[n]
    layers = [[tuple(map(int, g.split(">"))) for g in L.split()] for L in text.split("|")]
    name = lambda m: "".join(str(q) for q in range(n) if m >> q & 1) or "0"
    pairs = {(1 << a) | (1 << b) for a, b in itertools.combinations(range(n), 2)}
    w, seen = list(start), set()
    qc = QuantumCircuit(*[QuantumRegister(1, f"w{k}") for k in range(n)])
    for k, m in enumerate(w):
        if m in pairs:
            seen.add(m)
        qc.append(QGate(name="zz" if m in pairs else "start", num_qubits=1, params=[], label=name(m)), [k])
    qc.barrier()
    for L in layers:
        old = list(w)
        for c, t in L:
            qc.cx(c, t)
            w[t] = old[t] ^ old[c]
        for c, t in L:
            if w[t] in pairs and w[t] not in seen:
                seen.add(w[t])
                qc.append(QGate(name="zz", num_qubits=1, params=[], label=name(w[t])), [t])
        qc.barrier()
    assert seen == pairs, "the example does not cover every pair"
    style = {"displaycolor": {"zz": ("#1baf7a", "#ffffff"), "start": ("#9aa0a6", "#ffffff")}}
    fig = qc.draw(output="mpl", fold=-1, style=style, plot_barriers=True)
    fig.suptitle(f"n={n}, free start: {len(layers)} CNOT layers (2n-5), {sum(map(len, layers))} CNOTs. First column = the parity each wire "
                 f"is declared to start with; green = pair realised (Rz here); w2 is the collector", fontsize=9)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, bbox_inches="tight", dpi=110)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--sizes", nargs="*", type=int, default=[4, 5, 6])
    ap.add_argument("--shape", choices=["tree", "walk", "path", "all", "collector"], default="tree")
    ap.add_argument("--depth", type=int, default=None, help="--shape collector: the depth to look for (default 2n-5)")
    ap.add_argument("--time-limit", type=float, default=90, help="--shape collector: seconds per starting labelling")
    ap.add_argument("--max-depth", type=int, default=None, help="largest depth tried (default 2n-2, the pair network without bootstrap)")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--out", type=Path, default=RESULTS)
    ap.add_argument("--draw", action="store_true", help="draw one minimum-depth circuit for n = 4, 5, 6 and exit")
    args = ap.parse_args()
    if args.draw:
        for n in EXAMPLES:
            out = RESULTS.parent / f"free_start_min_n{n}.png"
            draw_example(n, out)
            print(f"wrote {out}")
        return
    binary()
    stored = json.loads(args.out.read_text()) if args.out.exists() else {}
    if args.shape == "all":
        for n in args.sizes:
            assert n <= 5, "every labelling is feasible only up to n=5"
            t0 = time.time()
            depth = args.max_depth or 2 * n - 2
            counts = all_labellings(n, depth, min(args.workers, 4))
            print(f"n={n}: all {sum(counts.values())} invertible labellings, minimum depth per labelling: {counts} ({time.time() - t0:.0f} s)")
            stored[f"all {n}"] = {"n": n, "shape": "all", "max_depth": depth, "labellings": sum(counts.values()), "counts": counts}
            args.out.write_text(json.dumps(stored, indent=1))
        return
    if args.shape == "collector":
        with Pool(args.workers) as pool:
            for n in args.sizes:
                t0 = time.time()
                depth = args.depth or 2 * n - 5
                r = collector_search(n, depth, args.time_limit, pool, stored.get(f"collector {n} depth {depth}"))
                print(f"n={n}, depth {r['depth']}: {r['starts']} collector labellings, {r['with_circuit']} with a circuit, "
                      f"{r['excluded']} excluded, {r['timed_out']} undecided after {args.time_limit:.0f} s ({time.time() - t0:.0f} s)")
                for f in r["found"][:5]:
                    print(f"    start [{label(tuple(tuple(e) for e in f['start']))}]   {f['circuit']}")
                stored[f"collector {n} depth {r['depth']}"] = r
                args.out.write_text(json.dumps(stored, indent=1))
        return
    with Pool(args.workers) as pool:
        for n in args.sizes:
            t0 = time.time()
            starts = tree_starts(n, args.shape)
            print(f"n={n}: {len(starts)} {args.shape} starts ({time.time() - t0:.0f} s to generate)", flush=True)
            d, found = minimum_depth(n, starts, pool, args.max_depth or 2 * n - 2)
            if d is None:
                print(f"n={n}: no circuit up to depth {args.max_depth or 2 * n - 2}")
                stored[f"{args.shape} {n}"] = {"n": n, "shape": args.shape, "starts": len(starts), "depth": None,
                                               "excluded_up_to": args.max_depth or 2 * n - 2}
            else:
                print(f"n={n}: minimum depth {d} over {len(starts)} {args.shape} starts, reached from {len(found)} of them "
                      f"({time.time() - t0:.0f} s)")
                for s, line in found[:12]:
                    print(f"    start [{label(s)}]   {line.split(' ', 2)[2] if line.count(' ') >= 2 else ''}")
                stored[f"{args.shape} {n}"] = {"n": n, "shape": args.shape, "starts": len(starts), "depth": d,
                                               "optimal": [{"start": [list(e) for e in s], "masks": masks(s),
                                                            "circuit": line.split(" ", 2)[2].strip() if line.count(" ") >= 2 else ""}
                                                           for s, line in found]}
            args.out.parent.mkdir(parents=True, exist_ok=True)
            args.out.write_text(json.dumps(stored, indent=1))


if __name__ == "__main__":
    main()
