"""Approximate IQP circuits by dropping weak ZZ terms: what does it save on a line?

A term ZZ(θ) only matters modulo π (ZZ(π) is a pair of local Z gates), so every
angle is first reduced to a residual r in (−π/2, π/2].  "Dropping" a term means
replacing θ by the nearest multiple of π, i.e. discarding r.  Two ways of
choosing the dropped set are compared on the dense pattern, both compiled with
the pair network (`swapnet.triangle_network`):

  threshold   drop the fraction f of terms with the smallest |r|, then relabel
              and cut the network as for any sparse pattern;
  round cut   choose the labelling so that the pairs meeting in the last k
              rounds of the network are as weak as possible (simulated
              annealing on Σ r² over those pairs), and drop exactly those
              pairs, so the network ends k rounds early.

For n ≤ 16 the exact output distributions are compared (state infidelity and
total variation distance); for every size the proxy Σ r²/4 is reported, the
infidelity expected when the dropped terms act on a generic state.  The net
effect on a noisy device is estimated as

    F_dropped / F_full  ≈  exp(ε · CNOTs saved) · (1 − infidelity),

with ε the two-qubit error rate of the device.

    uv run python -m experiments.term_dropping                 # full run (~10 min)
    uv run python -m experiments.term_dropping --sizes 8 12    # quick look
"""
from __future__ import annotations

import argparse
import json
import time
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np

from benchmark.topologies import TWO_QUBIT_ERROR
from swapnet.triangle_network import PairNetwork, annealed_pair_network, cx_layers, ghost_arrangement, pair_network

Pair = tuple[int, int]
RESULTS = Path(__file__).parent / "results" / "term_dropping.json"
EXACT_LIMIT = 16
EPS = {"SC_1": TWO_QUBIT_ERROR["SC_1"], "SC_3": TWO_QUBIT_ERROR["SC_3"]}


# ----------------------------------------------------------------- angles ----
def draw_angles(n: int, dist: str, rng: np.random.Generator) -> dict[Pair, float]:
    pairs = list(combinations(range(n), 2))
    if dist == "uniform":                       # the benchmark's choice
        vals = rng.uniform(0, 2 * np.pi, size=len(pairs))
    elif dist == "gauss":                       # many weak terms: θ ~ N(0, 0.4²)
        vals = rng.normal(0, 0.4, size=len(pairs))
    else:
        raise ValueError(dist)
    return dict(zip(pairs, map(float, vals)))


def residual(theta: float) -> float:
    """θ minus the nearest multiple of π, in (−π/2, π/2]."""
    return theta - np.pi * np.round(theta / np.pi)


# ------------------------------------------------------- exact comparison ----
def exact_error(n: int, angles: dict[Pair, float], dropped: list[Pair]) -> tuple[float, float]:
    """(state infidelity, total variation distance of the output distributions)."""
    z = np.arange(1 << n)
    s = 1 - 2 * ((z[:, None] >> np.arange(n)) & 1).astype(np.int8)          # ±1 per qubit
    phi = np.zeros(1 << n)
    for (a, b), th in angles.items():
        phi -= 0.5 * th * (s[:, a] * s[:, b])
    dphi = np.zeros(1 << n)
    for a, b in dropped:
        dphi += 0.5 * residual(angles[(a, b)]) * (s[:, a] * s[:, b])     # removes the residual
    infid = 1.0 - abs(np.exp(1j * dphi).mean()) ** 2

    def dist(ph: np.ndarray) -> np.ndarray:
        a = np.exp(1j * ph)
        for j in range(n):
            a = a.reshape(-1, 2, 1 << j)
            a = np.stack([a[:, 0] + a[:, 1], a[:, 0] - a[:, 1]], axis=1)
        p = np.abs(a.reshape(-1)) ** 2
        return p / p.sum()

    tvd = 0.5 * float(np.abs(dist(phi) - dist(phi + dphi)).sum())
    return float(infid), tvd


# ------------------------------------------------------------ the network ----
def meeting_rounds(n: int, network: type[PairNetwork] = PairNetwork) -> np.ndarray:
    """R[i, j]: step of the dense pair network at which the qubits at line
    positions i and j (ghost excluded) get their pair; 0 is the bootstrap,
    r ≥ 1 the r-th round.  Depends only on the positions (and on the network
    class, which fixes the order of the two CNOT layers of a round)."""
    pairs = list(combinations(range(n), 2))
    net = network(pairs, {p: 1.0 for p in pairs}, n, ghost_arrangement(list(range(n))))
    R = np.full((n, n), -1, dtype=int)

    def record(step: int, seen: set[int]) -> None:
        for m in net.done - seen:
            a, b = [q for q in range(n) if m >> q & 1]
            R[a, b] = R[b, a] = step
        seen |= net.done

    seen: set[int] = set()
    net.bootstrap()
    record(0, seen)
    r = 0
    while len(net.done) < len(net.need):
        net.run_round(r)
        r += 1
        record(r, seen)
    np.fill_diagonal(R, 0)
    assert (R >= 0).all()
    return R


def anneal_weak_tail(W: np.ndarray, late: np.ndarray, rng: np.random.Generator, iters: int) -> tuple[list[int], float]:
    """Labelling (position -> logical qubit) minimising the total weight of the
    pairs on `late` position pairs:  ½ Σ_ij late[i, j] · W[lab_i, lab_j]."""
    n = len(W)

    def cost(lab: np.ndarray) -> float:
        return 0.5 * float((late * W[np.ix_(lab, lab)]).sum())

    lab = rng.permutation(n)
    c = cost(lab)
    best, bc = lab.copy(), c
    t0, t1 = max(c, 1e-9) / 5, 1e-4
    for it in range(iters):
        T = t0 * (t1 / t0) ** (it / iters)
        i, j = rng.integers(n, size=2)
        if i == j:
            continue
        lab[i], lab[j] = lab[j], lab[i]
        cc = cost(lab)
        if cc <= c or rng.random() < np.exp((c - cc) / T):
            c = cc
            if c < bc:
                best, bc = lab.copy(), c
        else:
            lab[i], lab[j] = lab[j], lab[i]
    return [int(q) for q in best], bc


def compile_kept(n: int, angles: dict[Pair, float], dropped: set[Pair], labelling: list[int] | None,
                 seed: int, iters: int) -> dict:
    kept = [p for p in angles if p not in dropped]
    if labelling is None:
        ops, _, net = annealed_pair_network(kept, n, angles, seed, iters)
    else:
        ops, _, net = pair_network(kept, angles, n, labelling)
    return {"cx": sum(op[0] == "cx" for op in ops), "layers": cx_layers(ops), "rounds": net.rounds_used}


# ------------------------------------------------------------- experiment ----
def run_instance(n: int, dist: str, seed: int, fractions: list[float], cuts: list[int], iters: int) -> list[dict]:
    rng = np.random.default_rng(1000 * n + seed)
    angles = draw_angles(n, dist, rng)
    pairs = list(angles)
    res = {p: residual(angles[p]) for p in pairs}
    full = compile_kept(n, angles, set(), list(range(n)), seed, iters)
    out = []

    def record(strategy: str, param: float, dropped: set[Pair], cost: dict) -> None:
        proxy = sum(res[p] ** 2 for p in dropped) / 4
        rec = {"n": n, "dist": dist, "seed": seed, "strategy": strategy, "param": param,
               "terms": len(pairs), "dropped": len(dropped), "proxy": proxy,
               "max_abs_r": max((abs(res[p]) for p in dropped), default=0.0),
               "cx_full": full["cx"], "layers_full": full["layers"], **cost}
        if n <= EXACT_LIMIT:
            rec["infidelity"], rec["tvd"] = exact_error(n, angles, sorted(dropped))
        out.append(rec)

    record("none", 0.0, set(), full)
    order = sorted(pairs, key=lambda p: abs(res[p]))
    for f in fractions:
        dropped = set(order[:round(f * len(pairs))])
        record("threshold", f, dropped, compile_kept(n, angles, dropped, None, seed, iters))
    R = meeting_rounds(n)
    W = np.zeros((n, n))
    for (a, b), r in res.items():
        W[a, b] = W[b, a] = r * r
    for k in cuts:
        if k >= R.max():
            continue
        late = (R > R.max() - k).astype(float)
        lab, _ = anneal_weak_tail(W, late, rng, iters)
        where = {q: i for i, q in enumerate(lab)}
        dropped = {p for p in pairs if late[where[p[0]], where[p[1]]]}
        record("round_cut", k, dropped, compile_kept(n, angles, dropped, lab, seed, iters))
    return out


def summarise(records: list[dict]) -> None:
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for r in records:
        groups[(r["dist"], r["n"], r["strategy"], r["param"])].append(r)
    mean = lambda rs, k: float(np.mean([r[k] for r in rs]))
    for dist in sorted({k[0] for k in groups}):
        for n in sorted({k[1] for k in groups if k[0] == dist}):
            base = groups[(dist, n, "none", 0.0)]
            exact = "infidelity" in base[0]
            print(f"\n{dist} angles, n = {n}: full pair network {mean(base, 'cx'):.0f} CNOTs, "
                  f"{mean(base, 'layers'):.0f} CNOT layers ({len(base)} instances)")
            head = (f"  {'strategy':<10} {'param':>6} {'dropped':>8} {'CNOTs':>7} {'saved':>6} {'layers':>7} {'saved':>6} "
                    f"{'Σr²/4':>7}")
            head += f" {'infid.':>7} {'TVD':>6}" if exact else ""
            head += "".join(f" {'net ' + d:>9}" for d in EPS)
            print(head)
            for (d, m, strat, param), rs in sorted(groups.items(), key=lambda kv: (kv[0][2] != "threshold", kv[0][3])):
                if (d, m) != (dist, n) or strat == "none":
                    continue
                cx, lay = mean(rs, "cx"), mean(rs, "layers")
                cx0, lay0 = mean(rs, "cx_full"), mean(rs, "layers_full")
                err = mean(rs, "infidelity") if exact else mean(rs, "proxy")
                line = (f"  {strat:<10} {param:>6g} {mean(rs, 'dropped'):>8.1f} {cx:>7.0f} {100 * (1 - cx / cx0):>5.1f}% "
                        f"{lay:>7.1f} {100 * (1 - lay / lay0):>5.1f}% {mean(rs, 'proxy'):>7.3f}")
                line += f" {mean(rs, 'infidelity'):>7.3f} {mean(rs, 'tvd'):>6.3f}" if exact else ""
                for eps in EPS.values():
                    ratio = float(np.mean([np.exp(eps * (r["cx_full"] - r["cx"])) *
                                           (1 - min(r.get("infidelity", r["proxy"]), 1.0)) for r in rs]))
                    line += f" {ratio:>9.2f}"
                print(line)
    print("\nparam: fraction of terms dropped (threshold) or rounds removed (round_cut).")
    print("net <device>: estimated fidelity with dropping divided by fidelity without, at that device's")
    print("two-qubit error rate (" + ", ".join(f"{d} {e:g}" for d, e in EPS.items()) + "); above 1 means dropping helps.")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--sizes", nargs="*", type=int, default=[8, 12, 16, 32])
    ap.add_argument("--dists", nargs="*", default=["uniform", "gauss"])
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--fractions", nargs="*", type=float, default=[0.05, 0.1, 0.2, 0.3, 0.5])
    ap.add_argument("--cuts", nargs="*", type=int, default=[1, 2, 3, 4, 6, 8])
    ap.add_argument("--iters", type=int, default=30000, help="annealing iterations per labelling")
    ap.add_argument("--out", type=Path, default=RESULTS)
    args = ap.parse_args()
    records, t0 = [], time.time()
    for dist in args.dists:
        for n in args.sizes:
            for seed in range(args.seeds):
                records += run_instance(n, dist, seed, args.fractions, args.cuts, args.iters)
            print(f"done {dist} n={n} ({time.time() - t0:.0f} s)", flush=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(records, indent=1))
    summarise(records)


if __name__ == "__main__":
    main()
