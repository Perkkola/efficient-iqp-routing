"""The methods side by side in two-qubit depth, error-weighted depth and estimated fidelity.

The paper's boundary D*(p) multiplies a two-qubit gate error p by a depth that
counts every native gate, single-qubit layers included.  The benchmark now
records every compiled circuit in a second convention as well
(`benchmark.compile.gate_metrics`), after merging neighbouring single-qubit
gates:

  two-qubit depth   layers of two-qubit gates
  weighted depth    longest chain of gates, a two-qubit gate counting 1, a
                    physical single-qubit gate e1/e2 and Rz nothing
  fidelity          product of the gate fidelities,
                        F = (1 - e2)^N2 (1 - e1)^N1
                    with N2 two-qubit gates and N1 physical single-qubit gates

e2 is the paper's two-qubit error of each device and e1 the published
single-qubit error of the device the model follows
(`benchmark.topologies.SINGLE_QUBIT_ERROR`).  Only gate errors enter: idle
time is not charged, and state preparation and measurement, which are the same
for every method, are left out.  The fidelity is an estimate of how the methods
compare, not a prediction of a measured value: errors are taken as independent
and equal across the chip.

This script prints the table from the stored benchmark results (n=32 for the
dense, sparse and local patterns, n=90 for RHG) and stores its rows.

    uv run python -m experiments.fidelity_compare
    uv run python -m experiments.fidelity_compare --topologies SC_1 SC_3 --markdown
"""
from __future__ import annotations

import argparse
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

from benchmark.plot import METHODS, PANELS, method_records
from benchmark.run_benchmark import RESULTS_DIR
from benchmark.simulability import critical_depth
from benchmark.topologies import SINGLE_QUBIT_ERROR, TWO_QUBIT_ERROR

RESULTS = Path(__file__).parent / "results" / "fidelity_compare.json"
ROWS = ("all-to-all",) + METHODS
FIELDS = ("depth", "depth_w", "depth_2q", "two_qubit_m", "single")


def expected_errors(two_qubit: float, single: float, topology: str) -> float:
    """-ln F for the product of gate fidelities."""
    return -(two_qubit * math.log1p(-TWO_QUBIT_ERROR[topology]) + single * math.log1p(-SINGLE_QUBIT_ERROR[topology]))


def aggregate(results_dir: Path = RESULTS_DIR) -> list[dict]:
    """One row per (pattern, n, device, method): instance means in both conventions.
    The all-to-all row is the fully connected baseline stored with the pytket records."""
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for method in METHODS:
        for r in method_records(method, results_dir, quiet=True)["phase"]:
            if not r["topology"].startswith("SC") or r.get("depth_w_h") is None:     # the routed devices only
                continue
            groups[(r["pattern"], r["n"], r["topology"], method)].append({f: r[f"{f}_h"] for f in FIELDS})
            if method == "pytket":
                groups[(r["pattern"], r["n"], r["topology"], "all-to-all")].append({f: r[f"{f}_fc"] for f in FIELDS})
    rows = []
    for (pattern, n, top, method), rs in sorted(groups.items()):
        mean = {f: float(np.mean([r[f] for r in rs])) for f in FIELDS}
        lam = [expected_errors(r["two_qubit_m"], r["single"], top) for r in rs]
        rows.append({"pattern": pattern, "n": n, "topology": top, "method": method, "instances": len(rs), **mean,
                     "errors": float(np.mean(lam)), "critical_depth": float(critical_depth(TWO_QUBIT_ERROR[top]))})
    return rows


def fidelity(lam: float) -> str:
    """exp(-lam), readable over many orders of magnitude."""
    f = math.exp(-lam)
    return f"{f:.2f}" if f >= 0.095 else f"{f:.3f}" if f >= 0.0095 else f"{f:.0e}"


def report(rows: list[dict], topologies: list[str], markdown: bool) -> None:
    by = {(r["pattern"], r["n"], r["topology"], r["method"]): r for r in rows}
    head = ["method", "depth (paper)", "weighted depth", "2q depth", "2q gates", "1q gates", "gate errors", "F"]
    for pattern, n in PANELS:
        for top in topologies:
            present = [m for m in ROWS if (pattern, n, top, m) in by]
            if not present:
                continue
            print(f"\n{pattern} n={n} on {top}  (e2 = {TWO_QUBIT_ERROR[top]:.3g}, e1 = {SINGLE_QUBIT_ERROR[top]:.2g}, "
                  f"paper's D* = {by[(pattern, n, top, present[0])]['critical_depth']:.0f})")
            lines = []
            for m in present:
                r = by[(pattern, n, top, m)]
                lines.append([m, f"{r['depth']:.0f}", f"{r['depth_w']:.1f}", f"{r['depth_2q']:.0f}", f"{r['two_qubit_m']:.0f}",
                              f"{r['single']:.0f}", f"{r['errors']:.1f}", fidelity(r["errors"])])
            if markdown:
                print("| " + " | ".join(head) + " |")
                print("|" + "---|" * len(head))
                for l in lines:
                    print("| " + " | ".join(l) + " |")
            else:
                widths = [max(len(head[i]), *(len(l[i]) for l in lines)) for i in range(len(head))]
                print("  " + "  ".join(h.rjust(w) if i else h.ljust(w) for i, (h, w) in enumerate(zip(head, widths))))
                for l in lines:
                    print("  " + "  ".join(c.rjust(w) if i else c.ljust(w) for i, (c, w) in enumerate(zip(l, widths))))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--topologies", nargs="*", default=["SC_1", "SC_2", "SC_3", "SC_4", "SC_5"])
    ap.add_argument("--markdown", action="store_true")
    ap.add_argument("--results-dir", type=Path, default=RESULTS_DIR)
    ap.add_argument("--out", type=Path, default=RESULTS)
    args = ap.parse_args()
    rows = aggregate(args.results_dir)
    report(rows, args.topologies, args.markdown)
    args.out.write_text(json.dumps({"single_qubit_error": SINGLE_QUBIT_ERROR, "two_qubit_error": TWO_QUBIT_ERROR, "rows": rows}, indent=1))


if __name__ == "__main__":
    main()
