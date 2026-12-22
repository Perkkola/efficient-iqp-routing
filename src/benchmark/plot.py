"""Figures from the stored compilation results, in two depth conventions.

    uv run python -m benchmark.plot                       # every figure, every method, both conventions
    uv run python -m benchmark.plot --methods pair sabre  # only these methods' figures 4 and 5
    uv run python -m benchmark.plot --conventions paper   # only one convention
    uv run python -m benchmark.plot --skip-static         # leave figs 2 and 3 alone

Methods (result sets)
    pytket   the paper's router, results/phase.json and scaling.json
    sabre    Qiskit Sabre, results/*_sabre.json
    swapnet  the line swap networks, results/swapnet*.json
    pair     the pair network without bootstrap, results/triangle.json

Conventions (`benchmark.compile.gate_metrics`)
    paper     depth counts every native gate as a layer; noise p = two-qubit error
    weighted  single-qubit gates merged; a two-qubit gate counts 1, a physical
              single-qubit gate e1/e2, Rz nothing; no charge for idle time

Outputs (in plots/)
    fig3_topologies.png, fig2_fragmentation.png      as in the paper
    fig4_phase_diagrams/<method>_<convention>.png      operating points vs the D*(p, k) boundary (paper Fig. 4)
    fig4_phase_diagrams/<method>_<convention>_rhg127.png   the n=127 RHG point, where the method has it
    fig4_phase_diagrams/all_methods_<convention>.png   the routed depth of all four methods in one diagram
    fig5_efficiency/<method>_<convention>.png          η_H = D_FC/D_H vs n (paper Fig. 5)
    fig6_router_comparison_<convention>.png            routed depth per method and device
    fig6_gate_errors.png                               expected number of gate errors per method and device
and results/table1[_<method>][_weighted].md, Table I next to the paper's values.
"""

from __future__ import annotations

import argparse
import json
import math
from collections import defaultdict
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import matplotlib.ticker
import networkx as nx
import numpy as np

from .compile import ROUTERS
from .interactions import RHG_SIZES, interaction_graph
from .paper_values import RHG_127_SC_3, TABLE_I
from .run_benchmark import RESULTS_DIR, SCALING_SIZES, results_path
from .simulability import DEFAULT_C, DEFAULT_K, OperatingPoint, critical_depth, fit_efficiency, fragmentation_statistics
from .topologies import DEVICE_NAMES, REFERENCE_NAMES, SINGLE_QUBIT_ERROR, TWO_QUBIT_ERROR, get_topology

matplotlib.use("Agg")
PLOTS_DIR = Path(__file__).resolve().parent / "plots"
METHODS = ("pytket", "sabre", "swapnet", "pair")
METHOD_TITLES = {"pytket": "pytket router", "sabre": "Qiskit Sabre router", "swapnet": "line swap network",
                 "pair": "pair network (no bootstrap)"}
CONVENTIONS = {
    "paper": dict(fc="depth_fc", h="depth_h", axis="Circuit depth D (every native gate a layer)",
                  note="paper's convention: every native gate is a layer, noise p = two-qubit error"),
    "weighted": dict(fc="depth_w_fc", h="depth_w_h", axis="Error-weighted depth (two-qubit gate = 1)",
                     note="error-weighted depth (gate errors only): two-qubit gate 1, single-qubit gate e1/e2, Rz 0"),
}

# Categorical colours from one validated palette.  The seven hardware models keep their hue
# and also differ by marker (seven hues cannot all be told apart pairwise); the four methods
# use four hues that pass the colour-vision checks for every pair.
COLORS = {
    "FC_1": "#00b894", "FC_2": "#257de0", "SC_1": "#ec4647", "SC_2": "#ee7fac",
    "SC_3": "#6a4ce2", "SC_4": "#f2a600", "SC_5": "#008a17",
    "FC": "#0b0b0b", "SIM_L": "#52514e", "SIM_R": "#8a8984", "SIM_D": "#2f2e2c",
}
MARKERS = {
    "FC_1": "p", "FC_2": ">", "SC_1": "^", "SC_2": "v", "SC_3": "h", "SC_4": "<", "SC_5": "D",
    "FC": "", "SIM_L": "s", "SIM_R": "o", "SIM_D": "P",
}
METHOD_COLORS = {"pytket": "#257de0", "sabre": "#ee7fac", "swapnet": "#f2a600", "pair": "#008a17"}
METHOD_MARKERS = {"pytket": "o", "sabre": "s", "swapnet": "^", "pair": "*"}
TEXT, MUTED, GRID = "#0b0b0b", "#52514e", "#e6e5e2"
HARD_FILL, SIM_FILL = "#fde4e8", "#dcf3ee"
PATTERN_TITLES = {
    "dense": "Dense (all pairs)", "sparse": "Sparse (random subset, density 0.4)",
    "local": "Local (nearest-neighbor)", "rhg": "RHG lattice",
}
PANELS = [("dense", 32), ("sparse", 32), ("local", 32), ("rhg", 90)]

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "legend.fontsize": 7,
    "axes.edgecolor": MUTED, "axes.labelcolor": TEXT, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150, "savefig.dpi": 200,
})


# --------------------------------------------------------------------------------------
# Data access
# --------------------------------------------------------------------------------------
def load(name: str, results_dir: Path = RESULTS_DIR, router: str = "pytket", quiet: bool = False) -> list[dict]:
    path = results_dir / results_path(name, router=router).name
    if not path.exists():
        if not quiet:
            print(f"  (no {path.name}; run `uv run python -m benchmark.run_benchmark {name} --router {router}` first)")
        return []
    return json.loads(path.read_text())


NETWORK_FILES = {"swapnet": ("swapnet.json", "swapnet_patterns.json", "swapnet_local.json"), "pair": ("triangle.json",)}


def method_records(method: str, results_dir: Path = RESULTS_DIR, quiet: bool = False) -> dict[str, list[dict]]:
    """Records of one method: {"phase": the n = 32 / 90 / 127 points, "scaling": all sizes}.
    The line networks have one file set for all sizes; the fully connected devices are
    routing-free, so their records are taken from the pytket results for every method."""
    if method in ROUTERS:
        return {name: load(name, results_dir, method, quiet) for name in ("phase", "scaling")}
    records = []
    for fname in NETWORK_FILES[method]:
        path = results_dir / fname
        if not path.exists():
            if not quiet:
                print(f"  (no {fname}; run the corresponding script under src/swapnet first)")
            continue
        records += [r for r in json.loads(path.read_text()) if r.get("depth_h") is not None]
    fc = {name: [r for r in load(name, results_dir, "pytket", quiet=True) if r["topology"].startswith("FC_")]
          for name in ("phase", "scaling")}
    return {"phase": [r for r in records if r["n"] in (32, 90, 127)] + fc["phase"], "scaling": records + fc["scaling"]}


def aggregate(records: list[dict], convention: str = "paper") -> dict[tuple[str, int, str], dict]:
    """Mean/std of D_FC, D_H and η over instances, keyed by (pattern, n, topology), in the
    given depth convention.  Records without that convention's fields are left out."""
    kf, kh = CONVENTIONS[convention]["fc"], CONVENTIONS[convention]["h"]
    groups: dict[tuple[str, int, str], list[dict]] = defaultdict(list)
    for r in records:
        if r.get(kf) and r.get(kh):
            groups[(r["pattern"], r["n"], r["topology"])].append(r)
    out = {}
    for key, rs in groups.items():
        fc = np.array([r[kf] for r in rs], float)
        h = np.array([r[kh] for r in rs], float)
        out[key] = dict(
            depth_fc=fc.mean(), depth_fc_std=fc.std(), depth_h=h.mean(), depth_h_std=h.std(),
            eta=(fc / h).mean(), eta_std=(fc / h).std(), count=len(rs),
        )
        if all("two_qubit_m_h" in r for r in rs):          # expected gate errors, -ln of the product of gate fidelities
            e2, e1 = TWO_QUBIT_ERROR.get(key[2]), SINGLE_QUBIT_ERROR.get(key[2])
            if e2 and e1:
                lam = np.array([-(r["two_qubit_m_h"] * math.log1p(-e2) + r["single_h"] * math.log1p(-e1)) for r in rs])
                out[key].update(errors=lam.mean(), errors_std=lam.std())
    return out


def operating_point(stats: dict, topology: str) -> OperatingPoint:
    return OperatingPoint(topology, stats["depth_fc"], stats["depth_h"], TWO_QUBIT_ERROR.get(topology))


def number(v: float) -> str:
    """Values as they are read: integers above 10, one decimal below, two digits below 1."""
    return f"{v:.0f}" if v >= 10 else f"{v:.1f}" if v >= 1 else f"{v:.2g}"


# --------------------------------------------------------------------------------------
# Fig. 3 / Fig. 6: topologies
# --------------------------------------------------------------------------------------
def plot_topologies(out: Path) -> None:
    names = DEVICE_NAMES + REFERENCE_NAMES[1:]
    fig, axes = plt.subplots(2, 5, figsize=(16, 6.5))
    for ax, name in zip(axes.flat, names):
        t = get_topology(name, 20)
        g = t.graph
        pos = t.positions
        if t.fully_connected:
            nx.draw_networkx_edges(g, pos, ax=ax, edge_color=COLORS[name], alpha=0.08, width=0.4)
            nx.draw_networkx_nodes(g, pos, ax=ax, node_size=10, node_color=COLORS[name])
        else:
            nx.draw_networkx_edges(g, pos, ax=ax, edge_color=MUTED, width=1.0)
            nx.draw_networkx_nodes(g, pos, ax=ax, node_size=22, node_color=COLORS[name], edgecolors=TEXT, linewidths=0.4)
        ax.set_title(f"{name}: {t.description}\n({t.num_qubits} qubits, {g.number_of_edges()} couplers)", fontsize=8)
        ax.set_aspect("equal")
        ax.axis("off")
    axes.flat[-1].axis("off")
    fig.suptitle("Connectivity graphs (paper Fig. 3 and Fig. 6; reference graphs drawn for n=20)", fontsize=11)
    fig.tight_layout()
    fig.savefig(out / "fig3_topologies.png")
    plt.close(fig)


# --------------------------------------------------------------------------------------
# Fig. 2: percolation / fragmentation of the interaction graphs
# --------------------------------------------------------------------------------------
def plot_fragmentation(out: Path, trials: int = 100) -> None:
    cases = [("dense", 32), ("sparse", 32), ("local", 32), ("rhg", 90)]
    r_values = np.linspace(0.0, 0.6, 25)
    fig, axes = plt.subplots(2, 4, figsize=(15, 6))
    for col, (pattern, n) in enumerate(cases):
        g = interaction_graph(pattern, n, seed=0)
        stats = fragmentation_statistics(g, r_values, trials=trials, seed=0)
        ax = axes[0, col]
        ax.fill_between(stats.r, 0, stats.threshold, color=SIM_FILL, label="Efficiently simulatable")
        ax.plot(stats.r, stats.largest_mean, color=COLORS["SC_3"], lw=2, label="Largest component")
        ax.fill_between(stats.r, stats.largest_mean - stats.largest_std, stats.largest_mean + stats.largest_std,
                        color=COLORS["SC_3"], alpha=0.15, lw=0)
        ax.axhline(stats.threshold, color=TEXT, ls="--", lw=1, label=f"log$_2$ n = {stats.threshold:.1f}")
        ax.set_ylim(0, n * 1.05)
        ax.set_ylabel("Largest component size")
        ax.set_title(f"{PATTERN_TITLES[pattern]}\nn={n}, {g.number_of_edges()} interactions", fontsize=9)
        ax.grid(color=GRID, lw=0.6)
        ax.legend(loc="upper right", frameon=False)
        ax = axes[1, col]
        ax.plot(stats.r, stats.components_mean, color=COLORS["SC_1"], lw=2, label="Fragmentation")
        ax.fill_between(stats.r, stats.components_mean - stats.components_std, stats.components_mean + stats.components_std,
                        color=COLORS["SC_1"], alpha=0.15, lw=0)
        ax.set_xlabel("Effective vertex-removal probability r")
        ax.set_ylabel("Number of components")
        ax.grid(color=GRID, lw=0.6)
        ax.legend(loc="upper left", frameon=False)
    fig.suptitle(f"Percolation-based fragmentation of k=2 interaction graphs ({trials} trials; paper Fig. 2)", fontsize=11)
    fig.tight_layout()
    fig.savefig(out / "fig2_fragmentation.png")
    plt.close(fig)


# --------------------------------------------------------------------------------------
# Fig. 4: phase diagrams
# --------------------------------------------------------------------------------------
Y_RANGE = (1.0, 2.0e4)          # logarithmic, so that a depth of 3 and one of 3000 are both readable
P_RANGE = (2.0e-4, 1.0e-1)


def draw_boundary(ax, k: int = DEFAULT_K, c: float = DEFAULT_C) -> None:
    p_grid = np.logspace(math.log10(P_RANGE[0]), math.log10(P_RANGE[1]), 300)
    boundary = critical_depth(p_grid, k, c)
    ax.fill_between(p_grid, boundary, Y_RANGE[1] * 10, color=SIM_FILL, lw=0, label="Simulatable (noise-dominated)")
    ax.fill_between(p_grid, Y_RANGE[0] / 10, boundary, color=HARD_FILL, lw=0, label="Potentially hard")
    ax.plot(p_grid, boundary, color=TEXT, lw=1.5, label=r"$D^*(p,k) = c\,\ln(k/p)/p$")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*P_RANGE)
    ax.set_ylim(*Y_RANGE)
    ax.set_xlabel("Two-qubit gate error p")


def clipped(depth: float) -> float:
    """A depth below the axis is drawn on its lower edge (its value is in the legend)."""
    return max(depth, Y_RANGE[0] * 1.08)


def draw_phase_panel(ax, agg: dict, pattern: str, n: int, convention: str = "paper",
                     k: int = DEFAULT_K, c: float = DEFAULT_C) -> list[OperatingPoint]:
    draw_boundary(ax, k, c)
    points = []
    for name in DEVICE_NAMES:
        stats = agg.get((pattern, n, name))
        if stats is None:
            continue
        op = operating_point(stats, name)
        points.append(op)
        color, p = COLORS[name], op.p_eff
        if get_topology(name).fully_connected:
            ax.plot(p, clipped(op.depth_h), MARKERS[name], color=color, mec=TEXT, mew=0.5, ms=8,
                    label=f"{name} ({number(op.depth_h)})")
        else:
            ax.plot([p, p], [clipped(op.depth_fc), clipped(op.depth_h)], color=color, lw=2, zorder=2)
            ax.plot(p, clipped(op.depth_fc), MARKERS[name], color=color, mec=TEXT, mew=0.5, ms=8,
                    label=f"{name} ({number(op.depth_fc)} → {number(op.depth_h)})")
            ax.plot(p, clipped(op.depth_h), "s", color=color, mec=TEXT, mew=0.5, ms=7)
            if not 0.95 < op.inflation < 1.05:
                ax.annotate(f"{op.inflation:.1f}×" if op.inflation >= 1 else f"{op.inflation:.2f}×" if op.inflation >= 0.01 else "<0.01×",
                            (p, clipped(max(op.depth_h, op.depth_fc))), xytext=(0, 7), textcoords="offset points",
                            ha="center", fontsize=7, color=TEXT,
                            bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.75))
        ax.axvline(p, color=MUTED, lw=0.5, ls=":", alpha=0.5, zorder=1)
    ax.set_ylabel(CONVENTIONS[convention]["axis"])
    ax.set_title(f"{PATTERN_TITLES[pattern]}, n={n}", fontweight="bold")
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False,
              title="marker: fully connected\nsquare: routed", title_fontsize=7)
    return points


def plot_phase_diagrams(agg: dict, out: Path, method: str, convention: str) -> list[tuple[str, int, OperatingPoint]]:
    folder = out / "fig4_phase_diagrams"
    folder.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(15.5, 9.5))
    all_points = []
    for ax, (pattern, n) in zip(axes.flat, PANELS):
        pts = draw_phase_panel(ax, agg, pattern, n, convention)
        all_points += [(pattern, n, p) for p in pts]
    fig.suptitle(f"Phase diagrams for k=2 IQP circuits, {METHOD_TITLES[method]}: operating points vs D*(p, k), c=1\n"
                 f"{CONVENTIONS[convention]['note']}", fontsize=11)
    fig.tight_layout()
    fig.savefig(folder / f"{method}_{convention}.png")
    plt.close(fig)
    if any(key[0] == "rhg" and key[1] == 127 and key[2].startswith("SC") for key in agg):
        fig, ax = plt.subplots(figsize=(8, 4.8))
        pts = draw_phase_panel(ax, agg, "rhg", 127, convention)
        all_points += [("rhg", 127, p) for p in pts]
        ax.set_title(f"RHG lattice, n=127 (208 interactions), {METHOD_TITLES[method]}\n{convention} convention", fontsize=9)
        fig.tight_layout()
        fig.savefig(folder / f"{method}_{convention}_rhg127.png")
        plt.close(fig)
    return all_points


def plot_phase_all_methods(aggs: dict[str, dict], out: Path, convention: str) -> None:
    """One diagram per pattern with the routed depth of every method on every device."""
    folder = out / "fig4_phase_diagrams"
    folder.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(15.5, 9.5))
    for ax, (pattern, n) in zip(axes.flat, PANELS):
        draw_boundary(ax)
        for name in DEVICE_NAMES:
            if get_topology(name).fully_connected:
                continue
            p = TWO_QUBIT_ERROR[name]
            stats = [a.get((pattern, n, name)) for a in aggs.values()]
            if not any(stats):
                continue
            ax.axvline(p, color=MUTED, lw=0.5, ls=":", alpha=0.6, zorder=1)
            ax.annotate(name, (p, Y_RANGE[1]), xytext=(0, -9), textcoords="offset points", ha="center", fontsize=7, color=TEXT)
            fc = next(s["depth_fc"] for s in stats if s)
            ax.plot([p / 1.12, p * 1.12], [clipped(fc)] * 2, color=TEXT, lw=1.5, zorder=3)
            for i, (method, s) in enumerate(zip(aggs, stats)):
                if s:
                    x = p * 1.045 ** (i - (len(aggs) - 1) / 2)      # side by side, so that equal depths do not hide each other
                    ax.plot(x, clipped(s["depth_h"]), METHOD_MARKERS[method], color=METHOD_COLORS[method], mec=TEXT, mew=0.5,
                            ms=11 if method == "pair" else 8, zorder=4, clip_on=False)
                    if s["depth_h"] < Y_RANGE[0]:                   # below the axis: say the value
                        ax.annotate(number(s["depth_h"]), (x, Y_RANGE[0]), xytext=(0, 9), textcoords="offset points",
                                    ha="center", fontsize=6.5, color=TEXT)
        for method in aggs:
            ax.plot([], [], METHOD_MARKERS[method], color=METHOD_COLORS[method], mec=TEXT, mew=0.5,
                    ms=11 if method == "pair" else 8, ls="none", label=METHOD_TITLES[method])
        ax.plot([], [], color=TEXT, lw=1.5, label="fully connected baseline")
        ax.set_ylabel(CONVENTIONS[convention]["axis"])
        ax.set_title(f"{PATTERN_TITLES[pattern]}, n={n}", fontweight="bold")
        ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False)
        ax.set_xlim(1.0e-3, P_RANGE[1])                   # only the superconducting devices are routed
    fig.suptitle(f"Routed depth of every method against D*(p, k), c=1\n{CONVENTIONS[convention]['note']}", fontsize=11)
    fig.tight_layout()
    fig.savefig(folder / f"all_methods_{convention}.png")
    plt.close(fig)


# --------------------------------------------------------------------------------------
# Fig. 5: compilation efficiency scaling
# --------------------------------------------------------------------------------------
def plot_efficiency(agg: dict, out: Path, method: str, convention: str) -> None:
    folder = out / "fig5_efficiency"
    folder.mkdir(parents=True, exist_ok=True)
    patterns = ["dense", "sparse", "local", "rhg"]
    extrapolate_to = {"dense": [42, 52, 62], "sparse": [42, 52, 62], "local": [42, 52, 62], "rhg": []}
    if method not in ROUTERS:          # η exceeds 1 (D_FC uses the paper's natural gate order); no extrapolation
        extrapolate_to = {p: [] for p in patterns}
    fig, axes = plt.subplots(2, 2, figsize=(13, 8.5))
    for ax, pattern in zip(axes.flat, patterns):
        sizes = SCALING_SIZES[pattern]
        ax.axhline(1.0, color=COLORS["FC"], ls="--", lw=1, label="FC baseline")
        values = []
        for name in DEVICE_NAMES + REFERENCE_NAMES[1:]:
            xs, ys, es = [], [], []
            for n in sizes:
                stats = agg.get((pattern, n, name))
                if stats is None:
                    continue
                xs.append(n)
                ys.append(stats["eta"])
                es.append(stats["eta_std"])
            if not xs:
                continue
            values += ys
            color = COLORS[name]
            ax.errorbar(xs, ys, yerr=es, fmt=MARKERS[name] + "-", color=color, mec=TEXT, mew=0.4, ms=6, lw=1.5,
                        capsize=2, label=name)
            fit = fit_efficiency(xs, ys)
            future = np.array([m for m in extrapolate_to[pattern] if m > max(xs)], float)
            if fit is not None and len(future) and not get_topology(name, 4).fully_connected:
                grid = np.linspace(max(xs), future.max(), 40)
                ax.plot(grid, fit.exponential(grid), ls=":", color=color, lw=1, alpha=0.8)
                ax.plot(future, fit.power_law(future), ls="none", marker="x", color=color, ms=5, alpha=0.8)
        if extrapolate_to[pattern]:
            ax.plot([], [], ls=":", color=MUTED, label="Exponential")
            ax.plot([], [], ls="none", marker="x", color=MUTED, label="Power law")
        ticks = sizes + extrapolate_to[pattern]
        ax.set_xticks(ticks)
        ax.set_xticklabels([str(t) for t in ticks], fontsize=7)
        ax.set_xlabel("Number of qubits")
        ax.set_ylabel(r"$D_{\mathrm{FC}}/D_H$")
        top = max([1.05] + [v * 1.15 for v in values])
        if values and top / max(min(values), 1e-9) > 30:          # a few very large ratios: logarithmic axis
            ax.set_yscale("log")
        elif pattern == "local" and top <= 1.05:
            ax.set_ylim(0.9985, 1.0015)
        else:
            ax.set_ylim(0, top)
        ax.set_title(PATTERN_TITLES[pattern])
        ax.grid(color=GRID, lw=0.6)
        ax.legend(ncol=3, frameon=True, framealpha=0.9, edgecolor=GRID, loc="best")
    fig.suptitle(rf"Compilation efficiency $\eta_H = D_{{\mathrm{{FC}}}}/D_H$ vs qubit count, {METHOD_TITLES[method]} "
                 + ("(D_FC = the paper's natural-order circuit; devices with the same native gates coincide)" if method not in ROUTERS
                    else "(means ± 1 sd over ten instances; dotted/× = anchored extrapolations)")
                 + f"\n{CONVENTIONS[convention]['note']}", fontsize=11)
    fig.tight_layout()
    fig.savefig(folder / f"{method}_{convention}.png")
    plt.close(fig)


# --------------------------------------------------------------------------------------
# Table I and the comparison with the paper
# --------------------------------------------------------------------------------------
def table1(agg: dict, convention: str = "paper") -> str:
    cols = PANELS
    head = "| Platform | " + " | ".join(f"{p.capitalize()} (n={n})" for p, n in cols) + " |"
    sep = "|---|" + "---|" * len(cols)
    what = ("Compiled depth D_H (D_H/D_FC); 'paper' columns quote Table I of arXiv:2604.12635v2." if convention == "paper"
            else "Error-weighted depth D_H (D_H/D_FC): two-qubit gate 1, single-qubit gate e1/e2, Rz 0, no idle charge.")
    lines = [what, "", head.replace("|", "| ", 1), sep]
    for name in DEVICE_NAMES:
        cells = []
        for pattern, n in cols:
            s = agg.get((pattern, n, name))
            ref = TABLE_I[name][pattern]
            if s is None:
                cells.append("—")
                continue
            mine = f"{number(s['depth_h'])} ({s['depth_h'] / s['depth_fc']:.1f}×)"
            if convention == "paper":
                mine += f" / paper {ref[1]} ({ref[1] / ref[0]:.1f}×)" if ref else " / paper —"
            cells.append(mine)
        lines.append(f"| {name} | " + " | ".join(cells) + " |")
    s = agg.get(("rhg", 127, "SC_3"))
    if s:
        lines += ["", f"RHG n=127 on SC_3: D_FC={number(s['depth_fc'])}, D_H={number(s['depth_h'])} "
                      f"({s['depth_h'] / s['depth_fc']:.1f}×)"
                      + (f"; paper D_FC={RHG_127_SC_3[0]}, D_H={RHG_127_SC_3[1]} ({RHG_127_SC_3[1] / RHG_127_SC_3[0]:.1f}×)."
                         if convention == "paper" else ".")]
    return "\n".join(lines)


# --------------------------------------------------------------------------------------
# Fig. 6: the methods side by side
# --------------------------------------------------------------------------------------
def method_dots(ax, aggs: dict[str, dict], pattern: str, n: int, key: str, err: str, paper_refs: bool) -> None:
    """One column per device, one marker per method (mean ± 1 sd), on a logarithmic axis:
    the values span three orders of magnitude, and a bar has no baseline on such an axis."""
    methods = list(aggs)
    names = [d for d in DEVICE_NAMES if not d.startswith("FC") and any((pattern, n, d) in a for a in aggs.values())]
    x = np.arange(len(names))
    step = 0.62 / max(len(methods) - 1, 1)
    for xi in x:
        ax.axvline(xi, color=GRID, lw=6, zorder=0)
    for i, method in enumerate(methods):
        vals = np.array([aggs[method].get((pattern, n, d), {}).get(key, np.nan) for d in names], float)
        errs = np.array([aggs[method].get((pattern, n, d), {}).get(err, 0.0) for d in names], float)
        pos = x + (i - (len(methods) - 1) / 2) * step
        ax.errorbar(pos, vals, yerr=errs, fmt=METHOD_MARKERS[method], color=METHOD_COLORS[method], mec=TEXT, mew=0.5,
                    ms=11 if method == "pair" else 8, ecolor=MUTED, elinewidth=0.8, capsize=2, ls="none",
                    label=METHOD_TITLES[method], zorder=3)
        if method == "pair":                               # the method of interest carries its values
            for xi, v in zip(pos, vals):
                if np.isfinite(v):
                    ax.annotate(number(v), (xi, v), xytext=(7, -3), textcoords="offset points", ha="left", fontsize=6.5, color=TEXT)
    if paper_refs:
        for d, xi in zip(names, x):
            ref = TABLE_I[d][pattern]
            if ref:
                ax.plot([xi - 0.42, xi + 0.42], [ref[1], ref[1]], color=TEXT, lw=1, ls="--", zorder=2)
        ax.plot([], [], color=TEXT, lw=1, ls="--", label="paper Table I (routed)")
    ax.set_xticks(x)
    ax.set_xticklabels(names, fontsize=8)
    ax.set_xlim(-0.6, len(names) - 0.3)
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(matplotlib.ticker.LogLocator(base=10, subs=(1.0, 2.0, 5.0), numticks=15))
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_title(f"{PATTERN_TITLES[pattern]}, n={n}")
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def plot_router_comparison(aggs: dict[str, dict], out: Path, convention: str) -> None:
    """Routed depth D_H of each device for every method, per pattern at n=32 (RHG at n=90)."""
    fig, axes = plt.subplots(1, 4, figsize=(16, 4.3))
    for ax, (pattern, n) in zip(axes, PANELS):
        method_dots(ax, aggs, pattern, n, "depth_h", "depth_h_std", paper_refs=convention == "paper")
        ax.set_ylabel(CONVENTIONS[convention]["axis"])
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=len(labels), frameon=False, fontsize=8)
    fig.suptitle(f"Routed depth per method and device (mean ± 1 sd over instances; logarithmic axis)\n{CONVENTIONS[convention]['note']}",
                 fontsize=11)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(out / f"fig6_router_comparison_{convention}.png")
    plt.close(fig)


def plot_gate_errors(aggs: dict[str, dict], out: Path) -> None:
    """Expected number of gate errors, −ln of the product of gate fidelities, per method."""
    fig, axes = plt.subplots(1, 4, figsize=(16, 4.3))
    for ax, (pattern, n) in zip(axes, PANELS):
        method_dots(ax, aggs, pattern, n, "errors", "errors_std", paper_refs=False)
        ax.set_ylabel("Expected number of gate errors, −ln F")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=len(labels), frameon=False, fontsize=8)
    fig.suptitle("Estimated fidelity from gate errors: F = (1−e2)^N2 (1−e1)^N1, single-qubit gates merged, Rz free\n"
                 "(−ln F, mean ± 1 sd over instances; logarithmic axis; F = exp(−value))", fontsize=11)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(out / "fig6_gate_errors.png")
    plt.close(fig)


def regime_report(points: list[tuple[str, int, OperatingPoint]], convention: str = "paper") -> str:
    lines = [f"Operating points relative to D*(p_eff, k=2), c=1 ({convention} convention):"]
    for pattern, n, op in points:
        lines.append(f"  {pattern:6s} n={n:<4d} {op.describe()}")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results-dir", type=Path, default=RESULTS_DIR)
    ap.add_argument("--out-dir", type=Path, default=PLOTS_DIR)
    ap.add_argument("--trials", type=int, default=100, help="percolation trials for Fig. 2")
    ap.add_argument("--methods", nargs="*", choices=METHODS, default=list(METHODS), help="methods whose figures 4 and 5 are drawn")
    ap.add_argument("--conventions", nargs="*", choices=list(CONVENTIONS), default=list(CONVENTIONS))
    ap.add_argument("--skip-static", action="store_true", help="do not redraw figs 2 and 3 (they do not depend on the results)")
    args = ap.parse_args(argv)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    if not args.skip_static:
        print("fig3_topologies.png")
        plot_topologies(args.out_dir)
        print("fig2_fragmentation.png")
        plot_fragmentation(args.out_dir, args.trials)

    records = {m: method_records(m, args.results_dir, quiet=m not in args.methods) for m in METHODS}
    for convention in args.conventions:
        phase = {m: aggregate(records[m]["phase"], convention) for m in METHODS}
        scaling = {m: aggregate(records[m]["scaling"], convention) for m in METHODS}
        for method in args.methods:
            if not any(not key[2].startswith("FC") for key in phase[method]):
                print(f"  ({method}: no {convention}-convention records)")
                continue
            print(f"fig4_phase_diagrams/{method}_{convention}.png, fig5_efficiency/{method}_{convention}.png")
            points = plot_phase_diagrams(phase[method], args.out_dir, method, convention)
            plot_efficiency(scaling[method], args.out_dir, method, convention)
            name = "table1" + ("" if method == "pytket" else f"_{method}") + ("" if convention == "paper" else f"_{convention}")
            (args.results_dir / f"{name}.md").write_text(table1(phase[method], convention) + "\n\n"
                                                         + regime_report(points, convention) + "\n")
        present = {m: a for m, a in phase.items() if any(not key[2].startswith("FC") for key in a)}
        if len(present) > 1:
            print(f"fig4_phase_diagrams/all_methods_{convention}.png, fig6_router_comparison_{convention}.png")
            plot_phase_all_methods(present, args.out_dir, convention)
            plot_router_comparison(present, args.out_dir, convention)
            if convention == "weighted" or "weighted" not in args.conventions:
                with_errors = {m: a for m, a in present.items() if any("errors" in v for v in a.values())}
                if len(with_errors) > 1:
                    print("fig6_gate_errors.png")
                    plot_gate_errors(with_errors, args.out_dir)


if __name__ == "__main__":
    main()
