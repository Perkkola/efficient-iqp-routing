"""Figures reproducing the paper from the stored compilation results.

    uv run python -m benchmark.plot                 # all figures + Table I comparison (pytket router)
    uv run python -m benchmark.plot --router sabre  # same from the Sabre results (files suffixed _sabre)
    uv run python -m benchmark.plot --router swapnet  # same from the line swap networks (files suffixed _swapnet)

Outputs (in plots/):
    fig3_topologies.png        the connectivity graphs (paper Fig. 3 and Fig. 6)
    fig2_fragmentation.png     percolation of the interaction graphs (paper Fig. 2)
    fig4_phase_diagrams.png    operating points vs the D*(p, k) boundary (paper Fig. 4)
    fig4_rhg127.png            the n=127 RHG operating point mentioned in the text
    fig5_efficiency.png        compilation efficiency η_H = D_FC/D_H vs n (paper Fig. 5)
    fig6_router_comparison.png routed depth D_H per method (pytket, Sabre, swap network), for the sets present
and results/table1[_sabre|_swapnet].md, Table I next to the paper's values.
"""

from __future__ import annotations

import argparse
import json
from collections import defaultdict
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np

from .compile import ROUTERS
from .interactions import RHG_SIZES, interaction_graph
from .paper_values import RHG_127_SC_3, TABLE_I
from .run_benchmark import RESULTS_DIR, SCALING_SIZES, results_path
from .simulability import DEFAULT_C, DEFAULT_K, OperatingPoint, critical_depth, fit_efficiency, fragmentation_statistics
from .topologies import DEVICE_NAMES, REFERENCE_NAMES, TWO_QUBIT_ERROR, get_topology

matplotlib.use("Agg")
PLOTS_DIR = Path(__file__).resolve().parent / "plots"

# Fixed categorical colours for the seven hardware models; references in greys.
COLORS = {
    "FC_1": "#1baf7a", "FC_2": "#2a78d6", "SC_1": "#e34948", "SC_2": "#e87ba4",
    "SC_3": "#6250d6", "SC_4": "#eb6834", "SC_5": "#008300",
    "FC": "#0b0b0b", "SIM_L": "#52514e", "SIM_R": "#8a8984", "SIM_D": "#2f2e2c",
}
MARKERS = {
    "FC_1": "p", "FC_2": ">", "SC_1": "^", "SC_2": "v", "SC_3": "h", "SC_4": "<", "SC_5": "D",
    "FC": "", "SIM_L": "s", "SIM_R": "o", "SIM_D": "P",
}
TEXT, MUTED, GRID = "#0b0b0b", "#52514e", "#e6e5e2"
HARD_FILL, SIM_FILL = "#fde4e8", "#dcf3ee"
PATTERN_TITLES = {
    "dense": "Dense (all pairs)", "sparse": "Sparse (random subset, density 0.4)",
    "local": "Local (nearest-neighbor)", "rhg": "RHG lattice",
}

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


SWAPNET_FILES = ("swapnet.json", "swapnet_patterns.json", "swapnet_local.json")


def load_swapnet(results_dir: Path = RESULTS_DIR, quiet: bool = False) -> list[dict]:
    """Records of the line swap networks (src/swapnet/swapnet_iqp.py, src/swapnet/pattern_swapnet.py),
    all sizes in one set, plus the fully connected devices from the pytket results
    (routing-free, so identical for every method).  Records without a routed depth
    (no path of that length in the device) are dropped."""
    records = []
    for fname in SWAPNET_FILES:
        path = results_dir / fname
        if not path.exists():
            if not quiet:
                print(f"  (no {fname}; run the corresponding script under src/ first)")
            continue
        records += [r for r in json.loads(path.read_text()) if r.get("depth_h") is not None]
    for name in ("phase", "scaling"):
        records += [r for r in load(name, results_dir, "pytket", quiet=True) if r["topology"].startswith("FC_")]
    return records


def aggregate(records: list[dict]) -> dict[tuple[str, int, str], dict]:
    """Mean/std of D_FC, D_H and η over instances, keyed by (pattern, n, topology)."""
    groups: dict[tuple[str, int, str], list[dict]] = defaultdict(list)
    for r in records:
        groups[(r["pattern"], r["n"], r["topology"])].append(r)
    out = {}
    for key, rs in groups.items():
        fc = np.array([r["depth_fc"] for r in rs], float)
        h = np.array([r["depth_h"] for r in rs], float)
        out[key] = dict(
            depth_fc=fc.mean(), depth_fc_std=fc.std(), depth_h=h.mean(), depth_h_std=h.std(),
            eta=(fc / h).mean(), eta_std=(fc / h).std(), count=len(rs),
        )
    return out


def operating_point(stats: dict, topology: str) -> OperatingPoint:
    return OperatingPoint(topology, stats["depth_fc"], stats["depth_h"], TWO_QUBIT_ERROR.get(topology))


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
def draw_phase_panel(ax, agg: dict, pattern: str, n: int, ymax: float = 5000.0,
                     k: int = DEFAULT_K, c: float = DEFAULT_C) -> list[OperatingPoint]:
    p_grid = np.logspace(-6, -1, 400)
    boundary = critical_depth(p_grid, k, c)
    ax.fill_between(p_grid, boundary, ymax * 10, color=SIM_FILL, lw=0, label="Simulatable (noise-dominated)")
    ax.fill_between(p_grid, 0, boundary, color=HARD_FILL, lw=0, label="Potentially hard")
    ax.plot(p_grid, boundary, color=TEXT, lw=1.5, label=r"$D^*(p,k) = c\,\ln(k/p)/p$")
    points = []
    for name in DEVICE_NAMES:
        stats = agg.get((pattern, n, name))
        if stats is None:
            continue
        op = operating_point(stats, name)
        points.append(op)
        color, p = COLORS[name], op.p_eff
        if get_topology(name).fully_connected:
            ax.errorbar(p, op.depth_h, yerr=stats["depth_h_std"], fmt=MARKERS[name], color=color, mec=TEXT, mew=0.5,
                        ms=8, capsize=2, label=f"{name} ({op.depth_h:.0f})")
        else:
            ax.plot([p, p], [op.depth_fc, op.depth_h], color=color, lw=1.2, zorder=2)
            ax.errorbar(p, op.depth_fc, yerr=stats["depth_fc_std"], fmt=MARKERS[name], color=color, mec=TEXT, mew=0.5,
                        ms=8, capsize=2, label=f"{name} ({op.depth_fc:.0f}/{op.depth_h:.0f})")
            ax.errorbar(p, op.depth_h, yerr=stats["depth_h_std"], fmt="s", color=color, mec=TEXT, mew=0.5, ms=7, capsize=2)
            if op.inflation > 1.05:
                ax.annotate(f"{op.inflation:.1f}×", (p, op.depth_h), xytext=(0, 7), textcoords="offset points",
                            ha="center", fontsize=7, color=color, fontweight="bold")
        ax.axhline(op.depth_h, color=color, lw=0.5, alpha=0.35, zorder=1)
        ax.axvline(p, color=color, lw=0.5, ls=":", alpha=0.5, zorder=1)
    ax.set_xscale("log")
    ax.set_xlim(1e-6, 1e-1)
    ax.set_ylim(0, ymax)
    ax.set_xlabel("Effective-noise p (approx. 2Q error)")
    ax.set_ylabel("Circuit depth D")
    ax.set_title(f"k={k}, n={n}", fontweight="bold")
    ax.legend(loc="center left", frameon=True, framealpha=0.9, edgecolor=GRID)
    return points


def plot_phase_diagrams(agg: dict, out: Path, suffix: str = "") -> list[OperatingPoint]:
    panels = [("dense", 32), ("sparse", 32), ("local", 32), ("rhg", 90)]
    fig, axes = plt.subplots(2, 2, figsize=(13, 9))
    all_points = []
    for ax, (pattern, n) in zip(axes.flat, panels):
        pts = draw_phase_panel(ax, agg, pattern, n)
        all_points += [(pattern, n, p) for p in pts]
        ax.text(0.5, -0.17, PATTERN_TITLES[pattern], transform=ax.transAxes, ha="center", fontsize=9, color=MUTED)
    fig.suptitle("Phase diagrams for k=2 IQP circuits: operating points (p_eff(H), D_H) vs D*(p, k), c=1 (paper Fig. 4)"
                 + (f"  [{suffix.strip('_')} router]" if suffix else ""), fontsize=11)
    fig.tight_layout()
    fig.savefig(out / f"fig4_phase_diagrams{suffix}.png")
    plt.close(fig)
    if any(key[0] == "rhg" and key[1] == 127 for key in agg):
        fig, ax = plt.subplots(figsize=(6.5, 4.5))
        pts = draw_phase_panel(ax, agg, "rhg", 127)
        all_points += [("rhg", 127, p) for p in pts]
        ax.set_title("RHG lattice, n=127 (2×2×3 cells, 208 interactions)")
        fig.tight_layout()
        fig.savefig(out / f"fig4_rhg127{suffix}.png")
        plt.close(fig)
    return all_points


# --------------------------------------------------------------------------------------
# Fig. 5: compilation efficiency scaling
# --------------------------------------------------------------------------------------
def plot_efficiency(agg: dict, out: Path, suffix: str = "") -> None:
    patterns = ["dense", "sparse", "local", "rhg"]
    extrapolate_to = {"dense": [42, 52, 62], "sparse": [42, 52, 62], "local": [42, 52, 62], "rhg": []}
    if suffix == "_swapnet":           # η exceeds 1 (D_FC uses the paper's natural gate order); no extrapolation
        extrapolate_to = {p: [] for p in patterns}
    fig, axes = plt.subplots(2, 2, figsize=(13, 8.5))
    for ax, pattern in zip(axes.flat, patterns):
        sizes = SCALING_SIZES[pattern]
        ax.axhline(1.0, color=COLORS["FC"], ls="--", lw=1, label="FC baseline")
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
            color = COLORS[name]
            ax.errorbar(xs, ys, yerr=es, fmt=MARKERS[name] + "-", color=color, mec=TEXT, mew=0.4, ms=6, lw=1.2,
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
        top = max([1.05] + [agg[k]["eta"] * 1.15 for k in agg if k[0] == pattern])
        if pattern == "local" and top <= 1.05:
            ax.set_ylim(0.9985, 1.0015)
        else:
            ax.set_ylim(0, top)
        ax.set_title(PATTERN_TITLES[pattern])
        ax.grid(color=GRID, lw=0.6)
        ax.legend(ncol=3, frameon=True, framealpha=0.9, edgecolor=GRID, loc="upper right" if pattern != "local" else "upper right")
    fig.suptitle(r"Compilation efficiency $\eta_H = D_{\mathrm{FC}}/D_H$ vs qubit count "
                 + ("(line swap networks; D_FC = paper's natural-order reference; paper Fig. 5)" if suffix == "_swapnet"
                    else "(means ± 1 sd over ten instances; dotted/× = anchored extrapolations; paper Fig. 5)"), fontsize=11)
    fig.tight_layout()
    fig.savefig(out / f"fig5_efficiency{suffix}.png")
    plt.close(fig)


# --------------------------------------------------------------------------------------
# Table I and the comparison with the paper
# --------------------------------------------------------------------------------------
def table1(agg: dict) -> str:
    cols = [("dense", 32), ("sparse", 32), ("local", 32), ("rhg", 90)]
    head = "| Platform | " + " | ".join(f"{p.capitalize()} (n={n})" for p, n in cols) + " |"
    sep = "|---|" + "---|" * len(cols)
    lines = ["Compiled depth D_H (D_H/D_FC); 'paper' columns quote Table I of arXiv:2604.12635v2.", "",
             head.replace("|", "| ", 1), sep]
    for name in DEVICE_NAMES:
        cells = []
        for pattern, n in cols:
            s = agg.get((pattern, n, name))
            ref = TABLE_I[name][pattern]
            if s is None:
                cells.append("—")
                continue
            mine = f"{s['depth_h']:.0f} ({s['depth_h'] / s['depth_fc']:.1f}×)"
            paper = f"{ref[1]} ({ref[1] / ref[0]:.1f}×)" if ref else "—"
            cells.append(f"{mine} / paper {paper}")
        lines.append(f"| {name} | " + " | ".join(cells) + " |")
    s = agg.get(("rhg", 127, "SC_3"))
    if s:
        lines += ["", f"RHG n=127 on SC_3: D_FC={s['depth_fc']:.0f}, D_H={s['depth_h']:.0f} "
                      f"({s['depth_h'] / s['depth_fc']:.1f}×); paper D_FC={RHG_127_SC_3[0]}, D_H={RHG_127_SC_3[1]} "
                      f"({RHG_127_SC_3[1] / RHG_127_SC_3[0]:.1f}×)."]
    return "\n".join(lines)


def plot_router_comparison(aggs: dict[str, dict], out: Path) -> None:
    """Routed depth D_H of each device for every router, per pattern at n=32 (RHG at n=90)."""
    panels = [("dense", 32), ("sparse", 32), ("local", 32), ("rhg", 90)]
    routers = list(aggs)
    fig, axes = plt.subplots(1, 4, figsize=(15, 4))
    width = 0.8 / len(routers)
    shades = {"pytket": "#2a78d6", "sabre": "#eb6834", "swapnet": "#1baf7a", "triangle": "#8e44ad"}
    for ax, (pattern, n) in zip(axes, panels):
        names = [d for d in DEVICE_NAMES if any((pattern, n, d) in a for a in aggs.values())]
        x = np.arange(len(names))
        for i, router in enumerate(routers):
            vals = [aggs[router].get((pattern, n, d), {}).get("depth_h", np.nan) for d in names]
            errs = [aggs[router].get((pattern, n, d), {}).get("depth_h_std", 0.0) for d in names]
            ax.bar(x + (i - (len(routers) - 1) / 2) * width, vals, width * 0.92, yerr=errs, capsize=2,
                   color=shades.get(router, MUTED), label=router, edgecolor="white", linewidth=0.5)
        for d, xi in zip(names, x):
            ref = TABLE_I[d][pattern]
            if ref:
                ax.plot([xi - 0.4, xi + 0.4], [ref[1], ref[1]], color=TEXT, lw=1, ls="--")
        ax.plot([], [], color=TEXT, lw=1, ls="--", label="paper Table I")
        ax.set_xticks(x)
        ax.set_xticklabels(names, fontsize=7)
        ax.set_title(f"{PATTERN_TITLES[pattern]}, n={n}")
        ax.set_ylabel("Routed depth $D_H$")
        ax.grid(axis="y", color=GRID, lw=0.6)
        ax.legend(frameon=False, loc="upper left", fontsize=8)
    fig.suptitle("Routed depth per method (bars: mean ± 1 sd over instances; dashes: paper Table I)", fontsize=11)
    fig.tight_layout()
    fig.savefig(out / "fig6_router_comparison.png")
    plt.close(fig)


def regime_report(points: list[tuple[str, int, OperatingPoint]]) -> str:
    lines = ["Operating points relative to D*(p_eff, k=2), c=1:"]
    for pattern, n, op in points:
        lines.append(f"  {pattern:6s} n={n:<4d} {op.describe()}")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results-dir", type=Path, default=RESULTS_DIR)
    ap.add_argument("--out-dir", type=Path, default=PLOTS_DIR)
    ap.add_argument("--trials", type=int, default=100, help="percolation trials for Fig. 2")
    ap.add_argument("--router", choices=list(ROUTERS) + ["swapnet"], default="pytket",
                    help="which result set to plot (swapnet: the line swap networks under src/)")
    args = ap.parse_args(argv)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    suffix = "" if args.router == "pytket" else f"_{args.router}"

    if args.router == "pytket":
        print("fig3_topologies.png")
        plot_topologies(args.out_dir)
        print("fig2_fragmentation.png")
        plot_fragmentation(args.out_dir, args.trials)

    if args.router == "swapnet":
        swapnet = load_swapnet(args.results_dir)
        phase = aggregate([r for r in swapnet if r["n"] in (32, 90, 127)])
    else:
        phase = aggregate(load("phase", args.results_dir, args.router))
    if phase:
        print(f"fig4_phase_diagrams{suffix}.png")
        points = plot_phase_diagrams(phase, args.out_dir, suffix)
        table = table1(phase)
        (args.results_dir / f"table1{suffix}.md").write_text(table + "\n\n" + regime_report(points) + "\n")
        print(table)
        print()
        print(regime_report(points))
    scaling = aggregate(swapnet) if args.router == "swapnet" else aggregate(load("scaling", args.results_dir, args.router))
    if scaling:
        print(f"fig5_efficiency{suffix}.png")
        plot_efficiency(scaling, args.out_dir, suffix)
    aggs = {r: aggregate(load("phase", args.results_dir, r, quiet=True)) for r in ROUTERS}
    aggs["swapnet"] = aggregate([r for r in load_swapnet(args.results_dir, quiet=True) if r["n"] in (32, 90, 127)])
    tri = args.results_dir / "triangle.json"            # the triangle-rule pair network (src/swapnet/triangle_network.py)
    if tri.exists():
        dfc = {(r["pattern"], r["n"], r["topology"]): r["depth_fc"] for r in load_swapnet(args.results_dir, quiet=True)}
        tri_records = [dict(r, depth_fc=dfc.get((r["pattern"], r["n"], r["topology"]), np.nan))
                       for r in json.loads(tri.read_text()) if r["n"] in (32, 90, 127)]
        aggs["triangle"] = aggregate(tri_records)
    aggs = {r: a for r, a in aggs.items() if a}
    if len(aggs) > 1:
        print("fig6_router_comparison.png")
        plot_router_comparison(aggs, args.out_dir)


if __name__ == "__main__":
    main()
