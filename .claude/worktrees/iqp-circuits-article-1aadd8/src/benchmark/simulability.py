"""Noisy-IQP simulatability machinery (paper Sec. II–III).

Everything here is a pure function of (depth, noise, locality) or of an
interaction graph, so it can be applied to the output of any compiler or router.

Critical depth (Eq. 3, instantiated with constant c as in Fig. 4)
    D*(p, k) = c · ln(k / p) / p
A noisy IQP circuit of depth D > D*(p, k) under interleaved Pauli noise with
p = p_Z + min(p_X, p_Y) is efficiently classically simulatable (Rajakumar,
Watson, Liu 2025); D < D* only means that this sufficient condition does not apply.

Connectivity-induced quantities (Eqs. 4, 6, 7, 14 and Sec. IV-B)
    ΔD(H)     = D_H − D_FC                       depth overhead
    m(H)      = D*(p_eff(H), k) − D_H            simulatability margin
    S(H)      = (D_FC, p_ideal) ↦ (D_H, p_eff)   simulatability shift
    η_H       = D_FC / D_H                       compilation efficiency
    p_req(D)  = sup{p : D ≤ D*(p, k)}            largest noise still below the boundary
    p_req(D_S) / p_req(D_FC) ≈ D_FC / D_S        first-order noise-budget ratio

Percolation picture (Fig. 2): removing each vertex of the interaction graph with
probability r fragments it; once every connected component has size O(log n)
the circuit is simulated component by component.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterable, Sequence

import networkx as nx
import numpy as np
from scipy.special import lambertw

DEFAULT_C = 1.0  # normalisation of Eq. (3) used in the paper's phase diagrams
DEFAULT_K = 2  # locality of all experiments in the paper


# --------------------------------------------------------------------------------------
# Critical depth and its inverse
# --------------------------------------------------------------------------------------
def critical_depth(p: float | np.ndarray, k: int = DEFAULT_K, c: float = DEFAULT_C) -> float | np.ndarray:
    """D*(p, k) = c ln(k/p) / p, the noisy-IQP sufficient-simulation depth scale."""
    p = np.asarray(p, dtype=float)
    return c * np.log(k / p) / p


def required_noise(depth: float | np.ndarray, k: int = DEFAULT_K, c: float = DEFAULT_C) -> float | np.ndarray:
    """p_req(D, k) = sup{p : D ≤ D*(p, k)}, the largest noise strength that keeps depth D
    below the boundary.  Solving c ln(k/p)/p = D gives p = c·W(kD/c)/D with the
    principal branch of the Lambert W function."""
    depth = np.asarray(depth, dtype=float)
    return c * np.real(lambertw(k * depth / c)) / depth


def noise_budget_ratio(depth_fc: float, depth_sparse: float, k: int = DEFAULT_K, c: float = DEFAULT_C) -> float:
    """Exact p_req(D_S)/p_req(D_FC); the paper's first-order estimate is D_FC / D_S (Eq. 14)."""
    return float(required_noise(depth_sparse, k, c) / required_noise(depth_fc, k, c))


# --------------------------------------------------------------------------------------
# Operating point of a compiled instance
# --------------------------------------------------------------------------------------
@dataclass(frozen=True)
class OperatingPoint:
    """A compiled IQP implementation positioned in the (p, D) phase diagram."""

    topology: str
    depth_fc: float
    depth_h: float
    p_eff: float | None
    k: int = DEFAULT_K
    c: float = DEFAULT_C

    @property
    def overhead(self) -> float:  # ΔD(H), Eq. (4)
        return self.depth_h - self.depth_fc

    @property
    def inflation(self) -> float:  # D_H / D_FC as annotated in Fig. 4
        return self.depth_h / self.depth_fc

    @property
    def efficiency(self) -> float:  # η_H, Sec. IV-B
        return self.depth_fc / self.depth_h

    @property
    def critical_depth(self) -> float | None:
        return None if self.p_eff is None else float(critical_depth(self.p_eff, self.k, self.c))

    @property
    def margin(self) -> float | None:  # m(H), Eq. (6)
        return None if self.p_eff is None else self.critical_depth - self.depth_h

    @property
    def margin_fc(self) -> float | None:  # margin of the native fully connected baseline
        return None if self.p_eff is None else self.critical_depth - self.depth_fc

    @property
    def regime(self) -> str | None:
        """'simulatable' if the sufficient condition D_H > D*(p_eff) holds, else 'potentially hard'."""
        if self.p_eff is None:
            return None
        return "simulatable" if self.margin < 0 else "potentially hard"

    @property
    def crossed_by_routing(self) -> bool | None:
        """True when the fully connected baseline is below the boundary but D_H is above it."""
        if self.p_eff is None:
            return None
        return self.margin_fc >= 0 > self.margin

    @property
    def required_noise(self) -> float:  # p_req(D_H)
        return float(required_noise(self.depth_h, self.k, self.c))

    @property
    def required_noise_fc(self) -> float:  # p_req(D_FC)
        return float(required_noise(self.depth_fc, self.k, self.c))

    def describe(self) -> str:
        if self.p_eff is None:
            return f"{self.topology}: D_FC={self.depth_fc:.0f} D_H={self.depth_h:.0f} ({self.inflation:.1f}x)"
        return (
            f"{self.topology}: p_eff={self.p_eff:.2e} D_FC={self.depth_fc:.0f} D_H={self.depth_h:.0f} "
            f"({self.inflation:.1f}x) D*={self.critical_depth:.0f} margin={self.margin:+.0f} -> {self.regime}"
            + (" [crossed by routing]" if self.crossed_by_routing else "")
        )


def classify(depth: float, p: float, k: int = DEFAULT_K, c: float = DEFAULT_C) -> str:
    return "simulatable" if depth > critical_depth(p, k, c) else "potentially hard"


# --------------------------------------------------------------------------------------
# Scaling extrapolation used in Fig. 5 (footnote 4)
# --------------------------------------------------------------------------------------
@dataclass(frozen=True)
class EfficiencyFit:
    """Anchored extrapolations of η_H(n) beyond the largest measured size n0.

    Unweighted least squares of log η against n (exponential) and against log n
    (power law) over up to the last `window` sizes; slopes are clipped at zero so
    that both extrapolations are non-increasing and stay positive.
    """

    n0: float
    eta0: float
    slope_exp: float
    slope_pow: float

    def exponential(self, n: np.ndarray) -> np.ndarray:
        return self.eta0 * np.exp(min(self.slope_exp, 0.0) * (np.asarray(n, float) - self.n0))

    def power_law(self, n: np.ndarray) -> np.ndarray:
        return self.eta0 * (np.asarray(n, float) / self.n0) ** min(self.slope_pow, 0.0)


def fit_efficiency(sizes: Sequence[float], eta: Sequence[float], window: int = 10) -> EfficiencyFit | None:
    sizes = np.asarray(sizes, float)
    eta = np.asarray(eta, float)
    keep = np.isfinite(eta) & (eta > 0)
    sizes, eta = sizes[keep], eta[keep]
    if len(sizes) < 2:
        return None
    order = np.argsort(sizes)
    sizes, eta = sizes[order][-window:], eta[order][-window:]
    log_eta = np.log(eta)
    slope_exp = np.polyfit(sizes, log_eta, 1)[0]
    slope_pow = np.polyfit(np.log(sizes), log_eta, 1)[0]
    return EfficiencyFit(n0=float(sizes[-1]), eta0=float(eta[-1]), slope_exp=float(slope_exp), slope_pow=float(slope_pow))


# --------------------------------------------------------------------------------------
# Percolation / fragmentation of the interaction graph (Fig. 2)
# --------------------------------------------------------------------------------------
@dataclass
class FragmentationStats:
    r: np.ndarray
    largest_mean: np.ndarray
    largest_std: np.ndarray
    components_mean: np.ndarray
    components_std: np.ndarray
    threshold: float  # the O(log n) component-size scale, taken as log2 n
    n: int


def fragment(graph: nx.Graph, r: float, rng: np.random.Generator) -> tuple[int, int, int]:
    """Remove each vertex independently with probability r.

    Returns (#vertices removed, #connected components, largest component size)
    of the surviving subgraph (an empty survivor counts as 0 components)."""
    nodes = list(graph.nodes())
    survivors = [v for v in nodes if rng.random() >= r]
    sub = graph.subgraph(survivors)
    if sub.number_of_nodes() == 0:
        return len(nodes), 0, 0
    comps = list(nx.connected_components(sub))
    return len(nodes) - len(survivors), len(comps), max(len(cc) for cc in comps)


def fragmentation_statistics(
    graph: nx.Graph, r_values: Iterable[float], trials: int = 100, seed: int = 0
) -> FragmentationStats:
    rng = np.random.default_rng(seed)
    r_values = np.asarray(list(r_values), float)
    largest = np.zeros((len(r_values), trials))
    ncomp = np.zeros((len(r_values), trials))
    for i, r in enumerate(r_values):
        for t in range(trials):
            _, ncomp[i, t], largest[i, t] = fragment(graph, float(r), rng)
    n = graph.number_of_nodes()
    return FragmentationStats(
        r=r_values,
        largest_mean=largest.mean(axis=1),
        largest_std=largest.std(axis=1),
        components_mean=ncomp.mean(axis=1),
        components_std=ncomp.std(axis=1),
        threshold=float(np.log2(n)),
        n=n,
    )


def simulatable_removal_probability(stats: FragmentationStats) -> float | None:
    """Smallest r at which the mean largest component falls to the log2 n scale."""
    below = np.where(stats.largest_mean <= stats.threshold)[0]
    return None if len(below) == 0 else float(stats.r[below[0]])


if __name__ == "__main__":
    for name, p, dfc, dh in [("SC_1", 3.3e-3, 494, 1839), ("SC_3", 1.146e-2, 189, 1028), ("SC_5", 4.6e-2, 434, 3148)]:
        print(OperatingPoint(name, dfc, dh, p).describe())
    print("p_req(1839) =", required_noise(1839), " D*(p_req) =", critical_depth(required_noise(1839)))
