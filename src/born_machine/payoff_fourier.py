"""Can a call-option expectation under an IQP distribution be estimated classically?

An IQP circuit  H^n . D . H^n |0>  with  D = exp(i sum_j theta_j Z_{g_j})  has
parity expectations that are cheap to estimate without a quantum computer:

    <Z_s> = E_z[ cos( 2 * sum_{j : |g_j & s| odd} theta_j * (-1)^{g_j . z} ) ],   z uniform.

Any payoff f on bitstrings has a Walsh expansion  f = sum_s fhat(s) (-1)^{s.x},  so

    E_p[f] = sum_s fhat(s) <Z_s>

can be estimated by sampling s with probability |fhat(s)| / L1 and one z per s.
The estimator is unbiased with single-sample standard deviation at most
L1 = sum_s |fhat(s)|.  The question is how large L1 is for a call payoff

    f(x) = max(x - K, 0) / 2^n,      x = sum_j 2^j x_j.

This script
  1. computes L1 exactly (Walsh-Hadamard transform) for n up to 20,
  2. builds an explicit expansion of the payoff with total weight <= 2 that can
     be sampled without ever writing down 2^n numbers,
  3. checks the classical estimator against an exact simulation of the circuit
     and compares its variance with that of averaging samples from the device,
  4. runs the estimator at sizes far beyond exact simulation.

Run:  uv run python -m born_machine.payoff_fourier
"""
from __future__ import annotations

import argparse
import time

import numpy as np


# ---------------------------------------------------------------- payoff ----
def call_payoff(n: int, K: int) -> np.ndarray:
    x = np.arange(1 << n, dtype=np.float64)
    return np.maximum(x - K, 0.0) / (1 << n)


def wht(a: np.ndarray) -> np.ndarray:
    """Unnormalised Walsh-Hadamard transform, out[s] = sum_x (-1)^{s.x} a[x]."""
    a = a.copy()
    n = a.size.bit_length() - 1
    for j in range(n):
        a = a.reshape(-1, 2, 1 << j)
        lo, hi = a[:, 0, :].copy(), a[:, 1, :].copy()
        a[:, 0, :], a[:, 1, :] = lo + hi, lo - hi
    return a.reshape(-1)


def walsh_l1_exact(n: int, K: int) -> float:
    return float(np.abs(wht(call_payoff(n, K))).sum() / (1 << n))


class CallExpansion:
    """Explicit signed expansion of max(x-K,0)/2^n into parities.

    x > K' (K' = K-1) exactly when, at the highest bit i where they differ,
    x_i = 1 and K'_i = 0.  On that event  x - K = c_i + sum_{j<i} 2^j x_j  with
    c_i = 2^i - 1 - (K' mod 2^i).  So

        payoff = sum_{i : K'_i = 0}  T_i(x) * (c_i + sum_{j<i} 2^j x_j),
        T_i    = x_i * prod_{j>i} [x_j = K'_j].

    T_i is a product of (1 +- z_j)/2 factors: 2^m parities of weight 2^-m each.
    The bracket is  a_i - sum_{j<i} 2^(j-1) z_j  with  a_i = c_i + (2^i-1)/2.
    Term i therefore has total weight  w_i = c_i + 2^i - 1 <= 2^(i+1).
    """

    def __init__(self, n: int, K: int):
        self.n, self.K = n, K
        if K <= 0:                      # payoff = x: one term with an empty AND
            idx, c = [n], [0.0]
            self.kbits = np.zeros(n, dtype=np.int64)
        else:
            Kp = K - 1
            self.kbits = np.array([(Kp >> j) & 1 for j in range(n)], dtype=np.int64)
            idx = [i for i in range(n) if not (Kp >> i) & 1]
            c = [float((1 << i) - 1 - (Kp & ((1 << i) - 1))) for i in idx]
        self.idx = np.array(idx, dtype=np.int64)
        self.c = np.array(c)
        self.half = np.array([((1 << int(i)) - 1) / 2.0 for i in idx])   # sum_{j<i} 2^(j-1)
        self.a = self.c + self.half
        self.w = self.a + self.half
        self.scale = float(2.0 ** n)
        self.weight = float(self.w.sum() / self.scale)       # upper bound on L1

    def sample(self, B: int, rng: np.random.Generator):
        """B random parities s (B x n, 0/1) and signs; E[sign * weight * Z_s] = payoff."""
        n = self.n
        if self.w.sum() == 0:           # payoff is identically zero (K >= 2^n - 1)
            return np.zeros((B, n), dtype=np.int64), np.zeros(B, dtype=np.int64)
        t = rng.choice(len(self.idx), size=B, p=self.w / self.w.sum())
        i = self.idx[t]
        cols = np.arange(n)[None, :]
        S = rng.integers(0, 2, size=(B, n), dtype=np.int64)
        S &= (cols >= i[:, None]).astype(np.int64)            # AND part lives on bits >= i
        neg = (cols == i[:, None]) | ((cols > i[:, None]) & (self.kbits[None, :] == 1))
        sign = 1 - 2 * ((S & neg).sum(axis=1) & 1)
        u = rng.random(B) * self.w[t]
        low = u >= self.a[t]                                   # pick a low bit instead of the constant
        v = np.where(low, u - self.a[t], 0.0)
        j = np.floor(np.log2(2.0 * v + 1.0)).astype(np.int64)
        j = np.minimum(j, np.maximum(i - 1, 0))
        rows = np.nonzero(low)[0]
        S[rows, j[rows]] = 1
        sign[rows] *= -1
        return S, sign


# --------------------------------------------------------------- circuit ----
def iqp_generators(n: int, kind: str, sigma: float, rng: np.random.Generator):
    """Generator matrix G (m x n, 0/1) and angles theta for D = exp(i sum theta_j Z_gj)."""
    rows = [np.eye(n, dtype=np.int64)]
    if kind == "dense":
        pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]
    elif kind == "sparse":                       # Erdos-Renyi with p = 2 ln n / n
        p = min(1.0, 2.0 * np.log(n) / n)
        pairs = [(a, b) for a in range(n) for b in range(a + 1, n) if rng.random() < p]
    elif kind == "product":
        pairs = []
    else:
        raise ValueError(kind)
    if pairs:
        P = np.zeros((len(pairs), n), dtype=np.int64)
        for r, (a, b) in enumerate(pairs):
            P[r, a] = P[r, b] = 1
        rows.append(P)
    G = np.concatenate(rows)
    if sigma == float("inf"):
        theta = rng.uniform(0, 2 * np.pi, size=len(G))
    else:
        theta = rng.normal(0, sigma, size=len(G))
    return G, theta


def exact_distribution(G: np.ndarray, theta: np.ndarray) -> np.ndarray:
    n = G.shape[1]
    z = np.arange(1 << n)
    phi = np.zeros(1 << n)
    for g, th in zip(G, theta):
        mask = int(sum(1 << j for j in range(n) if g[j]))
        par = np.zeros(1 << n, dtype=np.int64)
        m = z & mask
        while m.any():
            par ^= m & 1
            m >>= 1
        phi += th * (1 - 2 * par)
    amp = wht(np.exp(1j * phi)) / (1 << n)
    p = np.abs(amp) ** 2
    return p / p.sum()


def classical_samples(G, theta, exp: CallExpansion, B: int, rng, chunk: int = 20000) -> np.ndarray:
    """B independent unbiased single-sample estimates of E_p[payoff], no quantum device."""
    out = np.empty(B)
    Gt = G.T.astype(np.float32)
    th = theta.astype(np.float64)
    for lo in range(0, B, chunk):
        b = min(chunk, B - lo)
        S, sign = exp.sample(b, rng)
        Z = rng.integers(0, 2, size=(b, G.shape[1]))
        odd = (S.astype(np.float32) @ Gt).astype(np.int64) & 1
        par = (Z.astype(np.float32) @ Gt).astype(np.int64) & 1
        arg = 2.0 * ((odd * (1 - 2 * par)) @ th)
        out[lo:lo + b] = exp.weight * sign * np.cos(arg)
    return out


# ----------------------------------------------------------- experiments ----
def experiment_l1(max_n: int):
    print("1. Walsh L1 norm of the call payoff max(x-K,0)/2^n")
    print("   (exact by transform; 'bound' is the weight of the explicit expansion)\n")
    print(f"   {'n':>3} {'K=2^n/4':>18} {'K=2^n/2':>18} {'K=3*2^n/4':>18} {'max over K':>18}")
    print(f"   {'':>3} {'exact / bound':>18} {'exact / bound':>18} {'exact / bound':>18} {'exact / bound':>18}")
    for n in range(4, max_n + 1, 2):
        N = 1 << n
        cells = []
        for K in (N // 4, N // 2, 3 * N // 4):
            cells.append(f"{walsh_l1_exact(n, K):.3f} / {CallExpansion(n, K).weight:.3f}")
        if n <= 12:
            ks = range(N)
            best = max(ks, key=lambda K: walsh_l1_exact(n, K))
            cells.append(f"{walsh_l1_exact(n, best):.3f} / {max(CallExpansion(n, K).weight for K in ks):.3f}")
        else:
            cells.append("-")
        print(f"   {n:>3} " + " ".join(f"{c:>18}" for c in cells))
    print()


def experiment_check(n: int, B: int, seed: int):
    print(f"2. Classical estimator against exact simulation, n = {n}, {B} samples per estimate")
    print("   sd_cl = single-sample std of the classical estimator")
    print("   sd_q  = single-sample std when averaging the payoff over device samples")
    print("   overhead = (sd_cl / sd_q)^2 = classical samples per device sample for equal error\n")
    hdr = (f"   {'circuit':<22} {'strike':<10} {'exact E[f]':>11} {'classical':>11} {'err/se':>7} "
           f"{'sd_cl':>7} {'sd_q':>7} {'overhead':>9} {'uniform E[f]':>13}")
    print(hdr)
    rng = np.random.default_rng(seed)
    x = np.arange(1 << n)
    for kind, sigma, label in (("dense", 0.08, "dense, small angles"),
                               ("dense", 0.2, "dense, medium angles"),
                               ("sparse", 0.5, "sparse ER, sigma 0.5"),
                               ("dense", float("inf"), "dense, random angles")):
        G, theta = iqp_generators(n, kind, sigma, rng)
        p = exact_distribution(G, theta)
        cdf = np.cumsum(p)
        for q in (0.5, 0.9, 0.99):
            K = int(np.searchsorted(cdf, q))
            f = call_payoff(n, K)
            exact = float(p @ f)
            sd_q = float(np.sqrt(p @ f ** 2 - exact ** 2))
            est = classical_samples(G, theta, CallExpansion(n, K), B, rng)
            mean, sd = est.mean(), est.std(ddof=1)
            se = sd / np.sqrt(B)
            print(f"   {label:<22} {'q=' + str(q):<10} {exact:>11.6f} {mean:>11.6f} {(mean - exact) / se:>7.2f} "
                  f"{sd:>7.4f} {sd_q:>7.4f} {(sd / sd_q) ** 2:>9.1f} {f.mean():>13.6f}")
    print()


def product_exact(theta: np.ndarray, exp: CallExpansion) -> float:
    """Exact E[payoff] when the circuit has single-qubit gates only (independent bits)."""
    n = exp.n
    p1 = np.sin(theta[:n]) ** 2
    pow2 = np.array([2.0 ** j for j in range(n)])
    total = 0.0
    for i, c in zip(exp.idx, exp.c):
        i = int(i)
        prob = 1.0 if i == n else p1[i]
        for j in range(i + 1, n):
            prob *= p1[j] if exp.kbits[j] else 1 - p1[j]
        total += prob * (c + float(pow2[:i] @ p1[:i]))
    return total / exp.scale


def experiment_scale(B: int, seed: int):
    print(f"3. Beyond exact simulation ({B} samples per estimate)")
    print("   product circuits have a closed form, so the estimator can still be checked;")
    print("   for the dense circuits there is nothing to compare against\n")
    print(f"   {'n':>4} {'circuit':<10} {'gates':>6} {'bound':>7} {'classical':>11} {'+- se':>9} {'exact':>11} {'seconds':>8}")
    rng = np.random.default_rng(seed)
    for n in (32, 64, 100, 200):
        K = (1 << n) // 2 + (1 << n) // 8
        exp = CallExpansion(n, K)
        for kind in ("product", "dense"):
            G, theta = iqp_generators(n, kind, 0.6 if kind == "product" else 0.6 / np.sqrt(n), rng)
            t0 = time.time()
            est = classical_samples(G, theta, exp, B, rng, chunk=5000)
            dt = time.time() - t0
            exact = f"{product_exact(theta, exp):.6f}" if kind == "product" else "-"
            print(f"   {n:>4} {kind:<10} {len(G):>6} {exp.weight:>7.3f} {est.mean():>11.6f} "
                  f"{est.std(ddof=1) / np.sqrt(B):>9.6f} {exact:>11} {dt:>8.1f}")
    print()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n", type=int, default=16, help="qubits for the exact comparison")
    ap.add_argument("--samples", type=int, default=400000)
    ap.add_argument("--max-n", type=int, default=20, help="largest n for the exact L1 table")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    experiment_l1(args.max_n)
    experiment_check(args.n, args.samples, args.seed)
    experiment_scale(100000, args.seed)


if __name__ == "__main__":
    main()
