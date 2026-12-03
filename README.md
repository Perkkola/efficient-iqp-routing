# efficient-iqp-routing

Research project on the efficient routing of IQP (Instantaneous Quantum
Polynomial-time) circuits onto sparse superconducting topologies.

Routing a diagonal circuit onto limited connectivity inflates its depth, and
under interleaved noise a sufficiently deep IQP circuit becomes classically
simulatable. The baseline for this project is a reproduction of

> L. Placidi, E. Rinaldi, K. Fujii, C.-Y. Liu, *The Impact of Qubit Connectivity on
> Quantum Advantage in Noisy IQP Circuits*, arXiv:2604.12635v2.

## Layout

```
src/benchmark/
  topologies.py     device models FC_1, FC_2, SC_1..SC_5 (Fig. 3) and the references
                    FC, SIM_L, SIM_R, SIM_D (Fig. 6): graphs, native gate sets, 2Q-error proxies
  interactions.py   dense / sparse / local / RHG interaction patterns and the IQP circuit builder
  compile.py        compilation giving D_FC (native fully connected) and D_H (routed);
                    routers: pytket (paper) and Qiskit Sabre (VF2 exact embedding, else SabreLayout + SabreSwap)
  simulability.py   D*(p,k) = c ln(k/p)/p, margins m(H), p_req, η_H, extrapolation fits, percolation
  run_benchmark.py  driver producing results/phase.json and results/scaling.json (resumable)
  plot.py           figures into plots/ and results/table1.md (compared with the paper's Table I)
  paper_values.py   numbers quoted in the paper, for the comparison
```

## Running

```bash
uv sync
uv run python -m benchmark.run_benchmark                  # pytket router, ~15 min with 8 workers
uv run python -m benchmark.run_benchmark --router sabre   # Qiskit Sabre router
uv run python -m benchmark.plot                           # figures for the pytket results
uv run python -m benchmark.plot --router sabre            # figures for the Sabre results (_sabre suffix)
uv run python -m benchmark.plot --router swapnet          # figures for the line swap networks (_swapnet suffix)
uv run python src/swapnet_iqp.py --verify                 # fused swap network: correctness checks
uv run python src/swapnet_iqp.py                          # fused swap network, dense pattern, all devices (~10 s)
uv run python src/pair_cover_search.py --max-n 9           # exact minimum swaps for a dense layer on a line
uv run python src/pattern_swapnet.py --verify              # sparse / RHG swap networks: correctness checks
uv run python src/pattern_swapnet.py                       # sparse / RHG swap networks on all devices (~3 min)
```

`run_benchmark` compiles twenty instances per configuration for the phase
diagrams (n=32; RHG at n=90 and n=127) and ten per configuration for the
scaling study (n=4..32; RHG at n=18, 44, 90, 127). Results are cached, so a
rerun only compiles what is missing. `--instances`, `--workers`,
`--topologies` and `--patterns` restrict a run.

## Reproduction notes

Choices that the paper leaves implicit, fixed here by matching its reported numbers:

- **Circuit construction.** Hadamards, one RZZ per interaction pair in natural
  `(i, j)` order, Hadamards, measurement without a barrier, no single-qubit Z
  terms. This reproduces the fully connected baselines exactly (FC_1: 66 dense,
  36 local; SC_3: 189; SC_5: 434). Dense and local instances differ only in their
  angles, consistent with the absence of error bars on those points in Fig. 4.
- **Compilation.** Qiskit circuit → OpenQASM 2 → pytket; `DefaultMappingPass`
  (graph placement + LexiRoute) on the coupling graph, `AutoRebase` to the native
  gate set, `RemoveRedundancies`; depth is pytket's `Circuit.depth()`.
- **Second router.** `--router sabre` replaces only the placement/routing step by
  Qiskit's VF2Layout (exact subgraph embedding when one exists) falling back to
  SabreLayout, then SabreSwap, seeded per instance; the rebase and depth measure
  are unchanged. pytket's LexiRoute is erratic across topologies for the dense
  pattern (see below), so topology comparisons should be read against both routers.
- **Device graphs** were reconstructed from the paper's figure pixel by pixel.
  SC_3 is the IBM Eagle heavy-hex layout minus the two couplers absent in the
  figure (8–9 and 109–114). SC_1 is a triangular lattice (266 couplers), SC_4 a
  7×12 grid minus two qubits and three couplers, SC_5 a 4×8 brick lattice.
- **SC_4 gate set.** The paper lists {Rz, RX, ISWAP}, but its SC_4 depths
  (186 for dense n=32) are only consistent with a CX-type decomposition in pytket
  (pytket's iSWAP rebase gives ~970). The default is {Rz, Rx, CX};
  `--sc4-iswap` runs the literal variant.
- **Reference topologies** use the {Rz, SX, X, CX} gate set (not specified in the paper).
- **RHG lattice.** Qubits on the edges and faces of an Lx×Ly×Lz block of cubic cells,
  adjacent qubits interact: 1×1×1 → 18, 1×1×3 → 44, 2×2×2 → 90 (144 edges),
  2×2×3 → 127 (208 edges) qubits, matching the paper's sizes. The paper's
  edge enumeration order is unknown; the lexicographic order used here gives a
  deeper fully connected baseline (27 vs 19 layers on FC_1 at n=90).

## Baseline status

`results/table1.md` holds the reproduced Table I next to the paper's values.
Every entry agrees to within a few percent (e.g. dense n=32: SC_1 1833 vs 1839,
SC_2 3358 vs 3357, SC_4 933 vs 922, SC_5 3221 vs 3148; sparse n=32: SC_3 680 vs
679), as do the scaling efficiencies of Fig. 5 (dense n=32: SC_1 0.27, SC_2
0.15, SC_4 0.20, SC_5 0.13 vs 0.27, 0.15, 0.20, 0.14), with three exceptions:

- **SC_3 dense n=32** routes at depth ≈ 444 (2.3×) here versus 1028 (5.4×) in
  the paper, so it sits marginally below the boundary instead of crossing it.
  This is not a pytket version effect (1.33 through 2.18 give the same depth),
  and the sparse, local and RHG SC_3 depths do agree.
- **RHG** fully connected baselines are deeper (27 vs 19 at n=90) because the
  paper's edge enumeration order is unknown, which lowers the measured
  inflation factors (8.9× vs 11.5× on SC_3 at n=90).
- **FC_2** depths are ~5 layers shallower (74 vs 79 dense) because the current
  pytket GPI/GPI2 decomposition of the Hadamard layers differs.

The qualitative picture of the paper is reproduced: routing moves SC_2 and
SC_4 (dense), SC_2, SC_3 and SC_4 (sparse) and SC_3 (RHG) across the sufficient
simulation boundary, SC_1 stays just below it, SC_5 is simulatable already at
its fully connected baseline, and the local pattern incurs no routing overhead.

### pytket vs Sabre

`results/table1_sabre.md` and `plots/fig6_router_comparison.png` hold the same
experiment with the Sabre router (means ± 1 sd over twenty seeds). Routed
depths D_H at n=32 (RHG at n=90), pytket / Sabre:

| | SC_1 | SC_2 | SC_3 | SC_4 | SC_5 |
|---|---|---|---|---|---|
| dense | 1833 / 2028 | 3358 / 2148 | 444 / 674 | 933 / 724 | 3221 / 2440 |
| sparse | 1326 / 1118 | 1428 / 1222 | 680 / 505 | 550 / 433 | 1794 / 1490 |
| local | 255 / 255 | 255 / 255 | 99 / 99 | 99 / 99 | 254 / 254 |
| RHG | 689 / 744 | — | 638 / 336 | — | — |

Sabre's results vary smoothly across topologies, whereas pytket's LexiRoute
happens to find a swap-network-like schedule for the dense pattern on SC_3
(and on nothing else), which is why SC_3 dense looks anomalously good under
pytket. The dense pattern in natural pair order is exactly what an odd-even
transposition network realises on a line, so with Sabre the 1D references
(SIM_L, SIM_R: η ≈ 0.41) actually beat every 2D device (η = 0.18–0.29) on it;
the grid's extra couplers buy nothing for that circuit. Three classifications
depend on the router: under Sabre, SC_3 dense crosses the boundary (674 vs
D* ≈ 450, as in the paper), SC_1 dense edges just across it (2028 vs 1942,
margin −86 at one standard deviation of ±158) and SC_3 at RHG n=90 stays
below it (336 vs 450, the paper has it crossing); everything else agrees.

## Phase two: fused swap network (`src/swapnet_iqp.py`)

The dense pattern is routed onto a line of physical qubits (a simple path found
in the device graph) with the odd-even transposition network. Each adjacent
transposition carries the ZZ rotation of the pair it swaps, as
`CX(a,b) Rz_b(θ) CX(b,a) CX(a,b)`, three CX for SWAP·ZZ(θ) instead of five for
the two gates separately. Every pair meets exactly once, so the layer costs
3·n(n−1)/2 CX in n two-qubit rounds, and the final reversal is absorbed into
the measurement wiring. Depths use the same pytket rebase as the baseline.
`results/swapnet.json` holds one instance per size (the depth does not depend
on the angles). Dense, n=32:

| | SC_1 | SC_2 | SC_3 | SC_4 | SC_5 |
|---|---|---|---|---|---|
| D_FC (paper's natural order) | 495 | 495 | 189 | 189 | 434 |
| D_FC, round-robin order | 315 | 315 | 99 | 99 | 254 |
| swap network D_H | 327 | 327 | 134 | 134 | 420 |
| pytket / Sabre D_H | 1833 / 2028 | 3358 / 2148 | 444 / 674 | 933 / 724 | 3221 / 2440 |
| D* | 1942 | 968 | 450 | 239 | 82 |

The swap network is 3–10× shallower than either router and sits *below* the
paper's D_FC on every device: the paper's fully connected reference applies the
ZZ gates in natural (i<j) order, which takes 2n−3 ZZ layers, whereas a
round-robin schedule of K_n takes n−1 and the swap network n. Measured against
the round-robin reference the routing overhead of a line is 4% (SC_1/SC_2),
35% (SC_3/SC_4) and 65% (SC_5, where the ECR rebase of the CX chains carries
extra single-qubit layers). With it, SC_1–SC_4 all land below D* for dense
n=32; only SC_5 stays in the simulable regime, and it does so even at its
fully connected depth. The swap count of the network is also essentially optimal for a line:
`src/pair_cover_search.py` shows by exact search that any sequence of adjacent
transpositions in which every pair meets needs at least m − (n−1) swaps
(n ≤ 9), so only the n−1 initially adjacent pairs can be had without one. The
ideas tried for pushing below 3 CX per pair are recorded in `BACKLOG.md`.

### Sparse and RHG patterns (`src/pattern_swapnet.py`)

For an arbitrary edge set the same line and the same odd-even network are used,
under an initial labelling chosen by simulated annealing so that every edge
meets as early as possible, and stopped as soon as the last edge is covered.
The annealing minimises a soft maximum of the meeting rounds M[w(a)][w(b)] over
the edges, where M is the network's meeting-round table; swaps on edges carry
the ZZ, bare swaps between two qubits with no uncovered partner are dropped,
and edges adjacent at the start on the wrong parity get a standalone ZZ before
round 1 (otherwise the network pulls them apart). Circuits are verified against
the ideal unitary (n=7) and output distribution (n=18).
`results/swapnet_patterns.json` holds three instances per sparse size and one
per RHG size. Depths at n=32 (sparse) and n=90 (RHG):

| sparse n=32 | SC_1 | SC_2 | SC_3 | SC_4 | SC_5 |
|---|---|---|---|---|---|
| D_FC (natural order) | 345 | 345 | 133 | 133 | 309 |
| swap network | **273** | **273** | **110** | **110** | **332** |
| pytket / Sabre | 1331 / 1132 | 1481 / 1237 | 659 / 496 | 554 / 425 | 1734 / 1456 |
| D* | 1942 | 968 | 450 | 239 | 82 |

| RHG n=90 | SC_1 | SC_3 |
|---|---|---|
| D_FC | 191 | 72 |
| swap network | **347** | **126** |
| pytket / Sabre | 689 / 759 | 638 / 350 |
| D* | 1942 | 450 |

The network is 4–5× shallower than the routers on the sparse graphs and
2.8–5× on RHG. It still needs 28 of 32 rounds for a 40% random graph (37 of 90
for RHG at n=90): the pairs the odd-even network meets early form a
near-bipartite band, and a random graph is far from fitting into it. An exact
VF2 embedding check (since removed) found the annealed labelling optimal up to
n=12 and within one round of optimal at n=14–18, so the gap to the true optimum
of this network is small; the gap to the degree lower bound (16–18 rounds for
sparse n=32, 4 for RHG) is the room left for other networks. All sparse and
RHG points on SC_1–SC_4 end below D*. RHG at n=127 cannot be placed on a line
in SC_3 at all: the heavy-hex graph is bipartite with colour classes of 54 and
73 qubits, so its longest path has at most 109 qubits.

### The paper's figures with the swap networks (`plot.py --router swapnet`)

`plots/fig4_phase_diagrams_swapnet.png`, `plots/fig5_efficiency_swapnet.png`
and `results/table1_swapnet.md` redraw Fig. 4, Fig. 5 and Table I with the
line swap networks in place of the routers (dense: `swapnet.json`, sparse and
RHG: `swapnet_patterns.json`, local: `swapnet_local.json`; the fully connected
devices are routing-free and taken from the pytket run).
`plots/fig6_router_comparison.png` puts pytket, Sabre and the swap network
side by side against the paper's Table I. Against the paper:

* Table I: the paper's routed depths at n=32 are 3.7–7.3× D_FC (dense),
  3.7–6.0× (sparse) and 5.3–11.5× (RHG, n=90). With the swap networks they are
  0.7–1.0× (dense), 0.8–1.1× (sparse) and 1.7× (RHG). On the local pattern all
  methods agree with the paper (no routing needed).
* Fig. 4: every device except SC_5 sits well below D* on every pattern,
  including SC_3 dense (134 vs 450) and SC_3 RHG n=90 (119 vs 450), which the
  paper places in the simulatable regime. SC_5 stays simulatable, as it is at
  its fully connected depth already (p = 4.6e-2 gives D* ≈ 82).
* Fig. 5: η_H = D_FC/D_H no longer decays with n. For dense and sparse it
  rises above 1 and saturates (≈1.3–1.5 on the CZ and CX devices), because
  the paper's D_FC applies the gates in natural order (2n−3 ZZ layers) while
  the network needs n rounds; for RHG it falls from 1.2 at n=18 to 0.6 at
  n=90 as the lattice's 3D structure costs more rounds on a line. The paper's
  exponential and power-law extrapolations are not drawn for this set.
* The dense and local numbers are deterministic (depth does not depend on the
  angles); sparse points average three instances, RHG one.
