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
                    routers: pytket (paper) and Qiskit Sabre (VF2 exact embedding, else SabreLayout + SabreSwap);
                    every circuit measured in two depth conventions (gate_metrics: paper, weighted)
  simulability.py   D*(p,k) = c ln(k/p)/p, margins m(H), p_req, η_H, extrapolation fits, percolation
  run_benchmark.py  driver producing results/phase.json and results/scaling.json (resumable)
  plot.py           figures into plots/ (a folder each for Fig. 4 and Fig. 5, one file per method and
                    convention) and results/table1*.md (compared with the paper's Table I)
  paper_values.py   numbers quoted in the paper, for the comparison
src/swapnet/
  swapnet_iqp.py    fused odd-even swap network for the dense pattern (phase two)
  pattern_swapnet.py  the same network, searched labelling and truncation, for sparse / RHG / local
  triangle_network.py   triangle-rule pair network: the odd-even network on pair-holding wires (2 CNOTs per ZZ),
                        without bootstrap (the start of an IQP circuit is free)
  labelling.py          labelling search for both networks: threshold cost, many chains
  pair_cover_search.py  exact minimum swaps for a dense layer on a line
src/phase_polynomial/
  common.py         parity matrices, F2 tracking, the free basis transform, placement, routing, depth
  uc_routing.py     UC-gate routing (Perkkola et al.) for k=2 phase polynomials + the comparison driver
src/utils/
  gray_synth.py     all-to-all GraySynth (Amy, Azimzadeh, Mosca; from Qiskit)
  aa_gray_synth.py  architecture-aware GraySynth (Meijer-van de Griend, Duncan)
src/experiments/    side experiments, each a module with its own results/ file (see "Running")
articles/           the papers this work builds on
BACKLOG.md          routing ideas, with the status of each
```

## Running

```bash
uv sync
uv run python -m benchmark.run_benchmark                  # pytket router (two placements per circuit), ~50 min with 8 workers
uv run python -m benchmark.run_benchmark --router sabre   # Qiskit Sabre router, ~3 min
uv run python -m benchmark.plot                           # every figure: four methods, two depth conventions
uv run python -m benchmark.plot --methods pair --conventions weighted --skip-static   # one method, one convention
uv run python -m swapnet.swapnet_iqp --verify                 # fused swap network: correctness checks
uv run python -m swapnet.swapnet_iqp                          # fused swap network, dense pattern, all devices (~10 s)
uv run python -m swapnet.pair_cover_search --max-n 9           # exact minimum swaps for a dense layer on a line
uv run python -m swapnet.pattern_swapnet --verify              # sparse / RHG swap networks: correctness checks
uv run python -m swapnet.pattern_swapnet                       # sparse / RHG swap networks on all devices, searched labelling (~16 min)
uv run python -m swapnet.pattern_swapnet --patterns local --out src/benchmark/results/swapnet_local.json
uv run python -m swapnet.pattern_swapnet --softmax             # the older soft-maximum labelling -> swapnet_patterns_softmax.json
uv run python -m swapnet.triangle_network --verify             # triangle-rule pair network: correctness checks
uv run python -m swapnet.triangle_network                      # pair network without bootstrap on all devices (~18 min)
uv run python -m swapnet.triangle_network --bootstrap          # the network with bootstrap and the older labelling -> triangle_bootstrap.json
uv run python -m swapnet.exact_line                            # all CNOT-optimal line schedules n=4..7, drawn to src/benchmark/circuits/
uv run python -m phase_polynomial.uc_routing --verify          # phase-polynomial methods: correctness checks
uv run python -m phase_polynomial.uc_routing                   # phase-polynomial methods on all devices
uv run python -m phase_polynomial.uc_routing --draw 4 --patterns dense --topologies SC_3   # draw every method's circuit (plots/pp_*.png)
uv run python -m born_machine.payoff_fourier                   # call-option expectation of an IQP model without a quantum device (~30 s)
uv run python -m experiments.term_dropping                     # approximation by dropping weak ZZ terms: gates saved vs error (~2 min)
uv run python -m experiments.ladder_finish                     # cut the pair network early, finish late terms with CNOT ladders (~15 s)
uv run python -m experiments.ladder_finish --aware --max-cut 25   # the same with a labelling annealed for each cut (~3 min)
uv run python -m experiments.labelling_compare                 # old vs new labelling for the swap and pair networks, on the devices (~13 min)
uv run python -m experiments.free_pairs                        # pair network with alternating layer order (left-movers' free pairs) (~15 min)
uv run python -m experiments.merged_compile                    # all methods recompiled with single-qubit merging; two-qubit depth, gate counts (~12 min)
uv run python -m experiments.merged_compile --only networks    # the same, keeping the stored router records (~1 min)
uv run python -m experiments.fidelity_compare                  # all methods in two-qubit depth, weighted depth and estimated fidelity (reads the benchmark results)
uv run python -m experiments.free_start --verify               # pair network without its bootstrap: correctness checks
uv run python -m experiments.free_start --layers               # the same: abstract CNOT layers and counts, dense pattern
uv run python -m experiments.free_start --variants             # ghost position, swap parity, layer order: nothing below 2n−2 (~8 min)
uv run python -m experiments.free_start_exact --sizes 4 5 6    # exact minimum depth over all tree-shaped starting labellings (~1.5 min)
uv run python -m experiments.free_start_exact --sizes 4 5 --shape all --max-depth 4   # every invertible labelling, n ≤ 5 (~1 min)
uv run python -m experiments.free_start_exact --sizes 7 --shape collector --time-limit 900   # n=7 at depth 9 from the collector labellings (~35 min)
uv run python -m experiments.free_start_exact --draw                 # one minimum-depth circuit for n = 4, 5, 6 (results/free_start_min_n*.png)
uv run python -m experiments.klaver_compare --verify           # Klaver et al., Fig. 4(a), rebuilt and compared gate by gate with the pair network
uv run python -m experiments.klaver_compare                    # CNOTs / layers: paper, pipeline, one qubit as reference
uv run python -m experiments.klaver_compare --devices          # the same circuits on the devices, two Rz placements (~1 min)
uv run python -m experiments.klaver_compare --rz               # Rz placement on the stored sparse and RHG rows (~1 min)
uv run python -m experiments.klaver_compare --draw             # results/klaver_compare_n5.png
uv run python -m experiments.sidings                           # a qubit parked next to the line (T-shaped device, no path through all qubits)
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
- **Compilation.** Qiskit circuit → OpenQASM 2 → pytket; placement + LexiRoute
  on the coupling graph, `AutoRebase` to the native gate set,
  `RemoveRedundancies`; depth is pytket's `Circuit.depth()`. The paper uses
  `DefaultMappingPass`, which places with `GraphPlacement` under a one-second
  budget and silently falls back to `LinePlacement` when the search does not
  finish, so its result depends on the machine load. The benchmark therefore
  routes every circuit from both placements explicitly (the graph search with
  a budget it always meets) and keeps the shallower result; each record names
  the placement that won.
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
With graph placement alone, the paper's setup, every entry agrees to within a
few percent (dense n=32: SC_1 1833 vs 1839, SC_2 3358 vs 3357, SC_3 1028 vs
1028, SC_4 933 vs 922, SC_5 3143 vs 3148; sparse n=32: SC_3 659 vs 679). The
stored benchmark keeps the better of graph and line placement per circuit,
which is never worse and lowers some entries well below the paper's: dense
n=32 SC_2 2537, SC_3 444, SC_4 808; RHG n=90 SC_1 689 (graph placement alone:
1015). The efficiencies of Fig. 5 are then at or above the paper's (dense
n=32: SC_1 0.27, SC_2 0.20, SC_4 0.23, SC_5 0.14 vs 0.27, 0.15, 0.20, 0.14).
Remaining differences:

- **SC_3 dense n=32** routes at depth 444 (2.3×) here versus 1028 (5.4×) in
  the paper, so it sits marginally below the boundary instead of crossing it.
  Graph placement gives exactly the paper's 1028; the 444 comes from line
  placement, from which LexiRoute finds a swap-network-like schedule. (An
  earlier version of this benchmark got 444 by accident: eight jobs at once
  made the graph search time out, and pytket fell back to the line.)
- **RHG** fully connected baselines are deeper (27 vs 19 at n=90) because the
  paper's edge enumeration order is unknown, which lowers the measured
  inflation factors (7.3× vs 11.5× on SC_3 at n=90).
- **FC_2** depths are ~5 layers shallower (74 vs 79 dense) because the current
  pytket GPI/GPI2 decomposition of the Hadamard layers differs.

The qualitative picture of the paper is reproduced: routing moves SC_2 and
SC_4 (dense), SC_2, SC_3 and SC_4 (sparse) and SC_3 (RHG) across the sufficient
simulation boundary, SC_1 stays just below it, SC_5 is simulatable already at
its fully connected baseline, and the local pattern incurs no routing overhead.

### pytket vs Sabre

`results/table1_sabre.md` and `plots/fig6_router_comparison_paper.png` hold the same
experiment with the Sabre router (means ± 1 sd over twenty seeds). Routed
depths D_H at n=32 (RHG at n=90), pytket / Sabre:

| | SC_1 | SC_2 | SC_3 | SC_4 | SC_5 |
|---|---|---|---|---|---|
| dense | 1833 / 2028 | 2537 / 2148 | 444 / 674 | 808 / 724 | 3143 / 2440 |
| sparse | 1242 / 1118 | 1365 / 1222 | 628 / 505 | 490 / 433 | 1683 / 1490 |
| local | 255 / 255 | 255 / 255 | 99 / 99 | 99 / 99 | 254 / 254 |
| RHG | 689 / 744 | — | 524 / 336 | — | — |

Sabre's results vary smoothly across topologies, whereas pytket's LexiRoute
happens to find a swap-network-like schedule for the dense pattern on SC_3
(from the line placement, and on nothing else), which is why SC_3 dense looks
anomalously good under pytket. The dense pattern in natural pair order is exactly what an odd-even
transposition network realises on a line, so with Sabre the 1D references
(SIM_L, SIM_R: η ≈ 0.41) actually beat every 2D device (η = 0.18–0.29) on it;
the grid's extra couplers buy nothing for that circuit. Three classifications
depend on the router: under Sabre, SC_3 dense crosses the boundary (674 vs
D* ≈ 450, as in the paper), SC_1 dense edges just across it (2028 vs 1942,
margin −86 at one standard deviation of ±158) and SC_3 at RHG n=90 stays
below it (336 vs 450, the paper has it crossing); everything else agrees.

## Phase two: fused swap network (`src/swapnet/swapnet_iqp.py`)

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
| pytket / Sabre D_H | 1833 / 2028 | 2537 / 2148 | 444 / 674 | 808 / 724 | 3143 / 2440 |
| D* | 1942 | 968 | 450 | 239 | 82 |

The swap network is 3–8× shallower than either router and sits *below* the
paper's D_FC on every device: the paper's fully connected reference applies the
ZZ gates in natural (i<j) order, which takes 2n−3 ZZ layers, whereas a
round-robin schedule of K_n takes n−1 and the swap network n. Measured against
the round-robin reference the routing overhead of a line is 4% (SC_1/SC_2),
35% (SC_3/SC_4) and 65% (SC_5, where the ECR rebase of the CX chains carries
extra single-qubit layers). With it, SC_1–SC_4 all land below D* for dense
n=32; only SC_5 stays in the simulable regime, and it does so even at its
fully connected depth. The swap count of the network is also essentially optimal for a line:
`src/swapnet/pair_cover_search.py` shows by exact search that any sequence of adjacent
transpositions in which every pair meets needs at least m − (n−1) swaps
(n ≤ 9), so only the n−1 initially adjacent pairs can be had without one. The
ideas tried for pushing below 3 CX per pair are recorded in `BACKLOG.md`.

### Sparse and RHG patterns (`src/swapnet/pattern_swapnet.py`, `src/swapnet/labelling.py`)

For an arbitrary edge set the same line and the same odd-even network are used,
under an initial labelling chosen so that every edge meets as early as possible,
and stopped as soon as the last edge is covered. Swaps on edges carry the ZZ,
bare swaps between two qubits with no uncovered partner are dropped, and edges
adjacent at the start on the wrong parity get a standalone ZZ before round 1
(otherwise the network pulls them apart). Circuits are verified against the
ideal unitary (n=7) and output distribution (n=12, 18).

The labelling comes from the search of `labelling.py`. For a target round R an
edge that meets later than R is *late*, and simulated annealing (a move
exchanges two qubits) minimises a cost that is zero exactly when no edge is
late. The target is lowered one round at a time, each anneal starting from the
previous labelling, until eight targets in a row cannot be met. Twenty such
chains run from the identity, a reverse Cuthill-McKee order and random orders,
and the shortest network is kept. The first version annealed a soft maximum of
the meeting rounds instead (`--softmax`, `results/swapnet_patterns_softmax.json`).
For this network the two are close on the sparse pattern (1153 → 1125 CNOTs at
n=32) and the search is better on RHG (4093 → 3485 CNOTs at n=90, 9490 → 7057
at n=127). The search is noisy, though: at RHG n=90 its twenty chains end
between 3485 and 5046 CNOTs, forty chains with another seed gave 3341, and the
run of `experiments.labelling_compare` 2995.

`results/swapnet_patterns.json` holds three instances per sparse size and one
per RHG size, `swapnet_local.json` the local pattern. Depths at n=32 (sparse)
and n=90 (RHG), paper convention:

| sparse n=32 | SC_1 | SC_2 | SC_3 | SC_4 | SC_5 |
|---|---|---|---|---|---|
| D_FC (natural order) | 345 | 345 | 133 | 133 | 309 |
| swap network | **257** | **257** | **104** | **104** | 319 |
| pytket / Sabre | 1242 / 1118 | 1365 / 1222 | 628 / 505 | 490 / 433 | 1683 / 1490 |
| D* | 1942 | 968 | 450 | 239 | 82 |

| RHG n=90 | SC_1 | SC_3 |
|---|---|---|
| D_FC | 191 | 72 |
| swap network | **312** | **115** |
| pytket / Sabre | 689 / 744 | 524 / 336 |
| D* | 1942 | 450 |

The network is 4–6× shallower than the routers on the sparse graphs and
2–4.5× on RHG. It still needs about 24 of 32 swap rounds for a 40% random
graph (31 of 90 for RHG at n=90): the pairs the odd-even network meets early
form a near-bipartite band, and a random graph is far from fitting into it. An
exact VF2 embedding check (since removed) found the soft-maximum labelling
optimal up to n=12 and within one round of optimal at n=14–18, so the gap to
the true optimum of this network is small for the sparse pattern; the gap to
the degree lower bound (16–18 rounds for sparse n=32, 4 for RHG) is the room
left for other networks. All sparse and RHG points on SC_1–SC_4 end below D*.
RHG at n=127 cannot be placed on a line in SC_3 at all: the heavy-hex graph is
bipartite with colour classes of 54 and 73 qubits, so its longest path has at
most 109 qubits.

### The paper's figures for all four methods, in two depth conventions (`src/benchmark/plot.py`)

`plot.py` draws Fig. 4 and Fig. 5 once per method (pytket, sabre, swapnet,
pair) and per depth convention:

    plots/fig4_phase_diagrams/<method>_<convention>.png      operating points against D*(p, k)
    plots/fig4_phase_diagrams/all_methods_<convention>.png   the routed depth of all four methods in one diagram
    plots/fig5_efficiency/<method>_<convention>.png          η_H = D_FC/D_H against n
    plots/fig6_router_comparison_<convention>.png            routed depth per method and device
    plots/fig6_gate_errors.png                               expected number of gate errors per method and device

`results/table1[_<method>][_weighted].md` are the matching versions of Table I,
with the regime of every operating point. The fully connected devices are
routing-free and are taken from the pytket run for every method. All depth
axes are logarithmic, because the methods span from 5 to 3000.

The two conventions (`compile.py`, `gate_metrics`; every stored record has
both):

* **paper**: the compile step of the paper, rebase to the native gates and
  remove redundancies. Depth counts every native gate as one layer and is
  compared with D*(p) for p the two-qubit error.
* **weighted**: neighbouring single-qubit gates are merged first. The depth is
  then the longest chain of gates in which a two-qubit gate counts 1, a
  physical single-qubit gate counts e1/e2 (its error in units of the two-qubit
  error) and Rz counts nothing (a change of frame). It is compared with the
  same D*(e2). Only gate errors enter. e1/e2 is 0.11, 0.27, 0.025, 0.07 and
  0.1 for SC_1..SC_5, 0.04 and 0.05 for FC_1 and FC_2 and 0.1 for the
  reference graphs, from the published single-qubit errors in `topologies.py`.

A weighted depth is close to the two-qubit depth. For the dense pattern at
n=32 the routers go from 444–3143 (paper) to 310–992 (weighted), the swap
network from 134–420 to 96–122 and the pair network from 99–252 to 62–74.

What the figures show:

* **Fig. 4, paper convention.** The routers reproduce the paper (see "Baseline
  status"). The swap network puts every device except SC_5 below D* on every
  pattern. The pair network is below its own fully connected baseline on every
  device and pattern (0.5–0.6× for dense and sparse, 0.7–0.8× for RHG) and
  below D* everywhere except for dense and sparse on SC_5 (252 and 194 against
  82).
* **Fig. 4, weighted convention.** The pair network is below D* on all five
  devices for all four patterns; on SC_5 the margin is small (74 and 57 against
  82). The swap network is still above it for dense and sparse on SC_5 (115
  and 90). The routers are below on SC_1 and SC_2 and above on SC_4 and SC_5.
  On SC_3 pytket is below for dense (310 against 450) and above for sparse
  (548), Sabre the other way round (536 and 429), and for RHG pytket sits on
  the boundary (453) while Sabre is below (274).
* **Fig. 5.** For the routers η_H = D_FC/D_H decays with n in both conventions
  (dense n=32: 0.14–0.43 paper, 0.14–0.39 weighted). For the networks it does
  not. For dense the swap network saturates at 1.0–1.5 (1.2–1.3 weighted) and
  the pair network at 1.7–2.0 (1.9–2.0 weighted): the paper's D_FC applies the
  gates in natural order, which is not a depth-optimal schedule. For RHG the
  swap network falls below 1 as the lattice grows (0.6 at n=90, 0.45
  weighted), while the pair network stays above 1 up to n=127 (1.3 on a line,
  1.1 weighted).
* **Local pattern.** A chain of n−1 terms is a tree, so with a free start the
  pair network needs no two-qubit gate at all: every term is one of the
  starting labels. Its depth is 5, against 99–255 for every other method,
  whose circuits have 62 two-qubit gates.
* The dense and local numbers are deterministic (the depth does not depend on
  the angles); sparse points average three instances for the networks, RHG one.

### The triangle-rule pair network (`src/swapnet/triangle_network.py`)

A wire may hold any parity of the qubits, and when two neighbouring wires hold
x_a⊕x_b and x_b⊕x_c one CNOT turns one of them into x_a⊕x_c (the "triangle
rule"), so a network whose wires hold pairs realises a ZZ term with one CNOT
instead of a fused SWAP·ZZ block of three. The pair network embeds the same
odd-even transposition network as above into pair-holding wires: take the n
qubits plus one zero "ghost" as n+1 virtual elements and let wire k hold the
pair of the elements at virtual positions k and k+1 (a pair with the ghost is a
single qubit). A virtual swap of positions (k, k+1) then costs one CNOT on each
neighbouring wire instead of a SWAP, so a round is 2 CNOT layers and ≈ n CNOTs
instead of 3 layers and 3n/2. Every pair of qubits is virtually adjacent once,
and its Rz is applied on the wire where it appears (delayed to just before the
wire is next a target, which lets it share a single-qubit layer).

Nothing is prepared at the start: the wires are declared to start with the
pairs of the virtual row (next section), so the network is its rounds alone.
The final parity basis is absorbed into the measurement relabelling. For
sparse patterns the virtual row, ghost included, is chosen by the search of
`labelling.py` with the pair network's own table, which also contains the
pairs that appear between the two CNOT layers of a round; the network is cut
after the last needed round and CNOTs that feed no Rz are removed by a backward
liveness pass. `--verify` checks the output distribution for dense, sparse and
local up to n=12 and RHG at n=18, and every network that is built is checked
term by term (each Rz sits on a wire that holds its pair, each term once).
`--layers` prints the abstract counts for the dense pattern: about 2 CNOTs per
pair and 2n−2 CNOT layers (n=32: 953 CNOTs, 62 layers, against 1488 and 96 for
the swap network).

Routed depth D_H (CNOTs) on the devices, paper convention, swap network → pair
network:

| pattern, n | SC_1 | SC_2 | SC_3 | SC_4 | SC_5 |
|---|---|---|---|---|---|
| dense 32 | 327 → 247 (1488 → 953) | 327 → 247 | 134 → 99 | 134 → 99 | 420 → 252 |
| sparse 32 (3 inst.) | 257 → 196 (1125 → 712) | 257 → 196 | 104 → 74 | 104 → 74 | 319 → 194 |
| RHG 44 | 135 → 63 (681 → 234) | 135 → 63 | 52 → 22 | 52 → 22 | |
| RHG 90 | 312 → 151 (3485 → 1282) | | 115 → 50 | | |

The pair network is 25–40 % shallower than the swap network for dense and
sparse with a third fewer CNOTs, and for RHG it is less than half as deep with
about a third of the CNOTs.

The network with its bootstrap is kept as `--bootstrap`
(`results/triangle_bootstrap.json`): two staircases of ⌈n/2⌉ layers that turn
single qubits into the pairs of the virtual row, with the ghost pinned in the
middle and the soft-maximum labelling. It gives 77 layers and 988 CNOTs for
dense n=32 (depth 271 on SC_1, 114 on SC_3) and was deeper than the swap
network for RHG (389 against 328 on SC_1 at n=90), because a network that is
cut short is dominated by the bootstrap. `--ghosts g` belongs to that variant:
g ghost tokens and g−1 ancilla wires cut the bootstrap to ≈ n/(2g) layers.

The exact minima from single qubits (nearest-neighbour CNOT layers realising
every pair on a line: 5, 8, 10, 14 for n = 4..7) are two, two, two and one
below the 7, 10, 12, 15 of the pair network with its bootstrap, and the exact
minimum CNOT counts (6, 10, 16, 24, 32 for n = 4..8, from the searches in
`results/exact/`: a plain DFS and `stp_synth.c`, a two-stage topology /
decision search after Li et al. arXiv:2607.24195) grow like 2·C(n,2) − O(n),
so the pair network's (n−1)² − 8 (n(n−1) − 4 with the bootstrap) is optimal up
to a linear term. The optimal schedules use wires holding weight-3 and -4
parities as reservoirs, which the pure pair embedding cannot; see `BACKLOG.md`
for what was tried to use them, and "Minimum depth" below for the minima when
the start is free.

### The start is free (`strip_start` in `src/swapnet/triangle_network.py`)

The diagonal layer of an IQP circuit acts on |+⟩^n. A CNOT whose target is still
in |+⟩, untouched since its Hadamard, is the identity whatever the control
holds: it applies X to the target, and X|+⟩ = |+⟩. Such a CNOT can be deleted.
Only its bookkeeping stays: the wire is *declared* to hold the parity the CNOT
would have given it. So the wires may start with any invertible labelling at no
cost, exactly as they may end with any (the measurement relabelling).

`strip_start` applies the rule to an op list: a wire is fresh until it receives
an Rz or is the control of a kept CNOT, and a CNOT onto a fresh target is
dropped. For the pair network this removes the whole bootstrap (every staircase
CNOT has a fresh target), and for sparse patterns also the first CNOTs onto
wires whose starting pair is not a term. `experiments.free_start --verify`
compares the output distribution of 324 stripped circuits (dense and sparse,
n = 4..12, every ghost position, both layer orders) and of 12 compiled ones
with the ideal distribution.

Dense pattern, CNOT layers / CNOTs (`triangle_network --layers`):

| n | with bootstrap | without | 2n−2 | (n−1)² |
|---|---|---|---|---|
| 8 | 17 / 49 | 14 / 41 | 14 | 49 |
| 16 | 37 / 236 | 30 / 217 | 30 | 225 |
| 32 | 77 / 988 | 62 / 953 | 62 | 961 |
| 64 | 157 / 4028 | 126 / 3961 | 126 | 3969 |

The depth drops from ⌊5(n−1)/2⌋ to 2n−2 (n ≥ 6). Within this family nothing is
left to gain: every ghost position, both swap parities and every choice of
which CNOT layer goes first in each round give 2n−2 for n = 6..10
(`experiments.free_start --variants`).

**This dense network is the one of Klaver et al.** ("SWAP-less implementation
of quantum algorithms", Phys. Rev. A 113, 012443 (2026), arXiv:2408.10907).
`experiments.klaver_compare` rebuilds their problem unitary U_P from Fig. 4(a)
(the labels on all three "spanning lines" and the eight CNOT layers of the
figure are reproduced) and compares it with the pipeline's circuit. A spanning
line of their extended LHZ code is a row of the n qubits and one empty element,
our ghost; one of their rounds puts one CNOT on every edge of the line, the odd
wires controlling the even ones and then the reverse, which is a round of
virtual odd-even swaps. Mirrored, their CNOT layers are the pipeline's round
rule layer by layer (checked for n = 3..19), and they also start from a row
that Hadamards alone prepare. What differs:

| dense, CNOTs / CNOT layers | n=8 | n=16 | n=32 | n=64 |
|---|---|---|---|---|
| paper, U_P with local fields: (n−1)² / 2n−2 | 49 / 14 | 225 / 30 | 961 / 62 | 3969 / 126 |
| paper's CNOTs, pairs only, unused CNOTs removed | 45 / 14 | 221 / 30 | 957 / 62 | 3965 / 126 |
| pipeline (ghost at row position 4) | 41 / 14 | 217 / 30 | 953 / 62 | 3961 / 126 |
| one qubit as reference, n−1 wires | 35 / 12 | 195 / 28 | 899 / 60 | 3843 / 124 |

* The paper's circuit also realises the n single-qubit terms; the benchmark has
  none, so 4 to 8 CNOTs at the ends are never read and are removed.
* **One qubit as reference** (the remark under their Table II: a circuit with
  local fields for n qubits is a circuit without them for n+1). An IQP circuit
  with ZZ terms only has an output of even parity, so the last bit is the parity
  of the others. A row of the n qubits without a ghost needs n−1 wires, and a
  wire that holds x_a⊕x_ref does the work of a single-qubit label: (n−2)²−1
  CNOTs in 2n−4 layers. Output distributions are checked for n ≤ 9 (dense) and
  n ≤ 10 (sparse). Not in the pipeline: it changes the number of physical
  qubits, and the routers could use the same reduction.
* **Where the Rz gates go.** The paper applies them only on complete rows, after
  every second round; the pipeline applies each as soon as its parity appears
  and delays it into the next single-qubit layer. The weighted depth does not
  see the difference. The paper's convention does, and the better choice depends
  on the native gate: dense n=32 gives 83 (rows) against 99 (pipeline) on SC_3
  and SC_4, and 264 against 247 on SC_1; sparse n=32 on SC_3 64–66 against
  71–76; RHG gains nothing. Compiling both and keeping the shallower would be
  cheap; not done.
* The paper has no rule for patterns that are not dense (its outlook leaves a
  compiler for them to further work), which is what the labelling search and
  the cut are for.

The exact minimum from a free start is lower than both for small n (3, 5, 7
layers for n = 4, 5, 6; next section but one).

For the other patterns the port changed two things at once: no bootstrap, and
a virtual row from the labelling search with the ghost free to sit anywhere.
Abstract CNOT layers / CNOTs, before → after:

| pattern, n | bootstrap, soft-maximum labelling | no bootstrap, searched row |
|---|---|---|
| sparse 32 (3 inst.) | 66 / 775 | 47 / 712 |
| RHG 18 | 22 / 106 | 10 / 57 |
| RHG 44 | 49 / 564 | 14 / 234 |
| RHG 90 | 110 / 2784 | 36 / 1282 |
| RHG 127 | not run | 44 / 2234 |
| local 32 | not run | 0 / 0 |

RHG gains most, because its cut network was short and the bootstrap was 40 %
of it: at n=90, dropping the bootstrap alone takes 110 layers to 66, and the
search takes them to 36.

Limits. (1) The rule needs the diagonal layer to act on |+⟩^n, which holds for
every circuit of this benchmark (no single-qubit Z terms). A single-qubit term
needs a wire that holds that single qubit, which the network offers only next
to the ghost; this is not implemented. (2) It does not apply to a diagonal
layer that follows other gates, such as the second layer of a QAOA circuit.
(3) The routers could use it too, but for them it removes only the first CNOT
onto each qubit, about n out of one to two thousand.

### Two-qubit depth and estimated fidelity (`src/experiments/fidelity_compare.py`)

`fidelity_compare` prints every method from the benchmark results in both
conventions, with the two-qubit depth, the gate counts after merging and a
fidelity estimate from gate errors alone,

    F = (1−e2)^N2 (1−e1)^N1,

where N2 counts the two-qubit gates, N1 the physical single-qubit gates (Rz is
a frame change), e2 is the paper's two-qubit error and e1 the published
single-qubit error of the device the model follows (Willow 3.5e-4, Sycamore
1.6e-3, ibm_washington 2.9e-4, Ankaa-2 1.4e-3; a tenth of e2 for the generic
SC_5). Idle time, state preparation and measurement are not charged.

Two-qubit depth (layers of two-qubit gates; the networks do not depend on the
device):

| pattern, n | all-to-all | swap | pair | pytket / Sabre: SC_1 | SC_2 | SC_3 | SC_4 | SC_5 |
|---|---|---|---|---|---|---|---|---|
| dense 32 | 122 | 96 | **62** | 481 / 574 | 692 / 599 | 310 / 536 | 660 / 578 | 836 / 657 |
| sparse 32 | 84 | 75 | **47** | 344 / 322 | 382 / 354 | 548 / 428 | 408 / 349 | 448 / 405 |
| local 32 | 62 | 62 | **0** | 62 / 62 | 62 / 62 | 62 / 62 | 62 / 62 | 62 / 62 |
| RHG 90 | 44 | 97 | **36** | 200 / 219 | | 453 / 274 | | |

Two-qubit gates:

| pattern, n | all-to-all | swap | pair | pytket / Sabre: SC_1 | SC_2 | SC_3 | SC_4 | SC_5 |
|---|---|---|---|---|---|---|---|---|
| dense 32 | 992 | 1488 | **953** | 1734 / 1855 | 2309 / 2052 | 1786 / 2428 | 2333 / 2061 | 2693 / 2443 |
| sparse 32 | 393 | 1125 | **712** | 940 / 899 | 1138 / 1043 | 1740 / 1534 | 1234 / 1055 | 1441 / 1247 |
| RHG 90 | 288 | 3485 | 1282 | 1021 / **944** | | 1925 / 1420 | | |

Expected number of gate errors, −ln F:

| pattern, device | all-to-all | pytket | Sabre | swap | pair |
|---|---|---|---|---|---|
| dense 32, SC_1 | 3.5 | 6.5 | 7.0 | 5.9 | **3.5** |
| dense 32, SC_3 | 11.5 | 20.6 | 28.0 | 17.2 | **11.0** |
| dense 32, SC_5 | 60.6 | 164.1 | 148.8 | 90.7 | **58.2** |
| sparse 32, SC_1 | 1.4 | 3.6 | 3.4 | 4.5 | **2.6** |
| sparse 32, SC_3 | 4.5 | 20.1 | 17.7 | 13.0 | **8.2** |
| sparse 32, SC_5 | 24.1 | 87.8 | 75.8 | 68.6 | **43.5** |
| RHG 90, SC_1 | 1.1 | 3.9 | **3.7** | 13.9 | 4.7 |
| RHG 90, SC_3 | 3.4 | 22.2 | 16.4 | 40.2 | **14.8** |

Bold marks the best method that respects the connectivity. For the dense
pattern the pair network uses fewer two-qubit gates than the unrouted circuit
(953 against 992, since the first CNOT onto each wire is free) and reaches the
two-qubit depth of an optimally scheduled all-to-all circuit built from
CNOT–Rz–CNOT blocks, 2n−2. On SC_1 that is F ≈ 0.03, against about 1e-3 for
the routers. The one case where a router is ahead is RHG on SC_1, where the
triangular lattice lets the routers get by with fewer two-qubit gates
(944–1021 against 1282); the pair network is still 5–6 times shallower there.
The absolute fidelities are small at these sizes (0.03 at best for the dense
pattern), and the model is crude (independent, uniform errors; no crosstalk):
it ranks the methods, it does not predict a measured fidelity.

### Minimum depth, and what the minimum-depth circuits have in common (`src/experiments/free_start_exact.py`)

From single qubits (the setting of `circuits/DEPTH.md`: minimum depth 5, 8, 10,
14 for n = 4..7). The enumerated circuits for n = 4, 5, 6 share one structure,
the *collector*. One wire keeps a fixed pair x_a⊕x_b. Its neighbour, the
collector, is a CNOT target in almost every layer, alternately from the fixed
pair, which switches it between a and b, and from the wire on its other side,
which hands it the next qubit: it runs through 1c, 0c, 0d, 1d, 1e, ... and so
realises every pair of {a, b} with the rest, one per layer. The wires behind
feed each other in a cascade that points towards the collector; for n=6 the
last of them always holds a parity of weight 4. Minimum-depth circuits also
contain smaller ones as their start: 6 of the 12 classes for n=5 begin with a
minimum-depth circuit for n=4, and all 12 for n=6 begin with one for n=5
(always #7 or #9). But the chain does not continue: #7 and #9 contain no n=4 optimum, and the n=7 example
(`circuits/depth_n7/depth_n7_example.png`) contains no n=6 optimum. The reason
is the cascade: the wires behind the collector hold successive differences of
the stream of pairs, which are pairs only at distances 1, 2, 4, 8, ... along
the stream, so from n = 7 or 8 on the cascade cannot supply all pairs among the
remaining qubits. No rule that builds the minimum-depth circuit for n+1 from
the one for n came out of this.

With a free start, which is the relevant question for IQP circuits, the search
`results/exact/free_layers.c` (the two-stage layer search with an arbitrary
initial labelling) gives:

| n | 4 | 5 | 6 | 7 |
|---|---|---|---|---|
| minimum depth, free start | 3 | 5 | 7 | 10 at most |
| pair network without bootstrap (best ghost position and layer order) | 3 | 6 | 10 | 12 |
| minimum depth from single qubits | 5 | 8 | 10 | 14 |
| pair network with bootstrap | 7 | 10 | 12 | 15 |

For n = 4 and 5 every invertible starting labelling was tried (20 160 and
9 999 360): none has a circuit of depth 2 or 4. For n = 6 the 8428 labellings
in which every wire starts with a pair or a single qubit (a spanning tree on
the qubits and the ghost, up to renaming and mirroring) were tried: none
reaches depth 6 and 196 reach depth 7. So the minimum is 2n−5 for n = 4, 5, 6.
All 196 optimal circuits for n=6 are again collectors, now complete from the
first layer. One of them, from the labelling (0, 01, 12, 23, 24, 35):

    1>2 4>5 | 3>2 | 1>2 4>3 | 3>2 5>4 | 1>2 4>3 | 3>2 5>4 | 1>2 4>3

Wire 1 keeps 01, wire 2 collects 12, 02, 03, 13, 14, 04, 05, 15, wire 3 holds
23, 34, 45, 25 in turn, wire 4 holds 24, 35, and wire 5 the weight-4 parity
2345 that turns one into the other. A collector that is a target in every
layer needs 2(n−2)−1 = 2n−5 layers, which is where the number comes from.
Here the nesting is clean. From the labellings (0, 01, 12, 23) and
(0, 01, 12, 23, 24) the same gate pattern gives minimum-depth circuits for n=4
and n=5,

    1>2 | 3>2 | 1>2                      n=4, 3 layers
    1>2 | 3>2 | 1>2 4>3 | 3>2 | 1>2      n=5, 5 layers

and each circuit is contained in the next one layer by layer: the gates of the
circuit for n−1 are among the gates of the first layers of the circuit for n,
and every further qubit adds one wire and two layers of the alternation
(1>2, 4>3) / (3>2, 5>4) (`--draw` writes the three circuits to
`src/experiments/results/free_start_min_n*.png`).
For n=7 the search was run for depth 9 = 2n−5 from the 252 collector
labellings (`--shape collector`: fixed pair on wire 1, collector on wire 2, any
spanning tree of the other five qubits on wires 3..6). None gives a circuit:
the search exhausts all 252. Depth 10 is always possible for n=7: start with
the star centred on one qubit, which covers its six pairs, and run the n=6
circuit that starts from single qubits on the other wires. So the minimum for
n=7 is at most 10, and the structure behind 2n−5 stops working at n=7; whether
9 or less is reachable from a labelling outside the collector family is open.

What this gives for arbitrary n: the pair network without its bootstrap, depth
2n−2 and about (n−1)² CNOTs, is a pattern for every n. It is shallower than the
pair network by ⌊(n−1)/2⌋ layers, and at n=7 it is already shallower than the
best possible circuit that starts from single qubits (12 against 14). It is
within three layers of the true minimum for n ≤ 6. A pattern that reaches 2n−5
for every n is not known: the collector gives it up to n=6 and, by the search
above, no longer at n=7.

## Phase three: phase-polynomial synthesis (`src/phase_polynomial/`, `src/utils/`)

The diagonal layer is the phase polynomial f(x) = Σ θ_ab (x_a ⊕ x_b), one parity
per edge, so it can be synthesised as a CNOT+Rz parity network instead of being
routed gate by gate. Two facts specific to IQP are used by every method here
and checked numerically (`uc_routing.py --verify`): the basis transform the
CNOTs leave behind is free, because a CNOT circuit in front of the final
Hadamard layer is a CNOT circuit behind it, i.e. an F2-linear relabelling of
the measured bits (`y = Aᵀ y'`), so every network stops at its last Rz; and if
routing parks data on qubits outside the initial layout, those qubits are
Hadamard-ed and measured too, the extra bits splitting each probability
evenly. Four methods (`uc_routing.py`):

* `gray+sabre`, `gray+pytket`: the all-to-all GraySynth (`utils/gray_synth.py`),
  stopped at its last Rz and routed by Sabre or pytket (`gray+pytket` still
  uses `DefaultMappingPass` and has not been rerun with the two explicit
  placements, so its numbers are load-dependent);
* `aa_gray`: the architecture-aware GraySynth of Meijer-van de Griend and
  Duncan (`utils/aa_gray_synth.py`) on a placement chosen by pairwise distance;
* `uc`: the UC-gate routing of Perkkola, Meijer-van de Griend and Nurminen
  adapted to k=2: placement by pairwise distance, brackets (the star of the
  wire with the most remaining terms), terms ordered closest-first, a swap test
  that moves the target towards its partners, and long-range CNOT ladders
  (4k−4 CNOTs) tracked on the parity matrix so that a ladder stops as soon as
  its column is realised (the "leg" heuristic).

`results/phase_polynomial.json` holds all records. Depth at n=32 (CX count in
parentheses, paper convention), the phase-polynomial methods against the line
networks:

| dense n=32 | SC_1 | SC_2 | SC_3 | SC_4 | SC_5 |
|---|---|---|---|---|---|
| pair network | **247** (953) | **247** (953) | **99** (953) | **99** (953) | **252** (953) |
| swap network | 327 (1488) | 327 (1488) | 134 (1488) | 134 (1488) | 420 (1488) |
| gray+sabre | 1300 (1384) | 1570 (1606) | 648 (2227) | 561 (1657) | 2118 (1963) |
| aa_gray | 5779 (6453) | 6903 (8082) | 2013 (9067) | 1842 (8135) | 6341 (9805) |
| uc | 12971 (5404) | 27568 (13686) | 10467 (16636) | 7503 (11354) | 28777 (16483) |
| pytket / Sabre | 1833 / 1951 | 2537 / 2226 | 444 / 681 | 808 / 741 | 3143 / 2418 |

| sparse n=32 | SC_1 | SC_2 | SC_3 | SC_4 | SC_5 |
|---|---|---|---|---|---|
| pair network | **196** | **196** | **74** | **74** | **194** |
| swap network | 257 | 257 | 104 | 104 | 319 |
| aa_gray | 2277 | 2416 | 761 | 719 | 2512 |
| gray+sabre | 2246 | 2623 | 1075 | 835 | 3345 |
| uc | 4581 | 6809 | 3752 | 2137 | 7706 |
| pytket / Sabre | 1220 / 1132 | 1379 / 1237 | 604 / 496 | 492 / 425 | 1649 / 1456 |

| RHG | SC_1 n=44 | SC_4 n=44 | SC_3 n=44 | SC_1 n=90 | SC_3 n=90 | SC_3 n=127 |
|---|---|---|---|---|---|---|
| pair network | **63** | **22** | **22** | **151** | **50** | — |
| swap network | 135 | 52 | 52 | 312 | 115 | — |
| uc | 232 | 88 | 308 | 471 | 778 | 1888 |
| aa_gray | 521 | 157 | 156 | 1163 | 456 | 674 |
| gray+sabre | 2597 | 897 | 1238 | 8009 | 3587 | 6994 |
| pytket / Sabre | 354 / 325 | 144 / 146 | 202 / 184 | 689 / 759 | 524 / 350 | 892 / 516 |

The line networks win on every pattern and device where a line fits, and the
phase-polynomial methods only beat the baseline routers at small n (≤ 10) and
on RHG, where `uc` is the best of them on the lattice-like devices and
`aa_gray` on heavy-hex. RHG n=127 does not fit on a line in SC_3, and there
`aa_gray` (674) is the best architecture-aware result but still above D* ≈ 450.
Why GraySynth loses: on an all-to-all graph it is exactly optimal for the dense
pattern, one CNOT per parity (496 for n=32; 2.8 per parity for the 40% graphs),
but routing that network multiplies the count by 4–5, whereas the swap
network pays 3 CX per pair with all movement built in. `aa_gray` and `uc` avoid
swaps and pay for every parity with ladders or neighbour-clearing instead,
which costs more than moving the qubits. An exact search for the smallest
number of nearest-neighbour CNOT layers realising every pair parity on a line
gives 5, 8, 10 and 14 layers for n = 4..7 (about 2n, with 1.3 CNOTs per
pair; n=7: depth 13 excluded exhaustively, see `src/benchmark/circuits/DEPTH.md`), against 3n CX layers for the swap network; the optimal schedules are
built from wires holding pairs that share a qubit with a neighbour, so that
(x_a⊕x_b) ⊕ (x_b⊕x_c) = x_a⊕x_c, with one many-body wire as a reservoir.
None of the heuristics above comes close to that structure; it is the open
item in `BACKLOG.md`.
