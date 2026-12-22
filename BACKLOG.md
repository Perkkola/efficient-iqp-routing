# Routing ideas backlog

Ideas for the second phase (efficient routing of diagonal / IQP circuits), with
the status of each after a first check. Baseline numbers are in `src/benchmark/`.

## Open

- **Fuse SWAP with the ZZ of the swapped pair.** DONE for the dense pattern in
  `src/swapnet/swapnet_iqp.py` (odd-even transposition network on a path embedded in
  the device, SWAP·ZZ(θ) = CX Rz CX CX, 3·m CX, n rounds). Dense n=32 depths
  327 (SC_1/SC_2), 134 (SC_3/SC_4), 420 (SC_5) against 444–3143 for pytket and
  Sabre, below the paper's D_FC everywhere because the paper's natural-order
  schedule is not depth-optimal (round-robin: 315 / 99 / 254). SC_1–SC_4 move
  below D*. Still open: a better rebase of the CX chains for the CZ and ECR
  gate sets. On fSim hardware the block is one native gate, fSim(π/2, 2θ+π) up
  to local Z rotations.
- **Sparse / RHG on a line: truncated odd-even network with an annealed
  labelling.** DONE in `src/swapnet/pattern_swapnet.py`. Sparse n=32: 110 on SC_3 /
  273 on SC_1 against 496–604 / 1132–1220 for the routers; RHG n=90: 126 on
  SC_3 / 347 on SC_1 against 350–524 / 689–759. Edges adjacent at the start
  on the wrong parity must get a standalone ZZ before round 1. The cut is
  limited by the near-bipartite structure of the pairs the network meets
  early (28 of 32 rounds for 40% graphs; degree bound 16–18).
  Update (2026-12-21): the labelling now comes from the threshold search of
  `swapnet/labelling.py` (the soft-maximum annealing is kept as `--softmax`).
  Sparse n=32: 104 on SC_3 / 257 on SC_1; RHG n=90: 115 / 312 (CNOTs 4093 →
  3485), n=127: 9490 → 7057 CNOTs.
- **2D networks for RHG.** RHG n=127 does not fit on a line in SC_3 (bipartite,
  longest path ≤ 109). The degree bound (16–18 for sparse n=32, 4 for RHG)
  is far below the line's 28 / 37 rounds; a swap network on the 2D device
  graph itself (or a tree embedding) is the way to approach it.
- **Phase-polynomial synthesis instead of routing.** TRIED in
  `src/phase_polynomial/` with four methods (all-to-all GraySynth + Sabre /
  pytket, the architecture-aware GraySynth of Meijer-van de Griend & Duncan,
  and the UC-gate routing of Perkkola et al. adapted to k=2). Two IQP-specific
  savings apply to all of them: the final basis transform is free (an F2
  relabelling of the measured bits) and data parked on extra qubits is simply
  measured too. Result: the swap network wins everywhere a line fits (dense
  n=32 on SC_3: 134 vs 648 for the best phase-polynomial method; sparse 107 vs
  761; RHG n=90 119 vs 456). The phase-polynomial methods beat the routers only
  at n ≤ 10 and on RHG (uc on SC_1/2/4, aa_gray on SC_3), and they are the only
  option for RHG n=127 on SC_3 (aa_gray 674). GraySynth is optimal all-to-all
  (one CNOT per dense parity) but routing costs ×4–5; ladders and
  neighbour-clearing cost more than moving qubits.
- **Structured CNOT network on a line (DONE as the pair network, gap remains).**
  Exact search: the minimum number of nearest-neighbour CNOT layers realising
  every pair parity on a line is 5, 8, 10 for n = 4, 5, 6 (≈ 2n−2 layers,
  ≈ 1.1–1.3 CNOTs per pair) against 3n CX layers and 3 CNOTs per pair for the
  fused swap network. The optimal schedules use only the triangle rule
  (x_a⊕x_b) ⊕ (x_b⊕x_c) = x_a⊕x_c between neighbouring pair-wires plus one
  many-body reservoir wire. `swapnet/triangle_network.py` is the closed-form
  version: the odd-even network over the n qubits plus one zero "ghost",
  embedded so that wire k holds the pair of virtual positions (k, k+1); a
  virtual swap costs two triangle-rule CNOTs on the neighbouring wires instead
  of a 3-CNOT SWAP. It verifies for dense / sparse / RHG and gives 2 CNOTs per
  pair and ≈ 2.4n CX layers (77 vs 96 at n=32), i.e. 1/3 fewer CNOTs and
  15–20 % less depth than the swap network. The labelling + truncation
  machinery of the swap networks carries over (the ghost is pinned in the
  middle). Still open: the exact optima need ~1.1 CNOTs per pair and 2n−2
  layers, so a further ×1.7 in CNOT count and ~20 % in depth is on the table;
  the pure pair embedding cannot get there. What was tried to close it:
  (1) a beam search over CNOT layers matches the exact optimum at n=5 but is
  back at the pair network's cost by n=8 and fails at n=12; (2) an exact search
  over *sequences of transposition rounds* inside the pair embedding (any set
  of disjoint virtual swaps per round) shows the truncated odd-even network is
  already round-optimal for n ≤ 6 (n−1 rounds) and that the best round
  sequence saves only ~12 % of the CNOTs, so the embedding itself is the
  limit; (3) the CNOT-optimal schedules (10 CNOTs for n=5, 16 for n=6) have a
  clean structure: staircase, then one *reservoir* wire at the boundary between
  a left block L and a right block R walking through all L×R cross pairs by
  alternately XORing its two fixed neighbours (a rook's walk on the L×R grid),
  then the star of the end qubit pushed through the trail. In general the wire
  contents form a spanning tree over the qubits plus the ghost and a CNOT
  slides one edge's endpoint along a neighbouring wire's edge; the pair
  network is the special case where the tree stays a path. The reservoir
  scheme costs 1 CNOT per pair but a single reservoir is sequential (|L||R|
  steps), so an O(n)-depth version needs many reservoirs working in parallel
  with the blocks being re-paired as they go; no closed form found. The exact
  depth optimum is only 2 layers below the pair network for n = 4, 5, 6
  (5/8/10 vs 7/10/12), so the depth gap may be small; the CNOT gap (×1.6) is
  the real one.
  Block / multi-reservoir attempt (the follow-up): before building one, the
  CNOT-optimal counts were computed exactly by a bounded-waste DFS: 6, 10, 16,
  24 CNOTs for n = 4, 5, 6, 7 (waste 0, 0, 1, 3). They fit T(n) = (n−2)(n−3)+4
  = n² − 5n + 10 exactly, i.e. 2·C(n,2) − 4n + 10: the optimum is *also* two
  CNOTs per pair asymptotically, and the "1.1 per pair" of the small cases is
  the −4n term. The pair network uses n(n−1) − 4, so its excess is 4n − 14
  CNOTs (12 % at n=32, → 0 relatively). With at most n/2 CNOTs per layer this
  also bounds the depth from below by 2T(n)/n ≈ 2n − 10 layers, against the
  pair network's n/2 + 2n − 2: the only sizeable gap left is the n/2 bootstrap
  (≈ 20 % of the depth at n=32). The layer-optimal small schedules (n=6: 10
  layers, 20 CNOTs) avoid the staircase with a systolic structure, a fixed
  {0,1} wire whose neighbour pairs a stream of tokens with 0 and 1 alternately
  while a weight-3/4 reservoir at the far end toggles the stream, but no
  general form of it is known. Conclusion: reservoirs cannot buy a factor;
  a bootstrap-free start is worth at most ~20 % depth.
  Update (exact search in C, `results/exact/`, waste moves of any weight):
  T(8) = 32 exactly (a 32-CNOT schedule with 4 waste exists, none with ≤ 3),
  so the quadratic fit above is not exact; the optimum sequence is 6, 10, 16,
  24, 32 (differences 4, 6, 8, 8). The plain DFS (`results/exact/nowaste.c`)
  made no progress on n=9 in 12 h (each worker finished 1–2 of its thousands
  of depth-4 prefixes). `results/exact/stp_synth.c` is the two-stage search
  after Li et al. (arXiv:2607.24195, "parallelizable exact synthesis via
  semi-tensor product"): enumerate undirected topologies (edge sequences) as
  independent parallel tasks and solve the control/target decisions per
  topology; since our final parity matrix is free, the paper's target-based
  pruning does not apply, and instead the decision solver runs incrementally
  along the topology prefix (set of viable instantiations: contents, covered
  pairs, last direction; deduplicated, dominance-pruned, waste-bounded), a
  prefix dying when no instantiation survives. It reproduces 10, 15/16, 23/24,
  31/32 and is ~2× faster than the DFS single-threaded (n=8: 35 s for the
  31-gate proof, 145 s to find 32 gates), with parallel speedup over prefixes
  (4 workers: 35 s → 20 s wall). n=9 runs with no time limit for g = 39, 40,
  41, 42 (10 workers in all); verdicts land in
  `results/exact/stp_n9_g<g>.summary`. Result: no schedule with 39–42 gates
  (g=42 alone took 17.5 CPU-days), so T(9) ≥ 43; g=43 was not run.
  Minimum depth at n=7 (`results/exact/layers.c`, logs `lay_n7_D*.log`): 14.
  Depths 11, 12, 13 are excluded exhaustively (0.2 h, 9 h, 19 CPU-days) and a
  depth-14 circuit with 28 CNOTs exists, so the minima are 5, 8, 10, 14 for
  n = 4..7 and the pair network's 15 is one layer above optimal at n=7 (two
  at n = 4..6). The depth-14 circuits are not enumerated: `layers 7 14 enum`
  has to exhaust depth 14, about 50× the depth-13 run.
  All optimal schedules for n = 4..7 (`results/exact/enum_all.c`, checked
  against an unrestricted brute force for n ≤ 6; drawings and lists in
  `src/benchmark/circuits/`): 8, 8, 68, 3740 schedules up to commuting gates
  (4, 4, 34, 1870 mirror pairs, none self-mirror). Every one keeps all wires at
  parity weight ≤ 2 (no reservoirs: those appear only in depth-optimal
  schedules), wastes exactly 0, 0, 1, 3 CNOTs, and for n = 7 every one starts
  at an end of the line. CNOT depth among them: 5–6, 9, 13–15, 18–23.
  Bootstrap-free start (tried): (1) a BFS over CNOT layers with intermediate
  contents of any weight shows that no path-embedding state (any qubit order,
  ghost anywhere) is reachable in fewer layers than the staircase for n = 5..10
  (2, 2, 3, 3, 4, 4), so degree-3 intermediates do not shorten the bootstrap;
  (2) a rank argument shows several ghosts without ancillas are impossible
  (the block between two ghosts has one redundant wire), and with ghosts−1
  ancilla wires (`--ghosts g`) the bootstrap drops to ≈ n/(2g) layers but every
  ghost adds a round and the ancillas add CNOTs: n=32 dense, 77 → 73 → 72 CNOT
  layers for g = 1, 2, 3 (988 → 1047 → 1106 CNOTs), measured depth 114 → 109
  on SC_3 and no change on SC_1; (3) the 2-periodic systolic pattern of the
  n=6 layer-optimal schedule (collector wire next to a fixed {0,1} wire, a
  leftward token stream, a weight-3/4 reservoir toggling the stream) does not
  generalise as is: the periodic continuation stalls at n = 6 and 8. A general
  bootstrap-free schedule remains open; its payoff is bounded by the n/2
  bootstrap layers (≈ 20 % at n=32).
- **2D networks for RHG.** RHG n=127 does not fit on a line in SC_3 (bipartite,
  longest path ≤ 109). The degree bound (16–18 for sparse n=32, 4 for RHG)
  is far below the line's 28 / 37 rounds; a swap network on the 2D device
  graph itself (or a tree embedding) is the way to approach it.
- **Phase-polynomial synthesis instead of routing.** TRIED in
  `src/phase_polynomial/` with four methods (all-to-all GraySynth + Sabre /
  pytket, the architecture-aware GraySynth of Meijer-van de Griend & Duncan,
  and the UC-gate routing of Perkkola et al. adapted to k=2). Two IQP-specific
  savings apply to all of them: the final basis transform is free (an F2
  relabelling of the measured bits) and data parked on extra qubits is simply
  measured too. Result: the swap network wins everywhere a line fits (dense
  n=32 on SC_3: 134 vs 648 for the best phase-polynomial method; sparse 107 vs
  761; RHG n=90 119 vs 456). The phase-polynomial methods beat the routers only
  at n ≤ 10 and on RHG (uc on SC_1/2/4, aa_gray on SC_3), and they are the only
  option for RHG n=127 on SC_3 (aa_gray 674). GraySynth is optimal all-to-all
  (one CNOT per dense parity) but routing costs ×4–5; ladders and
  neighbour-clearing cost more than moving qubits.
- **2D networks for RHG.** RHG n=127 does not fit on a line in SC_3 (bipartite,
  longest path ≤ 109). The degree bound (16–18 for sparse n=32, 4 for RHG)
  is far below the line's 28 / 37 rounds; a swap network on the 2D device
  graph itself (or a tree embedding) is the way to approach it.
- **Phase-polynomial synthesis instead of routing.** Each ZZ_ab(θ) is a phase on
  the parity x_a ⊕ x_b. Synthesize a CX parity network directly on the hardware
  graph (architecture-aware phase polynomial synthesis) so parities are shared
  between pairs and the per-pair cost is not tied to a SWAP. Compare with the
  fused swap network on the benchmark topologies.

- **Cut the pair network early and finish with CNOT ladders (TRIED: no gain
  with the usual labelling, see the next entry for the cut-aware one).** `src/experiments/ladder_finish.py`. In the pair network the XOR of
  all wires between two tokens is their pair (the tokens in between cancel),
  so a term whose qubits are d positions apart can be produced by a ladder of
  d−1 CNOTs at any time. Tokens move one position per round, half rightwards
  and half leftwards, so two tokens that meet in round M are 2k+1 apart k
  rounds earlier: there is no earlier near-miss, only same-direction pairs
  stay at a constant small distance (5 of 144 terms for RHG n=90). The
  experiment cuts the network k rounds early and finishes the late terms with
  ladders (two shapes: one term at a time from both ends, or one sweep per
  qubit through all its late partners; each ladder undone before the next,
  unused undo steps removed by the liveness pass); every cut verifies against
  the ideal distribution for n ≤ 18. Result, CNOT layers / CNOTs: RHG n=90
  118 / 2984 → 115 / 2936 at best (cut 5 rounds, 8 late terms); RHG n=18 and
  n=44 and sparse n=32: no cut beats the full network (one sparse instance
  gains one layer). Two reasons: the liveness pass already strips the last
  rounds down to the light cones of the late terms, so cutting them saves few
  CNOTs (48 for five rounds at n=90, not 5·n); and the late terms are many
  (60 of 144 in the last nine rounds) with overlapping gaps, so the ladders
  queue and the depth explodes (cut 9: 180 layers). The network is already
  the parallel form of these ladders. Also checked: the pair network holds
  the pair of two right-movers at distance 2 for free between the two layers
  of a round (n/2 position pairs); annealing on the true realisation table
  instead of the swap-network table changes nothing measurable.
- **Tket routed from two placements, best kept; all methods recompiled with
  single-qubit merging (DONE).** pytket's `DefaultMappingPass` places with
  `GraphPlacement` under a one-second budget and falls back to `LinePlacement`
  when the search does not finish, so its result depended on the machine
  load: dense n=32 on SC_3 is 1028 (673 swaps, the paper's value) from graph
  placement and 444 (482 swaps) from the line, and the old `phase.json`, run
  with eight workers, held the fallback. `benchmark/compile.py` now routes
  every circuit from both placements explicitly (graph search with a 600 s
  budget, longest search 261 s; `DelayMeasures` as in the default pass) and
  keeps the shallower one; `phase.json` and `scaling.json` are rerun and each
  record names the winning placement (phase: 215 graph, 145 line; scaling:
  2154 graph, 966 line). Against the old files the depth is lower in 130 of
  500 phase records and never higher; in scaling it is lower in 1041 and
  higher in 83 of 4280 (an interrupted graph search can return a third
  placement that neither explicit run reproduces). Means at n=32 / RHG 90,
  old → new: dense SC_2 3358 → 2537, SC_4 933 → 808, SC_5 3221 → 3143 (SC_1
  1833 and SC_3 444 unchanged); sparse SC_1 1326 → 1242, SC_2 1428 → 1365,
  SC_3 680 → 628, SC_4 550 → 490, SC_5 1794 → 1683; RHG 90 SC_3 638 → 524
  (SC_1 689 unchanged). Graph placement alone reproduces the paper (SC_2
  3358, SC_3 1028, SC_4 933, SC_5 3143). README tables, `table1.md` and the
  figures are regenerated. Not rerun: `gray+pytket` in `phase_polynomial`
  (still `DefaultMappingPass`).
  *Single-qubit merging* (`src/experiments/merged_compile.py`, results in
  `src/experiments/results/merged_compile.json`): the benchmark pass
  (AutoRebase + RemoveRedundancies) leaves runs of single-qubit gates
  unmerged, e.g. the H·H between two CNOTs onto one target on a CZ device.
  With `AutoSquash` + RemoveRedundancies added, on the same routed circuits
  (Tket: better placement chosen separately for each pass), depth benchmark
  pass → merged: dense SC_1: all-to-all 495 → 186, Tket 1833 → 854, Qiskit
  2028 → 1017, swap 327 → 194, pair 271 → 125; sparse SC_1: 348 → 131,
  1242 → 621, 1118 → 582, 266 → 158, 232 → 108; RHG 90 SC_1: 191 → 78,
  689 → 375, 744 → 405, 328 → 208, 389 → 189. SC_2 behaves like SC_1; on the
  CX devices (SC_3, SC_4) nothing changes; on SC_5 (ECR) at most 1 % except
  the swap network (420 → 385 dense). So merging roughly halves every method
  on the CZ devices and the ratios stay: the pair network is 6.8–8.1×
  shallower than the routers on dense SC_1 and 5.4–5.8× on sparse; against
  the swap network its lead grows (125 vs 194), and on RHG SC_1 it overtakes
  it (189 vs 208; 389 vs 328 before). Two-qubit counts: the routers lose a
  few per cent on CZ devices (Tket dense SC_1 1844 → 1734) because CX pairs
  cancel once the Hadamards between them are gone; the networks are
  unchanged. To do: recompile the new RHG labellings with merging (the
  labellings were not stored); decide whether the benchmark's depth measure
  should include the merging pass.
- **Free pairs of the left-movers: alternate the layer order (TRIED: same
  best result, much more reliable search).** `src/experiments/free_pairs.py`.
  A target wire of a round gets one CNOT from each neighbour; after the first
  it holds the pair of two tokens two positions apart. Rightward CNOTs first
  (the pipeline) exposes pairs of right-movers, leftward first pairs of
  left-movers. The order cannot be chosen per wire without extra depth (a
  control serves both neighbours, one per layer, so the choice propagates
  along the line), but it can per round. `AlternatingPairNetwork`: right
  first in even rounds, left first in odd rounds; verified against the ideal
  distribution (RHG 18, sparse 8–12, dense 7–8); 41 more position pairs are
  realised early at n=90 (44 before) and none later. With the labelling
  search of the entry below, 20 chains each (CNOT layers / CNOTs, best |
  median | worst chain): RHG n=90 right-first 82 / 1626 | 112 / 2828 |
  120 / 3234, alternating 82 / 1636 | 86 / 1829 | 94 / 2156; RHG n=44
  37 / 339 | 41 | 49 against 35 / 299 | 37 | 39; RHG n=18 and sparse n=32:
  same best. So the best circuit is unchanged at n=90 and slightly better at
  n=44 (SC_1 134 → 128, SC_3 47 → 45, −12 % gates), but a typical single
  chain now lands near the best, so far fewer chains are needed. Caveat: on
  the CZ device the alternating order can cost single-qubit layers (sparse
  n=32 on SC_1: 228 → 251 at equal CNOT layers; RHG unchanged). Cause
  (traced in the compiled circuits): on a CZ device a CNOT is H·CZ·H on its
  target, H is two native gates (Rz, PhasedX), and the benchmark's compile
  pass (AutoRebase + RemoveRedundancies) does not cancel the H·H between the
  two CNOTs a target receives in a round, so the target has four single-qubit
  gates between its two CZs. With the same layer order in every round the
  wires interlock as a staircase and nobody waits (6 time steps per round per
  wire); with alternating order the staircase reverses every round and the
  control wires wait (8 per round locally, about one extra layer per round in
  total: dense n=32 271 → 302, same gates). It is an artefact of that pass:
  with single-qubit merging (pytket `SquashRzPhasedX`) the penalty vanishes
  and the SC_1 depths more than halve for both orders: dense n=32 271 / 302 →
  125 / 126, sparse n=32 231 / 254 → 107 / 108, RHG n=44 174 / 176 → 83 / 86
  (same labelling for both orders). Open: the benchmark keeps the paper's
  compile pass on purpose; a fair comparison with merging means recompiling
  the routers and the all-to-all reference the same way, which has not been
  done.
- **Better labellings for RHG: threshold cost, the pair network's free pairs,
  many chains (DONE, ported 2026-12-21 as `swapnet/labelling.py`).**
  `src/experiments/labelling_compare.py` (and `ladder_finish.py --aware`).
  Three things together:
  (1) *Cost.* The pipeline's labelling minimises a soft maximum of the meeting
  rounds (τ = 1.5), which only sees the latest term, so the terms pile up just
  below the last round and the search stalls. The threshold cost takes a
  target of R rounds, treats every term later than R as the interval between
  its two tokens at round R (length d), and charges the largest summed d on
  any wire plus 0.05 per ladder CNOT; it is zero exactly when no term is late.
  R is lowered one round at a time, each anneal starting from the previous
  labelling, until eight targets in a row fail.
  (2) *Free pairs.* Between the two layers of a round the pair network holds
  the pair of two right-movers two positions apart at no cost (n/2 position
  pairs; `term_dropping.meeting_rounds` is the true realisation table). RHG is
  bipartite with unequal classes (28/16 at n=44, 54/36 at n=90), so some terms
  must join two same-direction qubits, which in the swap network only meet
  after a reflection at the line end. With the free pairs removed from the
  table the pair network does not improve at all (13 / 37 rounds stay); with
  them 7–9 terms use a free pair and the rounds drop to 8–9 / 19–21. The old
  cost with the same table did not exploit them.
  (3) *Many chains.* One chain is unreliable: RHG n=90 gave 19 to 38 rounds
  over 24 chains (starts: old labelling, reverse Cuthill–McKee, random). The
  comparison runs 20 chains per network and keeps the best (13 min on 10
  cores for everything).
  Result, depth / two-qubit gates after compilation (best of 20, one RHG
  instance per size, three sparse instances), old → new:
  RHG n=90, SC_1: swap 328 / 4093 → 265 / 2995, pair 389 / 2784 → 293 / 1626;
  SC_3: swap 119 / 4093 → 98 / 2995, pair 123 / 2784 → 93 / 1626
  (rounds: swap 33 → 26, pair 33 → 19). RHG n=44, SC_1: swap 145 / 790 →
  146 / 676, pair 182 / 564 → 134 / 339, with ladders 128 / 275; SC_3: swap
  56 → 57, pair 58 / 562 → 47 / 337, with ladders 45 / 275. RHG n=18: within
  one layer. Sparse n=32: swap 266 → 260 and 107 → 105, pair 232 → 228 and
  93 → 90, i.e. the 40 % graphs were near their limit. The swap network gains
  only at n=90 and only from the search (it has no free pairs); it is now the
  shallowest on SC_1 at n=90 (265), the pair network on SC_3 (93) and at
  n=44, always with about half the gates. Ladders on top help at n=44
  (−6 layers on SC_1, −19 % gates) and not at n=90 in this run. Against the
  routers at n=90 (Tket 689 / 1023 and Qiskit 744 / 948 on SC_1; 638 / 1963
  and 336 / 1420 on SC_3): shallowest by 2.6× and 3.6×, but still more gates
  than Qiskit (1626 vs 948 and 1420). The bootstrap is now the largest part
  of the pair network's RHG depth (44 of 82 CNOT layers at n=90).
  Ported: `swapnet/labelling.py` holds the threshold cost, both tables and the
  multi-chain search, and both network drivers use it. For the pair network
  the ghost is now an ordinary token of the search (no bootstrap, next entry
  but one), which helped further: RHG n=90 36 CNOT layers / 1282 CNOTs. The
  search is noisy: for the swap network at RHG n=90 the pipeline's 20 chains
  end between 3485 and 5046 CNOTs, 40 chains with another seed gave 3341, and
  the run above 2995. Open: make it reliable (more chains cost time linearly;
  a walk that returns to its last good labelling after a failed target, or a
  second stage that restarts from the best chains, are untried).
- **Dropping weak terms as an approximation (TRIED, small gain).**
  `src/experiments/term_dropping.py`, dense pattern, pair network, angles
  reduced modulo π, five instances per size; error is the state infidelity
  (exact for n ≤ 16, the proxy Σr²/4 at n = 32, which matches the exact value
  while it is small). Two ways of choosing the dropped terms: *threshold*
  (weakest fraction, then the usual relabel + cut) and *round cut* (anneal the
  labelling so that the pairs meeting in the last k rounds are the weakest,
  drop exactly those). At n = 32 (988 CNOTs, 77 CNOT layers) with the
  benchmark's uniform angles: threshold 5 % drops 25 terms, saves 2.7 % of
  the CNOTs and no depth at infidelity 0.02; threshold 10 % saves 4.4 % /
  1 % at 0.15; round cut 1 drops 14 terms and saves 3.0 % of CNOTs and 2.6 %
  of depth at 0.03; round cut 2 already costs 0.39. So one round is all that
  can be cut, and its share of the circuit shrinks as 1/n. A dropped term
  saves < 1 CNOT under the threshold rule (the CNOTs transport parities and
  are needed anyway) and ≈ 2 under the round cut. With many weak terms
  (θ ~ N(0, 0.4²)) more is possible: round cut 3 saves 9.3 % CNOTs / 7.8 %
  depth at 0.12, round cut 4 12.6 % / 10.4 % at 0.26. Conclusion: not worth
  it for uniform angles; revisit with the angle distribution of a trained
  model, together with the π/2 shift below.
- **Uniform angle shift before pruning (revisit with trained models).**
  Subtracting a constant c from every angle removes the gate
  C(c) = exp(−i·c/2·Σ_{a<b} Z_a Z_b) = exp(−i·c/4·((n−2w)² − n)), a phase in
  the Hamming weight w of the basis state. It is free only on a state of
  fixed Hamming weight; that is why the median shift in the constrained QAOA
  study (`op-optimization-demos/caqpo_v1/reports/s03_...`, Dicke start + XY
  mixer) costs nothing. An IQP circuit starts in |+⟩^n, which spreads over all
  weights, so the shift changes the output distribution: fidelity
  ≈ 1 − c²n²/8, the same as dropping n²/2 terms of angle c. Exceptions:
  c = π is free (flip every measured bit for even n, nothing for odd n) and
  c = π/2 is Clifford (C(π/2)|+⟩^n is a GHZ state up to single-qubit
  Cliffords, ≈ n−1 CNOTs on a line). So the usable choice is binary,
  c ∈ {0, π/2}, and for the benchmark's uniform angles it gains nothing: the
  shifted angles are still uniform modulo π. To do when we look at trained
  models (IQP Born machines): check whether the trained angles cluster near
  π/2 modulo π, and if so prepare the GHZ-type state, shift by π/2 and prune
  the small residual angles (`src/experiments/term_dropping.py` has the
  pruning part). On hardware with a native global ZZ/MS interaction any c is
  cheap.

- **The start is free: no bootstrap for the pair network (DONE, ported
  2026-12-21).** `strip_start` / `free_pair_network` in
  `swapnet/triangle_network.py`; checks and brute-force variants in
  `src/experiments/free_start.py`. The diagonal layer of an IQP circuit acts
  on |+⟩^n, and a CNOT whose target is still in |+⟩ is the identity
  (X|+⟩ = |+⟩), so it can be deleted and its effect kept as a relabelling of
  the wire: the wires may start with any invertible labelling, as they may end
  with any. `strip_start` drops every CNOT onto a wire that has had no Rz and
  has not been the control of a kept CNOT; this removes the whole bootstrap.
  The pipeline's network therefore starts with the pairs of the virtual row,
  the ghost is placed by the labelling search (or by trying every position,
  for the dense pattern), and `--bootstrap` keeps the old variant
  (`results/triangle_bootstrap.json`). Abstract CNOT layers / CNOTs, old →
  new: dense n=32 77 / 988 → 62 / 953 (2n−2 layers), sparse n=32 66 / 775 →
  47 / 712, RHG n=90 110 / 2784 → 36 / 1282, RHG n=127 44 / 2234, local 0 / 0
  (a chain is a tree, so every term is a starting label). Depth on the
  devices, paper convention: dense 247 (SC_1) / 99 (SC_3) / 252 (SC_5), sparse
  196 / 74 / 194, RHG n=90 151 / 50, below the fully connected baseline
  everywhere. Output distribution checked for 324 stripped circuits (n ≤ 12)
  and 12 compiled ones; every built network is checked term by term. The dense
  network is the U_P of Klaver et al., arXiv:2408.10907 (next entry); ghost
  position, swap parity and layer order cannot improve the depth 2n−2 (brute
  force, n = 6..10). This supersedes the bootstrap discussion in "Structured CNOT
  network on a line" above (ghosts with ancillas, bootstrap-free BFS) for IQP
  circuits. Still open:
  - single-qubit Z terms: they need a wire holding one qubit, which appears
    only next to the ghost; the network would have to run until every qubit
    with a Z term has passed the ghost, or apply them elsewhere;
  - `phase_polynomial/` (`uc_routing`, GraySynth variants) and the fused swap
    network do not use the rule; the swap network would gain at most its
    first CNOT layer, the routers only the first CNOT onto each qubit;
  - RHG n=127 still has no line in SC_3 (longest path ≤ 109), so the pair
    network's 44 layers there exist only on the reference chain.

- **Comparison with Klaver et al., Phys. Rev. A 113, 012443 (DONE,
  2026-12-22).** `src/experiments/klaver_compare.py`, figure
  `experiments/results/klaver_compare_n5.png`. Their U_P (Fig. 4(a)) was
  rebuilt from the figure: labels on all three spanning lines and the eight
  CNOT layers match. A spanning line is a row of the n qubits and one empty
  element (the ghost), a round is one CNOT on every edge of the line with the
  odd wires as controls and then the even ones: the pair network without
  bootstrap. Mirrored, their CNOT layers equal the pipeline's round rule layer
  by layer (n = 3..19), and the pipeline's dense network is that rule plus the
  removal of unread CNOTs. So for the dense pattern the two are one circuit,
  and theirs is the earlier one (arXiv August 2024). Differences, dense n=32,
  CNOTs / layers: paper 961 / 62 (with the 32 single-qubit terms), paper's
  CNOTs for pairs only 957 / 62, pipeline 953 / 62. They have no rule for
  patterns that are not dense. Two things taken from the paper, neither in the
  pipeline yet:
  - *One qubit as reference.* Their Table II notes that the circuit with local
    fields for n qubits serves n+1 qubits without them. A ZZ-only IQP circuit
    has even output parity, so one qubit can be dropped and its bit computed:
    n−1 wires, (n−2)²−1 CNOTs, 2n−4 layers (899 / 60 at n=32; on the devices
    243 / 96 / 245 instead of 247 / 99 / 252 in the paper's convention, gate
    errors −6 %). Distributions checked, dense n ≤ 9 and sparse n ≤ 10. To
    decide: it changes the physical qubit count and the routers could use it
    too (their circuit loses n−1 two-qubit terms).
  - *Rz on complete rows.* Same CNOTs, Rz only after every second round. No
    effect on the weighted depth. Paper's convention, dense n=32: 83 instead
    of 99 on SC_3 / SC_4 (CX native), but 264 instead of 247 on SC_1 (CZ
    native, where the delayed Rz hides in the Hadamard layers); sparse n=32 on
    SC_3 64–66 instead of 71–76; RHG no gain. Cheap option: compile both, keep
    the shallower, as for the two Tket placements.
  Also in the paper, untested here: a ladder of 2n qubits (two copies of the
  row running in opposite directions) halves the depth to 2⌈n/2⌉ with
  n²−n+1 CNOTs; for an IQP circuit the final X-basis decoding of the second
  rail is post-processing, so no mid-circuit measurement would be needed. The
  follow-up arXiv:2501.14020 ("Parity Twine") lowers the CNOT count on grids
  with qubits next to the path, at higher depth, and for heavy-hex uses a
  sub-graph only (its Appendix F was not read).

- **Devices without an n-qubit line (OPEN; first test 2026-12-22).** The only
  benchmark case is RHG n=127 on SC_3. The device graph has two missing
  couplers ((8,9) in the top row and the lower end of bridge 109), so its
  longest line found by hand is 104 qubits: off the line are 16 bridges that
  touch the line at two places, one bridge that touches it once, and a
  six-qubit branch (17, 12, 13, 11, 10, 9) behind line qubit 30.
  `src/experiments/sidings.py`: a qubit next to the line can hold the pair of a
  parked token u and a row token x. *Hop*: one CNOT from the line wire {x, y}
  turns {u, x} into {u, y}. *Exchange*: with line wires {a, b}, {b, c} and the
  siding {u, b}, three CNOTs (j → j−1, siding → j, j → j−1) give {a, u},
  {u, c}, {u, b}: u is in the row, b is parked. Both keep every wire on a pair.
  First test, dense pattern on a line with one siding (a T-shaped device),
  parked token hopping onto every arrival: fewer CNOTs than a line of the same
  size (944 against 960 at 33 tokens) but 1.7 times the depth (105 against 62
  layers), because the junction wire does a hop between its own CNOTs in every
  round; distributions checked up to 10 tokens. Options, in the order
  proposed:
  1. *Line with sidings, hops on demand.* For a sparse pattern a parked qubit
     has few terms, so it hops only when a partner is on its line wire. Needs
     the labelling search to place qubits on sidings (a table of which row
     positions pass which contact point in which round) and a builder with
     hops; a bridge of SC_3 has two contact points 10 to 26 positions apart.
     Target: RHG n=127 on SC_3, where the best router result is Qiskit's 516.
  2. *Exchanges and branches.* The same two moves let a parked token take a
     turn in the row, and let a branch behind a junction (the six-qubit one)
     act as a stack or a small row of its own. Needed for dense patterns
     (pairs of two parked tokens) and for devices that are trees.
  3. *Several lines joined by link qubits* (the rows of a heavy-hex device in
     parallel, bridges holding one token of each row). A link realises about
     two cross pairs per round, so this fits lattice patterns whose terms run
     between neighbouring rows, and is poor for dense ones (three quarters of
     all pairs would join rows that have no link).
  4. *Exact search on small graphs* (T, comb, star; pair labels only) for the
     minimum depth and for patterns in the optimal circuits, as was done for
     the line.

- **Two depth conventions, two-qubit depth and estimated fidelity (DONE,
  2026-12-21).** `benchmark/compile.py::gate_metrics` records every compiled
  circuit of every method twice: in the paper's convention (every native gate
  a layer) and, after merging single-qubit gates, as an error-weighted depth
  (two-qubit gate 1, physical single-qubit gate e1/e2, Rz 0), together with
  the two-qubit depth and the gate counts. Only gate errors are used; idle
  time is not charged anywhere. `benchmark/plot.py` draws Fig. 4, 5 and 6 in
  both conventions for the four methods (`plots/fig4_phase_diagrams/`,
  `plots/fig5_efficiency/`), and `experiments/fidelity_compare.py` prints the
  comparison with F = (1−e2)^N2 (1−e1)^N1. Dense n=32, weighted depth: pair
  network 62–74, swap network 96–122, routers 310–992; the paper's D* is 82
  on SC_5, so in this convention the pair network is below the boundary on
  all five devices for every pattern, with a small margin on SC_5 (74 and 57).
  Expected gate errors, dense on SC_1: 3.5 (pair) against 6.5–7.0 (routers);
  RHG n=90 on SC_1 is the one case where the routers are ahead (3.7–3.9
  against 4.7), because they need fewer two-qubit gates there. Open: the
  weighted depth is one reading of "take the single-qubit errors into
  account"; a per-qubit count of gate errors would treat the routers more
  kindly, since their qubits idle most of the time. Crosstalk and measurement
  are not modelled.

- **Minimum depth with a free start (exact for n ≤ 6, open beyond).**
  `src/experiments/free_start_exact.py` with `results/exact/free_layers.c`
  (the two-stage layer search from an arbitrary initial labelling). Minimum
  CNOT depth over the starting labellings: 3, 5, 7 for n = 4, 5, 6 (2n−5),
  against 3, 6, 10 for the pair network without bootstrap and 5, 8, 10 from
  single qubits. n=4 and 5 are exhaustive over all invertible labellings
  (20 160 and 9 999 360; none reaches depth 2 resp. 4); n=6 over the 8428 tree
  labellings (every wire a pair or a single qubit), of which 196 reach 7 and
  none 6; non-tree labellings for n=6 are not searched. Every optimal circuit
  is a *collector*: a wire with a fixed pair ab, next to it a wire that is a
  CNOT target in every layer, alternately from ab (switching a ↔ b) and from a
  stream wire that hands it the next qubit, and behind the stream wire a
  cascade of wires each feeding the next (all CNOTs point at the collector),
  ending in a weight-4 wire. The collector needs 2(n−2)−1 layers, hence 2n−5.
  One family is nested: from the labellings (0, 01, 12, 23[, 24[, 35]]) the
  gates alternate between (1>2, 4>3) and (3>2, 5>4), and the circuit for n is
  the circuit for n−1 plus one wire and two layers (`--draw`).
  The cascade wires hold successive differences of the stream, (1+σ)^j applied
  to the stream order, which are pairs only for j a power of two (distances 1,
  2, 4, 8 along the stream), so the pure cascade cannot cover all pairs among
  the stream qubits for large n. For n=7, depth 9 = 2n−5 from the 252
  collector labellings (`--shape collector`: fixed pair on wire 1, collector
  on wire 2, any spanning tree of the other five qubits behind it) gives no
  circuit: the search exhausts all 252 (`--time-limit 900`, 32 min on 7
  cores), so the collector does not reach 2n−5 at n=7.
  A free-start circuit for n+1 qubits follows from a single-qubit-start
  circuit for n (start with a star centred on one qubit), so the free-start
  minimum is at most 10 for n=7 and 14 for n=8. Open: the minimum for n ≥ 7
  (the search needs a better bound than "at most ⌊n/2⌋ new pairs per layer");
  a general pattern below 2n−2, for instance a collector at one end fed by
  something other than a cascade (a conveyor end delivers a new qubit only
  every four layers, half the rate a collector needs).

- **Patterns among the minimum-depth circuits from single qubits (TRIED: a
  common structure, no recursion).** The enumerated minimum-depth circuits
  (n = 4, 5, 6; `circuits/depth_n*/`) are collectors as well, with the stream
  started by a short staircase. Nesting exists but does not chain: 6 of the 12
  classes for n=5 start with a minimum-depth circuit for n=4 (on wires 0..3),
  all 12 for n=6 start with one for n=5 (always #7 or #9, two of the four
  with a weight-3 wire), but #7 and #9 contain no n=4 optimum and the n=7 example
  (depth 14, all weights ≤ 2, `circuits/depth_n7/depth_n7_example.png`)
  contains no n=6 optimum; its last qubit sweeps back across the line as a
  hub, one new pair per layer. The depth increments 3, 2, 4 are irregular. No
  rule that extends an optimum by one qubit was found. For IQP circuits the
  question is moot, since the start is free (entries above).

## Checked and rejected

- **Per-graph greedy swap network** (each round the maximum-weight set of
  non-overlapping fused swaps, bare swaps and standalone ZZs by coverage plus
  distance reduction). Beat the untruncated odd-even network on low-degree
  graphs but lost to the annealed truncation everywhere (sparse n=32 on SC_3:
  138 vs 110; RHG n=90: 160 vs 126), and above n≈18 on the 40% graphs its
  round count exceeded n: myopic matchings lose the odd-even schedule's
  parallelism. Removed.

- **Harvest two adjacencies per swap.** One adjacent transposition can create two
  never-seen pairs, which would bound the swap count of a dense layer on a line
  by (m − n + 1)/2 and the CX cost by ≈ 2.5·m. Exact BFS over the canonical
  state space (`src/swapnet/pair_cover_search.py`, elements relabelled by position so
  the state is the set of position pairs that have met) gives the true minimum
  s(n) = 1, 3, 6, 10, 15, 21, 28 for n = 3..9, i.e. s(n) = (n−1)(n−2)/2 =
  m − (n−1): one new pair per swap on average, the two-per-swap rate is never
  sustained. The saving over the odd-even network is n−1 CX out of 3·m (the
  initially adjacent pairs need no swap), and the minimum-swap sequences are
  sequential (12 swap layers at n=9 against 9 rounds), so nothing is gained in
  depth either.

- **Commute all SWAPs to the end and synthesize the permutation.** The SWAPs are
  there only to make pairs physically adjacent; commuting them away leaves the
  original non-local diagonal, which must be routed again. The final
  permutation is already free (it commutes with H^⊗n and both routers already
  omit it). Dense n=8 on a line: fused network 84 CX / depth 8, versus 146 CX /
  depth 102 after re-routing the "commuted" diagonal.
- **Synthesize each SWAP·ZZ block with 2 CX up to a diagonal (Shende–Bullock–
  Markov, quant-ph/0308033, Prop. V.2) and defer the diagonals.** The residual is
  forced to be ZZ(θ − π/2) on the same logical pair, so the deferred diagonal is
  a dense IQP diagonal with generic angles and needs routing itself; repeating
  the trick gives angles θ − π, which is the original diagonal up to local Z.
  The residual vanishes only when every θ = π/2, i.e. the Clifford case.
- **Prune angles close to π/2 as an approximation.** Angles are defined modulo
  π, so the residual of a pair is its distance to π/2 mod π. Snapping a pair
  saves exactly one CX (fused block 3 → 2, iSWAP) and no depth, since a swap
  network layer only gets shallower if every block in it is snapped. At n=12,
  snapping the nearest 20% saves 6.6% of CX and moves the output distribution
  by TVD ≈ 0.16 (50%: 0.43), growing with n. Rejected as an approximation.
  Open variant: treat it as an *exact* choice of circuit family (a fraction of
  angles fixed at the Clifford value π/2, or at 0 to sparsify the pattern);
  no approximation error, but the fraction that keeps sampling hard is open,
  and the gain is still gate count rather than depth.
