# Routing ideas backlog

Ideas for the second phase (efficient routing of diagonal / IQP circuits), with
the status of each after a first check. Baseline numbers are in `src/benchmark/`.

## Open

- **Fuse SWAP with the ZZ of the swapped pair.** DONE for the dense pattern in
  `src/swapnet/swapnet_iqp.py` (odd-even transposition network on a path embedded in
  the device, SWAP·ZZ(θ) = CX Rz CX CX, 3·m CX, n rounds). Dense n=32 depths
  327 (SC_1/SC_2), 134 (SC_3/SC_4), 420 (SC_5) against 444–3358 for pytket and
  Sabre, below the paper's D_FC everywhere because the paper's natural-order
  schedule is not depth-optimal (round-robin: 315 / 99 / 254). SC_1–SC_4 move
  below D*. Still open: a better rebase of the CX chains for the CZ and ECR
  gate sets. On fSim hardware the block is one native gate, fSim(π/2, 2θ+π) up
  to local Z rotations.
- **Sparse / RHG on a line: truncated odd-even network with an annealed
  labelling.** DONE in `src/swapnet/pattern_swapnet.py`. Sparse n=32: 110 on SC_3 /
  273 on SC_1 against 496–659 / 1132–1331 for the routers; RHG n=90: 126 on
  SC_3 / 347 on SC_1 against 350–638 / 689–759. Edges adjacent at the start
  on the wrong parity must get a standalone ZZ before round 1. The cut is
  limited by the near-bipartite structure of the pairs the network meets
  early (28 of 32 rounds for 40% graphs; degree bound 16–18).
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
- **Structured CNOT network on a line (open).** Exact search: the minimum number
  of nearest-neighbour CNOT layers realising every pair parity on a line is 5,
  8, 10 for n = 4, 5, 6 (≈ 2n−2 layers, ≈ 1.3 CNOTs per pair) against 3n CX
  layers and 3 CNOTs per pair for the fused swap network. The optimal schedules
  use only the triangle rule (x_a⊕x_b) ⊕ (x_b⊕x_c) = x_a⊕x_c between
  neighbouring pair-wires plus one many-body reservoir wire. A closed-form
  network with this structure would cut the dense depth by ~1.6× below the
  swap network; it is also the right notion of "Gray code" for k=2 brackets
  (a walk in the line graph of the interaction graph, not a cyclic code over
  2^{m−1} subsets).
- **2D networks for RHG.** RHG n=127 does not fit on a line in SC_3 (bipartite,
  longest path ≤ 109). The degree bound (16–18 for sparse n=32, 4 for RHG)
  is far below the line's 28 / 37 rounds; a swap network on the 2D device
  graph itself (or a tree embedding) is the way to approach it.
- **Phase-polynomial synthesis instead of routing.** Each ZZ_ab(θ) is a phase on
  the parity x_a ⊕ x_b. Synthesize a CX parity network directly on the hardware
  graph (architecture-aware phase polynomial synthesis) so parities are shared
  between pairs and the per-pair cost is not tied to a SWAP. Compare with the
  fused swap network on the benchmark topologies.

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
