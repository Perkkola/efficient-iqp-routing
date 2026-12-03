# Routing ideas backlog

Ideas for the second phase (efficient routing of diagonal / IQP circuits), with
the status of each after a first check. Baseline numbers are in `src/benchmark/`.

## Open

- **Fuse SWAP with the ZZ of the swapped pair.** DONE for the dense pattern in
  `src/swapnet_iqp.py` (odd-even transposition network on a path embedded in
  the device, SWAP·ZZ(θ) = CX Rz CX CX, 3·m CX, n rounds). Dense n=32 depths
  327 (SC_1/SC_2), 134 (SC_3/SC_4), 420 (SC_5) against 444–3358 for pytket and
  Sabre, below the paper's D_FC everywhere because the paper's natural-order
  schedule is not depth-optimal (round-robin: 315 / 99 / 254). SC_1–SC_4 move
  below D*. Still open: a better rebase of the CX chains for the CZ and ECR
  gate sets. On fSim hardware the block is one native gate, fSim(π/2, 2θ+π) up
  to local Z rotations.
- **Sparse / RHG on a line: truncated odd-even network with an annealed
  labelling.** DONE in `src/pattern_swapnet.py`. Sparse n=32: 110 on SC_3 /
  273 on SC_1 against 496–659 / 1132–1331 for the routers; RHG n=90: 126 on
  SC_3 / 347 on SC_1 against 350–638 / 689–759. Edges adjacent at the start
  on the wrong parity must get a standalone ZZ before round 1. The cut is
  limited by the near-bipartite structure of the pairs the network meets
  early (28 of 32 rounds for 40% graphs; degree bound 16–18).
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
  state space (`src/pair_cover_search.py`, elements relabelled by position so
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
