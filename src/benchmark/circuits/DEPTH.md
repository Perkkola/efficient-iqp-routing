# All minimum-depth pair-cover circuits on a line

Same problem as the CNOT optima in `README.md`, but minimising CNOT layers (gates on
disjoint wires share a layer) at any CNOT count. Found by the two-stage layer search
`results/exact/layers.c` (layer topologies enumerated, CNOT directions solved per
topology prefix, after Li et al. arXiv:2607.24195). Every ASAP-layered circuit of
minimum depth is enumerated; circuits from which one CNOT can be removed while still
covering every pair are dropped; one drawing per mirror class, with a barrier after
every layer. Regenerate with `uv run python -m swapnet.exact_line --kind depth`.

| n | minimum depth | pair network depth | circuits | mirror classes | CNOTs (min–max) | max parity weight (min–max) |
|---|---|---|---|---|---|---|
| 4 | 5 | 7 | 4 | 2 | 6–6 | 2–2 |
| 5 | 8 | 10 | 24 | 12 | 11–14 | 2–3 |
| 6 | 10 | 12 | 24 | 12 | 20–22 | 4–4 |

n = 7: minimum depth 14 (pair network 15). Depth 13 is excluded by exhaustive search
(`layers 7 13 find`, two workers, 19 CPU-days, no circuit); the depth-14 circuits are not enumerated, as that needs the whole
depth-14 space. One example, 28 CNOTs (not necessarily the fewest at this depth),
max parity weight 2, drawn in [depth_n7/depth_n7_example.png](depth_n7/depth_n7_example.png):

    1>0 | 2>1 | 0>1 3>2 | 2>3 | 2>1 4>3 | 3>2 5>4 | 2>1 3>4 6>5 | 0>1 2>3 5>4 | 1>2 4>3 | 1>0 3>2 4>5 | 2>1 3>4 | 0>1 2>3 5>4 | 1>2 4>3 | 2>3

Per-n lists (sorted by CNOT count, then max parity weight):

- [n = 4](depth_n4/index.md)
- [n = 5](depth_n5/index.md)
- [n = 6](depth_n6/index.md)
