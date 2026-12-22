# All CNOT-optimal pair-cover schedules on a line, n = 4..7

Each schedule is a sequence of nearest-neighbour CNOTs on n wires (wire i starts
with x_i) after which every parity x_a⊕x_b has appeared on some wire, so an Rz
there (green box) implements any dense IQP layer up to a free final basis change.
Schedules are counted up to commuting gates on disjoint edges; one drawing per
mirror class (wire i ↔ n−1−i). Enumerated by `results/exact/enum_all.c`,
checked against an unrestricted brute force for n ≤ 6, every schedule replayed;
regenerate with `uv run python -m swapnet.exact_line`.

| n | optimum CNOTs | schedules | mirror classes | self-mirror | CNOT depth (min–max) | max parity weight (min–max) |
|---|---|---|---|---|---|---|
| 4 | 6 | 8 | 4 | 0 | 5–6 | 2–2 |
| 5 | 10 | 8 | 4 | 0 | 9–9 | 2–2 |
| 6 | 16 | 68 | 34 | 0 | 13–15 | 2–2 |
| 7 | 24 | 3740 | 1870 | 0 | 18–23 | 2–2 |

Per-n lists (sorted by CNOT depth, then max parity weight):

- [n = 4](n4/index.md)
- [n = 5](n5/index.md)
- [n = 6](n6/index.md)
- [n = 7](n7/index.md)
