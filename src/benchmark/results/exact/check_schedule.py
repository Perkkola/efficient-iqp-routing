"""Independent check of a FOUND schedule: replay the CNOTs on n wires and verify
every weight-2 parity appeared on some wire.  Reads 'c->t' lines from stdin."""
import sys, re, itertools
n = int(sys.argv[1])
moves = [tuple(map(int, re.findall(r"\d+", l))) for l in sys.stdin if re.match(r"\s*\d+->\d+", l)]
w = [1 << i for i in range(n)]; seen = set()
for c, t in moves:
    assert abs(c - t) == 1, f"not nearest-neighbour: {c}->{t}"
    w[t] ^= w[c]
    if bin(w[t]).count("1") == 2: seen.add(w[t])
need = {(1 << a) | (1 << b) for a, b in itertools.combinations(range(n), 2)}
rank_ok = len({x for x in w}) == n
print(f"n={n}: {len(moves)} CNOTs, {len(seen)}/{len(need)} pairs covered -> {'VALID' if seen == need else 'INVALID'}")
