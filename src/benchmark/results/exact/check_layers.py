"""Replay a layered circuit ('c>t c>t | c>t ...' lines on stdin): check gates are
nearest-neighbour and disjoint within each layer, and every pair is covered."""
import sys, itertools
n = int(sys.argv[1]); bad = 0; cnt = 0
pairs = {(1 << a) | (1 << b) for a, b in itertools.combinations(range(n), 2)}
for line in sys.stdin:
    if "|" not in line and ">" not in line or line.startswith(("FOUND", "NONE", "n=")): continue
    layers = [[tuple(map(int, g.split(">"))) for g in L.split()] for L in line.split("|")]
    w = [1 << i for i in range(n)]; seen = set(); ok = True
    for L in layers:
        used = [q for g in L for q in g]
        ok &= len(used) == len(set(used)) and all(abs(c - t) == 1 for c, t in L)
        new = list(w)
        for c, t in L:
            new[t] = w[t] ^ w[c]
            if new[t] in pairs: seen.add(new[t])
        w = new
    ok &= seen == pairs; cnt += 1; bad += not ok
    if cnt == 1: print(f"n={n}: depth {len(layers)}, {sum(map(len, layers))} CNOTs, {'VALID' if ok else 'INVALID'}")
if cnt > 1: print(f"n={n}: {cnt} circuits, {cnt - bad} valid")
