"""SAT formulation of the exact line search: is there a sequence of exactly L
nearest-neighbour CNOTs on n wires such that every weight-2 parity appears on some
wire at some step?  (Monotone in L: appending a CNOT never loses coverage.)
    uv run --with python-sat python sat_search.py n L [solver]
Encoding: one-hot move per step; wire contents as bits with frame axioms per wire;
E[s,w,p] -> (wire w holds exactly pair p after step s); each pair covered by some E.
Symmetry breaking: mirror (first move on the left half), no immediate repeat,
consecutive commuting moves in increasing edge order."""
import sys, time, itertools
from pysat.solvers import Solver
from pysat.formula import IDPool

n = int(sys.argv[1]); L = int(sys.argv[2]); solver_name = sys.argv[3] if len(sys.argv) > 3 else "cadical195"
MOVES = [(k, k + 1) for k in range(n - 1)] + [(k + 1, k) for k in range(n - 1)]   # (control, target)
edge = lambda j: min(MOVES[j])
PAIRS = list(itertools.combinations(range(n), 2))
pool = IDPool(); cl = []
m = lambda s, j: pool.id(("m", s, j))          # step s (1..L) uses move j
c = lambda s, w, q: pool.id(("c", s, w, q))    # after step s wire w contains qubit q
T = lambda s, w: pool.id(("T", s, w))          # step s targets wire w
E = lambda s, w, p: pool.id(("E", s, w, p))    # after step s wire w holds exactly pair p

for w in range(n):
    for q in range(n):
        cl.append([c(0, w, q) if w == q else -c(0, w, q)])
for s in range(1, L + 1):
    cl.append([m(s, j) for j in range(len(MOVES))])
    for j1 in range(len(MOVES)):
        for j2 in range(j1 + 1, len(MOVES)):
            cl.append([-m(s, j1), -m(s, j2)])
    for w in range(n):
        tj = [j for j in range(len(MOVES)) if MOVES[j][1] == w]
        cl.append([-T(s, w)] + [m(s, j) for j in tj])
        for j in tj:
            cl.append([T(s, w), -m(s, j)])
        for q in range(n):
            new, old = c(s, w, q), c(s - 1, w, q)
            cl.append([T(s, w), -new, old]); cl.append([T(s, w), new, -old])      # frame
            for j in tj:
                ctrl = c(s - 1, MOVES[j][0], q)
                cl += [[-m(s, j), -new, old, ctrl], [-m(s, j), -new, -old, -ctrl],
                       [-m(s, j), new, -old, ctrl], [-m(s, j), new, old, -ctrl]]  # new = old xor ctrl
    for w in range(n):
        for p in PAIRS:
            e = E(s, w, p)
            for q in range(n):
                cl.append([-e, c(s, w, q)] if q in p else [-e, -c(s, w, q)])
for p in PAIRS:
    cl.append([E(s, w, p) for s in range(1, L + 1) for w in range(n)])
# symmetry breaking
for j in range(len(MOVES)):
    if edge(j) > (n - 2) // 2:
        cl.append([-m(1, j)])
for s in range(1, L):
    for j in range(len(MOVES)):
        cl.append([-m(s, j), -m(s + 1, j)])                                  # repeat = identity
        for j2 in range(len(MOVES)):
            if not set(MOVES[j]) & set(MOVES[j2]) and edge(j) > edge(j2):
                cl.append([-m(s, j), -m(s + 1, j2)])                         # commuting: canonical order
print(f"n={n} L={L}: {pool.top} vars, {len(cl)} clauses, solver {solver_name}", flush=True)
t0 = time.time()
with Solver(name=solver_name, bootstrap_with=cl) as S:
    ok = S.solve()
    print(f"n={n} L={L}: {'SAT' if ok else 'UNSAT'} in {time.time() - t0:.0f}s", flush=True)
    if ok:
        model = set(v for v in S.get_model() if v > 0)
        for s in range(1, L + 1):
            j = next(j for j in range(len(MOVES)) if m(s, j) in model)
            print(f"  {MOVES[j][0]}->{MOVES[j][1]}")
