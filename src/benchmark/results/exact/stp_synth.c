/* Two-stage exact search for the line problem, after Li et al., "Parallelizable
 * exact synthesis of quantum circuits via semi-tensor product" (arXiv:2607.24195):
 *   stage 1 enumerates circuit TOPOLOGIES = sequences of undirected nearest-
 *   neighbour partial gates (edge k = wires k,k+1), in a depth-first prefix tree;
 *   stage 2 instantiates the partial gates (control/target decision per gate).
 * Our target is free (any final parity matrix) and the constraint is that every
 * weight-2 parity appears on some wire, so the paper's target-based pruning does
 * not apply; instead the decision solver runs INCREMENTALLY along the topology
 * prefix: each prefix carries the set of its still-viable instantiations (wire
 * contents, covered pairs, last direction), deduplicated and dominance-pruned
 * (same contents, covered set contained in another's), and a decision is
 * eliminated as soon as its waste (gates that created no new pair) exceeds W.
 * A prefix with no surviving instantiation is pruned.  Topology prefixes of
 * depth D are independent tasks distributed over workers (the paper's
 * parallelism).  Symmetry breaking: mirror image (first edge on the left half),
 * consecutive commuting gates in increasing edge order, two consecutive gates on
 * the same edge must have opposite directions (same direction = identity).
 *   stp_synth n g D worker workers        (g = total gates = pairs + W)
 * Prints FOUND + the schedule, or NONE (exhausted).                            */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define MAXN 12
#define MAXG 80
typedef struct { uint16_t w[MAXN]; uint64_t seen; int32_t parent; uint8_t dir; uint8_t ld; } State;

static int n, g, W, D, worker, workers, npairs;
static uint64_t ALL;
static int pidx[1 << 12];
static State *lvl[MAXG + 1]; static size_t cap[MAXG + 1], cnt[MAXG + 1];
static int topo[MAXG + 1];
static unsigned long long topologies = 0, states_total = 0, prefixes = 0, max_live = 0;
static int found = 0, found_depth = 0, found_state = 0;
static struct timespec t0;

static double elapsed(void) {
    struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t);
    return (t.tv_sec - t0.tv_sec) + 1e-9 * (t.tv_nsec - t0.tv_nsec);
}
static void push(int j, const State *s) {
    if (cnt[j] == cap[j]) { cap[j] = cap[j] ? cap[j] * 2 : 1024; lvl[j] = realloc(lvl[j], cap[j] * sizeof(State)); if (!lvl[j]) { fprintf(stderr, "out of memory\n"); exit(3); } }
    lvl[j][cnt[j]++] = *s;
}
static int cmp_state(const void *a, const void *b) {
    const State *x = a, *y = b;
    int c = memcmp(x->w, y->w, sizeof(uint16_t) * (size_t)n);
    if (c) return c;
    if (x->ld != y->ld) return x->ld - y->ld;
    int px = __builtin_popcountll(x->seen), py = __builtin_popcountll(y->seen);
    if (px != py) return py - px;                 /* more covered first */
    return (x->seen > y->seen) - (x->seen < y->seen);
}
/* apply edge k to level j-1, producing level j; returns number of surviving states */
static size_t expand(int j, int k, int same_edge) {
    cnt[j] = 0;
    for (size_t i = 0; i < cnt[j - 1]; i++) {
        const State *s = &lvl[j - 1][i];
        uint16_t p = s->w[k] ^ s->w[k + 1];
        int pi = pidx[p];
        uint64_t seen = s->seen;
        if (pi >= 0) seen |= 1ULL << pi;
        int waste = j - __builtin_popcountll(seen);
        if (waste > W) continue;
        for (int dir = 0; dir < 2; dir++) {
            if (same_edge && dir == s->ld) continue;
            State t = *s; t.seen = seen; t.parent = (int32_t)i; t.dir = (uint8_t)dir; t.ld = (uint8_t)dir;
            if (dir == 0) t.w[k + 1] = p; else t.w[k] = p;
            push(j, &t);
        }
    }
    if (cnt[j] == 0) return 0;
    /* dedup + dominance: sort by (w, ld, popcount desc); keep a state unless an
       already-kept state with the same (w, ld) covers a superset of its pairs */
    qsort(lvl[j], cnt[j], sizeof(State), cmp_state);
    size_t out = 0, grp = 0;
    for (size_t i = 0; i < cnt[j]; i++) {
        State *s = &lvl[j][i];
        if (i == 0 || memcmp(s->w, lvl[j][grp].w, sizeof(uint16_t) * (size_t)n) != 0 || s->ld != lvl[j][grp].ld) grp = out;
        int dominated = 0;
        for (size_t q = grp; q < out; q++)
            if ((lvl[j][q].seen & s->seen) == s->seen) { dominated = 1; break; }
        if (!dominated) { if (out != i) lvl[j][out] = *s; out++; }
    }
    cnt[j] = out;
    states_total += out;
    if (out > max_live) max_live = out;
    return out;
}
static void report(int j, int si) {
    /* walk parents to recover the schedule */
    int edges[MAXG + 1], dirs[MAXG + 1];
    for (int d = j; d >= 1; d--) { edges[d] = topo[d]; dirs[d] = lvl[d][si].dir; si = lvl[d][si].parent; }
    printf("FOUND %d CNOTs (%d waste) in %.0fs, %llu topologies, %llu states, max live %llu\n", j, j - npairs, elapsed(), topologies, states_total, max_live);
    for (int d = 1; d <= j; d++) { int k = edges[d]; printf("  %d->%d\n", dirs[d] == 0 ? k : k + 1, dirs[d] == 0 ? k + 1 : k); }
    fflush(stdout);
}
static int dfs(int j) {           /* lvl[j] holds the viable instantiations of topo[1..j] */
    if (found) return 1;
    for (size_t i = 0; i < cnt[j]; i++)
        if (lvl[j][i].seen == ALL) { found = 1; report(j, (int)i); return 1; }
    if (j == g) return 0;
    if (j == D) {                 /* prefix task assignment */
        if (prefixes++ % (unsigned long long)workers != (unsigned long long)worker) return 0;
    }
    int prev = j >= 1 ? topo[j] : -1;
    for (int k = 0; k < n - 1; k++) {
        if (j == 0 && k > (n - 2) / 2) continue;                       /* mirror */
        if (prev >= 0 && abs(k - prev) >= 2 && k < prev) continue;       /* commuting: canonical order */
        topo[j + 1] = k;
        topologies++;
        if (expand(j + 1, k, prev == k) == 0) continue;
        if (dfs(j + 1)) return 1;
    }
    return 0;
}
int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: stp_synth n g D worker workers\n"); return 2; }
    n = atoi(argv[1]); g = atoi(argv[2]); D = atoi(argv[3]); worker = atoi(argv[4]); workers = atoi(argv[5]);
    clock_gettime(CLOCK_MONOTONIC, &t0);
    memset(pidx, -1, sizeof pidx); npairs = 0;
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) pidx[(1 << a) | (1 << b)] = npairs++;
    ALL = (npairs == 64) ? ~0ULL : ((1ULL << npairs) - 1);
    W = g - npairs;
    if (W < 0) { printf("NONE: g below the number of pairs\n"); return 0; }
    State s0; memset(&s0, 0, sizeof s0);
    for (int i = 0; i < n; i++) s0.w[i] = 1 << i;
    s0.parent = -1; s0.ld = 2;
    push(0, &s0);
    printf("n=%d g=%d (W=%d) worker %d/%d prefix-depth %d\n", n, g, W, worker, workers, D); fflush(stdout);
    dfs(0);
    if (!found) printf("NONE: exhausted in %.0fs, %llu topologies, %llu states, max live %llu\n", elapsed(), topologies, states_total, max_live);
    return 0;
}
