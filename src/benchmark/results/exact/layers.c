/* Minimum-depth pair-cover circuits on a line, after the two-stage scheme of
 * Li et al. (arXiv:2607.24195).  A LAYER is a set of CNOTs on disjoint
 * nearest-neighbour edges; its TOPOLOGY is the set of active edges (a matching
 * of the path), its INSTANTIATION the direction of each active CNOT.
 *
 * Only ASAP-layered circuits are generated: every gate in layer L >= 2 shares a
 * wire with some gate of layer L-1 (its edge is within distance 1 of an edge
 * active in L-1).  Every circuit has exactly one ASAP layering and it achieves
 * the circuit's depth, so this loses nothing and removes the many ways of
 * sliding gates with slack between layers.  A gate equal to the gate on the
 * same edge in the previous layer cancels with it and is excluded.
 *
 *   layers n D find  D_prefix worker workers
 *       stage 1 enumerates topology sequences depth-first (prefixes of length
 *       D_prefix are independent tasks); stage 2 keeps, per topology prefix,
 *       the set of surviving instantiation states (wire contents, covered
 *       pairs, previous layer), deduplicated and dominance-pruned (same
 *       contents and previous layer, covered set contained in another's).
 *       A prefix whose set becomes empty or cannot cover the remaining pairs
 *       in the remaining layers (at most floor(n/2) new pairs per layer) is cut.
 *       Prints FOUND + one circuit, or NONE.
 *   layers n D enum [first_topology]
 *       plain DFS over full layers with the same rules and a memo of dead
 *       states; prints every ASAP circuit of depth <= D that covers all pairs
 *       and stops at the layer where coverage completes, one per line, layers
 *       separated by '|'.                                                     */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define MAXN 10
#define MAXD 40
typedef struct { uint16_t w[MAXN]; uint64_t seen; uint16_t prev; uint16_t pdir; int32_t parent; uint16_t dirs; } St;

static int n, D, npairs, half;
static uint64_t ALL;
static int pidx[1 << 12];
static int ntopo; static uint16_t topo_mask[1 << 10]; static int topo_size[1 << 10];
static int seqT[MAXD + 1];
static struct timespec t0;
static double elapsed(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return (t.tv_sec - t0.tv_sec) + 1e-9 * (t.tv_nsec - t0.tv_nsec); }

/* edge k active in mask m; dirs bit k: 0 = k->k+1, 1 = k+1->k */
static int asap_ok(uint16_t prev, uint16_t m) {
    if (!prev) return 1;                                    /* first layer */
    uint16_t near = prev | (uint16_t)(prev << 1) | (uint16_t)(prev >> 1);
    return (m & ~near) == 0;
}
static void apply(const uint16_t *w, uint16_t m, uint16_t dirs, uint16_t *out, uint64_t *seen) {
    memcpy(out, w, sizeof(uint16_t) * (size_t)n);
    for (int k = 0; k < n - 1; k++) if (m >> k & 1) {
        int c = (dirs >> k & 1) ? k + 1 : k, t = (dirs >> k & 1) ? k : k + 1;
        out[t] = w[t] ^ w[c];                               /* disjoint edges: read old values */
        int pi = pidx[out[t]]; if (pi >= 0) *seen |= 1ULL << pi;
    }
}
static int cancels(uint16_t prev, uint16_t pdir, uint16_t m, uint16_t dirs) {
    uint16_t both = prev & m;                               /* same edge, same direction, consecutive */
    return (both & ~(pdir ^ dirs)) != 0;
}

/* ---------------- find mode: two-stage ---------------- */
static St *lvl[MAXD + 1]; static size_t cap[MAXD + 1], cnt[MAXD + 1];
static int found = 0, Dp, worker, workers; static unsigned long long prefixes = 0, topos = 0, states = 0;
static void push(int j, const St *s) {
    if (cnt[j] == cap[j]) { cap[j] = cap[j] ? 2 * cap[j] : 4096; lvl[j] = realloc(lvl[j], cap[j] * sizeof(St)); if (!lvl[j]) { puts("OOM"); exit(3); } }
    lvl[j][cnt[j]++] = *s;
}
static int cmpst(const void *a, const void *b) {
    const St *x = a, *y = b; int c = memcmp(x->w, y->w, sizeof(uint16_t) * (size_t)n); if (c) return c;
    if (x->prev != y->prev) return x->prev - y->prev; if (x->pdir != y->pdir) return x->pdir - y->pdir;
    int px = __builtin_popcountll(x->seen), py = __builtin_popcountll(y->seen); return py - px;
}
static size_t expand(int j, int ti) {
    uint16_t m = topo_mask[ti]; cnt[j] = 0;
    for (size_t i = 0; i < cnt[j - 1]; i++) {
        St *s = &lvl[j - 1][i];
        if (!asap_ok(s->prev, m)) continue;                 /* same for all states of a prefix, cheap */
        for (uint32_t d = 0; d < (1u << (n - 1)); d++) {
            if (d & ~m) continue;                           /* iterate subsets of m as directions */
            if (cancels(s->prev, s->pdir, m, (uint16_t)d)) continue;
            St t; t.seen = s->seen; apply(s->w, m, (uint16_t)d, t.w, &t.seen);
            int left = D - j, need = npairs - __builtin_popcountll(t.seen);
            if (need > left * half) continue;
            t.prev = m; t.pdir = (uint16_t)d; t.parent = (int32_t)i; t.dirs = (uint16_t)d;
            push(j, &t);
        }
    }
    if (!cnt[j]) return 0;
    qsort(lvl[j], cnt[j], sizeof(St), cmpst);
    size_t out = 0, grp = 0;
    for (size_t i = 0; i < cnt[j]; i++) {
        St *s = &lvl[j][i];
        if (i == 0 || memcmp(s->w, lvl[j][grp].w, sizeof(uint16_t) * (size_t)n) || s->prev != lvl[j][grp].prev || s->pdir != lvl[j][grp].pdir) grp = out;
        int dom = 0; for (size_t q = grp; q < out; q++) if ((lvl[j][q].seen & s->seen) == s->seen) { dom = 1; break; }
        if (!dom) { if (out != i) lvl[j][out] = *s; out++; }
    }
    cnt[j] = out; states += out; return out;
}
static void print_layers(int j, int si) {
    uint16_t ms[MAXD + 1], ds[MAXD + 1];
    for (int d = j; d >= 1; d--) { ms[d] = topo_mask[seqT[d]]; ds[d] = lvl[d][si].dirs; si = lvl[d][si].parent; }
    for (int d = 1; d <= j; d++) {
        for (int k = 0; k < n - 1; k++) if (ms[d] >> k & 1) printf("%d>%d ", (ds[d] >> k & 1) ? k + 1 : k, (ds[d] >> k & 1) ? k : k + 1);
        printf(d < j ? "| " : "\n");
    }
}
static int dfs_find(int j) {
    for (size_t i = 0; i < cnt[j]; i++) if (lvl[j][i].seen == ALL) {
        found = 1; printf("FOUND depth %d in %.0fs, %llu topologies, %llu states\n", j, elapsed(), topos, states); print_layers(j, (int)i); return 1; }
    if (j == D) return 0;
    if (j == Dp && prefixes++ % (unsigned)workers != (unsigned)worker) return 0;
    for (int ti = 0; ti < ntopo; ti++) {
        seqT[j + 1] = ti; topos++;
        if (expand(j + 1, ti) && dfs_find(j + 1)) return 1;
    }
    return 0;
}

/* ---------------- enum mode: DFS with dead-state memo ---------------- */
static uint64_t *mk1, *mk2; static size_t mmask, mused = 0; static unsigned long long nsol = 0;
static uint16_t em[MAXD + 1], ed[MAXD + 1];
static size_t mslot(uint64_t a, uint64_t b) { uint64_t h = a * 0x9E3779B97F4A7C15ULL ^ (b + 0x632BE59BD9B4E019ULL) * 0xBF58476D1CE4E5B9ULL; h ^= h >> 29; return (size_t)h & mmask; }
static void mkey(const uint16_t *w, uint64_t seen, int depth, uint16_t prev, uint16_t pdir, uint64_t *a, uint64_t *b) {
    uint64_t x = 0; for (int i = 0; i < n; i++) x = x * 1021 + w[i];        /* n<=8: w < 256 */
    *a = (x << 1) | 1; *b = seen | ((uint64_t)depth << 36) | ((uint64_t)prev << 42) | ((uint64_t)pdir << 52);
}
static int isdead(uint64_t a, uint64_t b) { for (size_t s = mslot(a, b);; s = (s + 1) & mmask) { if (!mk1[s]) return 0; if (mk1[s] == a && mk2[s] == b) return 1; } }
static void setdead(uint64_t a, uint64_t b) { if (mused * 10 > (mmask + 1) * 7) return; size_t s = mslot(a, b); while (mk1[s]) s = (s + 1) & mmask; mk1[s] = a; mk2[s] = b; mused++; }
static int first_topo = -1;
static int dfs_enum(int j, const uint16_t *w, uint64_t seen, uint16_t prev, uint16_t pdir) {
    if (seen == ALL) {
        for (int d = 1; d <= j; d++) { for (int k = 0; k < n - 1; k++) if (em[d] >> k & 1) printf("%d>%d ", (ed[d] >> k & 1) ? k + 1 : k, (ed[d] >> k & 1) ? k : k + 1); printf(d < j ? "| " : "\n"); }
        nsol++; return 1;
    }
    if (j == D) return 0;
    if (npairs - __builtin_popcountll(seen) > (D - j) * half) return 0;
    uint64_t a, b; mkey(w, seen, j, prev, pdir, &a, &b);
    if (isdead(a, b)) return 0;
    int any = 0;
    for (int ti = 0; ti < ntopo; ti++) {
        if (j == 0 && first_topo >= 0 && ti != first_topo) continue;
        uint16_t m = topo_mask[ti];
        if (!asap_ok(prev, m)) continue;
        for (uint32_t d = 0; d < (1u << (n - 1)); d++) {
            if (d & ~m) continue;
            if (cancels(prev, pdir, m, (uint16_t)d)) continue;
            uint16_t w2[MAXN]; uint64_t s2 = seen; apply(w, m, (uint16_t)d, w2, &s2);
            em[j + 1] = m; ed[j + 1] = (uint16_t)d;
            any |= dfs_enum(j + 1, w2, s2, m, (uint16_t)d);
        }
    }
    if (!any) setdead(a, b);
    return any;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: layers n D find Dp worker workers | layers n D enum [first]\n"); return 2; }
    n = atoi(argv[1]); D = atoi(argv[2]); half = n / 2;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    memset(pidx, -1, sizeof pidx);
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) pidx[(1 << a) | (1 << b)] = npairs++;
    ALL = (1ULL << npairs) - 1;
    for (int m = 1; m < (1 << (n - 1)); m++) if (!(m & (m >> 1))) { topo_mask[ntopo] = (uint16_t)m; topo_size[ntopo] = __builtin_popcount(m); ntopo++; }
    uint16_t w0[MAXN]; for (int i = 0; i < n; i++) w0[i] = 1 << i;
    if (!strcmp(argv[3], "find")) {
        Dp = argc > 4 ? atoi(argv[4]) : 0; worker = argc > 5 ? atoi(argv[5]) : 0; workers = argc > 6 ? atoi(argv[6]) : 1;
        St s0; memset(&s0, 0, sizeof s0); memcpy(s0.w, w0, sizeof w0); s0.parent = -1; push(0, &s0);
        printf("n=%d D=%d find: %d layer topologies, worker %d/%d prefix %d\n", n, D, ntopo, worker, workers, Dp); fflush(stdout);
        dfs_find(0);
        if (!found) printf("NONE: exhausted in %.0fs, %llu topologies, %llu states\n", elapsed(), topos, states);
    } else {
        if (argc > 4) first_topo = atoi(argv[4]);
        mmask = (1UL << 26) - 1; mk1 = calloc(mmask + 1, 8); mk2 = calloc(mmask + 1, 8);
        dfs_enum(0, w0, 0, 0, 0);
        fprintf(stderr, "n=%d D=%d enum (first topology %d): %llu circuits, %zu dead states, %.0fs\n", n, D, first_topo, nsol, mused, elapsed());
    }
    return 0;
}
