/* Minimum-depth pair-cover circuits on a line from a GIVEN initial labelling.
 *
 * Same two-stage layer search as layers.c (layer topologies depth-first, the
 * set of surviving direction choices kept per topology prefix), but the wires
 * do not have to start with single qubits: wire i starts with the parity
 * init[i] (a bit mask over the n qubits).  For an IQP circuit the start is
 * free, because a CNOT whose target is still in |+> acts as the identity, so
 * any invertible labelling of the wires costs nothing.  Pairs already present
 * in the initial labelling count as covered.
 *
 *   free_layers n D            reads initial labellings from stdin, one per
 *                              line (n masks, decimal), and prints for each
 *                              "FOUND d <circuit>" for the smallest d <= D with
 *                              a circuit of depth d, or "NONE" (none up to D)
 *   free_layers n D from D0    the same, but only depths D0..D are tried
 *
 * Circuits are ASAP-layered (every gate in layer L >= 2 shares a wire with a
 * gate of layer L-1) and no gate repeats the gate on the same edge of the
 * previous layer.                                                            */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define MAXN 12
#define MAXD 40
typedef struct { uint16_t w[MAXN]; uint64_t seen; uint16_t pdir; int32_t parent; } St;

static int n, D, npairs, half;
static uint64_t ALL;
static int pidx[1 << MAXN];
static int ntopo; static uint16_t topo_mask[1 << (MAXN - 1)];
static int seqT[MAXD + 1];
static St *lvl[MAXD + 1]; static size_t cap[MAXD + 1], cnt[MAXD + 1];
static int found; static unsigned long long topos, states;

static int asap_ok(uint16_t prev, uint16_t m) {
    if (!prev) return 1;
    uint16_t near = prev | (uint16_t)(prev << 1) | (uint16_t)(prev >> 1);
    return (m & ~near) == 0;
}
static void apply(const uint16_t *w, uint16_t m, uint16_t dirs, uint16_t *out, uint64_t *seen) {
    memcpy(out, w, sizeof(uint16_t) * (size_t)n);
    for (int k = 0; k < n - 1; k++) if (m >> k & 1) {
        int c = (dirs >> k & 1) ? k + 1 : k, t = (dirs >> k & 1) ? k : k + 1;
        out[t] = w[t] ^ w[c];
        int pi = pidx[out[t]]; if (pi >= 0) *seen |= 1ULL << pi;
    }
}
static void push(int j, const St *s) {
    if (cnt[j] == cap[j]) { cap[j] = cap[j] ? 2 * cap[j] : 4096; lvl[j] = realloc(lvl[j], cap[j] * sizeof(St)); if (!lvl[j]) { puts("OOM"); exit(3); } }
    lvl[j][cnt[j]++] = *s;
}
static int cmpst(const void *a, const void *b) {
    const St *x = a, *y = b; int c = memcmp(x->w, y->w, sizeof(uint16_t) * (size_t)n); if (c) return c;
    if (x->pdir != y->pdir) return x->pdir - y->pdir;
    return __builtin_popcountll(y->seen) - __builtin_popcountll(x->seen);
}
static size_t expand(int j, int ti, uint16_t prev, int depth) {
    uint16_t m = topo_mask[ti]; cnt[j] = 0;
    if (!asap_ok(prev, m)) return 0;
    for (size_t i = 0; i < cnt[j - 1]; i++) {
        St *s = &lvl[j - 1][i];
        for (uint32_t d = m;; d = (d - 1) & m) {                 /* subsets of m as directions */
            uint16_t both = prev & m;                              /* same edge, same direction, consecutive: cancels */
            if (!(both & ~(s->pdir ^ (uint16_t)d))) {
                St t; t.seen = s->seen; apply(s->w, m, (uint16_t)d, t.w, &t.seen);
                if (npairs - __builtin_popcountll(t.seen) <= (depth - j) * half) { t.pdir = (uint16_t)d; t.parent = (int32_t)i; push(j, &t); }
            }
            if (!d) break;
        }
    }
    if (!cnt[j]) return 0;
    qsort(lvl[j], cnt[j], sizeof(St), cmpst);
    size_t out = 0, grp = 0;
    for (size_t i = 0; i < cnt[j]; i++) {
        St *s = &lvl[j][i];
        if (i == 0 || memcmp(s->w, lvl[j][grp].w, sizeof(uint16_t) * (size_t)n) || s->pdir != lvl[j][grp].pdir) grp = out;
        int dom = 0; for (size_t q = grp; q < out; q++) if ((lvl[j][q].seen & s->seen) == s->seen) { dom = 1; break; }
        if (!dom) { if (out != i) lvl[j][out] = *s; out++; }
    }
    cnt[j] = out; states += out; return out;
}
static void print_layers(int j, int si) {
    uint16_t ds[MAXD + 1];
    for (int d = j; d >= 1; d--) { ds[d] = lvl[d][si].pdir; si = lvl[d][si].parent; }
    for (int d = 1; d <= j; d++) {
        uint16_t m = topo_mask[seqT[d]];
        for (int k = 0; k < n - 1; k++) if (m >> k & 1) printf("%d>%d ", (ds[d] >> k & 1) ? k + 1 : k, (ds[d] >> k & 1) ? k : k + 1);
        printf(d < j ? "| " : "\n");
    }
}
static int dfs(int j, int depth) {
    for (size_t i = 0; i < cnt[j]; i++) if (lvl[j][i].seen == ALL) { found = 1; printf("FOUND %d ", j); if (j) print_layers(j, (int)i); else printf("\n"); return 1; }
    if (j == depth) return 0;
    uint16_t prev = j ? topo_mask[seqT[j]] : 0;
    for (int ti = 0; ti < ntopo; ti++) {
        seqT[j + 1] = ti; topos++;
        if (expand(j + 1, ti, prev, depth) && dfs(j + 1, depth)) return 1;
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: free_layers n D [from D0] < labellings\n"); return 2; }
    n = atoi(argv[1]); D = atoi(argv[2]); half = n / 2;
    int D0 = (argc > 4 && !strcmp(argv[3], "from")) ? atoi(argv[4]) : 0;
    memset(pidx, -1, sizeof pidx);
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) pidx[(1 << a) | (1 << b)] = npairs++;
    ALL = (1ULL << npairs) - 1;
    for (int m = 1; m < (1 << (n - 1)); m++) if (!(m & (m >> 1))) topo_mask[ntopo++] = (uint16_t)m;
    char line[1024];
    while (fgets(line, sizeof line, stdin)) {
        St s0; memset(&s0, 0, sizeof s0); s0.parent = -1;
        char *p = line; int ok = 1;
        for (int i = 0; i < n; i++) { char *e; long v = strtol(p, &e, 10); if (e == p) { ok = 0; break; } s0.w[i] = (uint16_t)v; p = e; int pi = pidx[v]; if (pi >= 0) s0.seen |= 1ULL << pi; }
        if (!ok) continue;
        found = 0;
        for (int depth = D0; depth <= D && !found; depth++) {
            if (npairs - __builtin_popcountll(s0.seen) > depth * half) continue;
            cnt[0] = 0; push(0, &s0);
            dfs(0, depth);
        }
        if (!found) printf("NONE\n");
        fflush(stdout);
    }
    return 0;
}
