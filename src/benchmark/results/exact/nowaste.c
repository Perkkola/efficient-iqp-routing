/* Exact search: nearest-neighbour CNOT schedule on a line of n wires creating
 * every weight-2 parity, with at most W "wasted" CNOTs (results that are not new
 * pairs; any weight allowed).  DFS with a 128-bit-fingerprint transposition
 * table; the work is split over workers by prefixes of length D.
 *   nowaste n W seconds D worker workers
 * Prints FOUND + schedule, NONE (subtree exhausted), or TIMEOUT.               */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

static int n, W, D, worker, workers, npairs;
static double tlimit;
static int pidx[1 << 12];
static uint64_t ALL;
static struct timespec t0;
static unsigned long long nodes = 0, tt_hits = 0;
static uint64_t *tt; static size_t tt_mask;
static int tr_c[128], tr_t[128];
static int timed_out = 0;

static double elapsed(void) {
    struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t);
    return (t.tv_sec - t0.tv_sec) + 1e-9 * (t.tv_nsec - t0.tv_nsec);
}
static inline void fingerprint(const uint16_t *w, uint64_t seen, int waste, uint64_t *h1, uint64_t *h2) {
    uint64_t a = 1469598103934665603ULL, b = 0x9E3779B97F4A7C15ULL;
    for (int i = 0; i < n; i++) {
        a ^= w[i]; a *= 1099511628211ULL;
        b += (uint64_t)w[i] * 0xBF58476D1CE4E5B9ULL; b ^= b >> 31; b *= 0x94D049BB133111EBULL;
    }
    a ^= seen; a *= 1099511628211ULL; a ^= (uint64_t)waste; a *= 1099511628211ULL;
    b ^= seen * 0x2545F4914F6CDD1DULL; b += waste; b ^= b >> 29; b *= 0xBF58476D1CE4E5B9ULL; b ^= b >> 32;
    if (a == 0) a = 1;
    *h1 = a; *h2 = b;
}
/* returns 1 if found */
static int dfs(uint16_t *w, uint64_t seen, int waste, int depth) {
    nodes++;
    if (seen == ALL) return 1;
    if ((nodes & 0xFFFFF) == 0 && elapsed() > tlimit) { timed_out = 1; return 0; }
    uint64_t h1, h2; fingerprint(w, seen, waste, &h1, &h2);
    size_t ix = (size_t)(h1 & tt_mask) * 2;
    if (tt[ix] == h1 && tt[ix + 1] == h2) { tt_hits++; return 0; }
    /* useful moves first, then waste moves */
    for (int pass = 0; pass < 2; pass++) {
        if (pass == 1 && waste >= W) break;
        for (int k = 0; k < n - 1; k++) {
            for (int d = 0; d < 2; d++) {
                int c = d ? k + 1 : k, t = d ? k : k + 1;
                uint16_t v = w[t] ^ w[c];
                int i = pidx[v];
                int useful = (i >= 0 && !((seen >> i) & 1));
                if (pass == 0 && !useful) continue;
                if (pass == 1 && useful) continue;
                if (depth == 0 && k > (n - 2) / 2) continue;   /* mirror symmetry */
                uint16_t old = w[t]; w[t] = v;
                tr_c[depth] = c; tr_t[depth] = t;
                int r = dfs(w, useful ? (seen | (1ULL << i)) : seen, waste + (useful ? 0 : 1), depth + 1);
                w[t] = old;
                if (r) return 1;
                if (timed_out) return 0;
            }
        }
    }
    tt[ix] = h1; tt[ix + 1] = h2;
    return 0;
}
/* enumerate prefixes of length D; run dfs from those assigned to this worker */
static long long prefix_no = 0;
static int found = 0;
static void prefixes(uint16_t *w, uint64_t seen, int waste, int depth) {
    if (found || timed_out) return;
    if (depth == D) {
        if (prefix_no++ % workers != worker) return;
        if (dfs(w, seen, waste, depth)) found = 1;
        return;
    }
    for (int k = 0; k < n - 1; k++) for (int d = 0; d < 2; d++) {
        if (depth == 0 && k > (n - 2) / 2) continue;
        int c = d ? k + 1 : k, t = d ? k : k + 1;
        uint16_t v = w[t] ^ w[c]; int i = pidx[v];
        int useful = (i >= 0 && !((seen >> i) & 1));
        if (!useful && waste >= W) continue;
        uint16_t old = w[t]; w[t] = v; tr_c[depth] = c; tr_t[depth] = t;
        prefixes(w, useful ? (seen | (1ULL << i)) : seen, waste + (useful ? 0 : 1), depth + 1);
        w[t] = old;
        if (found || timed_out) return;
    }
}
int main(int argc, char **argv) {
    if (argc < 7) { fprintf(stderr, "usage: nowaste n W seconds D worker workers\n"); return 2; }
    n = atoi(argv[1]); W = atoi(argv[2]); tlimit = atof(argv[3]); D = atoi(argv[4]);
    worker = atoi(argv[5]); workers = atoi(argv[6]);
    int log2tt = argc > 7 ? atoi(argv[7]) : 25;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    memset(pidx, -1, sizeof pidx); npairs = 0;
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) pidx[(1 << a) | (1 << b)] = npairs++;
    ALL = (npairs == 64) ? ~0ULL : ((1ULL << npairs) - 1);
    tt_mask = ((size_t)1 << log2tt) - 1;
    tt = calloc(((size_t)1 << log2tt) * 2, sizeof(uint64_t));
    if (!tt) { fprintf(stderr, "no memory\n"); return 2; }
    uint16_t w[16]; for (int i = 0; i < n; i++) w[i] = 1 << i;
    printf("n=%d W=%d depth=%d worker %d/%d prefix-depth %d tt=2^%d\n", n, W, npairs + W, worker, workers, D, log2tt);
    fflush(stdout);
    prefixes(w, 0, 0, 0);
    if (found) {
        printf("FOUND %d CNOTs (%d waste) in %.0fs, %llu nodes\n", npairs + W, W, elapsed(), nodes);
        for (int i = 0; i < npairs + W; i++) printf("  %d->%d\n", tr_c[i], tr_t[i]);
        /* count actual length: the trace may be shorter if fewer waste moves were used */
    } else if (timed_out) {
        printf("TIMEOUT after %.0fs, %llu nodes, %llu tt hits, prefix %lld\n", elapsed(), nodes, tt_hits, prefix_no);
    } else {
        printf("NONE: exhausted in %.0fs, %llu nodes, %llu tt hits\n", elapsed(), nodes, tt_hits);
    }
    return 0;
}
