/* Enumerate ALL minimum-CNOT schedules for the line problem: sequences of g
 * nearest-neighbour CNOTs on n wires (wire i starts with x_i) such that every
 * weight-2 parity appears on some wire.  One representative per commutation
 * class: gates on disjoint edges commute, and on a line the rule "never a
 * commuting pair in decreasing edge order" picks exactly one ordering per
 * class (if a can move left past b u, some adjacent pair in b u a is a
 * commuting descent).  Two equal consecutive gates cancel and are excluded.
 * Mirror images are NOT removed here (done in post-processing).
 * Dead states (contents, covered set, waste, last gate) are memoised; live
 * subtrees are explored completely, so every solution is printed.
 *   enum_all n g [first_edge]      prints one line per solution: "c>t c>t ..." */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static int n, g, W, npairs, first_edge = -1;
static uint64_t ALL;
static int pidx[1 << 12];
static uint16_t w[16];
static int mc[64], mt[64];
static unsigned long long nsol = 0;
/* dead-state set: open addressing on (k1,k2) */
static uint64_t *tk1, *tk2; static size_t tmask, tused = 0;
static void keyof(uint64_t seen, int waste, int last, uint64_t *k1, uint64_t *k2) {
    uint64_t a = 0; for (int i = 0; i < n; i++) a = (a << 8) | w[i];   /* n<=8 */
    *k1 = a | 1ULL << 63; *k2 = seen | ((uint64_t)waste << 40) | ((uint64_t)(last + 1) << 48);
}
static size_t slot(uint64_t k1, uint64_t k2) {
    uint64_t h = k1 * 0x9E3779B97F4A7C15ULL ^ (k2 + 0x632BE59BD9B4E019ULL) * 0xBF58476D1CE4E5B9ULL;
    h ^= h >> 29; return (size_t)h & tmask;
}
static int dead(uint64_t k1, uint64_t k2) {
    for (size_t s = slot(k1, k2);; s = (s + 1) & tmask) {
        if (tk1[s] == 0) return 0;
        if (tk1[s] == k1 && tk2[s] == k2) return 1;
    }
}
static void mark_dead(uint64_t k1, uint64_t k2) {
    if (tused * 10 > (tmask + 1) * 7) return;              /* table full: just stop memoising */
    size_t s = slot(k1, k2);
    while (tk1[s] != 0) s = (s + 1) & tmask;
    tk1[s] = k1; tk2[s] = k2; tused++;
}
/* move id: 2k = (k -> k+1), 2k+1 = (k+1 -> k) */
static int dfs(int depth, uint64_t seen, int last) {
    if (seen == ALL) {                                     /* optimal: depth == g necessarily */
        for (int i = 0; i < depth; i++) printf("%d>%d%c", mc[i], mt[i], i + 1 < depth ? ' ' : '\n');
        nsol++; return 1;
    }
    if (depth == g) return 0;
    int waste = depth - __builtin_popcountll(seen);
    int remaining = g - depth, need = npairs - __builtin_popcountll(seen);
    if (need > remaining) return 0;
    uint64_t k1, k2; keyof(seen, waste, last, &k1, &k2);
    if (dead(k1, k2)) return 0;
    int any = 0;
    for (int m = 0; m < 2 * (n - 1); m++) {
        int k = m >> 1, c = (m & 1) ? k + 1 : k, t = (m & 1) ? k : k + 1;
        if (depth == 0 && first_edge >= 0 && k != first_edge) continue;
        if (m == last) continue;                           /* identical consecutive gates cancel */
        if (last >= 0) { int lk = last >> 1; if (abs(k - lk) >= 2 && k < lk) continue; }  /* canonical order */
        uint16_t v = w[t] ^ w[c]; int pi = pidx[v];
        int useful = (pi >= 0 && !((seen >> pi) & 1));
        if (!useful && waste >= W) continue;
        uint16_t old = w[t]; w[t] = v; mc[depth] = c; mt[depth] = t;
        any |= dfs(depth + 1, useful ? seen | 1ULL << pi : seen, m);
        w[t] = old;
    }
    if (!any) mark_dead(k1, k2);
    return any;
}
int main(int argc, char **argv) {
    n = atoi(argv[1]); g = atoi(argv[2]); if (argc > 3) first_edge = atoi(argv[3]);
    memset(pidx, -1, sizeof pidx);
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) pidx[(1 << a) | (1 << b)] = npairs++;
    ALL = (1ULL << npairs) - 1; W = g - npairs;
    tmask = (1UL << 27) - 1; tk1 = calloc(tmask + 1, 8); tk2 = calloc(tmask + 1, 8);
    for (int i = 0; i < n; i++) w[i] = 1 << i;
    dfs(0, 0, -1);
    fprintf(stderr, "n=%d g=%d first_edge=%d: %llu solutions, %zu dead states memoised\n", n, g, first_edge, nsol, tused);
    return 0;
}
