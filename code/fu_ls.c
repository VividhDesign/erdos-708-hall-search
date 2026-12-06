/* fu_ls.c: local search for a window of L consecutive integers that holds few elements of
   U = union of dZ over a list of moduli d (all built from a few small primes).

   The window is {x, x+1, ..., x+L-1}. Only x mod p^e matters for each prime p (e = largest exponent of
   p in any d), and by the Chinese remainder theorem these residues can be chosen independently.

   stdin:  L  K  then K lines "p e"  then M  then M lines "w  k1 f1  k2 f2 ..." (w factors, k = prime index)
           then  iters seed
   stdout: best count, then the residues r_k (x = r_k mod p_k^e_k), one per line.
*/
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXK 64
#define MAXM 4096
#define MAXW 8

static int L, K, M, W;
static int P[MAXK], E[MAXK], MOD[MAXK];
static int dw[MAXM], dk[MAXM][MAXW], df[MAXM][MAXW];
static uint64_t *bits[MAXK];   /* bits[k][(r*E[k] + (f-1))*W + w] */
static int *inv[MAXK], ninv[MAXK];  /* d's that involve prime k */

static uint64_t rng = 88172645463325252ULL;
static uint64_t xr(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }

static inline const uint64_t *B(int k, int r, int f) { return bits[k] + ((size_t)r * E[k] + (f - 1)) * W; }

static void cover_d(int i, const int *r, uint64_t *out)
{
    const uint64_t *b0 = B(dk[i][0], r[dk[i][0]], df[i][0]);
    for (int w = 0; w < W; w++) out[w] = b0[w];
    for (int j = 1; j < dw[i]; j++) {
        const uint64_t *b = B(dk[i][j], r[dk[i][j]], df[i][j]);
        for (int w = 0; w < W; w++) out[w] &= b[w];
    }
}

static int count_all(const int *r)
{
    uint64_t cov[64] = {0}, tmp[64];
    for (int i = 0; i < M; i++) { cover_d(i, r, tmp); for (int w = 0; w < W; w++) cov[w] |= tmp[w]; }
    int c = 0;
    for (int w = 0; w < W; w++) c += __builtin_popcountll(cov[w]);
    return c;
}

/* best residue for coordinate k with the others fixed; returns its count and sets r[k] */
static int descend_k(int *r, int k)
{
    static uint64_t base[64], cov[64], tmp[64];
    static char inv_k[MAXM];
    memset(inv_k, 0, (size_t)M);
    for (int j = 0; j < ninv[k]; j++) inv_k[inv[k][j]] = 1;
    memset(base, 0, sizeof base);
    for (int i = 0; i < M; i++) if (!inv_k[i]) { cover_d(i, r, tmp); for (int w = 0; w < W; w++) base[w] |= tmp[w]; }
    int best = 1 << 30, nbest = 0, keep = r[k];
    for (int v = 0; v < MOD[k]; v++) {
        r[k] = v;
        for (int w = 0; w < W; w++) cov[w] = base[w];
        for (int j = 0; j < ninv[k]; j++) { cover_d(inv[k][j], r, tmp); for (int w = 0; w < W; w++) cov[w] |= tmp[w]; }
        int c = 0;
        for (int w = 0; w < W; w++) c += __builtin_popcountll(cov[w]);
        if (c < best) { best = c; nbest = 1; keep = v; }
        else if (c == best && (int)(xr() % (uint64_t)(++nbest)) == 0) keep = v;
    }
    r[k] = keep;
    return best;
}

int main(void)
{
    if (scanf("%d %d", &L, &K) != 2) return 1;
    W = (L + 63) / 64;
    if (W > 64 || K > MAXK) return 2;
    for (int k = 0; k < K; k++) {
        if (scanf("%d %d", &P[k], &E[k]) != 2) return 1;
        MOD[k] = 1;
        for (int e = 0; e < E[k]; e++) MOD[k] *= P[k];
    }
    if (scanf("%d", &M) != 1 || M > MAXM) return 3;
    for (int i = 0; i < M; i++) {
        if (scanf("%d", &dw[i]) != 1 || dw[i] > MAXW) return 4;
        for (int j = 0; j < dw[i]; j++) if (scanf("%d %d", &dk[i][j], &df[i][j]) != 2) return 1;
    }
    long iters; unsigned long long seed;
    if (scanf("%ld %llu", &iters, &seed) != 2) return 1;
    rng ^= seed * 0x9E3779B97F4A7C15ULL; if (!rng) rng = 1;
    for (int k = 0; k < K; k++) {
        bits[k] = calloc((size_t)MOD[k] * E[k] * W, sizeof(uint64_t));
        int pf = 1;
        for (int f = 1; f <= E[k]; f++) {
            pf *= P[k];
            for (int r = 0; r < MOD[k]; r++) {
                uint64_t *b = bits[k] + ((size_t)r * E[k] + (f - 1)) * W;
                for (int j = 0; j < L; j++) if ((r + j) % pf == 0) b[j >> 6] |= 1ULL << (j & 63);
            }
        }
        inv[k] = malloc(sizeof(int) * (size_t)M); ninv[k] = 0;
    }
    for (int i = 0; i < M; i++) for (int j = 0; j < dw[i]; j++) inv[dk[i][j]][ninv[dk[i][j]]++] = i;

    int r[MAXK], best_r[MAXK], best = 1 << 30;
    int order[MAXK];
    for (int k = 0; k < K; k++) order[k] = k;
    for (long it = 0; it < iters; it++) {
        if (it == 0 || it % 50 == 0) {            /* restart from random residues */
            for (int k = 0; k < K; k++) r[k] = (int)(xr() % (uint64_t)MOD[k]);
        } else {                                  /* perturb the best-so-far a little */
            memcpy(r, best_r, sizeof(int) * (size_t)K);
            int np = 1 + (int)(xr() % 4);
            for (int z = 0; z < np; z++) { int k = (int)(xr() % (uint64_t)K); r[k] = (int)(xr() % (uint64_t)MOD[k]); }
        }
        int cur = count_all(r), improved = 1;
        while (improved) {
            improved = 0;
            for (int k = K - 1; k > 0; k--) { int j = (int)(xr() % (uint64_t)(k + 1)); int s = order[k]; order[k] = order[j]; order[j] = s; }
            for (int z = 0; z < K; z++) {
                int c = descend_k(r, order[z]);
                if (c < cur) { cur = c; improved = 1; }
            }
        }
        if (cur < best) {
            best = cur; memcpy(best_r, r, sizeof(int) * (size_t)K);
            fprintf(stderr, "iter %ld: best %d\n", it, best);
        }
    }
    if (count_all(best_r) != best) { fprintf(stderr, "internal mismatch\n"); return 5; }
    printf("%d\n", best);
    for (int k = 0; k < K; k++) printf("%d\n", best_r[k]);
    return 0;
}
