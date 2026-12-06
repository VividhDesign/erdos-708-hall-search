/* search.c: the search of Theorem 5 (THEORY.md) in C, for pair_hall_fast.py.

   Build (together with pairgap.c):
       clang -O2 -shared -fPIC -o pairgap.so pairgap.c search.c        (gcc works too)

   This is the loop of pair_hall.check_t, step for step:
     - the candidates (index 0..n-1, sorted by value) arrive from Python with their single gaps hi[i];
     - for each center a in increasing order, active = {b < a : hi[b] >= a}, in the same order as in
       pair_hall.py;
     - if |active| + 1 >= t, star = {b in active : edge(a, b, a)};
     - if |star| + 1 > best, the graph on star with the edges edge(b, b', a) is built, and its largest
       clique is found;
     - best is replaced when a clique of size w with w + 1 > best turns up.
   The clique step only needs to know whether a clique of size w >= best exists, and the largest one if
   so. max_clique is told the current best and searches for larger cliques only. That changes nothing
   in the result: pair_hall.py ignores cliques with w + 1 <= best as well.

   edge(u, v, L) is "L < G_t(S_u u S_v)", decided as in pair_hall_fast.edge: a stored exact gap, a stored
   "G <= L0" from the bounds, pair_bound_mm (pairgap.c), and finally pair_gap (pairgap.c). The stored
   facts live in a hash table. A pair can only be tested at centers a <= min(hi[u], hi[v]), so when the
   table fills up it is rebuilt without the pairs that can no longer be tested. "pairs" counts every
   pair the first time it is tested, as len(cache) does in pair_hall.py.

   max_clique is a branch and bound on bitsets with greedy colouring bounds (the MCQ / BBMC scheme of
   Tomita and of San Segundo). Vertices are relabelled by decreasing degree first. pair_hall_fast.py
   checks it against networkx on random graphs ("test" mode).

   With use_lb = 1 the search also uses lower bounds for unions of three or more of the sets S_x
   (section "union lower bounds" below): a clique of t vertices is only reported if no bound rules it
   out, and it is reported as a "survivor", not as a violator.
*/
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

int64_t pair_gap(int64_t a, const int64_t *pa, int64_t ca, int64_t b, const int64_t *pb, int64_t cb,
                 int64_t N, int64_t t, int64_t cap);
int64_t pair_bound_mm(int64_t mnu, int64_t mxu, const int64_t *du, int64_t nu,
                      int64_t mnv, int64_t mxv, const int64_t *dv, int64_t nv,
                      int64_t L, int64_t t, int64_t exact_k);
void win_minmax(const int64_t *p, int64_t c, int64_t per, int64_t L, int64_t *mn, int64_t *mx);

/* ------------------------------------------------------------------ maximum clique */

typedef struct {
    int n, W;
    const uint64_t *adj;        /* row v: W words */
    int best;
    int *cur, *bestc;
    int64_t nodes;
    int err;
} clq_t;

static int ctz64(uint64_t x) { return __builtin_ctzll(x); }

static void clq_expand(clq_t *q, uint64_t *P, int depth)
{
    int n = q->n, W = q->W;
    q->nodes++;
    uint64_t *buf = (uint64_t *)malloc(sizeof(uint64_t) * (size_t)(3 * W) + sizeof(int) * (size_t)(2 * n));
    if (!buf) { q->err = 1; return; }
    uint64_t *U = buf, *Q = buf + W, *NP = buf + 2 * W;
    int *order = (int *)(buf + 3 * W), *color = order + n;
    int cnt = 0, k = 0;
    memcpy(U, P, sizeof(uint64_t) * (size_t)W);
    for (;;) {                                   /* greedy colouring of P, colour classes in turn */
        int any = 0;
        for (int w = 0; w < W; w++) if (U[w]) { any = 1; break; }
        if (!any) break;
        k++;
        memcpy(Q, U, sizeof(uint64_t) * (size_t)W);
        for (int w = 0; w < W; w++) {
            while (Q[w]) {
                int v = w * 64 + ctz64(Q[w]);
                const uint64_t *av = q->adj + (size_t)v * W;
                for (int x = w; x < W; x++) Q[x] &= ~av[x];
                Q[w] &= ~(1ULL << (v & 63));
                U[w] &= ~(1ULL << (v & 63));
                order[cnt] = v;
                color[cnt] = k;
                cnt++;
            }
        }
    }
    for (int i = cnt - 1; i >= 0; i--) {
        if (depth + color[i] <= q->best) break;  /* P now has colour number <= color[i] */
        int v = order[i];
        const uint64_t *av = q->adj + (size_t)v * W;
        int nonempty = 0;
        for (int w = 0; w < W; w++) { NP[w] = P[w] & av[w]; nonempty |= NP[w] != 0; }
        q->cur[depth] = v;
        if (!nonempty) {
            if (depth + 1 > q->best) {
                q->best = depth + 1;
                memcpy(q->bestc, q->cur, sizeof(int) * (size_t)(depth + 1));
            }
        } else {
            clq_expand(q, NP, depth + 1);
            if (q->err) break;
        }
        P[v >> 6] &= ~(1ULL << (v & 63));
    }
    free(buf);
}

/* adj: n rows of W = (n + 63)/64 words, symmetric, no loops. Looks for a clique with more than lb
   vertices. Returns the size w of a largest clique if w > lb, and writes its vertices to out;
   otherwise returns lb. Returns -1 if memory runs out. */
static int max_clique_bits(int n, const uint64_t *adj, int lb, int *out, int64_t *nodes)
{
    if (n == 0) return lb < 0 ? 0 : lb;
    int W = (n + 63) / 64;
    int *deg = (int *)malloc(sizeof(int) * (size_t)n);
    int *perm = (int *)malloc(sizeof(int) * (size_t)n);     /* new label -> old label */
    int *inv = (int *)malloc(sizeof(int) * (size_t)n);
    uint64_t *adj2 = (uint64_t *)calloc((size_t)n * W, sizeof(uint64_t));
    uint64_t *P = (uint64_t *)calloc((size_t)W, sizeof(uint64_t));
    int *cur = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    int *bestc = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    int res = -1;
    if (!deg || !perm || !inv || !adj2 || !P || !cur || !bestc) goto done;
    for (int v = 0; v < n; v++) {
        int d = 0;
        for (int w = 0; w < W; w++) d += __builtin_popcountll(adj[(size_t)v * W + w]);
        deg[v] = d;
        perm[v] = v;
    }
    for (int i = 1; i < n; i++) {                /* insertion sort by decreasing degree (stable) */
        int x = perm[i], j = i - 1;
        while (j >= 0 && deg[perm[j]] < deg[x]) { perm[j + 1] = perm[j]; j--; }
        perm[j + 1] = x;
    }
    for (int i = 0; i < n; i++) inv[perm[i]] = i;
    for (int i = 0; i < n; i++) {
        const uint64_t *row = adj + (size_t)perm[i] * W;
        for (int w = 0; w < W; w++) {
            uint64_t x = row[w];
            while (x) {
                int u = w * 64 + ctz64(x);
                x &= x - 1;
                int j = inv[u];
                adj2[(size_t)i * W + (j >> 6)] |= 1ULL << (j & 63);
            }
        }
    }
    for (int i = 0; i < n; i++) P[i >> 6] |= 1ULL << (i & 63);
    clq_t q = { n, W, adj2, lb, cur, bestc, 0, 0 };
    clq_expand(&q, P, 0);
    if (q.err) goto done;
    if (nodes) *nodes += q.nodes;
    res = q.best;
    if (q.best > lb)
        for (int i = 0; i < q.best; i++) out[i] = perm[bestc[i]];
done:
    free(deg); free(perm); free(inv); free(adj2); free(P); free(cur); free(bestc);
    return res;
}

/* For the self-test: the same from an n x n 0/1 byte matrix. */
int64_t max_clique_bytes(int64_t n, const uint8_t *A, int64_t lb, int64_t *out)
{
    int W = (int)((n + 63) / 64);
    uint64_t *adj = (uint64_t *)calloc((size_t)(n > 0 ? n : 1) * (size_t)(W > 0 ? W : 1), sizeof(uint64_t));
    int *o = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    if (!adj || !o) { free(adj); free(o); return -1; }
    for (int64_t i = 0; i < n; i++)
        for (int64_t j = 0; j < n; j++)
            if (i != j && A[i * n + j]) adj[i * W + (j >> 6)] |= 1ULL << (j & 63);
    int r = max_clique_bits((int)n, adj, (int)lb, o, NULL);
    if (r > lb) for (int i = 0; i < r; i++) out[i] = o[i];
    free(adj);
    free(o);
    return r;
}

/* ------------------------------------------------------------------ union lower bounds ("lb" mode)

   Why they can be used. A violator T of size t with center a = max T has a run I of max A >= a
   consecutive integers with |N(T) n I| <= t - 1, and so a run W of exactly L = a consecutive integers
   (inside I) with |U_C n W| <= t - 1 for every C in T, where U_C is the union of the S_x, x in C.
   So if a lower bound for min_W |U_C n W| over runs W of length L is >= t, no violator with center a
   contains C. (This is the same reason why the pair test may be made at L = a.)

   The block bound. For C = (c_1, ..., c_k) in some order and every run W,
       |U_C n W| = sum_i |(S_{c_i} n W) \ U_{i-1}|  >=  sum_i max(0, mn(c_i) - ov_i),
   where U_{i-1} = S_{c_1} u ... u S_{c_{i-1}}, mn(x) = min_W |S_x n W| (exact, from win_minmax) and ov_i
   is an upper bound for max_W |S_{c_i} n U_{i-1} n W|. For S_v = union of the dZ (d = v/q, q a
   component of v) and U = union of the eZ (e in a list of moduli), S_v n U is the union of the
   lattices lcm(d, e)Z. Those that are multiples of others are dropped. Each of the rest is assigned to
   the d it came from, and lies in dZ, so
       max_W |S_v n U n W|  <=  sum_d min(c(d), sum of c(l) over the lattices l assigned to d),
   where c(x) = (L - 1)/x + 1 is the largest number of multiples of x in L consecutive integers.

   The sequential Bonferroni bound. For the moduli D_1 < D_2 < ... of U_C, multiples dropped,
       |U_C n W|  >=  sum_i max(0, floor(L/D_i) - K1_i),
   where K1_i = sum of c(l) over the lattices lcm(D_i, D_j), j < i, multiples dropped. floor(L/D_i) is
   the smallest number of multiples of D_i in L consecutive integers, and K1_i bounds how many of them
   are multiples of an earlier D_j.

   The general form (THEORY.md, Lemma 5.3). For ANY list e_1, ..., e_m of moduli whose lattices e_iZ
   have union U, and any sets R_i of moduli whose lattices together contain e_iZ n (e_1Z u ... u
   e_{i-1}Z) (a "cover"), every run W of L consecutive integers has
       |U n W|  >=  sum_i max(0, floor(L/e_i) - sum of c(l) over l in R_i),
   because the i-th term is at most the number of multiples of e_i in W that are not multiples of an
   earlier e_j. Any term may be replaced by anything smaller (0 included). The sequential bound is the
   case e = D, R_i = the lcm(D_i, D_j), j < i, multiples dropped (dropping a multiple of another
   element keeps the union, and only lowers the sum).

   The Bonferroni filter (bonf_state, bonf_cand). At a node with the moduli pm = D_1 < ... < D_np of
   U_C (reduced), the cover R_i of each D_i is built once: the lcm(D_i, D_j), j < i, in increasing order,
   multiples dropped, with S_i = the sum of their c. Taken in increasing order, an element that is kept
   is never dropped later, so S_i only grows while R_i is built; once it reaches floor(L/D_i), the term
   of D_i is counted as 0 from then on ("inactive"). Otherwise r_i = floor(L/D_i) - S_i > 0. For a
   candidate v with moduli X, let X' be the x in X that are not multiples of any D_j, with multiples
   among themselves dropped. The list is pm and X' merged in increasing order (its union is U_{C u v}):
     - D_i inactive: term 0. D_i with some x in X' dividing it: term 0 (then x < D_i and D_iZ lies in
       xZ). Otherwise its cover is R_i with the lcm(D_i, x), x in X', x < D_i, added, multiples dropped
       (sum S'), and its term is max(0, min(r_i, floor(L/D_i) - S')): the min with r_i is a smaller
       value, so still allowed, and it makes every term at most r_i.
     - x in X': its cover is the lcm(x, f), f in pm or X', f < x, multiples dropped.
   This is the bound above for that list and those covers, so the search may drop v from the subtree
   when it is >= t. It is at most (sum of the r_i) + (the X' terms), so a candidate for which that is
   already below t is kept without the rest of the work. The order of the D_i in the list is the
   increasing one; only the order in which the terms are added up (largest r_i first) is changed, so
   that the sum reaches t, when it does, as early as possible.

   The search (lb_search_bits). Like max_clique, but it looks for cliques of target = t - 1 star
   vertices (t vertices with the center) only. At a node with clique C (the center first, then the
   vertices in the order they were chosen) it first drops from the candidate set P every v with
   blockLB(C, v) >= t, and then every v whose Bonferroni filter bound for C u {v} is >= t. The colouring
   bound is applied to what is left. A clique of t vertices that is
   reached is checked once more with the sequential Bonferroni bound. If that is below t as well, the
   clique is a "survivor": these bounds cannot rule it out. The search then stops and reports it.
   A violator T with center a is never cut off: no prefix of T, in any order, has a bound >= t, so no
   vertex of T is dropped while the clique so far is part of T, and the colouring bound counts the
   vertices of T that are left (they form a clique, so they have different colours). So if no center
   has a survivor, there is no violator of size t.
   At the root, C = {center}, and both bounds for {center, v} are <= t - 1 for every star vertex v,
   because the pair test has already shown a run of length L with at most t - 1 elements of S_a u S_v.
   So nothing may be dropped there. That is counted ("root_filtered") and checked by pair_hall_fast.py: a nonzero
   count would mean a wrong bound.

   Products: lcm(x, y) is computed with an overflow check. A lattice that does not fit in 63 bits
   counts as holding at most one element of any window (true, as L < 2^63), and it is never used to
   drop another lattice and never dropped itself (both safe).
*/

typedef struct { int64_t v; int g; } lat_t;

static int64_t sgcd(int64_t x, int64_t y)
{
    while (y) { int64_t r = x % y; x = y; y = r; }
    return x;
}

static int64_t lcm_sat(int64_t x, int64_t y)
{
    int64_t r;
    if (__builtin_mul_overflow(x / sgcd(x, y), y, &r)) return INT64_MAX;
    return r;
}

static int64_t cmult(int64_t x, int64_t L) { return (L - 1) / x + 1; }

static int cmp64s(const void *x, const void *y)
{
    int64_t a = *(const int64_t *)x, b = *(const int64_t *)y;
    return (a > b) - (a < b);
}

static int cmp_lat(const void *x, const void *y)    /* by value, then by group (deterministic) */
{
    const lat_t *a = (const lat_t *)x, *b = (const lat_t *)y;
    if (a->v != b->v) return (a->v > b->v) - (a->v < b->v);
    return (a->g > b->g) - (a->g < b->g);
}

/* Sorts d[0..n) and drops each entry that is a multiple of an earlier one (duplicates too). The union
   of the dZ stays the same. Returns the new count. */
static int reduce_mods(int64_t *d, int n)
{
    qsort(d, (size_t)n, sizeof(int64_t), cmp64s);
    int r = 0;
    for (int i = 0; i < n; i++) {
        int keep = 1;
        for (int j = 0; j < r; j++) if (d[i] % d[j] == 0) { keep = 0; break; }
        if (keep) d[r++] = d[i];
    }
    return r;
}

/* Upper bound for max_W |S_v n U n W| as described above: S_v = union of dv[i]Z (i < nv), U = union of
   pm[j]Z (j < np). Stops once the bound reaches stop and returns the value reached (>= stop).
   buf: room for nv*np entries, gsum: room for nv. */
static int64_t overlap_ub(const int64_t *dv, int nv, const int64_t *pm, int np, int64_t L, int64_t stop,
                          lat_t *buf, int64_t *gsum)
{
    int m = 0;
    for (int i = 0; i < nv; i++) {
        gsum[i] = 0;
        for (int j = 0; j < np; j++) { buf[m].v = lcm_sat(dv[i], pm[j]); buf[m].g = i; m++; }
    }
    qsort(buf, (size_t)m, sizeof(lat_t), cmp_lat);
    int kept = 0;
    int64_t tot = 0;
    for (int k = 0; k < m; k++) {
        int64_t x = buf[k].v;
        int g = buf[k].g;
        if (x != INT64_MAX) {
            /* kept values are sorted and <= x: a duplicate of x can only be the last one, and any
               other divisor of x is <= x/2 */
            int keep = !(kept > 0 && buf[kept - 1].v == x);
            int64_t half = x / 2;
            for (int j = 0; keep && j < kept && buf[j].v <= half; j++) if (x % buf[j].v == 0) keep = 0;
            if (!keep) continue;
            buf[kept].v = x;                     /* kept <= k: buf[k] has been read already */
            buf[kept].g = g;
            kept++;
        }
        int64_t cd = cmult(dv[g], L);
        int64_t before = gsum[g] < cd ? gsum[g] : cd;
        gsum[g] += cmult(x, L);
        int64_t after = gsum[g] < cd ? gsum[g] : cd;
        tot += after - before;
        if (tot >= stop) return tot;
    }
    return tot;
}

/* max(0, mn_v - overlap_ub): what S_v adds to a lower bound for the union with U (mods pm). */
static int64_t lb_term(int64_t mnv, const int64_t *dv, int nv, const int64_t *pm, int np, int64_t L,
                       lat_t *buf, int64_t *gsum)
{
    if (np == 0) return mnv;
    int64_t ov = overlap_ub(dv, nv, pm, np, L, mnv, buf, gsum);
    return ov >= mnv ? 0 : mnv - ov;
}

/* The sequential Bonferroni bound for D[0..nD), sorted with multiples dropped. tmp: room for nD. */
static int64_t seq_bonf(const int64_t *D, int nD, int64_t L, int64_t *tmp)
{
    int64_t lb = 0;
    for (int i = 0; i < nD; i++) {
        int m = 0;
        for (int j = 0; j < i; j++) tmp[m++] = lcm_sat(D[i], D[j]);
        qsort(tmp, (size_t)m, sizeof(int64_t), cmp64s);
        int64_t k1 = 0;
        int r = 0;
        for (int k = 0; k < m; k++) {
            int64_t x = tmp[k];
            if (x != INT64_MAX) {
                int keep = 1;
                for (int j = 0; j < r; j++) if (x % tmp[j] == 0) { keep = 0; break; }
                if (!keep) continue;
                tmp[r++] = x;
            }
            k1 += cmult(x, L);
        }
        int64_t f = L / D[i] - k1;
        if (f > 0) lb += f;
    }
    return lb;
}

typedef struct {
    int n, W, target;
    const uint64_t *adj;
    int64_t L, thr;              /* window length; a bound >= thr rules a set out */
    const int64_t *vmod;        /* moduli of vertex v: vmod[vmoff[v] .. vmoff[v + 1]) */
    const int *vmoff;
    const int64_t *vmn;         /* mn(v) at L */
    int64_t *modstk;            /* level k: the moduli of the clique so far (center + k vertices), reduced */
    int *modcnt;
    int modcap;
    int64_t *lbstk;             /* level k: its block bound */
    lat_t *lat;
    int64_t *gsum, *tmp, *dbuf;
    int *cur;
    struct bact *bact;          /* Bonferroni filter: the active moduli of the node (bonf_state) */
    int64_t *bpool;             /* their covers */
    int64_t *bx, *bxs, *bnl;    /* scratch for one candidate (room maxnv each) */
    int64_t bsumr;              /* sum of r over the active moduli */
    int bna;
    int maxdepth;
    int64_t nodes, filtered, root_filtered, leaves, leaf_excl, bfiltered;
    int found, err;
} lbq_t;

/* An active modulus D_i = pm[i] of the node: r = floor(L/D_i) - S > 0, fl = floor(L/D_i), and its
   cover R_i = bpool[off .. off + cnt) (sorted, reduced; lattices too large for 63 bits are counted in S
   with c = 1 but not stored, so they are never dropped). */
typedef struct bact { int64_t r, S, fl; int i, off, cnt; } bact_t;

static int cmp_bact(const void *x, const void *y)    /* by decreasing r, then by position */
{
    const bact_t *a = (const bact_t *)x, *b = (const bact_t *)y;
    if (a->r != b->r) return (a->r < b->r) - (a->r > b->r);
    return (a->i > b->i) - (a->i < b->i);
}

/* Builds the covers R_i of the node with moduli pm[0..np) (sorted, reduced), as described above.
   q->tmp: room np; q->bpool: room np(np + 1)/2; q->bact: room np. */
static void bonf_state(lbq_t *q, const int64_t *pm, int np)
{
    int64_t L = q->L, sumr = 0;
    int na = 0, used = 0;
    for (int i = 0; i < np; i++) {
        int64_t fl = L / pm[i], S = 0;
        if (fl <= 0) continue;
        int64_t *R = q->bpool + used, *tmp = q->tmp;
        int m = 0, r = 0, act = 1;
        for (int j = 0; j < i; j++) tmp[m++] = lcm_sat(pm[i], pm[j]);
        qsort(tmp, (size_t)m, sizeof(int64_t), cmp64s);
        for (int k = 0; k < m && act; k++) {
            int64_t x = tmp[k];
            if (x != INT64_MAX) {
                if (r > 0 && R[r - 1] == x) continue;
                int keep = 1;
                int64_t half = x / 2;
                for (int j = 0; j < r && R[j] <= half; j++) if (x % R[j] == 0) { keep = 0; break; }
                if (!keep) continue;
                R[r++] = x;
            }
            S += cmult(x, L);
            if (S >= fl) act = 0;
        }
        if (!act) continue;
        bact_t *b = q->bact + na++;
        b->r = fl - S; b->S = S; b->fl = fl; b->i = i; b->off = used; b->cnt = r;
        used += r;
        sumr += fl - S;
    }
    qsort(q->bact, (size_t)na, sizeof(bact_t), cmp_bact);
    q->bna = na;
    q->bsumr = sumr;
}

/* The Bonferroni filter bound for C u {v}, where C is the node of the last bonf_state (moduli
   pm[0..np)) and v has the moduli X[0..nx). With full = 1 it returns the bound. With full = 0 it stops
   as soon as it is known whether the bound is >= thr, and returns a value on the same side of thr (if
   below: an upper bound for the bound). q->tmp: room np + nx; q->bx, q->bxs, q->bnl: room nx. */
static int64_t bonf_cand(lbq_t *q, const int64_t *pm, int np, const int64_t *X, int nx, int64_t thr,
                         int full)
{
    int64_t L = q->L, tot = 0;
    int64_t *srt = q->bx, *xs = q->bxs, *tmp = q->tmp;
    int ns = 0;
    memcpy(srt, X, sizeof(int64_t) * (size_t)nx);
    for (int i = 1; i < nx; i++) {               /* insertion sort (nx is small) */
        int64_t x = srt[i];
        int j = i - 1;
        while (j >= 0 && srt[j] > x) { srt[j + 1] = srt[j]; j--; }
        srt[j + 1] = x;
    }
    for (int i = 0; i < nx; i++) {               /* X': not a multiple of a D_j or of an earlier x */
        int64_t x = srt[i];
        int keep = 1;
        for (int j = 0; keep && j < np && pm[j] <= x; j++) if (x % pm[j] == 0) keep = 0;
        for (int j = 0; keep && j < ns; j++) if (x % xs[j] == 0) keep = 0;
        if (keep) xs[ns++] = x;
    }
    for (int k = 0; k < ns; k++) {               /* the terms of the x in X' */
        int64_t x = xs[k], fl = L / x, S = 0;
        if (fl <= 0) continue;
        int m = 0, r = 0, zero = 0;
        for (int j = 0; j < np && pm[j] < x; j++) tmp[m++] = lcm_sat(x, pm[j]);
        for (int j = 0; j < k; j++) tmp[m++] = lcm_sat(x, xs[j]);
        qsort(tmp, (size_t)m, sizeof(int64_t), cmp64s);
        for (int h = 0; h < m; h++) {
            int64_t y = tmp[h];
            if (y != INT64_MAX) {
                if (r > 0 && tmp[r - 1] == y) continue;
                int keep = 1;
                int64_t half = y / 2;
                for (int j = 0; j < r && tmp[j] <= half; j++) if (y % tmp[j] == 0) { keep = 0; break; }
                if (!keep) continue;
                tmp[r++] = y;                    /* r <= h: tmp[h] has been read already */
            }
            S += cmult(y, L);
            if (S >= fl) { zero = 1; break; }
        }
        if (!zero) tot += fl - S;
    }
    if (!full) {
        if (tot >= thr) return tot;
        if (tot + q->bsumr < thr) return tot + q->bsumr;
    }
    int64_t rem = q->bsumr;
    for (int k = 0; k < q->bna; k++) {           /* the terms of the active D_i */
        const bact_t *b = q->bact + k;
        int64_t D = pm[b->i], term = b->r;
        rem -= b->r;
        int dead = 0;
        for (int j = 0; j < ns && xs[j] < D; j++) if (D % xs[j] == 0) { dead = 1; break; }
        if (dead) {
            term = 0;
        } else {
            const int64_t *R = q->bpool + b->off;
            int64_t *nl = q->bnl;
            int rc = b->cnt, nn = 0;
            for (int j = 0; j < ns && xs[j] < D; j++) {
                int64_t l = lcm_sat(D, xs[j]);
                if (l != INT64_MAX) {            /* already covered by an element of R_i? */
                    int cov = 0;
                    for (int h = 0; h < rc && R[h] <= l; h++) if (l % R[h] == 0) { cov = 1; break; }
                    if (cov) continue;
                }
                nl[nn++] = l;
            }
            if (nn) {
                for (int i = 1; i < nn; i++) {   /* sort, drop multiples (an overflow is kept, as 1) */
                    int64_t x = nl[i];
                    int j = i - 1;
                    while (j >= 0 && nl[j] > x) { nl[j + 1] = nl[j]; j--; }
                    nl[j + 1] = x;
                }
                int r2 = 0;
                for (int j = 0; j < nn; j++) {
                    int64_t l = nl[j];
                    if (l != INT64_MAX) {
                        int keep = 1;
                        for (int h = 0; h < r2; h++) if (l % nl[h] == 0) { keep = 0; break; }
                        if (!keep) continue;
                    }
                    nl[r2++] = l;
                }
                nn = r2;
                int64_t S2 = b->S;
                for (int j = 0; j < nn; j++) S2 += cmult(nl[j], L);
                for (int h = 0; h < rc; h++)     /* elements of R_i that are multiples of a new one */
                    for (int j = 0; j < nn; j++)
                        if (nl[j] < R[h] && R[h] % nl[j] == 0) { S2 -= cmult(R[h], L); break; }
                if (b->fl - S2 < term) term = b->fl - S2;
                if (term < 0) term = 0;
            }
        }
        tot += term;
        if (!full) {
            if (tot >= thr) return tot;
            if (tot + rem < thr) return tot + rem;
        }
    }
    return tot;
}

/* Greedy colouring of P (colour classes in turn), as in clq_expand. Returns the number of colours. */
static int colour_set(const uint64_t *adj, int W, const uint64_t *P, uint64_t *U, uint64_t *Q,
                      int *order, int *color, int *cnt_out)
{
    int cnt = 0, k = 0;
    memcpy(U, P, sizeof(uint64_t) * (size_t)W);
    for (;;) {
        int any = 0;
        for (int w = 0; w < W; w++) if (U[w]) { any = 1; break; }
        if (!any) break;
        k++;
        memcpy(Q, U, sizeof(uint64_t) * (size_t)W);
        for (int w = 0; w < W; w++) {
            while (Q[w]) {
                int v = w * 64 + ctz64(Q[w]);
                const uint64_t *av = adj + (size_t)v * W;
                for (int x = w; x < W; x++) Q[x] &= ~av[x];
                Q[w] &= ~(1ULL << (v & 63));
                U[w] &= ~(1ULL << (v & 63));
                order[cnt] = v;
                color[cnt] = k;
                cnt++;
            }
        }
    }
    *cnt_out = cnt;
    return k;
}

static void lb_expand(lbq_t *q, uint64_t *P, int depth)
{
    int n = q->n, W = q->W, cnt;
    q->nodes++;
    if (depth > q->maxdepth) q->maxdepth = depth;
    uint64_t *buf = (uint64_t *)malloc(sizeof(uint64_t) * (size_t)(3 * W) + sizeof(int64_t) * (size_t)n
                                       + sizeof(int) * (size_t)(2 * n));
    if (!buf) { q->err = 1; return; }
    uint64_t *U = buf, *Q = buf + W, *NP = buf + 2 * W;
    int64_t *termv = (int64_t *)(buf + 3 * W);
    int *order = (int *)(termv + n), *color = order + n;
    if (depth + colour_set(q->adj, W, P, U, Q, order, color, &cnt) < q->target) goto out;  /* cheap test first */
    const int64_t *pm = q->modstk + (size_t)depth * (size_t)q->modcap;
    int np = q->modcnt[depth];
    int64_t lbC = q->lbstk[depth];
    int bon = q->thr != INT64_MAX;              /* the Bonferroni filter (off when the bounds are off) */
    if (bon) bonf_state(q, pm, np);             /* the covers of this node (the children overwrite them,
                                                   so they are used in this loop only) */
    for (int w = 0; w < W; w++) {               /* drop the candidates the bounds rule out */
        uint64_t x = P[w];
        while (x) {
            int v = w * 64 + ctz64(x);
            x &= x - 1;
            const int64_t *dv = q->vmod + q->vmoff[v];
            int nv = q->vmoff[v + 1] - q->vmoff[v];
            int64_t tv = lb_term(q->vmn[v], dv, nv, pm, np, q->L, q->lat, q->gsum);
            if (lbC + tv >= q->thr) {
                P[w] &= ~(1ULL << (v & 63));
                if (depth) q->filtered++; else q->root_filtered++;
            } else if (bon && bonf_cand(q, pm, np, dv, nv, q->thr, 0) >= q->thr) {
                P[w] &= ~(1ULL << (v & 63));
                if (depth) q->bfiltered++; else q->root_filtered++;
            } else {
                termv[v] = tv;
            }
        }
    }
    int k = colour_set(q->adj, W, P, U, Q, order, color, &cnt);
    if (depth + k < q->target) goto out;
    for (int i = cnt - 1; i >= 0; i--) {
        if (depth + color[i] < q->target) break;
        int v = order[i];
        const int64_t *dv = q->vmod + q->vmoff[v];
        int nv = q->vmoff[v + 1] - q->vmoff[v];
        q->cur[depth] = v;
        if (depth + 1 == q->target) {           /* t vertices with the center: last check */
            q->leaves++;
            memcpy(q->dbuf, pm, sizeof(int64_t) * (size_t)np);
            memcpy(q->dbuf + np, dv, sizeof(int64_t) * (size_t)nv);
            int nD = reduce_mods(q->dbuf, np + nv);
            if (seq_bonf(q->dbuf, nD, q->L, q->tmp) >= q->thr) {
                q->leaf_excl++;
            } else {
                q->found = 1;
                break;
            }
        } else {
            const uint64_t *av = q->adj + (size_t)v * W;
            for (int w = 0; w < W; w++) NP[w] = P[w] & av[w];
            int64_t *nm = q->modstk + (size_t)(depth + 1) * (size_t)q->modcap;
            memcpy(nm, pm, sizeof(int64_t) * (size_t)np);
            memcpy(nm + np, dv, sizeof(int64_t) * (size_t)nv);
            q->modcnt[depth + 1] = reduce_mods(nm, np + nv);
            q->lbstk[depth + 1] = lbC + termv[v];
            lb_expand(q, NP, depth + 1);
            if (q->found || q->err) break;
        }
        P[v >> 6] &= ~(1ULL << (v & 63));
    }
out:
    free(buf);
}

/* The search described above, on the star graph adj (n rows of (n + 63)/64 words). Vertex v has the
   moduli vm[v][0..vn[v]) and mn(v) = vmn[v]; the center has cmod[0..ncm) and cmn. It looks for cliques
   of target star vertices, and a bound >= thr rules a set out (in the sweep: target = t - 1, thr = t;
   the self-test also uses other pairs). Returns 1 and writes a surviving clique (target star vertices,
   in the order they were chosen) to out if it finds one, 0 if there is none, -1 if memory runs out.
   Adds nodes, filtered, root_filtered, leaves, leaf_excl and bfiltered to stats[0..6), and keeps the
   largest depth reached in stats[6]. */
static int lb_search_bits(int n, const uint64_t *adj, const int64_t *const *vm, const int *vn,
                          const int64_t *vmn, const int64_t *cmod, int ncm, int64_t cmn, int64_t L,
                          int64_t thr, int target, int *out, int64_t *stats)
{
    if (target < 1 || n < target) return 0;
    int W = (n + 63) / 64, maxnv = 1, totv = 0;
    for (int v = 0; v < n; v++) { if (vn[v] > maxnv) maxnv = vn[v]; totv += vn[v]; }
    int modcap = ncm + target * maxnv;
    int *deg = (int *)malloc(sizeof(int) * (size_t)n);
    int *perm = (int *)malloc(sizeof(int) * (size_t)n);
    int *inv = (int *)malloc(sizeof(int) * (size_t)n);
    uint64_t *adj2 = (uint64_t *)calloc((size_t)n * W, sizeof(uint64_t));
    uint64_t *P = (uint64_t *)calloc((size_t)W, sizeof(uint64_t));
    int *cur = (int *)malloc(sizeof(int) * (size_t)(target + 1));
    int *vmoff = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    int64_t *vmod = (int64_t *)malloc(sizeof(int64_t) * (size_t)(totv + 1));
    int64_t *vmn2 = (int64_t *)malloc(sizeof(int64_t) * (size_t)n);
    int64_t *modstk = (int64_t *)malloc(sizeof(int64_t) * (size_t)(target + 1) * (size_t)modcap);
    int *modcnt = (int *)malloc(sizeof(int) * (size_t)(target + 1));
    int64_t *lbstk = (int64_t *)malloc(sizeof(int64_t) * (size_t)(target + 1));
    lat_t *lat = (lat_t *)malloc(sizeof(lat_t) * (size_t)maxnv * (size_t)modcap);
    int64_t *gsum = (int64_t *)malloc(sizeof(int64_t) * (size_t)maxnv);
    int64_t *tmp = (int64_t *)malloc(sizeof(int64_t) * (size_t)(modcap + maxnv));
    int64_t *dbuf = (int64_t *)malloc(sizeof(int64_t) * (size_t)(modcap + maxnv));
    bact_t *bact = (bact_t *)malloc(sizeof(bact_t) * (size_t)modcap);
    int64_t *bpool = (int64_t *)malloc(sizeof(int64_t) * ((size_t)modcap * (size_t)(modcap + 1) / 2 + 1));
    int64_t *bx = (int64_t *)malloc(sizeof(int64_t) * (size_t)(3 * maxnv));
    int res = -1;
    if (!deg || !perm || !inv || !adj2 || !P || !cur || !vmoff || !vmod || !vmn2 || !modstk || !modcnt
        || !lbstk || !lat || !gsum || !tmp || !dbuf || !bact || !bpool || !bx) goto done;
    for (int v = 0; v < n; v++) {               /* relabel by decreasing degree, as max_clique_bits */
        int d = 0;
        for (int w = 0; w < W; w++) d += __builtin_popcountll(adj[(size_t)v * W + w]);
        deg[v] = d;
        perm[v] = v;
    }
    for (int i = 1; i < n; i++) {
        int x = perm[i], j = i - 1;
        while (j >= 0 && deg[perm[j]] < deg[x]) { perm[j + 1] = perm[j]; j--; }
        perm[j + 1] = x;
    }
    for (int i = 0; i < n; i++) inv[perm[i]] = i;
    for (int i = 0; i < n; i++) {
        const uint64_t *row = adj + (size_t)perm[i] * W;
        for (int w = 0; w < W; w++) {
            uint64_t x = row[w];
            while (x) {
                int u = w * 64 + ctz64(x);
                x &= x - 1;
                int j = inv[u];
                adj2[(size_t)i * W + (j >> 6)] |= 1ULL << (j & 63);
            }
        }
    }
    vmoff[0] = 0;
    for (int i = 0; i < n; i++) {
        int o = perm[i];
        memcpy(vmod + vmoff[i], vm[o], sizeof(int64_t) * (size_t)vn[o]);
        vmoff[i + 1] = vmoff[i] + vn[o];
        vmn2[i] = vmn[o];
    }
    memcpy(modstk, cmod, sizeof(int64_t) * (size_t)ncm);
    modcnt[0] = reduce_mods(modstk, ncm);
    lbstk[0] = cmn;
    for (int i = 0; i < n; i++) P[i >> 6] |= 1ULL << (i & 63);
    lbq_t q;
    memset(&q, 0, sizeof q);
    q.n = n; q.W = W; q.target = target; q.adj = adj2; q.L = L; q.thr = thr;
    q.vmod = vmod; q.vmoff = vmoff; q.vmn = vmn2;
    q.modstk = modstk; q.modcnt = modcnt; q.modcap = modcap; q.lbstk = lbstk;
    q.lat = lat; q.gsum = gsum; q.tmp = tmp; q.dbuf = dbuf; q.cur = cur;
    q.bact = bact; q.bpool = bpool; q.bx = bx; q.bxs = bx + maxnv; q.bnl = bx + 2 * maxnv;
    if (cmn >= thr) {                           /* cannot happen in the sweep: cmn = 1 + s(a) <= t - 1 */
        res = 0;
        goto done;
    }
    lb_expand(&q, P, 0);
    if (q.err) goto done;
    stats[0] += q.nodes; stats[1] += q.filtered; stats[2] += q.root_filtered;
    stats[3] += q.leaves; stats[4] += q.leaf_excl; stats[5] += q.bfiltered;
    if (q.maxdepth > stats[6]) stats[6] = q.maxdepth;
    res = q.found;
    if (q.found)
        for (int i = 0; i < target; i++) out[i] = perm[cur[i]];
done:
    free(deg); free(perm); free(inv); free(adj2); free(P); free(cur); free(vmoff); free(vmod); free(vmn2);
    free(modstk); free(modcnt); free(lbstk); free(lat); free(gsum); free(tmp); free(dbuf);
    free(bact); free(bpool); free(bx);
    return res;
}

/* For the self-test: the block bound along a sequence of k sets. Set i is the union of the dZ for d in
   mods[off[i] .. off[i + 1]), with mn[i] = min_W |set n W| at L. prefix[i] = the block bound for sets
   0..i in this order (with the moduli so far reduced, as in the search). Returns 0, or -1. */
int64_t block_lb_seq(int64_t k, const int64_t *off, const int64_t *mods, const int64_t *mn, int64_t L,
                     int64_t *prefix)
{
    int64_t tot = off[k], maxn = 1;
    for (int64_t i = 0; i < k; i++) if (off[i + 1] - off[i] > maxn) maxn = off[i + 1] - off[i];
    int64_t *pm = (int64_t *)malloc(sizeof(int64_t) * (size_t)(tot + 1));
    lat_t *lat = (lat_t *)malloc(sizeof(lat_t) * (size_t)(maxn * (tot + 1)));
    int64_t *gs = (int64_t *)malloc(sizeof(int64_t) * (size_t)maxn);
    if (!pm || !lat || !gs) { free(pm); free(lat); free(gs); return -1; }
    int np = 0;
    int64_t lb = 0;
    for (int64_t i = 0; i < k; i++) {
        const int64_t *dv = mods + off[i];
        int nv = (int)(off[i + 1] - off[i]);
        lb += lb_term(mn[i], dv, nv, pm, np, L, lat, gs);
        prefix[i] = lb;
        memcpy(pm + np, dv, sizeof(int64_t) * (size_t)nv);
        np = reduce_mods(pm, np + nv);
    }
    free(pm); free(lat); free(gs);
    return 0;
}

/* For the self-test: the Bonferroni bound for the union of the dZ, d in D[0..nD) (any order). */
int64_t seq_bonf_ext(const int64_t *D, int64_t nD, int64_t L)
{
    int64_t *d = (int64_t *)malloc(sizeof(int64_t) * (size_t)(nD + 1));
    int64_t *tmp = (int64_t *)malloc(sizeof(int64_t) * (size_t)(nD + 1));
    if (!d || !tmp) { free(d); free(tmp); return -1; }
    memcpy(d, D, sizeof(int64_t) * (size_t)nD);
    int r = reduce_mods(d, (int)nD);
    int64_t lb = seq_bonf(d, r, L, tmp);
    free(d); free(tmp);
    return lb;
}

/* For the self-test: the Bonferroni filter bound (bonf_state, then bonf_cand with full = 1) for the
   node with the moduli pm[0..np) (any order; reduced here) and the candidate with the moduli X[0..nx). */
int64_t bonf_inc_ext(const int64_t *pm, int64_t np, const int64_t *X, int64_t nx, int64_t L)
{
    int64_t cap = np + nx + 1;
    int64_t *d = (int64_t *)malloc(sizeof(int64_t) * (size_t)cap);
    int64_t *tmp = (int64_t *)malloc(sizeof(int64_t) * (size_t)cap);
    bact_t *bact = (bact_t *)malloc(sizeof(bact_t) * (size_t)cap);
    int64_t *bpool = (int64_t *)malloc(sizeof(int64_t) * ((size_t)cap * (size_t)(cap + 1) / 2 + 1));
    int64_t *bx = (int64_t *)malloc(sizeof(int64_t) * (size_t)(3 * cap));
    int64_t lb = -1;
    if (d && tmp && bact && bpool && bx) {
        memcpy(d, pm, sizeof(int64_t) * (size_t)np);
        int r = reduce_mods(d, (int)np);
        lbq_t q;
        memset(&q, 0, sizeof q);
        q.L = L; q.tmp = tmp; q.bact = bact; q.bpool = bpool;
        q.bx = bx; q.bxs = bx + cap; q.bnl = bx + 2 * cap;
        bonf_state(&q, d, r);
        lb = bonf_cand(&q, d, r, X, (int)nx, INT64_MAX, 1);
    }
    free(d); free(tmp); free(bact); free(bpool); free(bx);
    return lb;
}

/* For the self-test: lb_search_bits on an n x n 0/1 byte matrix (the star graph), vertex v with the
   moduli vmod[vmoff[v] .. vmoff[v + 1]) and mn vmn[v], center cmod[0..ncm) with cmn, cliques of target
   star vertices, threshold thr. Writes the target vertices of a survivor (in the order they were
   chosen) to out and returns 1, or returns 0 (none) or -1. stats: room for 7. */
int64_t lb_search_bytes(int64_t n, const uint8_t *A, const int64_t *vmoff, const int64_t *vmod,
                        const int64_t *vmn, const int64_t *cmod, int64_t ncm, int64_t cmn, int64_t L,
                        int64_t thr, int64_t target, int64_t *out, int64_t *stats)
{
    int W = (int)((n + 63) / 64);
    uint64_t *adj = (uint64_t *)calloc((size_t)(n > 0 ? n : 1) * (size_t)(W > 0 ? W : 1), sizeof(uint64_t));
    const int64_t **vm = (const int64_t **)malloc(sizeof(int64_t *) * (size_t)(n + 1));
    int *vn = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    int *o = (int *)malloc(sizeof(int) * (size_t)(target + 1));
    if (!adj || !vm || !vn || !o) { free(adj); free(vm); free(vn); free(o); return -1; }
    for (int64_t i = 0; i < n; i++) {
        vm[i] = vmod + vmoff[i];
        vn[i] = (int)(vmoff[i + 1] - vmoff[i]);
        for (int64_t j = 0; j < n; j++)
            if (i != j && A[i * n + j]) adj[i * W + (j >> 6)] |= 1ULL << (j & 63);
    }
    for (int i = 0; i < 7; i++) stats[i] = 0;
    int r = lb_search_bits((int)n, adj, vm, vn, vmn, cmod, (int)ncm, cmn, L, thr, (int)target, o, stats);
    if (r == 1) for (int i = 0; i < target; i++) out[i] = o[i];
    free(adj); free(vm); free(vn); free(o);
    return r;
}

/* ------------------------------------------------------------------ table of pair facts */

typedef struct {
    int64_t n, t, use_bounds;
    const int64_t *aval, *posoff, *pos, *divoff, *div, *hi;
    uint64_t *key;              /* ((i + 1) << 32) | (j + 1) with i < j; 0 = empty slot */
    int64_t *val;               /* exact gap G > 0, or -L0 (G <= L0 shown by the bounds), or 0 */
    uint64_t mask;
    int64_t used;
    int64_t center;             /* value of the current center (for the rebuild) */
    int64_t *mn, *mx, *stamp;   /* window counts of S_i at L = stamp[i] */
    int64_t pairs, bnd_edge, bnd_non, known_non, merged;
    int64_t err;
} ctx_t;

static uint64_t mix64(uint64_t k)
{
    k ^= k >> 33; k *= 0xff51afd7ed558ccdULL;
    k ^= k >> 33; k *= 0xc4ceb9fe1a85ec53ULL;
    k ^= k >> 33;
    return k;
}

static int tab_alloc(ctx_t *c, uint64_t cap)
{
    c->key = (uint64_t *)calloc(cap, sizeof(uint64_t));
    c->val = (int64_t *)calloc(cap, sizeof(int64_t));
    if (!c->key || !c->val) return -1;
    c->mask = cap - 1;
    c->used = 0;
    return 0;
}

static void tab_put(ctx_t *c, uint64_t k, int64_t v)
{
    uint64_t h = mix64(k) & c->mask;
    while (c->key[h]) h = (h + 1) & c->mask;
    c->key[h] = k;
    c->val[h] = v;
    c->used++;
}

/* Keep only the pairs that can still be tested, i.e. min(hi[i], hi[j]) >= current center. */
static int tab_rebuild(ctx_t *c)
{
    uint64_t *ok = c->key;
    int64_t *ov = c->val;
    uint64_t ocap = c->mask + 1, alive = 0;
    for (uint64_t h = 0; h < ocap; h++) {
        if (!ok[h]) continue;
        int64_t i = (int64_t)(ok[h] >> 32) - 1, j = (int64_t)(ok[h] & 0xffffffffULL) - 1;
        if (c->hi[i] >= c->center && c->hi[j] >= c->center) alive++;
    }
    uint64_t cap = 1024;
    while (cap < 4 * (alive + 1)) cap <<= 1;
    if (tab_alloc(c, cap)) return -1;
    for (uint64_t h = 0; h < ocap; h++) {
        if (!ok[h]) continue;
        int64_t i = (int64_t)(ok[h] >> 32) - 1, j = (int64_t)(ok[h] & 0xffffffffULL) - 1;
        if (c->hi[i] >= c->center && c->hi[j] >= c->center) tab_put(c, ok[h], ov[h]);
    }
    free(ok);
    free(ov);
    return 0;
}

static int64_t *tab_get(ctx_t *c, uint64_t k, int *isnew)
{
    uint64_t h = mix64(k) & c->mask;
    while (c->key[h]) {
        if (c->key[h] == k) { *isnew = 0; return &c->val[h]; }
        h = (h + 1) & c->mask;
    }
    if (2 * (uint64_t)(c->used + 1) > c->mask + 1) {
        if (tab_rebuild(c)) return NULL;
        h = mix64(k) & c->mask;
        while (c->key[h]) h = (h + 1) & c->mask;
    }
    c->key[h] = k;
    c->val[h] = 0;
    c->used++;
    *isnew = 1;
    return &c->val[h];
}

static void counts_at(ctx_t *c, int64_t i, int64_t L)
{
    if (c->stamp[i] != L) {
        win_minmax(c->pos + c->posoff[i], c->posoff[i + 1] - c->posoff[i], c->aval[i], L, &c->mn[i], &c->mx[i]);
        c->stamp[i] = L;
    }
}

/* L < G_t(S_i u S_j)? On an error, sets c->err and returns 0. */
static int edge(ctx_t *c, int64_t i, int64_t j, int64_t L)
{
    if (i > j) { int64_t s = i; i = j; j = s; }
    uint64_t k = ((uint64_t)(i + 1) << 32) | (uint64_t)(j + 1);
    int isnew;
    int64_t *st = tab_get(c, k, &isnew);
    if (!st) { c->err = -1; return 0; }
    if (isnew) c->pairs++;
    int64_t s = *st;
    if (s > 0) return L < s;
    if (s < 0 && -s <= L) { c->known_non++; return 0; }
    if (c->use_bounds) {
        counts_at(c, i, L);
        counts_at(c, j, L);
        int64_t d = pair_bound_mm(c->mn[i], c->mx[i], c->div + c->divoff[i], c->divoff[i + 1] - c->divoff[i],
                                  c->mn[j], c->mx[j], c->div + c->divoff[j], c->divoff[j + 1] - c->divoff[j],
                                  L, c->t, 1);
        if (d < 0) { c->err = d; return 0; }
        if (d == 1) { c->bnd_edge++; return 1; }
        if (d == 0) { c->bnd_non++; if (s == 0 || -s > L) *st = -L; return 0; }
    }
    c->merged++;
    int64_t a = c->aval[i], b = c->aval[j], g0 = a, g1 = b;
    while (g1) { int64_t r = g0 % g1; g0 = g1; g1 = r; }
    int64_t cap = (c->hi[i] < c->hi[j] ? c->hi[i] : c->hi[j]) + 1;
    int64_t g = pair_gap(a, c->pos + c->posoff[i], c->posoff[i + 1] - c->posoff[i],
                         b, c->pos + c->posoff[j], c->posoff[j + 1] - c->posoff[j], a / g0 * b, c->t, cap);
    if (g <= 0) { c->err = g < 0 ? g : -5; return 0; }
    *st = g;
    return L < g;
}

/* ------------------------------------------------------------------ the sweep

   res (out): [0] max|Bad|, [1] points examined, [2] pairs, [3] best clique size (with its center),
   [4] index of the center where it was first reached (-1 if none), [5] bound edges, [6] bound non-edges,
   [7] known non-edges, [8] merged pairs, [9] clique search nodes.
   bestcl (out, room for n): the indices of the vertices of that clique, center included.

   use_lb = 1 or 2: instead of the largest clique, lb_search_bits looks at every center whose star has
   at least t - 1 vertices for a survivor (t vertices with the center, see above). use_lb = 1 stops at
   the first survivor, use_lb = 2 goes on to the end and counts them. use_lb = 3 is a check of the sweep
   itself: as 1, but with the union bounds switched off (thr = INT64_MAX), so that a survivor is just a
   pair clique of t vertices, and the first one must be at the first center where the pair search of
   use_lb = 0 reaches t. Then [3] is t if there is a
   survivor and 0 if not, [4] and bestcl are for the first survivor, [9] is 0, and
   [10] centers searched, [11] search nodes, [12] candidates dropped by the block bound below the root,
   [13] dropped at the root (0 unless a bound is wrong), [14] cliques of t vertices reached,
   [15] of these ruled out by the Bonferroni bound, [16] centers with a survivor,
   [17] 1 if use_lb = 1 stopped the sweep early, [18] candidates dropped by the Bonferroni filter below
   the root, [19] the largest search depth reached (res: room for 20).
   Returns 0, or a negative error code. */
int64_t search(int64_t n, const int64_t *aval, const int64_t *hi,
               const int64_t *posoff, const int64_t *pos, const int64_t *divoff, const int64_t *div,
               int64_t t, int64_t use_bounds, int64_t use_lb, int64_t *res, int64_t *bestcl)
{
    ctx_t c;
    memset(&c, 0, sizeof c);
    c.n = n; c.t = t; c.use_bounds = use_bounds;
    c.aval = aval; c.hi = hi; c.posoff = posoff; c.pos = pos; c.divoff = divoff; c.div = div;
    int64_t *act = (int64_t *)malloc(sizeof(int64_t) * (size_t)(n + 1));
    int64_t *star = (int64_t *)malloc(sizeof(int64_t) * (size_t)(n + 1));
    int *cl = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    c.mn = (int64_t *)malloc(sizeof(int64_t) * (size_t)(n + 1));
    c.mx = (int64_t *)malloc(sizeof(int64_t) * (size_t)(n + 1));
    c.stamp = (int64_t *)malloc(sizeof(int64_t) * (size_t)(n + 1));
    const int64_t **vmp = (const int64_t **)malloc(sizeof(int64_t *) * (size_t)(n + 1));
    int *vnn = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    int64_t *vmnn = (int64_t *)malloc(sizeof(int64_t) * (size_t)(n + 1));
    uint64_t *adj = NULL;
    int64_t ret = 0;
    if (!act || !star || !cl || !c.mn || !c.mx || !c.stamp || !vmp || !vnn || !vmnn || tab_alloc(&c, 1 << 16)) {
        ret = -1;
        goto done;
    }
    for (int64_t i = 0; i < n; i++) c.stamp[i] = -1;
    int64_t nact = 0, maxbad = 0, examined = 0, best = 0, bestL = -1, nodes = 0;
    int64_t lbst[7] = {0, 0, 0, 0, 0, 0, 0}, lbcent = 0, nsurv = 0, stopped = 0;
    for (int64_t ai = 0; ai < n; ai++) {
        int64_t a = aval[ai];
        c.center = a;
        int64_t m = 0;
        for (int64_t k = 0; k < nact; k++) if (hi[act[k]] >= a) act[m++] = act[k];
        nact = m;
        if (nact + 1 > maxbad) maxbad = nact + 1;
        if (nact + 1 >= t) {
            examined++;
            int64_t ns = 0;
            for (int64_t k = 0; k < nact; k++) {
                if (edge(&c, ai, act[k], a)) star[ns++] = act[k];
                if (c.err) { ret = c.err; goto done; }
            }
            if (use_lb ? ns + 1 >= t : ns + 1 > best) {
                int W = (int)((ns + 63) / 64);
                free(adj);
                adj = (uint64_t *)calloc((size_t)(ns > 0 ? ns : 1) * (size_t)(W > 0 ? W : 1), sizeof(uint64_t));
                if (!adj) { ret = -1; goto done; }
                for (int64_t x = 0; x < ns; x++)
                    for (int64_t y = x + 1; y < ns; y++) {
                        if (edge(&c, star[x], star[y], a)) {
                            adj[x * W + (y >> 6)] |= 1ULL << (y & 63);
                            adj[y * W + (x >> 6)] |= 1ULL << (x & 63);
                        }
                        if (c.err) { ret = c.err; goto done; }
                    }
                if (use_lb) {
                    counts_at(&c, ai, a);
                    for (int64_t x = 0; x < ns; x++) {
                        int64_t v = star[x];
                        counts_at(&c, v, a);
                        vmp[x] = div + divoff[v];
                        vnn[x] = (int)(divoff[v + 1] - divoff[v]);
                        vmnn[x] = c.mn[v];
                    }
                    lbcent++;
                    int r = lb_search_bits((int)ns, adj, vmp, vnn, vmnn, div + divoff[ai],
                                           (int)(divoff[ai + 1] - divoff[ai]), c.mn[ai], a,
                                           use_lb == 3 ? INT64_MAX : t, (int)(t - 1), cl, lbst);
                    if (r < 0) { ret = -1; goto done; }
                    if (r == 1) {
                        nsurv++;
                        if (best < t) {
                            best = t;
                            bestL = ai;
                            for (int x = 0; x < t - 1; x++) bestcl[x] = star[cl[x]];
                            bestcl[t - 1] = ai;
                        }
                        if (use_lb != 2) { stopped = 1; break; }
                    }
                } else {
                    int w = max_clique_bits((int)ns, adj, (int)(best - 1), cl, &nodes);
                    if (w < 0) { ret = -1; goto done; }
                    if (w + 1 > best) {
                        best = w + 1;
                        bestL = ai;
                        for (int x = 0; x < w; x++) bestcl[x] = star[cl[x]];
                        bestcl[w] = ai;
                    }
                }
            }
        }
        act[nact++] = ai;
    }
    res[0] = maxbad; res[1] = examined; res[2] = c.pairs; res[3] = best; res[4] = bestL;
    res[5] = c.bnd_edge; res[6] = c.bnd_non; res[7] = c.known_non; res[8] = c.merged; res[9] = nodes;
    if (use_lb) {
        res[10] = lbcent;
        for (int k = 0; k < 5; k++) res[11 + k] = lbst[k];
        res[16] = nsurv;
        res[17] = stopped;
        res[18] = lbst[5];
        res[19] = lbst[6];
    }
done:
    free(act); free(star); free(cl); free(c.mn); free(c.mx); free(c.stamp); free(adj);
    free(vmp); free(vnn); free(vmnn);
    free(c.key); free(c.val);
    return ret;
}
