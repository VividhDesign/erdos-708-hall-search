/* pairgap.c: the pair tests used by pair_hall_fast.py (Theorem 5 of THEORY.md).

   Build:  clang -O2 -shared -fPIC -o pairgap.so pairgap.c search.c      (gcc works too)

   S_a is periodic with period a. pa[0..ca) are its elements in [0, a), sorted, with pa[0] = 0.
   The same holds for S_b, pb and cb. N = lcm(a, b) is a period of the union S = S_a u S_b.

   G_t(S) = max_i (u_{i+t} - u_i), where u_0 < u_1 < ... are the elements of S. A run W of L consecutive
   integers with |S n W| <= t - 1 exists if and only if L < G_t(S). (Such a W can be moved left until it
   starts just after an element u_i, without gaining elements; then it holds at most t - 1 elements
   exactly when u_{i+t} > u_i + L.)

   Two ways to decide whether L < G_t(S_a u S_b):

   1. pair_gap computes G_t(S_a u S_b) exactly, by merging the two periodic streams over one period N.
      The work is proportional to the number of elements of S in [0, N), which can be millions.

   2. pair_bound tries to decide the question from window counts, with work proportional to t.
      By inclusion-exclusion, for every run W of L consecutive integers,
          |S n W| = |S_a n W| + |S_b n W| - |C n W|,      where C = S_a n S_b.
      Write mn_x and mx_x for the smallest and largest value of |S_x n W| over such W. Then
          min_W |S n W|  >=  mn_a + mn_b - K,               K = max_W |C n W|,
          min_W |S n W|  <=  min(mn_a + mx_b, mx_a + mn_b)  (take the W that attains mn_a, or mn_b).
      So the answer is "no" if mn_a + mn_b - K >= t, and "yes" if min(mn_a + mx_b, mx_a + mn_b) <= t - 1.
      Otherwise pair_bound reports "undecided" and the caller computes pair_gap. Both outcomes are
      proofs, so the answers agree with pair_gap whenever pair_bound decides. pair_hall_fast.py checks
      this on random cases ("test" mode).

      C is a union of lattices: S_a is the union of (a/q)Z over the components q of a, so
          C = union over q | a, q' | b of lcm(a/q, b/q')Z.
      A lattice that is a multiple of another one in the list adds nothing, and is dropped. A run of L
      integers holds at most (L - 1)/l + 1 multiples of l (integer division), so
          K <= K1 = sum over the kept lattices l of ((L - 1)/l + 1).
      pair_bound first tries K1 in place of K, which is cheap. If that does not decide and exact_k is
      nonzero, it computes K exactly by merging the lattices over one period of C.
*/
#include <stdint.h>
#include <stdlib.h>

/* ------------------------------------------------------------------ 1. the exact pair gap

   cap > 0: stop as soon as the running maximum reaches cap, and return cap. The caller passes
   cap = min(G_t(S_a), G_t(S_b)). That is an upper bound for G_t(S_a u S_b), because adding elements to a
   set can only shorten the windows needed to see t of them. So the value returned is still exactly
   G_t(S_a u S_b). If the running maximum ever went above cap, the bound would be wrong: the function
   then returns -2, and the caller stops.
   cap <= 0: no early stop.
   Returns -1 if memory could not be allocated.
*/
int64_t pair_gap(int64_t a, const int64_t *pa, int64_t ca,
                 int64_t b, const int64_t *pb, int64_t cb,
                 int64_t N, int64_t t, int64_t cap)
{
    int64_t *ring = (int64_t *)malloc(sizeof(int64_t) * (size_t)t);
    if (!ring) return -1;
    int64_t ia = 0, ja = 0, va = pa[0];          /* next element of S_a is pa[ia] + ja */
    int64_t ib = 0, jb = 0, vb = pb[0];          /* next element of S_b is pb[ib] + jb */
    int64_t m = 0, pos = 0, best = 0;            /* m elements emitted; ring[pos] = u_{m-t} */
    for (;;) {
        int64_t x;
        if (va <= vb) {
            x = va;
            if (vb == va) {                      /* common element: emit it once */
                if (++ib == cb) { ib = 0; jb += b; }
                vb = pb[ib] + jb;
            }
            if (++ia == ca) { ia = 0; ja += a; }
            va = pa[ia] + ja;
        } else {
            x = vb;
            if (++ib == cb) { ib = 0; jb += b; }
            vb = pb[ib] + jb;
        }
        if (m >= t) {
            int64_t y = ring[pos];               /* y = u_{m-t}, x = u_m */
            if (y >= N) break;                   /* every u_i in [0, N) has been paired with u_{i+t} */
            if (x - y > best) {
                best = x - y;
                if (cap > 0 && best >= cap) {
                    if (best > cap) best = -2;   /* contradicts G_t(S_a u S_b) <= cap */
                    break;
                }
            }
        }
        ring[pos] = x;
        if (++pos == t) pos = 0;
        m++;
    }
    free(ring);
    return best;
}

/* ------------------------------------------------------------------ 2. window counts */

static int64_t gcd64(int64_t x, int64_t y)
{
    while (y) { int64_t r = x % y; x = y; y = r; }
    return x;
}

/* F(x) = q*c + #{j : p[j] <= r}, where x = q*per + r and 0 <= r < per. For y < x, F(x) - F(y) is the
   number of elements of the periodic set {p[j] + m*per : m in Z} in (y, x]. */
static int64_t cnt_le(const int64_t *p, int64_t c, int64_t per, int64_t x)
{
    int64_t q = x >= 0 ? x / per : -((-x + per - 1) / per);
    int64_t r = x - q * per;
    int64_t lo = 0, hi = c;                      /* first j with p[j] > r */
    while (lo < hi) {
        int64_t mid = (lo + hi) / 2;
        if (p[mid] <= r) lo = mid + 1; else hi = mid;
    }
    return q * c + lo;
}

/* Smallest and largest number of elements of S = {p[j] + m*per} in a run of L consecutive integers.
   The smallest is attained by a run starting just after an element, (p[i], p[i] + L], and the largest
   by a run starting at an element, [p[i], p[i] + L - 1]. Since S has period per, i < c is enough. */
void win_minmax(const int64_t *p, int64_t c, int64_t per, int64_t L, int64_t *mn, int64_t *mx)
{
    int64_t lo = INT64_MAX, hi = -1;
    for (int64_t i = 0; i < c; i++) {
        int64_t x = cnt_le(p, c, per, p[i] + L) - (i + 1);
        int64_t y = cnt_le(p, c, per, p[i] + L - 1) - i;
        if (x < lo) lo = x;
        if (y > hi) hi = y;
    }
    *mn = lo;
    *mx = hi;
}

/* The lattices lcm(du[i], dv[j]) whose union is C, with multiples of smaller ones dropped.
   Writes them to out (room for nu*nv values) in increasing order and returns how many there are. */
static int cmp64(const void *x, const void *y)
{
    int64_t a = *(const int64_t *)x, b = *(const int64_t *)y;
    return (a > b) - (a < b);
}

static int64_t overlap_lattices(const int64_t *du, int64_t nu, const int64_t *dv, int64_t nv, int64_t *out)
{
    int64_t m = 0;
    for (int64_t i = 0; i < nu; i++)
        for (int64_t j = 0; j < nv; j++)
            out[m++] = du[i] / gcd64(du[i], dv[j]) * dv[j];
    qsort(out, (size_t)m, sizeof(int64_t), cmp64);
    int64_t r = 0;
    for (int64_t i = 0; i < m; i++) {
        int64_t x = out[i];
        int keep = 1;
        for (int64_t j = 0; j < r; j++)
            if (x % out[j] == 0) { keep = 0; break; }
        if (keep) out[r++] = x;                  /* r <= i, so out[i] has already been read */
    }
    return r;
}

/* K = largest number of elements of C = union of l[j]Z (j < r) in a run of L consecutive integers.
   The elements of C are generated in increasing order over [0, P + L - 1), where P = lcm of the l[j] is
   a period of C. A queue holds the elements of the run ending at the current element x. The runs ending
   at x for x in [L - 1, P + L - 1) cover a full period; runs ending earlier are only undercounted.
   kmax must be an upper bound for K (the caller passes K1). Returns -1 on allocation failure, and -3 if
   the queue ever grows past kmax (which would mean K1 is not an upper bound). */
static int64_t lattice_maxwin(const int64_t *l, int64_t r, int64_t L, int64_t kmax)
{
    int64_t P = 1;
    for (int64_t j = 0; j < r; j++) P = P / gcd64(P, l[j]) * l[j];
    int64_t *nxt = (int64_t *)malloc(sizeof(int64_t) * (size_t)r);
    int64_t *q = (int64_t *)malloc(sizeof(int64_t) * (size_t)(kmax + 1));
    if (!nxt || !q) { free(nxt); free(q); return -1; }
    for (int64_t j = 0; j < r; j++) nxt[j] = 0;
    int64_t head = 0, size = 0, best = 0, end = P + L - 1, cap = kmax + 1;
    for (;;) {
        int64_t x = nxt[0];
        for (int64_t j = 1; j < r; j++) if (nxt[j] < x) x = nxt[j];
        if (x >= end) break;
        for (int64_t j = 0; j < r; j++) if (nxt[j] == x) nxt[j] += l[j];
        while (size > 0 && q[head] <= x - L) { if (++head == cap) head = 0; size--; }
        if (size == kmax) { best = -3; break; }
        int64_t pos = head + size;
        if (pos >= cap) pos -= cap;
        q[pos] = x;
        size++;
        if (size > best) best = size;
    }
    free(nxt);
    free(q);
    return best;
}

/* Decide whether L < G_t(S_u u S_v) from the bounds explained at the top of this file, given the window
   counts mn_u, mx_u, mn_v, mx_v at L. du[0..nu) are the numbers u/q for the components q of u, and the
   same for dv. Returns 1 (yes: L < G), 0 (no: G <= L), 2 (undecided), or a negative number on an
   internal error. */
int64_t pair_bound_mm(int64_t mnu, int64_t mxu, const int64_t *du, int64_t nu,
                      int64_t mnv, int64_t mxv, const int64_t *dv, int64_t nv,
                      int64_t L, int64_t t, int64_t exact_k)
{
    int64_t up = mnu + mxv < mxu + mnv ? mnu + mxv : mxu + mnv;
    if (up <= t - 1) return 1;
    int64_t lat[256];
    if (nu * nv > 256) return -4;
    int64_t r = overlap_lattices(du, nu, dv, nv, lat);
    int64_t k1 = 0;
    for (int64_t j = 0; j < r; j++) k1 += (L - 1) / lat[j] + 1;
    if (mnu + mnv - k1 >= t) return 0;
    if (!exact_k) return 2;
    int64_t k = lattice_maxwin(lat, r, L, k1);
    if (k < 0) return k;
    if (mnu + mnv - k >= t) return 0;
    return 2;
}

/* The same, computing the window counts of S_u and S_v at L first. */
int64_t pair_bound(int64_t u, const int64_t *pu, int64_t cu, const int64_t *du, int64_t nu,
                   int64_t v, const int64_t *pv, int64_t cv, const int64_t *dv, int64_t nv,
                   int64_t L, int64_t t, int64_t exact_k)
{
    int64_t mnu, mxu, mnv, mxv;
    win_minmax(pu, cu, u, L, &mnu, &mxu);
    win_minmax(pv, cv, v, L, &mnv, &mxv);
    return pair_bound_mm(mnu, mxu, du, nu, mnv, mxv, dv, nv, L, t, exact_k);
}

/* For the self-test: the window counts and K on their own. */
void win_minmax_ext(const int64_t *p, int64_t c, int64_t per, int64_t L, int64_t *out)
{
    win_minmax(p, c, per, L, &out[0], &out[1]);
}

int64_t overlap_k(const int64_t *du, int64_t nu, const int64_t *dv, int64_t nv, int64_t L, int64_t *k1_out)
{
    int64_t lat[256];
    if (nu * nv > 256) return -4;
    int64_t r = overlap_lattices(du, nu, dv, nv, lat);
    int64_t k1 = 0;
    for (int64_t j = 0; j < r; j++) k1 += (L - 1) / lat[j] + 1;
    *k1_out = k1;
    return lattice_maxwin(lat, r, L, k1);
}
