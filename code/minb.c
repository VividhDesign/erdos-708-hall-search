/* minb.c -- exact solver for Erdos problem #708.
 *
 * For A (set of n integers >= 2, L = max A) and an interval I = {m+1,...,m+L},
 *   V(A,I) = min |B|,  B subset of I,  prod(A) | prod(B).
 * g(n) = sup over A, I of V(A,I).
 *
 * Only the p-adic valuations of the elements of I matter, for p | prod(A).
 * They depend only on m mod p^k for each prime p, where k = min(e_p, K_p),
 * e_p = v_p(prod A) (the demand) and p^K_p > L >= p^(K_p - 1).
 * If k = K_p < e_p, at most one element of I is divisible by p^k; the
 * adversary can (by CRT) make its valuation exactly k, and since V can only
 * drop when a valuation grows, that choice is optimal for the adversary.
 * So an instance is (A, residues r_p mod p^k), position i (1..L) is m+i, and
 * v_p(m+i) = v_p(r_p + i) computed modulo p^k (value k if r_p + i = 0 mod p^k).
 *
 * Modes (one instance per stdin line):
 *   eval  : "n a1..an r1..r_np"      -> V and an optimal B (as positions 1..L)
 *   exh   : "n a1..an"               -> max over ALL residue tuples (if few enough)
 *   climb : "n a1..an restarts seed" -> coordinate-ascent search over residues
 * Primes are listed in increasing order; residues follow that order.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define MAXP 48
#define MAXL 70000
#define MAXT 70000
#define MAXD 128

static int L, np, nA;
static long long Aval[256];
static int P[MAXP], E[MAXP], K[MAXP];
static long long MOD[MAXP], RES[MAXP];

static unsigned char VV[MAXL][MAXP];
static unsigned char nzflag[MAXL];

static int T;
static unsigned char TV[MAXT][MAXP];
static int TCNT[MAXT], TSTART[MAXT];
static int TPOSLIST[MAXL];
static int *ORD[MAXP];
static int NZC[MAXP];
static int avail[MAXT];
static int R[MAXP];
static int stackT[MAXD], depth;
static int *candpool;

/* hash table for grouping identical vectors */
#define HSIZE (1<<18)
static int htab[HSIZE];
static int hstamp[HSIZE], curstamp = 0;

static void fill_prime(int j) {
  int p = P[j];
  long long mod = MOD[j], r = RES[j];
  for (int i = 0; i < L; i++) VV[i][j] = 0;
  /* position i (0-based) is element m+1+i ; want (r + 1 + i) mod p == 0 */
  long long s = (-(r + 1)) % p; if (s < 0) s += p;
  for (long long i = s; i < L; i += p) {
    long long t = (r + 1 + i) % mod;
    int v;
    if (t == 0) v = K[j];
    else { v = 0; while (t % p == 0) { t /= p; v++; } }
    VV[i][j] = (unsigned char)v;
  }
}

static uint64_t vhash(const unsigned char *v) {
  uint64_t h = 1469598103934665603ULL;
  for (int j = 0; j < np; j++) { h ^= v[j]; h *= 1099511628211ULL; }
  return h;
}

static int tmpType[MAXL];
static void build_types(void) {
  curstamp++;
  T = 0;
  int npos = 0;
  for (int i = 0; i < L; i++) {
    int nz = 0;
    for (int j = 0; j < np; j++) if (VV[i][j]) { nz = 1; break; }
    nzflag[i] = nz;
    if (!nz) { tmpType[i] = -1; continue; }
    /* cap at demand */
    for (int j = 0; j < np; j++) if (VV[i][j] > E[j]) VV[i][j] = E[j];
    uint64_t h = vhash(VV[i]);
    unsigned idx = (unsigned)(h & (HSIZE - 1));
    int found = -1;
    while (hstamp[idx] == curstamp) {
      int t = htab[idx];
      if (memcmp(TV[t], VV[i], np) == 0) { found = t; break; }
      idx = (idx + 1) & (HSIZE - 1);
    }
    if (found < 0) {
      found = T++;
      memcpy(TV[found], VV[i], np);
      TCNT[found] = 0;
      hstamp[idx] = curstamp; htab[idx] = found;
    }
    TCNT[found]++;
    tmpType[i] = found;
    npos++;
  }
  /* position lists per type */
  int acc = 0;
  for (int t = 0; t < T; t++) { TSTART[t] = acc; acc += TCNT[t]; }
  static int fillc[MAXT];
  for (int t = 0; t < T; t++) fillc[t] = 0;
  for (int i = 0; i < L; i++) if (tmpType[i] >= 0) {
    int t = tmpType[i];
    TPOSLIST[TSTART[t] + fillc[t]++] = i;
  }
  /* per prime order: types with v>0, descending v (bucket sort) */
  for (int j = 0; j < np; j++) {
    int c = 0;
    for (int v = K[j]; v >= 1; v--)
      for (int t = 0; t < T; t++) if (TV[t][j] == v) ORD[j][c++] = t;
    NZC[j] = c;
  }
}

static int bound_ok(int k) {
  for (int j = 0; j < np; j++) {
    if (R[j] <= 0) continue;
    int need = R[j], slots = k;
    int *o = ORD[j];
    for (int idx = 0; idx < NZC[j] && slots > 0; idx++) {
      int t = o[idx];
      int a = avail[t]; if (a <= 0) continue;
      int take = a < slots ? a : slots;
      need -= take * TV[t][j]; slots -= take;
      if (need <= 0) break;
    }
    if (need > 0) return 0;
  }
  return 1;
}

static long long nodes;
static int feasible(int k) {
  nodes++;
  int done = 1;
  for (int j = 0; j < np; j++) if (R[j] > 0) { done = 0; break; }
  if (done) return 1;
  if (k == 0) return 0;
  if (!bound_ok(k)) return 0;
  int bj = -1, best = 1 << 30;
  for (int j = 0; j < np; j++) if (R[j] > 0) {
    int c = 0;
    for (int idx = 0; idx < NZC[j]; idx++) if (avail[ORD[j][idx]] > 0) c++;
    if (c < best) { best = c; bj = j; }
  }
  int *cand = candpool + (size_t)depth * MAXT;
  int nc = 0;
  for (int idx = 0; idx < NZC[bj]; idx++) { int t = ORD[bj][idx]; if (avail[t] > 0) cand[nc++] = t; }
  /* sort by effective mass desc (insertion sort; lists are short) */
  static int effbuf[MAXD][1]; (void)effbuf;
  int *eff = (int *)malloc(sizeof(int) * (nc + 1));
  for (int c = 0; c < nc; c++) {
    int t = cand[c], s = 0;
    for (int j = 0; j < np; j++) if (R[j] > 0) s += (TV[t][j] < R[j] ? TV[t][j] : R[j]);
    eff[c] = s * 64 + TV[t][bj];
  }
  for (int a = 1; a < nc; a++) {
    int x = cand[a], ex = eff[a], b = a - 1;
    while (b >= 0 && eff[b] < ex) { cand[b + 1] = cand[b]; eff[b + 1] = eff[b]; b--; }
    cand[b + 1] = x; eff[b + 1] = ex;
  }
  free(eff);
  int saved[MAXD > 0 ? 1 : 1]; (void)saved;
  int *excl = (int *)malloc(sizeof(int) * (nc + 1)); int nex = 0;
  int *exclv = (int *)malloc(sizeof(int) * (nc + 1));
  int ok = 0;
  int oldR[MAXP];
  for (int c = 0; c < nc && !ok; c++) {
    int t = cand[c];
    if (avail[t] <= 0) continue;
    avail[t]--;
    memcpy(oldR, R, sizeof(int) * np);
    for (int j = 0; j < np; j++) R[j] -= TV[t][j];
    stackT[depth++] = t;
    if (feasible(k - 1)) { ok = 1; break; }
    depth--;
    memcpy(R, oldR, sizeof(int) * np);
    avail[t]++;
    excl[nex] = t; exclv[nex] = avail[t]; nex++; avail[t] = 0;
  }
  if (!ok) for (int x = nex - 1; x >= 0; x--) avail[excl[x]] = exclv[x];
  free(excl); free(exclv);
  return ok;
}

/* returns V; fills bestB (positions 1..L) */
static int solB[MAXD], solN;
static int solve(void) {
  build_types();
  for (int t = 0; t < T; t++) avail[t] = TCNT[t];
  for (int j = 0; j < np; j++) R[j] = E[j];
  int k = 0;
  while (!bound_ok(k)) k++;
  for (;; k++) {
    for (int t = 0; t < T; t++) avail[t] = TCNT[t];
    for (int j = 0; j < np; j++) R[j] = E[j];
    depth = 0;
    if (feasible(k)) {
      /* reconstruct positions */
      static int usedc[MAXT];
      for (int t = 0; t < T; t++) usedc[t] = 0;
      solN = depth;
      for (int d = 0; d < depth; d++) { int t = stackT[d]; solB[d] = TPOSLIST[TSTART[t] + usedc[t]++] + 1; }
      return k;
    }
    if (k > MAXD - 2) { fprintf(stderr, "too deep\n"); exit(1); }
  }
}

static int parse_A(char **pp) {
  char *p = *pp; char *end;
  nA = (int)strtol(p, &end, 10); if (end == p) return 0; p = end;
  L = 0;
  for (int i = 0; i < nA; i++) { Aval[i] = strtoll(p, &end, 10); p = end; if (Aval[i] > L) L = (int)Aval[i]; }
  *pp = p;
  if (L >= MAXL) { fprintf(stderr, "L too large\n"); exit(1); }
  /* factor */
  np = 0;
  for (int i = 0; i < nA; i++) {
    long long x = Aval[i];
    for (long long q = 2; q * q <= x; q++) while (x % q == 0) {
      int j; for (j = 0; j < np; j++) if (P[j] == q) break;
      if (j == np) { P[np] = (int)q; E[np] = 0; np++; }
      E[j]++; x /= q;
    }
    if (x > 1) { int j; for (j = 0; j < np; j++) if (P[j] == x) break;
      if (j == np) { P[np] = (int)x; E[np] = 0; np++; } E[j]++; }
    if (np >= MAXP) { fprintf(stderr, "too many primes\n"); exit(1); }
  }
  /* sort primes ascending */
  for (int a = 0; a < np; a++) for (int b = a + 1; b < np; b++) if (P[b] < P[a]) {
    int tp = P[a]; P[a] = P[b]; P[b] = tp; tp = E[a]; E[a] = E[b]; E[b] = tp; }
  for (int j = 0; j < np; j++) {
    long long pk = 1; int Kp = 0;
    while (pk <= L) { pk *= P[j]; Kp++; }         /* p^Kp > L */
    K[j] = E[j] < Kp ? E[j] : Kp;
    MOD[j] = 1; for (int t = 0; t < K[j]; t++) MOD[j] *= P[j];
  }
  return 1;
}

static void print_inst(int V) {
  printf("V=%d n=%d L=%d A=", V, nA, L);
  for (int i = 0; i < nA; i++) printf("%s%lld", i ? "," : "", Aval[i]);
  printf(" primes=");
  for (int j = 0; j < np; j++) printf("%s%d^%d/k%d", j ? "," : "", P[j], E[j], K[j]);
  printf(" res=");
  for (int j = 0; j < np; j++) printf("%s%lld", j ? "," : "", RES[j]);
  printf(" B=");
  for (int d = 0; d < solN; d++) printf("%s%d", d ? "," : "", solB[d]);
  printf("\n");
}

static unsigned long long rng = 88172645463325252ULL;
static unsigned long long xr(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }

int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: minb eval|exh|climb [limit]\n"); return 1; }
  for (int j = 0; j < MAXP; j++) ORD[j] = (int *)malloc(sizeof(int) * MAXT);
  candpool = (int *)malloc(sizeof(int) * (size_t)MAXD * MAXT);
  const char *mode = argv[1];
  long long limit = argc > 2 ? atoll(argv[2]) : 20000000LL;
  static char line[1 << 16];
  while (fgets(line, sizeof line, stdin)) {
    char *p = line;
    if (!parse_A(&p)) continue;
    if (!strcmp(mode, "eval")) {
      for (int j = 0; j < np; j++) { char *end; RES[j] = strtoll(p, &end, 10); p = end; RES[j] %= MOD[j]; }
      for (int j = 0; j < np; j++) fill_prime(j);
      int V = solve(); print_inst(V);
    } else if (!strcmp(mode, "exh")) {
      long long tot = 1; for (int j = 0; j < np; j++) { tot *= MOD[j]; if (tot > limit) break; }
      if (tot > limit) { printf("SKIP n=%d L=%d tot>%lld\n", nA, L, limit); fflush(stdout); continue; }
      for (int j = 0; j < np; j++) { RES[j] = 0; fill_prime(j); }
      int bestV = -1; long long cntbest = 0, bestRes[MAXP]; int bestB[MAXD], bestN = 0;
      int hist[MAXD]; memset(hist, 0, sizeof hist);
      for (long long it = 0; it < tot; it++) {
        int V = solve(); hist[V]++;
        if (V > bestV) { bestV = V; cntbest = 0; memcpy(bestRes, RES, sizeof(long long) * np); bestN = solN; memcpy(bestB, solB, sizeof(int) * solN); }
        if (V == bestV) cntbest++;
        /* increment mixed radix (last prime fastest) */
        for (int j = np - 1; j >= 0; j--) {
          RES[j]++;
          if (RES[j] < MOD[j]) { fill_prime(j); break; }
          RES[j] = 0; fill_prime(j);
        }
      }
      memcpy(RES, bestRes, sizeof(long long) * np); solN = bestN; memcpy(solB, bestB, sizeof(int) * bestN);
      print_inst(bestV);
      printf("  tuples=%lld count_at_max=%lld hist=", tot, cntbest);
      for (int v = 0; v <= bestV; v++) printf("%s%d", v ? "," : "", hist[v]);
      printf("\n"); fflush(stdout);
    } else if (!strcmp(mode, "climb")) {
      char *end; int restarts = (int)strtol(p, &end, 10); p = end; if (restarts <= 0) restarts = 20;
      unsigned long long seed = strtoull(p, &end, 10); if (end != p && seed) rng = seed;
      int bestV = -1; long long bestRes[MAXP]; int bestB[MAXD], bestN = 0;
      for (int rs = 0; rs < restarts; rs++) {
        for (int j = 0; j < np; j++) { RES[j] = (long long)(xr() % (unsigned long long)MOD[j]); fill_prime(j); }
        int cur = solve();
        int improved = 1, passes = 0;
        while (improved && passes < 50) {
          improved = 0; passes++;
          for (int jj = 0; jj < np; jj++) {
            int j = (int)(xr() % np);
            long long keep = RES[j]; int bv = cur; long long br = keep; int ties = 1;
            long long mm = MOD[j];
            long long step = 1, cnt = mm;
            if (mm > 4096) { cnt = 4096; }
            for (long long c = 0; c < cnt; c++) {
              long long r = (mm > 4096) ? (long long)(xr() % (unsigned long long)mm) : c;
              if (r == keep) continue;
              RES[j] = r; fill_prime(j);
              int V = solve();
              if (V > bv) { bv = V; br = r; ties = 1; }
              else if (V == bv) { ties++; if (xr() % ties == 0) br = r; }
            }
            (void)step;
            RES[j] = br; fill_prime(j);
            if (bv > cur) { cur = bv; improved = 1; }
          }
        }
        int V = solve();
        if (V > bestV) { bestV = V; memcpy(bestRes, RES, sizeof(long long) * np); bestN = solN; memcpy(bestB, solB, sizeof(int) * solN); }
      }
      memcpy(RES, bestRes, sizeof(long long) * np); solN = bestN; memcpy(solB, bestB, sizeof(int) * bestN);
      print_inst(bestV); fflush(stdout);
    }
  }
  return 0;
}
