"""Theorem 5 of THEORY.md: rule out Hall violators of each size t, with EXACT single and pairwise counts.

Gap form. Let S be a periodic set of integers with elements u_0 < u_1 < ... and put
    G_t(S) = max_i (u_{i+t} - u_i).
Then every run of L consecutive integers contains at least t elements of S  iff  L >= G_t(S).
  - If L < G_t, take i attaining the max: the run u_i+1 .. u_i+L misses u_{i+t}, so it holds
    at most t-1 elements.
  - If L >= G_t, a run m+1 .. m+L contains u_{i+1} .. u_{i+t}, where u_i is the last element <= m.
So "some interval of length L has |S n I| <= t-1"  iff  L < G_t(S).

O(a) = S_a n I, where S_a is the set of multiples of the co-components a/q. S_a has period a and
only 1 + sum(q-1) elements per period, so G_t(S_a) is exact and cheap. For a pair, S_a u S_b has
period N = lcm(a, b) and (N/a)*c_a + (N/b)*c_b elements per period (sparse), also exact.

Hall. A violator T (|T| = t, |N(T)| <= t-1) at length L needs
  (1) L < G_t(S_a) for every a in T, and a <= L                (a is "bad" at L), and
  (2) L < G_t(S_a u S_b) for every pair a, b in T             (because |O(a) u O(b)| <= |N(T)|).
Each a is bad exactly for L in [a, G_t(S_a) - 1]. Let a* = max T. Every element of T is bad at
L = a*, and every pair condition L < G holds at a* <= L too. So T is a t-clique, containing a*, in
the graph at L = a* on the bad elements, with edges given by (2). We search, for every candidate a,
for a (t-1)-clique in the neighbourhood of a at L = a. If none exists for any a, no Hall violator
of size t exists.

Usage:
  python3 pair_hall.py T0 T1          check t = T0..T1 (stops at the first t it cannot exclude)
  python3 pair_hall.py test N SEED    brute-force checks of the gap form (singles and pairs)
"""
import math
import random
import sys
import time

import numpy as np
import networkx as nx

from greedy_n1 import candidates, bad_interval

KLIMIT = 40_000_000          # max elements per period for an exact pair computation

_pos = {}


def positions(a, comps):
    """sorted elements of S_a in [0, a)."""
    if a not in _pos:
        s = set()
        for q in comps:
            d = a // q
            s.update(range(0, a, d))
        _pos[a] = np.array(sorted(s), dtype=np.int64)
    return _pos[a]


def gap(u, N, t):
    """G_t of the set u + N*Z, where u is sorted in [0, N)."""
    c = len(u)
    reps = t // c + 2
    ext = np.concatenate([u + k * N for k in range(reps)])
    return int((ext[t:t + c] - ext[:c]).max())


def single_gap(a, comps, t):
    return gap(positions(a, comps), a, t)


def pair_elems(a, ca, b, cb):
    g = math.gcd(a, b)
    N = a // g * b
    return N, (N // a) * len(positions(a, ca)) + (N // b) * len(positions(b, cb))


def pair_gap(a, ca, b, cb, t):
    """exact G_t(S_a u S_b), or None if the period is too large to enumerate."""
    N, k = pair_elems(a, ca, b, cb)
    if k > KLIMIT:
        return None
    pa = (np.arange(N // a, dtype=np.int64)[:, None] * a + positions(a, ca)[None, :]).ravel()
    pb = (np.arange(N // b, dtype=np.int64)[:, None] * b + positions(b, cb)[None, :]).ravel()
    return gap(np.union1d(pa, pb), N, t)


# ---------------------------------------------------------------- brute-force checks
def brute_minwin(ds, L):
    N = 1
    for d in ds:
        N = N // math.gcd(N, d) * d
    best = None
    for m in range(N):
        c = sum(1 for y in range(m + 1, m + L + 1) if any(y % d == 0 for d in ds))
        best = c if best is None else min(best, c)
    return best


def self_test(trials, seed):
    rnd = random.Random(seed)
    cands = [c for c in candidates(16) if c[0] <= 150]
    for _ in range(trials):
        (a, ca), (b, cb) = rnd.sample(cands, 2)
        t = rnd.randint(3, 16)
        L = rnd.randint(max(a, b), 3 * max(a, b))
        # single
        ds = [a // q for q in ca]
        assert (brute_minwin(ds, L) <= t - 1) == (L < single_gap(a, ca, t)), (a, L, t)
        # pair
        ds2 = sorted(set(ds) | {b // q for q in cb})
        assert (brute_minwin(ds2, L) <= t - 1) == (L < pair_gap(a, ca, b, cb, t)), (a, b, L, t)
    print(f"self-test: {trials} random (pair, t, L): gap form == brute-force window minimum")


# ---------------------------------------------------------------- the search
def check_t(t):
    comps, hi = {}, {}
    ncand = 0
    for a, c in candidates(t):
        ncand += 1
        g1 = single_gap(a, c, t)
        if g1 <= a:                     # every window of length >= a has >= t elements of O(a)
            continue
        iv = bad_interval(a, c, t)      # the cheaper bound of greedy_n1 must agree
        assert iv is not None and g1 - 1 <= iv[1], (a, c, t, g1, iv)
        comps[a] = c
        hi[a] = g1 - 1
    order = sorted(comps)
    cache = {}
    nfallback = 0

    def edge(u, v, L):
        nonlocal nfallback
        key = (u, v) if u < v else (v, u)
        if key not in cache:
            g = pair_gap(u, comps[u], v, comps[v], t)
            if g is None:
                nfallback += 1
                g = min(hi[u], hi[v]) + 1           # no pair information: keep the edge
            cache[key] = g
        return L < cache[key]

    best = (0, None, None)
    examined = 0
    maxbad = 0
    active = []
    for a in order:
        active = [b for b in active if hi[b] >= a]
        maxbad = max(maxbad, len(active) + 1)
        if len(active) + 1 >= t:
            examined += 1
            star = [b for b in active if edge(a, b, a)]
            if len(star) + 1 > best[0]:
                H = nx.Graph()
                H.add_nodes_from(star)
                for i in range(len(star)):
                    for j in range(i + 1, len(star)):
                        if edge(star[i], star[j], a):
                            H.add_edge(star[i], star[j])
                cl, w = nx.max_weight_clique(H, weight=None) if star else ([], 0)
                if w + 1 > best[0]:
                    best = (w + 1, a, sorted(list(cl) + [a]))
        active.append(a)
    return dict(ncand=ncand, nbad=len(order), maxbad=maxbad, examined=examined,
                pairs=len(cache), fallback=nfallback, best=best)


if __name__ == "__main__":
    if sys.argv[1] == "test":
        self_test(int(sys.argv[2]), int(sys.argv[3]))
        sys.exit(0)
    t0, t1 = int(sys.argv[1]), int(sys.argv[2])
    for t in range(t0, t1 + 1):
        st = time.time()
        r = check_t(t)
        w, L, cl = r["best"]
        flag = "excluded" if w < t else "NOT excluded"
        print(f"t={t:3d}  cands {r['ncand']:6d}  ever-bad {r['nbad']:5d}  max|Bad| {r['maxbad']:4d}  "
              f"points {r['examined']:5d}  pairs {r['pairs']:7d}  fallback {r['fallback']:4d}  "
              f"max clique {w:3d} (L={L})  -> size-{t} violator {flag}  [{time.time()-st:.1f}s]",
              flush=True)
        if w >= t:
            print("   clique:", cl, flush=True)
            break
