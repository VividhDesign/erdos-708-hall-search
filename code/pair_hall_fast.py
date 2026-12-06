"""pair_hall.py with the pair tests and the search in C (pairgap.c, search.c). Same search, same output.

Build the C part first, in this folder:
    clang -O2 -shared -fPIC -o pairgap.so pairgap.c search.c        (gcc works too)

The candidates, their exact single gaps and the check against greedy_n1.bad_interval come from
pair_hall.py and greedy_n1.py, as before. The search itself (the sweep over centers, the stars, the graphs
on the stars and their largest cliques) runs in C, in search.c, in the same order as pair_hall.check_t.
The search is also kept here in Python (check_t, option "py"), with only the pair tests in C, so that the
two can be compared.

The pair test asks whether L < G_t(S_u u S_v). It is answered in this order:
  1. if G_t(S_u u S_v) has already been computed for this pair, use it;
  2. if the bounds have already shown G_t(S_u u S_v) <= L0 for some L0 <= L, the answer is no;
  3. pairgap.pair_bound: window counts of S_u, S_v and S_u n S_v (inclusion-exclusion). This decides
     most pairs with work proportional to t, and both of its answers are proofs (see pairgap.c);
  4. otherwise pairgap.pair_gap: the exact gap, by merging the two periodic streams over one period.
     The merge stops early once it reaches min(G_t(S_u), G_t(S_v)), an upper bound, so it is still exact.
Every answer is exact, so the graph, the cliques and the output are the same as with pair_hall.py.
There is no size limit and no fallback.

The largest cliques are found exactly in both versions: by networkx.max_weight_clique in the Python
search, and by a bitset branch and bound with colouring bounds in search.c. "test" checks the C one
against networkx, and the C search against the Python search.

lb mode (options lb, lball, lboff; C only). Pairs alone stop excluding violators at t = 95, where the
graph at center 1311 has a clique of size 95. lb mode uses the same sweep, the same stars and the same
pair tests, but a clique only counts if it also passes lower bounds for the union of more than two sets
(THEORY.md, Lemma 5.3). If T is a violator of size t with center a, there is a window W of a consecutive
integers with |N(C) n W| <= t - 1 for every C in T, so a lower bound >= t for some C rules T out. The
search in each star is a branch and bound: at each node (a clique C, center first, in the order of the
search) every candidate v with block bound of C, v >= t, or with Bonferroni filter bound of C u {v}
>= t (a form of the Bonferroni bound that is updated from node to node, see search.c), is dropped from
the whole subtree, which is sound because both are lower bounds for |N(C u {v}) n W| in every window
W; the colouring bound prunes as before; a clique of size t that is reached is also checked against
the Bonferroni bound. A survivor is a clique of size t that passes every bound on the way; it is
re-checked in Python (exact pair gaps and the bounds, from the Python versions of the bounds), and it
is not a violator unless shown to be one. "No survivor" excludes every violator of size t. Every
clique that passes the bounds in every order is found (test 8 checks this on random graphs).

Usage:
  python3 pair_hall_fast.py T0 T1          check t = T0..T1 (stops at the first t it cannot exclude)
  python3 pair_hall_fast.py T0 T1 py       the same with the search in Python (networkx cliques)
  python3 pair_hall_fast.py T0 T1 merge    step 3 switched off, so every pair is merged (also with py)
  python3 pair_hall_fast.py T0 T1 lb       lb mode, stops at the first survivor
  python3 pair_hall_fast.py T0 T1 lball    lb mode, counts every survivor and goes on to the next t
  python3 pair_hall_fast.py T0 T1 lboff    lb mode with the union bounds switched off, a check of the
                                           sweep: it must stop at the first clique of size t, as the
                                           pair mode does (at t = 95: center 1311)
  python3 pair_hall_fast.py test N SEED    checks of the C code against brute force, pair_hall.pair_gap
                                           (numpy) and networkx, N cases each, of the C search against
                                           the Python search for t = 2..40, and of the union bounds and
                                           the lb search against Python and brute force

The output lines have the same format as those of pair_hall.py (lb mode prints the number of centers
searched and of survivors instead of the largest clique). Each run also prints to stderr how many pair
tests each step decided (the same in both searches), and for the C search the number of
branch-and-bound nodes of the clique search (in lb mode: nodes and the largest depth, candidates dropped
by the block bound and by the Bonferroni filter, cliques of size t reached and how many of them the
Bonferroni bound ruled out).
"""
import ctypes
import itertools
import math
import os
import random
import sys
import time

import networkx as nx
import numpy as np

import pair_hall as ph
from greedy_n1 import candidates, bad_interval

_lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "pairgap.so"))
_I, _P = ctypes.c_int64, ctypes.c_void_p
_lib.pair_gap.restype = _I
_lib.pair_gap.argtypes = [_I, _P, _I, _I, _P, _I, _I, _I, _I]
_lib.pair_bound.restype = _I
_lib.pair_bound.argtypes = [_I, _P, _I, _P, _I, _I, _P, _I, _P, _I, _I, _I, _I]
_lib.win_minmax_ext.restype = None
_lib.win_minmax_ext.argtypes = [_P, _I, _I, _I, _P]
_lib.overlap_k.restype = _I
_lib.overlap_k.argtypes = [_P, _I, _P, _I, _I, _P]
_lib.max_clique_bytes.restype = _I
_lib.max_clique_bytes.argtypes = [_I, _P, _I, _P]
_lib.search.restype = _I
_lib.search.argtypes = [_I, _P, _P, _P, _P, _P, _P, _I, _I, _I, _P, _P]
_lib.block_lb_seq.restype = _I
_lib.block_lb_seq.argtypes = [_I, _P, _P, _P, _I, _P]
_lib.seq_bonf_ext.restype = _I
_lib.seq_bonf_ext.argtypes = [_P, _I, _I]
_lib.lb_search_bytes.restype = _I
_lib.lb_search_bytes.argtypes = [_I, _P, _P, _P, _P, _P, _I, _I, _I, _I, _I, _P, _P]
_lib.bonf_inc_ext.restype = _I
_lib.bonf_inc_ext.argtypes = [_P, _I, _P, _I, _I]

_keep = {}      # a -> (positions array, divisor array): keeps the memory behind the pointers alive


def _arrays(a, comps):
    """(pointer, length) for the elements of S_a in [0, a), and for the numbers a/q (q a component)."""
    if a not in _keep:
        p = ph.positions(a, comps)
        assert p.dtype == np.int64 and p.flags["C_CONTIGUOUS"] and p[0] == 0
        d = np.array([a // q for q in comps], dtype=np.int64)
        _keep[a] = (p, d, (p.ctypes.data, len(p), d.ctypes.data, len(d)))
    return _keep[a][2]


def pair_gap_c(a, ca, b, cb, t, cap=0):
    """exact G_t(S_a u S_b). With cap = min(G_t(S_a), G_t(S_b)) the merge may stop early (same value)."""
    pa, na, _, _ = _arrays(a, ca)
    pb, nb, _, _ = _arrays(b, cb)
    N = a // math.gcd(a, b) * b
    g = _lib.pair_gap(a, pa, na, b, pb, nb, N, t, cap)
    if g < 0:
        raise RuntimeError(f"pair_gap failed ({g}) for a={a} {ca}, b={b} {cb}, t={t}, cap={cap}")
    return g


def pair_bound_c(u, cu, v, cv, L, t, exact_k=1):
    """1 if the bounds prove L < G_t(S_u u S_v), 0 if they prove G_t(S_u u S_v) <= L, 2 if undecided."""
    pu, nu, du, mu = _arrays(u, cu)
    pv, nv, dv, mv = _arrays(v, cv)
    d = _lib.pair_bound(u, pu, nu, du, mu, v, pv, nv, dv, mv, L, t, exact_k)
    if d < 0:
        raise RuntimeError(f"pair_bound failed ({d}) for u={u} {cu}, v={v} {cv}, L={L}, t={t}")
    return d


# ---------------------------------------------------------------- union lower bounds (lb mode)
# The same bounds as in search.c, written out again in Python for the self-test.
def _cm(x, L):
    """the largest number of multiples of x in L consecutive integers"""
    return (L - 1) // x + 1


def _reduce(ds):
    """sorted, with every entry that is a multiple of an earlier one dropped (the union of the dZ stays)"""
    out = []
    for x in sorted(ds):
        if not any(x % y == 0 for y in out):
            out.append(x)
    return out


def overlap_ub_py(dv, pm, L):
    """upper bound for max_W |S_v n U n W|, S_v = union of dZ (d in dv), U = union of eZ (e in pm)"""
    lat = sorted((d * e // math.gcd(d, e), g) for g, d in enumerate(dv) for e in pm)
    kept, gs = [], [0] * len(dv)
    for x, g in lat:
        if any(x % y == 0 for y in kept):
            continue
        kept.append(x)
        gs[g] += _cm(x, L)
    return sum(min(_cm(d, L), s_) for d, s_ in zip(dv, gs))


def block_lb_py(seq, L):
    """the block bound along seq = [(moduli, mn), ...]: the list of its values for each prefix"""
    pm, lb, out = [], 0, []
    for dv, mn in seq:
        lb += mn if not pm else max(0, mn - overlap_ub_py(dv, pm, L))
        out.append(lb)
        pm = _reduce(pm + list(dv))
    return out


def seq_bonf_py(D, L):
    D = _reduce(D)
    lb = 0
    for i, d in enumerate(D):
        k1 = sum(_cm(x, L) for x in _reduce([d * e // math.gcd(d, e) for e in D[:i]]))
        lb += max(0, L // d - k1)
    return lb


def block_lb_c(seq, L):
    off = np.zeros(len(seq) + 1, dtype=np.int64)
    off[1:] = np.cumsum([len(dv) for dv, _ in seq])
    mods = np.array([d for dv, _ in seq for d in dv] + [0], dtype=np.int64)
    mn = np.array([m for _, m in seq] + [0], dtype=np.int64)
    pre = np.zeros(len(seq) + 1, dtype=np.int64)
    if _lib.block_lb_seq(len(seq), off.ctypes.data, mods.ctypes.data, mn.ctypes.data, L, pre.ctypes.data):
        raise RuntimeError("block_lb_seq failed")
    return [int(x) for x in pre[:len(seq)]]


def seq_bonf_c(D, L):
    arr = np.array(list(D) + [0], dtype=np.int64)
    r = _lib.seq_bonf_ext(arr.ctypes.data, len(D), L)
    if r < 0:
        raise RuntimeError("seq_bonf_ext failed")
    return r


def bonf_inc_py(pm, X, L):
    """The Bonferroni filter bound of search.c (bonf_state, then bonf_cand with every term) for a node
    with the moduli pm and a candidate with the moduli X: Lemma 5.3 for the list pm, X' in increasing
    order (X' = the x in X that are not multiples of an element of pm or of a smaller x), where each
    element's cover is the lcms with the earlier elements, multiples dropped; an element of pm whose
    cover from pm alone already reaches floor(L/D) counts 0, one with a divisor in X' counts 0, and the
    term of any other element of pm is capped at its value from pm alone."""
    lcm = lambda u, v: u * v // math.gcd(u, v)
    pm = _reduce(pm)
    xs = []
    for x in sorted(X):
        if not any(x % f == 0 for f in pm) and not any(x % y == 0 for y in xs):
            xs.append(x)
    tot = 0
    for k, x in enumerate(xs):
        cov = _reduce([lcm(x, f) for f in pm if f < x] + [lcm(x, y) for y in xs[:k]])
        tot += max(0, L // x - sum(_cm(l, L) for l in cov))
    for i, D in enumerate(pm):
        fl = L // D
        R = _reduce([lcm(D, e) for e in pm[:i]])
        S = sum(_cm(l, L) for l in R)
        if S >= fl or any(D % x == 0 for x in xs if x < D):
            continue
        R2 = _reduce(R + [lcm(D, x) for x in xs if x < D])
        tot += max(0, min(fl - S, fl - sum(_cm(l, L) for l in R2)))
    return tot


def bonf_inc_c(pm, X, L):
    a = np.array(list(pm) + [0], dtype=np.int64)
    b = np.array(list(X) + [0], dtype=np.int64)
    r = _lib.bonf_inc_ext(a.ctypes.data, len(pm), b.ctypes.data, len(X), L)
    if r < 0:
        raise RuntimeError("bonf_inc_ext failed")
    return r


def mn_c(a, comps, L):
    """min_W |S_a n W| over runs W of L consecutive integers"""
    p, n, _, _ = _arrays(a, comps)
    out = np.zeros(2, dtype=np.int64)
    _lib.win_minmax_ext(p, n, a, L, out.ctypes.data)
    return int(out[0])


def _brute_union_min(D, L):
    """min over runs W of L consecutive integers of |W n union of dZ, d in D| (D reduced, small lcm)"""
    P = math.lcm(*D)
    ind = np.zeros(P + L, dtype=np.int64)
    for d in D:
        ind[::d] = 1
    cum = np.concatenate([[0], np.cumsum(ind)])
    return int((cum[L:L + P] - cum[:P]).min())


# ---------------------------------------------------------------- checks of the C code
def _brute_win(p, per, L):
    """min and max of |S n W| over all runs W of L consecutive integers, S = p + per*Z (every start)."""
    ext = np.concatenate([p + k * per for k in range(L // per + 3)])
    y = np.arange(per)
    cnt = np.searchsorted(ext, y + L - 1, side="right") - np.searchsorted(ext, y, side="left")
    return int(cnt.min()), int(cnt.max())


def _brute_k(u, cu, v, cv, L):
    """max over runs W of L consecutive integers of |S_u n S_v n W|, from an indicator array."""
    N = u // math.gcd(u, v) * v
    ind = np.zeros(N + L, dtype=np.int64)
    for q in cu:
        for q2 in cv:
            ind[::math.lcm(u // q, v // q2)] = 1
    cum = np.concatenate([[0], np.cumsum(ind)])
    return int((cum[L:L + N] - cum[:N]).max())


def self_test(trials, seed):
    rnd = random.Random(seed)
    cands = [c for c in candidates(16) if c[0] <= 150]
    for _ in range(trials):
        (a, ca), (b, cb) = rnd.sample(cands, 2)
        t = rnd.randint(3, 16)
        L = rnd.randint(max(a, b), 3 * max(a, b))
        ds2 = sorted({a // q for q in ca} | {b // q for q in cb})
        assert (ph.brute_minwin(ds2, L) <= t - 1) == (L < pair_gap_c(a, ca, b, cb, t)), (a, b, L, t)
    print(f"self-test 1: {trials} random (pair, t, L): C gap == brute-force window minimum")

    for t in (30, 45, 60):
        cs = list(candidates(t))
        hi = {a: ph.single_gap(a, c, t) - 1 for a, c in cs}
        nlow = 0
        for _ in range(trials):
            (a, ca), (b, cb) = rnd.sample(cs, 2)
            if ph.pair_elems(a, ca, b, cb)[1] > 3_000_000:      # keep the numpy side quick
                continue
            g = ph.pair_gap(a, ca, b, cb, t)
            cap = min(hi[a], hi[b]) + 1
            assert g <= cap, (a, b, t, g, cap)
            assert pair_gap_c(a, ca, b, cb, t) == g, (a, b, t)
            assert pair_gap_c(a, ca, b, cb, t, cap) == g, (a, b, t)
            nlow += g < cap
        print(f"self-test 2, t={t}: {trials} random candidate pairs, C gap == numpy gap with and without "
              f"the early stop ({nlow} had G below the cap)")

    cs = [c for c in candidates(40) if c[0] <= 20000]
    out = np.zeros(2, dtype=np.int64)
    for _ in range(trials):
        a, ca = rnd.choice(cs)
        L = rnd.randint(1, 4 * a)
        p, n, _, _ = _arrays(a, ca)
        _lib.win_minmax_ext(p, n, a, L, out.ctypes.data)
        assert (int(out[0]), int(out[1])) == _brute_win(ph.positions(a, ca), a, L), (a, ca, L)
    nk = 0
    k1 = np.zeros(1, dtype=np.int64)
    while nk < trials:
        (u, cu), (v, cv) = rnd.sample(cs, 2)
        if u // math.gcd(u, v) * v > 2_000_000:
            continue
        L = rnd.randint(1, 3 * max(u, v))
        _, _, du, mu = _arrays(u, cu)
        _, _, dv, mv = _arrays(v, cv)
        k = _lib.overlap_k(du, mu, dv, mv, L, k1.ctypes.data)
        assert k == _brute_k(u, cu, v, cv, L) and k <= k1[0], (u, cu, v, cv, L, k, int(k1[0]))
        nk += 1
    print(f"self-test 3: {trials} window min/max of S_a and {trials} values of K = max |S_u n S_v n W|, "
          f"C == brute force over every window position")

    for t in (12, 30, 45, 60, 75):
        # pairs and L of the kind the search tests: both single gaps above L, so that the answer
        # is not already forced by G_t(S_u u S_v) <= min(G_t(S_u), G_t(S_v))
        cs = [(a, c, ph.single_gap(a, c, t) - 1) for a, c in candidates(t)]
        cs = [x for x in cs if x[2] >= x[0]]
        tally = {0: 0, 1: 0, 2: 0}
        n = 0
        while n < trials:
            (u, cu, hu), (v, cv, hv) = rnd.sample(cs, 2)
            m = max(u, v)
            if min(hu, hv) < m or ph.pair_elems(u, cu, v, cv)[1] > 5_000_000:
                continue
            L = m if n % 2 == 0 else rnd.randint(m, min(hu, hv))     # the star test, and later tests
            g = pair_gap_c(u, cu, v, cv, t)
            for ek in (0, 1):
                d = pair_bound_c(u, cu, v, cv, L, t, ek)
                assert d == 2 or d == (L < g), (u, cu, v, cv, L, t, d, g)
            tally[d] += 1
            n += 1
        print(f"self-test 4, t={t}: bounds agree with the exact gap on {n} random (pair, L) with both "
              f"single gaps above L: {tally[1]} proved edges, {tally[0]} proved non-edges, "
              f"{tally[2]} undecided")

    shapes = [(0, .5), (1, .5), (2, .5), (7, .5), (30, .3), (30, .9), (63, .5), (64, .7), (65, .5),
              (100, .3), (128, .5), (129, .6), (200, .2)]
    nfound = 0
    for _ in range(trials):
        n, p = rnd.choice(shapes)
        G = nx.gnp_random_graph(n, p, seed=rnd.randrange(1 << 30))
        A = np.zeros((max(n, 1), max(n, 1)), dtype=np.uint8)
        for x, y in G.edges():
            A[x, y] = A[y, x] = 1
        w = nx.max_weight_clique(G, weight=None)[1] if n else 0
        lb = rnd.randint(-1, w + 1)
        out = np.zeros(n + 1, dtype=np.int64)
        r = _lib.max_clique_bytes(n, A.ctypes.data, lb, out.ctypes.data)
        if w > lb:
            cl = [int(x) for x in out[:r]]
            assert r == w and len(set(cl)) == r, (n, p, lb, w, r)
            assert all(A[x, y] for x in cl for y in cl if x != y), (n, p, lb, cl)
            nfound += 1
        else:
            assert r == lb, (n, p, lb, w, r)
    print(f"self-test 5: {trials} random graphs (up to 200 vertices), C clique search == networkx "
          f"({nfound} with a clique above the given lower bound, each checked to be a clique)")

    for t in range(2, 41):
        r1, r2 = check_t(t), check_t_c(t)
        for k in ("ncand", "nbad", "maxbad", "examined", "pairs", "fallback", "stats"):
            assert r1[k] == r2[k], (t, k, r1[k], r2[k])
        assert r1["best"][:2] == r2["best"][:2], (t, r1["best"], r2["best"])
        w, L, cl = r2["best"]
        if w:                           # the clique found in C really is one, by the exact pair gaps
            _, comps, hi, _ = prepare(t)
            assert len(cl) == w and L == max(cl) and all(hi[x] >= L for x in cl), (t, r2["best"])
            assert all(L < pair_gap_c(x, comps[x], y, comps[y], t) for x in cl for y in cl if x < y), t
    print("self-test 6: t = 2..40, C search == Python search (every count, the size of the largest "
          "clique and where it was found); each clique found in C re-checked with exact pair gaps")

    # 7: the union bounds of lb mode, C == the Python versions above, and <= the true minimum
    cs = [c for c in candidates(30) if c[0] <= 420]
    n7 = ntight = nchk = nfil = nfeq = 0
    while n7 < trials:
        T = rnd.sample(cs, rnd.randint(1, 6))
        m = max(a for a, _ in T)
        L = m if rnd.random() < 0.5 else rnd.randint(m, 3 * m)
        seq = [([a // q for q in c], mn_c(a, c, L)) for a, c in T]
        if math.lcm(*_reduce([d for dv, _ in seq for d in dv])) > 1_000_000:
            continue
        for (a, c), (_, mn) in zip(T, seq):
            assert mn == _brute_union_min(_reduce([a // q for q in c]), L), (a, c, L)
        pc = block_lb_c(seq, L)
        assert pc == block_lb_py(seq, L), (T, L, pc)
        for i in range(len(seq)):
            Di = _reduce([d for dv, _ in seq[:i + 1] for d in dv])
            true = _brute_union_min(Di, L)
            sb = seq_bonf_c(Di, L)
            assert sb == seq_bonf_py(Di, L), (Di, L)
            assert pc[i] <= true and sb <= true, (T, L, i, pc[i], sb, true)
            nchk += 1
            ntight += max(pc[i], sb) == true
            if i:                       # the filter bound for (the first i sets, set i)
                pmi = _reduce([d for dv, _ in seq[:i] for d in dv])
                bi = bonf_inc_c(pmi, seq[i][0], L)
                assert bi == bonf_inc_py(pmi, seq[i][0], L), (pmi, seq[i][0], L)
                assert bi <= sb <= true, (pmi, seq[i][0], L, bi, sb, true)
                nfil += 1
                nfeq += bi == sb
        n7 += 1
    # and on random sets of moduli: divisors of 55440 = 2^4 3^2 5 7 11 (so every lcm is small)
    dv55 = [d for d in range(2, 55441) if 55440 % d == 0]
    for _ in range(trials):
        L = rnd.randint(1, 3000)
        pmr = rnd.sample(dv55, rnd.randint(1, 8))
        X = rnd.sample(dv55, rnd.randint(1, 4))
        bi = bonf_inc_c(pmr, X, L)
        assert bi == bonf_inc_py(pmr, X, L), (pmr, X, L)
        Dr = _reduce(pmr + X)
        sb = seq_bonf_c(Dr, L)
        true = _brute_union_min(Dr, L)
        assert bi <= sb <= true, (pmr, X, L, bi, sb, true)
        nfil += 1
        nfeq += bi == sb
    print(f"self-test 7: {trials} random sequences of up to 6 candidates: block bound and Bonferroni bound "
          f"in C == Python, and <= the true window minimum, brute force over every window, for each of "
          f"{nchk} prefixes ({ntight} of them tight); Bonferroni filter bound in C == Python and <= the "
          f"Bonferroni bound of the union in {nfil} cases (prefixes, and {trials} random sets of divisors "
          f"of 55440), equal to it in {nfeq}")

    # 8: the filtered clique search of lb mode against all cliques, in every order
    cs = [c for c in candidates(30) if c[0] <= 700]
    n8, tally = 0, {"robust": 0, "only some orders": 0, "none": 0, "found": 0, "filter used": 0}
    while n8 < trials:
        n, target = rnd.randint(0, 10), rnd.randint(1, 4)
        pts = sorted(rnd.sample(cs, n + 1))
        (ca, cc), verts = pts[-1], pts[:-1]
        L = ca if rnd.random() < 0.7 else rnd.randint(ca, 2 * ca)
        pr = rnd.choice([0.4, 0.7, 1.0])
        A = np.zeros((max(n, 1), max(n, 1)), dtype=np.uint8)
        for x, y in itertools.combinations(range(n), 2):
            if rnd.random() < pr:
                A[x, y] = A[y, x] = 1
        vm = [[a // q for q in c] for a, c in verts]
        vmn = [mn_c(a, c, L) for a, c in verts]
        cm, cmn = [ca // q for q in cc], mn_c(ca, cc, L)
        bimemo, blkmemo = {}, {}

        def bi(S, w):                   # the filter bound at the node S (with the center), candidate w
            key = (frozenset(S), w)
            if key not in bimemo:
                bimemo[key] = bonf_inc_c(_reduce(cm + [d for x in S for d in vm[x]]), vm[w], L)
            return bimemo[key]

        def blk(s):                     # the block bound along s (center first)
            if s not in blkmemo:
                blkmemo[s] = block_lb_c([(cm, cmn)] + [(vm[x], vmn[x]) for x in s], L)[-1]
            return blkmemo[s]

        def order_val(o):               # the largest bound the search meets on its way to o, in this
            return max(max(blk(o[:p] + (w,)), bi(o[:p], w))    # order: at each node o[:p] it tests
                       for p in range(len(o)) for w in o[p:])  # every w still to come

        info = []                       # (clique, the largest value over all orders, the smallest)
        for K in itertools.combinations(range(n), target):
            if not all(A[x, y] for x, y in itertools.combinations(K, 2)):
                continue
            sb = seq_bonf_c(cm + [d for x in K for d in vm[x]], L)
            vals = [order_val(o) for o in itertools.permutations(K)]
            info.append((K, max(sb, max(vals)), max(sb, min(vals))))
        if info and rnd.random() < 0.8:
            K, rob, pos = rnd.choice(info)
            thr = rnd.choice([pos, pos + 1, rob, rob + 1])
        else:
            thr = rnd.randint(cmn, cmn + 40)
        vmoff = np.zeros(n + 1, dtype=np.int64)
        vmoff[1:] = np.cumsum([len(x) for x in vm])
        vmod = np.array([d for x in vm for d in x] + [0], dtype=np.int64)
        vmna = np.array(vmn + [0], dtype=np.int64)
        cma = np.array(cm + [0], dtype=np.int64)
        out = np.zeros(target + 1, dtype=np.int64)
        st = np.zeros(7, dtype=np.int64)
        r = _lib.lb_search_bytes(n, A.ctypes.data, vmoff.ctypes.data, vmod.ctypes.data, vmna.ctypes.data,
                                 cma.ctypes.data, len(cm), cmn, L, thr, target, out.ctypes.data, st.ctypes.data)
        robust = any(rob < thr for _, rob, _ in info)
        possible = any(pos < thr for _, _, pos in info)
        assert r in (0, 1), r
        if robust:                      # a clique that every order lets through must be found
            assert r == 1, (verts, ca, L, thr, target, info)
        if not possible:                # and nothing can be found if no clique passes in any order
            assert r == 0, (verts, ca, L, thr, target, info)
        if r == 1:                      # what is found passes, in the order in which it was found
            K = tuple(int(x) for x in out[:target])
            assert len(set(K)) == target and all(A[x, y] for x, y in itertools.combinations(K, 2)), K
            assert order_val(K) < thr, (K, thr)
            assert seq_bonf_c(cm + [d for x in K for d in vm[x]], L) < thr, (K, thr)
            tally["found"] += 1
        tally["robust" if robust else "only some orders" if possible else "none"] += 1
        tally["filter used"] += int(st[5] > 0)
        n8 += 1
    print(f"self-test 8: {trials} random star graphs (up to 10 vertices, cliques of up to 4): the filtered "
          f"search finds a survivor whenever a clique passes in every order, never when none passes in any "
          f"order, and what it finds passes, at every node on its way ({dict((k, int(v)) for k, v in tally.items())}; 'filter used': runs where "
          f"the Bonferroni filter dropped a candidate below the root)")


# ---------------------------------------------------------------- the search (as in pair_hall.py)
def prepare(t):
    """The candidates of pair_hall.check_t with G_t(S_a) > a, their components, and hi[a] = G_t(S_a) - 1."""
    comps, hi = {}, {}
    ncand = 0
    for a, c in candidates(t):
        ncand += 1
        g1 = ph.single_gap(a, c, t)
        if g1 <= a:
            continue
        iv = bad_interval(a, c, t)
        assert iv is not None and g1 - 1 <= iv[1], (a, c, t, g1, iv)
        comps[a] = c
        hi[a] = g1 - 1
    return ncand, comps, hi, sorted(comps)


def check_t(t, use_bounds=True):
    """The search of pair_hall.check_t in Python, with the pair tests in C."""
    ncand, comps, hi, order = prepare(t)
    gap = {}                            # pair -> exact G_t(S_u u S_v)
    absent = {}                         # pair -> some L0 with G_t(S_u u S_v) <= L0, shown by the bounds
    touched = set()                     # every pair tested (the "pairs" count of pair_hall.py)
    stats = {"bound edge": 0, "bound non-edge": 0, "known non-edge": 0, "merged": 0}

    def edge(u, v, L):
        key = (u, v) if u < v else (v, u)
        touched.add(key)
        g = gap.get(key)
        if g is not None:
            return L < g
        a0 = absent.get(key)
        if a0 is not None and a0 <= L:
            stats["known non-edge"] += 1
            return False
        if use_bounds:
            d = pair_bound_c(u, comps[u], v, comps[v], L, t)
            if d == 1:
                stats["bound edge"] += 1
                return True
            if d == 0:
                stats["bound non-edge"] += 1
                absent[key] = L if a0 is None else min(a0, L)
                return False
        stats["merged"] += 1
        g = gap[key] = pair_gap_c(u, comps[u], v, comps[v], t, min(hi[u], hi[v]) + 1)
        return L < g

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
                pairs=len(touched), fallback=0, best=best, stats=stats)


def check_t_c(t, use_bounds=True, use_lb=0):
    """The same search, run by search.c. use_lb = 1 or 2: lb mode (see search.c), 1 stops at the first
    survivor, 2 counts them all."""
    ncand, comps, hi, order = prepare(t)
    n = len(order)
    aval = np.array(order + [0], dtype=np.int64)
    hiv = np.array([hi[a] for a in order] + [0], dtype=np.int64)
    ps = [ph.positions(a, comps[a]) for a in order]
    ds = [np.array([a // q for q in comps[a]], dtype=np.int64) for a in order]
    assert all(p.dtype == np.int64 and p[0] == 0 for p in ps)
    posoff = np.zeros(n + 1, dtype=np.int64)
    posoff[1:] = np.cumsum([len(p) for p in ps])
    divoff = np.zeros(n + 1, dtype=np.int64)
    divoff[1:] = np.cumsum([len(d) for d in ds])
    pos = np.ascontiguousarray(np.concatenate(ps + [np.zeros(1, dtype=np.int64)]))
    div = np.ascontiguousarray(np.concatenate(ds + [np.zeros(1, dtype=np.int64)]))
    res = np.zeros(20, dtype=np.int64)
    cl = np.zeros(n + 1, dtype=np.int64)
    err = _lib.search(n, aval.ctypes.data, hiv.ctypes.data, posoff.ctypes.data, pos.ctypes.data,
                      divoff.ctypes.data, div.ctypes.data, t, int(use_bounds), int(use_lb), res.ctypes.data,
                      cl.ctypes.data)
    if err:
        raise RuntimeError(f"search failed ({err}) at t={t}")
    w = int(res[3])
    best = (w, int(aval[res[4]]), sorted(int(aval[i]) for i in cl[:w])) if w else (0, None, None)
    stats = {"bound edge": int(res[5]), "bound non-edge": int(res[6]), "known non-edge": int(res[7]),
             "merged": int(res[8])}
    r = dict(ncand=ncand, nbad=n, maxbad=int(res[0]), examined=int(res[1]), pairs=int(res[2]),
             fallback=0, best=best, stats=stats, nodes=int(res[9]))
    if use_lb:
        r["lb"] = dict(centers=int(res[10]), nodes=int(res[11]), filtered=int(res[12]),
                       root_filtered=int(res[13]), leaves=int(res[14]), leaf_excl=int(res[15]),
                       survivors=int(res[16]), stopped=int(res[17]), bfiltered=int(res[18]),
                       maxdepth=int(res[19]))
        if w:   # the survivor, in the order in which it was found: center first
            r["lb"]["order"] = [int(aval[res[4]])] + [int(aval[i]) for i in cl[:w - 1]]
    return r


def recheck_survivor(t, order, comps):
    """Python re-check of a survivor of lb mode (center first): a clique by exact pair gaps, and the
    block bound along its order, the Bonferroni bound, and the largest Bonferroni filter bound along its
    order (each prefix with the next vertex), from the Python versions, all below t."""
    L = order[0]
    ok_clique = all(L < pair_gap_c(x, comps[x], y, comps[y], t) for x, y in itertools.combinations(order, 2))
    seq = [([a // q for q in comps[a]], mn_c(a, comps[a], L)) for a in order]
    blk = block_lb_py(seq, L)[-1]
    sb = seq_bonf_py([d for dv, _ in seq for d in dv], L)
    fil = max((bonf_inc_py([d for dv, _ in seq[:p] for d in dv], seq[p][0], L) for p in range(1, len(seq))),
              default=0)
    return ok_clique, blk, sb, fil


if __name__ == "__main__":
    if sys.argv[1] == "test":
        self_test(int(sys.argv[2]), int(sys.argv[3]))
        sys.exit(0)
    t0, t1 = int(sys.argv[1]), int(sys.argv[2])
    opts = set(sys.argv[3:])
    assert opts <= {"py", "merge", "lb", "lball", "lboff"}, opts
    use_bounds = "merge" not in opts
    if opts & {"lb", "lball", "lboff"}:
        assert "py" not in opts and len(opts & {"lb", "lball", "lboff"}) == 1, "one lb mode, in C only"
        mode = 2 if "lball" in opts else 3 if "lboff" in opts else 1
        for t in range(t0, t1 + 1):
            st = time.time()
            r = check_t_c(t, use_bounds, mode)
            lb, (w, L, cl) = r["lb"], r["best"]
            flag = "excluded" if not w else "NOT excluded (survivor)"
            print(f"t={t:3d}  cands {r['ncand']:6d}  ever-bad {r['nbad']:5d}  max|Bad| {r['maxbad']:4d}  "
                  f"points {r['examined']:5d}  pairs {r['pairs']:7d}  centers searched {lb['centers']:5d}  "
                  f"survivors {lb['survivors']}{' (stopped at the first)' if lb['stopped'] else ''}  "
                  f"-> size-{t} violator {flag}  [{time.time()-st:.1f}s]", flush=True)
            print(f"t={t:3d}  pair tests: " + ", ".join(f"{k} {v}" for k, v in r["stats"].items()),
                  file=sys.stderr, flush=True)
            print(f"t={t:3d}  lb search: {lb['nodes']} nodes (depth up to {lb['maxdepth']}), "
                  f"{lb['filtered']} candidates dropped by the block bound and {lb['bfiltered']} by the "
                  f"Bonferroni filter below the root, {lb['root_filtered']} at the root, {lb['leaves']} "
                  f"cliques of size t reached, {lb['leaf_excl']} of them ruled out by the Bonferroni bound",
                  file=sys.stderr, flush=True)
            assert lb["root_filtered"] == 0, "a bound is wrong: it ruled out a pair the pair test let through"
            if w:
                _, comps, _, _ = prepare(t)
                ok, blk, sb, fil = recheck_survivor(t, lb["order"], comps)
                print(f"   survivor (center first, in the order found): {lb['order']}", flush=True)
                if mode == 3:       # union bounds off: only the clique itself is checked
                    print(f"   re-check in Python: clique by exact pair gaps {ok} (union bounds off; "
                          f"they would give block bound {blk}, Bonferroni bound {sb}, largest filter bound "
                          f"along the order {fil})", flush=True)
                    assert ok
                else:
                    print(f"   re-check in Python: clique by exact pair gaps {ok}, block bound {blk}, "
                          f"Bonferroni bound {sb}, largest filter bound along the order {fil} (all must be "
                          f"< {t})", flush=True)
                    assert ok and blk < t and sb < t and fil < t
                if mode != 2:
                    break
        sys.exit(0)
    run = check_t if "py" in opts else check_t_c
    for t in range(t0, t1 + 1):
        st = time.time()
        r = run(t, use_bounds)
        w, L, cl = r["best"]
        flag = "excluded" if w < t else "NOT excluded"
        print(f"t={t:3d}  cands {r['ncand']:6d}  ever-bad {r['nbad']:5d}  max|Bad| {r['maxbad']:4d}  "
              f"points {r['examined']:5d}  pairs {r['pairs']:7d}  fallback {r['fallback']:4d}  "
              f"max clique {w:3d} (L={L})  -> size-{t} violator {flag}  [{time.time()-st:.1f}s]",
              flush=True)
        print(f"t={t:3d}  pair tests: " + ", ".join(f"{k} {v}" for k, v in r["stats"].items()),
              file=sys.stderr, flush=True)
        if "nodes" in r:
            print(f"t={t:3d}  clique search: {r['nodes']} branch-and-bound nodes", file=sys.stderr,
                  flush=True)
        if w >= t:
            print("   clique:", cl, flush=True)
            break
