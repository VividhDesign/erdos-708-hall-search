"""Find N0 such that |A3| <= N0 forces the matching of Theorem B (hence V <= 2n).

Setting. a has omega(a) >= 3 and prime-power components q_1..q_k. I is any run of L >= a
consecutive integers. M(d) = multiples of d in I. O(a) = union over components q of M(a/q)
(the elements of I that can serve a at cost 2).

Exact size. Any two distinct M(a/q), M(a/q') meet exactly in M(a), so
    |O(a)| = |M(a)| + sum_q (|M(a/q)| - |M(a)|).
The multiples of a/q in I are (a/q)*j for N_q consecutive j, and a | (a/q)*j iff q | j,
so |M(a/q)| - |M(a)| >= N_q - ceil(N_q/q), with N_q >= f_q := floor(L*q/a).
Lower bounds, valid for EVERY such I:
    b1(L) = floor(L*qmax/a)                                  (one set alone)
    b3(L) = floor(L/a) + sum_q (f_q - ceil(f_q/q))           (the union)
Both are non-decreasing in L (x - ceil(x/q) is non-decreasing in the integer x).

Hall. If T (a subset of A3, |T| = t) has fewer than t neighbours, every a in T has
|O(a)| <= t-1, so T lies in Bad_t(L) = {a <= L : max(b1, b3)(L) <= t-1}.
So if |Bad_t(L)| < t for every L, no Hall violator of size t exists.
At L = a, b3 = 1 + sum_q (q-1); so only a with sum_q (q-1) <= t-2 can be in Bad_t(L).
Each such a is bad on an interval L in [a, H_t(a)] (monotonicity), found by bisection.
"""
import sys
import random


def primes_upto(n):
    if n < 2:
        return []
    s = bytearray([1]) * (n + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


def candidates(t):
    """all a with >= 3 components and sum (q-1) <= t-2."""
    budget = t - 2
    ps = primes_upto(budget + 1)
    out = []

    def rec(i, a, comps, rem):
        if len(comps) >= 3:
            out.append((a, tuple(comps)))
        for j in range(i, len(ps)):
            p = ps[j]
            if p - 1 > rem:
                break
            q = p
            while q - 1 <= rem:
                comps.append(q)
                rec(j + 1, a * q, comps, rem - (q - 1))
                comps.pop()
                q *= p

    rec(0, 1, [], budget)
    return out


def b1(L, a, comps):
    return L * max(comps) // a


def b3(L, a, comps):
    s = L // a
    for q in comps:
        f = L * q // a
        s += f - (-(-f // q))
    return s


def b2(L, a, comps):  # not monotone; used only in the self-test
    k = len(comps)
    return sum(L * q // a for q in comps) - (k - 1) * (-(-L // a))


def bad_interval(a, comps, t):
    lo = a
    hi = (t * a - 1) // max(comps)          # b1 <= t-1
    if hi < lo or b3(lo, a, comps) > t - 1:
        return None
    # largest L in [lo, hi] with b3(L) <= t-1
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if b3(mid, a, comps) <= t - 1:
            lo = mid
        else:
            hi = mid - 1
    return (a, lo)


def max_overlap(t):
    ev = []
    cands = candidates(t)
    for a, comps in cands:
        iv = bad_interval(a, comps, t)
        if iv:
            ev.append((iv[0], 1, a))
            ev.append((iv[1] + 1, -1, a))
    ev.sort(key=lambda e: (e[0], e[1]))
    best = cur = 0
    bestL = None
    for x, s, a in ev:
        cur += s
        if cur > best:
            best, bestL = cur, x
    return best, bestL, len(cands)


def self_test(trials, seed):
    """brute force: |O(a)| on real intervals is >= b1, b2, b3."""
    rnd = random.Random(seed)
    cands = [c for c in candidates(40) if c[0] <= 3000]
    worst = 0
    for _ in range(trials):
        a, comps = rnd.choice(cands)
        L = rnd.randint(a, 6 * a)
        m = rnd.randrange(10 ** 9)
        ds = [a // q for q in comps]
        O = sum(1 for y in range(m + 1, m + L + 1) if any(y % d == 0 for d in ds))
        lb = max(b1(L, a, comps), b2(L, a, comps), b3(L, a, comps))
        assert O >= lb, (a, comps, L, m, O, b1(L, a, comps), b2(L, a, comps), b3(L, a, comps))
        worst = max(worst, lb - O)
    print(f"self-test: {trials} random (a, L, I): every lower bound held (max lb - |O| = {worst})")


if __name__ == "__main__":
    if sys.argv[1] == "test":
        self_test(int(sys.argv[2]), int(sys.argv[3]))
    else:
        t0, t1 = int(sys.argv[1]), int(sys.argv[2])
        for t in range(t0, t1 + 1):
            best, L, nc = max_overlap(t)
            flag = "  <-- size-t Hall violator not excluded" if best >= t else ""
            print(f"t={t:4d} candidates={nc:8d} max|Bad_t(L)|={best:5d} (at L={L}){flag}", flush=True)
            if best >= t and "--all" not in sys.argv:
                break
