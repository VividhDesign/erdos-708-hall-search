"""Smallest i for which the greedy matching argument of Theorem A can fail.

For a with omega(a) >= 3 let qmax(a) be its largest prime-power component and
d(a) = a / qmax(a). Any L consecutive integers contain at least floor(L/d(a))
multiples of d(a). Greedy (fewest options first) gives distinct multiples for
all a in A3 unless, for some i, at least i members of A3 have floor(L/d(a)) <= i-1,
i.e. a <= L < i*d(a). Such a have qmax(a) < i, so they are "ultrasmooth":
every prime-power component is < i. This script finds, for each i, the largest
number of ultrasmooth a that are simultaneously bad at one L.
"""
import sys
from itertools import product

def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]

def ultrasmooth(Y):
    """all a with omega(a) >= 3 whose prime-power components are all <= Y; returns (a, qmax)."""
    ps = primes_upto(Y)
    choices = []
    for p in ps:
        c = [1]
        q = p
        while q <= Y:
            c.append(q); q *= p
        choices.append(c)
    out = []
    def rec(i, a, w, qm):
        if i == len(choices):
            if w >= 3: out.append((a, qm))
            return
        for q in choices[i]:
            rec(i + 1, a * q, w + (q > 1), max(qm, q))
    rec(0, 1, 0, 1)
    return out

def max_overlap(i, cands):
    ev = []
    for a, qm in cands:
        if qm >= i: continue
        d = a // qm
        lo, hi = a, i * d - 1          # bad for L in [lo, hi]
        if lo <= hi:
            ev.append((lo, 1)); ev.append((hi + 1, -1))
    ev.sort()
    best = cur = 0; bestL = None
    for x, t in ev:
        cur += t
        if cur > best: best, bestL = cur, x
    return best, bestL

if __name__ == "__main__":
    top = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    for i in range(6, top + 1):
        cands = ultrasmooth(i - 1)
        best, L = max_overlap(i, cands)
        flag = "  <-- greedy can fail" if best >= i else ""
        print(f"i={i:3d}  ultrasmooth(<i) count={len(cands):6d}  max bad at one L={best:4d} (L={L}){flag}", flush=True)
        if best >= i and len(sys.argv) <= 2:
            break
