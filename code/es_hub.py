"""Check the Erdos-Suranyi hub count V = (l-1)(l-2) stated in THEORY.md ("Lower bounds").

For primes p_1 < ... < p_l with 2 p_1^2 > p_l^2 and 2 p_1^2 >= L + 2 p_1, where L = p_{l-1} p_l, take
A = {p_i p_j : i < j} and I = {m+1, ..., m+L}, where m is chosen by the Chinese remainder theorem so that
  h   = m + ceil(L/2) is divisible by every p_i exactly once,
  z_i = h + p_i is divisible by p_i^2 but not by p_i^3 (i < l),
  no element of I is divisible by p_l^2.
The script checks the divisibility facts used in the proof directly on the integers of I, then computes
min |B| exactly with an integer program, with and without h allowed in B.

Usage: python3 es_hub.py p1 p2 ... pl
"""
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


def crt(pairs):
    m, M = 0, 1
    for r, q in pairs:
        # solve x = m (mod M), x = r (mod q), with gcd(M, q) = 1
        k = ((r - m) * pow(M, -1, q)) % q
        m, M = m + M * k, M * q
    return m % M, M


def vp(y, p, cap):
    e = 0
    while e < cap and y % p == 0:
        y //= p
        e += 1
    return e


def min_B(rows, need, forbid=()):
    """rows: list of (y, [v_1..v_l]); minimise |B| with sum_y v_i(y) >= need for every i."""
    ys = [y for y, _ in rows]
    V = np.array([v for _, v in rows], dtype=float).T          # l x N
    N = len(ys)
    ub = np.ones(N)
    for j, y in enumerate(ys):
        if y in forbid:
            ub[j] = 0
    res = milp(c=np.ones(N), constraints=[LinearConstraint(V, lb=need, ub=np.inf)],
               integrality=np.ones(N), bounds=Bounds(np.zeros(N), ub))
    assert res.status == 0, res.message
    return int(round(res.fun))


def main(ps):
    ps = sorted(ps)
    l = len(ps)
    L = ps[-2] * ps[-1]
    p1, pl = ps[0], ps[-1]
    assert 2 * p1 * p1 > pl * pl and 2 * p1 * p1 >= L + 2 * p1, "spacing conditions fail"
    hoff = (L + 1) // 2                                    # h = m + hoff
    pairs = [((-hoff - p + p * p) % p ** 3, p ** 3) for p in ps[:-1]]
    for j in range(1, pl):                                 # h = j*pl (mod pl^2), no pl^2-multiple in I
        k0 = (hoff - j * pl) % (pl * pl) or pl * pl          # offset of the pl^2-multiple in 1..pl^2
        if k0 > L:
            pairs.append(((j * pl - hoff) % (pl * pl), pl * pl))
            break
    else:
        raise SystemExit("no residue for p_l")
    m, _ = crt(pairs)
    h = m + hoff
    rows = []
    for y in range(m + 1, m + L + 1):
        v = [vp(y, p, 3) for p in ps]
        if any(v):
            rows.append((y, v))
    # the facts the proof uses
    multi = [y for y, v in rows if sum(1 for e in v if e) >= 2]
    assert multi == [h], "h must be the only element divisible by two of the primes"
    assert all(e == 1 for e in dict(rows)[h]), "h must be divisible by each p_i exactly once"
    for i, p in enumerate(ps):
        sq = [y for y, v in rows if v[i] >= 2]
        assert sq == ([h + p] if i < l - 1 else []), (p, sq)
        assert all(v[i] <= 2 for _, v in rows), (p, "cube")
    rows_c = [(y, [min(e, l - 1) for e in v]) for y, v in rows]
    need = l - 1
    V_all = min_B(rows_c, need)
    V_noh = min_B(rows_c, need, forbid={h})
    n = l * (l - 1) // 2
    formula = (l - 1) * (l - 2) if l >= 4 else 4
    print(f"primes {ps}: n={n} L={L} m={m}")
    print(f"   V = {V_all} (formula {formula}, 2n = {2 * n}); without h: {V_noh} (formula {(l - 1) ** 2})")
    assert V_all == formula and V_noh == (l - 1) ** 2
    return V_all


if __name__ == "__main__":
    main([int(x) for x in sys.argv[1:]])
