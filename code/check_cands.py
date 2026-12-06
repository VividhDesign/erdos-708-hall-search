"""Independent check of greedy_n1.candidates(t).

candidates(t) must list every integer a with at least 3 distinct prime factors and
s(a) = sum over the prime-power components q of a of (q - 1) <= t - 2.
Every component q of such an a has q - 1 <= t - 2, so only primes p <= t - 1 occur.

This script rebuilds that set a different way (a knapsack-style pass over the primes,
keeping every reachable (product, s, omega) state) and compares the two sets exactly.

Usage: python3 check_cands.py T0 T1
"""
import sys

from greedy_n1 import candidates


def primes_upto(x):
    return [p for p in range(2, x + 1) if all(p % d for d in range(2, int(p ** 0.5) + 1))]


def by_knapsack(t):
    cap = t - 2
    states = {(1, 0, 0)}                       # (product, s, omega)
    for p in primes_upto(t - 1):
        new = set(states)
        for a, s, w in states:
            q = p
            while s + q - 1 <= cap:
                new.add((a * q, s + q - 1, w + 1))
                q *= p
        states = new
    return {a for a, s, w in states if w >= 3}


if __name__ == "__main__":
    t0, t1 = int(sys.argv[1]), int(sys.argv[2])
    for t in range(t0, t1 + 1):
        mine = [a for a, _ in candidates(t)]
        assert len(mine) == len(set(mine)), f"t={t}: candidates() lists a value twice"
        other = by_knapsack(t)
        assert set(mine) == other, (t, sorted(set(mine) ^ other)[:10])
    print(f"candidates(t) == independent knapsack enumeration for t = {t0}..{t1}")
