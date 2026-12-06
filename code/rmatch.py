"""Test the "remainder matching" route to g(n) <= 2n.

Framework lemma (proved in THEORY.md): for each a in A pick a coprime split
a = d_a * e_a. If the d_a > 1 can be matched to DISTINCT elements of I with
d_a | b_a, then V(A, I) <= #matched + sum_a omega(e_a).

So V <= 2n follows if every a with omega(a) >= 3 can be matched to a distinct
element of I divisible by a/q, for some prime-power component q of a
(cost 1 + 1), while elements with omega(a) <= 2 just cost omega(a).

This script searches for (A, I) where that matching FAILS.

The interval is modelled by offsets: I = {x + t : t in T}, T an interval of L
integers. "hub" mode takes x divisible by every candidate divisor, so
d | (x+t) iff d | t, and t = 0 is divisible by everything (the worst case for
concentration). "rand" mode uses an actual random start m.
"""
import sys
import random
import math
import networkx as nx
from networkx.algorithms import bipartite


def components(a):
    comps = []
    x = a
    p = 2
    while p * p <= x:
        if x % p == 0:
            q = 1
            while x % p == 0:
                x //= p
                q *= p
            comps.append(q)
        p += 1
    if x > 1:
        comps.append(x)
    return comps


def deficiency(A3, elems, divides):
    """A3: list of a; elems: list of right vertices; divides(d, b) -> bool."""
    G = nx.Graph()
    left = [("a", a) for a in A3]
    G.add_nodes_from(left, bipartite=0)
    G.add_nodes_from((("b", b) for b in elems), bipartite=1)
    for a in A3:
        ds = [a // q for q in components(a)]
        for b in elems:
            if any(divides(d, b) for d in ds):
                G.add_edge(("a", a), ("b", b))
    M = bipartite.hopcroft_karp_matching(G, top_nodes=left)
    matched = sum(1 for v in left if v in M)
    return len(A3) - matched


def hub_test(A, s):
    """I = x + [-s, L-1-s] with x divisible by all candidate divisors."""
    L = max(A)
    A3 = [a for a in A if len(components(a)) >= 3]
    T = list(range(-s, L - s))
    return deficiency(A3, T, lambda d, t: t % d == 0), len(A3)


def rand_test(A, m):
    L = max(A)
    A3 = [a for a in A if len(components(a)) >= 3]
    I = list(range(m + 1, m + L + 1))
    return deficiency(A3, I, lambda d, b: b % d == 0), len(A3)


def families(L):
    om = {a: len(components(a)) for a in range(2, L + 1)}
    fam = {}
    fam["all_w3_upper_half"] = [a for a in range(L // 2 + 1, L + 1) if om[a] >= 3]
    fam["all_w3"] = [a for a in range(2, L + 1) if om[a] >= 3]
    fam["all_w3_upper_third"] = [a for a in range(L // 3 + 1, L + 1) if om[a] >= 3]
    # smooth numbers: all components small
    def smooth(a, y):
        return all(q <= y for q in components(a))
    y = int(round(L ** (1 / 3)))
    fam["w3_smooth_cuberoot"] = [a for a in range(2, L + 1) if om[a] >= 3 and smooth(a, 2 * y)]
    return fam


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "hub":
        for L in map(int, sys.argv[2:]):
            for name, A in families(L).items():
                if not A:
                    continue
                A = sorted(set(A) | {L}) if L not in A else A
                worst = None
                for s in sorted({0, L // 4, L // 2, (3 * L) // 4, L - 1}):
                    d, k = hub_test(A, s)
                    if worst is None or d > worst[0]:
                        worst = (d, s)
                print(f"L={L} {name}: |A3|={k} worst deficiency={worst[0]} at s={worst[1]}", flush=True)
    elif mode == "rand":
        L, trials, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
        rnd = random.Random(seed)
        for name, A in families(L).items():
            worst = 0
            for _ in range(trials):
                m = rnd.randrange(10 ** 12)
                d, k = rand_test(A, m)
                worst = max(worst, d)
            print(f"L={L} {name}: |A3|={k} worst deficiency over {trials} random m = {worst}", flush=True)
