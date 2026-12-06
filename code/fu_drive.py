"""Is a clique T (from pair_hall_fast.py) a genuine Hall violator at L?

N(T) n W = elements of the window W (L consecutive integers) divisible by a/q for some a in T and some
component q of a. T is a genuine violator iff some W has |N(T) n W| <= |T| - 1.

usage: python3 fu_drive.py L ITERS SEED a1 a2 ...      (needs ./fu_ls built from fu_ls.c)
"""
import math, random, subprocess, sys, os

HERE = os.path.dirname(os.path.abspath(__file__))


def factor(n):
    f, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def moduli(T):
    D = set()
    for a in T:
        for p, e in factor(a).items():
            D.add(a // p ** e)
    D = sorted(D)
    keep = []
    for d in D:
        if not any(d % c == 0 for c in keep):
            keep.append(d)
    return keep


def seq_bonferroni(D, L):
    """sum_i max(0, floor(L/d_i) - K1_i), K1_i = sum over the reduced lattices lcm(d_i, d_j), j < i,
    of ceil(L/l). A lower bound for |U n W| for every window W of length L."""
    lb = 0
    for i, d in enumerate(D):
        lat = sorted({d * e // math.gcd(d, e) for e in D[:i]})
        red = []
        for x in lat:
            if not any(x % y == 0 for y in red):
                red.append(x)
        k1 = sum((L - 1) // x + 1 for x in red)
        lb += max(0, L // d - k1)
    return lb


def count_window(D, x, L):
    return sum(1 for y in range(x, x + L) if any(y % d == 0 for d in D))


def main():
    L, iters, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    T = sorted(int(v) for v in sys.argv[4:])
    assert max(T) <= L
    D = moduli(T)
    pe = {}
    for d in D:
        for p, e in factor(d).items():
            pe[p] = max(pe.get(p, 0), e)
    primes = sorted(pe)
    idx = {p: k for k, p in enumerate(primes)}
    print(f"|T| = {len(T)}, L = {L}, minimal moduli |D| = {len(D)}, primes {primes[0]}..{primes[-1]} ({len(primes)})")
    print(f"sum floor(L/d) = {sum(L // d for d in D)}, sequential Bonferroni lower bound = {seq_bonferroni(D, L)}")
    rnd = random.Random(seed)
    mods = [p ** pe[p] for p in primes]
    Mtot = math.prod(mods)
    sample = []
    for _ in range(200):
        x = rnd.randrange(1, Mtot)
        sample.append(count_window(D, x, L))
    print(f"random windows (200): min {min(sample)}, mean {sum(sample) / len(sample):.1f}, max {max(sample)}")
    lines = [f"{L} {len(primes)}"] + [f"{p} {pe[p]}" for p in primes] + [str(len(D))]
    for d in D:
        f = factor(d)
        lines.append(" ".join([str(len(f))] + [f"{idx[p]} {e}" for p, e in sorted(f.items())]))
    lines.append(f"{iters} {seed}")
    out = subprocess.run([os.path.join(HERE, "fu_ls")], input="\n".join(lines) + "\n",
                         capture_output=True, text=True, check=True)
    vals = [int(v) for v in out.stdout.split()]
    best, res = vals[0], vals[1:]
    # x = res[k] mod p_k^e_k, by the Chinese remainder theorem
    x = 0
    for r, m in zip(res, mods):
        Mo = Mtot // m
        x += r * Mo * pow(Mo, -1, m)
    x %= Mtot
    if x == 0:
        x = Mtot
    c = count_window(D, x, L)
    NT = [y for y in range(x, x + L) if any(y % (a // p ** e) == 0 for a in T for p, e in factor(a).items())]
    print(f"local search best = {best}; rechecked with big integers: {c} (direct N(T) count {len(NT)})")
    print("  -> genuine violator" if len(NT) <= len(T) - 1 else "  -> no window found with <= |T| - 1")
    print(f"  window starts at x = {x}")


if __name__ == "__main__":
    main()
