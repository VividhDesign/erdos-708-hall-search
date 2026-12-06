"""Independent checker for minb.c (Erdos problem #708).

Given a solver line "V=.. n=.. L=.. A=a1,a2,.. primes=p^e/kK,.. res=r1,.. B=i1,..":
  1. rebuild an actual start m with the Chinese remainder theorem, so that
     I = {m+1, ..., m+L} has exactly the valuations the solver assumed;
  2. check with big integers that prod(A) divides prod(B) for the reported B;
  3. re-solve min |B| exactly with an integer program (scipy milp / HiGHS),
     using only the real integers in I, and compare with V.

Usage:
  python3 verify.py lines FILE        check every solver line in FILE
  python3 verify.py random N SEED     N random instances: run minb eval, then check
"""
import math
import random
import subprocess
import sys
import os

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = os.path.dirname(os.path.abspath(__file__))
MINB = os.path.join(HERE, "minb")


def factor(x):
    f = {}
    q = 2
    while q * q <= x:
        while x % q == 0:
            f[q] = f.get(q, 0) + 1
            x //= q
        q += 1
    if x > 1:
        f[x] = f.get(x, 0) + 1
    return f


def vp(x, p):
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def parse_line(line):
    d = {}
    for tok in line.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            d[k] = v
    A = [int(t) for t in d["A"].split(",")]
    primes = []
    for t in d["primes"].split(","):
        pe, k = t.split("/k")
        p, e = pe.split("^")
        primes.append((int(p), int(e), int(k)))
    res = [int(t) for t in d["res"].split(",")]
    B = [int(t) for t in d["B"].split(",")] if d.get("B") else []
    return int(d["V"]), A, primes, res, B


def build_m(A, primes, res):
    """Smallest m >= 0 matching the solver's residues, with exact top valuations."""
    L = max(A)
    mods, rems = [], []
    for (p, e, k), r in zip(primes, res):
        Kp = 0
        pk = 1
        while pk <= L:
            pk *= p
            Kp += 1
        if k == Kp and k < e:
            # lift r to modulus p^(k+1) so the unique multiple of p^k in I has v_p = k exactly
            M = p ** k
            chosen = None
            for t in range(p):
                rr = r + t * M
                ok = True
                for i in range(1, L + 1):
                    if (rr + i) % M == 0 and (rr + i) % (M * p) == 0:
                        ok = False
                        break
                if ok:
                    chosen = rr
                    break
            assert chosen is not None
            mods.append(M * p)
            rems.append(chosen)
        else:
            mods.append(p ** k)
            rems.append(r % (p ** k))
    m, M = 0, 1
    for mod, r in zip(mods, rems):
        # solve m + M*t = r (mod mod)
        t = ((r - m) * pow(M, -1, mod)) % mod
        m += M * t
        M *= mod
    return m


def ilp_min(A, I):
    need = {}
    for a in A:
        for p, e in factor(a).items():
            need[p] = need.get(p, 0) + e
    ps = sorted(need)
    nb = len(I)
    rows = np.zeros((len(ps), nb))
    for j, p in enumerate(ps):
        for i, b in enumerate(I):
            rows[j, i] = min(vp(b, p), need[p])
    lb = np.array([need[p] for p in ps], dtype=float)
    res = milp(c=np.ones(nb), constraints=LinearConstraint(rows, lb, np.inf),
               integrality=np.ones(nb), bounds=Bounds(0, 1))
    assert res.status == 0, res.message
    return int(round(res.fun))


def check_line(line, quiet=False):
    V, A, primes, res, B = parse_line(line)
    L = max(A)
    m = build_m(A, primes, res)
    I = list(range(m + 1, m + L + 1))
    # 1. residues really match
    for (p, e, k), r in zip(primes, res):
        assert m % (p ** k) == r % (p ** k)
    # 2. reported B divides
    PA = math.prod(A)
    PB = math.prod(m + i for i in B)
    assert len(B) == V and len(set(B)) == V and all(1 <= i <= L for i in B)
    assert PB % PA == 0, "reported B does not work"
    # 3. exact optimum on the real integers
    opt = ilp_min(A, I)
    if not quiet:
        print(f"A={A} m={m} V_solver={V} V_ilp={opt} {'OK' if opt == V else 'MISMATCH'}")
    return opt == V


def random_instances(N, seed):
    rnd = random.Random(seed)
    lines = []
    for _ in range(N):
        n = rnd.randint(2, 6)
        L = rnd.randint(n + 2, 400)
        A = sorted(set(rnd.sample(range(2, L), n - 1)) | {L})
        fs = {}
        for a in A:
            for p, e in factor(a).items():
                fs[p] = fs.get(p, 0) + e
        ps = sorted(fs)
        res = []
        for p in ps:
            Kp, pk = 0, 1
            while pk <= L:
                pk *= p
                Kp += 1
            k = min(fs[p], Kp)
            res.append(rnd.randrange(p ** k))
        lines.append(f"{len(A)} " + " ".join(map(str, A)) + " " + " ".join(map(str, res)))
    out = subprocess.run([MINB, "eval"], input="\n".join(lines) + "\n",
                         capture_output=True, text=True, check=True).stdout.strip().split("\n")
    bad = 0
    for line in out:
        if not check_line(line, quiet=True):
            bad += 1
            print("MISMATCH:", line)
    print(f"random check: {len(out)} instances, {bad} mismatches")
    return bad


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "lines":
        ok = True
        with open(sys.argv[2]) as fh:
            for line in fh:
                if line.startswith("V="):
                    ok &= check_line(line.strip())
        sys.exit(0 if ok else 1)
    elif mode == "random":
        sys.exit(1 if random_instances(int(sys.argv[2]), int(sys.argv[3])) else 0)
