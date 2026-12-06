"""Lower-bound search for small n (Erdos #708).

Every V reported here is an exact value of V(A, I) for one concrete (A, I): the solver `minb eval`
computes min |B| for the given residues, and `verify.py lines FILE` re-checks each line with a real
integer start m (CRT) and an independent integer program. So each line is a proof that g(n) >= V.

Two kinds of search:
  graph: A = {p_i p_j : ij an edge of a graph}. Start from one "hub" per connected component of the
         graph (an element of I divisible by every prime of that component), then coordinate ascent
         over the residue of each prime (all residues tried, or a random sample of 60000 if there
         are more).
  rand : random A with max A <= Lmax, coordinate ascent from random residues.

Usage:
  python3 small_n.py graph n NAME OUTFILE  one graph from GRAPHS on several prime sets
  python3 small_n.py rand n Lmax trials seed OUTFILE
"""
import os
import random
import subprocess
import sys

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


def setup(A):
    L = max(A)
    need = {}
    for a in A:
        for p, e in factor(a).items():
            need[p] = need.get(p, 0) + e
    ps = sorted(need)
    mods = []
    for p in ps:
        Kp, pk = 0, 1
        while pk <= L:
            pk *= p
            Kp += 1
        mods.append(p ** min(need[p], Kp))
    return L, ps, mods


def eval_many(A, res_list):
    head = f"{len(A)} " + " ".join(map(str, A)) + " "
    lines = [head + " ".join(map(str, r)) for r in res_list]
    out = subprocess.run([MINB, "eval"], input="\n".join(lines) + "\n",
                         capture_output=True, text=True, check=True).stdout.split("\n")
    out = [l for l in out if l.startswith("V=")]
    assert len(out) == len(res_list)
    return [(int(l.split()[0][2:]), l) for l in out]


def climb_from(A, start, rnd, passes=6, cap=60000):
    L, ps, mods = setup(A)
    cur = list(start)
    bestV, bestline = eval_many(A, [cur])[0]
    for _ in range(passes):
        improved = False
        order = list(range(len(ps)))
        rnd.shuffle(order)
        for j in order:
            M = mods[j]
            cands = range(M) if M <= cap else rnd.sample(range(M), cap)
            trials = []
            for r in cands:
                x = list(cur)
                x[j] = r
                trials.append(x)
            res = eval_many(A, trials)
            V = max(v for v, _ in res)
            if V > bestV:
                tops = [i for i, (v, _) in enumerate(res) if v == V]
                i = rnd.choice(tops)
                cur = trials[i]
                bestV, bestline = res[i]
                improved = True
        if not improved:
            break
    return bestV, bestline


def hub_start(A, h, rnd):
    L, ps, mods = setup(A)
    start = []
    for p, M in zip(ps, mods):
        u = rnd.randrange(M // p)
        start.append(((-h) % p + p * u) % M)
    return start


GRAPHS = {
    4: {"C4": [(0, 1), (1, 2), (2, 3), (3, 0)], "paw": [(0, 1), (1, 2), (2, 0), (2, 3)],
        "K3+K2": [(0, 1), (1, 2), (2, 0), (3, 4)]},
    5: {"K4-e": [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)],
        "C5": [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)],
        "K3+P3": [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5)]},
    6: {"K4": [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)],
        "2K3": [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3)],
        "C6": [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)],
        "K23": [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)]},
}
# prime sets; the last three satisfy 2*p_min^2 > p_max^2 (Erdos-Suranyi spacing)
PRIMESETS = [(5, 7, 11, 13, 17, 19), (11, 13, 17, 19, 23, 29), (17, 19, 23, 29, 31, 37),
             (29, 31, 37, 41), (37, 41, 43, 47), (53, 59, 61, 67, 71, 73)]


def components_of(E):
    adj = {}
    for i, j in E:
        adj.setdefault(i, set()).add(j)
        adj.setdefault(j, set()).add(i)
    seen, comps = set(), []
    for v in sorted(adj):
        if v in seen:
            continue
        st, comp = [v], []
        seen.add(v)
        while st:
            x = st.pop()
            comp.append(x)
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    st.append(y)
        comps.append(sorted(comp))
    return comps


def multi_hub_start(A, P, E, hs, rnd):
    """one hub per connected component: position hs[c] is divisible by every prime of component c."""
    L, ps, mods = setup(A)
    pos = {}
    for c, comp in enumerate(components_of(E)):
        for v in comp:
            pos[P[v]] = hs[c % len(hs)]
    start = []
    for p, M in zip(ps, mods):
        u = rnd.randrange(M // p)
        start.append(((-pos[p]) % p + p * u) % M)
    return start


def run_graph(n, gname, outfile, seed=1, passes=3):
    rnd = random.Random(seed)
    E = GRAPHS[n][gname]
    nv = 1 + max(max(e) for e in E)
    best = (0, None)
    for PS in PRIMESETS:
        if len(PS) < nv:
            continue
        for P in {PS[:nv], PS[-nv:]}:
            A = sorted({P[i] * P[j] for i, j in E})
            if len(A) != n:
                continue
            L = max(A)
            for hs in ([L // 2, L // 4, (3 * L) // 4], [L // 3, (2 * L) // 3, L // 2]):
                V, line = climb_from(A, multi_hub_start(A, P, E, hs, rnd), rnd, passes=passes)
                if V > best[0]:
                    best = (V, line)
    print(f"n={n} graph={gname}: best V={best[0]}", flush=True)
    with open(outfile, "a") as fh:
        fh.write(best[1] + "\n")


def run_rand(n, Lmax, trials, seed, outfile):
    rnd = random.Random(seed)
    best = (0, None)
    with open(outfile, "a") as fh:
        for it in range(trials):
            L = rnd.randint(n + 2, Lmax)
            A = sorted(set(rnd.sample(range(2, L), n - 1)) | {L})
            _, ps, mods = setup(A)
            start = [rnd.randrange(M) for M in mods]
            V, line = climb_from(A, start, rnd, passes=4, cap=3000)
            if V > best[0]:
                best = (V, line)
                print(f"n={n} trial {it}: V={V}  {line}", flush=True)
                fh.write(line + "\n")
                fh.flush()
    print(f"n={n} Lmax={Lmax}: best V={best[0]} over {trials} random A")


if __name__ == "__main__":
    if sys.argv[1] == "graph":
        run_graph(int(sys.argv[2]), sys.argv[3], sys.argv[4])
    elif sys.argv[1] == "rand":
        run_rand(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6])
