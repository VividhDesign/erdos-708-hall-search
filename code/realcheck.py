"""Real-data check of the union bounds of lb mode, on subsets of the largest pair cliques.

For the pair clique K (center L = max K) that stopped pair mode at t, random orders (center first),
random prefixes C and a further vertex v of K:
  - the filter bound (C, v), the block bound along (C, v) and the Bonferroni bound of C u {v}:
    C == Python, and filter <= Bonferroni;
  - each of them <= the number of elements of U = U_{C u v} in an actual window of L consecutive
    integers, found by local search (fu_ls) and recounted with big integers (fu_drive.count_window).
A bound above an actual count would be a wrong bound.

usage (from code/): python3 realcheck.py RESULTS_FILE SAMPLES ITERS SEED t1 t2 ...
  RESULTS_FILE is ../results/pair_hall_fast.txt (it holds the pair cliques); fu_ls must be built
  first: clang -O2 -o fu_ls fu_ls.c
  the run in ../results/realcheck.txt: python3 realcheck.py ../results/pair_hall_fast.txt 100 20000 2 95 98 101 104 107 110
"""
import math, os, random, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fu_drive as fd                     # noqa: E402
import pair_hall_fast as phf              # noqa: E402

res_file, samples, iters, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
ts = [int(x) for x in sys.argv[5:]]

cliques = {}
cur = None
for line in open(res_file):
    m = re.match(r"t=\s*(\d+)\s.*max clique\s+(\d+) \(L=(\d+)\)", line)
    if m:
        cur = (int(m.group(1)), int(m.group(3)))
    elif line.strip().startswith("clique:") and cur:
        cliques[cur[0]] = (cur[1], [int(v) for v in re.findall(r"\d+", line)])


def comps(a):
    return [p ** e for p, e in fd.factor(a).items()]


def ls_count(T, L, it, sd):
    """the count of U_T in the best window found by fu_ls, recounted with big integers"""
    D = fd.moduli(T)
    pe = {}
    for d in D:
        for p, e in fd.factor(d).items():
            pe[p] = max(pe.get(p, 0), e)
    primes = sorted(pe)
    idx = {p: k for k, p in enumerate(primes)}
    lines = [f"{L} {len(primes)}"] + [f"{p} {pe[p]}" for p in primes] + [str(len(D))]
    for d in D:
        f = fd.factor(d)
        lines.append(" ".join([str(len(f))] + [f"{idx[p]} {e}" for p, e in sorted(f.items())]))
    lines.append(f"{it} {sd}")
    out = subprocess.run([os.path.join(HERE, "fu_ls")], input="\n".join(lines) + "\n",
                         capture_output=True, text=True, check=True)
    vals = [int(v) for v in out.stdout.split()]
    mods = [p ** pe[p] for p in primes]
    Mtot = math.prod(mods)
    x = 0
    for r, m in zip(vals[1:], mods):
        Mo = Mtot // m
        x += r * Mo * pow(Mo, -1, m)
    x %= Mtot
    x = x or Mtot
    c = fd.count_window(D, x, L)
    assert c == vals[0], (T, L, c, vals[0])
    return c


rnd = random.Random(seed)
worst = None
n = 0
close = 0
for t in ts:
    L, K = cliques[t]
    assert max(K) == L and len(K) >= t, (t, L, len(K))
    others = [a for a in K if a != L]
    for _ in range(samples):
        k = rnd.randint(1, 12)
        order = [L] + rnd.sample(others, k)
        C, v = order[:-1], order[-1]
        seq = [([a // q for q in comps(a)], phf.mn_c(a, comps(a), L)) for a in order]
        pm = phf._reduce([d for dv, _ in seq[:-1] for d in dv])
        X = seq[-1][0]
        fil = phf.bonf_inc_c(pm, X, L)
        assert fil == phf.bonf_inc_py(pm, X, L), (t, order)
        blk = phf.block_lb_c(seq, L)
        assert blk == phf.block_lb_py(seq, L), (t, order)
        D = phf._reduce(pm + X)
        sb = phf.seq_bonf_c(D, L)
        assert sb == phf.seq_bonf_py(D, L), (t, order)
        assert fil <= sb, (t, order, fil, sb)
        c = ls_count(order, L, iters, rnd.randrange(1, 10 ** 9))
        top = max(fil, blk[-1], sb)
        assert top <= c, ("WRONG BOUND", t, order, fil, blk[-1], sb, c)
        n += 1
        close += top >= t
        if worst is None or c - top < worst[0]:
            worst = (c - top, t, len(order), fil, blk[-1], sb, c)
print(f"real-data check: {n} (C, v) from the pair cliques at t = {ts}: filter == Python, block == Python, "
      f"Bonferroni == Python, filter <= Bonferroni, and every bound <= the count in a window found by local "
      f"search ({close} of them with a bound >= t); smallest margin count - bound: {worst[0]} "
      f"(t={worst[1]}, |C u v|={worst[2]}, filter {worst[3]}, block {worst[4]}, Bonferroni {worst[5]}, "
      f"window count {worst[6]})")
