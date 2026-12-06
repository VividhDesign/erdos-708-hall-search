# Erdős #708: what is proved here (2026-11-22)

**Status: partial results only.** The question (is g(n) ≤ (2+o(1))n, or even g(n) ≤ 2n, for every n?)
is still open. Every statement below has a complete proof. Theorem 5 also relies on a computer search
(`code/pair_hall.py`, and `code/pair_hall_fast.py` with its C part `code/pairgap.c` and `code/search.c`).
No one else has checked any of this yet.

| Result | How it is established |
|---|---|
| Lemma 2: V ≤ \|P\| + Σ ω(unmatched parts), for any matching of parts | proof |
| Theorem 4: if L ≥ 8n³, then V ≤ 2n (not new: proved earlier by H. Chen, see Related work) | proof |
| Theorem 5: if at most T₀ = 140 elements of A have three or more distinct prime factors, then V ≤ 2n. So **g(n) ≤ 2n for every n ≤ 140** | proof + exhaustive computation |
| g(4) ≥ 5, g(5) ≥ 6, g(6) ≥ 7 (superseded: g(4) = 5 and g(5) = 6 by Tripodo, g(6) ≥ 8 by White) | explicit examples, checked two independent ways |
| For ℓ ≥ 4 primes, the Erdős–Surányi construction, with the interval I chosen below, gives exactly V = 2n − 2ℓ + 2 | proof, plus a solver check for ℓ = 3 to 7 |

## Notation
- A is a set of n distinct integers ≥ 2, L = max A, and I is a run of L consecutive positive integers.
  (If I contains 0, one element suffices. A negative I is the mirror image of a positive one.)
- V(A, I) = min |B| over B ⊆ I with ∏A | ∏B, and g(n) = max V.
- A *component* of a is a prime power p^e that exactly divides a. ω(a) is the number of components.
  A₃ = {a ∈ A : ω(a) ≥ 3}, and s(a) = Σ_q (q − 1) over the components q of a.
- M(d) is the set of multiples of d in I. Always |M(d)| ≥ ⌊L/d⌋.
- O(a) = ⋃_q M(a/q), over the components q of a: the elements of I divisible by all components of a but one.

## Lemma 1 (short intervals). V ≤ L, so V ≤ 2n whenever L ≤ 2n.
∏A divides L!, because A consists of distinct integers in [2, L]. And L! divides the product of any L
consecutive integers. So B = I works.

## Lemma 2 (part matching)
For each a ∈ A, choose a factorisation of a into pairwise coprime *parts*, each a product of components of a.
Let P be a set of these parts, and φ : P → I an injective map with u | φ(u) (the *matched* parts). Then

    V(A, I) ≤ |P| + Σ_{unmatched parts u} ω(u).

Parts are pairs (a, u). Two different elements of A may have parts with the same value, and φ must still
send them to different elements of I.

*Proof.* Let F = φ(P), and fix a prime p.
- For every a with p | a, exactly one part of a contains p^{v_p(a)}. Let E_p be the set of a for which that
  part is unmatched.
- For k ≥ 1, let S_k = M(p^k) and N_k = #{a ∈ A : p^k | a}. Then N_k ≤ ⌊L/p^k⌋ ≤ |S_k|.
- A set B ⊆ I is enough for p if |B ∩ S_k| ≥ N_k for all k, because then
  Σ_{b∈B} v_p(b) = Σ_k |B ∩ S_k| ≥ Σ_k N_k = v_p(∏A).
- Matched a go to distinct elements divisible by p^{v_p(a)}. So |F ∩ S_k| ≥ N_k − N_k^E, where
  N_k^E = #{a ∈ E_p : p^k | a}.
- Let δ_k = max(0, N_k − |F ∩ S_k|). Then δ_k ≤ N_k^E, and δ_k ≤ |S_k \ F|.
- Build X_p ⊆ I \ F from the top level down. At level k, add elements of S_k \ F until X_p has
  max_{k'≥k} δ_{k'} elements in S_k. This is possible because S_{k+1} ⊆ S_k and |S_k \ F| ≥ δ_k.
- Then F ∪ X_p is enough for p, and |X_p| = max_k δ_k ≤ N_1^E = |E_p|.

Now take B = F ∪ ⋃_p X_p. It works for every prime, and
|B| ≤ |P| + Σ_p |E_p| = |P| + Σ_{unmatched u} ω(u). ∎

With P = ∅ the lemma gives V ≤ Σ_a ω(a). So V ≤ 2n when no a has three distinct prime factors.

## Corollary 3 (matching criterion)
Suppose the sets O(a), a ∈ A₃, have a system of distinct representatives: each a ∈ A₃ gets its own
y_a ∈ I, divisible by a/q for some component q of a.
Then V ≤ 2|A₃| + Σ_{a∉A₃} ω(a) ≤ 2n. (For a ∈ A₃, match the part a/q and leave q unmatched: cost 1 + 1.)

By Hall's theorem, the representatives exist unless some T ⊆ A₃ has |N(T)| < |T|, where
N(T) = ⋃_{a∈T} O(a). Call such a T a *violator* of size |T|.

## Theorem 4 (long intervals). If L ≥ 8n³, then V ≤ 2n.
*Credit.* H. Chen proved the same statement earlier (Zenodo 10.5281/zenodo.22267395, formalised in Lean). The
proof below was found independently. Z. Wang claims the stronger threshold L ≥ 16n².

*Proof.* Leave every a ∉ A₃ unmatched; its cost is ω(a) ≤ 2. For a ∈ A₃, use at most two matched parts at
cost ≤ 2, each with at least 2n multiples in I:
- **Large component.** If a has a component q ≥ 2n, match a/q and leave q.
  This works because |M(a/q)| ≥ ⌊Lq/a⌋ ≥ q ≥ 2n.
- **All components < 2n.** Order the components and let π be the shortest initial product with π ≥ 2n.
  Then π < 2n·2n = 4n².
  - If no such π exists, then a < 2n, and we match a itself.
  - If π = a, we also match a itself. In both cases |M(a)| ≥ ⌊L/(4n²)⌋ ≥ 2n.
  - Otherwise, match u = π and w = a/π. Here |M(u)| ≥ ⌊L/(4n²)⌋ ≥ 2n and |M(w)| ≥ ⌊Lπ/a⌋ ≥ π ≥ 2n.

At most 2n parts are matched, and each has ≥ 2n candidates, so a greedy choice gives distinct elements.
Lemma 2 then gives V ≤ 2n. ∎

So a counterexample to g(n) ≤ 2n needs 2n < L < 8n³ (or 2n < L < 16n², if Wang's claim holds). For each
n, g(n) is a finite computation.

## Theorem 5. If |A₃| ≤ T₀ = 140, then V(A, I) ≤ 2n. In particular, g(n) ≤ 2n for every n ≤ 140.
By Corollary 3 it is enough to show that no violator of size t ≤ 140 exists.

**Lemma 5.1 (one period of O(a)).** Let S_a be the set of all integers divisible by a/q for some
component q of a, so O(a) = S_a ∩ I. S_a has period a. In one period [0, a) it has exactly 1 + s(a)
elements.
*Proof.* For distinct components q, q' of a, lcm(a/q, a/q') = a. So in [0, a) the q multiples of a/q
and the q' multiples of a/q' share only 0. Counting gives 1 + Σ_q (q − 1). ∎

**Lemma 5.2 (gap form).** Let S be a periodic set of integers, listed as … < u_{−1} < u_0 < u_1 < …, and put
G_t(S) = max_i (u_{i+t} − u_i). Then some run of L consecutive integers holds at most t − 1 elements of S
if and only if L < G_t(S).
*Proof.* If L < G_t, take i where the maximum is attained. The run u_i + 1, …, u_i + L stops before
u_{i+t}, so it holds at most t − 1 elements. If L ≥ G_t, take any run m + 1, …, m + L and let u_i be the
last element ≤ m. Then u_{i+1}, …, u_{i+t} all lie in the run, because u_{i+t} ≤ u_i + G_t ≤ m + L. ∎

**Lemma 5.3 (lower bounds for unions).** Let W be a run of L consecutive integers, and let
c(x) = ⌊(L − 1)/x⌋ + 1. This is the largest number of multiples of x such a run can hold; it always holds
at least ⌊L/x⌋.
- (a) Let e_1, …, e_m be positive integers and U = e_1Z ∪ … ∪ e_mZ. For each i, let R_i be a finite set
  of positive integers such that every multiple of e_i that is also a multiple of an earlier e_j (j < i)
  is a multiple of some l ∈ R_i. Then

      |U ∩ W| ≥ Σ_i max(0, ⌊L/e_i⌋ − Σ_{l∈R_i} c(l)).

- (b) Let S_1, …, S_k be sets of integers with union U. Let mn_i ≤ |S_i ∩ W| and
  ov_i ≥ |S_i ∩ (S_1 ∪ … ∪ S_{i−1}) ∩ W|. Then |U ∩ W| ≥ Σ_i max(0, mn_i − ov_i).

*Proof.* In both cases U ∩ W is the disjoint union of the sets (S_i ∩ W) \ (S_1 ∪ … ∪ S_{i−1}), with
S_i = e_iZ in (a). The i-th term is a lower bound for the size of the i-th set. In (a), W holds at least
⌊L/e_i⌋ multiples of e_i, and at most Σ_{l∈R_i} c(l) of them are multiples of an earlier e_j. ∎

Any term may be replaced by a smaller number, 0 included. R_i = {lcm(e_i, e_j) : j < i} always works.
An element of the list e, or of a set R_i, that is a multiple of another element of the same list or set
may be left out. The program uses three forms of the lemma, described in full in `code/search.c` (comment
"union lower bounds"). For a set C of candidates, U_C = ⋃_{x∈C} S_x is the union of the lattices dZ,
d = x/q, for x ∈ C and q a component of x.
- *Sequential Bonferroni bound*: (a) with e = these moduli d in increasing order, multiples left out, and
  R_i = {lcm(e_i, e_j) : j < i}, multiples left out.
- *Block bound*: (b) for an ordering c_1, …, c_k of C, with S_i = S_{c_i} and mn_i the exact minimum of
  |S_{c_i} ∩ W| over all runs W (computed from one period). S_{c_i} ∩ (S_{c_1} ∪ … ∪ S_{c_{i−1}}) is the
  union of the lattices lcm(d, e)Z, where d is a modulus of c_i and e one of an earlier c_j. Leave out the
  multiples, and give each remaining lattice to the d it came from, so it lies in dZ. Then
  ov_i = Σ_d min(c(d), Σ c(l)), with the inner sum over the lattices given to d.
- *Bonferroni filter*: (a) for the moduli of C together with those of one more candidate v. The covers R_i
  are built once at each node of the search and then extended for each v, and some terms are lowered:
  to 0, or to their value before v was added. It is never larger than the sequential bound for C ∪ {v}
  (self-test 7 checks this), but it is much cheaper to compute.

**The proof.** Suppose T ⊆ A₃ is a violator of size t, so |N(T)| ≤ t − 1.
1. *Each element is on a finite list.* For a ∈ T, a ≤ L, so I contains a full period of S_a and
   |O(a)| ≥ 1 + s(a) by Lemma 5.1. Since O(a) ⊆ N(T), s(a) ≤ t − 2. So every component is < t, and a lies
   in the finite list cand(t) of integers with ω ≥ 3 and s ≤ t − 2. (|cand(35)| = 273, |cand(66)| = 3207,
   |cand(95)| = 16957, |cand(130)| = 81195, |cand(140)| = 121868.)
2. *Single conditions.* |O(a)| ≤ t − 1, so a ≤ L < G_t(S_a) by Lemma 5.2.
3. *Pair conditions.* For a ≠ b in T, |O(a) ∪ O(b)| ≤ t − 1. S_a ∪ S_b is periodic (period lcm(a, b)),
   so L < G_t(S_a ∪ S_b).
4. *One value of L is enough.* Let a* = max T. Every condition above has the form a ≤ L < G with
   a ≤ a* ≤ L, so it still holds with L replaced by a*. So T is a clique of size t, containing a*, in the
   graph Γ_t(a*) with vertex set {b ∈ cand(t) : b ≤ a* < G_t(S_b)} and an edge bc whenever
   a* < G_t(S_b ∪ S_c).
5. *Union conditions.* For C ⊆ T, U_C ∩ I ⊆ N(T). Take any run W of a* consecutive integers inside I
   (possible, as a* ≤ L). Then |U_C ∩ W| ≤ t − 1. So no bound of Lemma 5.3 for U_C, taken with
   L = a*, can be ≥ t. The same holds for every C' ⊇ C inside T, so a bound ≥ t for C rules out every
   violator of size t with largest element a* that contains C.
6. *Computation.* For every t ≤ 140 and every a ∈ cand(t), the program looks for a clique of size t
   containing a in Γ_t(a). All gaps are computed exactly from one period, with no approximation.
   - For t ≤ 94, the largest clique of Γ_t(a) that contains a has fewer than t vertices (tables below).
     Pairs alone settle these t.
   - From t = 95 on, there are cliques of size t; the first is at a = 1311. For t = 95 to 140 the
     program searches each Γ_t(a) with enough vertices by branch and bound. At a node with clique C
     (a first), a candidate v is dropped from the whole subtree once the block bound for (C, v), or the
     Bonferroni filter bound for C ∪ {v}, is ≥ t. A clique of size t that is reached would also be
     tested with the sequential Bonferroni bound.
   - A violator is never cut off. By step 5, no vertex of a violator T is dropped while the clique so
     far is part of T. The colouring bound never prunes it either: the rest of T is a clique, so its
     vertices get different colours. So the search would reach T (or some other clique of size t that
     passes every bound), and report it.
   - For every t from 95 to 140 and every a, the search reached no clique of size t at all (table
     below).

   So no violator of size ≤ 140 exists. (For t ≤ 8, cand(t) is empty, since s(a) ≥ 1 + 2 + 4 = 7
   when ω(a) ≥ 3.) ∎

**Checks on the computation.**
- The gap form agrees with a brute-force window minimum on 300 random (pair, t, L)
  (`python3 code/pair_hall.py test 300 1`).
- For every candidate, the exact single gap is checked against the independent lower bound b(L) from
  `code/greedy_n1.py` (an `assert` inside the run).
- `candidates(t)` equals a second, independently written enumeration for every t ≤ 140
  (`python3 code/check_cands.py 2 140`, output `results/check_cands_2_140.txt`).
- Every pair gap was computed exactly (the "fallback" count is 0 for every t).
- The C version prints exactly the same summary line as the Python program for every t = 2..66, in every
  field except the time (`code/compare_fast.py`, output `results/fast_vs_python.txt`).
- `python3 code/pair_hall_fast.py test 300 1` (output `results/selftest_fast.txt`) runs eight self-tests:
  - C pair gaps against brute force and against the numpy version (tests 1, 2);
  - window counts against brute force (3), and the pair bounds against the exact gap (4);
  - the C clique search against networkx (5), and the whole C search against the Python search for
    t = 2..40 (6);
  - the block and sequential Bonferroni bounds against Python versions and against brute-force window
    minima, on 881 prefixes of random candidate lists (322 of them tight), and the filter bound against
    its Python version and against the sequential bound (7);
  - the lb search on 300 random star graphs (8). It finds a clique whenever one passes the bounds in
    every order, and never when none passes in any order.
- At every center the program asserts that no candidate is dropped at the root. There C = {a}, and the
  pair test has already found a window with at most t − 1 elements of S_a ∪ S_v. So a bound ≥ t at the
  root would be a wrong bound. The assertion held at every center for every t.
- *Control run.* With the union bounds switched off (`python3 code/pair_hall_fast.py 95 95 lboff`,
  output `results/lboff_t95.txt`), the same search stops at center 1311 with a clique of size 95, as the
  pair mode does, and Python confirms by exact pair gaps that it is a clique. So the search does reach
  cliques of size t when nothing rules them out. For this clique the block bound is 132 and the
  sequential Bonferroni bound 217, both ≥ 95. The largest filter bound along its order is 220, more
  than 217. That is no contradiction. Each filter value is for a prefix of the clique plus one vertex,
  and the sequential bound of a smaller set can be the larger one, since adding sets can lower it.
- *Real-data check* (`code/realcheck.py`, output `results/realcheck.txt`). It took 600 random (C, v) from
  the largest pair cliques at t = 95, 98, 101, 104, 107, 110. For each one:
  - the three bounds agree with their Python versions, and filter ≤ sequential Bonferroni;
  - every bound is at most the number of elements of U_{C∪{v}} in an actual window. The window was
    found by local search (`code/fu_ls.c`) and recounted with big integers.

  514 of the 600 had a bound ≥ t. The smallest margin (count − bound) was 0, so some bounds are exact.
  A local search need not find the true minimum. So this test can catch a wrong bound, but it does not
  prove the bounds right; Lemma 5.3 does that.

**Data.**
- Pair mode, Python: `results/pair_hall.txt` and `results/pair_hall_t55.txt` … `t66.txt` (t ≤ 66).
- Pair mode, C: `results/pair_hall_fast.txt` and `results/pair_hall_fast_stats.txt` (t = 2..110).
- Union bounds: `results/pair_hall_lb.txt` and `results/pair_hall_lb_stats.txt` (t = 95..140).

Bad_t(L) is the set of candidates satisfying the single condition at L. For t ≤ 34 the single conditions
already suffice: max_L |Bad_t(L)| < t (it is 32 at t = 34). From t = 35 on, the pair conditions are
needed. The rows from t = 67 on come from the C version.

| t | \|cand(t)\| | max \|Bad_t\| | largest clique (at L) | t − clique |
|---|---|---|---|---|
| 34 | 230 | 32 | – | – |
| 35 | 273 | 35 | 3 (357) | 32 |
| 36 | 287 | 37 | 5 (360) | 31 |
| 37 | 336 | 40 | 7 (315) | 30 |
| 38 | 353 | 42 | 7 (315) | 31 |
| 39 | 416 | 45 | 9 (336) | 30 |
| 40 | 431 | 48 | 9 (315) | 31 |
| 41 | 496 | 51 | 10 (315) | 31 |
| 42 | 519 | 56 | 11 (364) | 31 |
| 43 | 595 | 58 | 12 (390) | 31 |
| 44 | 621 | 63 | 14 (399) | 30 |
| 45 | 715 | 67 | 14 (399) | 31 |
| 46 | 740 | 70 | 14 (336) | 32 |
| 47 | 839 | 74 | 16 (340) | 31 |
| 48 | 872 | 79 | 16 (345) | 32 |
| 49 | 986 | 84 | 18 (345) | 31 |
| 50 | 1025 | 88 | 19 (342) | 31 |
| 51 | 1165 | 94 | 21 (345) | 30 |
| 52 | 1202 | 99 | 21 (348) | 31 |
| 53 | 1346 | 104 | 22 (357) | 31 |
| 54 | 1397 | 110 | 24 (364) | 30 |
| 55 | 1564 | 114 | 24 (357) | 31 |
| 56 | 1619 | 119 | 26 (364) | 30 |
| 57 | 1820 | 127 | 29 (364) | 28 |
| 58 | 1874 | 133 | 30 (374) | 28 |
| 59 | 2076 | 142 | 31 (372) | 28 |
| 60 | 2149 | 148 | 33 (380) | 27 |
| 61 | 2387 | 155 | 34 (380) | 27 |
| 62 | 2465 | 163 | 36 (350) | 26 |
| 63 | 2743 | 170 | 37 (357) | 26 |
| 64 | 2821 | 177 | 38 (360) | 26 |
| 65 | 3106 | 187 | 39 (360) | 26 |
| 66 | 3207 | 195 | 40 (372) | 26 |
| 67 | 3542 | 202 | 42 (380) | 25 |
| 68 | 3644 | 214 | 43 (380) | 25 |
| 69 | 4023 | 223 | 44 (357) | 25 |
| 70 | 4131 | 234 | 46 (399) | 24 |
| 71 | 4520 | 245 | 47 (399) | 24 |
| 72 | 4660 | 255 | 48 (374) | 24 |
| 73 | 5120 | 265 | 50 (444) | 23 |
| 74 | 5258 | 276 | 51 (385) | 23 |
| 75 | 5770 | 290 | 53 (442) | 22 |
| 76 | 5918 | 300 | 55 (465) | 21 |
| 77 | 6448 | 312 | 56 (465) | 21 |
| 78 | 6632 | 329 | 58 (465) | 20 |
| 79 | 7254 | 344 | 59 (465) | 20 |
| 80 | 7438 | 362 | 62 (715) | 18 |
| 81 | 8123 | 376 | 64 (696) | 17 |
| 82 | 8325 | 396 | 65 (700) | 17 |
| 83 | 9035 | 416 | 67 (702) | 16 |
| 84 | 9278 | 434 | 69 (665) | 15 |
| 85 | 10108 | 454 | 71 (665) | 14 |
| 86 | 10347 | 474 | 73 (672) | 13 |
| 87 | 11253 | 496 | 74 (646) | 13 |
| 88 | 11518 | 515 | 76 (651) | 12 |
| 89 | 12456 | 541 | 78 (693) | 11 |
| 90 | 12773 | 564 | 81 (1045) | 9 |
| 91 | 13867 | 585 | 83 (1045) | 8 |
| 92 | 14182 | 607 | 87 (1292) | 5 |
| 93 | 15366 | 629 | 92 (1311) | 1 |
| 94 | 15716 | 656 | 92 (1309) | 2 |
| 95 | 16957 | 679 | 95 (1311) | 0 |
| 96 | 17364 | 708 | 97 (1332) | −1 |
| 97 | 18793 | 735 | 100 (1309) | −3 |
| 98 | 19194 | 767 | 102 (1311) | −4 |
| 99 | 20720 | 796 | 104 (1311) | −5 |
| 100 | 21172 | 836 | 106 (1311) | −6 |
| 101 | 22779 | 865 | 107 (1309) | −6 |
| 102 | 23305 | 901 | 110 (1332) | −8 |
| 103 | 25156 | 928 | 113 (1368) | −10 |
| 104 | 25669 | 961 | 115 (1334) | −11 |
| 105 | 27631 | 1001 | 118 (1410) | −13 |
| 106 | 28210 | 1039 | 121 (1435) | −15 |
| 107 | 30286 | 1076 | 125 (1450) | −18 |
| 108 | 30945 | 1120 | 127 (1450) | −19 |
| 109 | 33315 | 1166 | 131 (1496) | −22 |
| 110 | 33966 | 1205 | 134 (1485) | −24 |

From t = 95 on, the largest clique has at least t vertices, so pairs alone no longer exclude a violator.

**The old extrapolation was wrong.** An earlier version of this file used the data up to t = 66 to
predict that the margin t − clique would reach 0 somewhere between t ≈ 130 and t ≈ 200. It reached 0 at
t = 95. After t = 66 the clique grew much faster than before: from 40 at t = 66 to 62 at t = 80 and to 92
at t = 93. The jumps came with new, larger centers. L was at most 465 up to t = 79, then 715 at t = 80,
1045 at t = 90 and 1311 at t = 93.

**Union bounds, t = 95..140.** In every run below:
- no candidate was dropped at the root;
- no clique of size t was reached;
- so there were no survivors.

"Search nodes" counts the nodes of the branch and bound, with the largest depth below the center in
brackets. "Dropped" counts candidates dropped from a subtree by the block bound and by the Bonferroni
filter. The times are CPU (user) times and the memory is the peak memory footprint, both from
`/usr/bin/time -l`. The runs shared the machine, up to 12 at a time (t = 131..140: 6 at a time), so the
times are rough.

| t | \|cand(t)\| | max \|Bad_t\| | pairs tested | centers searched | search nodes (largest depth) | dropped: block / filter | CPU time (s) | memory (MB) |
|---|---|---|---|---|---|---|---|---|
| 95 | 16957 | 679 | 7967761 | 754 | 757 (1) | 195 / 34 | 36 | 136 |
| 96 | 17364 | 708 | 8578511 | 803 | 813 (1) | 561 / 71 | 40 | 134 |
| 97 | 18793 | 735 | 9566903 | 838 | 878 (2) | 2224 / 379 | 45 | 171 |
| 98 | 19194 | 767 | 10273877 | 892 | 1046 (6) | 4582 / 4273 | 49 | 211 |
| 99 | 20720 | 796 | 11442281 | 941 | 1181 (5) | 12359 / 2814 | 55 | 201 |
| 100 | 21172 | 836 | 12270042 | 1000 | 1440 (6) | 23570 / 4613 | 60 | 204 |
| 101 | 22779 | 865 | 13608324 | 1055 | 1882 (5) | 45799 / 8950 | 67 | 212 |
| 102 | 23305 | 901 | 14621620 | 1116 | 2512 (6) | 82944 / 13831 | 72 | 217 |
| 103 | 25156 | 928 | 16253297 | 1169 | 3625 (7) | 149981 / 26254 | 80 | 224 |
| 104 | 25669 | 961 | 17401182 | 1233 | 4984 (7) | 235121 / 42006 | 75 | 216 |
| 105 | 27631 | 1001 | 19320650 | 1290 | 6943 (7) | 356586 / 75006 | 100 | 230 |
| 106 | 28210 | 1039 | 20671760 | 1351 | 9326 (8) | 506855 / 114856 | 111 | 226 |
| 107 | 30286 | 1076 | 22852365 | 1412 | 12760 (9) | 733317 / 177344 | 125 | 368 |
| 108 | 30945 | 1120 | 24470845 | 1496 | 16945 (8) | 1019488 / 273334 | 138 | 374 |
| 109 | 33315 | 1166 | 27115434 | 1568 | 21856 (9) | 1346160 / 365592 | 155 | 363 |
| 110 | 33966 | 1205 | 28960842 | 1643 | 29335 (9) | 1825461 / 584408 | 172 | 362 |
| 111 | 36462 | 1258 | 32041271 | 1720 | 38137 (10) | 2380672 / 834185 | 193 | 371 |
| 112 | 37206 | 1306 | 34200044 | 1809 | 48349 (11) | 3032219 / 1142717 | 213 | 371 |
| 113 | 39867 | 1351 | 37713128 | 1890 | 62587 (11) | 3925539 / 1609678 | 238 | 379 |
| 114 | 40696 | 1397 | 40298029 | 1974 | 76999 (12) | 4992336 / 1961187 | 261 | 380 |
| 115 | 43713 | 1443 | 44506981 | 2077 | 98571 (11) | 6356998 / 2743710 | 291 | 391 |
| 116 | 44535 | 1499 | 47423907 | 2169 | 124958 (12) | 8008244 / 3550331 | 319 | 566 |
| 117 | 47707 | 1551 | 52340220 | 2273 | 157472 (12) | 9814831 / 4888176 | 356 | 555 |
| 118 | 48645 | 1611 | 55757755 | 2372 | 194957 (12) | 12158528 / 6446098 | 390 | 556 |
| 119 | 52027 | 1665 | 61324897 | 2475 | 241400 (12) | 14891994 / 8185383 | 465 | 599 |
| 120 | 53066 | 1734 | 65364489 | 2585 | 295604 (13) | 18164854 / 10430191 | 518 | 569 |
| 121 | 56876 | 1787 | 72044055 | 2702 | 359088 (13) | 21968124 / 13450527 | 585 | 579 |
| 122 | 57914 | 1857 | 76627900 | 2816 | 431600 (13) | 26291220 / 16507028 | 648 | 582 |
| 123 | 61914 | 1918 | 84322104 | 2929 | 521914 (13) | 31403714 / 21028462 | 732 | 592 |
| 124 | 63092 | 1991 | 89650027 | 3063 | 629599 (14) | 37372170 / 26075795 | 819 | 595 |
| 125 | 67368 | 2062 | 98413094 | 3188 | 767306 (13) | 44462437 / 33736308 | 930 | 605 |
| 126 | 68649 | 2131 | 104685150 | 3321 | 930440 (13) | 52610975 / 42800636 | 1045 | 1012 |
| 127 | 73433 | 2208 | 115089229 | 3456 | 1154622 (13) | 62245036 / 56260136 | 1194 | 1024 |
| 128 | 74725 | 2302 | 122177964 | 3599 | 1420437 (14) | 73135954 / 72571746 | 1345 | 1029 |
| 129 | 79721 | 2380 | 134108017 | 3762 | 1646749 (14) | 85019375 / 84513424 | 1495 | 1042 |
| 130 | 81195 | 2472 | 142376009 | 3913 | 1978380 (14) | 99553368 / 104602345 | 1676 | 1048 |
| 131 | 86565 | 2553 | 155919005 | 4066 | 2374375 (14) | 116227198 / 129370219 | 1892 | 796 |
| 132 | 88161 | 2651 | 165563836 | 4223 | 2770504 (14) | 135040591 / 155075023 | 2203 | 1075 |
| 133 | 94141 | 2739 | 181666509 | 4391 | 3332292 (15) | 156173584 / 188439188 | 2583 | 826 |
| 134 | 95745 | 2838 | 192535542 | 4567 | 4031681 (15) | 182019847 / 237423559 | 3010 | 831 |
| 135 | 101989 | 2954 | 210884402 | 4754 | 4673137 (15) | 210278649 / 282647743 | 3486 | 1387 |
| 136 | 103808 | 3055 | 223469912 | 4931 | 5517909 (15) | 241981454 / 339411169 | 4015 | 1392 |
| 137 | 110510 | 3162 | 244323401 | 5145 | 6293099 (15) | 279130169 / 391240142 | 4557 | 1413 |
| 138 | 112467 | 3292 | 258983463 | 5341 | 7483949 (16) | 322211742 / 480185607 | 5262 | 1419 |
| 139 | 119882 | 3394 | 283566340 | 5545 | 9001843 (16) | 370366795 / 588139177 | 6166 | 1444 |
| 140 | 121868 | 3513 | 300014236 | 5754 | 10738269 (16) | 428315258 / 725771091 | 7120 | 1988 |

*The cost.* In C, pair mode for all of t = 2..94 took 272 s; t = 66 took 0.9 s, against 26 minutes in
Python. The union-bound runs took 36 s at t = 95 and 119 minutes at t = 140. The cost grew by about 1.1× per
step of t up to t = 130 and by about 1.16× per step after that. All of t = 95..140 took about 15 CPU hours
(t = 131..140 alone about 11). The search stays shallow: no branch went more than 16 levels below
its center. At t = 110 most of the time went into the pair tests, not the union bounds: pair mode
alone took 153 s and the union-bound run 182 s, by the program's own timer.

An earlier, cheaper version of this argument (single conditions with the lower bound b(L) instead of exact
gaps, `code/greedy_n1.py`, output `results/n0_hall.txt`) reached 33.

## What a counterexample to g(n) ≤ 2n must look like
- 2n < L < 8n³ (Lemma 1, Theorem 4), or 2n < L < 16n² if Wang's claim holds;
- more than 140 elements with three or more distinct prime factors, so n ≥ 141;
- a violator T ⊆ A₃ of some size t ≥ 141, with:
  - every a ∈ T has all components < t, s(a) ≤ t − 2 and a ≤ L < G_t(S_a);
  - every pair in T satisfies L < G_t(S_a ∪ S_b);
  - for every C ⊆ T, every bound of Lemma 5.3 for U_C, taken with L = max T, is at most t − 1.

## Lower bounds, for comparison
**The Erdős–Surányi construction.** The problem page credits Erdős and Surányi with g(n) ≥ (2 − o(1))n, using
A = {p_i p_j : i ≠ j} for primes p₁ < … < p_ℓ with 2p₁² > p_ℓ², so n = ℓ(ℓ−1)/2 and L = p_{ℓ−1}p_ℓ. Each p_i p_j
is at most L, so I always contains a multiple of it. The construction puts all of these at one element h in
the middle of I, divisible by every p_i exactly once. Assume also 2p₁² ≥ L + 2p₁ (true for every prime set
tested here). Then the residues can also be chosen so that, for each i < ℓ, exactly one element of I is
divisible by p_i² (namely z_i = h + p_i), and no element is divisible by p_ℓ² or by any p_i³. For this I and
ℓ ≥ 4, our count is

    V = (ℓ − 1)(ℓ − 2) = 2n − 2ℓ + 2.

*Why.* Each p_i is needed ℓ − 1 times. Every p_i p_j exceeds L/2 and h is central, so h is the only element of
I divisible by two of the primes. z_i supplies only p_i (twice), and every other element supplies at most one
prime, once. With h in B, each p_i (i < ℓ) still needs ℓ − 2 copies, which takes at least ℓ − 3 elements
(z_i plus ℓ − 4 others), and p_ℓ needs ℓ − 2 elements. That is 1 + (ℓ−1)(ℓ−3) + (ℓ−2) = (ℓ−1)(ℓ−2) in all,
and it is attained. Leaving h out costs ℓ − 1 more. (For ℓ = 3 the z_i do not help, and V = 4 = g(3).)

`code/es_hub.py` builds this I from actual integers (by the Chinese remainder theorem), checks each
divisibility fact above on them, and computes min |B| with an integer program. For ℓ = 4, 5, 6, 7 it gives
V = 6, 12, 20, 30 = (ℓ−1)(ℓ−2), and (ℓ−1)² without h. For ℓ = 3 it gives 4. For ℓ = 4 (the graph K4), the
search in `code/small_n.py` over all residues found nothing above 6. This is still (2 − o(1))n. An earlier
note here said 2n − ℓ + 1; that count forgot the elements z_i.

**Small n, explicit examples** (`results/small_n_hub.txt`). The problem page gives g(2) = 2 and g(3) = 4.
The examples below were found by a heuristic search (`code/small_n.py`), so they are lower bounds only. Each
was checked by `code/verify.py`, which:
- rebuilds the start m by the Chinese remainder theorem;
- checks ∏A | ∏B with big integers for a B of the stated size;
- re-solves min |B| with an integer program over the actual integers m+1, …, m+L.

| n | A | prime graph | m (I = m+1, …, m+L) | V |
|---|---|---|---|---|
| 4 | 667, 851, 899, 1147 | 4-cycle on 23, 29, 31, 37 | 356394250832 | 5 |
| 5 | 3127, 3599, 3763, 4087, 4757 | 5-cycle on 53, 59, 61, 67, 71 | 416966217091671554 | 6 |
| 6 | 3127, 3599, 3869, 4087, 4757, 5183 | 6-cycle on 53, 59, 61, 67, 71, 73 | 118459168641842990716 | 7 |

So g(4) ≥ 5, g(5) ≥ 6 and g(6) ≥ 7. In each case the cycle gave n + 1.

*Superseded (found on 2026-11-26, not checked here).* Tripodo reports g(4) = 5 and g(5) = 6 exactly, with
Lean proofs, so the first two examples are extremal. White reports g(6) ≥ 8, using the complete bipartite
graph K_{2,3} (primes 53, 59 and 61 on one side, 67 and 71 on the other) instead of the 6-cycle. White's
K_{2,t} family gives g(n) ≥ ⌊3n/2⌋ − 1 for n ≥ 4. With Theorem 5, 8 ≤ g(6) ≤ 12. All elements of these
families have two prime factors, so A₃ = ∅ for them and Lemma 2 already gives V ≤ 2n.

*White's g(6) ≥ 8, re-checked here (2026-11-26).* Take A = {w·q : w ∈ {53, 59, 61}, q ∈ {67, 71}} and put
one hub h, divisible by all five primes, at the centre of I. Every product of two of the primes except 67·71
lies in (L/2, L], and 67·71 > L, so h is the only element of I divisible by two of the primes, apart from the
multiples of w². With h in B, each w still needs one more copy and each q needs two more, and every
other element supplies at most one of these: V = 1 + 3 + 4 = 8 (in general 3t − 1). Our coordinate ascent
from this hub found V = 8. `code/verify.py` confirmed it with an actual integer start (m =
867041623203417607851, from the Chinese remainder theorem) and an integer program. The line is in
`results/small_n_k23_white.txt`. Our earlier K_{2,3} run (`results/log_graph_6_K23.txt`, V = 6) missed this
because it gave the two degree-3 vertices the two smallest primes, 53 and 59. Their product, 3127, is then
below L, so h is no longer the only element divisible by two of the primes.

## Approaches that did not work (for whoever continues)
- **Bounding L from single gaps.** A violator of size t needs L < max_{a∈cand(t)} G_t(S_a). That maximum
  grows faster than any power of t, because cand(t) contains smooth numbers such as
  2042040 = 8·3·5·7·11·13·17 (t = 60). By t ≈ 60 it is already weaker than 8t³.
- **The (2+o(1))n version.** With δ the Hall deficiency, the same matching gives
  V ≤ 2n + δ·(max ω − 2), and max ω ≤ (3+o(1)) log n / log log n when L < 8n³. So it would be enough
  to show δ = o(n log log n / log n). Simple counting of incidences between T and N(T) did not give that.

## Not done yet
- The full problem, in either form.
- The *SDR conjecture*: for every A and I, the sets O(a), a ∈ A₃, have distinct representatives. It would
  give g(n) ≤ 2n for all n. It holds when |A₃| ≤ 140. (If it fails for some A, that is not a counterexample
  to g(n) ≤ 2n; it only means this proof method does not apply to that A.)
- Pushing 140 higher. Each further t now costs about 1.16× the one before, up from about 1.12× for
  t = 120..130 (t = 140 took 119 minutes of CPU time). At what t the union bounds stop being enough is
  not known.
- The exact value of g(6) (g(4) and g(5) are now known; see above). DenisUkranian reports g(6) = 8.

## Related work (found 2026-11-26)
None of this was checked here. REPORT.md has the links.
- **H. Chen** (Zenodo, v14 of 8 September 2026): g(n) ≤ 12n in Lean; 11n without a formal proof; V ≤ 2n
  when L ≥ 8n³ (Theorem 4 above); g(4) ≥ 5 and g(5) ≥ 6. The method is LP duality over a "hinge inequality",
  and Chen shows that this route cannot go below 4n.
- **Z. Wang** (GitHub, October 2026): claims 10n and 8.83n + O(n/log n), and in an appendix V ≤ 2n when
  L ≥ 16n², via Hall's condition and Cauchy–Schwarz on "difficult" factors.
- **C. Bergström** (Zenodo, aiXiv): claims (56501/6400 + o(1))n, and an example with five primes where a naive
  reduction to two prime factors fails.
- **J. Tripodo** (hexagonmath.org, 19 November 2026): g(4) = 5 and g(5) = 6, in Lean, via a Hall-matching
  reduction.
- **P. White, with Claude** (erdosproblemaday.com, 12 November 2026): g(6) ≥ 8 and g(n) ≥ ⌊3n/2⌋ − 1.
- On 2026-11-26 no source found claimed g(n) ≤ 2n for any n ≥ 6, and the reduction to Hall's condition for
  the sets O(a) looked different from the hinge route. See the next section for what changed.

## Related work (found 2026-12-06)
- **begcdn, with OpenAI Codex** (GitHub, 29 November 2026): g(n) ≤ (2 + ε)n for all large n, proved in Lean.
  The top-level statement was read here and matches the problem; the public CI log shows only the standard
  axioms. Not run here, and no human review recorded.
- **DenisUkranian** (GitHub, 5 December 2026): V ≤ 2n − 2 whenever at most 100 elements of A have more than
  two distinct prime factors (so g(n) ≤ 2n − 2 for n ≤ 100), and whenever max A ≤ 2400. The method is
  Theorem 5's in outline: defer each element's largest full prime power, match the cofactors by Hall's
  theorem with two reserved sites, then repair the deferred powers prime by prime. The Hall check runs over
  blocks of interval lengths, with a separate "easy row" argument for long intervals, instead of the clique
  search here. Also g(6) = 8, g(7) = 9, and g(n) ≤ 2n − 5 for 9 ≤ n ≤ 53.
- **AlphaChad5000** (GitHub, 2 December 2026): g(n) ≤ 2n for n ≤ 24, marked AI-assisted and unchecked.
- So Theorem 5 is superseded for |A₃| ≤ 100. Its new part is 100 < |A₃| ≤ 140, at the bound 2n.
