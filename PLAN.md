# Plan of attack: Erdős Problem #708 ($100 or 1000 rupees)

## 1. The problem, stated carefully

Let A be a set of n integers, each at least 2, and let L = max(A).
Let I be any run of L consecutive integers.
We want a small set B ⊆ I such that the product of A divides the product of B.

    V(A, I) = min |B|          (over B ⊆ I with ∏A | ∏B)
    g(n)    = max V(A, I)      (over all A with |A| = n and all such I)

(The site says "|B| = g(n)". A forum comment points out this must mean "|B| ≤ g(n)".)

**Question.** Is g(n) ≤ (2 + o(1))n? Is even g(n) ≤ 2n true?

**Known.**
- g(n) ≥ (2 − o(1))n (Erdős–Surányi 1959).
- g(2) = 2 (Gallai) and g(3) = 4 (Erdős–Surányi).
- Added 2026-11-26, after a literature search (see REPORT.md, Related work): g(n) ≤ 12n in Lean, and V ≤ 2n
  when L ≥ 8n³ (H. Chen); 10n, about 8.83n and L ≥ 16n² claimed (Z. Wang, C. Bergström); g(4) = 5 and
  g(5) = 6 (J. Tripodo); g(6) ≥ 8 and g(n) ≥ ⌊3n/2⌋ − 1 (P. White). This plan was written before any of
  that was known.
- Added 2026-12-06 (see REPORT.md, Related work): begcdn claims g(n) ≤ (2 + ε)n for large n, in Lean.
  DenisUkranian claims V ≤ 2n − 2 when at most 100 elements have three or more prime factors, by the same
  Hall-cofactor method as Theorem 5, so Theorem 5 is new only for 100 < |A₃| ≤ 140.

## 2. Why 2n is the right guess: the "hub"

Take primes p_1 < … < p_ℓ, all close to √L (so 2p_1² > p_ℓ²). Let A be all
products p_i·p_j with i < j, so n = ℓ(ℓ−1)/2. Each prime p_i is needed ℓ−1 times.

The adversary picks I so that one element x in the middle of I is divisible by
every p_i (the Chinese remainder theorem allows this). Every p_i·p_j is larger than
L/2, so x is the only element of I divisible by two of the primes. B can use x once.
For i < ℓ we have p_i² < L, so I also contains an element divisible by p_i², which
supplies p_i twice. The adversary can arrange that there is only one such element for each i,
and that every other element supplies at most one prime, once. Then, for ℓ ≥ 4,

    V = 1 + (ℓ−1)(ℓ−3) + (ℓ−2) = (ℓ−1)(ℓ−2) = 2n − 2ℓ + 2 = 2n − O(√n).

(An earlier version of this plan said 1 + ℓ(ℓ−2) = 2n − ℓ + 1, which forgot the multiples
of p_i². For ℓ = 3 those do not help, and V = 4 = g(3). `code/es_hub.py` checks the count
for ℓ = 3 to 7.)

So the lower bound comes from **one shared element (the hub) that serves many members
of A, but only once.** An upper-bound proof has to show that hubs can never cost more
than this.

## 3. Subproblems (each can be attacked on its own)

| # | Subproblem | Kind | Status at start | Status at end (2026-11-23) |
|---|---|---|---|---|
| S1 | Reduce one instance (A, I) to a finite computation | theory + code | Done (see below) | Done. Exact solver `code/minb`, checked by `code/verify.py` |
| S2 | Easy regimes where g(n) ≤ 2n can be proved | theory | Partly done | Done for L ≤ 2n, for L ≥ 8n³, when every ω(a) ≤ 2, and when at most 140 elements have ω ≥ 3. So g(n) ≤ 2n for n ≤ 140 |
| S3 | Exact small values g(4), g(5), … | computation | To do | Bounds only: 5 ≤ g(4) ≤ 8, 6 ≤ g(5) ≤ 10, 7 ≤ g(6) ≤ 12 |
| S4 | Constructions: can V exceed 2n? How close to 2n can V get? | search + theory | To do | Nothing above 2n found. The hub gives exactly 2n − 2ℓ + 2 (ℓ ≥ 4). Cycles give n + 1 for n = 4, 5, 6 |
| S5 | The middle regime 2n < L < 8n³ (the first draft said 16n⁴) | theory | Open | Still open. The SDR conjecture in THEORY.md would settle it; it holds when at most 140 elements have ω ≥ 3 |

**S1, reduction.** Only the exponents of primes p dividing ∏A matter, capped at
e_p = v_p(∏A). They depend only on the residue of the start of I modulo p^k, where k
is the smaller of e_p and the first power with p^k > L. So V(A, I) depends on finitely
many residues. Given A, the worst I is found by a search over residue tuples.

**S2, proved so far.**
1. *L ≤ 2n.* Take B = I. Then |B| = L ≤ 2n. (∏A divides L!, and L! divides the product of
   any L consecutive integers.)
2. *Few prime factors.* V ≤ Σ_{a∈A} ω(a), where ω counts distinct prime factors.
   So if every a has at most two prime factors, V ≤ 2n.
   (Handle each prime separately. Pick distinct multiples of p^{v_p(a)}, one for each
   a. Hall's condition holds because the sets of multiples are nested.)
3. *Very long intervals (Theorem 4 in THEORY.md).* If L ≥ 8n³ then V ≤ 2n.
   So any counterexample has 2n < L < 8n³, and g(n) is a finite computation for each n.
   (The first draft of this plan had 16n⁴; the proof in THEORY.md gives 8n³.)
4. *Few elements with three prime factors (Theorem 5 in THEORY.md).* If at most 140 elements of A
   have ω ≥ 3, then V ≤ 2n. So g(n) ≤ 2n for every n ≤ 140. (Proof plus an exhaustive computer search.)

**S5, the real difficulty.** Every a with ω(a) ≥ 3 has to be covered by at most about 2
elements of I, and different a's compete for the same few multiples. A proof must
control how many members of A can share one "hub".

## 4. The whole-problem view (run in parallel with the subproblems)

Write the problem as an integer program: choose B ⊆ I so that, for every prime p, the
p-exponents of B add up to at least e_p. Its LP relaxation has a dual made of "prices"
on primes. In the dual, an element of I divisible by many priced primes (a hub) pays a
penalty.

A proof of (2+o(1))n could go in two steps:

- (a) the LP value is at most (2+o(1))n;
- (b) rounding loses only o(n).

A disproof needs an A where the LP value itself is above 2n. That is cheap to test by
computer.

## 5. Order of work

1. Build an exact solver for V(A, I) and check it two independent ways: brute force on
   real integers, and an integer-programming check.
2. Reproduce g(2) = 2, g(3) = 4 and the hub construction.
3. Search for the largest V at n = 4, 5, 6, 7, 8 (S3, S4), both over structured
   families (graphs and hypergraphs of primes, prime powers, mixed) and at random.
   Compare with 2n and with the hub value 2n − 2ℓ + 2.
4. Write rigorous proofs of everything in S2, and try to push the bound of Theorem 4 down from
   8n³ (S5).
5. Report exactly what was proved, what was only computed, and what is still open.

## 6. Honest odds

- **Full proof of (2+o(1))n:** unlikely in one session. The problem has been open
  since 1959.
- **New exact small values, verified witnesses, and partial theorems:** realistic.
- **A counterexample to g(n) ≤ 2n:** possible only if the search finds V > 2n. Small n
  are far below 2n (g(3) = 4 < 6), so this is a long shot.

## 7. Outcome (2026-11-23)

- The full problem is still open, so there is no prize claim.
- S2 went further than planned: g(n) ≤ 2n for every n ≤ 140 (Theorem 5 in THEORY.md, computer-assisted).
  Pair tests alone settle every t ≤ 94; from t = 95 to 140 the search also needs the union bounds of
  Lemma 5.3. A first guess, from the data up to t = 66, that pairs would last to t ≈ 130 to 200 was wrong.
- No counterexample: nothing above 2n turned up. The small-n examples reach n + 1, and the hub 2n − 2ℓ + 2.
- REPORT.md has the summary. THEORY.md has the proofs.
