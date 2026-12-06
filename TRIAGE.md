# Triage of every open Erdős prize problem (as of 2026-11-22)

Source: erdosproblems.com, via its public GitHub data (1,221 problems; 107 carry a prize).
**55 prize problems are listed as open.** I read every statement and its notes. I also read the
forum thread of every problem that looked even slightly approachable (16 threads).

How to read the verdicts:

- **Resolved** — the page still says "open", but the notes or forum show it is settled.
- **Saturated** — people (and AI) have worked on it a lot, and what remains is either a huge
  computation that has already been pushed very far, or a known theoretical barrier.
- **Famous** — a well-known hard problem. Real progress would be a major paper.
- **Candidate** — small, little attention, and there is a concrete way to make progress.

## A. Already resolved, or effectively resolved (5)

| # | Prize | Comments | What it asks | Why it is out |
|---|---|---|---|---|
| 3 | $5000 | 2 | Divergent Σ1/n ⇒ arbitrarily long APs? | The page links a formalised proof of the original conjecture |
| 97 | $100 | 12 | Convex polygon: a vertex with no 4 others equidistant? | Answer is no (counterexample), formalised |
| 143 | $500 | 2 | Sets with \|kx−y\| ≥ 1 are sparse? | KLL25 settled the o(log n) form; formalised negative answer for Σ1/(x log x) |
| 671 | $250 | 5 | Lagrange interpolation divergence question | Solved by GPT Pro (Price & Barreto, June 2026), Lean proof via Codex |
| 711 | $78 | 8 | f(n,m) for k \| a_k in short intervals | Part 2 proved by van Doorn (Integers 2026). Part 1 is Kakeya-strength (Tao) |

## B. Saturated: heavily worked, only huge searches or known barriers remain (6)

| # | Prize | Comments | What it asks | Why it is out |
|---|---|---|---|---|
| 64 | $1000 | 3 | Min degree 3 ⇒ a cycle of length 2^k? | Liu–Montgomery for large min degree; no small cubic counterexample (≤ 62 vertices) |
| 114 | $250 | 9 | Lemniscate length maximised by z^n − 1? | Tao: true for large n; certified for n ≤ 14; middle range needs heavy analysis |
| 132 | $100 | 6 | Two distances occurring ≤ n times? | Checked n ≤ 13; a related constant is pinned to [9/7, 4/3] |
| 470 | $10 | 2 | Is there an odd weird number? | None below 10^21 |
| 647 | $44 | 18 | n > 24 with max_{m<n}(m+τ(m)) ≤ n+2? | None up to 10^22; Lean-checked to 10^13. A proof of non-existence hits the prime-tuples barrier |
| 710 | $78 | 7 | Asymptotic formula for f(n) (k \| a_k) | Needs delicate analytic number theory; AI attempts failed |

## C. Famous or very deep (37)

| # | Prize | What it is |
|---|---|---|
| 19 | $500 | Erdős–Faber–Lovász (true for all large n and for n < 10; the gap is astronomically large) |
| 20 | $1000 | Sunflower conjecture |
| 28 | $500 | Erdős–Turán: additive bases have unbounded representation function |
| 30 | $1000 | Sidon sets: h(N) = √N + O(N^ε) |
| 39 | $500 | Infinite Sidon set of density N^{1/2−ε} |
| 40 | $500 | Density threshold for unbounded representation function |
| 41 | $500 | B₃-type sets: liminf \|A∩[1,N]\|/N^{1/3} = 0 |
| 52 | $250 | Sum-product conjecture |
| 66 | $500 | Representation function ~ c·log n |
| 77 | $250 | lim R(k)^{1/k} |
| 78 | $100 | Explicit Ramsey colourings |
| 86 | $100 | C₄-free subgraphs of the hypercube |
| 89 | $500 | Distinct distances ≫ n/√log n |
| 101 | $100 | Lines with 4 points, no 5 collinear: o(n²) |
| 104 | $100 | Unit circles through 3 points: o(n²) |
| 107 | $500 | Happy ending problem: f(n) = 2^{n−2}+1 |
| 120 | $100 | Erdős similarity problem |
| 128 | $250 | Dense induced halves force a triangle? |
| 138 | $500 | van der Waerden numbers: W(k)^{1/k} → ∞ |
| 142 | $10000 | Asymptotic formula for r_k(N) |
| 161 | $500 | Hypergraph colourings with balanced large subsets |
| 165 | $250 | Asymptotic formula for R(3,k) |
| 241 | $100 | B₃ sets: f(N) ~ N^{1/3}? |
| 500 | $500 | Turán's tetrahedron problem ex₃(n, K₄³) |
| 564 | $500 | Hypergraph Ramsey R₃(n) growth |
| 588 | $100 | Lines with k points, no k+1 collinear: o(n²) |
| 592 | $1000 | Ordinal Ramsey ω^β → (ω^β, 3) |
| 593 | $500 | 3-graphs in every uncountably chromatic 3-graph |
| 595 | $250 | K₄-free graph not a countable union of triangle-free graphs |
| 601 | $500 | Ordinals: infinite path or independent set of order type α |
| 604 | $500 | Pinned distances |
| 687 | $1000 | Jacobsthal-type covering function Y(x) |
| 712 | $500 | Hypergraph Turán densities (includes Turán's conjecture) |
| 713 | $500 | Rational exponents for bipartite Turán numbers |
| 1029 | $100 | R(k)/(k·2^{k/2}) → ∞ |
| 1135 | $500 | Collatz conjecture |
| 1191 | $1000 | Sidon set density with log factors |

## D. Candidates (7)

| # | Prize | Comments | What it asks | Assessment |
|---|---|---|---|---|
| **708** | **$100** | **1** | **g(n) ≤ (2+o(1))n for the "product divides product" problem?** | **Chosen.** Elementary number theory, almost untouched (the one comment only fixes the wording), and small cases can be computed exactly |
| 634 | $25 | 0 | Which n allow a triangle cut into n congruent triangles? | Needs Laczkovich-style tiling theory; the open cases (19, …) are delicate |
| 99 | $100 / $50 | 0 | Minimum-diameter unit-distance sets contain a unit triangle? | Hard optimisation; little to compute without new ideas |
| 50 | $250 | 0 | Schoenberg's distribution of φ(n)/n: no point with positive derivative? | Deep real analysis of a singular function |
| 552 | $100 | 1 | Exact Ramsey number R(C₄, K_{1,n}) | Tied to C₄-free graph constructions; known only at special n |
| 661 | $50 | 1 | Bipartite distinct distances o(n/√log n)? | The grid gives O(n/√log n); beating it is a distinct-distances problem |
| 1052 | $10 | 0 | Finitely many unitary perfect numbers? | Like the odd perfect number problem |

## Why #708

- **Almost no one has worked on it.** The forum has one comment, and it only fixes the wording
  ("|B| = g(n)" should be "|B| ≤ g(n)"; otherwise A = {2,…,n+1}, I = {1,…,n+1} breaks it).
- **It is elementary.** It needs divisibility, p-adic valuations and matchings, not deep theory.
- **Computation can give exact small cases.** For a fixed A, the adversary's interval only
  matters through a residue modulo ∏ p^{e_p}. So g(4), g(5), … can be computed exactly or bounded.
  That is new data, and a small counterexample would *disprove* the strong form g(n) ≤ 2n.
- **The lower-bound mechanism is clear.** It shows exactly what an upper-bound proof must beat.

Honest odds: a full proof of g(n) ≤ (2+o(1))n would be a real research result, and is not likely
in one session. Exact small values, the structure of the extremal cases, and partial bounds are
realistic, and new.
