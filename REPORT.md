# Erdős Problem #708: partial results

2026-11-22, updated 2026-11-23, 2026-11-26 and 2026-12-06. Prepared with an AI assistant (Claude). Nobody else
has checked it yet.

**Update, 2026-12-06.** Two pieces of work posted since the last update change the picture (details under
[Related work](#related-work)):

- **The $100 question looks answered, by someone else.** On 29 November 2026 GitHub user begcdn posted a proof,
  checked in Lean and written with OpenAI Codex, that g(n) ≤ (2 + ε)n for every ε > 0 and all large n. The
  build log of its public CI run ends with the main theorem depending only on Lean's three standard axioms
  (no `sorry`). Its top-level statement, read here, matches the problem. No human review is recorded yet.
- **Most of Result 1 is now covered by stronger work.** On 5 December 2026 DenisUkranian/erdos-708-research
  posted V ≤ 2n − 2 whenever at most 100 elements of A have three or more distinct prime factors, so
  g(n) ≤ 2n − 2 for 2 ≤ n ≤ 100. It uses the same idea as Theorem 5 here (match each such element's cofactor
  in Hall's sense, then repair the deferred prime powers), with a faster check. What is left of Result 1 that
  is not in other work is the range 101 ≤ n ≤ 140, at the weaker bound 2n.

**Update, 2026-11-26.** A literature search found several pieces of 2026 work on this problem that were not
known when the first versions of this report were written. Some results below were found independently but
are **not new**, and this version says so.

## Bottom line

There is no prize claim from this work. The exact question g(n) ≤ 2n for every n is still open; the asymptotic
question has a claimed Lean proof by someone else (see the update above). This work proves g(n) ≤ 2n in several
special cases:

- **g(n) ≤ 2n for every n ≤ 140.** More generally, V ≤ 2n whenever at most 140 elements of A have three or
  more distinct prime factors. This is computer-assisted: a proof reduces the question to a finite search,
  and the search was run in full. For n ≤ 100 it is **superseded** by DenisUkranian's g(n) ≤ 2n − 2 (5 December
  2026), found independently by a related method. For 101 ≤ n ≤ 140 no other source found claims g(n) ≤ 2n.
- **V ≤ 2n whenever L ≥ 8n³** (a short proof). This is **not new**: Haoyu Chen proved the same statement
  earlier (September 2026), and Ziming Wang claims the stronger threshold L ≥ 16n². It was found here
  independently.
- **Small n.** These are **not new either**, and are now superseded. Tripodo reports g(4) = 5 and g(5) = 6
  exactly, with Lean proofs, and White reports g(6) ≥ 8. DenisUkranian reports g(6) = 8 and g(7) = 9
  (computer-assisted). This report's own examples gave g(4) ≥ 5, g(5) ≥ 6 and g(6) ≥ 7. White's g(6) ≥ 8
  example was rebuilt and confirmed here with the same checker.
- **The Erdős–Surányi construction, counted exactly.** With ℓ ≥ 4 primes and the interval chosen in
  THEORY.md, it gives V = 2n − 2ℓ + 2.

[THEORY.md](THEORY.md) has the proofs. [PLAN.md](PLAN.md) has the plan of attack and the final status of each
part. [TRIAGE.md](TRIAGE.md) explains why this problem was picked from the 55 open prize problems.

## The problem

Take a set A of n distinct integers, each at least 2, and let L be the largest. Take any run I of L consecutive
integers. Choose a subset B of I, as small as possible, so that the product of the elements of A divides the
product of the elements of B. Call the smallest size V(A, I), and let g(n) be the largest value of V(A, I) over
all such A and I.

Erdős and Surányi asked: is g(n) ≤ (2 + o(1))n? Is even g(n) ≤ 2n?

- **Wording.** The problem page writes |B| = g(n). Its one forum comment points out that this must mean
  |B| ≤ g(n). Otherwise A = {2, …, n+1} with I = {1, …, n+1} would force g(n) ≤ n + 1, which contradicts the
  known lower bound. This report uses the ≤ reading.
- **Known before 2026.** g(n) ≥ (2 − o(1))n (Erdős–Surányi 1959, using A = {p_i p_j : i ≠ j} for primes
  p₁ < … < p_ℓ with 2p₁² > p_ℓ²). Also g(2) = 2 (Gallai) and g(3) = 4 (Erdős–Surányi).
- **Known from 2026 work** (details and links in [Related work](#related-work); none of it was checked here).
  Upper bounds: g(n) ≤ 12n, formalised in Lean (Chen); 11n, 10n and about 8.83n are claimed but not
  formalised (Chen, Wang, Bergström). V ≤ 2n when L ≥ 8n³ (Chen) or, as claimed, L ≥ 16n² (Wang). Exact
  values g(4) = 5 and g(5) = 6 (Tripodo, Lean). Lower bounds: g(6) ≥ 8 and g(n) ≥ ⌊3n/2⌋ − 1 for n ≥ 4
  (White). Added 2026-12-06: g(n) ≤ (2 + ε)n for large n, in Lean (begcdn); g(n) ≤ 2n − 2 for n ≤ 100,
  g(6) = 8 and g(7) = 9, computer-assisted (DenisUkranian); g(n) ≤ 2n for n ≤ 24 (AlphaChad5000).
- **Prize.** Erdős offered "100 dollars or 1000 rupees", whichever is more, for a proof or a disproof. In 1992,
  1000 rupees was worth about $38.60, so the prize is $100.

## Results

| # | Result | How it is established | In THEORY.md |
|---|---|---|---|
| 1 | V ≤ 2n if at most 140 elements of A have three or more distinct prime factors. So g(n) ≤ 2n for n ≤ 140 (superseded for n ≤ 100 by DenisUkranian's 2n − 2) | proof + exhaustive computer search | Theorem 5 |
| 2 | V ≤ 2n if L ≥ 8n³ (proved earlier by Chen; Wang claims L ≥ 16n²) | proof | Theorem 4 |
| 3 | V ≤ 2n if L ≤ 2n, or if no element of A has three distinct prime factors | short proofs | Lemmas 1 and 2 |
| 4 | g(4) ≥ 5, g(5) ≥ 6, g(6) ≥ 7 (superseded: g(4) = 5 and g(5) = 6 by Tripodo, g(6) ≥ 8 by White) | explicit examples, each checked two independent ways | Lower bounds |
| 5 | The Erdős–Surányi construction gives exactly V = 2n − 2ℓ + 2 (ℓ ≥ 4 primes, interval as chosen there) | proof + solver check for ℓ = 3 to 7 | Lower bounds |

**What is new.** The literature was searched on 2026-11-26 (web search, the GitHub repositories and Zenodo
records below, and one survey issue). The search was partial: erdosproblems.com refuses automated reading, so
its forum thread was not re-read, and none of the other work was checked in detail.

- **Result 1 is only partly new** (re-checked 2026-12-06). It appeared new on 2026-11-26. Since then
  DenisUkranian posted g(n) ≤ 2n − 2 for n ≤ 100, and more generally whenever at most 100 elements have more
  than two prime factors. Their method is the same in outline: give each such element's cofactor its own
  multiple by Hall's theorem, then repair the deferred prime powers. Their check splits interval lengths into
  blocks and is much faster than the clique search here. What remains new here is n from 101 to 140, at the
  bound 2n, and an independent check, by a different search, of the n ≤ 100 range at the bound 2n.
- **Result 2 is not new.** Chen proved it first, as a Lean theorem. It was found here without knowing that.
- **Result 4 is not new**, and is superseded, as the table says.
- Result 3 is elementary. Result 5 recounts a known construction: the page gives (2 − o(1))n, and this pins
  down the exact value for one choice of interval.

## Related work

These are the authors' own claims. Except where stated, none was checked here.

Found on 2026-12-06:

- **begcdn, with OpenAI Codex**, [begcdn/erdos-708](https://github.com/begcdn/erdos-708) (29 November 2026).
  - Claims g(n) ≤ (2 + ε)n for every ε > 0 and all sufficiently large n: the asymptotic question Erdős
    offered the prize for.
  - The whole proof is in Lean 4 with Mathlib. Checked here, by reading only: the top-level statement
    (PrizeStatement.lean) matches the problem (B ⊆ I, |B| ≤ k, positive intervals). The repository's public
    CI run built every module, and its log shows the main theorem depending only on propext,
    Classical.choice and Quot.sound. Lean was not run here.
  - Submitted to the LeftToSolve catalogue (lefttosolve2/open-math-agents pull requests 27059 and 61290,
    both still open). No human review is recorded.
- **DenisUkranian**, [DenisUkranian/erdos-708-research](https://github.com/DenisUkranian/erdos-708-research)
  (updated 5 December 2026).
  - V ≤ 2n − 2 if max A ≤ 2400 or n ≤ 100, for every interval length and shift, and for any n when at most
    100 elements have more than two distinct prime factors. Written proof plus finite Hall certificates in
    Python; not in Lean.
  - g(n) ≤ 2n − 2 for n ≤ 43 and g(n) ≤ 2n − 5 for 9 ≤ n ≤ 53, by finite lifting.
  - g(6) = 8 and g(7) = 9, computer-assisted.
  - Lean proofs of V ≤ 2n when L ≤ 2n, when L ≥ 2n³, and when the average number of distinct prime factors
    is at most 2.
- **AlphaChad5000**, [AlphaChad5000/erdos-708](https://github.com/AlphaChad5000/erdos-708) (2 December 2026).
  Claims g(n) ≤ 2n for n ≤ 24, and the case of at most three prime factors. Marked AI-assisted and not checked
  by a human.

Found on 2026-11-26:

- **Haoyu Chen**, *Explicit upper bounds for the Erdős–Surányi function g(n)*, Zenodo
  [10.5281/zenodo.22267395](https://doi.org/10.5281/zenodo.22267395) (v14, 8 September 2026), and the code at
  [chy4pro/erdos-708-explicit-upper-bounds](https://github.com/chy4pro/erdos-708-explicit-upper-bounds).
  - g(n) ≤ 12n, with a Lean proof (earlier versions gave 81n, 33n and 19n).
  - 11n, with an AI-only review and no formal proof.
  - V ≤ 2n when max A ≥ 8n³, the same as Theorem 4 here.
  - g(4) ≥ 5 and g(5) ≥ 6.
  - The method is LP duality over a "hinge inequality", and Chen shows this route cannot reach below 4n.
- **Ziming Wang**, [science-prince/erdos-708-interval-divisor-covers](https://github.com/science-prince/erdos-708-interval-divisor-covers)
  (October 2026).
  - Claims g(n) ≤ 10n and g(n) ≤ 8.83n + O(n/log n), building on Chen.
  - An appendix claims V ≤ 2n when max A ≥ 16n², and V ≤ 3n when max A ≥ 9n². It uses Hall's condition
    with Cauchy–Schwarz, which is close in spirit to the approach here.
- **C. Bergström**, on Zenodo and aiXiv. Claims g(n) ≤ (56501/6400 + o(1))n ≈ 8.83n, and gives an example with
  five primes where a naive reduction to two prime factors fails.
- **John Tripodo**, [g(4) = 5 and g(5) = 6](https://hexagonmath.org/pdf/2611.00694v1) (19 November 2026), with
  Lean code at [jjtripodo-lgtm/erdos-708-g4-g5](https://github.com/jjtripodo-lgtm/erdos-708-g4-g5). It also
  notes that the |B| = g(n) reading breaks down at n = 6, and calls g(6) the natural next case.
- **Patrick White, with Claude**, [erdosproblemaday.com](https://erdosproblemaday.com) (12 November 2026).
  - Checks Chen's 12n.
  - Gives a family with A = {wᵢq_u, wᵢq_v} that yields g(n) ≥ ⌊3n/2⌋ − 1 for n ≥ 4.
  - Shows g(6) ≥ 8, using the primes 53, 59 and 61 with the primes 67 and 71.
  - Every element of that family has two prime factors, so Lemma 2 here already gives V ≤ 2n for it. There
    is no conflict.
- **Formal statement**: [google-deepmind/formal-conjectures](https://github.com/google-deepmind/formal-conjectures)
  pull request 4388.
- **Survey**: [1337isnot1337/solved-conjectures issue 233](https://github.com/1337isnot1337/solved-conjectures/issues/233)
  (21 November 2026), which lists all of the above and says the full problem is unresolved.

## How the main proof works

1. **Components.** Split each a ∈ A into its prime-power components, for example 360 = 8 · 9 · 5. Let A₃ be
   the elements with at least three components.
2. **A cheap way to cover A.** Suppose each a ∈ A₃ can be given its own element y_a of I, divisible by all
   components of a but one. Then a costs at most two elements of B: y_a, plus one element for the missing
   component. Elements with at most two components cost at most two anyway. Elements that share a prime are
   handled together, using the fact that the multiples of p, p², p³, … in I are nested (Lemma 2 and
   Corollary 3). In total, V ≤ 2n.
3. **Hall's theorem.** Such elements y_a exist unless some set T of t elements of A₃ has fewer than t usable
   elements of I between them. Call such a T a *violator*.
4. **A finite list.** Every a in a violator of size t satisfies Σ(q − 1) ≤ t − 2, where q runs over the
   components of a. That leaves a finite list of candidates. For t = 140 it has 121868 integers.
5. **Exact tests.** For each candidate, and for each pair of candidates, the program computes exactly how
   long I can be while still having too few usable elements. These tests stay true when L is lowered to
   max T, so it is enough to check that one value of L.
6. **Cliques.** A violator would be t candidates that pass all the single and pair tests together, that is,
   a clique of size t in a graph. For every t ≤ 94 the largest such clique has fewer than t vertices, so the
   pair tests alone rule out a violator. From t = 95 on they do not: at t = 95 there is a clique of exactly
   95 candidates.
7. **Union bounds.** For t = 95 to 140 the program also bounds from below how many usable elements a whole
   group of candidates must have. The bounds are inclusion–exclusion counts, cut down so that each one is a
   proven inequality (Lemma 5.3 in THEORY.md). The program searches the cliques by branch and bound, and drops
   a candidate as soon as a bound shows that the group would have at least t usable elements. Any group
   inside a violator has at most t − 1 usable elements, so no candidate of a violator is ever dropped. For
   every t from 95 to 140 the search never reached a clique of size t. So no violator of size ≤ 140 exists,
   and step 2 works whenever A₃ has at most 140 elements.

In C, the pair tests for all of t = 2 to 94 took about 4½ minutes of CPU time. The union bounds for t = 95 to
140 took about 15 hours in all (11 of them for t = 131 to 140): 36 seconds at t = 95, growing by about 1.1
times per step up to t = 130 and by about 1.16 times per step after that, to 119 minutes at t = 140. (The
first version, in Python, took about 2¼ hours for t = 2 to 66.)

## How it was checked

- The gap formula behind step 5 agrees with a brute-force count on 300 random cases.
- The candidate lists agree with a second, independently written enumeration for every t ≤ 140.
- Inside every run, each single test is checked against an independent lower bound. That bound was itself
  tested against brute-force counts on 3000 random cases.
- Every pair test was computed exactly. No approximation or fallback was used.
- The C program prints exactly the same results as the Python program for every t from 2 to 66.
- Eight self-tests compare the C code with brute force, with Python versions and with networkx: the pair
  gaps, the interval counts, the union bounds (on 881 random cases, 322 of them tight) and the whole search.
- At the first level of each search, the pair tests already show that dropping a candidate would be wrong.
  The program asserts that nothing is dropped there, and the assertion held at every center for every t.
- *Control run.* With the union bounds switched off, the t = 95 search finds the clique of size 95. So the
  search does reach cliques of size t when nothing rules them out.
- *Real-data check.* For 600 random groups taken from the largest cliques, every union bound was at most the
  number of usable elements in an actual interval, found by local search and recounted with big integers.
  This can catch a wrong bound. It does not prove the bounds right; the proof in THEORY.md does that.
- The small-n examples were rebuilt from actual integers with the Chinese remainder theorem, checked with
  big-integer arithmetic, and re-solved by a separate integer-programming solver.
- The construction count was checked the same way for ℓ = 3 to 7.
- *Final re-run.* At the end, the C code was compiled again from source with the commands below. The pair-test
  library and the local search came out byte for byte the same. The exact solver did not: it had been compiled
  with other options (`-O3 -march=native`). It was rebuilt with the command below and checked again, on every
  small-n example and against the integer-programming solver on 300 random cases. Then every check above was
  run again on the final code, together with every C run behind the results: the pair tests for t = 2 to 110
  and the union bounds for t = 95 to 130. Every output with a stored copy in [results](results) matched it
  line for line, apart from the times, and every other check passed again. The Python runs for t = 2 to 66
  (about 2¼ hours) were not repeated; the C program still gives exactly their results. The union-bound runs
  for t = 131 to 140 came after this re-run, with the same code, and were not repeated.

These checks test the code. They do not replace a human reading the proofs in [THEORY.md](THEORY.md).

## Where it stops

- **The old extrapolation was wrong.** An earlier version of this report used the data up to t = 66 to guess
  that the pair tests would stop being enough somewhere around t ≈ 130 to 200. They stopped at t = 95: after
  t = 66 the largest clique grew much faster than before. The union bounds of step 7 then carried the search
  to t = 140.
- **Going further costs more.** Each further t now costs about 1.16 times as much as the one before, up from
  about 1.12 times for t = 120 to 130 (t = 140 took 119 minutes of CPU time and about 2 GB of memory). It is not
  known at what t the union bounds stop being enough.
- **The full problem needs an argument for every t.** The *SDR conjecture* in THEORY.md says that the
  elements y_a of step 2 always exist. It would give g(n) ≤ 2n for all n. If it fails for some A, that is not
  a counterexample to g(n) ≤ 2n. It only means this method does not cover that A.
- **(2 + o(1))n** would follow if the y_a could be chosen for all but o(n log log n / log n) elements of A₃.
  That is not proved.
- **Any counterexample** to g(n) ≤ 2n must have n ≥ 141, more than 140 elements with three or more distinct
  prime factors, and 2n < L < 8n³ (2n < L < 16n² if Wang's appendix is right).
- **Next steps:** a proof of the SDR conjecture, which would settle g(n) ≤ 2n for every n. Short of that,
  stronger union bounds, or more computer time, would push the search past t = 140. DenisUkranian's check,
  which splits interval lengths into blocks instead of searching for cliques, looks like the cheaper way to go further.

## Reproducing the results

Run these from the [code](code) folder next to this report. You need Python 3 with numpy, scipy and networkx,
and a C compiler. The runs here used Python 3.9.6, numpy 2.0.2, scipy 1.13.1, networkx 3.2.1 and Apple
clang 21. Times were measured with up to 12 runs sharing one machine.

| Command | What it checks | Time |
|---|---|---|
| `clang -O2 -o minb minb.c` | builds the exact solver (used by `small_n.py` and `verify.py random`) | seconds |
| `clang -O2 -shared -fPIC -o pairgap.so pairgap.c search.c` | builds the C part of `pair_hall_fast.py` | seconds |
| `clang -O2 -o fu_ls fu_ls.c` | builds the local search used by `realcheck.py` | seconds |
| `python3 pair_hall.py test 300 1` | the gap formula, against brute force | 10 s |
| `python3 greedy_n1.py test 3000 1` | the independent lower bound, against brute force | 2 s |
| `python3 check_cands.py 2 140` | the candidate lists, against a second enumeration | 6 s |
| `python3 pair_hall_fast.py test 300 1` | the eight self-tests of the C code | 17 s |
| `python3 verify.py lines ../results/small_n_hub.txt` | every small-n example | under 1 s |
| `python3 verify.py lines ../results/small_n_k23_white.txt` | White's g(6) ≥ 8 example, rebuilt here | under 1 s |
| `python3 verify.py random 300 1` | the exact solver, against the integer-programming solver on 300 random cases | 2 s |
| `python3 es_hub.py 53 59 61 67 71` | the construction count, here for ℓ = 5 | under 1 s |
| `python3 pair_hall.py 2 56` | Theorem 5 for t = 2 to 56 (Python, the first version) | 10 min |
| `python3 pair_hall.py T T`, for each T from 57 to 66 | Theorem 5 for one t (these can run in parallel) | 4 to 26 min each |
| `python3 pair_hall_fast.py 2 94` | Theorem 5 for t = 2 to 94, pair tests only (C) | about 5 min |
| `python3 compare_fast.py ../results` | the C results equal the Python results for t = 2 to 66 | under 1 s |
| `python3 pair_hall_fast.py T T lb`, for each T from 95 to 140 | Theorem 5 for one t, with the union bounds (these can run in parallel) | 36 s to 119 min each |
| `python3 pair_hall_fast.py 95 95 lboff` | the control run, with the union bounds off | 2 s |
| `python3 realcheck.py ../results/pair_hall_fast.txt 100 20000 2 95 98 101 104 107 110` | the union bounds, against actual intervals | 8 min |

Each `pair_hall.py` or `pair_hall_fast.py` run prints one line per t on standard output, like the files in
[results](results), and its statistics on standard error. For the construction
check, these prime sets cover ℓ = 3 to 7: `53 59 61`, `53 59 61 67`, `53 59 61 67 71`,
`53 59 61 67 71 73` and `101 103 107 109 113 127 131`. The heuristic search that found the small-n examples
is `small_n.py` (usage in its docstring, logs in `results/log_graph_*.txt`).

## Files

| File | Contents |
|---|---|
| [THEORY.md](THEORY.md) | Every statement and proof, the data for Theorem 5, and approaches that did not work |
| [PLAN.md](PLAN.md) | The plan of attack and the final status of each subproblem |
| [TRIAGE.md](TRIAGE.md) | Review of the 55 open prize problems, and why #708 was chosen |
| [code/pair_hall.py](code/pair_hall.py) | Theorem 5: exact single and pair gaps, and the clique search |
| [code/pair_hall_fast.py](code/pair_hall_fast.py) | Theorem 5 again, with the inner loops in C: the pair tests, the union-bound search for t = 95 to 140, the control run and the self-tests |
| [code/pairgap.c](code/pairgap.c), [code/search.c](code/search.c) | The C part: exact pair gaps, the clique search and the union bounds |
| [code/compare_fast.py](code/compare_fast.py) | Checks that the C and Python versions give the same results for t ≤ 66 |
| [code/realcheck.py](code/realcheck.py), [code/fu_drive.py](code/fu_drive.py), [code/fu_ls.c](code/fu_ls.c) | The real-data check of the union bounds, and its local search for intervals with few usable elements |
| [code/greedy_n1.py](code/greedy_n1.py) | Candidate lists, and the independent lower bound used as a check |
| [code/check_cands.py](code/check_cands.py) | A second, independent enumeration of the candidate lists |
| [code/minb.c](code/minb.c) | Exact solver for V(A, I), plus searches over intervals |
| [code/verify.py](code/verify.py) | Independent checker: Chinese remainder theorem, big integers, integer programming |
| [code/small_n.py](code/small_n.py) | Heuristic search for large V at small n |
| [code/es_hub.py](code/es_hub.py) | Check of the Erdős–Surányi construction count |
| [code/greedy_n0.py](code/greedy_n0.py), [code/rmatch.py](code/rmatch.py) | Earlier experiments. Their docstrings use older names for the theorems |
| [results](results) | Output of every run used above |
