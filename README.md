# Erdős Problem #708: g(n) ≤ 2n when at most 140 elements have three or more prime factors

This is partial, computer-assisted progress on [Erdős Problem #708](https://www.erdosproblems.com/708). It is
**not a solution**, and **nobody has reviewed it yet**.

> **AI disclosure.** Claude, an AI assistant made by Anthropic, did nearly all of this work: the proofs, the
> code, the runs and the write-up. VividhDesign directed it and is publishing it. Nobody has checked the
> proofs independently. Please treat everything here as a claim to be checked.

## The problem

Take a set A of n distinct integers, each at least 2, and let L be the largest. Take any interval I of L
consecutive integers. Let V(A, I) be the size of the smallest B ⊆ I such that the product of A divides the
product of B, and let g(n) be the largest value of V(A, I). Erdős and Surányi asked whether
g(n) ≤ (2 + o(1))n, and whether even g(n) ≤ 2n.

## Main result

**Theorem.** If at most 140 elements of A have three or more distinct prime factors, then V(A, I) ≤ 2n for
every run I of max A consecutive integers, wherever it starts. A longer run contains such a run, so the
bound holds there too. In particular, g(n) ≤ 2n for every n ≤ 140.

The proof has two parts:

- **A written part** ([THEORY.md](THEORY.md), Theorem 5). It reduces the theorem to Hall's condition for
  certain sets of multiples in I, one set for each element with three or more prime factors.
- **An exhaustive computer search.** It shows that no set of at most 140 such elements breaks Hall's condition:
  - pair tests settle sizes t ≤ 94;
  - proven union bounds (Lemma 5.3) with branch and bound settle 95 ≤ t ≤ 140.

  The searches took about 15 CPU hours in all and were run on 22–23 November 2026.
  [REPORT.md](REPORT.md) lists how the code was checked.

## How this relates to other work (as of 6 December 2026)

- **Superseded for n ≤ 100.** [DenisUkranian/erdos-708-research](https://github.com/DenisUkranian/erdos-708-research)
  (5 December 2026) proves V ≤ 2n − 2 whenever at most 100 elements have more than two distinct prime factors.
  - Their method is the same in outline: defer a prime power of each element, match the cofactors by Hall's
    theorem, then repair the deferred powers. Their check is faster and their bound stronger.
  - The search here was done independently and works differently (a clique search, not block-wise Hall
    certificates). For n ≤ 100 it is an independent cross-check at the weaker bound 2n.
  - **What is new here is 101 ≤ n ≤ 140.**
- **The asymptotic question.** [begcdn/erdos-708](https://github.com/begcdn/erdos-708) (29 November 2026)
  claims g(n) ≤ (2 + ε)n for all large n, with a Lean proof.
- **Long intervals.** Theorem 4 here (V ≤ 2n when L ≥ 8n³) was proved earlier by Haoyu Chen
  ([Zenodo 10.5281/zenodo.22267395](https://doi.org/10.5281/zenodo.22267395)). It was found here independently.
  Chen also proved g(n) ≤ 12n in Lean.
- **Small n.** John Tripodo proved g(4) = 5 and g(5) = 6 in Lean. Patrick White gave g(6) ≥ 8 and
  g(n) ≥ ⌊3n/2⌋ − 1; White's g(6) example was rebuilt and checked here
  ([results/small_n_k23_white.txt](results/small_n_k23_white.txt)).
- More work, with links, is listed in [REPORT.md, Related work](REPORT.md#related-work). These are the
  authors' own claims. They were not checked here, except where REPORT.md says so.

## Contents

| Path | Contents |
|---|---|
| [REPORT.md](REPORT.md) | Summary, how the proof works, how it was checked, how to reproduce it, related work |
| [THEORY.md](THEORY.md) | Every statement and proof, and the data for the search |
| [PLAN.md](PLAN.md), [TRIAGE.md](TRIAGE.md) | The plan of attack, and why #708 was picked from the open prize problems |
| [code](code) | Python and C sources. The build commands are in REPORT.md |
| [results](results) | Output of every run used |

## Reproducing

You need Python 3 with numpy, scipy and networkx, and a C compiler. The table in
[REPORT.md, Reproducing the results](REPORT.md#reproducing-the-results) gives every command:

- **Quick checks** take seconds each.
- **The full search** for t = 95 to 140 takes about 15 CPU hours. The runs for different t can go in parallel.

## License

The code is under the MIT License ([LICENSE](LICENSE)). The text is under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
