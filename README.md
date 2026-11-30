# Erdős Problem #132 for eleven points

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24697475.svg)](https://doi.org/10.5281/zenodo.24697475)

**Claim.** Every set of 11 points in the plane has at least two distinct distances that each occur
at least once and at most 11 times.

This is the case n = 11 of the first question of [Erdős Problem #132](https://www.erdosproblems.com/132)
("Let A ⊂ ℝ² be a set of n points. Must there be two distances which occur at least once but
between at most n pairs of points?"). Hopf and Pannwitz showed that the diameter is always such a
distance; the question is whether there is a second one. Among 5 ≤ n ≤ 14, the record of the problem at
erdosproblems.ai listed every order except n = 11 as excluded; for n = 11 the existing argument depends on
Wei's 2011 classification of 11-point five-distance sets, several of whose proofs were omitted from
the paper. **This proof does not use
Wei's papers.**

Status: a computer-assisted proof, with all computations exact and reproducible. It has **not**
been refereed and has **not** been formalised in a proof assistant. The full argument is in
[`note/erdos132-n11.md`](note/erdos132-n11.md).

## The proof in five lines

1. *Reduction.* A counterexample has exactly 5 distances, the diameter occurs at most 7 times, and
   every 10-point subset keeps all 5 distances. Split by t, the smallest vertex cover number of the
   five distance graphs.
2. *t = 2:* a 9-point four-distance subset, one of the four classified by Erdős–Fishburn (1996).
   All 2-point extensions keeping 5 distances are computed exactly in cyclotomic fields: none is a
   counterexample.
3. *t = 3:* an 8-point four-distance subset. These sets are classified here by computer (15
   similarity classes; the same list as Shinohara 2008, which is no longer needed). All 3-point
   extensions: 128, each similar to one of Wei's three lattice sets, none a counterexample.
4. *t ≥ 4, diameter graph a 7-cycle:* the seven diameter endpoints form a regular heptagon (exact
   Gröbner and algebraic-number computation over 73 angle patterns), and no 4 points can be added.
5. *t ≥ 4, diameter graph a forest:* four crossing diameters span an octagon; Gröbner eliminations
   over 54,684 hexagon colourings and 13 octagon colourings leave only pieces of regular 10- and
   11-gons, which complete only to the regular 11-gon, not a counterexample.

## Reproducing

Requirements:

* Python ≥ 3.10 with [python-flint](https://pypi.org/project/python-flint/) (`pip install python-flint`);
  tested with Python 3.15.1 and python-flint 0.9.0;
* [SageMath](https://www.sagemath.org/) (tested with 10.10), which provides Singular (tested 4.4.1).

```
./reproduce.sh            # or: PY=python3 SAGE=sage SAGE_PYTHON="sage -python" ./reproduce.sh /path/to/empty/dir
```

`SAGE_PYTHON` must be a Python that can `import sage.all` (for a conda-forge SageMath, the
environment's `python`); `SINGULAR` defaults to `Singular` on the PATH. The script copies `code/` into a
fresh directory, runs every computation (the proof, the classification of the 8-point four-distance
sets and all re-checks), checks the conclusions
themselves (no counterexample, no surviving family, the stated counts, no disagreement between the
independent implementations), masks run times in the outputs, and compares each result file with
[`expected/SHA256SUMS`](expected/SHA256SUMS). It ends with `REPRODUCTION OK` and prints the
conclusions of each branch. Wall time: 32–34 minutes on a shared
18-core Apple-silicon machine, two processes at a time (set `JOBS=1` for one). Every process runs under `nice`.

Hashes depend on exact output formatting, so a different SageMath or Singular version may change
a hash without changing a result; in that case compare the conclusions printed at the end and the
files in `expected/` by eye.

## What is trusted

* Hopf–Pannwitz (1934): the diameter of n points occurs at most n times.
* Erdős–Fishburn, Discrete Math. 160 (1996), Theorem 1: g(1) = 3, g(2) = 5, g(3) = 7, g(4) = 9, and
  every 9-point four-distance set is similar to R₉ or one of the three configurations of their Fig. 1
  (the count as restated in Shinohara 2008, Theorem 1.1(a)). The parts of it used here are also
  re-derived by the computation described below (no 8-point set with at most three distances, no
  10-point set with at most four, the four 9-point classes); the theorem stays the cited source.
* SageMath and Singular (Gröbner bases over ℚ, minimal associated primes, exact algebraic numbers)
  and python-flint (cyclotomic field arithmetic). Every branch was recomputed by a second,
  separately written implementation (`code/checks/`), and the Gröbner decisions were repeated with a
  second algorithm and variable order.

**No longer trusted: Shinohara 2008.** The t = 3 branch used to rest on Shinohara, Discrete Math. 308
(2008), Theorem 1.2(a) (every 8-point four-distance set is similar to R₈, R₇⁺, the configuration of his
Fig. 1(e), or an 8-point subset of a 9-point four-distance set). It now rests on a computer
classification (`code/E84/`, Section 4A of the note): all edge 4-colourings of K₆ up to symmetry
(67,685, checked against Burnside's lemma) are tested for a planar realisation by Gröbner bases, the
survivors are extended point by point to 8 points, and the 14 surviving colourings are solved
exactly. Result: 15 similarity classes, exactly the 39 bases used for t = 3, and the same list as
Shinohara's. Continued to 9 and 10 points, the same computation gives exactly Erdős–Fishburn's four
9-point four-distance sets and no 10-point one. A second, separately written implementation
(`code/checks/E84_cm/`: Cayley–Menger determinants in SageMath, brute-force canonical forms) finds
the same survivors at every level, and every rejected colouring is confirmed once more by FLINT's
Gröbner engine (python-flint), so this step does not depend on Singular alone. Shinohara's theorem
stays in the note as a cross-check.

The explicit models are matched to the classes of Erdős–Fishburn's theorem (and, as a cross-check,
Shinohara's) by their multiplicity vectors alone (`code/A_B1/models_check.py`), so the figures in
those papers are never needed.

## Layout

| folder | what |
|---|---|
| `note/` | the mathematical note (Markdown) |
| `code/A_B1/` | t = 2 and t = 3: models, exact extension search in ℚ(ζ_N) |
| `code/E84/` | classification of the planar 8-point sets with at most four distances (input of t = 3), continued to 9 and 10 points |
| `code/B2cyc/` | t ≥ 4 with a 7-cycle diameter graph: heptagon classification, extensions of R₇ |
| `code/B2for/` | t ≥ 4 with a forest diameter graph: hexagons, octagons, completion, re-checks, controls |
| `code/checks/` | independent re-implementations: Sage version of t = 2, 3; second heptagon model; Gram-matrix (Singular) version of the hexagon stage; second classification of the 8-point four-distance sets (`E84_cm`) |
| `expected/` | hashes of all result files and the result files themselves |
| `reproduce.sh` | runs everything |

## Prior work and credit

Erdős and Pach (the question, Combinatorica 1990); Erdős–Fishburn (n = 5, 6, and the classifications used
here); Hopf–Pannwitz; Shinohara (8-point
four-distance sets, whose list our computation reproduces); Clemen–Dumitrescu–Liu (convex position); Zeraoulia (n = 7); Marchetto (n = 7–10
and 13 unconditionally, n = 11 and 12 conditionally on Wei's classification, and an independent
check of its lattice part); ienjoymath (n = 7–10 and 13) and Beller (n = 8), found independently;
Wei (classifications of 10- and 11-point five-distance sets, whose
output this computation recovers in its branches); Lyfar (certificates for the omitted steps of
Wei's proofs); Plasma (a public record of the problem, whose research notes exclude n = 12–14 and
which listed n = 11 as the one open order below 15). References are in the note.

## How this was made

The argument, the code and the note were produced by an AI agent pipeline directed by Jon Radoff:
Claude Code (Anthropic) did the mathematics and the computations, with separate agent instances
writing the independent re-checks; OpenAI's Codex and Google's Gemini reviewed the written argument
and code as blind adversarial referees. Jon Radoff is responsible for the result. Please report
errors as issues on this repository.

## Licences

Code and data are under the MIT License, © 2026 Metavert LLC (`LICENSE`). The note is © 2026 Jon Radoff under CC BY 4.0 (`LICENSE-note.md`).

## Citation

Jon Radoff, *Two rare distances among eleven points in the plane: Erdős Problem #132 for n = 11*,
v1.0.0 (2026), Zenodo, doi:[10.5281/zenodo.24697475](https://doi.org/10.5281/zenodo.24697475) (all versions:
[10.5281/zenodo.24697474](https://doi.org/10.5281/zenodo.24697474)). See also `CITATION.cff`.
