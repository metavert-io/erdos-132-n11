# Expected results

`SHA256SUMS` lists the SHA-256 hash of every result file that `reproduce.sh` writes to
`WORKDIR/results/`; `results/` holds those files from the reference run, so a mismatch can be
inspected with `diff`. Run times are masked (`time X`, `Xs`) before hashing.

Reference run: SageMath 10.10, Singular 4.4.1, Python 3.15.1 with python-flint 0.9.0, macOS (Apple
silicon). Another version of SageMath or Singular may print the same mathematical result in a
different form (for example the order of generators of an ideal) and so change a hash; the
semantic checks in `reproduce.sh` (no counterexample, no surviving family, the stated counts, no
disagreement between the independent implementations) do not depend on formatting.

| result file | what it shows |
|---|---|
| `A_models.txt` | the explicit models represent the classes of Erdős–Fishburn Thm 1 (and, as a cross-check, of Shinohara Thm 1.2(a)) |
| `A_branchA.txt`, `A_checkA.txt` | Branch A: 9 extensions, all similar to W1, no counterexample |
| `B1_branchB1.txt` | Branch B1: 128 extensions, all similar to W1, W2 or W3, no counterexample |
| `E84_l6_orbits.txt`, `E84_l6_orbits.json` | the 67,685 orbits of edge 4-colourings of K6 (scan = Burnside count) and their codes |
| `E84_L6_decisions.txt` | one line per level-6 orbit: its code and its decision (T two-circle rule, P0 minors, P1 after a saturation, S survivor with its ideal) |
| `E84_L6_collect.txt`, `E84_L6_surv.json` | level 6: two-circle rule and Gröbner test; 111 survivors (with their ideals) |
| `E84_L7_*`, `E84_L8_*`, `E84_L9_*` | joins to 7, 8, 9 points and their tests: 36, 14, 4 survivors |
| `E84_final8.txt` | the 14 eight-point survivors solved exactly: 22 realisations, 15 similarity classes = the 39 bases of Branch B1 |
| `E84_final9.txt`, `E84_L10_join.txt`, `E84_L10_cand.json` | 9 points: exactly Erdős–Fishburn's four classes; 10 points: no candidate |
| `E84_controls.txt` | positive controls: all ≤ 4-distance subsets of 75 known sets are among the survivors |
| `E84_tc_check.txt` | the two-circle rule only saves time: everything it rejects is also rejected by the Gröbner test |
| `B2cyc_step1a.txt` | heptagons with at most 4 values: only R7 (main method) |
| `B2cyc_step1u_k123.txt`, `B2cyc_step1h_two_k4.txt` | the same by two further methods (k ≤ 3; k = 4) |
| `B2cyc_ext.txt` | no 2, 3 or 4 points can be added to R7 |
| `B2cyc_ctl_bound5_k123.txt` | positive control: with 5 values the search finds R7 and 8 other heptagons |
| `B2for_f1_*.txt`, `B2for_f1_*.json[l]` | hexagons: 645,755 colourings, 54,684 orbits, 547 Gröbner survivors, 98 kept |
| `B2for_f2_*` | octagons: 13 orbits, 7 Gröbner survivors |
| `B2for_f3.txt` | completion: only R11 (not a counterexample) |
| `B2for_relaxed_*` | octagon stage without the hexagon realisation filter: same octagons, same completion |
| `B2for_f1_recheck_*.txt`, `B2for_f2_recheck.txt` | every prune decision again (slimgb, another variable order): 0 mismatches |
| `B2for_control_*.txt` | regular-polygon positive controls |
| `check_A.txt`, `check_B1.txt` | Branches A and B1 by separate Sage code |
| `check_B2cyc_*.txt` | heptagons and R7 extension by a separate implementation |
| `check_B2for_enum.txt` | separate re-enumeration of the hexagon colourings: same orbit set |
| `check_B2for_sing_*.txt`, `check_B2for_compare.txt` | hexagon stage by a Gram-matrix formulation in plain Singular: identical decisions |
| `check_E84_*.txt` | the 8-point classification by a second implementation (augmentation, brute-force canonical forms, Cayley–Menger test in Sage): same survivors at every level, same 15 classes, same four 9-point classes |
| `check_E84_flint.txt` | every rejected colouring of levels 6–9 confirmed by FLINT's Gröbner engine (a nonzero integer constant in the ideal), independent of Singular |
