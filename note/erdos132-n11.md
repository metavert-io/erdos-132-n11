---
title: "Two rare distances among eleven points in the plane: Erdős Problem #132 for n = 11"
author: "Jon Radoff"
date: "30 November 2026"
---

**Abstract.** Erdős and Pach asked whether every set of $n \ge 5$ points in the plane has two distinct
distances that each occur at least once and at most $n$ times (Erdős Problem #132, first question).
Among $5 \le n \le 14$, the public record of the problem at erdosproblems.ai lists every order
except $n = 11$ as excluded; for $n = 11$ the existing argument depends on Wei's classification of 11-point
five-distance sets (2011), several of whose proofs were omitted from publication. We give a proof for $n = 11$ that does not use Wei's papers. It reduces
a hypothetical counterexample to a set with exactly five distances, splits by the smallest vertex
cover of the five distance graphs, and closes each branch by exact computation: extensions of the
9-point four-distance sets (Erdős–Fishburn 1996) and of the 8-point four-distance sets, which we
classify by computer (the result agrees with Shinohara 2008, which is therefore no longer needed), in
cyclotomic fields, and, when every 8-point subset keeps all five distances, a structure theorem for
the diameter graph followed by Gröbner-basis eliminations over $\mathbb{Q}$. All computations are
exact, are reproduced by one script, and were checked by independent second implementations.
The proof is computer-assisted and has not been refereed or formalised. The work was carried out
by an AI agent pipeline under the author's direction (Section 9).

## 1. The result and its background

For a finite set $A\subset\mathbb{R}^2$ and a distance $d$ let $m(d)$ be the number of pairs of $A$ at
distance $d$. Call $d$ *rare* if $1 \le m(d) \le |A|$.

**Theorem.** Every set of 11 points in the plane has at least two rare distances.

*Background.* Erdős and Pach [EP90] asked whether every $n$-point set with $n \ge 5$ has two rare
distances, and whether their number must tend to infinity. See [Bl] for the problem page, which also
cites Erdős [Er84] for the belief that $n \ge 5$ suffices, and [EF95, Conjecture 4], which attributes the
first question to [EP90]. Hopf and Pannwitz [HP34] showed that the diameter is always rare. For $n = 4$ the answer is
no (a rhombus made of two unit equilateral triangles). Erdős and Fishburn proved the statement for
$n = 5, 6$ [EF95]. Clemen, Dumitrescu and Liu proved it for sets in convex position and for a
further class of sets defined in their paper [CDL25]. For small $n$ the decisive inputs are
the classifications of planar sets with few distinct distances: Erdős and Fishburn determined
$g(k)$, the largest size of a planar set with exactly $k$ distances, for $k \le 5$ and classified
the extremal sets for $k \le 4$ [EF96]; Shinohara classified the 8-point four-distance sets [Sh08];
Wei classified the 10- and 11-point five-distance sets [We11, We12]. Using these, Zeraoulia treated
$n = 7$ [Ze26], and Marchetto [Ma26] proved $n = 7, 8, 9, 10, 13$ unconditionally and $n = 11, 12$
conditionally on Wei's classification $E_{11}(5)$ [We11, Thm 13], noting that its non-lattice part
rests on proofs omitted from the paper; he re-derived the triangular-lattice part. ienjoymath [Ie26]
($n = 7, 8, 9, 10, 13$) and Beller [Be26] ($n = 8$) later posted independent proofs of some of these
cases. Lyfar [Ly26]
posted certificates intended to fill the omitted steps of Wei's chain; they are unreviewed, and the
repository's own sub-documents describe parts of the chain as still conditional. Plasma's public
record of the problem [Pl26] (16 November 2026) lists orders 5–10 and 12–14 as excluded, the last three
by its own research notes (order 12 without Wei's eleven-point classification), and order 11 as the one
order below 15 that remained open.

The proof below uses none of [We11], [We12] or Wei–Li–Cong–Gao [WLCG14], and it does not use
Shinohara's classification [Sh08] either: it re-derives the 8-point four-distance sets by computation
(Section 4A). Its trusted inputs are listed in Section 8.

*Notation.* $D(A)$ is the set of distances of $A$; for $d \in D(A)$, $G_d$ is the graph on $A$ whose
edges are the pairs at distance $d$; $D = \operatorname{diam} A$ and $G_D$ is the *diameter graph*;
$\tau$ and $\nu$ are the vertex cover and matching numbers. $R_n$ is the vertex set of a regular
$n$-gon and $R_n^+$ adds its centre. "Similar" allows reflections. Multiplicity vectors list
$m(d)$ by increasing $d$.

## 2. Reduction

Let $A$ be an 11-point set with at most one rare distance.

**Lemma 2.1.** $|D(A)| = 5$; the diameter is the only rare distance; every other class has at least
12 pairs; $m(D) \le 7$.

*Proof.* $m(D) \le 11$ [HP34], so $D$ is the rare distance and the other classes have $\ge 12$
pairs. With $k$ distances, $55 \ge 1 + 12(k-1)$, so $k \le 5$; and $k \ge 5$ since $g(1), \dots, g(4)
\le 9 < 11$ [EF96]. Then $m(D) = 55 - (\text{four classes} \ge 12) \le 7$. $\square$

**Lemma 2.2.** Deleting a set $T \subset A$ removes the class $d$ exactly when $T$ is a vertex cover of
$G_d$. Every 10-point subset of $A$ keeps all five distances (it has at least five, as $g(k) \le 9$
for $k \le 4$), so $\tau(G_d) \ge 2$ for every $d$. Every 9- or 8-point subset has at least four
distances ($g(k) \le 7$ for $k \le 3$).

Let $t = \min_d \tau(G_d) \ge 2$. We split into three exhaustive branches.

* **Branch A ($t = 2$).** Deleting a 2-cover of some class leaves a 9-point set with exactly four
  distances.
* **Branch B1 ($t = 3$).** Deleting a 3-cover leaves an 8-point set with exactly four distances.
* **Branch B2 ($t \ge 4$).** Every 8-point subset of $A$ keeps all five distances; in particular
  $\tau(G_D) \ge 4$.

In Branches A and B1 write $A = S \cup T$ with $|D(S)| = 4$. Since $D(S) \subseteq D(A)$ and
$|D(A)| = 5$, $D(A) = D(S) \cup \{\delta\}$: every point of $T$ has at most one distance to $S$
outside $D(S)$, and all such new distances, including those inside $T$, equal $\delta$.

## 3. The extension lemma

**Lemma 3.1.** Let $S \subset \mathbb{C}$ be finite and contained in a subfield $K$ closed under
complex conjugation. Let $\lambda$ be the largest number of collinear points of $S$, let $r \ge 1$
and $|S| - \lambda \ge 2r+1$. If $x \notin S$ has at most $r$ distinct squared distances to $S$ that are
not squared distances of $S$, then either (i) $x$ is the unique solution of
$|x-p_i|^2 - |x-p_0|^2 = \rho_i - \rho_0$ ($i = 1,2$) for some non-collinear $p_0, p_1, p_2 \in S$ and
squared distances $\rho_i$ of $S$, or (ii) $x$ is the circumcentre of three points of $S$. In both
cases $x \in K$.

*Proof.* If the points of $S$ at old squared distances from $x$ contain a non-collinear triple, (i)
holds. Otherwise they lie on a line, so at least $|S| - \lambda \ge 2r+1$ points of $S$ are at new
distances from $x$; some new value is shared by three of them, which are concyclic about $x$. $\square$

So all candidates for a new point are produced by finitely many exact linear solves over $K$ and
circumcentres, each then tested exactly against all of $S$.

## 4. Branches A and B1

*Models.* $R_9 \subset \mathbb{Q}(\zeta_9)$; two subsets $T_1, T_2$ of the triangular lattice
$\subset \mathbb{Q}(\zeta_6)$; and $C = \{a\omega^j : a \in \{1, 1+\sqrt3, -(2+\sqrt3)\},\ j = 0,1,2\}
\subset \mathbb{Q}(\zeta_{12})$, $\omega = e^{2\pi i/3}$. Each is a 9-point four-distance set, with
multiplicity vectors $(16,9,7,4)$, $(15,9,6,6)$, $(6,18,6,6)$, $(9,9,9,9)$. These differ, so the four
models are pairwise non-similar. [EF96, Thm 1] says that a 9-point four-distance set is $R_9$ or one of
the configurations drawn at the top of their Fig. 1, which are three (as restated in [Sh08, Thm
1.1(a)]: "$R_9$ or one of the three configurations given in Figs. 1(a)–(c)"); so there are at most four
similarity classes, and the models represent them one-to-one. No reading of the figures is needed.

For Branch B1 take the 39 bases $R_8 \subset \mathbb{Q}(\zeta_8)$, $R_7^+ \subset \mathbb{Q}(\zeta_7)$,
$Q$ = the unit square with an equilateral triangle erected outward on each side
($\subset \mathbb{Q}(\zeta_{12})$), and the 36 one-point deletions of the four models. By
Theorem 4A.1 below, every planar 8-point set with at most four distances is similar to one of the 39
bases. (Cross-check with the literature: $Q$ is an 8-point four-distance set with vector
$(12,2,12,2)$, which differs from the vectors of $R_8$, $R_7^+$ and all 36 deletions, so under
[Sh08, Thm 1.2(a)] it is the class of Shinohara's Fig. 1(e), and the 39 bases meet every class of his
list.)

After a similarity we may assume $S$ is exactly a model or base. Lemma 3.1 applies with $r = 1$
($\lambda \le 3$, so $|S| - \lambda \ge 5$).

* **Branch A.** Candidates with at most one new distance: 5, 3, 0, 1 for $T_1, T_2, C, R_9$ (for $R_9$
  the centre). Pairs giving 11 points with at most five distances: 6, 3, 0, 0. All nine sets have
  vector $(21,13,10,9,2)$, hence three rare distances, and all are similar to the lattice set $W_1$
  below.
* **Branch B1.** All triples of candidates: 128 extensions (with repetitions over bases and
  symmetries), each similar (exact test) to $W_1$ (105 times), $W_2$ (14) or $W_3$ (9), with vectors
  $(21,13,10,9,2)$, $(20,12,10,10,3)$, $(18,12,10,12,3)$, so with at least two rare distances. $R_8$,
  $R_7^+$, $Q$ and the deletions of $C$ and $R_9$ extend to nothing.

Here $W_1, W_2, W_3$ are the 11-point subsets of the triangular lattice found by Wei [We11]
(coordinates in `code/A_B1/checkA.py`). The Branch B1 computation also covers every set of
Branch A (a 9-point four-distance set contains 8-point ones), but Branch A is done separately because
it uses only [EF96]. As a by-product: *every 11-point five-distance set that
contains an 8-point four-distance subset is similar to $W_1$, $W_2$ or $W_3$*, the lattice half of
[We11, Thm 13], obtained here from [EF96] and computation alone.

## 4A. The 8-point four-distance sets, by computer

**Theorem 4A.1.** Every set of 8 points in the plane with at most four distinct distances has exactly
four and is similar to one of the 39 bases of Section 4; the bases form 15 similarity classes. Every
9-point set with at most four distances is similar to $T_1$, $T_2$, $C$ or $R_9$, and no 10-point set
has at most four distances.

The 15 classes are those of [Sh08, Thm 1.2(a)] (with [EF96] for the 9-point parents; Marchetto's
Table 3 [Ma26] lists them with their vectors), and the 9- and 10-point statements are those of
[EF96] for $k \le 4$ ($g(1) = 3$, p. 115; Thm 1, p. 116); we use only the 8-point statement, and only
from the computation.

*Colourings.* Label the points $0, \dots, n-1$ and list the pairs in the order
$(0,1), (0,2), (1,2), (0,3), \dots$, so that the pairs of the first $k$ points come first. If $S$ has
at most four squared distances, an injection of them into $\{0,1,2,3\}$ turns $S$ into an edge
colouring $c_S$ of $K_n$; such colourings are called *realisable*. The group $S_n \times S_4$
(relabelling points and colours) preserves realisability, and the colouring induced on any $k$ of
the points is realised by the corresponding subset (*heredity*).

*Two necessary conditions.* Let $c$ be realised by $S$, with value $s_a > 0$ for colour $a$. (T1) For
two points $p, q$, at most two further points share the same pair of colours to $p$ and $q$ (they lie
on two circles with different centres). (T2) Scale so that the pair $(0,1)$ has value 1 and put point
0 at the origin. The Gram matrix $G_{pq} = (d_{0p} + d_{0q} - d_{pq})/2$ ($1 \le p, q < n$, where
$d_{ij} = s_{c(ij)}$) has rank at most 2, so its $3 \times 3$ minors vanish at $(s_a)$, a point where
$s_a \ne 0$, $s_a \ne 1$ (for $a \ne c(0,1)$) and $s_a \ne s_b$. Hence the ideal of the minors in
$\mathbb{Q}[s_a]$, saturated successively by all these polynomials, is not $\langle 1 \rangle$.
A colouring is *rejected* when it fails (T1) or when that ideal is $\langle 1 \rangle$ (Singular).
Neither test can reject a realisable colouring, in any labelling.

*Enumeration.* Level 6: all $4^{15}$ codes (the colourings read as base-4 numbers) are scanned in
increasing order; an unseen code is the minimum of its orbit, which is recorded and marked in full.
This gives **67,685 orbits**, the number given by Burnside's lemma. The tests reject all but **111**
(14,012 by (T1), 48,707 by the minors alone, 4,855 after saturation; 107 survivors are zero-dimensional,
four are one-parameter families, such as two concentric congruent equilateral triangles at a variable
angle). Join, for $n = 7, 8, 9, 10$: let $X$ be a realisable colouring of $K_n$. By heredity and
induction, $X$ minus its last point is isomorphic to a survivor $R$ of level $n-1$; relabelling,
$X = R + v$ with $v \in \{0,1,2,3\}^{n-1}$ the colours of the pairs through the last point. The
program takes every survivor $R$ and every $v$, keeps $R + v$ only if every 6-point subset through
the new point is a relabelled level-6 survivor and every one-point deletion is a level-$(n-1)$
survivor (by heredity, a realisable $X$ passes), reduces the kept colourings to canonical forms and
applies the tests. By induction **every realisable colouring of $K_n$ is isomorphic to a survivor of
level $n$**. The canonical form is the smallest code over a set of images that depends only on the
orbit (colour relabellings ordering the colour classes by size, then point relabellings ordering the
points by a colour-refinement invariant), so isomorphic colourings always get the same form.

| level | candidates (orbits) | survivors |
|---|---|---|
| 6 | 67,685 | 111 |
| 7 | 37 | 36 |
| 8 | 14 | 14 |
| 9 | 4 | 4 |
| 10 | 0 | – |

*From colourings to point sets.* All survivors of levels 8 and 9 are zero-dimensional, and all of
level 8 use four colours (so no 8-point set has at most three distances). For each, the solutions are
computed exactly over $\overline{\mathbb{Q}}$ (the ideal is first recomputed from scratch in SageMath
and must equal Singular's; the number of solutions is checked against the dimension of the radical
quotient). A solution is accepted only if its values are real, positive and distinct and the
points can be placed: $p_0 = (0,0)$, $p_1 = (1,0)$, $x_k = (d_{0k} + 1 - d_{1k})/2$,
$y_k = \pm\sqrt{d_{0k} - x_k^2}$ (the radicand must be $\ge 0$; signs fixed by one reference point),
after which all pairwise squared distances are re-checked in exact real algebraic arithmetic. If $S$ is
an 8-point set with at most four distances, $c_S$ is isomorphic to a survivor $X$; relabelled and
scaled, the values of $S$ are a solution for $X$, and the configuration built from that solution has
the distance matrix of $S$, so it is congruent to $S$. Level 8 has **22 solutions, all realised**, and
level 9 has 7, all realised. Two point sets are similar exactly when their colourings with colours
ranked by value agree up to point relabelling and their values agree up to scaling; this key, computed
for the realisations and for the explicit models, gives **15 similarity classes at level 8, exactly
the 15 classes of the 39 bases**, and at level 9 exactly $T_1$, $T_2$, $C$, $R_9$. This proves
Theorem 4A.1. $\square$

*Checks.* (a) Positive controls: every 6-, 7- and 8-point subset with at most four distances of 75
known sets (the bases and 9-point models, $W_1$–$W_3$, $R_5$–$R_{16}$ with and without centre,
triangular- and square-lattice patches) is among the survivors of its level (4,826, 2,008 and 513
subsets; none missing), and every survivor of level 8 is met. (b) Test (T1) only saves time: the
14,012 orbits it rejects are all rejected by (T2) alone. (c) A second, separately written
implementation (orbits by one-point augmentation from level 2 with canonical forms taken over the
whole group, orbit counts equal to Burnside's at every level; Cayley–Menger determinants of all
four-point subsets with one Rabinowitsch saturation in SageMath, another normalisation and variable
order, no (T1); its own join, models, realisation and keys) finds the same survivors at every level,
the same 15 classes and the same four 9-point classes. (d) Both implementations reach Singular's
Gröbner engine (Sage calls libSingular), so every rejection was decided a third time with FLINT's
Buchberger algorithm (python-flint, integer coefficients, Cayley–Menger formulation with the smallest
used colour scaled to 1): for each of the 67,574 rejected level-6 orbits and the one rejected level-7
colouring, the basis FLINT computes contains a nonzero integer constant, so 1 lies in the ideal over
$\mathbb{Q}$; no survivor's basis does. The completeness of the enumeration therefore does not rest on
Singular. (e) The ideal of every level-8 survivor was recomputed from scratch in SageMath and equals the
one Singular printed.

## 5. Branch B2: the diameter graph

Now $\tau(G_D) \ge 4$ and $|E(G_D)| = m(D) \le 7$.

* **F1.** An endpoint $p$ of a diameter $pq$ is an extreme point of $\operatorname{conv} A$: $A$ lies in
  the disc of radius $D$ about $q$ and $p$ is on its boundary. So diameter endpoints are in convex
  position, no three collinear.
* **F2.** Two diameters without a common endpoint cross at interior points: otherwise their endpoints
  form a convex quadrilateral (F1) with the two diameters as opposite sides, and its crossing
  diagonals have total length $> 2D$. So any two diameters meet.
* **F3.** No diameter $uv$ is vertex-disjoint from an odd cycle $C$ of $G_D$: it would cross every
  edge of $C$ (F2), and the line $uv$, which contains no vertex of $C$ (F1), would 2-colour $C$.
* **F4.** If $p$ has diameter neighbours $q_1, \dots, q_k$ ($k \ge 3$) in angular order, then
  $q_2, \dots, q_{k-1}$ have degree 1 in $G_D$. The $q_i$ lie on the circle of radius $D$ about $p$
  at mutual distances $\le D$, so the angle $q_1pq_k$ is at most $\pi/3$ and each middle $q_j$ lies
  inside the convex cone $K$ spanned by $pq_1$ and $pq_k$. A further diameter $q_jw$ with
  $w \in \{q_1, q_k\}$ would make $pq_1q_j$ (or $pq_jq_k$) equilateral, so the angle $q_1pq_k$ would
  exceed $\pi/3$. Otherwise $q_jw$ must cross both $pq_1$ and $pq_k$ at interior points (F2); but a
  segment starting inside $K$ meets $\partial K$ only where it leaves $K$, so it meets both rays only
  at the apex $p$, which cannot lie inside the segment (F1). Used only as a filter.
* **F5.** $G_D$ has no even cycle. If $v_0 v_1 \cdots v_{m-1}$ is a cycle, $m \ge 4$, the edges
  $v_iv_{i+1}$ ($2 \le i \le m-2$) cross $v_0v_1$, so $v_2, \dots, v_{m-1}$ alternate sides of the
  line $v_0v_1$; and $v_1v_2$, $v_{m-1}v_0$ cross, which forces $v_2$ and $v_{m-1}$ to the same side
  (otherwise the two segments lie in opposite closed half-planes and meet the line only at $v_1$,
  resp. $v_0$). Hence $m$ is odd.

**Lemma 5.1.** $G_D$ is a forest, or an odd cycle $C$ with pendant edges attached at vertices of $C$.

*Proof.* Let $C$ be a cycle; it is odd (F5). An edge outside $C$ meets $C$ (F3). A chord of $C$, or a
vertex outside $C$ with two neighbours on $C$, would create an even cycle of length $\ge 4$. An edge
with both ends outside $C$ is disjoint from $C$, against F3. $\square$

**Lemma 5.2.** If $|E(G_D)| \le 7$ and $\tau(G_D) \ge 4$, then $G_D = C_7$ (plus isolated points) or
$G_D$ is a forest with $\nu(G_D) \ge 4$.

*Proof.* $C_3$ with pendants is covered by its three vertices. $C_5$ has at most two pendants, and its
five minimum covers $\{i, i+1, i+3\}$ contain every pair of its vertices. $C_7$ uses all seven
edges, and $\tau(C_7) = 4$. In a forest $\tau = \nu$ (König). $\square$

So Branch B2 splits into **B2-cyc** ($G_D = C_7$) and **B2-for** ($G_D$ a forest with four pairwise
disjoint diameters).

## 6. Branch B2-cyc

**Lemma 6.1.** Label the seven cycle vertices $p_0, \dots, p_6$ in convex order. The diameters are
exactly the pairs $(i, i+3) \bmod 7$. *Proof.* Each edge of $C_7$ must cross the four edges disjoint
from it (F2); a side $(i,i+1)$ crosses nothing, and a chord $(i,i+2)$ can only be crossed by the two
edges at $i+1$. $\square$

Normalise $D = 1$ and walk along the star, $q_j = p_{3j \bmod 7}$. The two diameter neighbours of $q_j$
are adjacent hull vertices at distance $< 1$, so the angle $\beta_j$ between them lies in
$(0, \pi/3)$, and all turns of the walk have the same orientation. With unit steps $w_j$ and
$u_j = e^{i\beta_j}$ we get $w_{j+1} = -w_j/u_{j+1}$; returning to the start direction after seven
steps gives $\prod u_j = -1$, and closing the walk gives $\sum w_j = 0$ together with its conjugate
($u \mapsto 1/u$). The squared sides are $2 - u_j - u_j^{-1}$ and the squared short diagonals
$(i, i+2)$ are explicit rational functions of two consecutive $u_j$. The 14 non-diameter pairs of the
heptagon take at most four values (they are distances of $A$). The side value is injective in
$\beta \in (0, \pi/3)$, so the angles fall into $k \le 4$ equality blocks and each diagonal equals a
side value or one of at most $4-k$ further values.

**Computation 6.2.** For each of the 73 dihedral classes of the 715 set partitions of the seven
angles into at most four blocks, a depth-first search assigns every diagonal to a side value or a
new value, with a Gröbner test at each node (ideal $= \langle 1 \rangle$ prunes). Zero-dimensional
nodes are solved exactly over $\overline{\mathbb{Q}}$ and every point is tested exactly
($|u_j| = 1$, $\operatorname{Im} u_j > 0$, $\operatorname{Re} u_j > 1/2$, at most four values);
positive-dimensional leaves are decomposed into minimal associated primes; points that belong to a
coarser partition, or lie on $u = \pm1$, $u^2 - u + 1 = 0$ or $u_a u_b = 1$ (impossible for valid
angles), are discarded there and found in their own partition. **Only $R_7$ survives** (every
accepted point has all $u_j = e^{i\pi/7}$, the only root of $\Phi_{14}$ with
$\operatorname{Im} u > 0$, $\operatorname{Re} u > 1/2$), and no positive-dimensional family remains.

**Computation 6.3.** $R_7$ has three distances, so $A = R_7 \cup \{4 \text{ points}\}$ allows two new
values. Lemma 3.1 with $r = 2$ ($\lambda = 2$, $|S| - \lambda = 5$) gives 945 linear solves in
$\mathbb{Q}(\zeta_7)$ plus the centre. Every new pair must be shorter than $D$ (all diameter pairs
lie in the heptagon). The only admissible point is the centre ($R_7^+$, four distances), and no set
of 2, 3 or 4 points can be added. So B2-cyc contains no 11-point set with at
most five distances.

## 7. Branch B2-for

The four disjoint diameters $a_ib_i$ cross pairwise (F2) and have extreme endpoints (F1), so they are
the main diagonals of a convex octagon $Y$ with cyclic order $a_1a_2a_3a_4b_1b_2b_3b_4$. In Branch B2
the 8-point set $Y$ keeps all five distances: $1$ and four values $s_1, \dots, s_4 < 1$. A further
diameter inside $Y$ must meet all four main diagonals, so it is a 3-step chord (a side meets at most
two and crosses nothing; a 2-step chord $(i, i+2)$ can only be crossed at $i+1$).

**Hexagons.** Three of the main diagonals span a convex hexagon whose three long diagonals have
value 1. Label its other 12 pairs by $0$ (value 1, allowed only on its six 2-step chords, a superset
of the octagon's 3-step chords) or $1, \dots, 4$ (values $s_i$), subject to: the pairs labelled 0
pairwise meet, form a forest and satisfy F4; and two points on one side of a line $pq$ never have the
same pair of distances to $p$ and $q$. Up to the 12 symmetries of the hexagon and relabelling there
are **645,755 colourings in 54,684 orbits**. For each orbit, the ideal in $\mathbb{Q}[s_1..s_4]$
generated by the 15 Cayley–Menger determinants of four-point subsets (planarity) is saturated by
$\prod s_i(1-s_i)\prod_{i<j}(s_i - s_j)$ and then by the product of the 20 Heron polynomials (no three
points collinear, true in convex position). An ideal equal to $\langle 1 \rangle$ rules the colouring
out: **54,137 are ruled out and 547 survive** (509 of dimension 0, 38 of positive dimension). Each
zero-dimensional survivor is solved over the real algebraic numbers and tested for a realisation
with all values in $(0,1)$ and the hexagon convex in the prescribed order; the test rejects only on a
certified violation. **60 pass**; they and the 38 positive-dimensional types are kept.

**Octagons.** Every labelling of the 28 pairs of $Y$ must induce kept types on all four
sub-hexagons. The join yields **13 octagon orbits**; the octagon test (70 Cayley–Menger determinants,
the same saturations) leaves **7, all zero-dimensional, each with one real realisation**, verified
exactly: $R_8$ and $R_9$ minus a vertex (four distances only, impossible in Branch B2), $R_{10}$ minus
an antipodal pair, and $R_{11}$ minus three vertices (four similarity classes).

**Completion.** All five values are now known, so a further point $z$ is fixed, up to reflection in
$a_1b_1$, by $|za_1|^2, |zb_1|^2 \in \{s_1, \dots, s_4, 1\}$: at most 50 candidates, each tested exactly
against $Y$, then all triples. $R_{11}$ minus three vertices has three candidates and one completion,
$R_{11}$ itself, whose five classes all have 11 pairs (not a counterexample, and $m(D) = 11 > 7$).
$R_{10}$ minus two has two candidates and no completion. This finishes Branch B2-for and the proof.
$\blacksquare$

## 8. Computations, reproduction and what is trusted

*Exactness.* Branches A, B1 and Computation 6.3 use exact arithmetic in $\mathbb{Q}(\zeta_N)$,
$N \in \{6, 7, 8, 9, 12\}$ (python-flint; elements are polynomials reduced modulo $\Phi_N$, compared by
their coefficients). Section 4A and Branch B2 use Gröbner bases over $\mathbb{Q}$ (Singular) and exact
real algebraic numbers (SageMath QQbar/AA). Ball and interval arithmetic only certify strict inequalities between
numbers already known to be different (orderings of distances, signs); in the realisation filters
they only *reject*, on a certified violation.

*Independent re-checks* (all run by `reproduce.sh`). Branches A and B1 were recomputed by separate
Sage code (circle intersections instead of linear solves), with identical candidate, pair and
extension counts base by base. Computation 6.2 was recomputed by a second method for $k \le 3$, a
third for $k = 4$, and a separate implementation with its own coordinate model; the three
positive-dimensional leaves of the latter each have a single minimal prime, which contains
$u_i - 1$ for some $i$ (angle 0) and is therefore empty of valid points, as also follows from the
identity $f(a,b) - f(a,c) = (a-1)(b-c)(abc+1)/(abc)$ for the diagonal function $f$ (a diagonal
equality between different angle blocks forces $a = 1$, $abc = -1$ or $b = c$). Computation 6.3 was
recomputed with a different pigeonhole (280 solves). The hexagon colourings were re-enumerated by
separate code (same 645,755 colourings and the same 54,684 orbits); the hexagon stage was recomputed
in plain Singular from a Gram-matrix formulation (all $3\times3$ minors of the Gram matrix about
$a_1$) with identical decisions on all orbits; every hexagon and octagon prune decision was repeated
with a second Gröbner algorithm and variable order; and the octagon stage was rerun without the
hexagon realisation filter (all 547 Gröbner survivors in the join), with the same seven octagons.
Section 4A has its own second implementation and controls (described there).
Positive controls: every deleted point of a known set is recovered as a candidate; $R_7$ is found by
every heptagon method; with five values allowed, restricted to at most three angle blocks, both
heptagon implementations find $R_7$ and the same eight non-regular heptagons; hexagons cut from
regular $N$-gons ($N \le 40$) all survive the hexagon stage; $R_8$, $R_{10}$ minus two and every
$R_{11}$ minus three pass every stage, and $R_{11}$ is recovered.

*Reproduction.* `reproduce.sh` reruns every computation, including the re-checks, in a fresh
directory, checks the conclusions themselves (no counterexample, no surviving family, no
disagreement between implementations, the stated counts), and compares each result with recorded
SHA-256 hashes (`expected/SHA256SUMS`). Tested with
SageMath 10.10, Singular 4.4.1, Python 3.15 and python-flint 0.9.0. Wall time: 32–34 minutes in two runs on a shared 18-core
Apple-silicon machine (two processes at a time, under `nice`); the second run reproduced all 71
recorded hashes.

*Trusted inputs.* (i) Hopf–Pannwitz [HP34]. (ii) Erdős–Fishburn [EF96]: $g(1) = 3$ (p. 115) and, from
Thm 1 (p. 116), $g(2) = 5$, $g(3) = 7$, $g(4) = 9$, and "a 9-point set with exactly four distances must be $R_9$ or one of the
configurations at the top of Fig. 1" (three configurations; [Sh08, Thm 1.1(a)]). (iii) The correctness of
Singular's Gröbner bases and minimal associated primes and of SageMath's exact algebraic numbers,
mitigated by the second implementations above (for Section 4A every rejection is also confirmed by
FLINT, check (d)). Every branch needs only (i)–(iii); input (ii) is a refereed theorem.

Shinohara's classification of the 8-point four-distance sets [Sh08, Thm 1.2(a), p. 3049: "Every
8-point four-distance set in $\mathbb{R}^2$ is isomorphic [similar] to $R_8$, $R_7^+$, Fig. 1(e) or an
8-point subsets [sic] of a 9-point four-distance set"], used by earlier versions of this proof for
Branch B1, is no longer an input: Theorem 4A.1 proves the same list by computation, and the two agree.
The same computation also gives the facts of (ii) that the proof uses (no 8-point set with at most
three distances, so $g(3) \le 7$; no 10-point set with at most four, so $g(4) \le 9$; the four 9-point
classes), so these too are confirmed independently; we keep [EF96] as their cited source.

*Relation to Wei's classification.* The 11-point five-distance sets met by the computation are
exactly those of [We11, Thm 13]: $W_1$, $W_2$, $W_3$ (Branches A, B1) and $R_{11}$ (Branch B2-for). This is consistent with Wei's
list but does not re-prove it: Branch B2 used $m(D) \le 7$, which $R_{11}$ violates.

## 9. Credits and how this work was done

The argument and code were produced by an AI agent pipeline directed by the author: Claude Code
(Anthropic) wrote and ran the reduction, the case analysis and all computations, with separate
agent instances writing the independent re-checks; OpenAI's Codex and Google's Gemini were used as
blind adversarial reviewers of the written argument and code. The author is responsible
for this note. Every claim above rests on the stated arguments and on computations that anyone can rerun with the published code. We thank
J. P. Marchetto for his careful conditional treatment and his tables of the 8-point four-distance sets,
X. Wei for the classifications whose output we recover, E. Lyfar for documenting the gaps in Wei's
chain, and Plasma for maintaining a public record of the problem.

## References

- [Be26] E. Beller, manuscript on the case n = 8 (`paper/erdos132_n8.pdf`, with a Lean formalisation), GitHub
  repository EvanBeller/erdos-132, August 2026; proof claim on erdosproblems.com, 23 August 2026.
- [Bl] T. F. Bloom, Erdős Problem #132, https://www.erdosproblems.com/132.
- [CDL25] F. C. Clemen, A. Dumitrescu, D. Liu, On multiplicities of interpoint distances, Acta Math.
  Hungar. 177 (2025) 231–245; arXiv:2505.04283.
- [EF95] P. Erdős, P. Fishburn, Multiplicities of interpoint distances in finite planar sets, Discrete
  Appl. Math. 60 (1995) 141–147.
- [EF96] P. Erdős, P. Fishburn, Maximum planar sets that determine k distances, Discrete Math. 160
  (1996) 115–125.
- [EP90] P. Erdős, J. Pach, Variations on the theme of repeated distances, Combinatorica 10 (1990)
  261–269.
- [Er84] P. Erdős, Some old and new problems in combinatorial geometry, in: Convexity and Graph Theory
  (Jerusalem, 1981), Ann. Discrete Math. 20 (1984) 129–136.
- [HP34] H. Hopf, E. Pannwitz, Aufgabe Nr. 167, Jahresber. Deutsch. Math.-Verein. 43 (1934) 114.
- [Ie26] ienjoymath (anonymous), *Two results on a distance multiplicity problem of Erdős*, note and code, GitHub
  repository mathematiclover1337/erdos-132-note, July 2026.
- [Ly26] E. Lyfar, Certificates for the E11(5) classification chain, GitHub repository
  lyfar/erdos132-wei-certificates, 2026 (v1.0.0 of 27 August; last change 3 September).
- [Ma26] J. P. Marchetto, On distances of low multiplicity: the cases 7 ≤ n ≤ 13 of a problem of
  Erdős, note and code, GitHub repository JuanMarchetto/erdos-132-note, July 2026.
- [Pl26] Plasma, Erdős problems record, problem 132, github.com/plasma-ai/erdos and erdosproblems.ai,
  accessed 30 November 2026.
- [Sh08] M. Shinohara, Uniqueness of maximum planar five-distance sets, Discrete Math. 308 (2008)
  3048–3055.
- [We11] X. Wei, Classification of eleven-point five-distance sets in the plane, Ars Combin. 102
  (2011) 505–515.
- [We12] X. Wei, A proof of Erdős–Fishburn's conjecture for g(6) = 13, Electron. J. Combin. 19(4)
  (2012) #P38.
- [WLCG14] X. Wei, G. Li, Y. Cong, F. Gao, Distance sets with diameter graph being cycle, Taiwanese J.
  Math. 18 (2014) 1981–1990.
- [Ze26] R. Zeraoulia, Erdős–Pach "rich-but-not-too-rich" distances (Erdős problem #132): verification
  for n = 7 and a reduction for n = 8, working draft, ResearchGate, doi:10.13140/RG.2.2.26754.95684, January 2026.
