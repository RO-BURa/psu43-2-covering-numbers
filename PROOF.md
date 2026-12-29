# σ(U₄(3).2₂) = 344, σ(U₄(3).2₃) = 550 and 340 ≤ σ(U₄(3).2₁) ≤ 361

Calculations and writing were done with the help of AI Assistant (2026-12-28). Korean version: [PROOF.ko.md](PROOF.ko.md).

σ(G) is the least number of proper subgroups whose union is G. **[V]** marks finite facts checked by `code/verify.py` in exact arithmetic, **[GAP]** those checked by `code/check.g`.

## 1. Set-up

G is one of the three groups, |G| = 6531840, N = U₄(3) its socle. N is the only normal maximal subgroup; every other maximal subgroup is self-normalising **[GAP]**. Call the non-normal maximal subgroups *members*. The members of one conjugacy class that contain an element g are the fixed points of g on that class. A *row* is the set of members containing a maximal cyclic subgroup ⟨g⟩. The row is *outer* if g ∉ N and *inner* if g ∈ N. If ⟨g⟩ ⊂ ⟨h⟩ and g ∉ N then h ∉ N. So for a cover C by maximal subgroups:

* if N ∈ C, the family F = C \ {N} meets every outer row;
* if N ∉ C, then F = C meets every outer and every inner row.

Conversely, a family of members meeting all outer rows gives a cover together with N.

Classes (index in brackets) and the rows used below, as numbers of members per class **[V]**:

**U₄(3).2₂**: 0 lines 3⁴:S₆ [112], 1 "a" 2×U₄(2) [126], 2 "b" U₄(2):2 [126], 3 points [280], 4 U₃(3):2 [540], 5 2⁴:S₆ [567], 6 2⁵:A₆ [567], 7, 8 S₇ [1296 each], 9 [2835].

| orbit | order | rows | 0 1 2 3 4 5 6 7 8 9 |
|---|---|---|---|
| 1 | 6 | 181440 | 2 0 0 1 3 3 1 3 3 0 |
| 3 | 8 | 102060 | 0 0 2 2 2 1 1 0 0 1 |
| 5 | 12 | 68040 | 0 2 0 1 4 0 0 0 0 1 |
| 6 | 12 | 136080 | 1 0 1 0 0 1 0 1 1 1 |
| 7 | 18 | 20160 | 1 1 0 1 0 0 0 0 0 0 |
| 8 | 10 | 163296 | 0 1 1 0 0 0 2 1 1 0 |

**U₄(3).2₃**: 0 lines 3⁴:(A₆.2) [112], 1 "A", 2 "B" L₃(4):2 [162 each], 3 points [280], 4 U₃(3):2 [540], 5 [2835], 6, 7, 8 [4536 each], 9 [8505].

| orbit | order | rows | 0 1 2 3 4 5 6 7 8 9 |
|---|---|---|---|
| 1 | 8 | 51030 | 0 2 4 0 4 3 4 0 0 3 |
| 2 | 24 | 22680 | 0 0 0 1 0 1 0 0 0 0 |
| 3 | 10 | 163296 | 0 2 0 0 0 0 1 1 1 0 |
| 4 | 8 | 204120 | 2 0 2 0 0 1 0 0 2 1 |
| inner 2 | 7 | 19440 | 0 1 1 0 1 0 0 0 0 0 |

"Lines" and "points" are those of the Hermitian surface H(3,9) (112 lines, 280 points).

**Upper bounds.** `data/2_x/cover.txt` lists 343 members (81 lines, all a, all b, 10 points) for 2₂, 549 members (108 lines, 161 A, all points) for 2₃ and 360 members for 2₁. They meet every outer row **[V]**, and GAP enumerates all elements outside N in them **[GAP]**. So σ ≤ 344, 550, 361.

## 2. The relaxation (`code/model.py`)

Let F be a family with 0/1 indicator x. Some classes are *core* (2₂: 0–6; 2₃: 0, 1, 2, 4; 2₁: 0–6). E denotes the average over all translates gF, g ∈ G. The variables are

* E[x_a], E[x_a x_b], E[x_a x_b x_c] for core members a, b, c. They depend only on the G-orbit of the set {a, b, c}. The program identifies two of them only when it has an element of G that maps one set to the other;
* u_t = |F ∩ class t| for the other classes t. The average of x_j over a class t is u_t/|class t|.

Fix a core member q (the first of its class) and write φ for one of the four products of x_q or 1−x_q with x_i or 1−x_i (i a core member). The following are ≥ 0 for every F, hence after averaging, and they are linear in the variables:

* **L:** products of at most three factors x_a or 1−x_a, one of them belonging to the anchor q (or two factors in all).
* **R:** for a row R met by F and a set K of the four φ: Σ_{φ∈K} E[φ(Σ_{core j∈R} x_j − 1)] + Σ_{t not core} |R ∩ class t|·u_t/|class t|. This holds because Σ_{φ∈K} φ is 0 or 1, and φ·(Σ_{j∈R} x_j − 1) ≥ 0.
* **C:** if the number of chosen members of some core classes is known to be ≥ c (or ≤ c), then φ·(number − c) (or φ·(c − number)).
* **S:** E[x_q(w₀ + Σ w_i x_i)²] and E[(1−x_q)(w₀ + Σ w_i x_i)²] for integers w. (These replace the positive semidefinite conditions, so no matrix has to be tested.)
* **X:** the counting inequalities of Section 3.

A **certificate** for a case with bound T is a list of such inequalities with multipliers λ ≥ 0 (integers over 2⁸⁰). `verify.py` recomputes every inequality from its description, forms r = (objective) − Σ λ·(inequality) exactly, and uses 0 ≤ E[…] ≤ 1, 0 ≤ u_t ≤ |class t| to get objective ≥ r_const + Σ min(0, r_k·upper bound). It requires this to be > T. So no family in that case has at most T members.

## 3. Counting inequalities (`code/cases.py`)

**Capacities.** Take an orbit ρ of rows whose first two core members a, a′ form a pair (two lines, two A, a line and a b, …). For a non-core member z let w_z be the weighted graph on such pairs, with weight w_z(a,a′) = number of rows of ρ containing a, a′ and z. If at most x (and y) members of the classes of a and a′ are left out of F, then the total weight of w_z on pairs left out is at most a number cap_t(x, y), t the class of z. It is computed exactly from the components of the graph (for one large two-sided graph a bound by degrees is used). A row whose pair and other core members are all left out must contain a chosen non-core z. So

 |ρ|·E[(1−x_a)(1−x_a′)(1 − Σ_{other core j∈R} x_j)] ≤ Σ_t cap_t(x,y)·u_t.

**2₃, orbit 1, exactly 18 A left out.** A member of class 5 has weight 6 on 9 disjoint pairs, i.e. on 18 different A, and different members of class 5 give different 18-sets **[V]**. So at most one chosen member of class 5 has all its 18 A left out, and the others have weight at most 48: the right-hand side is 48·u₅ + 6 + ….

**2₃, collinear lines.** Lines of H(3,9) that meet are the collinear pairs of the generalised quadrangle Q⁻(5,3): cliques of size 4, and a point off a clique is collinear with exactly one of its points **[V]**. Hence y lines contain at most f(y) collinear pairs, f(y) = max(6 + (y−4) + f(y−4), 3 + (y−3) + g(y−3), ⌊y²/4⌋) for y ≥ 4, where g is the same without cliques of size 4 (take a clique of size 4, or else of size 3, or else the graph has no triangle). If at least y lines are left out, at least y(y−1)/2 − f(y) non-collinear pairs are left out.

## 4. U₄(3).2₃: σ = 550

*F meets all outer rows; claim |F| ≥ 549.* Orbit 2 consists of the pairs {point, member of class 5}: each point is in 81 of them, each member of class 5 in 8 **[V]**. If v ≥ 1 points are left out, all their partners are chosen, so u₅ ≥ 81 and 81v ≤ 8u₅. The number of points plus u₅ is then 280 − v + u₅ ≥ 280 + (73/81)u₅. A certificate shows (73/81)u₅ + (other members) > 269 **[V]**, so |F| > 549. Otherwise all 280 points are in F. Suppose the other members number at most 268. The rows of orbits 1, 3, 4 contain no points. The numbers of chosen members of the classes 0, 1, 2, 4 lie in one of 433 boxes, which cover all possibilities **[V]**. For each box a certificate gives > 268 **[V]**. So |F| ≥ 280 + 269 = 549.

*F also meets all inner rows; claim |F| ≥ 550.* Suppose |F| ≤ 549. By the above all points are in F and at most 269 other members. The rows of order 7 are triples {A, B, U₃(3)}, and an A lies in 120 of them with 120 different B and 120 different U₃(3) **[V]**. If some A is left out, F has at least 120 members of the classes 2 and 4. Certificates give > 269 in this case and also when all 162 A are chosen **[V]**.

So σ(G) ≥ min(1 + 549, 550) = **550**.

## 5. U₄(3).2₂: σ = 344

*F meets all outer rows; claim |F| ≥ 343.* Suppose |F| ≤ 342. Split as follows.

1. No pair (line, b) of orbit 6 is left out; or **2.** some pair is. A pair has 27 rows, and a member of class 5, 7, 8, 9 lies in at most one of them **[V]**, so u₅ + u₇ + u₈ + u₉ ≥ 27 in case 2.
2. **A.** For every pair of collinear lines left out, their common point is chosen; or **B.** this fails for some pair. Its 108 rows (orbit 1) must be covered by classes 4–8. They fall into 12 groups of 9 rows. Each U₃(3) contains exactly two whole groups and nothing else, and the 18 U₃(3) are in this way the edges of two disjoint graphs K₃,₃ on the groups. Any other member has at most one row in each group and never meets both sides of the same K₃,₃ **[V]**. So in case B either u₄ ≥ 6 (**Bu**), or u₄ ≤ 5. Then one of the two K₃,₃ has at most 2 of its edges chosen, so on each of its sides a group is left uncovered. The 9 rows of such a group need 9 different other members, and the two groups have no other member in common: u₅ + u₆ + u₇ + u₈ ≥ 18 (**Bo**). Counting rows (each U₃(3) covers 18, the others at most 6, 2, 6, 6) also gives u₄/6 + u₅/18 + u₆/54 + u₇/18 + u₈/18 ≥ 1.
3. **C.** No pair (a, b) of orbit 8 is left out; or **D.** some pair is. It has 36 rows, and a member of class 6, 7, 8 lies in at most 6 of them **[V]**, so u₆ + u₇ + u₈ ≥ 6.

"No pair is left out" is the linear condition E[(1−x_a)(1−x_a′)] = 0, and in A it is E[(1−x_a)(1−x_a′)(1−x_p)] = 0. Certificates with T = 342 for 1AC, 1AD, 1BC, 2AC, 2AD, 2BC, 1BoD (one each), 1BuD (three boxes), 2BuD and 2BoD (two boxes each) cover all twelve combinations **[V]**. So |F| ≥ 343.

*F also meets all inner rows.* Put weights 56, 56, 70, 540 on the row orbits (1 0 1 0 0 1 0 1 1 1), (1 1 0 1 0 …), (0 1 1 0 0 0 2 1 1 0) and the inner orbit of order 7 (0 0 0 0 1 0 0 1 1 0). Every member has total weight ≤ 1 (each orbit's weight spread evenly over its rows), so |F| ≥ 722 **[V]**.

So σ(G) ≥ min(1 + 343, 722) = **344**.

## 6. U₄(3).2₁: 340 ≤ σ ≤ 361

One certificate without any case distinction shows that a family meeting all outer rows has more than 338 members, so at least 339 **[V]**. A family meeting all rows has at least 379 members by a class linear program **[V]**. So σ ≥ 340.

**What is missing (not a proof).** In floating point the 360 needed members split into 108 (rows of order 10), 162 (rows of order 14) and 90 (the 15120 rows of order 6 with one point and ten U₃(3)). The first two parts closed with the method above in all floating-point tests that were run. The third part has a simple description. The 540 subgroups 2×U₃(3) are the non-isotropic points of PG(3,9). A row consists of the ten points of a tangent line ℓ of H(3,9), one more point n on the polar line of ℓ, and nine members of class 9. So the third part is essentially the question

> Is 90 the least number of points of PG(3,9) meeting all 1680 tangent lines of H(3,9)?

A plane x^⊥ with one point removed gives 90, and extensive local search finds nothing smaller. For q = 2 the analogous number is 13 and not q⁴ + q² = 20, so no uniform formula can be expected. The relaxation with third moments and exact counts gives only 68, and a partial version with fourth moments still admits about 72. Even if all 112 lines and all 162 members of one L₃(4) class are chosen, 86 points would be needed to reach 360, so the question cannot be avoided this way.

## 7. Checks

`verify.py` also checks that G is transitive on every class, that the row orbits and incidence facts quoted above hold, and that the boxes cover all possible counts. `code/sanity.py` computes the averaged moments of the known covers and of random families that meet all outer rows and finds that they satisfy the inequalities; the known covers are tight in many of them.
