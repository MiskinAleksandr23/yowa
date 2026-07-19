# Independent hostile audit of R-764 address-template spraying

## 0. Verdict

**ACCEPT THE EXACT CALCULATIONS, WITH A REQUIRED QUANTIFIER NARROWING.**

The edge translation formula, the universal and balanced-base gap counts,
the R-730 address-capacity estimate, the Bernoulli orbit classifier, the
full-arm shifted-tail identity, and the `ell1` normalization ledger all
check independently.  They rigorously rule out a depth-uniform `O(1)`
template theorem and a direct identification of the Hilbert edge flat with
a bounded-mass convex Blum--Hanson average.

They do not rule out a qualitative stagewise argument.  Once a depth `d`
and a completed row are fixed, the number `D_d` of gap shapes is finite,
even if it tends to infinity with `d`.  A finite catalogue and all of its
mixing thresholds may depend arbitrarily on that frozen depth.  Therefore
growth of `D_d`, by itself, is not an obstruction to choosing the next row
parameter sufficiently late.

The genuine chronology obstruction occurs one quantifier earlier.  Before
the active cofinal row parameter is selected, even one fixed edge label can
produce infinitely many functions `F_(d,g_e(a,b))` and shifted-tail readers
`F_(d,g_e(a,b))U^(-a_e(a,b))H_alpha`.  The registered inputs do not put this
whole active table in a fixed WAP/precompact family chosen before the row
limit.  This is a possible fixed-stage obstruction; it is not proved merely
by counting the finitely many shapes of one completed row.

Accordingly `G_address-spray` is a valid sufficient contradiction package,
but its one fixed depth-uniform catalogue is stronger than necessary.  The
stagewise alternative may use catalogues, constants, and thresholds
depending on `d`; it still must control the entire active cofinal table with
the correct physical provenance.  `G_row-release` and this weaker
active-table compactness/WAP gate both remain open.

The audited ledger is

```text
fixed projective pair payload + one completed legal row
 -> exact gap-indexed translation form;                         PROVED

one completed N-vertex row
 -> at least N-1 relative-gap shapes;                           PROVED

balanced-base row
 -> exactly ((2r-1)^d-1)/2 positive gap shapes;                 PROVED

growth of those finite counts with d
 -> no depth-uniform O(1) template theorem;                     PROVED

growth of those finite counts with d
 -> no qualitative per-depth selection argument;               FALSE

Hilbert edge flat
 -> bounded-mass convex power average;                          NOT IMPLIED

actual active R-519 cofinal table
 -> previsible bounded WAP/reflexive or finite-approx readers;   OPEN

actual protected response
 -> G_row-release or vanishing;                                 OPEN
```

No multiple-mixing theorem or counterexample is obtained.

---

## 1. Gap count and address capacity

For distinct integer times `t_1<...<t_N`, the differences
`t_j-t_1`, `2<=j<=N`, are distinct and positive.  Hence

```text
|Delta^+(S)|>=N-1.
```

Arithmetic progressions attain equality.  This is an exact statement about
one finite address set, not a compactness statement about a cofinal family
of address sets.

With `M=N(N-1)/2`, the R-730 multiplicity estimate `|O_g|<=N` gives

```text
||Proj_(union_(g in Q)O_g) z_d||_2^2
 = |union_(g in Q)O_g|/M
 <= |Q|N/M
 = 2|Q|/(N-1).
```

Thus projection norm at least `alpha` requires
`|Q|>=ceil(alpha^2(N-1)/2)`.  The primary correctly confines this to the
orthonormal address flat before the protected contraction.  An upper
capacity estimate is not a protected-response lower bound.

---

## 2. Balanced-base table

For `B=2r+1` and

```text
tau_w=L sum_(j<d) w_j B^j,
```

the highest nonzero digit of the difference of two candidate signed-gap
vectors dominates all lower digits.  Hence digit-difference vectors in
`{-(r-1),...,r-1}^d` give distinct signed gaps.  Every such vector is
realizable coordinatewise, so the exact number of positive gaps is

```text
((2r-1)^d-1)/2.
```

The multiplicity of `delta` is

```text
product_(j<d)(r-|delta_j|)<=r^d=N.
```

The dominance inequality in the primary is also strict:

```text
2L(r-1)sum_(ell<j)B^ell
 = L[(r-1)/r](B^j-1) < LB^j.
```

All three formulas were exhaustively rechecked at small arities and depths.

---

## 3. Orbit classifier and the missing quantifier

For the Bernoulli payload `xi(x,y)=x_0y_0`, an edge at times `p<q`
restricts to the two-coordinate Walsh character `x_p x_q`.  Two such
characters are common translates exactly when their two-point supports
have the same distance.  Distinct supports are orthogonal.  Proposition
3.1 and the exact completed-row template count are correct.

For fixed `d`, however, that count is finite.  Letting `d` grow proves that
no single `O(1)` catalogue represents all completed rows, but a stagewise
proof is allowed to handle a different finite catalogue at each `d`.

There is nevertheless a relevant whole-table stress already inside the
same Bernoulli model.  Keep `r,d` fixed and let the legal scale `L` run
cofinally.  Any nonzero digit gap `h` produces the characters

```text
x_0 x_(Lh),
```

and infinitely many values of `L` give mutually orthogonal, nonprecompact
base shapes.  This shows why the family along the active row cannot be
treated as fixed merely because each completed row has finitely many edge
labels.  It remains only a fixed-payload arithmetic stress: it does not
construct the inherited nonproduct R-519 mark or its protected reader.

---

## 4. Full-arm tail

With `U^a f=f o T^a`, pointwise multiplication gives exactly

```text
(U^aF)H = U^a[F(U^(-a)H)].
```

Thus a common translation of the whole coefficient moves the tail into the
base vector.  It is not legal to translate the released edge while leaving
the other source factors fixed.

If a fixed `(t-1)`-edge tail occupies at most `2(t-1)` vertices, at least
`N-2(t-1)` vertices remain.  Their times determine at least
`N-2t+1` positive differences when this number is positive.  This lower
bound is correct, but again finite at each frozen depth.

---

## 5. `ell1` versus convex weights

The unit edge flat has `M` coefficients equal to `M^(-1/2)`, so its scalar
coefficient `ell1` mass is exactly `sqrt(M)`.  Grouping by gap gives outer
mass

```text
sum_g m_g/sqrt(M)=sqrt(M).
```

For a `t`-edge arm tensor flat the corresponding mass is `M^(t/2)`.
Moreover `m_g<=N` is only an upper bound and allows `m_g=1`, so the convex
average inside a gap class can have a maximal atom equal to one.

These observations correctly block a direct use of the bounded-mass
Blum--Hanson lemma.  Renormalizing all edge weights to `1/M` changes the
physical scale by `sqrt(M)`, and the diagonal `ell2` mass of unit translates
does not disappear merely because off-diagonal correlations are small.

The quantifier correction does not erase this normalization firewall.  It
only says that a growing finite coefficient mass or catalogue is not, by
itself, a proof that every qualitative scalar stagewise route fails: if the
finite tests were fixed before the active translations, depth-dependent
error tolerances could be chosen.  The actual chronology supplies no such
pre-fixing theorem.

---

## 6. Corrected handoff

The strongest useful depth-uniform spraying package in the primary remains
sufficient.  A weaker stagewise target is also logically possible:

> **`G_active-table`.**  After freezing a depth and every earlier physical
> choice, put the entire remaining cofinal response table into a bounded
> reflexive/WAP or finitely approximable family whose readers and physical
> provenance are fixed before the active row value is selected.  The
> catalogue size, factorization constant, total finite mass when that
> presentation uses one, and mixing thresholds may depend arbitrarily on
> the frozen depth.

`G_active-table` would license qualitative row-by-row selection; it does not
assert one catalogue across depths.  The completed-row gap counts neither
prove nor disprove it.  The moving-gap and shifted-tail formulas explain
why the registered R-730/R-733/R-758 inputs do not presently imply it.
The “total finite mass” clause is likewise stagewise: it is not a uniform
bound across depths, and it is irrelevant when the chosen route is a direct
bounded reflexive/WAP representation rather than a finite-mass expansion.

Thus the narrow status is not “prove an `O(1)` template theorem or lose.”
It is: prove `G_row-release`, prove an origin-sensitive stagewise
active-table compactness/WAP statement, or find another mechanism that
retains the inherited response through the physical chronology.  All of
these remain open.
