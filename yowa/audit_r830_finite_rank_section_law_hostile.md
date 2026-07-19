# R-833 hostile audit: finite-rank section-law rigidity

## 0. Verdict

**ACCEPTED AFTER ONE CONJUGATION-TYPING REPAIR.**  The corrected R-830
bundle is rigorous.  Complete process privacy gives complete scalar section
laws, minimal Schmidt rank gives positive-definite coefficient ellipsoids,
and any genuine product-base equality gives a unique `GL_R` autotopy which
weak mixing immediately excludes.  A finite centered Koopman packet also
cannot have a norm-precompact Grassmann orbit.

The first frozen proof of the minimal-presentation lemma called the left
slice space `span{g_r}`.  With the convention
`v(y,z)=G(y)^*H(z)`, it is actually `span{conjugate(g_r)}`.  Equality gives

```text
conjugate(G_2)=B conjugate(G_1),
A=conjugate(B),
H_2=A^(-*)H_1.                                        (0.1)
```

The theorem and its stated conjugation were already correct; the repaired
primary now types the proof explicitly.

The negative scope is equally important.  Equal scalar projection laws do
not identify vector directions, compact time-zero coefficient supports do
not make the shift a finite-dimensional action, and equality after
restriction to a singular graph does not identify Schmidt spaces.  The
rank-two matrices in R-830 are an exact restriction-map firewall, but they
are not claimed to be two Koopman translates of one kernel, to satisfy the
complete process laws, or to come from a mixing graph sequence.

Thus the fully lacunary rank-at-least-two attained branch remains open.  No
multiple-mixing theorem or graph-origin counterexample is claimed.

---

## 1. Complete-process disintegration

R-823 supplies a pairwise-independent joining `lambda` and the orbit map

```text
D(y,z)=(v(T^n y,T^n z))_(n in Z),                    (1.1)
```

such that `D` has the law of the orbit process of `f` and is independent of
the complete state `y`, and separately of the complete state `z`, under
`mu^2`.

Disintegrating the product identity `(D,Y)_*(mu^2)=eta tensor mu` over
`Y=y` gives, for almost every `y`,

```text
Law_Z((v(T^n y,T^n Z))_(n in Z))
 =Law((f(T^nX))_(n in Z)).                            (1.2)
```

The dual identity follows from `(D,Z)` product.  This is a statement about
the full countable orbit process, not only its time-zero marginal.  A
single conull set can be used because the target path space is standard and
the coordinate family is countable.

The tensor `v` is bounded.  Consequently (1.2) implies equality of every
finite bounded mixed moment at arbitrary time lists.  No moment-
determinacy inference is needed: equality of process laws was proved first.

---

## 2. Bounded minimal Schmidt bases and ellipsoids

Start with the given bounded centered algebraic presentation of `v` and
choose a basis of its finite left coordinate span.  Expressing the right
coefficients in that basis produces a minimal decomposition

```text
v(y,z)=sum_(r=1)^R conjugate(g_r(y))h_r(z)
      =G(y)^*H(z),                                      (2.1)
```

in which both coefficient families remain bounded and centered.  Minimality
is exactly linear independence of both families.

Put

```text
C_G=int GG^*dmu,             C_H=int HH^*dmu.          (2.2)
```

For any nonzero coefficient vector `c`,

```text
c^*C_Gc=||c^*G||_2^2>0,
c^*C_Hc=||c^*H||_2^2>0,                                (2.3)
```

so both matrices are positive definite.

The time-zero section laws from Section 1 give

```text
G(y)^*C_HG(y)=||f||_2^2,
H(z)^*C_GH(z)=||f||_2^2                               (2.4)
```

almost everywhere.  Hence the whitened coefficient fields lie on fixed
finite-dimensional spheres.

This is only pointwise range compactness.  It does not say that
`span{g_r}` is invariant under Koopman, that `G(Tx)` is a function of
`G(x)`, or that one fixed matrix advances the coefficient field.  A compact
alphabet can support an infinite-dimensional mixing zero-entropy process.

---

## 3. Projection collision and static homogeneous supports

The four-point example in R-830 checks exactly.  Its support is centered,
the two coordinate projections have the same multiset, and the covariance

```text
[115 -25; -25 115]                                    (3.1)
```

is positive definite.  Every linear symmetry must permute the four support
points.  The product of all six nonzero pair determinants forces
`|det A|=1`; the four distinct incident determinant multisets then fix each
point.  Two support points are independent, so `A=I`.  A complex matrix
mapping the support to itself is automatically real because it maps two
independent real vectors to real vectors.

Thus equality of two scalar projection laws need not place the directions
in one orbit of the full linear symmetry group.

The balanced rank-two matrix from R-823 also has the displayed factorization
with axis and corner coefficient supports.  Every row and column has the
same balanced sign law, and both supports are finite dihedral orbits.  This
is a valid two-sided static section-law firewall.  Its iid time lift has
complete process privacy, but positive entropy and no separated scalar-
power graph origin.  A finite homogeneous time-zero support does not make
the shift a group rotation or algebraic automorphism.

---

## 4. Minimal product presentations and autotopies

Suppose two minimal presentations agree in `L2(mu^2)`:

```text
G_1(y)^*H_1(z)=G_2(y)^*H_2(z).                       (4.1)
```

The left slice space is

```text
span{conjugate(g_(1,r))}
 =span{conjugate(g_(2,r))}.                          (4.2)
```

Minimality gives a unique `B in GL_R(C)` with

```text
conjugate(G_2)=B conjugate(G_1).                      (4.3)
```

Set `A=conjugate(B)`.  Then `G_2=AG_1`.  Substitution into (4.1) and
linear independence of the conjugated left coefficients gives

```text
B^T H_2=H_1,
H_2=B^(-T)H_1=A^(-*)H_1.                             (4.4)
```

This also proves uniqueness of `A`.

If a fixed product-base identity

```text
v(T^p y,T^qz)=v(y,z)                  mu^2-a.e.       (4.5)
```

holds, apply (4.3)--(4.4) to
`G_2=G o T^p`, `H_2=H o T^q`.  If `p!=0`, the nonzero centered space
`E_G=span{g_r}` is invariant under `U^p`; if `p=0`, then `q!=0` and
`E_H` is invariant under `U^q`.  A nonzero power of a weakly mixing
transformation has no nonconstant finite-dimensional invariant subspace.
Thus a fixed product autotopy forces `v=0`.

No norm attainment of a coefficient matrix and no entropy input is used.

---

## 5. Grassmann escape

For a nonzero `R`-dimensional centered subspace `E`, mixing gives

```text
Tr(P_E P_(U^nE))
 =sum_(r,s)|<e_r,U^n e_s>|^2 ->0.                    (5.1)
```

Therefore

```text
||P_E-P_(U^nE)||_(HS)^2
 =2R-2Tr(P_E P_(U^nE))->2R.                         (5.2)
```

If the orbit in the norm Grassmannian were totally bounded, one ball in a
finite sufficiently fine cover would contain `U^mE,U^nE` with `|n-m|`
arbitrarily large.  Translating by `U^(-m)` would make `E` and
`U^(n-m)E` close, contradicting (5.2).

This excludes compactness of the Koopman packet orbit.  It does not exclude
compactness of the pointwise range of `G`; a measurable relation
`G(Tx)=A(x)G(x)` with a moving unitary is only a cocycle.

---

## 6. Rank-two graph-restriction firewall

The matrices `M,N` in R-830 are symmetric, have every row and column sum
zero, and both have rank two.  Their diagonal restrictions agree exactly,
while

```text
rank([M N])=3,
||M-N||_(L2(mu^2))^2=1/2.                            (6.1)
```

Thus their left Schmidt spaces differ; symmetry gives different right
spaces as well.  Restriction to the diagonal graph has erased a positive
product-space distance and the coefficient packets.

For an arbitrary invertible graph `z=pi(y)`, relabel the second coordinate
by `pi`; row/column centering and Schmidt rank are preserved.  Hence the
restriction map on centered rank-two kernels is noninjective on every such
singular carrier.

The scope is deliberately narrow.  `M,N` are not asserted to be
`v o(T^p times T^q)` and `v` for one kernel and one mixing transformation;
they do not satisfy the complete process constraints and are not a graph-
origin joining.  They refute only the proof step

```text
equality on one graph + finite rank
 -> shared product Schmidt spaces.                         (6.2)
```

The actual orbit relation and complete process laws are extra inputs.  Using
them uniformly along a moving family of singular graphs is precisely the
open identifiability gate.

---

## 7. Final ledger

```text
complete process section-law disintegration;                 VERIFIED

bounded centered minimal Schmidt bases;                       VERIFIED

positive-definite covariance ellipsoids;                      VERIFIED

equal projection laws force a vector-law symmetry;            FALSE

static homogeneous coefficient support gives a fixed
dynamical matrix action;                                      FALSE

minimal product presentation has unique GL_R change of basis; VERIFIED

conjugation/right action A^(-*);                              VERIFIED

fixed nonzero product autotopy survives weak mixing;           FALSE

finite centered Koopman packet has norm-precompact orbit;      FALSE

singular graph restriction identifies rank-two Schmidt spaces; FALSE

rank-two firewall is an actual Koopman/graph counterexample;   FALSE

complete process laws + graph origin imply moving-graph
identifiability;                                               OPEN

fully lacunary attained decoder of rank at least two;          OPEN

threefold/multiple mixing theorem;                             OPEN

graph-origin counterexample;                                  NONE.
```

The corrected R-830 primary is accepted without further repair.

---

## 8. Frozen provenance

The repaired primary bundle and all R-833 audit artifacts are frozen in
`audit_finite_rank_section_law_r833.sha256`.
