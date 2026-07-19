# Hostile audit of R-698: chronology, residual exposure, and recursive width

## 0. Verdict

**REJECT the frozen report as written.**  Its main negative result is
correct: complete-address injectivity does not force exposure by the
physically licensed last/oldest letter, and for every `r>=4` it does not
even force exposure by some letter.  The chronology, the four-endpoint to
eight-cell link, the matching classification, the all-`r` constructions,
and the exact `r=3,4,5` counts all survive independent reconstruction.

The rejection is caused by a separate overstatement in Section 6.  The
displayed hypotheses there do **not** imply that a deterministic character
using fewer than `r` labels only in the top oldest coordinate descends to
zero.  A slice may be a new full-width deterministic character of
`mu_(n-1)`.  An explicit two-level parity tower below satisfies every
stated proper-product and marginal premise, has trivial base kernel, and
has a nonzero deterministic character of top width one.

The repair is local but logically necessary: require width `<r` in every
remaining recursive coordinate (or state explicitly that every induced
slice remains in the inductive thin class).  The R-698 residual does have
coordinate width at most four in every row and column address digit, so the
corrected recursive-thin lemma can still be relevant for `r>=5`.  That does
not make the current top-axis-only sentence true.

Audited primary hashes:

```text
321085d7ce73d8db2edd6d4d8ca48dadd4cc3e0b67b179abb6c1ca618311ad75  exposed_residual_r698.md
777f5b79a1b4ae1a2b8d36752502d3a5da2376c3a532da82aba23c5118eb31bc  verify_r698_exposed_residual.py
```

Independent checker:

```text
4d025432d2a445e664a9a9748ed8e9d5b3c6cafea6c4bb70a1a27aa71d4498eb  verify_audit_r698_exposed_residual.py
```

---

## 1. The chronological convention is correctly read

R-485 equation (4.2) writes the literal word coefficient as

```text
H_(iota,theta_1,...,theta_d)(m_0,...,m_d)
```

and immediately says that `m_d` is evaluated first.  Equations
(4.3)--(4.5) append a new letter by a right shift and apply the one-depth
classification at that rightmost, innermost letter.  Most importantly,
R-485 equation (4.6) distinguishes the licensed `AH` order from the
uncontrolled `HA` order: after an inner all-two letter has produced the
moving quadratic top form, an earlier non-all-two letter is not deleted by
the established slab argument.

R-435 gives the same statement at the joining level.  Its equations
(2.1)--(2.3) show that selecting another axis reverses

```text
lim_(m_2) lim_(m_1)    and    lim_(m_1) lim_(m_2).
```

Qualitative mixing gives no uniform estimate for the intervening moving
tests.  Thus a role relabelling is harmless, but a chronological axis
permutation is not licensed.

Accordingly, for a word `(theta_1,...,theta_d)`, the direct singleton
centering premise is a singleton in `theta_d`.  A singleton in some earlier
`theta_j` is not interchangeable with this premise.  R-698 does not claim
that no future one-`T` theorem could control that earlier letter; it claims
only that R-435/R-485 do not currently do so.  That scope is correct.

---

## 2. Complete addresses and the eight-cell residual

Let each all-two coordinate be a labelled perfect matching `M_q` of the
`2r` occurrences.  Two occurrences have the same label in coordinate `q`
exactly when they are the two endpoints of one edge of `M_q`.  Therefore
two occurrences have the same complete address exactly when their edge
belongs to every `M_q`.  This proves, without a counting approximation,

```text
complete address injective
  iff intersection_q E(M_q)=emptyset.                (2.1)
```

Now take two role edges with disjoint complete-address endpoint sets

```text
A={u_0,u_1},                 C={v_0,v_1}.
```

Over `F_2`, the residual index is

```text
(e_u0+e_u1) tensor (e_v0+e_v1)
 +(e_v0+e_v1) tensor (e_u0+e_u1).                    (2.2)
```

Its support is

```text
(A times C) disjoint-union (C times A),              (2.3)
```

so it has exactly eight cells.  There is no cancellation: the first
rectangle has its row endpoint in `A`, the second in `C`, and `A,C` are
disjoint.  The row and column endpoints of all eight cells are precisely
the same four complete addresses `A union C`.  Projecting those four
endpoints to digit `q` therefore gives exactly the restricted matching
label multiset on the four supporting occurrences.  This validates the
finite occurrence model used by R-698; it is not an unrelated four-point
proxy for (2.2).

There is a useful scope distinction.  Across the eight tensor cells, each
of the four endpoints occurs twice.  R-698 tests singleton exposure of the
four endpoint factors, as required by the proposed R-697 repair; it does
not assert that a singleton endpoint occurs only once among the eight
tensor cells.

---

## 3. Exact one-coordinate exposure criterion

For a four-set `S` and mate involution `sigma_M`, the possible restricted
profiles are only

```text
(2,2),      (2,1,1),      (1,1,1,1).
```

There is no singleton exactly when both matching edges meeting `S` stay
inside `S`, or equivalently

```text
sigma_M(S)=S.                                        (3.1)
```

For two matchings `P,Q`, no coordinate exposes `S` exactly when `S` is
invariant under both involutions, hence is a union of components of
`P union Q`.  If `P,Q` are edge-disjoint, every component is an alternating
even cycle of length at least four.  A four-set can then be a union of
components only by being one four-cycle component.  Thus the R-698
four-cycle classification is exact.

The independent checker exhausts (3.1) for every matching and every
four-subset on `6,8,10` vertices.  It also exhausts (2.1) for every ordered
pair of matchings at `r=3,4,5`, rather than testing only the reported
examples.

---

## 4. Minimal chronological and no-coordinate histories

Write the role matching as

```text
P={{a_i,b_i}:i in Z/rZ}
```

and take

```text
Q={{b_i,a_(i+1)}:i in Z/rZ}.
```

For every `r>=3`, `P,Q` are edge-disjoint and their union is one alternating
`2r`-cycle.  On

```text
S={a_0,b_0,a_1,b_1}
```

the profiles are

```text
P|S=(2,2),                    Q|S=(2,1,1).           (4.1)
```

Hence `(Q,P)` has injective complete addresses, its licensed last letter
`P` is unexposed, and its earlier letter `Q` is exposed.  No one-coordinate
all-two word is injective because both endpoints of each matching edge
share their sole label.  Depth two is therefore minimal when the initial
orientation is free.

If the prescribed prefix is the R-664 ordering `(P,Q)`, its last `Q`
letter exposes the residual for every second role: adjacent roles give
`(2,1,1)` and nonadjacent roles give `(1,1,1,1)`.  The continuation
`(P,Q,P)` is still injective and has unexposed last profile `(2,2)`, so the
reported depth-three statement is also correct.

For `r>=4`, replace the first part of `Q` by

```text
{b_0,a_1}, {b_1,a_0}
```

and put one cyclic rematching on roles `2,...,r-1`.  Then the first four
vertices form a four-cycle component of `P union Q`, while the complement
is an alternating `2(r-2)`-cycle.  Both profiles on `S` are `(2,2)`.  Any
alternating repetition containing `P,Q` stays injective and has no exposing
coordinate.  At `r=3`, a four-cycle would leave two vertices which both
matchings must join, contradicting edge-disjointness.  The threshold
`r=4` is sharp for this stronger construction.

The independent checker verifies the cyclic construction through `r=12`,
the four-cycle construction through `r=12`, and alternating repetitions
through depth nine.  The proofs above are uniform in `r`.

---

## 5. Exhaustive counts

Fix `P={01,23,...}` and `S={0,1,2,3}`.  Inclusion-exclusion gives the
number of perfect matchings avoiding all `r` edges of `P`:

```text
D_r=sum_(k=0)^r (-1)^k binom(r,k)(2(r-k)-1)!!.       (5.1)
```

The independent involution enumeration gives

| `r` | `(2,2)` | `(2,1,1)` | `(1,1,1,1)` | total |
|---:|---:|---:|---:|---:|
| 3 | 0 | 8 | 0 | 8 |
| 4 | 4 | 32 | 24 | 60 |
| 5 | 16 | 240 | 288 | 544 |

For a `(2,2)` restriction, `Q` must use one of the two cross-pairings on
`S`; its complement is an arbitrary matching avoiding the remaining
`r-2` role edges.  Hence that column is exactly `2D_(r-2)`.  Since `P` is
always `(2,2)` on `S`, every edge-disjoint `Q` is a last-`P` chronological
failure, while precisely the `(2,2)` column is a no-coordinate failure.
This reproduces `8/0`, `60/4`, and `544/16`.

---

## 6. Counterexample to the stated recursive-width lemma

The induction sentence in R-698 Section 6 uses only the premise that the
deterministic character has fewer than `r` labels in its current oldest
coordinate.  That is insufficient.

Let

```text
mu_0 = Haar(F_2),
V={x in F_2^r: sum_j x_j=0},
mu_1 = Haar(V),
mu_2 = Haar({(v_0,...,v_(r-1)) in V^r:
             sum_i v_i=0}).                          (6.1)
```

Every proper coordinate marginal of `mu_1` is product Haar on `F_2`.
Every proper slab marginal of `mu_2` is product `mu_1`: after prescribing
`k<r` slabs, there are exactly

```text
|V|^(r-k-1)                                           (6.2)
```

extensions.  Each one-slab marginal is `mu_1`.  The base deterministic
character kernel of `mu_0` is trivial.

Nevertheless take the nonzero ambient Walsh index

```text
b_(0,j)=1 for every j in [r],
b_(i,j)=0 for i!=0.                                  (6.3)
```

It uses only the single top slab `i=0`, so its top oldest-label width is
one.  But

```text
chi_b(v_0,...,v_(r-1))=(-1)^(sum_j (v_0)_j)=1        (6.4)
```

on all of `mu_2`, since `v_0 in V`.  Thus `b` is nonzero and deterministic
despite every premise stated in the paragraph.

The failed step is now visible: proper-product independence makes the
one-slab slice character deterministic under `mu_1`, but the slice in
(6.3) uses all `r` inner labels.  It is the new full-top parity kernel of
`mu_1`; the top-width induction hypothesis does not apply to it.  A trivial
kernel only at `mu_0` does not prevent new full-top kernels at intermediate
levels.

The intended repair is one of the following equivalent inductive scopes:

```text
the index has width <r in every recursive coordinate;

or

after every sequence of slices, the remaining index still has width <r
in its next oldest coordinate.                       (6.5)
```

Under (6.5), product independence makes every slice deterministic and the
same thin premise survives at the next level, so induction reaches the
trivial base kernel.  The R-698 residual is supported on four complete
address endpoints.  In each row or column address digit it therefore uses
at most four labels.  Hence it satisfies (6.5) when `r>=5`; the corrected
lemma is not contradicted by the matching counterhistories.

The independent checker enumerates the `r=5` law (6.1), verifies every
proper projection count, verifies (6.4), and separately enumerates the
two-level annihilator to confirm that every nonzero kernel element uses
all rows or all columns.  This last check illustrates exactly why the
all-coordinate condition repairs the displayed counterexample.

---

## 7. Final scope ledger

Accepted from R-698:

1. `phi` is injective exactly when the coordinate matchings have no common
   edge.
2. The residual has eight cells over four distinct complete-address
   endpoints, and coordinate exposure is correctly read from those four
   endpoints.
3. Only the last/rightmost letter is licensed by the current R-485
   one-depth centering rule; selecting an earlier exposing letter would use
   the unresolved `HA` operation or reverse ordered limits.
4. The cyclic `(Q,P)` history is a minimal chronological counterexample for
   every `r>=3`; `(P,Q,P)` is the first such continuation of the displayed
   R-664 prefix.
5. Four-cycle components give no-coordinate counterhistories for every
   `r>=4`, and the exhaustive counts are exact.
6. These are finite obstruction statements only.  They neither realize a
   surviving residual in one mixing automorphism nor rule out another
   origin-sensitive argument.

Rejected from the frozen wording:

```text
top oldest-label width < r + trivial base kernel
  => every deterministic character is zero.         (7.1)
```

The corrected recursive-all-coordinate thin version remains open to use in
the physical hierarchy, where the still-missing premise is the literal
oldest-axis provenance of the common face-square law.  Therefore the core
R-698 rejection of the exposed-coordinate salvage stands, but the frozen
report requires the Section 6 repair before it can be registered as
accepted.
