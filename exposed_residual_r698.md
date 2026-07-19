# R-698: exposed residual coordinates versus the physical oldest slab

## 0. Verdict

The proposed exposed-coordinate salvage is **false in the physical
chronological form**.

Let `R=P` be the fixed role matching on the `2r` occurrences and let `Q`
be the edge-disjoint cyclic matching used in R-664/R-693.  The complete
two-coordinate address is injective.  Nevertheless an alternating history
whose certified oldest-innermost letter is `P` has no singleton on the four
occurrences supporting

```text
b_i=a_0 tensor a_i+a_i tensor a_0.                  (0.1)
```

The restriction of that last letter is exactly `(2,2)`.  A `Q` coordinate
elsewhere in the word does expose the same four occurrences, but R-435 and
R-485 do not license moving the proper-slab argument to that coordinate:
one would have to cross the inner all-two `P` response, equivalently use
the unresolved `HA` operation or reverse ordered limits.

There is also a stronger finite obstruction.  For every `r>=4`, one may
choose edge-disjoint `P,Q` whose union has a four-cycle component.  Taking
the two role edges in that component, **neither** matching exposes a
singleton.  Hence no coordinate of any alternating `P,Q` word exposes the
residual, although the full word is injective.  At the requested arities,
the exact exhaustive counts for a fixed `P` and fixed two-role support are

```text
       edge-disjoint Q       last-P failures       no-coordinate failures
r=3            8                    8                         0
r=4           60                   60                         4
r=5          544                  544                        16.       (0.2)
```

Thus even granting that a singleton in the licensed innermost slab would
center the residual, injectivity and alternating rematching do not force
that premise.  This rejects only the R-697 exposed-coordinate repair; it
does not prove that a deterministic residual character survives in a
mixing one-`T` hierarchy by some other mechanism.

---

## 1. Exact address and residual model

Put

```text
O=[r] times {0,1},
R={{(i,0),(i,1)}:0<=i<r}.                            (1.1)
```

An all-two history letter `theta_q:O->[r]` is a labelled perfect matching
`M_q` of `O`.  The depth-`d` complete address is

```text
phi(x)=(theta_1(x),...,theta_d(x)) in [r]^d.          (1.2)
```

Because every matching edge has one label, two distinct occurrences have
the same complete address exactly when their pair is an edge of every
`M_q`.  Hence

```text
phi injective  iff  intersection_q E(M_q) is empty. (1.3)
```

In particular, a word containing two edge-disjoint matchings `P,Q` is
already injective; repeating either matching preserves injectivity.

For role `i`, write

```text
a_i=e_(phi(i,0))+e_(phi(i,1)).                       (1.4)
```

For `i!=0`, global injectivity makes the four addresses in `a_0,a_i`
distinct.  Therefore the residual (0.1) is nonzero, has eight square cells,
and is supported over the four underlying occurrences

```text
S_i={(0,0),(0,1),(i,0),(i,1)}.                       (1.5)
```

The question in this branch is whether a physically licensed coordinate
must give a singleton label on `S_i`.

To spell out the link exactly, put

```text
A_0={phi(0,0),phi(0,1)},       A_i={phi(i,0),phi(i,1)}. (1.6)
```

Injectivity gives `|A_0|=|A_i|=2` and `A_0 meet A_i=empty`.  Addition is
over `F_2`, so there is no cancellation between the two rectangles and

```text
supp(b_i)=(A_0 times A_i) disjoint-union (A_i times A_0),
|supp(b_i)|=2*2*2=8.                                  (1.7)
```

The `q`-th digit projection of the four row/column endpoints in (1.7) is
exactly the matching-label multiset `theta_q|S_i`.  Thus the profiles
below belong to the four complete-address endpoints underlying all eight
tensor cells, not to an unrelated occurrence model.  The checker builds
(1.7) and verifies its cardinality before testing exposure.

### 1.1 The exact one-coordinate criterion

For a perfect matching `M`, let `sigma_M` be its fixed-point-free mate
involution.  Restrict the matching labels to a four-set `S`.  Its only
possible multiplicity profiles are

```text
(2,2),             (2,1,1),             (1,1,1,1). (1.8)
```

There is no singleton if and only if

```text
sigma_M(S)=S.                                         (1.9)
```

Indeed, (1.9) says precisely that `M` induces two complete edges on `S`,
giving `(2,2)`.  If one vertex is matched outside `S`, its edge label occurs
only once on `S`.

For a word containing both `P` and `Q`, no coordinate exposes `S` if and
only if `S` is invariant under both mate involutions.  Equivalently, `S`
is a union of connected components of the graph `P union Q`.  If `P,Q`
are edge-disjoint and `|S|=4`, this is equivalent to:

```text
S is exactly the vertex set of a four-cycle component of P union Q. (1.10)
```

This classification is independent of edge labels and is valid for every
`r>=2`.

---

## 2. The physical chronology is the last letter, not a selectable letter

R-485 equation (4.2) writes the finite history as

```text
H_(iota,theta_1,...,theta_d)(m_0,...,m_d)            (2.1)
```

and its chronology ledger states that the coefficient is obtained in the
displayed order **with `m_d` evaluated first**.  Thus `theta_d` is the certified
oldest-innermost letter.  The base proper-family slab law is available in
that direction with all outer parameters frozen.

This is not a convention that may be changed after seeing the residual.
R-435 Sections 1--2 prove that the newer outer face embeddings carry the interlevel
forward/adjoint recursion but need not be jointly proper-product, and that
permuting coordinate axes exchanges nested weak limits.  R-485 makes the
same point in equations (4.4)--(4.6): a non-all-two/singleton letter is controlled
only when it is the innermost surviving letter.  Once an inner all-two
letter has produced a moving top form, deleting an exposing outer letter is
the unresolved chronological `HA` term.

Consequently the two statements

```text
some theta_j exposes S,                               (2.2)
theta_d exposes S                                    (2.3)
```

are dynamically inequivalent.  Only (2.3) supports the proposed direct
lower-order-mixing centering.  A `(2,2)` last profile may factor into two
proper slabs, but it supplies no certified singleton centered factor; the
two even within-slab pieces need not vanish.

---

## 3. Minimal chronological counterhistory for every `r>=3`

Number the occurrences as

```text
a_i=2i,       b_i=2i+1,       i in Z/rZ,             (3.1)
```

and now use `a_i,b_i` only as occurrence names, not the Walsh vectors of
(1.4).  Take

```text
P={{a_i,b_i}:i in Z/rZ}=R,
Q={{b_i,a_(i+1)}:i in Z/rZ}.                         (3.2)
```

The matchings are edge-disjoint for `r>=3`, and `P union Q` is one
alternating cycle of length `2r`.  Thus either word `(P,Q)` or `(Q,P)` has
`2r` distinct complete addresses.

Fix the residual between roles `0` and `1`, so

```text
S={a_0,b_0,a_1,b_1}.                                 (3.3)
```

Its profiles are

```text
P|S: (2,2),                   Q|S: (2,1,1).          (3.4)
```

Therefore the depth-two word

```text
(Q,P)                                                   (3.5)
```

is injective and has an unexposed certified last letter `P`.  The earlier
`Q` letter does expose `S`, making (3.5) the sharp finite witness to the
difference between (2.2) and (2.3).

A one-coordinate all-two word is never injective, since the endpoints of
each matching edge share their only address.  Hence depth two is minimal
when the starting orientation of the alternating word is free.

If one insists on the displayed R-664 order `(P,Q)`, then its last `Q`
letter exposes every `S_i` for `i!=0`: adjacent role pairs give `(2,1,1)`
and nonadjacent pairs give `(1,1,1,1)`.  But the first alternating
continuation

```text
(P,Q,P)                                                (3.6)
```

remains injective and has last profile `(2,2)`.  Thus depth three is the
minimal counterhistory with that prescribed prefix.  Reversing (3.6) or
selecting its middle coordinate is exactly the axis permutation excluded
by R-435.

The construction (3.2)--(3.6) works without change at `r=3,4,5` and at
every `r>=3`.  In particular it contains the literal cyclic `r=5` data of
R-664/R-693.

---

## 4. A stronger no-coordinate counterhistory for every `r>=4`

For `r>=4`, keep `P=R` and put a four-cycle on the first two roles:

```text
{b_0,a_1}, {b_1,a_0}.                                (4.1)
```

On the remaining roles `2,...,r-1`, let `Q` use the cycle

```text
{b_i,a_(i+1)}       (2<=i<r-1),
{b_(r-1),a_2}.                                        (4.2)
```

Then `P,Q` are edge-disjoint.  Their union has one four-cycle on `S` and
one cycle of length `2(r-2)` on the complement.  By (1.10),

```text
P|S=(2,2),             Q|S=(2,2).                    (4.3)
```

Every alternating word which contains both matchings is injective, yet no
coordinate in it exposes `S`, at any depth.

For `r=5`, an explicit zero-based ledger is

```text
P={01,23,45,67,89},
Q={12,03,56,78,49},
S={0,1,2,3}.                                          (4.4)
```

The ten `(P,Q)` addresses are distinct, while both restrictions to `S`
are two pairs.

The threshold `r=4` is sharp among `r>=3` for this stronger obstruction.
At `r=3`, a four-cycle component would leave two complementary vertices.
Both perfect matchings would then have to use the edge between those two
vertices, contradicting edge-disjointness.  Hence at `r=3` some coordinate
always exposes any four-set, but Section 3 shows that it need not be the
licensed one.

---

## 5. Exhaustive `r=3,4,5` ledger

Fix

```text
P={01,23,...,(2r-2)(2r-1)},       S={0,1,2,3}.       (5.1)
```

Let `D_r` be the number of perfect matchings `Q` avoiding all `r`
prescribed `P` edges.  Inclusion-exclusion gives

```text
D_r=sum_(k=0)^r (-1)^k binom(r,k)(2(r-k)-1)!!.        (5.2)
```

For every such `Q`, `(Q,P)` is injective and its last `P` profile is
`(2,2)`.  The exhaustive profiles of `Q|S` are

| `r` | `(2,2)` | `(2,1,1)` | `(1,1,1,1)` | total `D_r` |
|---:|---:|---:|---:|---:|
| 3 | 0 | 8 | 0 | 8 |
| 4 | 4 | 32 | 24 | 60 |
| 5 | 16 | 240 | 288 | 544 |

The `(2,2)` column has the closed form

```text
2D_(r-2).                                             (5.3)
```

Indeed `Q` has two cross-pairings of the four vertices in `S`, after
which its complement is any matching avoiding the remaining `r-2` role
edges.  Equations (5.2)--(5.3) give respectively `0,4,16` strong failures
at `r=3,4,5`.

The checker exhausts more than this table.  For every perfect matching and
every four-subset at `r=3,4,5`, it verifies the equivalence (1.9).  For
every edge-disjoint `Q`, it verifies injectivity, the profile ledger, and
the component characterization (1.10).  It also constructs (3.2) at all
three requested arities and (4.1)--(4.2) through `r=8`, and checks that
arbitrary alternating repetitions preserve the asserted properties.

---

## 6. Scope of the rejection

The finite conclusion is exact:

```text
global complete-address injectivity
    does not imply singleton exposure by the oldest letter;             (6.1)

for r>=4 it does not even imply singleton exposure by some letter.       (6.2)
```

Neither conclusion uses positivity, a choice of signs, or a positive-time
chamber.  It therefore applies unchanged to arbitrary signed histories.
The obstruction is also stable under appending further alternating
all-two coordinates.

What is rejected is the inference

```text
nonzero deterministic residual b_i
  + injective alternating P/Q history
  => licensed singleton slab
  => b_i is centered.                                  (6.3)
```

The first arrow fails.  This does not show that `b_i` can occur along the
original bad row, that it remains deterministic in an actual mixing
system, or that no different one-`T` argument can exclude it.

In particular, this audit does **not** reject the following separate
abstract recursive-width lemma.  If a law `mu_n` literally has
proper-product marginals on every proper family of its oldest slabs, every
one-slab marginal is `mu_(n-1)`, the base deterministic-character kernel
is trivial, **and the character has width less than `r` in every
chronological coordinate (equivalently, every nonzero slice produced by
the recursion has width less than `r` in the next oldest coordinate),**
then it descends slice by slice to zero.  Independence makes each
unit-modulus slice character deterministic; the all-coordinate width
hypothesis licenses induction in `mu_(n-1)`.  Merely having width less than
`r` in the first oldest axis is insufficient: a later slice may contain a
full-label parity character.  The `(2,2)` examples above do not contradict
the corrected argument, and the residual (1.7) has width at most four in
every row and column address digit, so this conditional lemma is
potentially relevant when `r>=5`.

Its physical premise is additional.  The one-role marginal of the proposed
common face square has not thereby been identified with the literal
recursively proper `mu_(2d)` in the required oldest-axis order.  Making that
identification is a one-`T` same-source/ordered-limit theorem, not a fact
about the finite injective address.  R-435 is exactly why newest face
naturality cannot silently supply it.  Thus a successful different argument
could use such a proved recursive-law provenance, a pair-sector analogue of
R-172, or a direct exclusion of the residual annihilator.  It cannot be
supplied merely by choosing an exposing outer coordinate of the finite word.

The exact checker is

```text
verify_r698_exposed_residual.py.                       (6.4)
```

**R-698 status.**  Completed negative audit.  The possible R-697 salvage
by an exposed chronological coordinate fails already at the minimal
injective cyclic history, and the stronger coordinate-free claim has
four-cycle counterhistories at every `r>=4`, including the target `r=5`.
