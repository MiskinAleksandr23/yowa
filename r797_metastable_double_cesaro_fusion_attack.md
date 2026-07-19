# R-797: metastability does not cross the double limit or the crossed partition

## 0. Verdict

R-795's double-limit wall has an exact metastable formulation.  For a
finite Cesaro block `1<=a<=M`, literal graph WOT convergence supplies a tail
of row tuples which approximates every required moment in that block.  For
each one fixed row tuple, source ergodicity supplies a sufficiently long
Cesaro block on which its **centered** common-translation correlation is
small.  The centered fusion asks for one pair `(M,mathbf j)` satisfying both
requirements simultaneously.  Neither pointwise statement supplies it.

If `N(M,epsilon)` is a graph-approximation threshold and
`Rmathbf j(epsilon)` is a mean-ergodic threshold, the two known arrows are

```text
mathbf j>=N(M,epsilon)  -> correct graph moments for a<=M,
M>=Rmathbf j(epsilon)   -> small fixed-row Cesaro mean.          (0.1)
```

One needs a solution of the circular inequalities in (0.1).  The bounded
array `c_(j,a)=1_(a<=j)` has both pointwise properties and no such fusion
along the cofinal requirement `j>=max(J_0,2M)`: every admissible rectangle
has average one, although every fixed row has Cesaro mean zero.

This is only the first half of the obstruction.  A fixed-row ergodic
average of the complete coefficient does not generally tend to zero: it
tends to a constant `R_(mathbf j)` obtained by factoring the endpoints by
the translated halves `D|E`.  The comparison term is factored by the
independent-anchor partition `A|A'`.  These crossed `4+4` factorizations
need not agree; R-795's exact stress gives `R=36-16=20`.  Hence even a
uniform solution of the centered inequalities in (0.1) cannot by itself
force the complete R-794 coefficient to be small.

Banach--Saks, Mazur convex blocks, and Komlos subsequences do not solve this
while preserving the literal witness.  They produce averages of late graph
rows, hence mixtures of graph joinings or averaged row functions.  The
target is a product/nonlinear norm attached to one row tuple.  Small norm of
a convex average does not imply a small constituent, and the cross terms in
a correlation of averaged functions are not the diagonal same-row
correlations.  Phase-aligning the persistent scalar keeps the scalar under
convexification but does not restore a single graph row.

Diagonal Cesaro rectangles have the same circularity.  If the rows are
fixed first, one can make the translation side long enough.  If the
translation rectangle is enlarged, the graph approximation requires later
rows and resets the unknown ergodic scale.  A triangular diagonal gives
pointwise finite-catalogue accuracy, not an intersection theorem.

WAP does not add the missing uniformity.  For every fixed row tuple,

```text
a -> <K_(mathbf j)^0,V^aH_(mathbf j)^0>             (0.2)
```

is a mixing matrix coefficient and therefore lies in `c_0(Z) subset WAP`.
The WAP double-limit criterion concerns translates of one fixed WAP
function.  Here the function itself changes with `mathbf j`, and the family
need not be relatively weakly compact in `c_0`.  For the bilateral mixing
shift and normalized interval vectors,

```text
u_j=j^(-1/2)sum_(t=1)^j e_t,
<u_j,U^a u_j>=(1-|a|/j)_+,                         (0.3)
```

so the two iterated limits are one and zero.  Bounded Bernoulli majority
windows give the same functional-analytic firewall inside a mixing Koopman
system.  These moving vectors are not asserted to be literal full-top graph
rows.

One clean direct sufficient input is the explicit **complete**
cofinal-intersection property
`G_metastable-same-row-Cesaro-intersection`: for every accuracy, translation
scale, and row-tail cutoff, some finite translation rectangle and one
literal row tuple beyond that cutoff simultaneously approximate all R-794
moments and have small average of the complete common-anchor-minus-product
coefficient.  This property already includes cancellation of the crossed
constant `R_(mathbf j)`; it is not a consequence of centered ergodicity.

A cleaner stronger estimate for the **centered half only** is uniform mean
ergodicity of the moving row catalogue,

```text
sup_(mathbf j in late catalogue)||A_M H_(mathbf j)^0||_2 ->0,
A_M=M^(-1)sum_(a=1)^M V^a.                          (0.4)
```

Norm precompactness, or a uniform exclusion of spectral mass near `1`,
would imply (0.4).  It would not identify the residual crossed partitions.
The frozen machinery supplies neither part.  R-771 registers
precompactness only as a sufficient open branch; R-785 and R-795 show why
finite-depth accuracy and same-row provenance do not imply it.

Thus the centered quantitative fusion attack remains open at (0.1), and a
finite-depth crossed residual can remain after it.  R-799 proves, however,
that the **complete** post-interchange residual is a source-tensor variance
which tends to zero across every growing distinct packet.  Hence no exact
cross-partition identity is needed for the adaptive asymptotic route.  Its
analytic frontier is the centered fusion in (0.1); its separate chronology
frontier is persistence of the upstream marked scalar under the selected
good continuation.  No graph joining is averaged and then silently called
a graph row, the persistent scalar is not discarded.  No universal
multiple-mixing theorem is proved, and no graph-origin counterexample is
claimed.

---

## 1. Exact metastable quantifiers

Fix one R-795 finite polarized full-top catalogue.  Let
`C_(mathbf j,a)` denote the complete common-anchor minus disconnected
physical coefficient pulled back through one legal **compound** row ledger
`mathbf j` from the original graph sequence.  Its `eta` summand uses four
late rows over one common physical anchor; its `m` summand is the product of
two corresponding two-row pullbacks, equivalently two independent anchors.
The symbol `mathbf j` collects every row used in both sides.  The coefficient
includes every polarization, reader, conjugate, and collision grouping; no
individual signed summand is used as a substitute for the complete
coefficient.

For every `M` and `epsilon>0`, pointwise graph convergence on the finite
catalogue gives a threshold `N(M,epsilon)` such that an admissible nested
tuple beyond that threshold obeys

```text
max_(1<=a<=M)|C_(mathbf j,a)-C_infinity(a)|<epsilon. (1.1)
```

Here `C_infinity(a)` is the fixed post-`Q` coefficient entering R-794.  No
bound on the growth of `N(M,epsilon)` is available.

The max-norm accuracy in (1.1) is the convenient stronger condition supplied
by literal finite-catalogue WOT convergence.  Logically, the final argument
would need only the averaged accuracy

```text
|M^(-1)sum_(a<=M)(C_(mathbf j,a)-C_infinity(a))|<epsilon.       (1.1a)
```

Accordingly the gate below is a clean direct sufficient formulation, not a
claim of literal logical minimality.

For each fixed `mathbf j`, common-row translation writes the centered part
as a finite sum of

```text
<K_(mathbf j)^0,V^aH_(mathbf j)^0>.                (1.2)
```

The mean ergodic theorem gives a threshold `Rmathbf j(epsilon)` such that
the Cesaro average of (1.2) is small after that threshold.  Again no bound
is uniform in `mathbf j`.

After expanding the finite catalogue, the complete coefficient has the
typed decomposition

```text
C_(mathbf j,a)=C_(mathbf j,a)^0+R_(mathbf j),        (1.2a)
```

where `C^0` is the sum of centered correlations of type (1.2), while
`R_(mathbf j)` is the difference of the two factored constant sums:

```text
R_(mathbf j)
 =sum_(i,j)[(int D_(i,j)deta_j)(int E_(i,j)deta_j)
            -(int D_(i,j)dm_j)(int E_(i,j)dm_j)].   (1.2b)
```

Here `eta_j,m_j` denote the corresponding common-anchor and
independent-anchor finite-row pullback laws.  The inherited coefficients
and conjugations are suppressed in (1.2b).
The first product is organized by `D|E`; the second retains the crossed
independent-anchor organization `A|A'`.  Fixed-row ergodicity proves

```text
avg_(a<=M) C_(mathbf j,a) -> R_(mathbf j),
```

not convergence to zero.  Proper-face productness does not imply
`R_(mathbf j)=0` for the complete full top.

The clean direct fusion statement is:

### `G_metastable-same-row-Cesaro-intersection`

For every `epsilon>0`, `L`, and row-tail cutoff `J_0`, there exist `M>=L`
and one admissible literal row tuple `mathbf j` whose every component is
beyond both `J_0` and `N(M,epsilon)` such that

```text
|M^(-1)sum_(a=1)^M C_(mathbf j,a)|<epsilon.          (1.3)
```

Equations (1.1) and (1.3) then imply that the corresponding finite Cesaro
average of `C_infinity` is small.  Sending `L,J_0` cofinally and repeating
for the finite R-794 catalogue forces its invariant number `E_d^inv` to
vanish, after which R-794 chooses the physical spacer.  Thus (1.3) is a
sufficient **complete** gate.  It already demands that the centered fusion
and the crossed constant (1.2b) cancel together; fixed-row ergodicity
supplies only the former.

The scalar array

```text
c_(j,a)=1_(a<=j),              N(M,epsilon)=2M       (1.4)
```

passes every separate test:

```text
for fixed a:  c_(j,a)->1,
for fixed j:  avg_(a<=M)c_(j,a)->0.                 (1.5)
```

But every `j>=max(J_0,N(M,epsilon))` has average one on `a<=M`.  Therefore
the logical implication `(1.1)+(fixed-row centered ergodicity) -> (1.3)`
is false even with an arbitrary cofinal row-tail cutoff.  This scalar stress
has `R_(j)=0`; in the literal problem the independent crossed residual creates
an additional obstruction.  Literal graph structure may exclude (1.4),
but no frozen lemma does so.

The use of an initial interval is inessential.  For translated rectangles
`A<a<=A+M`, replace `N(M,epsilon)` by the threshold for that finite offset
catalogue.  Its dependence on both `A` and `M` produces the same circular
intersection problem.

---

## 2. Banach--Saks and Mazur convex blocks

The row pullbacks `K_(mathbf j)^0,H_(mathbf j)^0` are uniformly bounded in
`L2`.  After a subsequence, the pairs converge weakly in `L2 direct_sum L2`.
Banach--Saks gives convex or arithmetic blocks which converge strongly.
Mazur's lemma gives finite convex blocks approximating a weak limit in
norm.  Neither conclusion has the required type.

If

```text
bar K=sum_s lambda_s K_s,
bar H=sum_s lambda_s H_s,                           (2.1)
```

then

```text
<bar K,V^a bar H>
 =sum_(s,t)lambda_s lambda_t<K_s,V^aH_t>.           (2.2)
```

The target row mixture is instead

```text
sum_s lambda_s<K_s,V^aH_s>.                        (2.3)
```

All off-diagonal row pairs in (2.2) are new objects with no one-row origin.
Strong convergence of (2.1) controls (2.2), not (2.3).

One may convexify the graph measures themselves so that (2.3) is linear.
The result is a mixture of graph joinings, not a graph joining.  The
same-row multiplication identities used by R-795 are then available only
inside each summand.  If the final quantity were the average of nonnegative
constituent energies, a Markov selection could return one good row.  Mazur
instead makes the norm of an averaged vector small:

```text
||sum_s lambda_s y_s||^2<=sum_s lambda_s||y_s||^2. (2.4)
```

The reverse inference is false.  Orthogonal or cancelling `y_s` can have a
small average while every constituent has norm one.

The persistent scalar does not authorize this replacement.  After passing
to one phase sector, suppose

```text
Re <m,y_s>>=delta.                                  (2.5)
```

Convex blocks preserve (2.5), so their strong limit may retain a nonzero
common component.  But (2.5) selects no constituent satisfying a separate
small-energy property which is known only for the convex **norm** in (2.4).
A new simultaneous selection inequality would be required.

---

## 3. Komlos and almost-sure row averages

Uniform `L_infinity` bounds allow Komlos-type subsequences whose Cesaro row
averages converge almost surely (after the usual `L1` formulation).  This
again constructs

```text
q^(-1)sum_(s<=q)K_s,
q^(-1)sum_(s<=q)H_s,                               (3.1)
```

or averages of the row pullback coefficients.  It does not produce one
index `s` with uniform translation control.  Rademacher functions have
almost-sure Cesaro average zero while every constituent has norm one; the
same phenomenon is compatible with a retained fixed component as in
Section 2.

More importantly, a Komlos average changes the literal conditional kernel.
Products and conditional squares of (3.1) contain cross-row terms.  They
are not the conditional square of one row and cannot be inserted into the
same-sequence origin certificate.  Thus almost-sure convergence is not the
missing single-row fusion.

---

## 4. Diagonal Cesaro rectangles

Take a finite set of late row tuples.  Since each tuple is fixed, choose a
translation length large enough that all their centered Cesaro correlations
are small.  This gives a good finite rectangle with the order

```text
rows fixed -> translation length chosen.                       (4.1)
```

To compare that rectangle with the post-`Q` invariant, however, those same
rows must approximate every offset in the rectangle.  Graph WOT convergence
provides this in the reverse order

```text
translation rectangle fixed -> rows chosen later.             (4.2)
```

Alternating (4.1) and (4.2) can make both scales grow forever without a
fixed point.  Compactness of the joining space only produces cluster
points; it supplies no modulus relating the two thresholds.  Averaging over
more row indices does not help because graph-sequence indices carry no
Folner structure and row averaging changes the witness.

This is a genuine metastability problem, not a failure to diagonalize a
countable list.  Ordinary diagonalization satisfies every previously fixed
finite rectangle, whereas (1.3) asks a row beyond an arbitrary new cutoff
`J_0` to be good on the very rectangle whose size forced that row selection.

---

## 5. WAP and the weakest clean estimates for the centered half

For fixed `mathbf j`, (1.2) is a coefficient of the one source Koopman
unitary and belongs to `c_0` by mixing.  WAP's double-limit criterion would
apply uniformly only if the entire family in (0.2) were contained in one
relatively weakly compact translation orbit, or if the two parameters came
from translations of one fixed WAP function.  The graph-row label has no
such additive action.

The exact interval-vector example (0.3) lives in the bilateral shift, whose
matrix coefficients vanish at infinity.  Every row coefficient is finitely
supported and hence WAP, but the family converges pointwise to the constant
one and has no weakly convergent subsequence in `c_0`.  Thus

```text
each row is WAP  -> equi-WAP / double-limit interchange;       FALSE. (5.1)
```

A clean sufficient replacement for the **centered** metastable intersection
is

```text
lim_(M->infinity) sup_(mathbf j in C_late)
 ||A_M H_(mathbf j)^0||_2=0.                       (5.2)
```

Uniform boundedness of `K_(mathbf j)^0` then kills every centered coefficient
in (1.2), uniformly in the late row tuple.  It does not kill
`R_(mathbf j)` in (1.2b).  It is enough for this centered conclusion that
the centered `H` catalogue be norm precompact: a finite net reduces (5.2)
to the ordinary mean ergodic theorem.  A spectral sufficient condition for
the same centered conclusion is uniform tightness away from the invariant
point, for example

```text
lim_(theta downarrow 0) sup_(mathbf j)
 sigma_(Hmathbf j^0)({z:|z-1|<theta})=0,            (5.3)
```

together with zero invariant projection.  The standard Cesaro multiplier
bound then proves (5.2).

Condition (5.2) is stronger than the centered part of (1.3), but it is
logically incomparable with the complete gate unless the residual is also
controlled.  A clean sufficient composite route is (5.2) together with

```text
lim_(J->infinity) sup_(mathbf j beyond J)|R_(mathbf j)|=0.       (5.4)
```

Then one first chooses `M` uniformly for the centered catalogue and next
chooses an accurate row tuple in an arbitrarily late tail; the complete
average in (1.3) is small.  Condition (5.4) is precisely a complete
cross-partition/full-top statement, not a spectral estimate.  The R-795
`Z/3Z` stress has centered part zero after averaging but residual
`36-16=20`, proving that proper-face algebra does not imply (5.4).

### R-799 asymptotic alternative

Condition (5.4) is sufficient for the complete cofinal gate at one fixed
stage, but it is stronger than needed across the growing packet.  Define
the centered cofinal subgate

### `G_metastable-centered-same-row-Cesaro-intersection`

by the quantifiers of (1.3), including every `epsilon,L,J_0` and the whole
finite graph-accuracy catalogue, but require only

```text
|M^(-1)sum_(a=1)^M C_(mathbf j,a)^0|<epsilon.       (5.5)
```

R-799 proves that after this centered interchange the limiting complete
constant has the exact Gram-variance form `R_d^fac` and, for every growing
distinct packet,

```text
R_d^fac->0.                                         (5.6)
```

Its weakened R-794 proposition then uses `E_d^inv->0`, rather than exact
finite-depth equality `E_d^inv=0`, to choose arbitrarily large physical
spacers with `b_d->0`.  Thus (5.5) plus the R-799 source-tensor estimate
bypasses both the complete gate (1.3) and the uniform finite-row residual
condition (5.4).  It does not prove (5.5), and selecting those good spacers
still requires a separate bridge preserving the upstream marked scalar.

Condition (5.2) is one clean uniform Hilbert estimate for the centered half
in the frozen machinery.  None of source mixing,
pointwise graph WOT convergence,
finite-catalogue same-row realization, positivity, boundedness, or WAP of
each individual coefficient implies (5.2).  Establishing it from literal
full-top graph origin would be a new theorem-strength input.  R-799 would
then handle the crossed residual across depth; the packet-persistence
chronology would remain separate.

---

## 6. Final ledger

```text
finite a-catalogue
 -> cofinal tail of accurate literal graph rows;                 PROVED

one fixed literal graph row
 -> eventual centered Cesaro decorrelation;                      PROVED

one fixed literal graph row
 -> complete Cesaro coefficient tends to zero;                   FALSE
                                      limit is R_(mathbf j)

finite-catalogue tail + fixed-row centered decorrelation
 -> one simultaneous cofinal centered rectangle;                 FALSE
                                      array (1.4)

complete cofinal gate (1.3), including every row tail J_0
 -> E_d^inv=0;                                                    SUFFICIENT

Banach--Saks / Mazur
 -> strongly convergent convex row blocks;                        PROVED

strong convex row blocks
 -> one good literal graph row;                                  FALSE

Komlos
 -> one good literal graph row preserving products;              FALSE

diagonal rectangle alternation
 -> bounded fusion scales;                                        NO

each fixed-row coefficient in c0 subset WAP
 -> uniform WAP double-limit criterion;                          FALSE
                                      interval vectors (0.3)

norm-precompact centered row catalogue
 -> uniform mean ergodicity (5.2);                               PROVED

uniform spectral exclusion (5.3)
 -> uniform mean ergodicity (5.2);                               PROVED

uniform mean ergodicity (5.2)
 -> complete cofinal gate (1.3);                                 FALSE
                                      crossed residual remains

uniform mean ergodicity (5.2)
 -> centered cofinal gate (5.5);                                 SUFFICIENT

proper-face productness
 -> residual estimate (5.4);                                    FALSE
                                      Z/3Z stress: 36-16=20

(5.2) together with residual estimate (5.4)
 -> complete cofinal gate (1.3);                                 SUFFICIENT

growing distinct packet after centered interchange
 -> post-interchange residual R_d^fac->0;                        PROVED
                                      R-799

centered cofinal gate (5.5) + R-799
 -> E_d^inv->0 and adaptive physical b_d->0;                     SUFFICIENT

adaptive good-spacer packet
 -> retains upstream marked scalar;                              OPEN

frozen same-row graph machinery
 -> (1.3), (5.2), (5.3), (5.4), or (5.5);                       OPEN

clean complete direct gate
 -> G_metastable-same-row-Cesaro-intersection;                    OPEN.

weaker asymptotic analytic frontier
 -> centered fusion (5.5) plus licensed packet chronology;       OPEN.
```

## Frozen inputs

```text
r795_literal_graph_invariant_release_attack.md
r798_uniform_spectral_exclusion_graph_origin_attack.md
r799_crossed_partition_gram_variance_attack.md
r794_direct_adaptive_physical_diagonal_attack.md
r785_finite_depth_graph_cycle_infinite_consistency_firewall.md
```
