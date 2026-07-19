# R-437: compatible face direction and the rectangular double limit

## 0. Outcome

Let `r>=3` be a least possibly failed mixing order, normalize a marked row
by `p_0(m)=0`, and suppose

```text
Delta_(p(m))->lambda in P_r,                           (0.1)
```

where every proper marginal of `lambda` is product.  For a nonempty proper
set `A subsetneq [r]`, a depth-two grid test is

```text
K_f(m,n)=int_X product_(i in [r],a in A)
 f_(i,a)(T^(p_i(m)+p_a(n))x)dmu(x).                   (0.2)
```

The two iterated limits have an exact interpretation.  Put
`S=T^(times r)` on `(X^r,lambda)` and

```text
H_a(z)=product_(i<r) f_(i,a)(z_i).                    (0.3)
```

Then the chronological order used by the physical face hierarchy is

```text
lim_n lim_m K_f(m,n)
 =lim_n int_(X^r) product_(a in A)
             H_a(S^(p_a(n))z) dlambda(z).             (0.4)
```

The reverse order is completely determined by lower-order mixing:

```text
lim_m lim_n K_f(m,n)=product_(a in A) lambda(H_a).    (0.5)
```

Thus commuting the limits is **equivalent**, on rectangle tests, to
mixing of the diagonal system `(X^r,lambda,S)` along the proper marked
subrow `p_A(n)`.  For `|A|=2` it already requires two-point mixing of this
cluster system.  Proper marginals of `lambda` do not imply even its
ergodicity under `S`; they are statements inside one time slice, whereas
(0.4) compares complete top sectors at different diagonal times.

R-427 does give a nontrivial compatible-face theorem, but only below an
exact cell-count threshold.  If a grid test uses a cell set
`E subset [r] times A` with

```text
|E|<=r,                                                (0.6)
```

then it is one fixed `|E|`-point correlation

```text
C_f(alpha_m+beta_n),
alpha_m(i,a)=p_i(m),       beta_n(i,a)=p_a(n).         (0.7)
```

R-427's WAP theorem applies because `T` is mixing below `|E|`.  It commutes
the two Fubini limits.  If `E` meets at least two outer columns, every
column uses a proper set of row roles, and the common value is the product
of all cell means.  Hence the actual outer grid has product law on every
cross-column marginal involving at most `r` individual cells.  Complete
independence of two slabs first asks for tests on as many as `2r` cells,
outside this WAP range.

Grouping the full grid into only `r` row observables does not lower the
arity.  The grouped functions

```text
F_(i,n)=product_(a in A) U^(p_a(n))f_(i,a)             (0.8)
```

move with `n`.  R-427 proves WAP for each fixed tuple of observables, not
uniform weak compactness for this moving family.  Equivalently, applying
R-427 directly at arity `r|A|` would require mixing at order `r`, the very
order represented by the nonproduct `lambda`.

There is a genuinely dynamic same-row commutation beyond (0.6).
R-425's conditional two-star proves that the two orders commute on the
L-shaped grid consisting of the common zero anchor and two row arms:

```text
lim_m lim_n int a Q_mh_1 Q_nh_2 dmu
 =lim_n lim_m int a Q_mh_1 Q_nh_2 dmu
 =int a(Qh_1)(Qh_2)dmu.                               (0.9)
```

This uses `1+2(r-1)` sites and therefore is not a consequence of the
cell-count WAP theorem.  It is also not the rectangular identity: (0.9)
contains the times `p_i(m)` and `p_i(n)`, while (0.2) additionally contains
all interior sums `p_i(m)+p_a(n)`.  Those interior cells turn the fixed
anchor tests in the proof of (0.9) into moving block tests and remove the
successive conditional-expectation calculation.

The exact finite marked graph maps still commute.  They act on a natural
two-direction grid phase.  If that **whole grid phase** were WAP, its two
Ellis limits would be continuous commuting maps, and (0.4)--(0.5) would
agree.  This is an exact sufficient dynamic theorem.  R-427 establishes
WAP for the `r`-cell graph hull, not for the `r|A|`-cell grid phase.
R-340/R-350 already show that support, collision laws, arbitrary graph
approximability, and the finite commuting square do not supply this larger
WAP property.

R-438 gives another, deliberately restricted, high-cell repair: uniform
complete-grid averages and their fourth powers are invariant under
transposing the two depth axes.  That symmetry evaluates the physical
fourth-law statistic without making arbitrary marked rectangles commute.
It is compatible with, and does not weaken, criterion (0.4)--(0.5).

The conditional-square arity lift does not change the conclusion.  It
constructs a new high-arity proper-product cluster by an ordered two-star
limit, but the ambient transformation still fails at its old least order,
and the new cluster's diagonal action is not proved mixing.  It therefore
provides (0.9), not the interior rectangular interchange.

Status: the two joining-valued limits, all grid partitions, the exact
`r`-cell WAP range, the L-shaped conditional-square identity, and a common-
phase WAP sufficient theorem are proved.  Complete outer-block productness
is reduced to marked-subrow mixing of the diagonal cluster system.  No
higher mixing or target solution is assumed or claimed.

---

## 1. The grid and its two block partitions

Let `I=[r]` and let `E subset I times A` be a finite set of active cells;
inactive cell tests are understood to be one.  Write

```text
E_i={a in A:(i,a) in E},
E^a={i in I:(i,a) in E}.                              (1.1)
```

The time at `(i,a)` is

```text
t_(i,a)(m,n)=p_i(m)+p_a(n).                           (1.2)
```

There are two canonical partitions of `E`:

```text
P_m(E)={ {i} times E_i:E_i!=empty },
P_n(E)={ E^a times {a}:E^a!=empty }.                  (1.3)
```

For fixed `n` and `m->infinity`, the blocks of `P_m(E)` separate; the
offsets inside each block are the fixed numbers `p_a(n)`.  For fixed `m`
and `n->infinity`, the blocks of `P_n(E)` separate; their internal offsets
are the fixed numbers `p_i(m)`.  Their meet is the discrete partition into
cells.  Their join is the partition into connected components of the
bipartite incidence graph with edges `E` between row vertices `i` and
column vertices `a`.  In particular, for the full rectangle `I times A`
the join has one block.

No cancellation is hidden in either iterated limit.  For example, with
`n` fixed and `i!=j`,

```text
t_(i,a)(m,n)-t_(j,b)(m,n)
 =[p_i(m)-p_j(m)]+[p_a(n)-p_b(n)]                    (1.4)
```

escapes because the second bracket is fixed.  The reverse statement is
identical.  Cancellation can occur when `m,n` move together, but that is a
diagonal limit, not either Fubini order.

On the synchronized diagonal `m=n`, formal collisions are indexed by

```text
e_i+e_a=e_j+e_b.                                      (1.5)
```

Thus the `A times A` corner has the familiar transpose/count-histogram
identifications.  They are the coarsened partition geometry of R-340 and
do not produce a map from either iterated law.

For bounded cell tests define the two moving block functions

```text
F_(i,n)=product_(a in E_i) U^(p_a(n))f_(i,a),
G_(a,m)=product_(i in E^a) U^(p_i(m))f_(i,a).         (1.6)
```

The finite correlation has the two exact readings

```text
K_E(m,n)
 =int product_i U^(p_i(m))F_(i,n)dmu
 =int product_a U^(p_a(n))G_(a,m)dmu.                 (1.7)
```

Formula (1.7) is the complete moving-test ledger.  In the first reading the
`m`-limit is an `r`-row graph limit with tests fixed only after `n` is
fixed.  In the second reading the `n`-limit has fewer than `r` blocks but
the resulting column moments move with `m`.

## 2. Exact evaluation of both iterated limits

Let

```text
Delta_(p(m))
 =(x |->(T^(p_i(m))x)_(i in I))_*mu ->lambda.         (2.1)
```

For each active column put

```text
H_a(z)=product_(i in E^a)f_(i,a)(z_i),       z in X^r. (2.2)
```

### Theorem 2.1 (rectangular limit normal form)

Assume the chronological outer limit exists along the extracted hierarchy
subsequence.  Then

```text
L_(m then n)(E)
 :=lim_n lim_m K_E(m,n)
 =lim_n int product_a H_a(S^(p_a(n))z)dlambda(z),     (2.3)
```

where `S=T^(times r)`.  The reverse order always exists and is

```text
L_(n then m)(E)
 :=lim_m lim_n K_E(m,n)
 =product_a lambda(H_a).                              (2.4)
```

Here empty columns are omitted.

#### Proof

Fix `n`.  Under (2.1), the first expression in (1.7) converges to

```text
int product_i F_(i,n)(z_i)dlambda(z)
 =int product_a H_a(S^(p_a(n))z)dlambda(z).           (2.5)
```

Taking the declared outer limit proves (2.3).

Fix `m`.  The used column labels form a subset of `A`, hence a proper
subrow of `p(n)`.  Lower-order mixing factors the second expression in
(1.7):

```text
lim_n K_E(m,n)=product_a int G_(a,m)dmu.              (2.6)
```

Every factor in (2.6) is a fixed rectangle moment of
`Delta_(p(m))`; (2.1) makes it converge to `lambda(H_a)`.  The product is
finite, proving (2.4).  QED.

### Corollary 2.2 (exact compatible-direction criterion)

For a fixed `A`, the two limits commute for every complete slab rectangle
if and only if

```text
lim_n int product_(a in A) H_a o S^(p_a(n)) dlambda
 =product_(a in A) int H_a dlambda                    (2.7)
```

for every rectangle `H_a` on `X^r`.  By rectangle density, this is exactly
order-`|A|` mixing of the invariant system `(X^r,lambda,S)` along the
marked subrow `p_A(n)`.

For `A={a,b}`, rebase by `p_a(n)` and put
`d_n=p_b(n)-p_a(n)`.  Criterion (2.7) becomes

```text
<H_a,S^(d_n)H_b>_(L2(lambda))
 ->lambda(H_a)lambda(H_b).                            (2.8)
```

Thus even the first nontrivial compatible face requires sequence mixing
of the diagonal cluster system.  If `lambda` has a nonconstant
`S`-invariant function, rectangle approximation in `L2(lambda)` shows
that (2.8) fails for some finite rectangle tests.  Proper coordinate
marginals do not exclude such an invariant top-sector function.

This reduction does not assert that a nonergodic least-order cluster must
exist.  It identifies the additional theorem that limit commutation would
prove about every cluster which occurs.

## 3. The exact range of R-427 WAP commutation

The cell-count threshold gives a genuine partial compatible-face theorem.

### Theorem 3.1 (`r`-cell rectangular commutation)

Let `E subset I times A` and put `N=|E|`.  If `N<=r`, then the two limits
in Theorem 2.1 commute.  More precisely:

1. if `E` is contained in one column, the common limit is the corresponding
   marginal moment of `lambda`;
2. if `E` meets at least two columns, the common limit is

   ```text
   product_((i,a) in E) int f_(i,a)dmu.               (3.1)
   ```

#### Proof

Index an `N`-point absolute configuration by the cells of `E` and set

```text
alpha_m(i,a)=p_i(m),
beta_n(i,a)=p_a(n).                                   (3.2)
```

For the fixed `N` observables `f_(i,a)`, common translation invariance gives

```text
K_E(m,n)=C_f(alpha_m+beta_n).                         (3.3)
```

The transformation is mixing of every order below `r`, hence of every
order below `N`.  R-427 Theorem 3.1 says `C_f` is WAP on the `N`-point
configuration group.  Grothendieck's double-limit criterion therefore
equates the two iterated limits in (3.3).

The reverse limit is (2.4).  If only one column is used, it is its
`lambda` marginal.  If at least two columns are used and `N<=r`, no used
column can contain all `r` row roles.  Every `E^a` is proper, so the
proper-product marginals of `lambda` give

```text
lambda(H_a)=product_(i in E^a) int f_(i,a)dmu.        (3.4)
```

Multiplying (3.4) proves (3.1).  QED.

The theorem is joining-valued: after a countable determining-class
diagonalization, every marginal of the chronological outer grid involving
at most `r` cells and at least two slabs is product.  It is stronger than
pairwise face orthogonality and uses the actual same-row times.

It does not imply independence of complete slab sigma algebras.  An
elementary rectangle test for two complete slabs uses `2r` cell functions;
for `|A|` complete slabs it uses `r|A|`.  Applying R-427 at that arity would
require mixing below `r|A|`, including the unavailable order `r`.

### 3.1 Why grouping does not evade the threshold

For fixed `n`, (1.7) is syntactically an `r`-point correlation.  But its
observables are the `F_(i,n)` in (1.6).  The R-427 weak compactness theorem
holds for each fixed tuple

```text
(F_(0,n),...,F_(r-1,n));                              (3.5)
```

it is not uniform over the moving tuple as `n->infinity`.  Treating (3.5)
as one fixed test interchanges the quantifiers

```text
for each n choose/fix the block tests, then m->infinity
```

and

```text
choose one weakly compact orbit controlling all n simultaneously.       (3.6)
```

The latter is exactly the enlarged grid-WAP hypothesis in Section 5.

The same issue appears in the R-427 partition proof at arity `r|A|`.
The `m`-sequence has block partition `P_m`, and the `n`-sequence has block
partition `P_n`.  Their meet is discrete.  Factoring through both
partitions would encounter an `r`-cell column block carrying the limit
`lambda`, not a lower-order product block.  No case of the R-427 proof
licenses replacing that block by a moving test in a second limit.

## 4. What the conditional square really commutes

Let `s=r-1`, let `Q_m:L2(mu^s)->L2(mu)` be the graph pullback

```text
Q_mh(x)=h(T^(p_1(m))x,...,T^(p_s(m))x),               (4.1)
```

and let `Q` be its WOT limit determined by `lambda`.

### Proposition 4.1 (the dynamic L-shaped interchange)

For bounded `a,h_1,h_2`, both iterated limits exist and

```text
lim_m lim_n int a Q_mh_1 Q_nh_2 dmu
 =lim_n lim_m int a Q_mh_1 Q_nh_2 dmu
 =int a(Qh_1)(Qh_2)dmu.                               (4.2)
```

#### Proof

Fix `m`.  The test `a Q_mh_1` is fixed, so WOT convergence of `Q_n` gives

```text
lim_n int a Q_mh_1 Q_nh_2
 =int a Q_mh_1 Qh_2.                                  (4.3)
```

Now `a Qh_2` is fixed and WOT convergence of `Q_m` gives the right side of
(4.2).  Reversing `m,n` gives the same calculation with `h_1,h_2`
exchanged.  QED.

The sites in (4.2) are

```text
{0} union {p_i(m):1<=i<=s} union {p_i(n):1<=i<=s}.    (4.4)
```

They form the zero row and zero column of a two-stage grid.  Proposition
4.1 is precisely the ordered calculation behind R-425's conditional
two-star and its ordinary diagonal realization.  It is a real same-`T`,
same-row identity at arity `2r-1`.

The complete rectangle instead contains

```text
p_i(m)+p_a(n),              i>0, a!=0.                (4.5)
```

At those interior cells, grouping before the first limit produces the
moving functions (1.6).  After one WOT limit the remaining expression is
the diagonal-system correlation (2.3), not a product of two fixed vectors
`Qh_1,Qh_2`.  Conditional independence of two arms over the old anchor
therefore proves (4.2) but supplies no mixing of `(X^r,lambda,S)`.

### 4.1 Why the arity lift does not enlarge the WAP range

R-425 deletes the anchor from the two-star and obtains

```text
rho=int kappa_x tensor kappa_x dmu(x) in P_(2r-2).    (4.6)
```

This is a genuine one-`T` proper-product cluster.  It does not make `T`
mixing at the old order `r`; the old row and `lambda` remain.  Therefore
R-427 cannot be applied globally at arities between `r+1` and `2r-2`.
Nor does (4.6) imply that the diagonal action on `(X^(2r-2),rho)` is
mixing.  Restarting the rectangular hierarchy on `rho` reproduces
Theorem 2.1 with `rho` in place of `lambda`.

The positivity of the relative square detects the nonzero response by
`Var(Qh)`, but it is a same-anchor operation.  The compatible-face question
is a different, different-time correlation of complete blocks.

## 5. The exact common-phase WAP theorem

The finite marked graph identity does yield the desired result if it lives
inside one WAP phase of the correct type.

Let `Z_E` be the orbit closure, in the compact joining space with fixed
one-cell marginal `mu` (equivalently after choosing a compact metric model
of the standard probability algebra), of the diagonal law under the two
commuting root actions

```text
alpha_g: shift cell (i,a) by T^(g_i),
beta_h:  shift cell (i,a) by T^(h_a).                 (5.1)
```

Modulo common translations these are actions of the row and column root
groups, and

```text
alpha_g beta_h=beta_h alpha_g,
(alpha_g beta_h)Delta_E
 =Law((T^(g_i+h_a)x)_((i,a) in E)).                   (5.2)
```

### Theorem 5.1 (grid-WAP commutation)

If `Z_E` is a WAP flow for the product of the two root groups, then every
two existing iterated limits of `K_E(m,n)` agree.  Consequently, for
`E=I times A`, the chronological outer law is `lambda^(tensor A)`.

#### Proof

After taking subnets, let `P,Q in E(Z_E)` be Ellis limits of
`alpha_(p(m))` and `beta_(p_A(n))`.  Every Ellis element of a WAP flow is a
continuous map, and the Ellis semigroup of this abelian action is
commutative.  For the diagonal base point `z_0` and every continuous test
`Phi`, continuity gives

```text
lim_n lim_m Phi(alpha_m beta_n z_0)=Phi(PQz_0),
lim_m lim_n Phi(alpha_m beta_n z_0)=Phi(QPz_0).        (5.3)
```

The values agree.  For the full rectangle, Theorem 2.1 identifies the
reverse law as `lambda^(tensor A)`.  QED.

The theorem is the exact dynamic content one might have hoped to obtain
from the finite commuting square.  Its hypothesis is not supplied by the
known WAP result.  Coordinate tests on `Z_E` are `|E|`-point correlations;
for `E=I times A` this is arity `r|A|`.  R-427 proves WAP at arity `r`
from mixing below `r`, while WAP of the whole grid phase would require a
new origin-sensitive theorem controlling the nonproduct order-`r` blocks.

Equivalently, separate WAP of every fixed row-stage or column-stage orbit
does not make the combined phase WAP.  The missing statement is uniform
weak compactness over the transverse moving block tests (1.6).

## 6. Marked graph identities and the exact remaining boundary

At finite stages the common-block and outer-row maps form the commuting
square of R-350.  Restricting its outer roles to `A` changes none of the
pointwise identities.  It gives both fixed-test graph-recursion formulas
and all strong consequences in the hard relation ideal.

Theorem 5.1 explains exactly why that square alone does not pass through
both weak limits: the two limiting maps have not been constructed as
continuous elements of one common typed phase.  R-340's mixed law and
R-350's arbitrary graph stitching already test every weakening which keeps
only support, conditional kernels, or finite graph approximability.  No
additional static stress is needed here.

R-438 supplies a complementary high-cell exception which is consistent
with this ledger.  Uniform complete-grid averages and their fourth powers
are invariant under transposing the two depth axes; equivalently they are
compositions of commuting normalized Koopman polynomials.  Their ordered
moments can therefore be evaluated without asserting equality of the two
grid laws.  An arbitrary marked rectangle `(f_(i,a))` is sent to the
distinct transposed test and has no such symmetry.  Thus R-438 repairs the
physical fourth-law statistic, while Theorem 2.1 remains the criterion for
complete outer-face productness.

The new dynamic information obtained in this note is therefore:

1. the exact normal form (2.3)--(2.4), which identifies the missing limit
   as mixing of the diagonal cluster system;
2. productness of every cross-column marginal on at most `r` cells, from
   the actual R-427 WAP theorem;
3. the high-arity L-shaped same-row interchange (4.2); and
4. the common grid-phase WAP theorem (5.1), which states a sufficient
   origin-sensitive compatibility without assuming the desired limit
   equality itself.

For a full proper outer family, none of these results proves (2.7).  A
successful continuation must establish at least one of the following
strictly stronger inputs:

```text
marked-subrow mixing of (X^r,lambda,S) on its full top sector;
WAP of the r|A|-cell common grid phase;
or transverse compact/strong convergence uniform over the moving tests
F_(i,n) (equivalently G_(a,m)).                        (6.1)
```

Each input is genuinely dynamic and same-row.  Proper marginals,
conditional-square positivity, and finite commutation do not imply it.

## 7. Quantifier and status audit

1. The `m`-limit in (2.3) always sees `n` and every `F_(i,n)` fixed.  The
   outer limit is taken only afterward.
2. The `n`-limit in (2.4) always sees `m` and every `G_(a,m)` fixed.
   Lower-order mixing is never applied to a moving block test.
3. `A` is proper, so the reverse column factorization uses only an order
   strictly below `r`.
4. The WAP theorem is applied only when the number `N` of fixed cell
   observables is at most `r`.  Complete block tests are not disguised as
   `r` fixed observables.
5. All accidental cancellations are excluded inside each iterated order
   by fixing the transverse index first.  The synchronized count
   collisions (1.5) are not imported into a Fubini law.
6. Proposition 4.1 uses WOT convergence twice with a fixed test at each
   step.  It makes no relative-product continuity claim.
7. The common-phase theorem assumes WAP of the correctly typed whole grid
   phase.  It does not infer that hypothesis from separate WAP.
8. Conditional-square origin gives an ordinary high-arity cluster but no
   improvement in the ambient least mixing order.
9. R-340/R-350 are used only to delimit already exhausted static and
   arbitrary-graph weakenings; their stress constructions are not repeated.
10. No equality of the two complete rectangular limits, no recursively
    proper outer hierarchy, and no unrestricted multiple-mixing conclusion
    is claimed.

**Final status.**  Compatible face direction is proved on every
`r`-cell cross-column marginal and on the conditional-square L-shaped
test algebra.  For complete outer slabs, the problem is exactly sequence
mixing of the diagonal action on the marked cluster joining, equivalently
WAP/strong compactness of the full typed grid phase.  That dynamic theorem
is not supplied by the present hypotheses.
