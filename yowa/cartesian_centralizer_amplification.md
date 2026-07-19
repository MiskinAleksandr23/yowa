# R-119: Cartesian-power centralizers, oblique generators, and escaping defects

## 0. Outcome

Let `T` be mixing and suppose, for the purpose of testing this route, that
an order-`r` off-diagonal sequence has a nonproduct limit `lambda`, all of
whose proper marginals are product.  On

```text
Y=X^Z,       nu=mu^Z,
S=T^(tensor Z),       (R y)_k=y_(k+1),
```

the same sequence has limit `Lambda=lambda^Z`.  This amplification has a
large centralizer and makes `Lambda` singular from the product whenever
`lambda` is nonproduct.  Nevertheless it does not lower the number of
roles.  The precise reason is an exact dichotomy.

* Every oblique generator `S^p R^q`, `q!=0`, is conjugate to `R^q` and is
  mixing of all orders, even when `T` is not mixing.
* Every vertical generator `S^p`, `p!=0`, has exactly the same mixing orders
  as `T`.
* Rolewise spatial translations of `Lambda` remain nonproduct for every
  finite translation, but when their relative translations diverge their
  restrictions to every fixed cylinder become **exactly** product.  The
  complete `r`-role hyperedges have merely escaped to spatial infinity.
* Infinite tensor-power testing makes `Lambda` and `nu^r` mutually singular,
  but their proper role marginals remain literally equal.  Every separate
  local processing of the roles preserves this equality, so the singular
  statistic necessarily uses all `r` roles.

Thus replacing `S` by `S R^q`, applying coordinate shears, empirical
likelihood tests, or storing different time configurations in different
Cartesian coordinates cannot produce a forbidden fixed two-point
coefficient.  The bad coefficient can be written as a correlation for an
oblique generator only after replacing the observables by tuple-dependent
spatial translates.  Uniform cylinder localization proves that no one
fixed `L^2` observable can retain a nonvanishing signal in those escaping
translates.

This is a rigorous no-go for the Cartesian-centralizer order-reduction
mechanism.  It is not a no-go for the conjecture: a new construction could
still use information not preserved by the product amplification.  Any
such construction must couple the escaping spatial hyperedges back into a
fixed finite window while retaining literal one-generator off-diagonal
provenance; doing that for an arbitrary separated tuple is the unresolved
step.

All time tuples below are signed.  Only absolute pairwise separation is
used.

## 1. Tensorization of a least-order bad limit

Fix `r>=3`.  After a common translation of the times, suppose

```text
n_0(m)=0,
min_(i<j) |n_i(m)-n_j(m)| -> infinity,                         (1.1)
```

and let

```text
lambda_m=(x -> (T^(n_0(m))x,...,T^(n_(r-1)(m))x))_* mu.
                                                                    (1.2)
```

Pass to a subsequence on which `lambda_m` converges on a fixed countable
generating algebra to a joining `lambda`.  If `r` is a least failed order,

```text
lambda_I=mu^I                 for every proper I subset [r],
lambda != mu^r.                                                  (1.3)
```

Here and below `[r]={0,...,r-1}`.  On `Y=X^Z`, define

```text
(S y)_k=T y_k,               (R y)_k=y_(k+1).                    (1.4)
```

The maps `S` and `R` are invertible, preserve `nu=mu^Z`, and commute.  If
the coordinates of `Y^r` are regrouped as `(X^r)^Z`, then the off-diagonal
joining of `S` at the row (1.1) is literally

```text
(y -> (S^(n_0(m))y,...,S^(n_(r-1)(m))y))_*nu = lambda_m^Z.       (1.5)
```

Every finite spatial cylinder in the right side uses a finite tensor power
of `lambda_m`.  Therefore, in the joining/correlation topology determined
by the countable cylinder algebra,

```text
lambda_m^Z -> Lambda:=lambda^Z                                  (1.6)
```

on all cylinders.  The proper marginals and nonproduct assertion survive
exactly:

```text
Lambda_I=nu^I     (I proper),             Lambda != nu^r.        (1.7)
```

The last inequality already follows after projecting all roles to spatial
coordinate zero.  Thus the countable Cartesian power amplifies the defect
but supplies no order reduction by itself.

The invariances supplied by the construction can also be recorded exactly.
Every `lambda_m`, and hence `lambda`, is invariant under the simultaneous
diagonal action `T^a x ... x T^a`.  Consequently `Lambda` is invariant under
simultaneous `R` on all roles and, for every integer function `h:Z->Z`, under

```text
(U_h y)_k=T^(h(k))y_k                                           (1.8)
```

applied simultaneously to all roles.  These invariances already hold at
every finite graph stage `lambda_m^Z`; no invariance was created by an
exchange of limits.  They act cell by cell and therefore leave the complete
`r`-role channel intact rather than lowering it.

## 2. The exact rolewise-translation hypergraph

For `u=(u_0,...,u_(r-1)) in Z^r`, put

```text
Gamma_u=(R^(u_0) x ... x R^(u_(r-1)))_* Lambda.                  (2.1)
```

It is useful to record its finite-dimensional law without any limiting
notation.  Let `C_i subset Z` be finite, and observe role `i` only at the
coordinates in `C_i`.  In the original `lambda^Z` coordinates, the
variable at `(i,k)` comes from the iid `lambda`-cell

```text
ell=k+u_i.                                                       (2.2)
```

For a source cell `ell`, let

```text
I_ell={i: ell-u_i belongs to C_i}.                               (2.3)
```

Different `ell` give independent cells, and the variables in cell `ell`
have law `lambda_(I_ell)`.  Consequently:

**Lemma 2.1 (complete-hyperedge criterion).**  If

```text
intersection_(i=0)^(r-1) (C_i+u_i) = emptyset,                  (2.4)
```

then the joint law on `product_i C_i` under `Gamma_u` is exactly the
corresponding marginal of `nu^r`.

**Proof.**  Condition (2.4) says that every `I_ell` is proper.  By (1.3),
`lambda_(I_ell)=mu^(I_ell)`.  Taking the product over the independent source
cells `ell` makes every displayed variable independent with law `mu`.
QED.

In particular, if

```text
min_(i<j)|u_i(m)-u_j(m)| -> infinity,                            (2.5)
```

then for every fixed family of finite cylinders condition (2.4) holds for
all sufficiently large `m`.  Hence

```text
Gamma_(u(m)) -> nu^r,                                           (2.6)
```

and the convergence is eventually exact on each fixed cylinder.  On the
other hand, for every finite `u`, `Gamma_u` is nonproduct: the rolewise map
in (2.1) is invertible and preserves `nu^r`, so `Gamma_u=nu^r` would imply
`Lambda=nu^r`.

Thus (2.6) is not destruction of the dependence at finite `m`.  It is escape
of the complete `r`-uniform hyperedges beyond every fixed spatial window.
For `r=3`, the cells are triples

```text
{(0,ell-u_0),(1,ell-u_1),(2,ell-u_2)},       ell in Z.           (2.7)
```

Every fixed window eventually sees at most two vertices of each triple,
and pairwise product marginals then make that window exactly iid.

This calculation retains the narrow off-diagonal origin: it applies to
`Lambda=lambda^Z` obtained in (1.5), not merely to an abstract coupling.

## 3. Oblique cyclic generators are automatically all-order mixing

For integers `p,q`, define

```text
A_(p,q)=S^p R^q.                                                (3.1)
```

There are two complementary proofs of the oblique case.

### 3.1 A literal conjugacy

Assume `q!=0`.  Choose an integer function `h:Z->Z` satisfying

```text
h(k)-h(k+q)=p          for every k.                              (3.2)
```

Such an `h` is obtained independently on each residue class modulo `|q|`.
Define

```text
(U_h y)_k=T^(h(k))y_k.                                          (3.3)
```

This is an invertible `nu`-preserving map.  A direct calculation gives

```text
(U_h R^q U_h^(-1)y)_k
 =T^(h(k)-h(k+q)) y_(k+q)
 =(S^p R^q y)_k.                                                (3.4)
```

Therefore

```text
A_(p,q)=U_h R^q U_h^(-1).                                      (3.5)
```

The power `R^q` is the product of `|q|` bilateral Bernoulli shifts, one on
each residue class.  It is mixing of every finite order.  Hence so is
`A_(p,q)`.  Notice that no property of `T` was used.

### 3.2 Direct cylinder proof with the full quantifiers

Let `F_i` be fixed bounded cylinder functions on `Y`, supported on finite
sets `C_i subset Z`, and let signed integers `t_i(m)` satisfy

```text
min_(i<j)|t_i(m)-t_j(m)| -> infinity.                            (3.6)
```

The function `F_i o A_(p,q)^(t_i(m))` depends on the independent source
coordinates

```text
C_i+q t_i(m).                                                   (3.7)
```

If `q!=0`, these finite sets are pairwise disjoint for all sufficiently
large `m`.  Measure preservation inside each source coordinate gives the
exact identity

```text
integral product_i F_i(A_(p,q)^(t_i(m))y) dnu(y)
 = product_i integral F_i dnu                                  (3.8)
```

for all sufficiently large `m`.

For arbitrary measurable sets, approximate each set in measure by a
cylinder set.  The symmetric-difference error in an `r`-fold intersection
is at most the sum of the individual errors, uniformly in all `t_i(m)`.
This extends (3.8) to every measurable set and proves the exact definition
of mixing of order `r`.  Since `r` was arbitrary, `A_(p,q)` is mixing of
all orders.  Negative and interlaced times cause no change in (3.7).

## 4. Vertical generators retain exactly the original mixing orders

Let `p!=0`.  For every finite `r`,

```text
S^p is mixing of order r    iff    T is mixing of order r.       (4.1)
```

For the forward implication, the coordinate-zero projection is a factor
from `(Y,nu,S^p)` onto `(X,mu,T^p)`.  The transformations `T` and `T^p`
have the same finite mixing orders.  Indeed, if a bad row for `T` is
`n_i(m)`, pass to a subsequence on which all residues

```text
n_i(m)=p k_i(m)+c_i                                            (4.2)
```

are fixed modulo `|p|`.  Pairwise separation of the `k_i(m)` follows from
that of the `n_i(m)`, and replacing a fixed observable `f_i` by
`f_i o T^(c_i)` gives exactly the same correlation for `T^p`.  The reverse
implication is immediate by multiplying all times by `p`.

For the converse direction in (4.1), first take tensor-cylinder
observables.  Their correlation for `S^p` factors over finitely many
spatial coordinates.  In each factor only a subset of the `r` roles occurs,
and order-`r` mixing of `T` (with unused sets equal to `X`) gives the product
limit.  Cylinder approximation is uniform in the time tuple.  This proves
(4.1).

Consequently, for a least-order bad `T`, every nonzero vertical generator
is still twofold mixing and still fails at exactly the same least order.
Combining Sections 3 and 4 gives the promised dichotomy:

```text
q != 0:  S^p R^q is all-order mixing;
q  = 0:  S^p R^q has exactly the mixing orders of T.             (4.3)
```

There is no oblique direction in which the top coefficient becomes a
lower-order coefficient.

## 5. Shears and the quotient of two Bernoulli directions

For `c in Z`, put

```text
(U_c y)_k=T^(c k)y_k.                                           (5.1)
```

With the convention (1.4),

```text
U_c S U_c^(-1)=S,
U_c R U_c^(-1)=S^(-c)R,
U_c A_(p,q)U_c^(-1)=A_(p-cq,q).                                (5.2)
```

Thus all shears supplied by the Cartesian construction preserve the
vertical subgroup `q=0`; they cannot shear a bad vertical row into an
oblique row.  Coordinate reflection changes `q` to `-q` and likewise does
not change this dichotomy.

The limitation is especially sharp if

```text
B_c=S^c R.                                                       (5.3)
```

Every `B_c` is conjugate to `R` and hence is mixing of all orders, all the
`B_c` commute, but

```text
B_(c+1) B_c^(-1)=S.                                             (5.4)
```

So the desired vertical transformation is the quotient of two commuting
all-order mixing transformations.  There is no general inference from the
two factors to their quotient: taking an arbitrary nonmixing `T` in this
same construction makes both factors in (5.4) all-order mixing while the
quotient `S` is nonmixing.  Therefore an argument based only on the
individual mixing of the conjugate directions is invalid.

For completeness, if `T` is mixing, the full `Z^2` action

```text
alpha_(p,q)=S^p R^q                                             (5.5)
```

is twofold mixing as a group action.  On cylinders, `|q|->infinity` gives
eventual exact independence of supports.  If `q` stays bounded while
`(p,q)->infinity`, pass through the finitely many values of `q`; on each
overlapping spatial coordinate, twofold mixing of `T` as `|p|->infinity`
gives the product, and the finite product over coordinates converges.
Yet a vertical order-`r` row in (5.5) is exactly the original order-`r` row.
This reformulates the missing compatibility as a directional problem; it
does not solve it and does not permit importing a theorem for group actions.

## 6. Tensor singularization preserves the number of roles

Put `Pi=nu^r=(mu^r)^Z`.  If `lambda!=mu^r`, choose a bounded simple
`h:X^r->R` from the fixed countable convergence-determining algebra such
that

```text
integral h dlambda != integral h d(mu^r).                        (6.1)
```

Under `Lambda=lambda^Z`, the random variables `h(z_k)` are iid in `k` with
the first mean in (6.1); under `Pi` they are iid with the second mean.  The
strong law applied to their spatial empirical averages gives disjoint
shift-invariant full-measure sets.  Hence

```text
Lambda perpendicular Pi.                                       (6.2)
```

The separator can be chosen once for the entire tail of the original graph
sequence.  Write `a=int h dlambda`, `b=int h d(mu^r)` and choose
`0<delta<|a-b|/3`.  Since `int h dlambda_m -> a`, the fixed event

```text
E={z: lim_(N->infinity) (2N+1)^(-1)sum_(k=-N)^N h(z_k)
          exists and lies in (a-delta,a+delta)}                 (6.3)
```

has

```text
lambda_m^Z(E)=1 for every sufficiently large m,
lambda^Z(E)=1,                 (mu^r)^Z(E)=0.                    (6.4)
```

Thus tensor singularization retains finite-stage off-diagonal provenance
in a strong sense: the same simultaneous-`R`-invariant joint event detects
every sufficiently late graph row.  Its limitation is arity, not loss of
the graph tag.

This is the strongest possible tensor-power amplification in total
variation.  It still cannot produce a lower-order statistic, because

```text
Lambda_I=Pi_I=nu^I             for every proper I subset [r].   (6.5)
```

More generally, let `K_i` be any measurable deterministic map, or any
Markov kernel, applied separately to role `i`.  For every proper `I`,

```text
((tensor_i K_i)_* Lambda)_I
   = tensor_(i in I) ((K_i)_*nu).                                (6.6)
```

Thus no coordinate shift, shear, empirical estimator within one role,
finite coding, or infinite local decoder can turn (6.2) into a nonproduct
proper marginal.  In particular, a set separating `Lambda` and `Pi` cannot
be measurable, modulo `Lambda+Pi`, with respect to any proper collection of
roles; otherwise (6.5) would give it the same probability under the two
measures.

Finite empirical or likelihood-ratio tests can approximate the singular
separator in (6.2), but every such successful test is a joint function of
all `r` roles.  Expanding a finite joint test into rectangular functions
only recovers an `r`-fold correlation.  It does not create a twofold one.
This remains true for `r=3`: both two-role marginals of `lambda^Z` are
exactly `nu^2`, even though the three-role measures are mutually singular.

### 6.1 Exact parity stress test

The arity ledger can be seen without any limiting argument.  Let
`xi_0,xi_1` be independent fair signs and let `epsilon` be an independent
sign with `E epsilon=rho`.  Put

```text
xi_2=xi_0 xi_1 epsilon.                                        (6.7)
```

The law `kappa_rho` of `(xi_0,xi_1,xi_2)` has all pair marginals product and
`E xi_0 xi_1 xi_2=rho`.  In `kappa_rho^Z`, after role shifts `u_0,u_1,u_2`,
the complete hyperedges satisfy

```text
xi_(0,ell-u_0) xi_(1,ell-u_1) xi_(2,ell-u_2)=epsilon_ell.       (6.8)
```

Every window missing complete triples is exactly iid, while a spatial
empirical average of the left side of (6.8) recovers `rho` and distinguishes
the full law from product.  The statistic still uses all three roles; every
two-role statistic has exactly its product law.  For `rho=1` the secret is
deterministic, and for `0<|rho|<1` it is soft.  This is only a stress model
for the tensor/rematching identities, not a claim that `kappa_rho` is an
off-diagonal limit of a mixing `Z`-automorphism.

Static grouping does not evade (6.5).  Viewing `Lambda` as a two-block
joining between roles `I` and `I^c` can of course be nonproduct.  At finite
off-diagonal stage, however, the first block has the moving graph law

```text
(x -> (T^(n_i(m))x)_(i in I))_*mu,                               (6.9)
```

not the fixed product law `mu^I`.  Although (6.9) converges to `mu^I` at a
least failed order, the whole two-block measure is not an off-diagonal
two-joining of one fixed automorphism on `(X^I,mu^I)`.  Replacing the moving
graph marginal by its limit before taking the block joining is precisely
the unjustified continuity/uniformity step.  Tensoring (6.9) over `Z` does
not change this fact.

## 7. The signal for an oblique generator uses moving observables

Take `A=A_(1,q)=S R^q` with `q!=0`, and let `F_i` be fixed observables on
`Y`.  Since `S^n=A^n R^(-qn)`, define

```text
F_(i,m)=F_i o R^(-q n_i(m)).                                    (7.1)
```

Commutation gives the exact identity

```text
integral product_i F_i(S^(n_i(m))y) dnu(y)
 = integral product_i F_(i,m)(A^(n_i(m))y) dnu(y).               (7.2)
```

Thus a bad `S` coefficient can indeed be displayed using an all-order
mixing `A`, but only with observables depending on the row.  If `F_i` is a
coordinate-zero cylinder, `F_(i,m)` is the same cylinder translated to the
escaping spatial location `-q n_i(m)` (with convention (1.4)).  The
definition of mixing, of any
order, gives no uniform estimate over this moving family.

This is not a merely verbal quantifier objection.  Let `P_N` be conditional
expectation onto the coordinates `[-N,N]`.  For every `F in L^2(nu)`,

```text
||P_N F-F||_2 -> 0,
||(P_N F-F) o A^n||_2=||P_N F-F||_2       for every n.           (7.3)
```

Hence every correlation of fixed bounded observables is approximated,
uniformly over every time tuple, by one fixed finite family of cylinders.
Section 3 then makes the approximating correlation exactly product once
the times separate.  No infinite-coordinate fixed observable can hide a
persistent exception in farther and farther blocks.

There is also a Hilbert-space version.  If `G` is a centered unit cylinder
and translations `R^(k_j)G` have disjoint supports, they are orthonormal.
For every fixed `F in L^2(nu)`, Bessel's inequality gives

```text
sum_j |<F,R^(k_j)G>|^2 <= ||F||_2^2.                             (7.4)
```

Thus any coefficients used to store an infinite list of bad rows in
disjoint Cartesian blocks tend to zero.  Tensor-power singularization uses
larger and larger joint tests; putting those tests in disjoint blocks of a
single fixed observable is subject to exactly (7.3)--(7.4).

For a signed three-time row `(0,a_m,b_m)` with

```text
min(|a_m|,|b_m|,|a_m-b_m|)->infinity,                            (7.5)
```

the spatial shifts in (7.2) are `(0,qa_m,qb_m)` and hence are pairwise
separated.  This covers arbitrary non-affine and interlaced pairs, not only
arithmetic progressions.  Aligning the three complete hyperedges requires
the three moving translations in (7.1); no fixed cylinder can do it.

## 8. Why a velocity bank does not repair the clock mismatch

One can enlarge the Cartesian product further and put different fixed
velocities of `T` on different coordinates.  A power of a single fixed
automorphism then produces affine time patterns

```text
t -> (c_1 t+d_1,...,c_s t+d_s)                                  (8.1)
```

on any fixed finite cylinder.  A completely arbitrary separated pair
`(a_m,b_m)` need not lie in any one of the finitely many affine patterns
seen by that cylinder.  Assigning a new velocity or a new coordinate to
each `m` makes the observable move with `m`.  Assigning countably many
velocities to one fixed observable is reduced by (7.3) to finitely many of
them, with the tail contribution uniformly small.

At the static joining level, one may also group two roles at one endpoint
and the remaining roles at another.  For a pairwise-separated row, however,
any endpoint containing two roles must contain their diverging internal
time difference.  A fixed endpoint observable has only fixed internal
data; inserting that difference makes it row-dependent.  Formula (6.9) is
the exact measure-theoretic manifestation of this clock mismatch.

Therefore neither countably many Cartesian replicas nor the commuting
coordinate shift converts an arbitrary separated `r`-tuple into a fixed
two-time configuration of one mixing automorphism.

## 9. Precise surviving lemma and exact boundary

The strongest origin-sensitive statement obtained here is the conjunction
of (1.5), Lemma 2.1, and (4.3): a least-order bad off-diagonal limit becomes
an iid spatial field of complete `r`-role hyperedges; every oblique cyclic
generator moves different roles to pairwise separated spatial locations,
so its fixed-cylinder correlations are eventually exactly product; and
vertical generators retain the original order without lowering it.

The unresolved step for this family would be a fixed, measure-preserving
one-parameter construction `B` and fixed observables which simultaneously

1. has twofold mixing proved from twofold mixing of `T`;
2. retains a nonzero coefficient from the complete hyperedges of
   `lambda^Z` along a pairwise-separated time tuple; and
3. represents that coefficient at an order strictly below `r` without
   tuple-dependent observables or transformations.

For the explicit mechanisms considered here--the transformations generated
by `S` and `R`, their coordinatewise power conjugacies, rolewise spatial
translations, tensor empirical tests, and attempts to store the tests in
one fixed `L^2` observable--Sections 2--8 prove that these three requirements
are incompatible.  A new
route must introduce a genuinely non-product recoupling mechanism tied to
the finite off-diagonal graph maps.  Merely asking that the escaping
hyperedges be brought back to a fixed window restates the missing
uniformity and is not a proved lemma.
