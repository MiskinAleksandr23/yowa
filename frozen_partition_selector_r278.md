# R-278 — Frozen selector tests, finite-lag dispersion, and the noninvariant target

## 0. Scope and exact outcome

R-267 leaves a very specific gap.  A finite partition `P` of the remote
coalition and a finite replica count `q` are fixed *before* the physical
graph row is sent to infinity.  The resulting first-hit or bin-matching
selector retains a fixed positive part of the reverse-square correlation,
but its chosen displacement depends on the observed coalition labels.

This note tests whether that frozen-test order supplies the uniformity
missing from the conjugation argument in R-269.  There are two new exact
results.

1.  It does supply a uniform late-row mean-ergodic estimate.  At a least
    failed order `r`, put `s=r-1`.  For fixed `P,q`, the hierarchical graph
    clouds of R-267 can be chosen so that all finite-lag laws of every
    selector coefficient converge to the corresponding laws on

    ```text
    (X^(sq),mu^(sq), (T^s)^(times q)).                (0.1)
    ```

    This product transformation is mixing.  Consequently, if `h_(m,ij)`
    is any coefficient selecting candidate `j` from root `i`, then

    ```text
    lim_(K->infinity) limsup_(m->infinity)
      || K^(-1) sum_(0<=k<K) U^k
            (h_(m,ij)-mu(h_(m,ij))) ||_2 =0.         (0.2)
    ```

    Thus the first reopening option in R-269, a uniform-in-late-row
    estimate for one frozen selector algebra, is valid.
2.  The estimate does not close the conjecture.  The ideal frozen target
    is a finite-partition reverse square (up to the finite-`q` collision
    error), and is generally not diagonally invariant.  Its conjugation
    averages genuinely converge to product.  Hence (0.2) erases the
    positive frozen scalar rather than forcing that scalar to be zero.
    Diagonal invariance returns only after `P` generates the whole
    coalition sigma-field and `q` tends to infinity, exactly where the
    nonuniform two-scale problem of R-269 returns.

There is also a useful finite-cloud improvement.  If `q` is even, pair
indices within each label bin and then pair the at most `|P|` leftovers
across bins.  The resulting index involution has no fixed points.  The
uniform-root physical coupling is exactly symmetric and bistochastic at
every stage, every displacement is far, and its ideal law is within

```text
2|P|/q                                                   (0.3)
```

in total variation of the finite reverse square.  Thus the diagonal
leftovers in R-267 are unnecessary.  This strengthens the spatial cloud
coupling but still does not make it one deterministic power.

The stationary XOR joining gives an exact fixed-partition model of the
surviving phenomenon: the frozen scalar is positive, all proper marginals
are product, the full reverse square is invariant, but every finite frozen
square is a finite-rank time-zero object whose conjugation average is
product.  The XOR joining is not asserted to be an off-diagonal limit of
one transformation.  Obtaining that last provenance would itself be a
counterexample to the conjecture, so it is not silently used here.

All limits below are ordinary limits.  All physical time gaps are absolute,
so negative and unordered rows are included.

## 1. Least-order setup and the frozen selector

Assume, for contradiction bookkeeping only, that `r>=3` is the least
failed order.  Then `T` is mixing of every order at most

```text
s=r-1.                                                (1.1)
```

Normalize a bad row by its anchor and write

```text
n_0(m)=0,
min_(0<=u<v<=s)|n_u(m)-n_v(m)| -> infinity.          (1.2)
```

After passing to a subsequence, its graph laws converge:

```text
lambda_m=(id,T^(n_1(m)),...,T^(n_s(m)))_*mu
          ->lambda.                                  (1.3)
```

The remote marginal of `lambda` is

```text
nu=mu^s,                                             (1.4)
```

by mixing of order `s`.  Disintegrate

```text
lambda(dx,dy)=mu(dx)kappa_x(dy)=nu(dy)K_y(dx),       (1.5)
```

and let `C:L^2(nu)->L^2(mu)` be the associated Markov
operator.  If `lambda` is nonproduct, choose a real bounded centered `f`
such that

```text
c=||C^*f||_2^2>0.                                   (1.6)
```

Let `P={B_1,...,B_M}` be a finite measurable partition of `X^s`.
Write

```text
p_b=nu(B_b),
sigma_b=Law_lambda(x | y in B_b).                    (1.7)
```

The finite reverse square is

```text
theta_P=sum_b p_b sigma_b tensor sigma_b,            (1.8)

theta_P(f tensor f)
 =||E(C^*f|P)||_2^2.                                 (1.9)
```

An increasing generating sequence of partitions makes (1.9) increase to
`c`.  Therefore one may freeze a single `P` for which

```text
theta_P(f tensor f)>=3c/4.                           (1.10)
```

Fix an even integer `q`.  For block shifts `a_(m,j)`, `1<=j<=q`, put

```text
X_(m,j)(x)=T^(a_(m,j))x,
Y_(m,j)(x)=(T^(a_(m,j)+n_t(m))x)_(1<=t<=s),          (1.11)
beta_(m,j)(x)=b iff Y_(m,j)(x) in B_b.               (1.12)
```

The shifts will be chosen so that all `q(s+1)` physical times in (1.11)
are pairwise separated and the complete block law converges to
`lambda^q`.

## 2. Fixed-point-free bin matching

The uniform-root coupling in R-267 fixes the last index in every odd bin.
The following elementary modification removes all zero displacements.

### Lemma 2.1 (deranged bin involution)

Let `q` be even and let `z=(z_1,...,z_q)` be labels in an alphabet of
size `M`.  In each label bin, list the indices increasingly and pair
consecutive indices, leaving at most one index unpaired.  The number of
leftovers is even: it has the same parity as the total number `q`.
Pair the leftovers increasingly across bins.  Denote the resulting
fixed-point-free involution of `{1,...,q}` by `pi_z`.

For iid records `(X_j,Y_j)` of law `lambda`, let `z_j` be the `P`-label
of `Y_j`, choose `I` uniformly from `{1,...,q}`, independently, and set

```text
eta_(P,q)=Law(X_I,X_(pi_z(I))).                       (2.1)
```

Then `eta_(P,q)` is symmetric, both marginals are exactly `mu`, and

```text
d_TV(eta_(P,q),theta_P)<=2M/q.                       (2.2)
```

#### Proof

For every realized array, `pi_z` is a fixed-point-free involution.
Therefore the empirical measure

```text
q^(-1)sum_i delta_((X_i,X_(pi_z(i))))                (2.3)
```

is symmetric and both empirical marginals equal
`q^(-1)sum_i delta_(X_i)`.  Integration proves the first assertion.

Compare (2.3) with the within-bin involution of Lemma 2.4 in R-267, which
fixes the unique leftover in every odd bin.  The two displayed pairs are
identical unless the uniform root is a leftover.  There are at most `M`
leftovers pointwise, hence the two laws have total variation distance at
most `M/q`.  Lemma 2.4 of R-267 bounds the distance from the fixed-leftover
law to `theta_P` by `M/q`.  The triangle inequality gives (2.2).  QED.

At a physical graph stage define

```text
eta_m(A times D)
 =q^(-1)sum_i mu({x:X_(m,i)(x) in A,
                    X_(m,pi_(beta_m)(i))(x) in D}).  (2.4)
```

The same pointwise argument gives exact symmetry and exact `mu` marginals
for every `m`, regardless of how close the cloud is to iid.  Since
`pi_z(i)!=i`, every edge in (2.4) has displacement

```text
d_(m,ij)=a_(m,j)-a_(m,i),       i!=j.                (2.5)
```

Thus all edges are far if the block shifts are pairwise far.  Frozen-test
convergence of the cloud to `lambda^q` gives

```text
eta_m -> eta_(P,q)                                  (2.6)
```

on all measurable rectangles.  This follows first on a countable
determining algebra because the pairing rule is one finite Boolean formula
in the tests `1_(B_b)(Y_j)`, and then for arbitrary sets from the common
fixed marginals.

Taking `q` even and sufficiently large in (2.2), (1.10) gives, for
example,

```text
eta_(P,q)(f tensor f)>=c/2.                          (2.7)
```

Both `P` and `q` are now frozen before the row limit.

## 3. Augmented hierarchical graph clouds

The next lemma is the main new frozen-test fact.

Put

```text
D=T times ... times T       (s copies)               (3.1)
```

on `(X^s,nu)`.  The coalition-label process of an ideal block is
`b(D^kY)`, `k in Z`.

### Lemma 3.1 (simultaneous finite-lag cloud origin)

The block shifts in (1.11) can be chosen, after passing to a diagonal
subsequence of rows, so that simultaneously:

1. the complete time set in (1.11) is pairwise separated;
2. the complete time-zero block law tends to `lambda^q`;
3. for every finite `F subset Z`, the law of

   ```text
   (Y_(m,j)(T^k x))_(1<=j<=q,k in F)                 (3.2)
   ```

   converges to the law of

   ```text
   (D^kY_j)_(1<=j<=q,k in F),
   Y_1,...,Y_q iid with law nu.                       (3.3)
   ```

The conclusion holds for arbitrary measurable finite `P`; in particular,
all finite-lag joint laws of the label array converge.

#### Proof

First consider one block and a finite set `F`.  A rectangle test of (3.2)
can be regrouped by remote role as

```text
product_(t=1)^s G_t(T^(n_t(m))x),                    (3.4)
```

where each `G_t` is one fixed bounded observable depending on the finite
orbit window `(T^k x)_(k in F)`.  The `s` base times `n_t(m)` are pairwise
separated.  Mixing of order `s` therefore sends (3.4) to

```text
product_(t=1)^s int G_t dmu,                         (3.5)
```

which is exactly the rectangle law of `(D^kY)_(k in F)` under `nu=mu^s`.
This handles arbitrary signed `F`: its elements occur only as fixed
internal offsets in the `G_t`.

Now freeze a row index `m` and all tests currently required.  A test of
one augmented complete block is a single bounded observable `H_j^(m)` on
the base.  Choose `a_(m,1)=0`.  Once `a_(m,1),...,a_(m,j-1)` have been
chosen, twofold mixing gives

```text
int [product_(u<j) H_u^(m)(T^(a_(m,u))x)]
       H_j^(m)(T^a x)dmu
 -> product of the two integrals                         (3.6)
```

as `|a|->infinity`.  Choose `a_(m,j)` far enough that (3.6) holds for the
finite test list and outside the finitely many intervals which would put
any new physical time close to an old one.  Induction in `j` makes the
`q` augmented blocks as close as desired to the `q`-fold product of the
one-block law.

At diagonal stage `l`, include the first `l` tests from a countable
rectangle algebra, every lag in `[-l,l]`, the selector tests for `P`, and
the first `l` complete-block tests determining `lambda`.  First take the
row late enough for (1.3), (3.4)--(3.5), and the within-row gaps; then
choose the block translations by (3.6), requiring every cross-gap to
exceed `l`.  Diagonalization proves all three assertions for algebra
rectangles.

For a measurable atom of `P`, approximate it in `nu` by the rectangle
algebra.  Every occurrence has the correct limiting marginal, so the
union bound controls the error in any fixed finite Boolean label formula.
This extends the conclusion to the original `P`.  QED.

The order of inputs is important.  Only order-`s` mixing is used within
one remote coalition, and only twofold mixing is used to translate finitely
many whole blocks.  No mixing of the joining system `(X^(s+1),lambda)` and
no quantitative rate is assumed.

## 4. Uniform late-row mean-ergodic dispersion

Let

```text
E_(m,ij)={x:pi_(beta_m(x))(i)=j}.                    (4.1)
```

Changing variables by the root time `a_(m,i)` in (2.4) gives the Markov
operator representation

```text
<f,Q_m g>=eta_m(f tensor g),

Q_m=sum_(i!=j) M_(h_(m,ij)) U^(d_(m,ij)),            (4.2)

h_(m,ij)=q^(-1)U^(-a_(m,i))1_(E_(m,ij)).             (4.3)
```

Here `Q_m` is self-adjoint and bistochastic because `eta_m` is symmetric
with both marginals `mu`.  The coefficients in (4.3) are fixed Boolean
functions of the `q` coalition labels, viewed from block `i`.

### Proposition 4.1 (frozen coefficient dispersion)

For every pair `i!=j`,

```text
lim_(K->infinity) limsup_(m->infinity)
 || K^(-1)sum_(0<=k<K) U^k
      (h_(m,ij)-mu(h_(m,ij))) ||_2=0.                (4.4)
```

#### Proof

By Lemma 3.1, for every fixed integer `ell`,

```text
int h_(m,ij) U^ell h_(m,ij)dmu                       (4.5)
```

converges to the corresponding autocorrelation of one fixed bounded
function `H_ij` on the ideal coalition array

```text
(X^(sq),mu^(sq),D^q).                                (4.6)
```

The common translation by `-a_(m,i)` in (4.3) changes no
autocorrelation.  Since `T` is mixing, every finite Cartesian power of
`T` is mixing; hence `D^q` is mixing and in particular ergodic.

Expand the square of the average in (4.4):

```text
||K^(-1)sum_(k<K) U^k(h_m-mu(h_m))||_2^2
 =K^(-2)sum_(k,l<K)
   <U^k(h_m-mu(h_m)),U^l(h_m-mu(h_m))>.              (4.7)
```

For fixed `K`, (4.5) passes every term of this finite sum to the analogous
mean-square average of `H_ij-EH_ij` under `D^q`.  The latter tends to zero
as `K->infinity` by the mean ergodic theorem.  Taking the fixed-`K` row
limit first proves (4.4).  QED.

This is genuinely stronger than applying the mean ergodic theorem after
freezing one physical row: the `limsup_m` in (4.4) is controlled.  The
control is rate-free because `K` is chosen on the fixed ideal product
system and only then is the row taken late.

### Corollary 4.2 (the frozen selector washes under conjugation)

Let

```text
A_K(R)=K^(-1)sum_(0<=k<K) U^k R U^(-k).              (4.8)
```

For bounded centered `f,g`,

```text
lim_(K->infinity) limsup_(m->infinity)
       |<f,A_K(Q_m)g>|=0.                            (4.9)
```

#### Proof

Conjugating (4.2) gives

```text
A_K(Q_m)=sum_(i!=j) M_(bar h_(m,ij,K))U^(d_(m,ij)),

bar h_(m,ij,K)=K^(-1)sum_(k<K)U^k h_(m,ij).          (4.10)
```

Replace every coefficient by its integral.  The error in the matrix
coefficient is at most

```text
||f||_infinity ||g||_2
 sum_(i!=j)||bar h_(m,ij,K)-mu(h_(m,ij))||_2,        (4.11)
```

which tends to zero in the iterated order by Proposition 4.1.  The
constant-coefficient part is a convex combination of the powers
`U^(d_(m,ij))`; the coefficient integrals are nonnegative and sum to one.
All `|d_(m,ij)|` tend to infinity, so ordinary twofold mixing sends this
part to zero, uniformly over the finite convex combination.  This proves
(4.9).  QED.

There is no subsequential, Cesaro-in-the-original-times, or density-one
conclusion hidden here.  The Cesaro operation is only the auxiliary
conjugation average.  Every physical row and every graph limit remains an
ordinary one.

## 5. What the estimate actually says about the ideal target

For every fixed `K`, frozen-test convergence gives

```text
A_K(Q_m) -> A_K(Q_(P,q))                             (5.1)
```

in matrix coefficients, where `Q_(P,q)` is the operator of the ideal
coupling `eta_(P,q)`.  Corollary 4.2 therefore proves the exact abstract
statement

```text
A_K(Q_(P,q)) -> Pi        weakly as K->infinity.     (5.2)
```

Equation (5.2) is compatible with (2.7).  The reason is that
`eta_(P,q)` is normally not `T times T` invariant.

Already the finite reverse square (1.8) has this defect.  If
`h=C^*f`, then for an integer `k`,

```text
theta_P(U^k f tensor U^k f)
 =||E(D^k h|P)||_2^2
 =||E(h|D^(-k)P)||_2^2.                              (5.3)
```

For fixed finite `P` and centered `h`, mixing of `D` makes the right-hand
side tend to zero as `|k|->infinity`, although

```text
theta_P(f tensor f)=||E(h|P)||_2^2                  (5.4)
```

may be close to `||h||_2^2`.  By contrast, the full reverse square

```text
theta(f tensor g)=<C^*f,C^*g>                       (5.5)

is invariant because `C` intertwines `D` and `T`.

Equivalently, `theta_P` is a finite-rank coupling made from the finitely
many conditional laws `sigma_b`.  Under conjugation its finite-dimensional
response space drifts through the continuous spectrum and escapes weakly.
The positive scalar in (5.4) is localized at internal time zero.  Averaging
conjugates removes it; it does not turn it into an unweighted fixed-power
correlation.

To restore invariance one must take partitions `P_l` generating the whole
coalition sigma-field and `q_l->infinity`, obtaining

```text
Q_(P_l,q_l) -> Q=CC^*,       UQ=QU.                  (5.6)
```

For each fixed `l`, (5.2) still washes `Q_(P_l,q_l)` to product.  For each
fixed `K`, (5.6) makes `A_K(Q_(P_l,q_l))->Q`.  The two iterated limits are
again

```text
lim_l lim_K A_K(Q_(P_l,q_l))=Pi,
lim_K lim_l A_K(Q_(P_l,q_l))=Q.                     (5.7)
```

Proposition 4.1 therefore closes the frozen-row uniformity issue but not
the partition-depth uniformity issue.  Exchanging the limits in (5.7)
would exclude the standard increasing-finite-rank approximation of a
commuting operator and is not a consequence of mixing.

## 6. Exact stationary stress for the finite target

The following model verifies every calculation in Sections 4--5 and
shows that the loss of the scalar is real rather than an artifact of the
proof.

Let `(Omega,mu,T)` be the fair two-sided sign Bernoulli shift.  Take
independent Bernoulli processes `Y_1,...,Y_s` and define coordinatewise

```text
X(t)=product_(u=1)^s Y_u(t).                         (6.1)
```

Let `lambda` be the stationary law of `(X,Y_1,...,Y_s)`.  Every proper
subfamily of these `s+1` processes is independent: if one share is
missing it is a fresh one-time pad.  The complete family is nonproduct,
and all coordinate systems carry the same fixed mixing Bernoulli shift.

For

```text
f(x)=x(0),
b(y_1,...,y_s)=product_u y_u(0),                     (6.2)
```

one has

```text
C^*f=b,             ||C^*f||_2=1.                   (6.3)
```

Freeze the two-atom partition `P` generated by `b`.  Then `theta_P`
couples two anchor processes conditional on their time-zero signs, so

```text
theta_P(f tensor f)=1.                               (6.4)
```

For fixed even `q`, deranged bin matching gives a symmetric bistochastic
coupling with a positive time-zero correlation, approaching one as `q`
grows.  Under simultaneous time translation, however, `b(D^kY)` is the
Bernoulli sign at time `k`.  Its finite-lag correlations vanish exactly
away from zero, and the conjugation averages of the finite response
coupling tend to product exactly as in (5.2).

The full coalition determines the entire anchor process by (6.1), so the
full reverse square is the diagonal joining and its operator is `I`.  The
finite partitions generated by the words `b(0),...,b(l-1)` give the
standard increasing finite-rank projections converging strongly to `I`;
each fixed projection disperses under conjugation.  This is an explicit
model of the two limits in (5.7), with fixed observables and fixed
stationary dynamics.

This stress is an abstract invariant joining, not an off-diagonal graph
limit of the single Bernoulli shift along separated powers.  Indeed the
Bernoulli shift is mixing of all orders, so such a graph limit is product.
The example is used only to audit identities which depend on invariance,
proper marginals, the frozen partition, positivity, or conjugation.  A
proof must use the narrower graph origin in addition to all of those
identities.

There is also a literal one-system frozen-label selector: on one Bernoulli
shift, take the fixed partition generated by the coordinate `x(0)`, choose
finitely many far candidate powers, and pair candidates with equal
coordinate labels.  The resulting uniform-root coupling is symmetric,
bistochastic, supported on far powers, and has a persistent fixed
time-zero correlation.  It fails the R-267 hypothesis for exactly one
reason: its label is read from the candidate anchor itself, not from a
fully separated remote coalition.  Replacing that label by a fixed
coalition test in a Bernoulli system makes it independent once all graph
gaps are late.  Thus the coalition-only frozen-test provenance is not a
cosmetic condition.

## 7. Quantifier and theorem-strength audit

The proved statement (4.4) has the full quantifier order

```text
fix r, the bad row, P, q and epsilon;
choose a finite conjugation scale K;
then take an ordinary sufficiently late graph row.   (7.1)
```

It is uniform over every later row of the specifically diagonalized cloud
sequence.  The construction includes all fixed positive and negative
lags, and all physical cross-gaps tend to infinity.  No rate of mixing is
used.

What is not proved is uniformity in the refining partition:

```text
choose K after P_l with a bound stable as l->infinity. (7.2)
```

The XOR word projections and the orbit-class projections of R-269 refute
such a conclusion from abstract operator, joining, positivity, or
invariance hypotheses.  A theorem establishing (7.2) specifically for
off-diagonal graph limits would force `CC*=Pi` and is therefore equivalent
in strength to eliminating the original bad joining.

The deranged pairing does not change this classification.  It proves exact
finite-stage symmetry, bistochasticity, and far support, but its pairing
still depends on the coalition labels.  Dropping those weights is exactly
the original selector-to-power step.

No induction to higher orders is claimed.  If a uniform partition-depth
descent were supplied, the minimal-failed-order setup would contradict the
existence of every finite least `r`, and hence yield all orders.  Without
that descent, Proposition 4.1 is a strict intermediate lemma only.

## 8. Registry ledger

### Proposed mechanism

Exploit the fact that `P,q` are frozen before the graph row.  Enlarge the
hierarchical cloud construction by every finite internal lag, identify the
selector coefficients with fixed functions on the mixing coalition
product system, and use their mean-ergodic dispersion to remove the
adaptive weights after conjugation averaging.

### Strongest rigorously proved lemmas

1. For even `q`, fixed-point-free leftover pairing produces an exact
   symmetric bistochastic uniform-root cloud coupling supported entirely
   on distinct candidate coordinates and within `2|P|/q` in total
   variation of `theta_P`.
2. The graph clouds may simultaneously retain frozen-selector convergence
   and converge on every finite-lag coalition test, using only order
   `r-1` inside a block and twofold mixing across translated blocks.
3. Every frozen selector coefficient satisfies the uniform late-row
   mean-ergodic estimate (4.4).
4. Consequently the conjugation averages of the frozen selector operators
   converge to product in the iterated order `K` then late row.

### Exact unresolved step and strength

The frozen target `theta_P` (and its finite-`q` approximation) is not
diagonally invariant.  Its positive scalar is allowed to wash out under
conjugation.  Invariance is recovered only in the simultaneous limit
`P_l generating`, `q_l->infinity`; uniformity in that depth is precisely
the missing exchange in (5.7).  Proving it for genuine off-diagonal
clusters would force the full reverse square to be product and is
multiple-mixing-strength, not a consequence of Proposition 4.1.

### Concrete stresses

* stationary coordinatewise XOR with every proper process marginal
  product;
* the two-atom time-zero parity partition and its word refinements;
* exact fixed-point-free bin involutions and rare/uneven bins;
* signed, unordered, and superlacunary physical rows;
* one-system Bernoulli far selectors with a fixed anchor label;
* the increasing finite-rank projections to the diagonal operator;
* the full-group and positive orbit-class projections of R-269.

### Remaining adversarial objection

All finite frozen tests disperse exactly as required, but their response
spaces can drift through infinitely many spectral directions while
increasing to a nonzero invariant response.  Only an additional identity
peculiar to the same fixed observables across unbounded partition depths,
or a direct conversion of coalition weights into one deterministic power,
would prevent that escape.

**Status:** completed frozen-test finite-lag theorem, deranged exact cloud
coupling, operator consequence, invariant-target audit, and fixed
stationary stresses.  This family should be reopened only with a uniform
partition-depth invariant, not with another fixed-`P` mean-ergodic or
full-group symmetrization.
