# R-425: conditional-square deletion and exact arity amplification

## 0. Outcome

This note proves an origin-preserving arity-amplification theorem which was
missed in the earlier replica ledger.

Let `T` be an invertible measure-preserving transformation and let
`lambda in C_r(T)` be a nonproduct off-diagonal cluster with product law on
every proper coordinate marginal.  Write `r=s+1` and disintegrate over one
coordinate,

```text
lambda(dx,dy)=mu(dx) kappa_x(dy),       y in X^s.       (0.1)
```

The ordinary two-replica star

```text
mu(dx) kappa_x(dy^1)kappa_x(dy^2)       (0.2)
```

is an off-diagonal cluster of the same transformation `T`.  Delete its
common coordinate `x`.  The resulting law

```text
rho(dy^1,dy^2)=int kappa_x(dy^1)kappa_x(dy^2)dmu(x)    (0.3)
```

has the following three properties:

```text
rho in C_(2s)(T),
rho != mu^(2s),
(pi_E)_*rho=mu^E for every proper E subset [2s].       (0.4)
```

Thus a proper-product defect of arity `r` gives one of arity

```text
Phi(r)=2(r-1).                                        (0.5)
```

The construction uses the same single `Z`-automorphism, unweighted graph
limits, ordinary convergence, and genuinely pairwise-separated integer
times.  No Cartesian power, factor, entropy assumption, or rate of mixing
is used.

Consequently an order-four proper-product defect gives one at order six.
An order-three defect first gives one at order four and a second application
gives one at order six:

```text
3 -> 4 -> 6,                 4 -> 6.                  (0.6)
```

Iteration gives proper-product clusters of unbounded arity,

```text
r_n=2^n(r_0-2)+2.                                    (0.7)
```

There is an important qualification.  The least failed order of `T` has
not changed: the old bad row is still present.  More importantly, (0.4)
does not by itself certify proper independence of the *newly adjoined outer
face algebras at every depth* in the R-151/R-405 hierarchy.  The required
statement contains an exchange of two ordered weak limits.  Hence (0.4)
removes the small-arity obstruction for one genuine marked cluster, but it
does not silently license the full R-418/R-423 common-word recursion.

## 1. Off-diagonal cluster notation

For `q>=2`, let `C_q(T)` consist of all weak limits

```text
Delta_(n(m))
 =(x |->(T^(n_0(m))x,...,T^(n_(q-1)(m))x))_*mu
 -> zeta,                                               (1.1)

min_(a!=b)|n_a(m)-n_b(m)| -> infinity.                 (1.2)
```

Common translation of all times does not change `Delta_n`.  Invertibility
therefore permits the normalization

```text
n_0(m)=0.                                              (1.3)
```

All arguments below allow negative times.  The only arithmetic input is
absolute separation.

Suppose `lambda in C_r(T)` is witnessed by

```text
p(m)=(0,p_1(m),...,p_s(m)),       s=r-1.              (1.4)
```

Fix a disintegration (0.1).  Define the Markov operator

```text
Q:L2(mu^s)->L2(mu),
(Qh)(x)=int h(y)kappa_x(dy).                           (1.5)
```

Weak convergence in (1.1) is equivalently, first on bounded functions and
then on `L2`,

```text
int a(x) h(T^(p_1(m))x,...,T^(p_s(m))x)dmu(x)
 -> int a(x)(Qh)(x)dmu(x).                            (1.6)
```

## 2. The conditional two-star has ordinary one-orbit origin

### Proposition 2.1 (two-replica realization)

For every `lambda in C_r(T)`, without any proper-marginal hypothesis, the
law

```text
lambda^[2](dx,dy^1,dy^2)
 =mu(dx)kappa_x(dy^1)kappa_x(dy^2)                    (2.1)
```

belongs to `C_(1+2s)(T)`.  It may be realized at times

```text
0, p_i(a_M), p_i(b_M),             1<=i<=s,           (2.2)
```

whose minimum pairwise distance tends to infinity.

#### Proof

For bounded `a in L-infinity(mu)` and bounded
`h_1,h_2 in L-infinity(mu^s)`, put

```text
Q_mh(x)=h(T^(p_1(m))x,...,T^(p_s(m))x).               (2.3)
```

For fixed `m`, (1.6) applied with the fixed anchor test
`a Q_mh_1` gives

```text
lim_(n->infinity) int a Q_mh_1 Q_nh_2 dmu
 =int a Q_mh_1 Qh_2 dmu.                              (2.4)
```

Now (1.6), with fixed anchor test `a Qh_2`, gives

```text
lim_(m->infinity) int a Q_mh_1 Qh_2 dmu
 =int a(Qh_1)(Qh_2)dmu.                               (2.5)
```

The right side is precisely the integral of
`a(x)h_1(y^1)h_2(y^2)` under (2.1).

Choose a countable determining algebra in each standard probability
space.  A diagonal choice first takes `a_M` far enough for (2.5), for the
first `M` tests, and so that the first row has every internal gap greater
than `M`.  It then takes `b_M` far enough for (2.4), simultaneously for
those tests, so that the second row has every internal gap greater than
`M`, and so that

```text
min_(i,j)|p_i(b_M)-p_j(a_M)|>M.                       (2.6)
```

This is possible because, for fixed `a_M`, every
`|p_i(n)|->infinity`, while the within-row separation of `p(n)` tends to
infinity.  The resulting ordinary diagonal sequence has (2.2), full
pairwise separation, and all its determining integrals converge to (2.1).
Monotone-class approximation gives weak convergence of the measures.  QED.

This proof is an ordered weak-operator calculation.  It does not replace a
finite graph law by a relative square of its weak limit.  In particular it
does not use the false general assertion that relative products are weakly
continuous.

## 3. Deleting the anchor produces a full proper-product joining

Assume from now on that

```text
(pi_E)_*lambda=mu^E
for every proper E subset [r],                         (3.1)

lambda != mu^r.                                       (3.2)
```

### Lemma 3.1 (conditional privacy of every incomplete arm)

For every proper `I subsetneq [s]`,

```text
(pi_I)_*kappa_x=mu^I             for mu-a.e. x.       (3.3)
```

Also

```text
int kappa_x dmu(x)=mu^s.                              (3.4)
```

#### Proof

The marginal of `lambda` on `(x,y_I)` is product by (3.1).  Hence, for
bounded `a(x)` and `b(y_I)`,

```text
int a(x)[int b d(kappa_x^I)]dmu(x)
 =int a dmu int b dmu^I.                              (3.5)
```

Uniqueness of conditional expectation, followed by a countable
determining-class argument, gives (3.3) simultaneously for all `I`.
Equation (3.4) is the proper marginal obtained by deleting the anchor from
`lambda`.  QED.

### Theorem 3.2 (conditional-square deletion theorem)

Let `rho` be (0.3).  Then every proper individual-coordinate marginal of
`rho` is product.

#### Proof

A coordinate subset of the two arms has the form `(I,J)` with
`I,J subset [s]`.  If it is proper in the total set of `2s` coordinates,
then at least one of `I,J` is a proper subset of `[s]`.  Suppose
`I subsetneq[s]`.  Lemma 3.1 gives

```text
rho^(I,J)
 =int kappa_x^I tensor kappa_x^J dmu(x)
 =mu^I tensor int kappa_x^Jdmu(x)
 =mu^I tensor mu^J.                                   (3.6)
```

The other case is symmetric.  QED.

### Theorem 3.3 (the deleted square is nonproduct)

Under (3.2), `rho!=mu^(2s)`.

#### Proof

If `Qh` were constant for every bounded `h on X^s`, then a countable
determining class would give `kappa_x=mu^s` for almost every `x`, and
`lambda=mu^r`, contrary to (3.2).  Choose a bounded real `h` for which
`q=Qh` is nonconstant.  Under `rho`,

```text
int h(y^1)h(y^2)drho=int q(x)^2dmu(x),                (3.7)
```

whereas under `mu^s tensor mu^s` the same integral is

```text
(int qdmu)^2.                                         (3.8)
```

The difference is `Var_mu(q)>0`.  QED.

### Theorem 3.4 (one-`T` arity lift)

The law `rho` satisfies (0.4).

#### Proof

Proposition 2.1 realizes `lambda^[2]` by an ordinary separated tuple of
powers of `T`.  Coordinate projection deleting the time-zero anchor turns
that tuple into a still pairwise-separated `2s`-tuple and turns its weak
limit into `rho`.  Hence `rho in C_(2s)(T)`.  Theorems 3.2 and 3.3 give the
other two assertions.  QED.

## 4. Iteration and reduction of the small arities

### Corollary 4.1 (unbounded arity amplification)

Starting with any nonproduct proper-product cluster of arity `r_0>=3`,
Theorem 3.4 may be iterated.  It gives nonproduct proper-product clusters
of the same `T` at all arities

```text
r_(n+1)=2(r_n-1),
r_n=2^n(r_0-2)+2.                                    (4.1)
```

#### Proof

The output of Theorem 3.4 has exactly the same hypotheses as its input:
ordinary separated one-`T` origin, all proper marginals product, and
nonproduct full law.  Thus the theorem applies again.  Solving the affine
recursion gives (4.1).  QED.

### Corollary 4.2 (least-failure input)

Suppose `T` is twofold mixing but not mixing of all orders, and let `k>=3`
be its least failed order.  Then `T` has a nonproduct proper-product cluster
of some arity at least five.  If `k=3` or `k=4`, it has one of arity
exactly six.

#### Proof

Failure at order `k` supplies a separated sequence and, after passage to a
subsequence, a nonproduct cluster `lambda in C_k(T)`.  Minimality of `k`
makes every proper marginal product.  If `k>=5`, retain `lambda`.  If
`k=4`, Theorem 3.4 gives arity six.  If `k=3`, two applications give
`3->4->6`.  QED.

For `k>5`, the statement of course already has arity at least five; the
formula (4.1) remains available if still larger arity is useful.

### Corollary 4.3 (binary parity ledger)

Let `lambda_(r,rho)` be the sign law

```text
lambda_(r,rho)(x_0,...,x_(r-1))
 =2^(-r)[1+rho product_(i<r)x_i],     0<|rho|<=1.     (4.2)
```

Theorem 3.4 maps it exactly to

```text
lambda_(2r-2,rho^2).                                  (4.3)
```

#### Proof

With `P(y)=product_(i=1)^s y_i`,

```text
kappa_x(y)=2^(-s)[1+rho xP(y)].                       (4.4)
```

Therefore

```text
int kappa_x(y)kappa_x(z)dmu(x)
 =2^(-2s)[1+rho^2P(y)P(z)],                           (4.5)
```

which is (4.3).  This also gives an atom-by-atom check of every assertion
in Theorems 3.2 and 3.3.  In particular `3->4->6` sends
`rho` first to `rho^2` and then to `rho^4`.

## 5. Why two replicas are special

For `N>=2`, delete the anchor from the `N`-star and write

```text
rho_N=int kappa_x^(tensor N)dmu(x).                   (5.1)
```

For `N=2`, Theorem 3.2 applies.  For `N>=3`, a proper coordinate subset
may contain two complete arms and omit a coordinate only from a third arm.
Its marginal then contains `rho_2`, which is nonproduct by Theorem 3.3.
Thus, whenever `lambda` is nonproduct, among `N>=2` one has

```text
rho_N has all proper individual-coordinate marginals product
iff N=2.                                               (5.2)
```

The implication `N>=3 => not proper-product` follows by retaining two
complete arms and any proper part (possibly the empty part) of the
remaining arms.  The noisy-parity formula makes the obstruction explicit:
the marginal of two complete arms has top coefficient `rho^2`.

This corrects the earlier conclusion that a replica star is unusable merely
because two complete remote coalitions are dependent.  That dependence is
exactly the new top interaction after the common anchor is deleted; with
only two coalitions, it is not a proper marginal of the deleted law.

## 6. What has and has not been amplified

### 6.1 The output is a rowwise least-order defect, not a new least order

The law `rho` has precisely the marginal structure of a cluster at a least
failed order.  Nevertheless the transformation `T` still has its original
bad `r`-tuple.  Hence its global least failed order has not increased.

The same elementary obstruction applies to a Cartesian power containing a
coordinate projection onto `T`: that projection retains the original bad
row.  Theorem 3.4 is stronger in the relevant direction because it produces
a full high-arity proper-product cluster without claiming that lower bad
rows of the ambient system disappeared.

### 6.2 Exact ordered-limit boundary for a face hierarchy

Let `p(m)` realize a proper-product cluster `lambda`.  At depth two, the
literal dynamic recursion first forms

```text
eta_1=lim_(m_1)Delta_(p(m_1))                         (6.1)
```

and then clusters `eta_1` along a second copy of the row.  A grid test is
therefore governed by the ordered limit

```text
lim_(m_2) lim_(m_1)
 int product_(i,a)
 f_(i,a)(T^(p_i(m_1)+p_a(m_2))x)dmu(x).              (6.2)
```

For fixed `m_1`, productness of every proper subtuple of the marked row can
factor a proper family of the `a`-blocks as `m_2->infinity`.  That controls
the reverse order

```text
lim_(m_1) lim_(m_2),                                  (6.3)
```

not (6.2).  Qualitative mixing gives no uniform estimate in the moving
block functions needed to exchange these limits.

This is visible in the established orientation ledger.  R-151 uses the
oldest innermost slabs as the certified proper-product direction and uses
the newly adjoined outer zero face for the dynamic cochannel reduction.
It explicitly does not assert that the newly adjoined outer slabs are
product as complete systems.  R-405's outer face embeddings have certified
pairwise Hilbert orthogonality, but that alone does not give the three- and
four-block independence used by a fourth-cumulant recursion.

Consequently Theorem 3.4 supplies a genuine arity-`R>=5` base cluster and a
nonzero full-top response, but it does not by itself supply levelwise
proper-block independence for the outer face embeddings in the
common-word statistic `B_[d]`.  A hierarchy defined using (6.3) would have
the desired newest-block product law, but it need not satisfy the dynamic
same-row cochannel identity belonging to (6.2).  Identifying the two is the
same forbidden ordered-limit compatibility, not a routine reindexing.

Thus the arity restriction in a one-level argument is removed.  Applying
the full R-418/R-423 depth theorem additionally requires a separately
proved compatible proper-face recursion.

## 7. Product, tensor-code, and polarization audits

### 7.1 Dummy roles and direct tensor powers

Padding `lambda` with independent coordinates gives
`lambda tensor mu^q`, whose proper marginal obtained by deleting a dummy
coordinate still contains `lambda`; it is not proper-product.  Taking
independent Cartesian copies on the same `r` roles gives
`lambda^(tensor N)` and leaves the physical arity equal to `r`.

In the parity stress, multiplying the `N` copy signs at each role produces
the same `r`-ary parity law with coefficient `rho^N`.  Tensoring therefore
changes the strength, not the arity, of the defect.

### 7.2 Monomial secret sharing collapses under synchronized reblocking

Suppose `N` independent copies of the parity witness are exposed through
the role functions

```text
A=product_(t=1)^N x_(t,0),
B_(t,i)=x_(t,i),                    1<=i<=s.           (7.1)
```

The star-shaped correlation on `1+Ns` formal roles is `rho^N`.  If one
tries to put all these role functions in one factor algebra, that algebra
also contains

```text
G_i=product_(t=1)^N B_(t,i).                          (7.2)
```

On the original `r` times,

```text
E[A product_(i=1)^s G_i]=rho^N !=0.                   (7.3)
```

Thus the share-generated factor retains an order-`r` defect.  Role-specific
shares can hide it only while the roles are kept in different typed
algebras; one self-joining face has access to the whole common algebra and
can perform (7.2).  This is the exact synchronized-reblocking obstruction
for the elementary tensor/secret-sharing lift.

### 7.3 Fourier formula for one-site factors of parity copies

Let `N` independent copies of (4.2) be given, and let `F_i` be centered real
functions on the one-site cube `{+-1}^N`.  With Walsh coefficients
`hat(F_i)(A)`, the correlation on the original `r` roles is

```text
E product_(i<r)F_i(X_i)
 =sum_(empty!=A subset [N])
    rho^|A| product_(i<r)hat(F_i)(A).                 (7.4)
```

Indeed, in each independent copy a Walsh monomial has nonzero expectation
only when that copy is selected in every one of the `r` roles.  Formula
(7.4) is the exact tensor/polarization ledger.

For `r=4`, taking all `F_i=F` gives

```text
sum_(A!=empty)rho^|A| hat(F)(A)^4>0                  (7.5)
```

for every nonconstant `F` and `rho>0`.  Hence no nontrivial deterministic
one-site factor of finitely many positive-parity copies removes the
fourfold defect.  For odd arity, signed Fourier terms can cancel for a
particular test, so (7.5) must not be asserted there.  In either case,
cancelling one scalar cumulant is weaker than proving that an entire
proper marginal measure is product.

## 8. Quantifier audit and status

1. Every graph limit above is an ordinary weak limit along one sequence;
   nested limits are diagonalized on a countable determining algebra.
2. All displayed physical times are integers and are pairwise separated in
   absolute value.  Common normalization uses `T`-invariance, and negative
   powers use invertibility.
3. The conditional laws are used only after a standard-space
   disintegration.  Equalities such as (3.3) are proved on a simultaneous
   conull set using a countable determining class.
4. Nonproductness is not inferred from a formal joining slogan; it is the
   strict variance identity (3.7)--(3.8).
5. The two-replica construction is unweighted and keeps the original
   one-`T` off-diagonal provenance.  No relative-product continuity is
   assumed.
6. Iteration establishes every finite arity in the explicit sequence
   (4.1), not all integer arities.  Its purpose is to reach arity at least
   five from orders three and four.
7. The report does not claim that the ambient transformation has acquired a
   higher least failed order, nor that a base high-arity cluster supplies
   the unproved outer-face compatibility in Section 6.2.

Status: completed exact one-`T` proper-product arity amplification
`r -> 2(r-1)`, including `3 -> 4 -> 6` and unbounded iteration.  The
remaining hierarchy gap is the ordered-limit compatibility (6.2)--(6.3),
not the existence of a genuine high-arity proper-product cluster.
