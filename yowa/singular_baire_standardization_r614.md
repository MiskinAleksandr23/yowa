# R-614 — Singular Baire standardization and marker attenuation

## 0. Verdict

Work on a fixed standard nonatomic Lebesgue probability space
`(X,B,mu)`.  Let `Mix` be the Polish space of invertible mixing
automorphisms in the Alpern--Tikhonov leash topology.  Rows are arbitrary
signed tuples

```text
n(m)=(n_0(m),...,n_(r-1)(m)) in Z^r,
sep(n(m)):=min_(i!=j)|n_i(m)-n_j(m)| -> infinity.       (0.1)
```

The countable-Cartesian singularization of R-609 has one further exact
consequence which is useful but does not cross the Baire boundary.  If
`lambda!=pi:=mu^r` is a genuine graph-cluster limit, choose a bounded
finite product test `H` with

```text
p=int H d lambda != q=int H d pi.                       (0.2)
```

On the countable copy axis the single, row-independent empirical-tail
event

```text
A={lim_d d^(-1)sum_(c=1)^d H(z_c) lies on the p-side
                                      of (p+q)/2}       (0.3)
```

satisfies

```text
lambda^(tensor N)(A)=1,       pi^(tensor N)(A)=0,
Delta_m^(tensor N)(A)=1       for every sufficiently late m. (0.4)
```

The last equality is a separate rowwise strong-law statement.  It is not
an illicit evaluation of an infinite tail event under weak joining
convergence.

For each finite depth `d`, frozen before `m`, the corresponding empirical
classifier has gap

```text
g_d>=1-2 exp(-c d |p-q|^2),                            (0.5)
```

and transfers to every sufficiently late graph row in the ordinary
`m->infinity` limit.  Thus finite depth does **not** have to drift with the
row.  A fixed finite classifier and, after a finite rectangle expansion,
one fixed full-role rectangle are valid witnesses for the given bad
cluster.

What fails is standardization across transformations or neighborhoods.
The exact obstruction has five parts.

1. `A` is a joint full-role tail set, not a mark in the base measure
   algebra and not a rolewise rectangle.  In the product reference measure
   algebra it is null.  Diagonal copy-permutation invariance retains the
   matched full hyperedge; separate rolewise permutation-invariant marks
   are trivial by Hewitt--Savage.

2. Finite hardening is central.  Its Boolean/rectangle catalogue grows
   with `d`, and total-variation gap tending to one does not force one
   rectangle gap to grow.  Noisy parity has testing error exponentially
   small while its full rolewise injective norm is exactly `|rho|` at every
   depth.  The tail tensor operation even turns arbitrarily small positive
   biases into mutually singular laws, so its `1/0` gap is topologically
   discontinuous and forgets the original margin.

3. The marked fixed-witness failure set is an invariant `G_delta` in the
   marked space, but it is meager because its projection lies in the
   meager unmarked bad set.  Kuratowski--Ulam cannot turn one nonempty bad
   fiber into horizontal thickness.  A marked conjugacy orbit is not
   dense: it preserves all marked two-point functions, which the leash
   topology sees.

4. One can validly standardize every finite witness to one member of a
   **countable catalogue** of canonical Boolean types.  This proves that
   every bad conjugacy class meets a countable union of fixed-witness
   `G_delta` sets.  Every one of those sets and their union are meager.
   Saturating by conjugacy recovers the invariant bad set and loses the
   desired `G_delta` conclusion.  A universal finite generator changes the
   same catalogue's notation, not these quantifiers.

5. Packing the catalogue into one half-set pays the marker mass.  If the
   stage-`j` payload changes the role marks on masses `w_(i,j)`, then for
   every signed row and every measure-preserving transformation its entire
   correlation contribution is at most

   ```text
   2 sum_i w_(i,j).                                    (0.6)
   ```

   Disjoint or summable marker banks force this to zero.  The internal
   classifier gap is at most one and cannot compensate.  The same result
   follows from martingale cylinder approximation for any fixed bounded
   observable on a countable product.

Consequently the proposed operations do not produce a nonmeager or open
genuinely invariant bad property.  In fact, under the exact background
theorems used by R-598, every invariant `G_delta` subset of order-`r`
failure is empty: a nonempty one contains a dense conjugacy orbit and is
therefore residual, contradicting the residual rank-one/all-orders class.
The R-609 singularization supplies fixed finite full-role witnesses for
each individual bad system, but no category thickening.  This is a sharp
no-go for tail hardening, universal-generator recoding, countable-product
self-absorption, diagonal conjugacy coding, marked Kuratowski--Ulam, and
summable-marker standardization.  It is not a proof that the unrestricted
bad set is empty.

---

## 1. Exact topological and dynamical hypotheses

Let `(E_j)_(j>=1)` be a countable measure-algebra-dense family and use the
standard weak metric

```text
d(S,T)=sum_j 2^(-j)[mu(SE_j triangle TE_j)
                    +mu(S^(-1)E_j triangle T^(-1)E_j)].          (1.1)
```

For example, with

```text
a(S,T)=sum_(i,j)2^(-i-j)
        |mu(SE_i intersection E_j)-mu(TE_i intersection E_j)|,  (1.2)
```

one may take the leash normalization

```text
tau(S,T)=d(S,T)+sup_(k in Z)a(S^k,T^k).               (1.3)
```

Equivalent summable weights or equivalent complete weak metrics give the
same topology.  The facts used here, with their actual scope, are:

```text
Mix is Polish in the leash topology;                              (1.4)
every conjugacy class in Mix is dense;                            (1.5)
rank-one elements of Mix form a dense G_delta;                    (1.6)
mixing rank one implies mixing of every finite order.             (1.7)
```

The probability space is nonatomic.  In the atomic case a nontrivial
invertible mixing probability automorphism does not exist, so this is the
only substantive setting.

For measurable sets `B=(B_0,...,B_(r-1))`, define

```text
c_T(B,n)=mu(intersection_i T^(n_i)B_i)-product_i mu(B_i). (1.8)
```

For each one fixed signed tuple `n`, the map `(T,B)|->c_T(B,n)` is
continuous on

```text
Mix times MALG(mu)^r,                                  (1.9)
```

where `MALG(mu)` has metric `mu(A triangle B)`.  Indeed, for fixed `n_i`,
weak convergence and continuity of group operations give

```text
mu(T_k^(n_i)B_i triangle T^(n_i)B_i)->0,              (1.10)
```

and changing the mark gives the uniform estimate

```text
|c_T(B,n)-c_T(C,n)|<=2 sum_i mu(B_i triangle C_i).    (1.11)
```

Negative exponents cause no change because inversion is continuous and
measure preserving.  A common translation of all `n_i` leaves (1.8)
unchanged.  No ordering, positivity, arithmetic progression, or Cesaro
limit is assumed anywhere below.

The exact fixed-mark failure set is

```text
F_(B,epsilon)
 =intersection_(N>=1) union_(sep(n)>N)
    {T in Mix:|c_T(B,n)|>epsilon}.                    (1.12)
```

It is `G_delta`.  Let `Bad_r` be all transformations which fail order-`r`
mixing.  R-598's uniform approximation by a countable measure algebra gives

```text
Bad_r=union_(B in C^r) union_(epsilon in Q_+)
          F_(B,epsilon),                              (1.13)
```

so `Bad_r` is invariant `Sigma^0_3`.  By (1.6)--(1.7),

```text
Bad_r is meager.                                      (1.14)
```

This category conclusion is a background input, not an assertion that
`Bad_r` is empty.

### 1.1 The invariant `G_delta` barrier

The following elementary theorem is the target any positive Baire route
would have to reach.

**Theorem 1.1.**  If `P subset Bad_r` is conjugacy invariant and `G_delta`
in `Mix`, then `P` is empty.  In particular, an open subset of `Bad_r` is
empty even without the invariance assumption.

**Proof.**  If `T in P`, invariance puts the whole conjugacy orbit of `T`
inside `P`; (1.5) makes `P` dense.  A dense `G_delta` in the Polish space
`Mix` is residual, contradicting the disjoint residual rank-one class in
(1.6)--(1.7).  The open assertion follows directly because every nonempty
open set meets that residual class.  QED.

Thus it would suffice to turn existence of one bad transformation into a
nonempty invariant `G_delta` bad property.  The rest of this report proves
that the named standardizations do not perform that upgrade.

---

## 2. The fixed empirical-tail separator

Let

```text
Delta_m=(x |-> (T^(n_0(m))x,...,T^(n_(r-1)(m))x))_*mu
   ->lambda != pi=mu^r                                      (2.1)
```

on rolewise rectangles, in the ordinary `m->infinity` limit.  At a least
failed order every proper marginal of `lambda` is the corresponding product
marginal.  No part of the present section needs the Lebesgue residual of
the original cluster.

Since rectangles determine finite measures, there are bounded rolewise
functions, and one may take finite-algebra indicators, such that

```text
H(z_0,...,z_(r-1))=product_i h_i(z_i),
p=int H d lambda != q=int H d pi.                     (2.2)
```

For the clean Hoeffding formula take `0<=H<=1`; if the sign of `p-q` is
negative, reverse the classifier inequality.  Put

```text
delta=|p-q|,             t=(p+q)/2,
p_m=int H d Delta_m ->p.                               (2.3)
```

Pass to the countable Cartesian source

```text
(Xhat,muhat,That)=(X^N,mu^N,T^(tensor N)).             (2.4)
```

Regrouping copy and role coordinates gives the exact graph laws

```text
Deltahat_m=Delta_m^(tensor N),
Lambdahat=lambda^(tensor N),
Pihat=pi^(tensor N).                                   (2.5)
```

This is the unweighted graph provenance of R-609.  The countable product
preserves every already known lower mixing order, and in the zero-entropy
reduction it preserves zero entropy.

### Theorem 2.1 (one fixed tail event, including late finite rows)

Assume for notation that `p>q` and define

```text
A={z=(z_c)_(c>=1):
       lim_(d->infinity)d^(-1)sum_(c=1)^d H(z_c)>t}.   (2.6)
```

Then

```text
Lambdahat(A)=1,             Pihat(A)=0,                (2.7)
Deltahat_m(A)=1             for every m>=M             (2.8)
```

for one finite `M`.

**Proof.**  Under `Lambdahat`, the variables `H(z_c)` are iid with mean
`p`; under `Pihat` they are iid with mean `q`.  The strong law proves
(2.7).  For each fixed finite row `m`, regrouping the graph source
`mu^N` makes the same variables iid with mean `p_m`.  Since `p_m->p>t`,
one `M` has `p_m>t` for all `m>=M`, and the strong law applied separately
to each such row proves (2.8).  QED.

The quantifier in (2.8) is stronger than merely saying that `A` separates
the limiting joining.  It is nevertheless not a continuity assertion.
Joining convergence in (2.1) controls rolewise rectangles.  The event `A`
uses all roles and infinitely many matched copy cells, so weak/cylinder
convergence does not license evaluation of `Deltahat_m(A)`.  Equation
(2.8) is valid only because its rowwise iid law was computed directly.

### Corollary 2.2 (finite freezing before the graph row)

For finite `d`, put

```text
A_d={d^(-1)sum_(c=1)^d H(z_c)>t}.                     (2.9)
```

Hoeffding gives, in the indicator normalization,

```text
Lambdahat(A_d^c)<=exp(-d delta^2/2),
Pihat(A_d)<=exp(-d delta^2/2),                         (2.10)
```

and hence

```text
Lambdahat(A_d)-Pihat(A_d)>=1-2exp(-d delta^2/2).       (2.11)
```

For every fixed `d`, `A_d` belongs to a finite product algebra.  Therefore

```text
Deltahat_m(A_d)->Lambdahat(A_d)        as m->infinity. (2.12)
```

The legal order is exactly

```text
choose d<infinity; then choose m>=M(d,eta).            (2.13)
```

In particular, once `d` is chosen it is fixed for the entire late tail of
the row.  There is no need for `d=d(m)` and no Cesaro replacement.

### 2.1 What finite hardening really extracts

When `H` is a rectangle indicator, write

```text
X_c=product_i 1_(B_i)(z_(i,c)) in {0,1}.              (2.14)
```

If `A_d={sum_c X_c>=k}`, its exact Boolean Mobius expansion is

```text
1_(A_d)
 =sum_(j=k)^d (-1)^(j-k) binom(j-1,k-1)
      sum_(S subset [d], |S|=j) product_(c in S)X_c.  (2.15)
```

Each monomial is a rolewise rectangle:

```text
product_(c in S)X_c
 =product_i [product_(c in S)1_(B_i)(z_(i,c))].       (2.16)
```

Thus `A_d` is a finite rectangle combination with projective catalogue
weight at most the explicit value

```text
C_(d,k)=sum_(j=k)^d binom(d,j)binom(j-1,k-1).          (2.17)
```

If its graph-versus-product gap is `g_d`, at least one fixed rectangle in
(2.15) has asymptotic bias at least `g_d/C_(d,k)`.  That rectangle is chosen
once and then works for all sufficiently late `m`.  This is a valid fixed
full-role witness, but `C_(d,k)` grows rapidly in the hardening regime.

There is no theorem taking `g_d->1` to one rectangle gap tending to one.
For the noisy-parity law

```text
d lambda_rho/d pi=1+rho product_i x_i,
0<|rho|<1,                                             (2.18)
```

the empirical parity classifier has both errors at most
`exp(-d rho^2/8)`, while for every tensor depth

```text
beta_d^infinity
 =sup_(|f_i|<=1)|int product_i f_i d(lambda_rho^d-pi^d)|
 =|rho|.                                              (2.19)
```

The classifier aggregates an expanding catalogue; it does not amplify one
rolewise rectangle.  R-609's quasirandom multiplication law is stronger:
the hard classifier gap tends to one while every rolewise norm can be made
arbitrarily small uniformly in tensor depth.

For completeness, a fixed finite classifier does give the expected Baire
slice.  If

```text
Phi=sum_(ell=1)^L a_ell product_i f_(i,ell),
C=sum_ell |a_ell|<infinity,                           (2.19a)
```

put

```text
F_(Phi,epsilon)
 =intersection_N union_(sep(n)>N)
   {S:|int Phi(S^(n_0)x,...,S^(n_(r-1))x)dmu
                    -int Phi d pi|>epsilon}.          (2.19b)
```

Every fixed-tuple integrand is a finite sum of continuous correlations, so
`F_(Phi,epsilon)` is `G_delta`.  If it is nonempty, one rectangle in
(2.19a) has limsup defect at least `epsilon/C` along a subsequence; hence

```text
F_(Phi,epsilon) subset Bad_r.                         (2.19c)
```

It is therefore meager by (1.14), and it is not conjugacy invariant unless
the classifier is transported as a mark.  This is the exact finite-depth
endpoint: valid fixed-witness `G_delta`, but no nonmeagerness.

### 2.2 Infinite tensoring destroys the quantitative margin

The `1/0` statement in (2.7) must not itself be treated as a robust gap.
For fixed `0<q<1` and any `delta_j>0`,

```text
Ber(q+delta_j)^(tensor N) perpendicular Ber(q)^(tensor N), (2.20)
```

even when `delta_j->0`.  The single event

```text
{lim_d d^(-1)sum_(c<=d)X_c>q}                         (2.21)
```

has probabilities one and zero for every positive `delta_j`, whereas at
every fixed depth `d` the two laws converge in total variation as
`delta_j->0`.  To obtain a fixed finite testing error one needs depth of
order at least `delta_j^(-2)`.

Therefore tail singularization can turn vanishing finite correlations of
an all-orders-mixing system into an exact rowwise tail separation.  There
is a literal stationary example.  Let `(X_t)` be the symmetric two-state
primitive Markov chain with

```text
P(X_(t+1)=X_t)=(1+theta)/2,       0<theta<1.           (2.22)
```

Its shift is mixing of every finite order.  For the row `(0,m,2m)` and the
product indicator that all three signs are `+1`,

```text
p_m=P(X_0=X_m=X_(2m)=+1)
    =(1/8)(1+theta^m)^2>q=1/8,      p_m->q.            (2.23)
```

On countably many independent chain copies, the single joint tail event

```text
{lim_d d^(-1)sum_(c<=d)H(z_c)>1/8}                   (2.24)
```

has graph probability one for every `m` and product probability zero,
although the transformation is all-orders mixing.  Thus a topological bad
property must retain a fixed positive finite margin such as
`|p-q|>epsilon`; existential `1/0` tail tests alone do not encode failure
of ordinary multiple mixing.

---

## 3. Why the exact tail separator is not a marked witness

The event `A` lies in

```text
(Xhat^r, Pihat)=(X^r)^N                               (3.1)
```

and uses every role.  It is not a set in the base space `Xhat`, so it is
not one of the marks in `MALG(muhat)^r`.  More sharply,

```text
Pihat(A)=0.                                           (3.2)
```

Thus in the product-reference measure algebra on the joint space it is
the zero element.  No product-measure automorphism can send it to a fixed
half-set.  Its probability one under `Lambdahat` is precisely the singular
change of measure which a leash mark is not allowed to use.

### 3.1 The arity obstruction

Every proper role marginal agrees:

```text
(Lambdahat)_I=(Pihat)_I=muhat^I
                         for I proper subset [r].      (3.3)
```

Consequently no set measurable with respect to a proper collection of
roles can separate `Lambdahat` from `Pihat`.  In particular `A` cannot be
equal modulo both measures to a proper-role set.

It also cannot be a full rectangle with the same `1/0` probabilities.  If

```text
Lambdahat(product_i C_i)=1,                           (3.4)
```

then each marginal gives `muhat(C_i)=1`, and hence

```text
Pihat(product_i C_i)=1,                               (3.5)
```

not zero.  Finite unions of many rectangles can approximate `A`; one
rectangle cannot inherit its perfect separation.

### 3.2 Copy permutations and Hewitt--Savage

The event `A` is invariant under a **simultaneous** finite permutation of
the copy index in all roles.  This preserves the matched cells

```text
(z_(0,c),...,z_(r-1,c)).                              (3.6)
```

It is not invariant under independent permutations in different roles;
those destroy the complete hyperedges carrying the secret.

Suppose one tries to replace `A` by rolewise permutation-invariant marks
`C_i subset X^N`.  Under `mu^N`, Hewitt--Savage gives

```text
mu^N(C_i) in {0,1}.                                   (3.7)
```

The same holds for bounded invariant role functions: they are constant
almost surely.  Every rectangle made from these marks is therefore trivial
under both laws.  Countable-product self-absorption

```text
(X^N)^N congruent_to X^(N times N) congruent_to X^N   (3.8)
```

only reindexes the copy cells and does not convert diagonal permutation
invariance into separate rolewise invariance.

An unrestricted isomorphism `Xhat^r->Xhat` could of course encode a joint
set as one base set.  It is not of the rolewise form `J^r`, and after that
recoding the finite graph map is no longer

```text
y |-> (S^(n_0)y,...,S^(n_(r-1))y)                    (3.9)
```

for powers of one fixed transformation.  It discards exactly the
off-diagonal provenance that has to be preserved.

---

## 4. Marked Baire space and the exact Kuratowski--Ulam endpoint

Let

```text
M_r=Mix times MALG(mu)^r.                              (4.1)
```

For rational `epsilon>0`, define the marked failure set

```text
B_epsilon
 ={(T,B): for every N there is n with sep(n)>N
                         and |c_T(B,n)|>epsilon}.      (4.2)
```

By Section 1,

```text
B_epsilon is G_delta in M_r.                          (4.3)
```

The diagonal conjugacy action

```text
J.(T,B)=(J T J^(-1),(JB_i)_i)                        (4.4)
```

preserves `B_epsilon`.  This is the genuinely invariant marked version of
a fixed witness.

Nevertheless,

```text
B_epsilon subset Bad_r times MALG(mu)^r.              (4.5)
```

The right side is meager by (1.14), so

```text
B_epsilon is a meager invariant G_delta.              (4.6)
```

There is no contradiction: it need not be dense in the marked space.

### 4.1 Why marked conjugacy orbits are not dense

For every `i,j` and `k in Z`, the quantities

```text
I_(i,j,k)(T,B)=mu(B_i intersection T^k B_j)            (4.7)
```

are continuous marked-leash invariants under (4.4).  The Boolean atom
vector of `B` is the `k=0` part of this ledger.  Even after fixing that
vector, the values at nonzero `k` vary among marked mixing systems.

If a conjugacy first sends a witness tuple to a prescribed tuple `H`, all
later conjugacies which keep `H` fixed preserve every number
`I_(i,j,k)(T,H)`.  The stabilizer orbit therefore lies in a closed level
fiber of (4.7) and is not generally dense.  Bashtanov's theorem concerns
the full unmarked conjugacy orbit; it supplies no density for this
stabilizer action.

### 4.2 Kuratowski--Ulam gives no horizontal thickness

Kuratowski--Ulam says that a nonmeager Baire subset of a product has
nonmeager fibers over a nonmeager set of base points, after restriction to
a suitable open rectangle.  Here the total set (4.2) is already meager by
(4.5).  A nonempty, open, or even comeager witness fiber over one bad
transformation would not change that: a meager set of base points times
the whole mark space remains meager.

Conversely, for every all-orders-mixing `T` the fiber

```text
(B_epsilon)_T is empty.                               (4.8)
```

Since such `T` form a residual set, this is exactly the fiber statement
one should expect.  No direction of Kuratowski--Ulam promotes existence of
one bad marked point to nonmeagerness in `Mix`.

---

## 5. The strongest valid conjugacy standardization

There is a useful positive theorem, but its endpoint is a countable union,
not one invariant `G_delta`.

For a tuple `B=(B_i)_(i<r)`, record its Boolean atom vector

```text
theta_omega(B)
 =mu(intersection_(i:omega_i=1)B_i
       intersection intersection_(i:omega_i=0)B_i^c),
omega in {0,1}^r.                                    (5.1)
```

On a standard nonatomic probability space, two finite tuples lie in the
same diagonal `Aut(X,mu)` orbit exactly when their atom vectors agree.
Choose, once and for all, one canonical tuple

```text
H^theta=(H_0^theta,...,H_(r-1)^theta)                 (5.2)
```

for every rational probability vector `theta` on `{0,1}^r`.  This is a
countable catalogue.

### Theorem 5.1 (canonical Boolean-type standardization)

If `T in Bad_r`, there are a rational type `theta`, a rational
`epsilon>0`, and a conjugacy `J` such that

```text
J T J^(-1) in F_(H^theta,epsilon).                    (5.3)
```

Equivalently,

```text
Bad_r
 =Sat_conj(union_(theta rational) union_(epsilon in Q_+)
                 F_(H^theta,epsilon)).                (5.4)
```

**Proof.**  Choose a fixed witness tuple `B`, a separated signed row, and
`gamma>0` with

```text
limsup_m |c_T(B,n(m))|>gamma.                         (5.5)
```

Approximate the `2^r` Boolean atoms by a rational atom partition and call
the resulting tuple `B'`.  Nonatomicity permits the approximation with

```text
2 sum_i mu(B_i triangle B_i')<gamma/2.                (5.6)
```

The uniform-in-time estimate (1.11) leaves a fixed positive defect for
`B'` along a subsequence.  A measure-algebra automorphism `J` sends `B'`
to its canonical representative `H^theta`.  Conjugacy transports the
same signed time row and correlation values, proving (5.3).  The two
inclusions in (5.4) are immediate.  QED.

Every fixed set `F_(H^theta,epsilon)` in (5.4) is `G_delta`, but also
meager because it lies in `Bad_r`.  Their countable union is meager.  A
single bad conjugacy orbit meeting that union says nothing about whether
one slice is nonmeager: the orbit itself is dense and meager if it is bad.
Conjugacy saturation restores invariance and gives exactly the
`Sigma^0_3` bad set from (1.13), not an invariant `G_delta`.

This is the precise place where a Baire pigeonhole argument fails.  It
would be valid only if a nonmeager set were covered by the catalogue.
Existence of one point or one dense meager orbit supplies no such set.

### 5.1 Universal finite generators do not reduce the catalogue

Grant a finite generating partition `P` and conjugate it to a canonical
partition of the same atom vector.  Every finite empirical classifier is
then a Boolean formula in a finite name window and finitely many copy
coordinates.  There are countably many such formulas, but the selected
formula, window, copy depth, and threshold depend on the cluster and on
`|p-q|`.

Moreover the marked name data

```text
mu(P_a intersection T^k P_b),       k in Z,            (5.7)
```

are invariants of the marked conjugacy orbit and are explicitly visible
to the leash topology.  A theorem supplying a finite generator does not
make these name laws universal.  It merely realizes the countable
catalogue (5.4) symbolically.

Trying to map the finite joint classifier `A_d subset Xhat^r` directly to
a canonical joint set is still worse.  An unrestricted automorphism of
the joint product is not a diagonal power `J^r`; diagonal automorphisms
have many section and intersection invariants and do not act transitively
on joint classifiers.  The graph provenance (3.9) is preserved only by
the diagonal action.

### 5.2 One repeated half-set is not a universal typed witness

Even before topology, an oriented full-role defect need not be visible to
one set repeated in every role.  On a four-point uniform space choose
centered bounded functions `f,g,h` and, for sufficiently small nonzero
`epsilon`, put

```text
d lambda/d mu^3
 =1+epsilon [f(x)g(y)-g(x)f(y)]h(z).                  (5.8)
```

Every proper marginal is product.  For every measurable `C`,

```text
lambda(C times C times C)-mu(C)^3=0                  (5.9)
```

by antisymmetry in the first two roles, while suitable three differently
typed half-sets have a nonzero rectangle defect.  The checker gives an
exact positive table.  This is an origin-free finite stress, not a claimed
off-diagonal cluster; it proves that a universal same-half-set
polarization is not a measure-algebra theorem.  Arbitrary signed rows keep
the roles oriented, so a valid reduction needs typed marks or an additional
origin-specific symmetry theorem.

---

## 6. The moving-test trap

There are two distinct traps, one for rolewise marks and one for joint
classifiers.

### 6.1 Rolewise `U_N` is identically true

Suppose the witnesses are allowed to depend on `N`, the row, and the
transformation.  Given any automorphism `T`, any signed tuple `n`, and a
set `C` of measure `b`, put

```text
B_i=T^(-n_i)C.                                        (6.1)
```

Then

```text
T^(n_i)B_i=C       for every i,
c_T(B,n)=b-b^r.                                      (6.2)
```

Taking `b=1/2` shows that for every

```text
0<epsilon<1/2-2^(-r),                                 (6.3)
```

the set

```text
U_N=union_(B depending on N) union_(sep(n)>N)
        {T:|c_T(B,n)|>epsilon}                        (6.4)
```

is all of `Mix`.  Density or openness of `U_N` contains no mixing
information.  This is the old quantifier error in its exact half-set form.

### 6.2 Joint rowwise tests are also tautological

For a nonatomic base and one fixed tuple of distinct times, the graph law

```text
Delta_(T,n)=(x |->(T^(n_i)x)_i)_*mu                  (6.5)
```

is singular to `mu^r`: already its first two coordinates lie on the graph
of `T^(n_1-n_0)`, a `mu^2`-null set.  Hence there is a joint test
`Phi_(T,n)` with exact gap one for **every** automorphism and every row.
Finite product-algebra tests approximate that gap arbitrarily well, but
their resolution and definition depend on `(T,n)`.

R-609 avoids both traps.  Its `H`, finite depth `d`, classifier `A_d`, and
rectangle expansion are frozen first and used on all sufficiently late
rows.  The infinite event `A` is also frozen, but Section 3 explains why
it is not a leash mark.  Dropping either fixedness or rolewise factorization
makes the proposed Baire open sets trivial.

---

## 7. Summable markers: exact attenuation

The natural attempt to replace the countable catalogue (5.2) by one fixed
half-set assigns the `j`th formula to a small marker cell.  The following
bound is independent of mixing and is sharp at the scale needed here.

### Theorem 7.1 (set-marker attenuation)

Let `B_i` be baseline role marks and `B_i^(j)` their stage-`j` encodings.
Put

```text
w_(i,j)=mu(B_i^(j) triangle B_i).                     (7.1)
```

For every measure-preserving `T` and every signed tuple `n`,

```text
|c_T(B^(j),n)-c_T(B,n)|<=2 sum_i w_(i,j).             (7.2)
```

**Proof.**  The telescoping intersection inequality and invariance give

```text
|mu(intersection_i T^(n_i)B_i^(j))
 -mu(intersection_i T^(n_i)B_i)|
 <=sum_i mu(T^(n_i)(B_i^(j) triangle B_i))
 =sum_i w_(i,j).                                      (7.3)
```

For numbers in `[0,1]`, telescoping the product gives

```text
|product_i mu(B_i^(j))-product_i mu(B_i)|
 <=sum_i w_(i,j).                                     (7.4)
```

Adding proves (7.2).  QED.

If the marker cells are disjoint for each role, or merely have summable
modification budgets, then

```text
sum_j w_(i,j)<infinity       for every i,              (7.5)
```

and hence

```text
sum_i w_(i,j)->0.                                     (7.6)
```

Even a perfect internal classifier has probability gap at most one, so
its contribution after the marker gate is bounded by (7.2) and vanishes.
Replacing disjoint cells by a convex mixture gives the still sharper
data-processing estimate

```text
TV[(1-w)nu_0+w nu_1,(1-w)nu_0+w pi_1]
 =w TV(nu_1,pi_1)<=w.                                 (7.7)
```

Thus `gap->1` inside the payload cannot overcome `w->0` outside it.

Keeping `limsup_j w_(i,j)>0` avoids attenuation only by reusing a fixed
positive mass.  Such a bank is not summable or asymptotically invisible;
it cannot be inserted at arbitrarily fine leash scales by the small-marker
argument.  In addition, once the mark is fixed, its two-point ledger (4.7)
remains a stabilizer invariant.

### 7.1 Bounded amplitudes and cylinder approximation

The same no-go is not special to disjoint sets.  Let

```text
Y=X^N,       nu=mu^N,       S=T^(tensor N),            (7.8)
```

and let `P_J` be conditional expectation onto the first `J` copy
coordinates.  For fixed `F_i in L_infinity(nu)`, `|F_i|<=1`, and every
signed tuple `n`,

```text
|int product_i F_i o S^(n_i)dnu
 -int product_i (P_JF_i)oS^(n_i)dnu|
 <=sum_i ||F_i-P_JF_i||_1.                            (7.9)
```

This is again telescoping plus measure preservation.  Martingale
convergence gives

```text
||F_i-P_JF_i||_1->0.                                  (7.10)
```

The means obey the same estimate, so the centered correlation error is at
most twice the right side of (7.9), uniformly over all positive and
negative times.

Every fixed half-set or bounded observable is therefore uniformly
approximated by one finite copy core.  Codes assigned to fresh coordinates
beyond every fixed core can influence its correlations only through a tail
whose `L1` mass tends to zero.  In an orthogonal amplitude bank this is the
same Bessel fact: square-summable coefficients tend to zero.  Countable
self-absorption provides infinitely many slots, not a fixed positive
amplitude in infinitely many slots.

The full joint event `A` evades (7.10) only because it is not a bounded
observable on one role.  Under the product joint measure it is null, and
under the singular joining it is full; moving it into a role observable is
exactly the forbidden arity-changing step from Section 3.

---

## 8. The R-600 leash stress and why a hard gap is not a neighborhood

R-600 constructs mixing Bernoulli automorphisms `T_N` and a Bernoulli
limit `T_infinity` on one standard probability space such that

```text
p_0=1+u,
p_1=1+u^2+u^5,
p_(2,N)=u^(-2N)p_0+u^(-N)p_1,                         (8.1)
```

and the three Haar output tracks have the escaping exact relation

```text
Y_0(0)Y_1(N)Y_2(2N)=1.                               (8.2)
```

The limiting third track is independent.  R-600's six-packet calculation
proves equality of every fixed bounded one/two-block law uniformly over
the lag; aligning increasing full cylinder algebras on the common space
then gives

```text
T_N ->T_infinity in the full leash topology.           (8.3)
```

while three fixed half-cylinder sets have the moving defect

```text
mu(A_0 intersection T_N^(-N)A_1
                 intersection T_N^(-2N)A_2)-1/8=1/8.  (8.4)
```

The limit's corresponding third-track correlation is zero.  Every `T_N`
and `T_infinity` is mixing of all orders; each finite system has only one
scale-tied hard spike.

This gives three exact warnings.

1. There is no modulus, depending only on leash distance and the displayed
   fixed marks, which controls all higher correlations uniformly over a
   moving tuple.  Otherwise (8.3) would force the difference in (8.4) to
   zero.

2. A hard one-scale spike is compatible with all-orders mixing.  The
   `intersection_N union_(sep(n)>N)` fixed-witness quantifier cannot be
   replaced by one remote scale.

3. For each fixed tuple, continuity gives an open neighborhood preserving
   that one correlation.  The neighborhoods needed for tuples escaping to
   infinity can shrink to zero.  Intersecting their tail unions gives a
   `G_delta`, not an open set.

Finite-copy empirical amplification does not change this.  Fixing a depth
`d` first gives a finite product of the R-600 systems and another
fixed-test continuity statement, but the required neighborhood still
depends on the moving scale.  Letting `d=d(N)` to harden while the scale
moves is precisely the forbidden diagonal.  Thus a classifier gap close to
one supplies no leash-local persistence.

Reflecting all Laurent exponents gives the same stress for negative times;
common translation handles arbitrary normalization.  No AP-only or
one-sided hypothesis is being used.

---

## 9. Exact no-go theorem for the proposed standardization package

The preceding lemmas can be collected without any heuristic step.

### Theorem 9.1 (standardization attenuation)

Assume (1.4)--(1.7), fix `r>=3`, and suppose a genuine arbitrary-signed
order-`r` graph cluster is nonproduct.  After the R-609 countable-Cartesian
normalization:

1. there is one fixed joint empirical-tail event satisfying (2.7)--(2.8);
2. for every desired finite testing accuracy there is a depth `d`, fixed
   before `m`, and a finite classifier satisfying (2.10)--(2.12);
3. that classifier yields a fixed finite full-role rectangle witness, but
   no depth-uniform quantitative rectangle amplification follows;
4. every such finite witness can be conjugated to one member of the
   countable canonical catalogue in Theorem 5.1;
5. the fixed catalogue slices are meager noninvariant `G_delta` sets, their
   marked invariant versions are meager `G_delta` sets in the marked
   product, and their unmarked conjugacy saturation is `Bad_r`;
6. no diagonal rolewise conjugacy or countable-product self-absorption
   turns the joint tail event into a half-set mark;
7. every disjoint/summable marker or bounded escaping-coordinate packing
   of the catalogue has correlation amplitude tending to zero by
   Theorem 7.1 and (7.9);
8. no hard finite gap supplies a uniform leash neighborhood, by R-600.

Consequently these operations do not imply that existence of one bad
transformation produces a nonempty invariant `G_delta`, an open bad set,
or a nonmeager bad set.  The only way such a conclusion could survive the
proved bounds is to add a nonsummable positive-mass recoupling which is
simultaneously:

```text
rolewise and one-generator origin preserving;
fixed across infinitely many signed separated rows;
locally persistent in the full leash topology;
and independent of the selected classifier/type.      (9.1)
```

This is not supplied by singularity, a universal finite generator,
Cartesian self-absorption, conjugacy density, or Kuratowski--Ulam.  Proving
(9.1) would be new theorem-strength input rather than a standardization of
R-609.

### 9.1 What is and is not ruled out

The report proves a no-go only for the explicit package just listed.  It
does not prove that `Bad_r` is nonempty, empty, complete, or equal to one
conjugacy orbit.  It does not turn the invariant iid noisy-parity or
quasirandom stresses into off-diagonal clusters.  It does not assume a
mixing rate, positive entropy, an ordered row, or Cesaro convergence.

The strongest valid positive output is finite and system-specific:

```text
bad cluster
 ->unweighted singular countable-product cluster
 ->one fixed exact joint tail separator
 ->for each fixed accuracy, one frozen finite classifier
 ->one frozen full-role rectangle
 ->one canonical marked G_delta slice after conjugacy. (9.2)
```

The failed arrow is

```text
one canonical marked slice
 -/-> invariant nonmeager/open bad property.            (9.3)
```

The obstruction is not loss of the original graph row: (2.8) retains it
exactly.  It is the combined arity, category, and amplitude cost of making
that row-independent joint secret into one universal rolewise leash mark.

---

## 10. Finite checker and audit ledger

The companion script

```text
verify_r614_baire_standardization.py                    (10.1)
```

uses exact rational arithmetic to verify:

* the half-set identity (6.1)--(6.3) making moving-witness `U_N`
  tautological;
* noisy-parity empirical hardening and the exact fixed injective norm at
  two copy coordinates;
* the threshold Mobius formula (2.15) and its growing catalogue weight;
* the primitive-Markov formula (2.23), showing exact infinite-copy tail
  separation along an ordinarily vanishing all-orders-mixing coefficient;
* a positive four-point pure-top law satisfying (5.8)--(5.9), with a mixed
  tuple of half-sets detecting the defect;
* the marker attenuation inequality (7.2) for signed times and a summable
  marker schedule.

The Baire, strong-law, Hewitt--Savage, and infinite-product assertions are
proved above and are not delegated to finite computation.

Status: completed/registered.  The result is a sharp standardization
no-go, not an order-descent theorem and not a counterexample to multiple
mixing.
