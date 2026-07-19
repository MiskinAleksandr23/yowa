# R-474: posterior hardening on a literal cyclic diamond

## 0. Outcome

Let `r=s+1>=3`, let `I={0,...,s}`, and let a separated row

```text
p(m)=(p_i(m))_(i in I),       p_0(m)=0,              (0.1)
```

converge to a nonproduct proper-product joining `lambda`.  In every
orientation `a`, disintegrate

```text
lambda(dx_I)=mu(dx_a)kappa_x^[a](dx_(I\{a})).       (0.2)
```

This note tests whether posterior replication closes the first literal
cyclic/commuting-square boundary.  The verdict is exact.

1. After any fixed finite two-scale grid has been frozen, one may attach
   `K` fresh conditional arms in every orientation at every grid cell.
   The literal added times are

   ```text
   tau_c+p_l(q_(c,a,k))-p_a(q_(c,a,k)),
   l!=a.                                              (0.3)
   ```

   Successive row limits give the positive law

   ```text
   gamma_grid(dx_V)
    product_(c in V,a in I,k<=K)kappa_(x_c)^[a](dy_(c,a,k)). (0.4)
   ```

   Hence `K` may genuinely be chosen after the finite grid and every
   finite family of directing-kernel coordinates can be estimated with
   simultaneous error `O(1/K)`.  No singular representative is evaluated
   on the old graph carrier because all decoder tests are fixed before
   the fresh arm rows are sent to infinity.
2. Law (0.4) does not use shared interiors.  Conditional on the frozen
   grid, it merely reveals the generally different kernels at its
   different cells.  It adds no relation between them.
3. The unique literal shared-interior construction is the rectangular
   time table

   ```text
   t_(a,b;i,j)=p_i(m_a)+p_j(n_b),
   1<=a<=M, 1<=b<=N, i,j in I.                        (0.5)
   ```

   There is a positive asymmetric way to make **both empirical decoder
   errors small in this one grid without interchanging limits**.  First
   apply the Hilbert-space Banach--Saks selection to the weak graph
   observables from `m_1,...,m_M`; their equal-weight average converges
   strongly to the kernel coordinate.  This makes every column empirical
   decoder accurate, uniformly under translation by any `p_j(n_b)`.
   Freeze those `m` scales and then choose `n_1,...,n_N` by successive row
   limits.  The complete `n` slabs are conditionally iid over the whole
   `m`-skeleton, so every row decoder is accurate as well.  For any fixed
   row anchor and fixed distinct column anchor the two MSEs are respectively
   `O(1/N)` and `O(1/M)`, and the two samples share their literal interior
   cell.
4. What remains unproved is not simultaneous finite estimation.  The
   transverse `m` samples are only a Cesaro-accurate deterministic graph
   family, not a conditional iid family, and the row and column decoders at
   distinct anchors are different empirical objects.  Equality of the two
   complete conditional-star laws would, after marginalizing to a proper
   set of outer slabs, imply the R-437 compatibility.  Even granting that
   equality would not supply the same-sample premise needed to identify two
   distinct kernel labels.
5. If the synchronized choice `m=n` makes
   `p_i(m)+p_j(m)=p_j(m)+p_i(m)`, a row and its transposed column meet at
   the same physical cells.  Corresponding posterior estimates then have
   the same anchor, not distinct anchors.  The duplicated cells are not a
   new separated-coordinate family.
6. A symmetric hard-parity grid is a sharp positive stress.  Put one sign
   on each unordered pair (loops included), impose parity one on every
   row, and reflect across the diagonal.  Every row and column has the hard
   parity kernel, all path identities and shared cells are exact, and every
   set of fewer than `r` cells is iid.  Nevertheless distinct anchors are
   independent and their directing kernels differ with probability
   `1/2`.  Independent cell noise gives the same stress with noisy-parity
   coefficient `rho` and finite-arm decoding error at most
   `exp(-K rho^2/2)`.

Thus posterior hardening is fully available after a frozen diamond on
fresh tree branches, and simultaneous **empirical** hardening is also
available on a literal shared rectangle by a Banach--Saks/conditional-star
asymmetry.  The surviving gap is a return or same-sample identity between
the two distinct-anchor decoders, not statistical estimation and not merely
the choice of a large replica count.

## 1. Rerooted kernels and finite kernel coordinates

For `a in I`, the rerooted physical row is

```text
G_m^[a](x)
 =(T^(p_l(m)-p_a(m))x)_(l in I),                     (1.1)
```

with coordinate `a` equal to `x`.  Its law converges to `lambda`, so for
a bounded rectangle `h` on `X^(I\{a})`,

```text
Q_m^[a]h(x)
 =h((T^(p_l(m)-p_a(m))x)_(l!=a))
 ->Q^[a]h(x):=int h d kappa_x^[a]                   (1.2)
```

weakly against every fixed bounded anchor test.

Choose, for each orientation, a countable family of real rectangle
contractions

```text
(h_(a,t))_(t>=1)                                    (1.3)
```

which determines probability measures on `X^(I\{a})`.  The directing
kernel can be represented without selecting pointwise densities by

```text
Theta_a(x)=(Q^[a]h_(a,t)(x))_(t>=1) in [-1,1]^N.    (1.4)
```

If `lambda` is nonproduct, every orientation map `Theta_a` is
nonconstant.  Indeed, an almost surely constant kernel in one orientation
would equal its barycenter `mu^(r-1)` and would make `lambda` product.

For `K` conditionally iid arms in orientation `a`, put

```text
qhat_(a,t,K)=K^(-1)sum_(k=1)^K h_(a,t)(Y^k).        (1.5)
```

Conditional variance gives the exact uniform estimate

```text
E[|qhat_(a,t,K)-Q^[a]h_(a,t)(X)|^2 | X]<=1/K.       (1.6)
```

Consequently, for a finite anchor set `V`, all orientations, the first
`L` tests, and `epsilon>0`,

```text
P(max_(v,a,t<=L)|qhat_(v,a,t,K)
       -Q^[a]h_(a,t)(X_v)|>epsilon)
 <=|V|rL/(K epsilon^2).                              (1.7)
```

This is the only posterior estimate needed below.  It is finite,
positive, and makes no assertion about a singular version of a full
conditional density.

## 2. Fresh arms after a frozen diamond

Let a finite core graph have distinct physical times

```text
V={tau_c:c in C}.                                    (2.1)
```

The core may be a literal two-scale diamond, for example

```text
0, p_i(m), p_j(n), p_i(m)+p_j(n),                    (2.2)
```

or the whole `r by r` sum grid.  If formal sums coincide, identify the
corresponding cell; `C` indexes physical cells, not presentations of a
cell.

For every `c in C`, orientation `a`, and replica `k`, choose a new row
index `q_(c,a,k)` and put, for `l!=a`,

```text
tau_(c,a,k,l)
 =tau_c+p_l(q_(c,a,k))-p_a(q_(c,a,k)).              (2.3)
```

### Proposition 2.1 (positive all-orientation star over a fixed core)

For fixed finite `C,K`, the row indices in (2.3) can be chosen in a
finite nested order and then diagonally so that all new times are
pairwise separated, escape every core time, and the joint law converges
to

```text
Gamma_(C,K)
 =gamma_C(dx_C)
   product_(c in C)product_(a in I)product_(k=1)^K
        kappa_(x_c)^[a](dy_(c,a,k)).                 (2.4)
```

Here `gamma_C` is the frozen core law.  If the core itself is an ordinary
off-diagonal cluster, one first fixes a finite graph stage approximating
its current finite tests and then performs the arm construction; one
ordinary diagonal realizes (2.4) together with the core limit.

#### Proof

Order the triples `(c,a,k)`.  At one step all earlier core and arm factors
are one fixed bounded function `F(x)`.  With `x'=T^(tau_c)x`, (1.2) gives

```text
int F(x)Q_q^[a]h(T^(tau_c)x)dmu(x)
 ->int F(x)Q^[a]h(T^(tau_c)x)dmu(x).                 (2.5)
```

Successive use of (2.5) gives the product of the kernels in (2.4).
Diagonalize on a countable rectangle algebra.  When choosing each new row,
also require all of its translated times to be farther than the diagonal
stage from the finitely many times chosen earlier.  Every internal row
difference escapes, so this is possible.  Rerooting permits negative
differences and uses invertibility only.  QED.

### Corollary 2.2 (legal after-core hardening)

After the finite core, a finite list of kernel tests, and a target error
have been fixed, choose `K` from (1.7), and only then choose the physical
arm rows in Proposition 2.1.  The physical estimates at every core cell
and in every orientation have the prescribed simultaneous error.

This order is safe even if the core graph stage was chosen earlier.  The
functions `h_(a,t)` are fixed before the **fresh** graph rows which carry
them.  The singularity of an already frozen graph carrier relative to
`mu^(r-1)` is never used to change a representative on that carrier.

The conditional law (2.4) also states the limitation exactly.  Given the
core, all new branches are independent observations of the pre-existing
random vector

```text
(Theta_a(X_c))_(c in C,a in I).                      (2.6)
```

They do not change its law and impose no equality between two entries of
(2.6).  The added incidence complex is a collection of trees attached to
the cyclic core.

## 3. The literal shared-interior rectangle

Fix `M` row scales `m_1,...,m_M` and `N` column scales
`n_1,...,n_N`.  The complete shared time table is

(In this section `a,b` are replica/scale labels; the kernel orientations
continue to be indexed by `i,j in I`.)

```text
t_(a,b;i,j)=p_i(m_a)+p_j(n_b),
1<=a<=M, 1<=b<=N, i,j in I.                          (3.1)
```

It has the pointwise commuting-square identity

```text
p_i(m_a)+p_j(n_b)
 =(p_i(m_a))+p_j(n_b)
 =(p_j(n_b))+p_i(m_a).                               (3.2)
```

For fixed `(a,i)`, the `b`th row arm is

```text
Y_(a,i)^b
 =(T^(p_i(m_a)+p_j(n_b))x)_(j!=0)                   (3.3)
```

over the anchor

```text
X_(a,i)=T^(p_i(m_a))x.                               (3.4)
```

For fixed `(b,j)`, the `a`th column arm is

```text
Z_(b,j)^a
 =(T^(p_i(m_a)+p_j(n_b))x)_(i!=0)                   (3.5)
```

over

```text
W_(b,j)=T^(p_j(n_b))x.                               (3.6)
```

The cells in (3.3) and (3.5) are the same interior array, grouped in two
different directions.

### 3.1 Exact row-ordered block kernel

Freeze the `m` scales and define

```text
C_m(x)=(T^(p_i(m_a))x)_(a<=M,i in I),
gamma_m=(C_m)_*mu.                                   (3.7)
```

The map is injective modulo null sets because every `i=0` coordinate is
`x`.  For one column scale `n`, the graph array is

```text
(C_m(T^(p_j(n))x))_(j in I).                         (3.8)
```

For fixed bounded block tests `F_j`, the original row convergence gives

```text
int product_j F_j(C_m(T^(p_j(n))x))dmu(x)
 ->int_(X^I)product_j F_j(C_m(x_j))dlambda(x_I).     (3.9)
```

Disintegrating (3.9) over its zero slab gives the block kernel

```text
CalK_(m,C_mx)
 =Law((C_m(Y_j))_(j!=0) | X=x),
(Y_j)_(j!=0)~kappa_x^[0].                           (3.10)
```

Successively choosing `n_1,...,n_N` therefore gives the honest
conditional block star

```text
gamma_m(dz) product_(b=1)^N CalK_(m,z)(dU^b).       (3.11)
```

No relative-product continuity is used: `m` is frozen throughout these
`N` weak limits.

Choose the disintegrations on a common conull set so that they are
equivariant for the countable group of integer powers of `T`; this is
possible because `lambda` is invariant under the diagonal action.
Project the `b`th
block arm to coordinate `(a,i)` in every remote role `j`.  Equation
(3.10) gives

```text
Law((T^(p_i(m_a))Y_j)_(j!=0)|x)
 =(T^(p_i(m_a)))^(tensor s)_*kappa_x^[0]
 =kappa_(T^(p_i(m_a))x)^[0].                        (3.12)
```

Thus, conditional on the whole `m`-skeleton, the `N` arms in (3.3) are
iid for each fixed row anchor, and (1.6) applies exactly.  Different row
anchors inside one block `b` are generally coupled through the same
`Y=(Y_j)`; they are not independent copies of their kernels.

After taking any further ordered limits in the `m_a`, every fixed finite
row-decoder error bound survives.  A determining-algebra diagonal gives
ordinary physical times of the form (3.1).  Apart from the forced
duplicates with `i=0` or `j=0`, which are identified as anchors, the row
indices can be chosen so that all distinct final sums are pairwise
separated.

### 3.2 A transverse Banach--Saks decoder in the same ordered law

Full transverse conditional independence is unnecessary for empirical
kernel estimation.  Fix rectangle contractions `h_1,...,h_L` on the
remote roles and write

```text
H_(m,t)(x)
 =h_t((T^(p_i(m))x)_(i!=0)),
q_t(x)=Q^[0]h_t(x).                                  (3.13)
```

The row joining convergence says `H_(m,t)->q_t` weakly in `L2(mu)`.  The
convergence was initially tested against bounded functions, but uniform
boundedness and density extend it to all of `L2`.  In the Hilbert direct
sum

```text
calH=direct_sum_(t=1)^L L2(mu),
v_m=(H_(m,t)-q_t)_(t<=L),                            (3.14)
```

we therefore have `v_m ->0` weakly.  Choose a subsequence
`m_1<m_2<...` recursively so that, for `a<c`,

```text
|<v_(m_a),v_(m_c)>_calH|<=2^(-c).                   (3.15)
```

If `B=sup_m||v_m||_calH`, then the equal-weight averages satisfy the
explicit Banach--Saks estimate

```text
||M^(-1)sum_(a=1)^M v_(m_a)||_calH^2
 <=B^2/M+2M^(-2)sum_(c=2)^M(c-1)2^(-c)
 <=B^2/M+2/M^2.                                     (3.16)
```

The recursive choice may simultaneously make every new nonzero skeleton
time farther than the selection stage from all earlier skeleton times.
Only finitely many tests are vectorized, exactly as required by a finite
decoder.

Now freeze `m_1,...,m_M`.  At an arbitrary translated column anchor

```text
W_(b,j)=T^(p_j(n_b))x,                               (3.17)
```

define the column empirical decoder

```text
Chat_(b,j,t)
 =M^(-1)sum_(a=1)^M
   h_t((T^(p_i(m_a)+p_j(n_b))x)_(i!=0)).             (3.18)
```

Translation invariance gives, **before any limit in `n_b`**, the exact
identity

```text
sum_(t=1)^L E|Chat_(b,j,t)-q_t(W_(b,j))|^2
 =||M^(-1)sum_(a=1)^M v_(m_a)||_calH^2
 <=B^2/M+2/M^2.                                     (3.19)
```

This bound is uniform in the integer `p_j(n_b)`.  After the `m` skeleton
has been frozen, choose `n_1,...,n_N` by the successive block-star limit
of Section 3.1.  For a fixed row anchor `(a,i)` its decoder

```text
Rhat_(a,i,t)
 =N^(-1)sum_(b=1)^N
   h_t((T^(p_i(m_a)+p_j(n_b))x)_(j!=0))              (3.20)
```

has, in the limiting physical law,

```text
E|Rhat_(a,i,t)-q_t(T^(p_i(m_a))x)|^2<=1/N.           (3.21)
```

Finite graph stages approximate the finitely many second moments in
(3.21); the column estimate (3.19) holds at every such stage unchanged.
Thus one ordinary separated diagonal realizes both estimates.  In
particular, fix `(a_*,i_*)` and `(b_*,j_*)` with distinct anchor times.
For arbitrarily small `eta>0`, choose `M,N` so that the sum of their two
finite-test MSEs is below `eta`.  Their row and column samples meet at the
literal cell

```text
p_(i_*)(m_(a_*))+p_(j_*)(n_(b_*)).                  (3.22)
```

No limit was interchanged.  The first decoder uses strong Cesaro
approximation of deterministic graph observations; the second uses a
conditional iid star.  They estimate the same kernel-coordinate map `q_t`
at two different anchors, not one common random value.

### 3.3 The reverse conditional-star law

Freeze the `n` scales and repeat the proof with the two axes transposed.
Successive `m_a` limits give a block star whose projections are the `M`
iid column arms in (3.5).  Call the resulting ordered laws

```text
Gamma_(M,N)^(row),      Gamma_(M,N)^(col).           (3.23)
```

At every finite stage the time table and the pointwise cells are the same
after transposition.  Equality of the two limiting laws on full block
rectangles is not a finite identity.  For `M=N=1`, marginalizing the complete
square to any proper nonempty set of moving outer slabs gives exactly the
two rectangular limits in R-437.  Consequently equality of the complete
square would imply mixing of the diagonal cluster system
`(X^r,lambda,T^(tensor r))` along every such marked proper subrow.  The
converse is not asserted, because R-437 does not control the omitted full
outer slab.  For larger `M,N`, the decoder events are still complete moving
slab tests and lie beyond the certified cell-count WAP range.

Consequently:

```text
Gamma_(M,N)^(row)  gives row conditional-iid factorization;
Gamma_(M,N)^(col)  gives column conditional-iid factorization;
both factorizations in one shared-interior law require, at minimum,
the R-437 proper-slab compatibility.                                  (3.24)
```

This is not repaired by taking `M,N` large.  Posterior concentration is
inside each already licensed conditional star; it does not equate the two
stars.  The universal full multiple-mixing theorem would imply the needed
rectangular compatibility after all repeated presentations are identified,
so this compatibility is no stronger than the target theorem.  No converse
reduction is proved.  Proposition (3.19)--(3.21) shows that equality of the
two star laws is also unnecessary for simultaneous **accuracy**.  More
importantly, even granting full equality would not identify two distinct-
anchor empirical objects; Section 5 isolates that separate return premise.

## 4. Why choosing replica counts after the grid changes the geometry

There are two legal choices.

### 4.1 Fresh local replicas

Freeze the diamond and then choose `K`.  Proposition 2.1 realizes all
local replicas and makes both endpoint kernel estimates accurate.  Their
supports are new translated row shapes chosen separately for every anchor.
Except for the anchor, two such arms share no cell.  This is the positive
tree branch, with law (2.4).

### 4.2 Shared replicas

To share the southeast cell of every row/column sample, a column scale
`n_b` must be reused at all `m_a` anchors, and a row scale `m_a` must be
reused at all `n_b` anchors.  Thus the whole `M by N` table (3.1) must be
part of the construction.  At an `n_b` limit the test is a product of
several translated copies of the **same moving row**, not one graph
operator against a fixed anchor test.  Formula (3.9), rather than a
product of the individual `kappa` kernels, is the licensed limit.

Giving every anchor its own fresh scale restores successive weak
convergence but destroys the equalities in (3.2).  The exact distinction is

```text
fresh unshared shapes  => all-orientation conditional-iid laws;
shared common scales   => one-axis conditional-iid law
                          plus transverse Banach--Saks accuracy;
two conditional-iid factorizations on the same shared law
                       => rectangular interchange still required.     (4.1)
```

If a decoder or a finite partition is instead refined on an already
frozen old interior graph, product-space accuracy supplies no control:
that graph law is singular to the product remote law.  The finite
rectangle spike of R-462 can change the decoder on almost all old graph
points while changing it on arbitrarily little product mass.  Fresh arms
avoid this issue, but again are not the old shared interiors.

## 5. The same-sample lemma and its failed premise

The probabilistic idea behind the proposed route is valid under its
literal hypothesis.

### Lemma 5.1 (two empirical estimates on the same sample)

Let `Theta,Theta'` take values in a metric space and let `E_K` be one
random empirical object.  If estimators `D_K(E_K),D'_K(E_K)` satisfy

```text
P(d(D_K,Theta)>epsilon)<=alpha_K,
P(d(D'_K,Theta')>epsilon)<=beta_K,
d(D_K,D'_K)=0 a.s.,                                  (5.1)
```

then

```text
P(d(Theta,Theta')>2epsilon)<=alpha_K+beta_K.         (5.2)
```

In particular, errors tending to zero on a determining sequence force
`Theta=Theta'` almost surely.

#### Proof

Outside the union of the two error events, the triangle inequality gives
`d(Theta,Theta')<=2epsilon`.  QED.

The shared grid does not satisfy the premise.  A row estimator uses the
coalitions (3.3), while a column estimator uses (3.5).  For two fixed
distinct anchors their `N` and `M` samples meet in only one cell of
the `M by N` array; they are not the same empirical objects.  Declaring
their outputs equal is precisely a row/column completion or medial
identity, absent from the positive kernel circuit.  Equations
(3.19)--(3.21) make both estimates accurate and therefore show sharply
that estimation is not the missing premise.  If one additionally wants
both complete conditional-iid laws rather than accuracy, the required
compatibility is (3.24).

If transposition makes the two empirical samples literally identical,
then the row and column presentations refer to the same physical anchor.
Lemma 5.1 then returns the tautology `Theta(X)=Theta(X)`.

## 6. Hard/noisy parity and synchronized collisions

### 6.1 A symmetric hard grid

Let one binary variable `z_(ij)=z_(ji)` be attached to every unordered
pair `{i,j}`, allowing loops, with `i,j in I`.  Give the array Haar law on
the linear code

```text
sum_(j in I) z_(ij)=0 mod 2             for every i. (6.1)
```

Write `X_(ij)=(-1)^(z_(ij))`.  Every row and, by symmetry, every column
satisfies

```text
product_(j in I)X_(ij)=1.                             (6.2)
```

Thus in every orientation the anchor sign is a deterministic function of
the other `r-1` signs.  One arm already recovers the directing kernel
exactly.

The dual code is generated by the `r` row-incidence vectors.  The sum of
the generators in a nonempty vertex set `A subset I`, `|A|=k`, has weight

```text
k+k(r-k)=k(r-k+1).                                   (6.3)
```

The first term counts the selected loops and the second the cut edges.
Its minimum over `1<=k<=r` is `r`.  Hence the dual distance is `r`, and

```text
every set of fewer than r cells is iid fair.         (6.4)
```

In particular any two distinct anchor cells are independent.  Their hard
directing kernels are different exactly when their signs differ, with
probability `1/2`.  Equations (6.1)--(6.2), symmetry, every shared-cell
identity, and perfect posterior recovery therefore coexist without a
distinct-anchor return.

This model is the exact finite support pattern of a synchronized physical
sum grid, where

```text
p_i(m)+p_j(m)=p_j(m)+p_i(m).                         (6.5)
```

The physical equality identifies the two presentations of one cell.  It
does not identify different cells.  Moreover the duplicated presentations
in (6.5) cannot be counted as pairwise-separated coordinates in a mixing
test.

### 6.2 Noisy parity

Multiply every unordered cell sign in the hard grid by an independent
sign of mean `tau`.  The array remains symmetric.  Every row and column
now has the noisy-parity law

```text
2^(-r)[1+rho product_(j in I)x_j],
rho=tau^r.                                           (6.6)
```

Proper cell marginals remain product.  If `P_k` is the product of the
`r-1` remote signs in the `k`th conditionally iid **fresh** arm at an
anchor `X`, then

```text
E(P_k|X)=rho X.                                      (6.7)
```

For `rho!=0`, the sign of the empirical average, adjusted by
`sign(rho)`, has

```text
P(decoder error)<=exp(-K rho^2/2).                  (6.8)
```

At `|rho|=1` the error is zero for `K=1`.  Nevertheless two distinct
anchor signs, and hence their kernel labels for `rho!=0`, remain
independent.  Noise softens posterior recovery but does not create the
missing row/column equality.

The symmetric code is a finite static stress, not a claimed off-diagonal
cluster of a mixing automorphism.  Its role is exact: no argument using
only positivity, all oriented line kernels, shared diamond cells,
synchronization, subcritical product marginals, and arbitrarily accurate
posterior estimates can force distinct-anchor kernel equality.

## 7. Quantifier and provenance audit

1. In Proposition 2.1 the core, the finite determining tests, and `K` are
   fixed before the fresh arm row limits.  Thus every use of weak graph
   convergence has a fixed bounded test.
2. `K` may be selected after a frozen core only for the fresh-arm law
   (2.4).  In the shared table its dimensions `M,N` are selected with the
   finite tests: first a Banach--Saks `m` skeleton is frozen, then the `n`
   rows are sent through successive graph limits.  Neither dimension is
   chosen after the complete shared grid already exists.
3. The row block kernel (3.10) is derived from the actual one-row graph
   limit.  It is not replaced by the product of its coordinate kernels.
   Its coordinate projections give (3.12), which is all that row
   posterior estimation needs.
4. The reverse column construction is a different Fubini order.  Finite
   commutativity and transpose symmetry do not identify it with the row
   law.
5. Banach--Saks decoder accuracy, conditional-star accuracy, finite graph
   approximation, and rectangular interchange are separate estimates.
   Equations (3.19)--(3.21) control the first two without controlling the
   fourth.
6. Old graph representatives are never evaluated through a product-space
   version chosen after the graph.  The one place that would do so is
   explicitly rejected in Section 4.
7. Hard and noisy parity distinguish equal presentations of one physical
   cell from equality of two distinct cells.  No collision is counted as
   pairwise separation.
8. An independent audit expanded (3.16), checked that (3.19) is an exact
   Koopman-isometry identity rather than a moving-test limit, verified the
   conditional variance in (3.21), and found no interchange or time-gap
   defect.  The statement of (3.21) is kept in the ordered limiting law;
   only afterward are its finitely many second moments put into the
   ordinary physical diagonal.

Status: completed positive posterior audit of the first cyclic diamond.
Fresh post-grid arms recover every finite coordinate of every oriented
kernel, simultaneously and with a literal same-`T` separated realization.
They do not use the shared interiors.  A shared `M by N` rectangle hardens
one axis by conditional replicas and the transverse axis by a strong
Banach--Saks graph average in the **same** ordered physical law.  Requiring
both full conditional-iid factorizations still contains the unproved R-437
compatibility and may require more on the complete square.  Even perfect
simultaneous hard recovery plus synchronized collisions does not force a
distinct-anchor return under the finite parity stress.
