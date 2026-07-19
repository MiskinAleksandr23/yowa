# R-601 — Nonlinear self-collision polarization and the conditional-variance wall

## 0. Verdict

Let `r=s+1>=3` be a least failed mixing order.  Normalize the anchor time to
zero and take fixed bounded remote tensors

```text
R_a(x_1,...,x_s)=product_(i=1)^s f_(i,a)(x_i),
H_(a,m)(x)=product_(i=1)^s U^(n_i(m))f_(i,a)(x),       (0.1)
```

where all primitive times in each row are separated.  Along a graph
subsequence

```text
lambda_m=(Id,T^(n_1(m)),...,T^(n_s(m)))_*mu ->lambda. (0.2)
```

Let `Q:L2(mu^s)->L2(mu)` be the remote-to-anchor conditional expectation.
Then `H_(a,m)->h_a=QR_a` weakly.  The remote variable `R_a` belongs to the
proper mixing role block `{1,...,s}`, so neither `|R_a|^2` nor `|h_a|^2`
can itself have nonconstant compact spectrum.  The nonlinear danger begins
after reattaching the anchor,

```text
G_a=f_(0,a)(X_0)R_a(X_1,...,X_s),                     (0.1a)
```

or for another genuinely full-role observable.  R-599 left open whether
such a full self-collision can expose a compact component invisible to its
continuous proper-block/source shadows.

The exact new conclusions are:

1. **There is a pointwise positive polarization identity.**  For fixed
   safe bounded full-role observables `A_a`, put

   ```text
   W_(ab)=E_lambda(A_a conjugate(A_b)|X_0),
   h_a=E_lambda(A_a|X_0).                              (0.3)
   ```

   Then

   ```text
   C_(ab)=W_(ab)-h_a conjugate(h_b)                    (0.4)
   ```

   is a positive-semidefinite matrix almost everywhere.  For one tensor,

   ```text
   E(|A|^2|X_0)-|E(A|X_0)|^2=Var_lambda(A|X_0)>=0.    (0.5)
   ```

   There is a second amplitude level,

   ```text
   E(|A|^4|X_0)-E(|A|^2|X_0)^2
      =Var_lambda(|A|^2|X_0)>=0.                      (0.6)
   ```

2. **Norm saturation is the exact conditional theorem.**  For any fixed
   bounded rectangular cluster observable `A` and its graph pullbacks
   `A_m`, equality

   ```text
   ||E(A|X_0)||_2=||A||_(L2(lambda))                  (0.7)
   ```

   is equivalent to strong `L2` convergence of `A_m` to its anchor shadow
   and to `A` being anchor-measurable.  Then its cluster spectral law is a
   source spectral law, so every compact component of `A-EA` is zero.  For
   `A=|G|^2`, (0.7) is exactly vanishing of the second amplitude variance,
   a fourth-moment saturation condition.  For `A=G`, it is vanishing of
   (0.5) and makes all
   polarizations safe.

3. **Uniform integrability is already present and is not enough.**  The
   literal rows are uniformly bounded.  The missing hypothesis is
   convergence in measure, equivalently in this Hilbert setting the norm
   equality (0.7).  Lower-order mixing computes the incoming `L2` and `L4`
   norms but does not force the conditional expectation to retain them.

4. **Banach--Saks convexification does not commute with self-collision.**
   One may choose a subsequence whose Cesaro averages converge strongly to
   `h`.  After squaring, the `N` same-row terms have coefficient `N^(-2)`
   and vanish; the `N(N-1)` cross-row polarizations converge to `|h|^2`.
   Those cross terms contain up to `2s` time clusters, beyond the known
   order-`s` mixing.  Convexification transfers the nonlinear problem from
   self-squares to uncontrolled cross rows.

5. **Every nonconstant compact self-collision component is a full-coalition
   secret.**  For `A=|G|^2`, `G conjugate(L)`, or any fixed bounded
   full-role observable, the conditional expectation of every centered
   diagonal eigenprojection onto every proper role block is zero.  This is
   the R-098/R-591 compact-secret mechanism.  It classifies the component
   as non-rolewise; it does not make it constant.  Even constancy of all
   proper-role conditional variances permits a perfect amplitude secret.

6. **Literal one-`T` provenance does not presently imply saturation.**  For
   the remote R-160/R-395 rows it gives exact limits

   ```text
   ||H_m||_2^2 ->product_i||f_i||_2^2,
   || |H_m|^2 ||_2^2 ->product_i||f_i||_4^4,           (0.8)
   ```

   while the deficits from the corresponding shadow norms are precisely
   the integrals of (0.5) and (0.6).  R-160 calls the first deficit escaped
   noise; the squared row has the same ledger one level higher.  Neither
   lower-order mixing nor the R-395 profile budget forces either deficit to
   vanish.

7. Period-two amplitude clocks, period-three and Hadamard high-rank
   amplitude secrets, shared-noise parity polarizations, Gaussian packets,
   and bounded bilateral diffuse profiles realize every surviving side of
   the identities.  The abstract compact-secret stresses are not claimed
   to be genuine separated-power clusters.  Gaussian and bilateral models
   show that uniform moments and strong convex averages still do not make
   individual squares commute with a weak limit.

Thus R-601 supplies an exact positivity and polarization theorem and the
weakest scalar saturation hypothesis that closes nonlinear compact leakage.
It does not prove that a genuine least-order cluster satisfies that
hypothesis.  The remaining statement is an origin-sensitive no-variance
or strong-graph theorem, which is again of order-descent strength.

---

## 1. Graph shadows and the first conditional-covariance matrix

For a safe bounded full-role rectangular/cylinder observable
`A in L2(lambda)`, set

```text
calQ_mA(x)=A(x,T^(n_1(m))x,...,T^(n_s(m))x),
calQA=E_lambda(A|X_0).                                 (1.1)
```

Graph convergence gives

```text
calQ_mA ->calQA weakly in L2(mu).                      (1.2)
```

For a finite family `A_1,...,A_d`, products are still fixed bounded graph
tests, so

```text
calQ_mA_a conjugate(calQ_mA_b)
 =calQ_m(A_a conjugate(A_b))
 ->W_(ab):=E_lambda(A_a conjugate(A_b)|X_0) weakly.   (1.3)
```

### Theorem 1.1 (conditional polarization)

The matrix

```text
C_(ab)=W_(ab)-h_a conjugate(h_b),
h_a=E_lambda(A_a|X_0)                                 (1.4)
```

is positive semidefinite for `mu`-almost every anchor point.  Equivalently,
for every `c in C^d`,

```text
sum_(a,b)c_a conjugate(c_b) C_(ab)
 =Var_lambda(sum_a c_aA_a | X_0)>=0.                 (1.5)
```

#### Proof

Conditional on `X_0`, (1.4) is the ordinary covariance matrix of the
random vector `(A_1,...,A_d)`.  Expanding the conditional square proves
(1.5).  QED.

For one `A`, define

```text
h=E(A|X_0),
w=E(|A|^2|X_0),
v=w-|h|^2.                                            (1.6)
```

Then

```text
v=E_lambda(|A-h(X_0)|^2|X_0)>=0,
integral v dmu=||A||_(L2(lambda))^2-||h||_2^2.        (1.7)
```

This is the exact norm-escape density, not merely a lower-semicontinuity
inequality.

### 1.1 The amplitude variance is a second, different gap

Apply the same theorem to the scalar observable `B=|A|^2`.  Put

```text
w=E(B|X_0),          u=E(B^2|X_0).                    (1.8)
```

Then

```text
u-w^2=E_lambda((|A|^2-w(X_0))^2|X_0)>=0,             (1.9)
integral(u-w^2)dmu
 =||A||_4^4-||E(|A|^2|X_0)||_2^2.                    (1.10)
```

The first gap (1.7) asks whether the entire complex variable `A` is
anchor-measurable.  The second gap (1.10) asks only whether its squared
amplitude is anchor-measurable.  The second can vanish while a phase secret
remains.  Conversely, knowing only the first two conditional moments does
not force either gap to vanish.

### 1.2 Which square is actually problematic

The literal weak shadow `h=E(A|X_0)` belongs to the original source
`L2(mu,T)`.  Since `T` is mixing,

```text
P_comp^T(|h|^2-E|h|^2)=0,
P_comp^T(h conjugate(k)-E[h conjugate(k)])=0           (1.11)
```

for every pair of bounded source shadows `h,k`.  The same is true of the
source shadow `w=E(|A|^2|X_0)`.

The unresolved object is the joining variable `|A|^2`.  Its anchor shadow
is `E(|A|^2|X_0)=w`, whereas squaring the linear shadow gives
`|E(A|X_0)|^2=|h|^2`.
Their difference is (1.6)--(1.7).  Thus the phrase “compact component of
the shadow square” is harmless at the source level and nontrivial only when
one tries to identify it with the self-collision in the singular graph
limit.

---

## 2. The exact strong-graph conditional theorem

The next theorem isolates the weakest Hilbert norm hypothesis that makes a
fixed nonlinear cluster observable safe.

### Theorem 2.1 (conditional-expectation norm saturation)

Let `A in L-infinity(lambda)` be a fixed rectangular/cylinder observable
whose graph pullbacks

```text
A_m=A o Phi_m                                             (2.1)
```

are defined without choosing representatives on graph-null sets.  Put
`a=E_lambda(A|X_0)`.  The following are equivalent:

1. `||a||_2=||A||_(L2(lambda))`;
2. `A=a(X_0)` `lambda`-almost surely;
3. `A_m->a` strongly in `L2(mu)`;
4. `E_lambda(|A-a(X_0)|^2|X_0)=0` almost surely.

Under these conditions,

```text
sigma_A^(lambda)=sigma_a^(mu).                         (2.2)
```

Consequently the compact projection of `A-EA` for the diagonal action on
`(X^r,lambda)` is zero.

#### Proof

Conditional expectation is an orthogonal projection, so

```text
||A||_2^2-||a||_2^2=||A-a(X_0)||_2^2.                (2.3)
```

This proves the equivalence of 1, 2, and 4.  Graph convergence gives
`A_m->a` weakly and `||A_m||_2->||A||_(L2(lambda))`; weak convergence plus
norm convergence proves equivalence with 3.

For each fixed integer `k`, graph convergence identifies

```text
<A,A o S^k>_lambda=lim_m<A_m,U^kA_m>_mu.              (2.4)
```

Strong convergence makes the right side `<a,U^ka>`, proving (2.2).
The source action is mixing, so every centered source spectral measure is
Rajchman and has no atom.  QED.

### Corollary 2.2 (weakest self-square saturation)

For a safe bounded full-role observable `G`, apply Theorem 2.1 to
`A=|G|^2`.  It is enough and necessary that

```text
||E_lambda(|G|^2|X_0)||_2^2=||G||_4^4.               (2.5)
```

Equivalently, the second variance (1.9) vanishes.  Then `|G|^2` is an
anchor function and has no nonconstant compact component in the cluster.
This condition is weaker than requiring `G` itself to be anchor-measurable.

If instead

```text
||E_lambda(G|X_0)||_2=||G||_2,                        (2.6)
```

then `G=E(G|X_0)` and every bounded polarization or Borel function of `G`
is anchor-measurable.  In particular all `G conjugate(L)` are safe when
both `G` and `L` satisfy their corresponding no-loss conditions.

### 2.1 Uniform-integrability formulation

For a general, not uniformly bounded sequence, convergence in measure

```text
A_m->a
```

together with uniform integrability of `|A_m|^2` implies strong `L2`
convergence by Vitali and hence Theorem 2.1.  For squaring `H_m`, convergence
in measure of `H_m` plus uniform integrability of `|H_m|^4` makes
`|H_m|^2` converge strongly in `L2`.

In the present problem all primitive functions are bounded, so uniform
integrability at every fixed power is automatic.  What is missing is
convergence in measure, or equivalently the norm saturation in Theorem
2.1.  Uniform integrability alone cannot upgrade weak convergence.

---

## 3. Controlled remote polarizations versus the full row

Take two rectangular **remote** top tensors

```text
R=product_(i=1)^s f_i,
P=product_(i=1)^s g_i,
H_m=Q_mR,
K_m=Q_mP.                                             (3.1)
```

Put

```text
b_i=f_i conjugate(g_i),
c_i=integral b_i dmu,
b_i^o=b_i-c_i.                                        (3.2)
```

The same-stage remote polarization is the literal separated product

```text
H_m conjugate(K_m)=product_(i=1)^s U^(n_i(m))b_i.     (3.3)
```

Every term in the expansion of (3.3) involving a nonempty proper subset of
the centered `b_i^o` converges weakly to zero: testing against one fixed
anchor gives at most `s` separated clusters.  Therefore

```text
Q(R conjugate(P))
 =product_(i=1)^s c_i+Q(product_(i=1)^s b_i^o).       (3.4)
```

The only possible nonconstant source shadow is another full remote
top-sector row, now with squared/polarized observables.  Lower-order mixing
does not reduce that shadow further.

For each fixed lag `d`, order-`s` mixing gives

```text
lim_m <H_m conjugate(K_m),
           U^d(H_m conjugate(K_m))>
 =product_(i=1)^s <b_i,U^d b_i>.                      (3.5)
```

Thus the finite-stage spectral measures converge to

```text
sigma_(b_1)*...*sigma_(b_s).                          (3.6)
```

For `R=P`, `b_i=|f_i|^2`.  The only atom in (3.6) comes from choosing the
constant atom in every factor; after centering, the convolution is
continuous and Rajchman.  This is also immediate intrinsically: `R`,
`|R|^2`, and `R conjugate(P)` are measurable in the proper remote role
block, whose diagonal action is mixing.

### 3.1 Reattaching the anchor crosses the failed order

Choose bounded anchor functions `f_0,g_0` and put

```text
G=f_0(X_0)R,
L=g_0(X_0)P,
Z_m=f_0 H_m,
Y_m=g_0 K_m.                                          (3.7)
```

Now

```text
Z_m conjugate(Y_m)
 =(f_0 conjugate(g_0))
    product_(i=1)^s U^(n_i(m))b_i                    (3.8)
```

is an `r=s+1` role product.  Its nonconstant top-centered term is exactly
at the failed order and is not evaluated by lower-order mixing.  Its anchor
shadow is

```text
E_lambda(G conjugate(L)|X_0)
 =f_0 conjugate(g_0) Q(R conjugate(P)).               (3.9)
```

For the full self-square,

```text
E_lambda(|G|^2|X_0)=|f_0|^2 Q(|R|^2),
|E_lambda(G|X_0)|^2=|f_0|^2|QR|^2.                  (3.10)
```

Their difference is `|f_0|^2 Var(R|X_0)`.  A compact component of
`|G|^2` is therefore invisible in the controlled remote convolution and
can enter only through the singular full-role coupling to the anchor.
More generally the mixed conditional covariance polarizes exactly as

```text
Cov_lambda(G,L|X_0)
 =f_0 conjugate(g_0) Cov_lambda(R,P|X_0).             (3.10a)
```

For a finite catalogue this is a diagonal congruence of the positive
remote covariance matrix, so positivity is retained pointwise.

### 3.2 Exact incoming norm budgets

For the remote row, lower-order mixing gives

```text
||H_m||_2^2 ->product_(i=1)^s||f_i||_2^2,
|| |H_m|^2 ||_2^2=||H_m||_4^4
   ->product_(i=1)^s||f_i||_4^4.                     (3.11)
```

Consequently

```text
product_i||f_i||_2^2-||QR||_2^2
 =integral Var(R|X_0)dmu,                             (3.12)
product_i||f_i||_4^4-||Q(|R|^2)||_2^2
 =integral Var(|R|^2|X_0)dmu.                        (3.13)
```

If the second deficit vanishes, `|R|^2` is anchor-measurable and (3.10)
makes the full amplitude `|G|^2` anchor-measurable, closing its compact
component.  Literal provenance proves the incoming inputs in
(3.12)--(3.13), not that either deficit is zero.  The analogous norms for
the full row (3.8) are themselves order-`r` quantities and need not factor.

---

## 4. Banach--Saks polarization: the square becomes cross rows

Let bounded sequences `H_m->h` and `K_m->k` weakly in `L2(mu)`.  Apply the
Banach--Saks theorem in `L2 direct-sum L2`.  There is a common subsequence
`m_j` such that

```text
A_N=1/N sum_(j=1)^N H_(m_j) ->h strongly in L2,
B_N=1/N sum_(j=1)^N K_(m_j) ->k strongly in L2.       (4.1)
```

Uniform boundedness upgrades the product:

```text
A_N conjugate(B_N)->h conjugate(k) strongly in L2.    (4.2)

```

But

```text
A_N conjugate(B_N)
 =1/N^2 sum_j H_(m_j)conjugate(K_(m_j))
  +1/N^2 sum_(j!=ell)H_(m_j)conjugate(K_(m_ell)).     (4.3)

```

The first, same-row term has `L-infinity` norm at most

```text
||H||_infinity ||K||_infinity/N                       (4.4)

```

and tends to zero.  Therefore

```text
1/N^2 sum_(j!=ell)H_(m_j)conjugate(K_(m_ell))
 ->h conjugate(k) strongly in L2.                     (4.5)

```

The strong square of the convexified row is made entirely from cross-row
polarizations.

For `K=H`, there is also the pointwise variance identity

```text
1/N sum_j |H_(m_j)|^2-|A_N|^2
 =1/(2N^2)sum_(j,ell)|H_(m_j)-H_(m_ell)|^2>=0.        (4.6)

```

If the same-stage squares converge weakly to `w`, then (4.1) and (4.6)
give again

```text
w-|h|^2>=0.                                           (4.7)

```

Joint polarization of (4.6) gives the full matrix (1.4).

### 4.1 Why lower-order mixing does not evaluate (4.5)

For literal rows,

```text
H_m conjugate(K_n)
 =product_i U^(n_i(m))f_i
   product_j U^(n_j(n))conjugate(g_j).                (4.8)

```

After grouping bounded time differences, (4.8) may have anywhere from `s`
to `2s` separated time clusters.  Order-`s` mixing evaluates it only when
at most `s` clusters remain.  A generic pair of cross-separated rows has
`2s` clusters and is farther outside the known range.  Choosing the
Banach--Saks subsequence so different rows are mutually separated does not
help; it maximizes the uncontrolled cluster count.

Formula (4.5) is a cancellation statement about the average of
`N(N-1)` high-order terms.  It supplies no decay for an individual term and
no fixed lower-order factorization.  Mazur convex combinations have the
same expansion with weights `a_ja_ell`; unless one weight tends to one,
their nonlinear content is again cross-row.

---

## 5. Compact projections are full-coalition amplitude secrets

Let `S=T^(times r)` on `(X^r,lambda)`, let `J` be a proper role set, and
let `E_J` be conditional expectation onto its complete role processes.
The `J`-marginal action is the mixing product `T^J`.  Conditional
expectation intertwines the actions and hence their spectral projections:

```text
E_J P_zeta^S=P_zeta^(T^J) E_J.                        (5.1)

```

### Theorem 5.1 (compact self-collision secrecy)

For any bounded `A in L2(lambda)`, put `A^o=A-EA`.  For every eigenvalue
`zeta` and every proper `J`,

```text
E_J(P_zeta^S A^o)=0.                                  (5.2)

```

Consequently the entire compact/Kronecker projection satisfies

```text
E_J(P_comp A^o)=0                                     (5.3)

```

for every proper role block.  This applies in particular to

```text
A=|G|^2,
A=G conjugate(L).                                     (5.4)

```

when `G,L` are genuinely full-role observables.  If `A` is measurable in a
proper role block (as `|R|^2` is), then (5.2) forces its compact projection
to vanish immediately.

#### Proof

For `zeta!=1`, the mixing action `T^J` has no `zeta` eigenvector, so the
right side of (5.1) is zero.  At `zeta=1`, it is constant; its mean is the
mean of `P_1A^o`, which is zero, so it is again zero.  Sum the countably
many mutually orthogonal eigenspaces in the separable Hilbert space to get
(5.3).  QED.

The theorem says the opposite of rolewise factorization: every surviving
nonconstant compact amplitude is invisible from each proper role block in
the exact `L2` sense.  When the eigenspaces generate a compact factor, the
same statement for all nontrivial characters is the R-098 independence
criterion.
Even the stronger identities

```text
E(|G|^2|proper roles)=E|G|^2                          (5.5)

```

for all proper blocks permit a nonconstant perfect secret.  Proper-role
conditional variance constancy is therefore not a route to global
constancy.

If the saturation theorem makes `A` anchor-measurable, (5.2) combines with
source mixing to force `P_comp A^o=0`.  Without saturation, (5.2) merely
hides the component from every source shadow.

---

## 6. Why literal one-generator provenance does not supply saturation

The exact `L2` shadow ledger of R-160 is

```text
sigma_(H_m)->tau,
sigma_h<=tau,
sigma_(H_m-h)->tau-sigma_h.                           (6.1)

```

At total mass this is (3.12).  Repeating the same fixed-lag calculation for
the squared factors gives the second incoming convolution (3.6) and total
deficit (3.13).  Boundedness makes both families uniformly integrable in all
fixed `L^p` spaces.  Nothing in one-generator provenance currently turns
either weak convergence into convergence in measure.

The R-395 profile theorem makes the issue quantitative.  It spends the
incoming norm among a fixed shadow, separated Koopman profiles, and a
`U`-vanishing residual.  Its Pythagorean inequality allows

```text
||h||_2^2<lim_m||H_m||_2^2.                           (6.2)

```

The bilateral diffuse residual may retain norm while converging weakly to
zero.  Applying the profile theorem to `|H_m|^2` has the same limitation;
multiplication is not continuous for weak `L2` convergence and does not
transport the original profiles to squared profiles.

Thus the weakest useful reopen hypotheses are exactly one of:

```text
||QR||_2=||R||_2,                                     (6.3)
||Q(|R|^2)||_2=||R||_4^2,                             (6.4)
H_m->QR in measure,                                   (6.5)
|H_m|^2->Q(|R|^2) in measure.                         (6.6)
```

With the already available uniform bounds, (6.3)--(6.6) give the strong
conclusions of Section 2.  None is known from the separated-row identities.

---

## 7. Stress models

### 7.1 Period-two amplitude clock with Haar linear spectrum

The R-599 masked-clock model already realizes (1.5)--(1.10).  Let `Theta`
be the period-two phase, let `xi_t` be iid fair signs, and choose
`a_0!=a_1>0`:

```text
F_t=a_(Theta+t)xi_t.                                  (7.1)

```

Then `F_0` has normalized Haar spectrum, while

```text
|F_t|^2-E|F_t|^2=c(-1)^(Theta+t)                      (7.2)

```

is a nonzero compact eigenvector.  Encode both `Theta+t` and `xi_t` by
additive one-time-pad shares across `r` roles.  Every proper collection of
complete role processes is iid product, while the full coalition recovers
both secrets.  Hence the compact amplitude in (7.2) has constant
conditional expectation and variance from every proper role block.

This is an exact stationary proper-product joining, not a claimed
separated-power cluster of a mixing transformation.

### 7.2 Period three and Hadamard high-rank secrets

Let `q_t` be the unit-modulus period-three eigen-secret of R-591, or its
period-two Hadamard high-rank analogue, and let `xi_t` be an independent iid
full-coalition mask.  For small `epsilon`, put

```text
F_t=(1+epsilon Re(q_t))xi_t.                           (7.3)

```

The iid mask makes the linear correlations of `F` Haar.  But

```text
|F_t|^2=(1+epsilon Re(q_t))^2                         (7.4)

```

has nonzero compact characters of `q_t` (and, for period three, generally
of `q_t^2`).  In the Hadamard model these characters retain the high-rank
full-secret obstruction proved in R-591; squaring does not collapse them to
a rolewise factor.  The original unit-modulus eigen-secret itself has
constant square, showing that amplitude polarization may be either silent
or fully compact without changing the privacy ledger.

### 7.3 Noisy parity and shared-mask polarization

For the noisy-parity root `R_t`, `|R_t|=1`, so self-squaring is constant
regardless of the atom-plus-Haar spectral weight.  However two individually
Haar masked channels

```text
F_t=A(Theta+t)xi_t,
G_t=B(Theta+t)xi_t                                    (7.5)

```

with the **same** iid mask satisfy

```text
F_t conjugate(G_t)=A(Theta+t)conjugate(B(Theta+t)),    (7.6)

```

which can be a compact eigenfunction.  With independent masks, the
polarization remains continuous.  Thus the mixed covariance records shared
noise coupling that neither marginal spectrum sees.  A compact output is
already present in the joint conditional covariance (1.4).

### 7.4 Gaussian packets

Let `e_n` be normalized shrinking first-chaos packets in a mixing circular
Gaussian action.  Then

```text
e_n->0 weakly,
E|e_n|^2=1,
E|e_n|^4=2                                           (7.7)

```

for every `n`.  The family has uniform moments of all finite orders, but
does not converge to zero in measure.  Its centered square lies in the
second Gaussian chaos, is weakly null, and has norm one.  Thus

```text
|e_n|^2 ->1 weakly,          |0|^2=0.                 (7.8)

```

Uniform integrability and approximate invariance do not make squaring
commute.  Since the Gaussian action is mixing, no actual compact component
appears; all the amplitude norm escapes.

### 7.5 Bounded bilateral diffuse profiles

On a Bernoulli shift take independent fair signs `xi_j`, constants
`a,b!=0`, and

```text
H_m=a xi_0+b xi_m.                                    (7.9)

```

Then `H_m->h=a xi_0` weakly, uniformly in `L-infinity`, but

```text
||H_m||_2^2=a^2+b^2>||h||_2^2=a^2,
|H_m|^2 ->a^2+b^2 weakly,
|h|^2=a^2.                                            (7.10)

```

Banach--Saks averages converge strongly to `h`; their cross-row terms
cancel the diffuse `b` energy exactly as Section 4 predicts.  This is a
bounded probability realization of the R-395 fixed-plus-escaping Hilbert
geometry.  It is not a least-order separated product, so it tests the
functional-analytic inference rather than the open provenance theorem.

---

## 8. Exact frontier and quantifier audit

1. `H_m->h` and `|H_m|^2->w` are weak convergences in the fixed source.
   The limiting remote joining variable `R` is not `h`; it satisfies
   `h=E(R|X_0)` and `w=E(|R|^2|X_0)`.  A full observable is obtained only
   after adjoining the anchor, as in `G=f_0R`.
2. Squaring commutes with the graph limit exactly under the no-variance
   condition, not under boundedness or uniform integrability alone.
3. Same-stage squares use only `s` separated primitive times, but their
   nonconstant weak shadow is another full order-`r` row after a fixed
   anchor test.  It is not a lower-order correlation.
4. Convexification must be expanded before applying mixing.  Its diagonal
   terms vanish at scale `1/N`; its off-diagonal terms can have `2s`
   clusters.
5. Spectral projection commutes with conditional expectation, so compact
   self-collision components are invisible to all proper role blocks.  This
   is secrecy, not vanishing.
6. Strong convergence of a fixed graph observable identifies its entire
   cluster spectral measure with the mixing source spectral measure.  This
   is the exact point where compact leakage closes.
7. The amplitude-clock, period-three, Hadamard, and shared-mask models are
   abstract proper-product stresses.  Gaussian and bilateral stresses live
   in one fixed mixing transformation but are not claimed to be genuine
   least-order failures.

**Status.**  The conditional covariance matrix, two-level variance ladder,
Banach--Saks cross-row identity, and exact norm-saturation theorem are
proved.  Ordinary literal one-generator provenance supplies all required
uniform integrability and incoming norm limits, but not saturation or
convergence in measure.  No compact-secret exclusion or order descent is
claimed.

---

## 9. Registry summary

**Exact identities.**  Graph polarizations converge to conditional second
moments, and subtracting products of anchor shadows gives a pointwise
positive covariance matrix.  A second conditional variance measures
whether the squared amplitude itself descends to the anchor.  Banach--Saks
strong squares consist asymptotically entirely of cross-row terms.

**Conditional closure.**  Equality in the conditional-expectation `L2`
contraction is equivalent to strong graph convergence and anchor
measurability.  Applied to `|G|^2`, it is the weakest scalar fourth-moment
saturation that identifies the cluster self-collision with a mixing source
observable and kills every nonconstant compact projection.

**Boundary.**  Lower-order mixing computes both incoming norm budgets but
does not prevent conditional variance.  Every surviving compact
self-collision projection is a full-coalition secret, and all tested
high-rank, parity, Gaussian, and diffuse models fit the ledger.  The open
step is an origin-sensitive saturation/no-variance theorem.
