# R-400: bounded infinitely-divisible dilations and the independent-increment boundary

**Status:** completed audit.  There is a general no-go, stronger than the
individual Poisson/Gaussian examples.  A nondegenerate classically
infinitely-divisible law on Euclidean space cannot have bounded support.
Thus a literal joint ID law for fixed bounded observables is impossible.
For the only meaningful replacement—unbounded ID coordinates tested by
bounded characteristic or stochastic-exponential reads—weak closure of
the ID class and Levy-axis rigidity imply that tight vector laws with
asymptotically product pairs converge to the full product.  Every bounded
continuous top statistic then vanishes.

The exact positive R-065 Poisson dilation remains outside this theorem
only at the level of an unbounded cumulant.  Its ID vector laws do converge
to product; on the active tag of intensity `p_m`, every bounded
characteristic-exponent interaction is at most `2^r p_m`.  The order-one
cumulant is paid for by amplitudes `p_m^(-1/r)` and failure of uniform
integrability.

No fixed probability-preserving mixing ID dilation with fixed bounded
observables and retained top defect is obtained.  The missing one-`T`
input is a row-adapted independent-increment block factorization in total
variation (or uniformly on characteristic functions), not deterministic
composition of orbit graph kernels.

---

## 1. Least-order input and two different bounded targets

Let `r>=3` be a least failed order.  After a common translate, an ordering
subsequence, and bounded real centering, take

```text
p_0(m)=0<p_1(m)<...<p_(r-1)(m),
min_(i<j)(p_j(m)-p_i(m))->infinity,
int product_(i<r) f_i o T^(p_i(m)) dmu -> kappa !=0. (1.1)
```

Every proper separated subfamily tends to product.  The off-diagonal
cluster `lambda` of the vector of bounded witnesses has proper-product
marginals and is nonproduct.

There are two superficially similar ID targets which must be separated.

```text
(A) the bounded vector itself has an additive ID law on R^r;

(B) an unbounded ID vector Xi_m has a bounded read such as
    exp(i<t,Xi_m>) or a bounded stochastic exponential which retains
    the top interaction.                               (1.2)
```

Target (A) is impossible for any nonconstant bounded marginal, before
mixing or pairwise independence is used.  Target (B) is the meaningful
one; it is ruled out under tightness and asymptotically product pairs by
Sections 2--5.

All limits below are ordinary limits along the selected row.  Negative
original times are harmless: translate one labeled role to zero and pass
to one of the finitely many order types.

---

## 2. Independent recheck: weak closure of Euclidean ID laws

Write `ID_r` for the class of additive infinitely-divisible probability
laws on `R^r`.

### Theorem 2.1 (weak closure)

If `eta_n in ID_r` and `eta_n => eta` weakly, then `eta in ID_r`.

#### Root proof

Fix an integer `q>=2`.  Choose a `q`th convolution root `rho_(n,q)`:

```text
rho_(n,q)^(*q)=eta_n.                                  (2.1)
```

The tight-convolution lemma says that tightness of the `q`fold powers
allows translations `a_(n,q)` for which

```text
rho_(n,q)*delta_(a_(n,q))                              (2.2)
```

is tight.  One proof uses concentration functions: if no translate put a
fixed positive mass of the root in one fixed ball, the same would hold for
its fixed convolution power, contradicting tightness of `eta_n`.

Pass to a subsequence in (2.2).  Its limit is some `rho_q`.  The translated
`q`fold powers are

```text
eta_n*delta_(q a_(n,q)).                               (2.3)
```

Since both (2.3) and `eta_n` are tight, pass again so that
`q a_(n,q)->b_q`.  Continuity of convolution gives

```text
rho_q^(*q)=eta*delta_(b_q).                            (2.4)
```

Therefore `rho_q*delta_(-b_q/q)` is a `q`th root of `eta`.  This works for
every `q`; no consistency between the selected roots is required in the
definition of infinite divisibility.  QED.

The same result follows from triplets.  With truncation
`h(x)=x 1_(|x|<=1)`, tightness controls the adjusted drifts and the positive
measures/matrices

```text
Q_n + integral xx^T/(1+|x|^2) nu_n(dx).              (2.5)
```

Subsequential limits give a Levy triplet whose exponent is the pointwise
limit of the characteristic exponents.  The precise Levy tightness
criterion also records the quantitative consequence used later: on every
relatively compact ID family, for the canonical triplets with this one
fixed truncation,

```text
sup_n [tr Q_n+integral(1 min |x|^2)nu_n(dx)]<infinity (2.6)
```

and the adjusted drifts are bounded, while the large-jump measures are
uniformly tight.  One standard statement uses
`integral |x|^2/(1+|x|^2)nu_n`; this is comparable within a factor two to
the integral in (2.6).  We call the displayed quantity the Levy energy
budget.  The qualitative closure theorem needs only tightness; the
effective estimate in Proposition 5.2 explicitly assumes (2.6).

### Corollary 2.2 (asymptotically ID closure)

Let `d_BL` be a metric for weak convergence.  If `d_BL(lambda_n,ID_r)->0`
and `(lambda_n)` is tight, then every weak cluster point of `lambda_n` is
ID.  Indeed choose `eta_n in ID_r` at distance `o(1)`; it is tight and has
the same cluster points.

This is the stable interpretation of “asymptotically ID” used below.
Approximate divisibility without a topology or a tightness ledger has no
usable closure content.

---

## 3. Literal bounded ID observables are necessarily constant

### Theorem 3.1 (bounded-support ID law is Dirac)

If `eta in ID_r` has bounded support, then `eta` is a point mass.

#### Elementary root/variance proof

It is enough to treat one real coordinate.  Suppose its support lies in an
interval of length `D`.  For every `q`, write its law as the `q`fold
convolution of a root law.  A root must itself have bounded support: an
unbounded one has, with positive probability, all `q` iid copies in the
same remote half-line, making their sum unbounded.  Essential supports add
under convolution, so the root support has diameter at most `D/q`.
Popoviciu's variance bound and independence give

```text
Var(eta)=q Var(root_q)<=q (D/q)^2/4=D^2/(4q).         (3.1)
```

Letting `q->infinity` gives zero variance.  Every coordinate is constant,
so the vector is a point mass.  QED.

In triplet language, a nonzero Gaussian part has unbounded support.  If
the Levy measure is nonzero, choose a one-dimensional projection and a
jump set bounded away from zero on one side.  Its compound-Poisson
component permits arbitrarily many same-side jumps and again has unbounded
support.  Thus only drift remains.

### Corollary 3.2 (fixed bounded observable no-go)

Let `S` be any probability-preserving transformation and let fixed bounded
real observables `F_0,...,F_(r-1)` have at least one nondegenerate marginal.
For arbitrary time tuples, the law of

```text
(F_0 o S^(n_0),...,F_(r-1) o S^(n_(r-1)))            (3.2)
```

is never in `ID_r`.

There is also a uniform asymptotic version.  Fix the bounded marginal laws
`sigma_i`, with one nondegenerate, and let `C(sigma)` be their coupling
set.  It is weakly compact.  The closed set `ID_r` is disjoint from
`C(sigma)` by Theorem 3.1, hence

```text
c(sigma)=inf{d_BL(lambda,eta):lambda in C(sigma),
                                  eta in ID_r}>0.     (3.3)
```

Thus stationary fixed bounded observables cannot even have
`d_BL`-asymptotically-ID joint laws.  This closes target (A) of (1.2)
exactly.  The ID object must be an unbounded latent vector, with bounded
reads applied afterward.

---

## 4. Independent recheck: pairwise-independent ID means product

Let an ID law have Levy--Khintchine exponent

```text
Psi(t)=i<b,t>-.5<t,Qt>
 +integral[e^(i<t,x>)-1-i<t,h(x)>]nu(dx).             (4.1)
```

### Theorem 4.1 (Levy-axis rigidity)

If every pair of coordinates of an ID law on `R^r` is independent, then
all coordinates are jointly independent.

#### Proof with the projection point made explicit

Independence of coordinates `i,j` says that their projected exponent is a
sum of two one-coordinate exponents.  Uniqueness of the two-dimensional
triplet gives

```text
Q_(ij)=0,
nu({x:x_i!=0 and x_j!=0})=0.                          (4.2)
```

For the second statement, the Levy measure of the projected law is the
pushforward of `nu` away from the projected origin.  A product ID law has
that projected Levy measure on the two coordinate axes.  Therefore no
positive Levy mass can project to a point with both coordinates nonzero.
This is a support statement about a positive measure; cancellation of
covariances or signed marks is irrelevant.

Take the finite union of the exceptional sets in (4.2).  Then `nu` is
supported on the union of the `r` coordinate axes, `Q` is diagonal, and
the truncation correction and drift split coordinatewise.  Hence

```text
Psi(t)=sum_i Psi_i(t_i),                               (4.3)
```

so the characteristic function factors.  QED.

### Theorem 4.2 (tight ID pair limits kill every bounded continuous top read)

Let `Xi_m` have ID laws on `R^r`.  Assume their marginals are tight and

```text
Law(Xi_(i,m),Xi_(j,m)) => sigma_i tensor sigma_j
                                                        (i!=j), (4.4)
```

with the same limiting marginals.  Then

```text
Law(Xi_m)=>tensor_i sigma_i.                           (4.5)
```

Indeed marginal tightness makes the vector laws tight.  Every cluster is
ID by Theorem 2.1 and has pairwise-independent coordinates by (4.4), so
Theorem 4.1 makes it the unique product cluster.

The conclusion remains true when the laws are only `d_BL`-asymptotically
ID, by Corollary 2.2.  In particular, for every fixed `t in R^r`,

```text
E exp(i sum_i t_i Xi_(i,m))
 -product_i E exp(i t_i Xi_(i,m)) ->0,                (4.6)
```

and the centered product of the unit characters tends to zero.  The same
holds for every bounded continuous coordinate read.  This is target (B)'s
qualitative no-go.

If one instead wants to pass an unbounded moment or cumulant through
(4.5), the exact extra hypothesis is uniform integrability.  For example,
if

```text
(product_i |Xi_(i,m)|)_m is uniformly integrable,     (4.6a)
```

then truncation plus (4.5) makes the full product moment converge to its
product-limit value.  Uniform `L^(r+epsilon)` bounds, or any Orlicz ledger
which makes the multilinear product uniformly integrable, suffice.  R-065
violates (4.6a); its persistent cumulant cannot be used as a bounded or
uniformly-integrable limit statistic.

On a compact state cube this has a uniform compactness modulus.  If
`a(lambda)=d_BL(lambda,ID_r)` and

```text
p(lambda)=max_(i<j)d_BL(lambda_(ij),lambda_i tensor lambda_j),
d(lambda)=d_BL(lambda,tensor_i lambda_i),             (4.7)
```

then for each `M,r` there is `omega_(M,r)(u)->0` such that every law on
`[-M,M]^r` obeys

```text
d(lambda)<=omega_(M,r)(a(lambda)+p(lambda)).          (4.8)
```

Otherwise a compact countersequence would converge to an ID,
pairwise-independent, nonproduct law, contradicting Theorem 4.1.  Formula
(4.8) is non-effective but genuinely quantitative and topology-stable.

---

## 5. Exact bounded characteristic-exponent ledger

For `A subset I={0,...,r-1}`, let `t_A` retain `t_i` on `A` and put the
other coordinates to zero.  Define the top Mobius difference of the
normalized ID exponent by

```text
Lambda_I(t)=sum_(A subset I)(-1)^(r-|A|)Psi(t_A).     (5.1)
```

For `r>=3`, drift, truncation, and every Gaussian quadratic term cancel.
Finite-differencing the jump exponential gives the exact bounded formula

```text
Lambda_I(t)
 =integral product_(i<r)(e^(i t_i x_i)-1) nu(dx).     (5.2)
```

The integrand has modulus at most `2^r`.  Near zero it is
`O_t(|x|^r)`, hence Levy integrable for `r>=3`.  Formula (5.2) is the
correct bounded replacement for an unbounded order-`r` cumulant.

Pair dependence has an exact nonnegative full-characteristic test.  Put

```text
E_(ij)(s,t)
 =Re[Psi(se_i+te_j)+Psi(se_i-te_j)
      -2Psi(se_i)-2Psi(te_j)]                         (5.3)

 =2 integral (1-cos(sx_i))(1-cos(tx_j)) nu(dx)>=0.   (5.4)
```

The drift and Gaussian terms cancel in the real part.  Vanishing of
(5.4) at one frequency is not an axis-support statement: lattice jumps can
sit at its zeros.  The correct quantified grid statement is next.

### Proposition 5.1 (finite frequency grid detects off-axis Levy mass)

Fix `0<epsilon<R`.  There are a finite set `G subset Q` and `c>0` such
that

```text
sum_(s in G)(1-cos(su))>=c
          whenever epsilon<=|u|<=R.                  (5.5)
```

Indeed, for each nonzero `u` some rational `s` has `1-cos(su)>0`; compactness
of `[-R,-epsilon] union [epsilon,R]` gives a finite subcover and a positive
minimum of the finite sum.  Consequently, on

```text
A_(ij)(epsilon,R)
 ={x:|x|<=R, |x_i|>=epsilon, |x_j|>=epsilon},        (5.6)
```

one has the explicit bound

```text
nu(A_(ij)(epsilon,R))
 <=(2c^2)^(-1) sum_(s,t in G)E_(ij)(s,t).             (5.7)
```

This follows by multiplying the two copies of (5.5), integrating, and
using (5.4).  Taking `epsilon=1/n`, `R=n` proves that

```text
E_(ij)(s,t)=0 for every rational s,t
 iff nu({x:x_i!=0,x_j!=0})=0.                        (5.8)
```

For an ID pair with characteristic function `phi`, the energy can be read
without choosing a logarithm branch:

```text
E_(ij)(s,t)
 =log|phi_(ij)(s,t)|+log|phi_(ij)(s,-t)|
   -2log|phi_i(s)|-2log|phi_j(t)|.                   (5.9)
```

ID characteristic functions never vanish.  Hence convergence of the full
pair characteristic functions to a product makes every fixed-grid energy
tend to zero.  Zero covariance alone supplies none of (5.7)--(5.9).

### Proposition 5.2 (small-jump/large-jump attenuation)

Assume the uniform Levy budget

```text
B=tr Q+integral(1 wedge |x|^2)nu(dx)<infinity.        (5.10)
```

For `0<delta<=1`, any pair `i!=j`, and
`T_t=product_k |t_k|`,

```text
|Lambda_I(t)|
 <=T_t B delta^(r-2)
   +2^(r-3/2) B^(1/2) delta^(-1) E_(ij)(t_i,t_j)^(1/2). (5.11)
```

#### Proof

On `|x|<=delta`, use

```text
product_k|e^(it_kx_k)-1|
 <=T_t |x|^r<=T_t delta^(r-2)|x|^2.                  (5.12)
```

On `|x|>delta`, the Levy mass is at most `B/delta^2`.  Bound the other
`r-2` character factors by two and apply Cauchy--Schwarz:

```text
integral_(|x|>delta) product_k|e^(it_kx_k)-1| nu(dx)
 <=2^(r-2)(B/delta^2)^(1/2)
       [integral |e^(it_ix_i)-1|^2
                 |e^(it_jx_j)-1|^2 nu(dx)]^(1/2)
 =2^(r-3/2)B^(1/2)delta^(-1)E_(ij)(t_i,t_j)^(1/2).  (5.13)
```

This proves (5.11).  QED.

Optimizing `delta` shows, when the right scale is below one,

```text
|Lambda_I(t)|
 <=C_r T_t^(1/(r-1)) B^(r/(2(r-1)))
       E_(ij)(t_i,t_j)^((r-2)/(2(r-1))).              (5.14)
```

Thus under a uniform Levy energy budget, vanishing full pair dependence
forces every bounded top exponent to vanish.  Tiny common jumps cannot
evade the theorem: their top contribution has `r` small factors while the
energy budget charges two.  Rare large jumps cannot evade it either:
their bounded contribution is at most their intensity.

---

## 6. Poisson and marked-Poisson laws: full characteristic audit

Let `N` be a Poisson random measure of intensity `M`, and let
`H=(h_0,...,h_(r-1)):E->R^r`.  The compensated vector

```text
Xi_i=integral h_i(dN-dM)                               (6.1)
```

is ID, with Levy measure the pushforward of `M` by `H`, away from zero.
Its exponent is

```text
Psi(t)=integral[e^(i sum_i t_i h_i(z))-1
                 -i sum_i t_i h_i(z)1_(|H(z)|<=1)]M(dz). (6.2)
```

Theorem 4.1 now gives the exact criterion

```text
Xi_i and Xi_j independent
 iff M({z:h_i(z)!=0 and h_j(z)!=0})=0.                (6.3)
```

Orthogonality `integral h_i h_j dM=0`, zero covariance, or sign
cancellation does not imply (6.3).

For a marked Poisson process with mark vector `J(z,u)`, replace `H(z)` by
`J(z,u)` and `M` by the intensity-times-mark measure.  Pair independence
requires

```text
J_i J_j=0       intensity-times-mark almost everywhere (6.4)
```

for every pair.  Hence every individual atom is axis-valued.  Independent
marks attached to one common atom count do not help: if two marks can be
simultaneously nonzero, the projected Levy measure is off the axes.

### 6.1 Exact noisy-parity compound-Poisson stress

Let `S=(S_i)` have the proper-product sign law

```text
Pr(S=s)=2^(-r)(1+rho product_i s_i),                  (6.5)
```

let `N_lambda` be Poisson of mean `lambda`, and take iid marks `S^(k)`.
For a common jump amplitude `a`, put

```text
Xi=a sum_(k=1)^N_lambda S^(k).                        (6.6)
```

This vector is compound-Poisson and ID.  Its exponent is

```text
Psi(t)=lambda[product_i cos(a t_i)
        +rho i^r product_i sin(a t_i)-1].             (6.7)
```

Although every pair of coordinates of one mark is independent and the
compound vector has zero cross covariance, its pair exponent satisfies

```text
Psi_(ij)(s,t)-Psi_i(s)-Psi_j(t)
 =lambda(cos(as)-1)(cos(at)-1),                       (6.8)

E_(ij)(s,t)=2lambda(1-cos(as))(1-cos(at)).            (6.9)
```

It is not pairwise independent.  The shared Poisson count is visible in
the full characteristic function.

The top exponent is

```text
Lambda_I(t)=lambda[product_i(cos(a t_i)-1)
                  +rho i^r product_i sin(a t_i)],    (6.10)
```

and in all cases

```text
|Lambda_I(t)|<=2^r lambda.                            (6.11)
```

If `lambda->0`, every bounded interaction dies even when the unbounded
cumulant `lambda a^r rho` is kept constant by sending `a->infinity`.
If small jumps are used instead, retaining `lambda a^r` while making pair
effects small spends the marginal budget `lambda a^2`; Proposition 5.2
is the invariant form of this variance/intensity obstruction.

Independent Poisson gates for the coordinates put the Levy measure on the
axes and make all coordinates independent.  A nonzero top secret requires
a synchronized event, and that event is exactly the forbidden off-axis
jump.

---

## 7. Cox processes: a sharp non-ID near miss

Suppose, conditional on a nonnegative rate vector `L`, that the counts
`N_i` are independent Poisson with rates `L_i`.  Pairwise independence of
the `L_i` implies pairwise independence of the counts.  A proper-product
but nonproduct rate vector therefore gives a proper-product nonproduct
count vector.  By Theorem 4.1, that count vector is **not** ID.

The failure is already explicit for a common scalar directing variable.
If the conditional rates are `a_i L`, the joint Laplace/pgf is

```text
E exp(-L sum_i u_i)=L_L(sum_i u_i).                   (7.1)
```

Pair independence would require

```text
L_L(u+v)=L_L(u)L_L(v)       for all u,v>=0,           (7.2)
```

so continuity forces `L_L(u)=e^(-cu)` and `L=c` almost surely.  A common
random Cox gate cannot be hidden by zero covariance.

For a concrete bounded top read, take signs `S` with (6.5), rates

```text
L_i=A+B S_i,                  A>|B|>0,                (7.3)
```

and conditionally independent Poisson counts.  They are pairwise
independent.  With the unit-modulus parity read `Y_i=(-1)^(N_i)`,

```text
E product_i Y_i-product_i E Y_i
 =rho (-1)^r e^(-2rA) sinh(2B)^r !=0.                (7.4)
```

Thus Cox mixing can retain a bounded proper-product top secret, but the
resulting vector law lies outside `ID_r` exactly as the theorem predicts.

There is even a fixed p.m.p. twofold-mixing near miss.  Over
`T` take independent iid noise tracks and let role `i` at time zero sample
a Poisson count with a rate chosen so that

```text
exp(-2L_i(x))=a_i+b_i f_i(x),                         (7.5)
```

where the constants keep the right side in a compact subinterval of
`(0,1)`.  Thus `L_i=-(1/2)log(a_i+b_i f_i)` is bounded and nonnegative.
The product action of `T` with the Bernoulli noise shift is mixing.  After
centering the parity read by `a_i`, its conditional mean is exactly
`b_i f_i`; conditional
independence gives the original bad top correlation exactly up to that
fixed multiple.  All observables are fixed and bounded, and proper rows
factor by lower-order mixing.  This does not descend the order: the base
`T` is a factor, the extension need not mix at order `r`, and its bad count
row laws cannot be ID along the whole row, or even stably asymptotically
ID, by Theorem 4.2.

---

## 8. R-065 rare tags: exact ID laws, unbounded cumulant, bounded loss

In the disjoint-tag Poisson construction, tag `m` has intensity `p_m` and
each of the `r` active first-chaos kernels has amplitude
`p_m^(-1/r)`.  The fixed Poisson suspension is a probability-preserving
mixing system, the fixed first-chaos observables are in `L2`, and every
finite-row vector law is ID.  The active cumulant is

```text
p_m product_(i<r)p_m^(-1/r) kappa_m=kappa_m.         (8.1)
```

The marginal laws are fixed, hence tight.  Pair laws tend to product by
twofold mixing.  Theorems 2.1 and 4.1 therefore prove that the ID row laws
converge weakly to the full product.

This is not a contradiction to (8.1).  For fixed frequencies, the top
log-character interaction is exactly

```text
Lambda_(I,m)(t)
 =integral_(active tag m)
    product_i[e^(i t_i p_m^(-1/r) f_i)-1]dnu,         (8.2)
```

with shape isolation making this the only full intersection, and therefore

```text
|Lambda_(I,m)(t)|<=2^r p_m ->0.                      (8.3)
```

Large amplitudes cannot increase a unit-modulus difference beyond two.
The product in (8.1) is not uniformly integrable: each kernel is only at
the weak-`L^r` endpoint, with constant `r`fold mass on a region whose
probability tends to zero.  Any uniform `L^r` or super-`L^r` Orlicz bound
would permit multilinear truncation and make the cumulant converge to the
product-limit cumulant zero.

The fixed bounded observables

```text
exp(i t_i Z_i)                                        (8.4)
```

are legitimate Poisson characters/stochastic exponentials.  Their
separated top defect vanishes by (8.3), and also because this dissipative
Poisson suspension is mixing of every finite order for bounded cylinder
functions and hence, by approximation, for all bounded observables.  R-065
is an exact unbounded cumulant dilation, not a bounded ID dilation.

---

## 9. Gaussian, stable, stochastic-exponential, and Levy-base audit

### 9.1 Gaussian and Wiener chaos

A Gaussian vector is ID, but pairwise independence is already equivalent
to a diagonal covariance matrix and hence full independence.  Gaussian
stochastic exponentials satisfy

```text
E exp(W(h)-||h||^2/2) exp(W(g)-||g||^2/2)
 =exp(<h,g>),                                         (9.1)
```

so all their joint moments are functions of pair Hilbert products.  If
the underlying orthogonal action is mixing, separated pair products
vanish and every fixed bounded read factors.  The Gaussian action is in
fact mixing of all finite orders.

Finite Wiener chaoses are hypercontractive, so their products have the
uniform integrability missing from R-065; Wick pairings kill the top term.
Arbitrary bounded functions of an infinite chaos remain covered by the
all-order mixing of the Gaussian action.  A bounded transform cannot have
a nondegenerate additive ID law by Theorem 3.1.

### 9.2 Stable vectors

For an `alpha`-stable vector, the Levy measure has a polar spectral
measure on the sphere.  Pair independence forces every two-coordinate
projection of that measure onto its axes; hence the full spectral measure
is supported on the coordinate axes and the vector is product.  For
`alpha=2` this is the diagonal Gaussian statement.  Stable variables have
no bounded support and often no moments, but their unit characters are
bounded continuous reads and are covered by Theorem 4.2.  Truncating a
stable variable destroys additive ID in general and can never produce a
nondegenerate bounded ID marginal.

### 9.3 Stochastic exponentials

Signed Poisson coherent variables and Doléans exponentials can turn jump
products into ordinary moments, but they are unbounded.  A fixed bounded
continuous compression such as a unit character, `z/(1+|z|)`, or a clipped
positive exponential factors under the product weak limit.  For Poisson
unit characters the exact Mobius exponent is (5.2) and a common region of
intensity `p` contributes at most `2^r p`.

Finite-intensity Poissonization over a probability base has an invariant
total atom count and is not mixing.  Conditioning on that count may give a
mixing symmetric power, but conditioning destroys the ID convolution
law.  The zero-type infinite-measure stationarization used in R-065 is
genuinely p.m.p. and mixing; it obeys the bounded attenuation above.

### 9.4 Independently scattered Levy bases

Let `L` be an independently scattered Levy basis and integrate deterministic
kernels `h_i`.  Its vector Levy measure is the control-space integral of
the seed jump measures under

```text
(z,u)|->u(h_0(z),...,h_(r-1)(z)).                    (9.2)
```

Pair independence forces this image to be axis-valued for every pair.
Thus, on the nonzero jump sector, at most one kernel may be active at each
control point.  The Gaussian seed additionally requires zero overlap
covariance.  Disjoint active supports give full independence and no top
secret; common support gives off-axis Levy mass and full-characteristic
pair dependence.  Signed kernels can cancel covariance but not the
positive Levy support.

A mixing zero-type action on the control space produces a mixing p.m.p.
Levy/Poisson noise action for bounded cylinders.  As supports separate,
the common Levy intensity tends to zero, so bounded reads attenuate.
Keeping common intensity positive retains pair dependence or a nonmixing
invariant carrier.

---

## 10. The exact one-`T` independent-increment property that is missing

For an interval cocycle one always has the algebraic identity

```text
B_(a+b)(x)=B_a(x)+B_b(T^a x),                         (10.1)
```

and deterministic orbit graph kernels obey

```text
K_(a+b)=K_a K_b.                                      (10.2)
```

Neither says that the two increments in (10.1) are independent.
Equation (10.2) composes through one shared hidden orbit point; additive
convolution uses a fresh independent point.

To invoke the ID closure legally, an ordered bad row would have to supply
row-dependent interval blocks `I_(m,k)`, increment vectors
`xi_(m,k)`, and `N_m->infinity` such that:

```text
max_(k<=N_m) Pr(|xi_(m,k)|>epsilon)->0               (10.3)
                                                        for every epsilon;

d_TV(Law((xi_(m,k))_(k<=N_m)),
     tensor_(k<=N_m)Law(xi_(m,k)))->0;                (10.4)

sup_m sum_k E(1 min |xi_(m,k)|^2)<infinity;           (10.5)

the endpoint bounded characteristic interaction differs from that of
sum_k xi_(m,k) by o(1), while its top defect stays >=epsilon_0. (10.6)
```

Uniform characteristic-function factorization on compact frequency sets
may replace total variation in (10.4).  Conditions (10.3)--(10.5) are the
classical infinitesimal-array ledger; they produce a tight ID cluster.
Lower-order mixing would make its pair projections product, and Sections
4--5 would contradict (10.6).

The missing condition is (10.4), together with the fixed-observable
endpoint encoding in (10.6).  Ordinary twofold mixing controls

```text
mu(A intersect T^(-n)B)-mu(A)mu(B)                   (10.7)
```

for two fixed sets.  It gives no total-variation control uniformly over
sigma-algebras generated by moving blocks whose lengths and number grow
with `m`.  A row-adapted absolute-regularity/very-weak-Bernoulli estimate
would give (10.4), but it is substantially stronger than mixing and
already carries multiple-mixing force.

Superlacunary or signed gaps do not help.  After ordering and common
translation, graph composition still reuses one source point.  Splitting
a long gap into many subintervals creates many dependent observations of
that point, not independently scattered Levy increments.

---

## 11. Outcome and provenance ledger

### Exact theorems

1. `ID_r` is weakly closed.
2. A bounded-support Euclidean ID law is Dirac; fixed nonconstant bounded
   observables stay a positive weak distance from the ID class.
3. Pairwise-independent Euclidean ID vectors are product because the Levy
   measure is axis-supported and the Gaussian covariance is diagonal.
4. Tight (or stably asymptotically) ID vectors with product pair limits
   converge to product, so every bounded continuous top read vanishes.
5. The exact exponent formulas (5.2)--(5.4), finite-grid bound (5.7), and
   attenuation bound (5.11) quantify how a
   uniform Levy energy budget attenuates small and rare common jumps.

### Construction audit

```text
common marked Poisson gate: ID, but full pair dependence;
independent Poisson gates:  ID and product, no top defect;
Cox proper-product rates:   bounded top defect, but not ID;
Gaussian/stable ID vector:  pairwise product forces product;
R-065 rare Poisson tags:    ID and mixing, but only an unbounded
                            non-UI cumulant survives;
bounded stochastic read:   continuous at the product weak limit and dies;
Levy basis common carrier:  off-axis jump support and pair dependence. (11.1)
```

The marked-Poisson audit uses full characteristic functions, not merely
covariance.  The shared count itself produces (6.8), even when the marks
are pairwise independent.

### Precise frontier

No natural functor tested here yields the requested bounded ID dilation.
A legal contradiction would follow from the one-`T` interval/block
factorization (10.3)--(10.6), especially the moving-block independence
(10.4).  The present off-diagonal graph origin supplies deterministic
Markov composition (10.2), not additive independent increments.  Proving
(10.4) from ordinary mixing would be the new order-descent theorem, not a
routine Levy or Poisson dilation step.

**R-400 verdict:** the bounded infinitely-divisible route is closed under
the stated stable hypotheses.  Persistent unbounded cumulants without
uniform integrability are explicitly excluded, and no order descent is
claimed.
