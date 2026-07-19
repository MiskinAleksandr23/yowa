# R-471: Rare-marker and infinite-divisibility order descent

**Status:** completed mechanism audit.  The strongest new statement is an
exact common-versus-independent scalar-gate dichotomy.  Independent gates
preserve every proper-product marginal, but their retained top cumulant is
at most of order `N^(1-r/2)` under a bounded marginal variance ledger.
A common gate can avoid that attenuation only through a random magnitude;
the same random magnitude produces an explicit positive covariance between
squares in every pair of roles.  For Bernoulli gates this becomes the sharp
trichotomy `Nq -> infinity`, `Nq -> theta`, and `Nq -> 0`: respectively the
top defect dies in a product Gaussian limit, a common compound-Poisson
defect survives together with pair dependence, or every bounded read
converges to the trivial product while moments escape through rare spikes.

The characteristic-function calculation is exact and does not use a
moment approximation.  Compensated signs do not evade the square test;
stable and signed-Poisson variants do not evade positivity of the Levy
measure.  Finally, a fixed Bernoulli extension has a fixed gate law and
separated shifts make its gates independent, while a row-dependent rare
gate is a moving observable.  A fixed bounded disjoint-tag compilation
loses the signal in proportion to the tag mass.

No order descent is claimed.  The audit rules out this proposed route under
the precise fixed-system, fixed-observable, tightness, and bounded-read
hypotheses stated below.

---

## 1. Least-order input and notation

Fix `r>=3` and write `I={0,...,r-1}`.  The input to the proposed descent is
a probability law `lambda` of a bounded real vector

```text
X=(X_0,...,X_(r-1))                                  (1.1)
```

such that

```text
E X_i=0,                    0<sigma_i^2=E X_i^2<infinity,
lambda_A=tensor_(i in A)lambda_i  for every proper A subset I,
kappa=E product_(i in I)X_i !=0.                    (1.2)
```

This is exactly the finite-dimensional witness obtained from a least
failed mixing order: take a proper-product off-diagonal cluster and bounded
centered witness functions.  Every nonempty proper mixed moment in (1.2)
is zero.

Let

```text
phi(t)=E exp(i sum_i t_i X_i),
phi_i(u)=E exp(iuX_i),
D(t)=phi(t)-product_i phi_i(t_i).                    (1.3)
```

For a proper subset `A`,

```text
phi_A(t_A)=product_(i in A)phi_i(t_i).               (1.4)
```

Moreover

```text
partial_0 ... partial_(r-1) D(0)=i^r kappa,          (1.5)
```

so `D` is not identically zero.  All constructions below start from iid
copies `X^(1),X^(2),...` of (1.1).

The word *top defect* will mean either the mixed cumulant in (1.2), when a
uniform-integrability ledger licenses moments, or the bounded centered
character defect

```text
E product_i [exp(i t_i Z_i)-E exp(i t_i Z_i)]        (1.6)
```

for a vector `Z` whose proper coordinate subfamilies are independent.
For such a vector, (1.6) equals

```text
phi_Z(t)-product_i phi_(Z_i)(t_i).                   (1.7)
```

This distinction is essential: rare spikes can retain an unbounded
cumulant while every bounded characteristic read tends to zero.

---

## 2. Independent coordinate gates: exact preservation and attenuation

For every row size `N`, let

```text
(G_(0,k),...,G_(r-1,k)),       1<=k<=N,              (2.1)
```

be iid in `k`, independent across `i`, and independent of all `X^(k)`.
Assume `E G_(i,1)^2<infinity` for every role.
Put

```text
S_(i,N)=a_(i,N) sum_(k=1)^N G_(i,k) X_i^(k).         (2.2)
```

No positivity is assumed for `G_(i,k)`.

### Theorem 2.1 (independent signed-gate attenuation)

Every proper coordinate subfamily of `S_N` is independent.  If

```text
m_(i,N)=E G_(i,1),       v_(i,N)=E G_(i,1)^2,
V_(i,N)=Var(S_(i,N))
       =N a_(i,N)^2 v_(i,N) sigma_i^2,              (2.3)
```

then

```text
cum(S_(0,N),...,S_(r-1,N))
 =kappa N product_i[a_(i,N)m_(i,N)]                 (2.4)
```

and hence

```text
|cum(S_(0,N),...,S_(r-1,N))|
 <=|kappa| N^(1-r/2)
      product_i[V_(i,N)^(1/2)/sigma_i].              (2.5)
```

In particular, bounded marginal variances force (2.4) to zero for every
`r>=3`.  If every gate is compensated, `m_(i,N)=0`, the top cumulant is
identically zero before taking a limit.

#### Proof

For a proper `A subset I`, the family `(X_i)_(i in A)` is independent, as
is `(G_i)_(i in A)`.  Therefore `(G_iX_i)_(i in A)` is independent.
Convolution over `k` preserves this product law, proving the first claim.

Cumulants add over independent summands.  Every proper mixed raw moment of
one summand is zero, while its full mixed moment is

```text
kappa product_i[a_(i,N)m_(i,N)].                     (2.6)
```

Thus (2.4) follows.  From Cauchy--Schwarz,

```text
|m_(i,N)|<=v_(i,N)^(1/2).                            (2.7)
```

Substituting

```text
|a_(i,N)|v_(i,N)^(1/2)
   =N^(-1/2)V_(i,N)^(1/2)/sigma_i                   (2.8)
```

in (2.4) proves (2.5).  QED.

The power `N^(1-r/2)` is attained by deterministic gates and equal CLT
weights.  Thus it cannot be improved within this variance-only model.

### 2.1 Exact Bernoulli characteristic function

Let `G_(i,k)=B_(i,k)` with independent Bernoulli parameters `q_(i,N)`.
Allow arbitrary real amplitudes `a_(i,N)`.  Define

```text
l_(i,N)(t_i)=1-q_(i,N)
             +q_(i,N)phi_i(a_(i,N)t_i),
P_N(t)=product_i l_(i,N)(t_i),
q_*(N)=product_i q_(i,N).                            (2.9)
```

Expanding according to the active coordinate set and using (1.4) gives
the exact one-summand formula

```text
psi_N(t)=P_N(t)+q_*(N)D(a_(0,N)t_0,...,a_(r-1,N)t_(r-1)). (2.10)
```

Consequently

```text
Phi_N(t)=E exp(i sum_i t_i S_(i,N))
        =[P_N(t)+q_*(N)D(a_N*t)]^N,                 (2.11)

product_i Phi_(i,N)(t_i)=P_N(t)^N.                 (2.12)
```

Every proper marginal of (2.11) is exactly the corresponding product,
not merely asymptotically so.  Wherever `P_N(t)!=0`, the bounded top
character defect is exactly

```text
P_N(t)^N{[1+q_*(N)D(a_N*t)/P_N(t)]^N-1}.            (2.13)
```

The mixed cumulant satisfies the signed identity in (2.4), and hence

```text
|kappa N product_i[a_(i,N)q_(i,N)]|
 =|kappa| N^(1-r/2)
   product_i[q_(i,N)^(1/2)V_(i,N)^(1/2)/sigma_i].   (2.14)
```

Thus even rare independent thinning cannot beat (2.5).  The intuitive
reason is visible in (2.10): a full secret survives one summand only when
all `r` independent gates fire, at probability `q_*(N)`.

---

## 3. A common scalar gate: the exact square detector

Now let `G_(N,1),...,G_(N,N)` be iid scalar gates, independent of the iid
vectors `X^(k)`, and put

```text
S_(i,N)=a_(i,N) sum_(k=1)^N G_(N,k)X_i^(k).          (3.1)
```

The gate may be signed or compensated.  Assume
`E|G_N|^max(r,4)<infinity`.

### Theorem 3.1 (common-magnitude dichotomy)

For every pair `i!=j`,

```text
Cov(S_(i,N)^2,S_(j,N)^2)
 =a_(i,N)^2 a_(j,N)^2 sigma_i^2 sigma_j^2
    N Var(G_N^2).                                    (3.2)
```

In particular, if the two coordinates in (3.1) are independent and both
amplitudes are nonzero, then

```text
Var(G_N^2)=0.                                        (3.3)
```

Thus exact pair independence forces the common gate to have deterministic
magnitude.  Under (3.3), if the marginal variances in (3.1) are bounded,

```text
|cum(S_(0,N),...,S_(r-1,N))|
 <=|kappa|N^(1-r/2)
      product_i[V_(i,N)^(1/2)/sigma_i],              (3.4)
```

so the top defect again attenuates.

#### Proof

Condition on the full gate vector `G=(G_(N,k))_(k<=N)`.  Because the pair
law `(X_i,X_j)` is product, the two arrays `(X_i^(k))_k` and
`(X_j^(k))_k` are independent.  The conditional means vanish and

```text
E[S_(i,N)^2 | G]
 =a_(i,N)^2 sigma_i^2 sum_(k=1)^N G_(N,k)^2.         (3.5)
```

Conditional independence and total covariance give

```text
Cov(S_i^2,S_j^2)
 =a_i^2a_j^2sigma_i^2sigma_j^2
    Var(sum_k G_(N,k)^2),                            (3.6)
```

which is (3.2).  If the coordinates are independent, their squares are
independent, proving (3.3).

As in Section 2, all proper mixed first-power moments vanish, so

```text
cum(S_(0,N),...,S_(r-1,N))
 =kappa N E(G_N^r) product_i a_(i,N).                (3.7)
```

If `G_N^2=c_N^2` almost surely, then

```text
|E G_N^r|<=c_N^r=(E G_N^2)^(r/2).                   (3.8)
```

Substitution of the marginal variances proves (3.4).  QED.

Deterministic magnitude is only a necessary condition for pair
independence.  A common random sign can still couple nonsymmetric
marginals.  This strengthens, rather than weakens, the no-go: every common
gate which genuinely amplifies through a rare random magnitude already
fails the necessary square test.

For later comparison, normalize by the marginal variances.  Formula (3.2)
becomes

```text
Cov(S_i^2,S_j^2)/(V_(i,N)V_(j,N))
 =Var(G_N^2)/[N(EG_N^2)^2].                          (3.9)
```

This is an exact positive pair-dependence ledger.  A covariance calculation
with the unsquared variables would miss it, since `Cov(S_i,S_j)=0`.

### 3.1 Common Bernoulli gates: exact characteristic functions

Take `G_(N,k)=B_(N,k)` with common Bernoulli parameter `q_N`.  For one
summand and for the sum,

```text
psi_N^com(t)=1-q_N+q_N phi(a_N*t),
Phi_N^com(t)=[1-q_N+q_N phi(a_N*t)]^N.               (3.10)
```

For a pair `i!=j`, properness of `lambda` gives

```text
psi_(ij,N)^com(s,t)
 =1-q_N+q_N phi_i(a_(i,N)s)phi_j(a_(j,N)t).          (3.11)
```

Writing `u=phi_i(a_i s)` and `v=phi_j(a_j t)`, the difference from the
product of the one-coordinate characteristic functions is exactly

```text
[1-q+quv]-[1-q+qu][1-q+qv]
 =q(1-q)(1-u)(1-v).                                 (3.12)
```

For nondegenerate marginals, suitable `s,t` make both last factors
nonzero.  Hence a genuine common Bernoulli gate is not pair independent.

Let

```text
L_N=Nq_N.                                            (3.13)
```

If the marginal variances

```text
V_(i,N)=L_N a_(i,N)^2 sigma_i^2                     (3.14)
```

remain bounded, the absolute top cumulant is exactly

```text
|kappa L_N product_i a_(i,N)|
 =|kappa| L_N^(1-r/2)
      product_i[V_(i,N)^(1/2)/sigma_i].              (3.15)
```

This yields the following sharp three regimes.

For the Bernoulli gate, the normalized square dependence (3.9) is

```text
R_N=(1-q_N)/(Nq_N).                                  (3.15a)
```

Combining (3.15) and (3.15a) gives the exact relation

```text
|cum_r(S_N)|
 =|kappa|[R_N/(1-q_N)]^((r-2)/2)
      product_i[V_(i,N)^(1/2)/sigma_i].              (3.15b)
```

In the rare range `q_N<=1/2`, vanishing normalized square dependence
therefore forces the cumulant to vanish at a fixed positive power.

1. If `L_N->infinity` and the nonzero marginal variances converge, then
   `a_(i,N)->0`.  The bounded triangular array satisfies Lindeberg's
   condition.  Its covariance matrix is diagonal, so (3.10) converges to
   a product Gaussian law and (3.15) tends to zero.

2. If `q_N->0`, `L_N->theta in (0,infinity)`, and `a_(i,N)->a_i`, then

   ```text
   Phi_N^com(t)->exp{theta[phi(a*t)-1]}.              (3.16)
   ```

   This is a common compound-Poisson law.  Its pair exponent minus the
   sum of its marginal exponents is

   ```text
   theta[phi_i(a_i s)-1][phi_j(a_j t)-1],            (3.17)
   ```

   which is generically nonzero.  The top cumulant can survive, but pair
   independence does not.

3. If `L_N->0`, then the probability that any common gate fires is at
   most `L_N`.  Regardless of the amplitudes, (3.10) converges weakly to
   the point mass at zero.  Every bounded continuous top read dies.  A
   normalized variance or higher moment may persist only by failure of
   uniform integrability.

Thus a common Bernoulli cloud has no fourth regime in which the pair laws
factor, a bounded top read survives, and the marginals stay tight.

### 3.2 Compensated Bernoulli gates

For `G_N=B_N-q_N`, the exact one-summand characteristic function is

```text
q_N phi((1-q_N)a_N*t)
 +(1-q_N)phi(-q_N a_N*t).                            (3.18)
```

Furthermore

```text
E G_N^2=q_N(1-q_N),
E G_N^r=q_N(1-q_N)^r+(1-q_N)(-q_N)^r.               (3.19)
```

Here the square ledger is also explicit:

```text
Var(G_N^2)=q_N(1-q_N)(1-2q_N)^2,
Var(G_N^2)/[N(EG_N^2)^2]
 =(1-2q_N)^2/[Nq_N(1-q_N)].                         (3.20)
```

At `q_N=1/2`, the magnitude is deterministic; odd top moments vanish and
even ones obey (3.4).  Away from that exceptional constant-magnitude
point, the common compensated gate has positive pair dependence.

The square detector (3.2) applies without change.  Suppose now that
`q_N->0` and the marginal variances stay bounded.  Both the variance and
the absolute `r`th-moment scales of the gate are asymptotic to `q_N`, so
the same effective activity `Nq_N` governs the three variance-normalized
regimes.  In particular, when `Nq_N->0`, the background part on the event
of no firing has variance at most a constant times `q_N`, whereas the
probability of at least one firing is at most `Nq_N`; hence the sum tends
weakly to zero.  Without the bounded-variance ledger this conclusion is
false: a growing amplitude can retain a Gaussian background while rarer
spikes carry diverging moments.  Compensation removes a first moment.  It
neither removes the random common magnitude nor the positive square
dependence.

---

## 4. The general infinitesimal-array closure

The preceding formulas are concrete versions of a general obstruction.

### Theorem 4.1 (ID closure plus Levy-axis rigidity)

Let

```text
S_m=sum_(k=1)^(N_m)Y_(m,k)                           (4.1)
```

be a tight infinitesimal triangular array of independent `R^r`-valued
summands, meaning after deterministic centerings that for every
`epsilon>0`

```text
max_(k<=N_m) Pr(||Y_(m,k)||>epsilon)->0.              (4.1a)
```

(The sum of the removed centerings is absorbed into one deterministic
drift.)  Every
weak cluster law of `S_m` is infinitely divisible.  If, in addition, all
pair marginals converge to the products of their limiting marginals, then

```text
Law(S_m)=>tensor_i sigma_i.                           (4.2)
```

Consequently every bounded continuous coordinatewise top read factors.
If

```text
(product_i |S_(i,m)|)_m                              (4.3)
```

is uniformly integrable and the individual coordinates are uniformly
integrable, the full product moment converges to the product of the
limiting first moments.  In the proper-product centered arrays of Section
2 this is exactly convergence of the mixed cumulant to zero.  For a
general array, convergence of the full cumulant follows if all monomials
occurring in the moment--cumulant formula are uniformly integrable; a
uniform `L^(r+epsilon)` bound is more than sufficient.

#### Proof

The classical infinitesimal-array theorem makes every cluster of (4.1)
infinitely divisible.  Marginal tightness makes the vector array tight.
Pair convergence makes every cluster pairwise independent.

For completeness, if an infinitely divisible law has triplet
`(b,Q,nu)`, pair independence of coordinates `i,j` gives

```text
Q_(ij)=0,
nu({x:x_i!=0 and x_j!=0})=0.                         (4.4)
```

Uniqueness of the projected two-dimensional Levy triplet proves (4.4).
Taking the finite union over pairs, `nu` is supported on the coordinate
axes and `Q` is diagonal.  The characteristic exponent is therefore a sum
of one-coordinate exponents, so the full law is product.  Every cluster is
the same product, proving (4.2).  Bounded continuous reads follow from
weak convergence.  Truncation followed by (4.3) proves the full-product
moment claim.  Under proper-product centered marginals the mixed cumulant
equals that moment; the final general clause follows term by term from the
moment--cumulant formula.
QED.

This theorem explains why a retained unbounded cumulant is not by itself
an ID contradiction.  Without (4.3), a rare spike can carry the entire
moment while its probability tends to zero and the vector laws converge
to product.

### 4.1 Exact compound-Poisson exponent

Poissonizing iid marks `X` with common rate `theta` and amplitudes `a_i`
gives exponent

```text
Psi(t)=theta[phi(a*t)-1].                             (4.5)
```

For a pair,

```text
Psi_(ij)(s,t)-Psi_i(s)-Psi_j(t)
 =theta[phi_i(a_i s)-1][phi_j(a_j t)-1].             (4.6)
```

The full Mobius interaction of the exponent is

```text
Delta_I Psi(t)
 =theta{product_i[phi_i(a_i t_i)-1]+D(a*t)}.         (4.7)
```

The first term in (4.7) is present even when the mark coordinates are
fully independent: the common Poisson count itself couples them.  The
second term is the original top secret.  Formula (4.6) shows that both are
paid for by pair dependence.

If separate Poisson counts are used for the coordinates, the Levy measure
is supported on the coordinate axes and the result is fully product.  A
master Poisson cloud followed by independent coordinate thinning has jump
types `A subset I`.  Pair independence forces the intensity of every type
containing a given pair to be zero.  Positivity then forces

```text
theta_A=0 whenever |A|>=2,                            (4.8)
```

in particular `theta_I=0`.  Algebraic inclusion--exclusion with signed
intensities could cancel (4.6), but signed intensities are not Levy
measures and do not define probability laws.

---

## 5. Cartesian copies and the noninfinitesimal-head dichotomy

Cartesian powers preserve literal one-transformation provenance.  They do
not, however, manufacture infinite divisibility.

Let `lambda^(tensor K)` be the cluster law of `K` iid copies of the bad
joining.  For deterministic coefficients, define

```text
F_i=sum_(k=1)^K a_(i,k)X_i^(k).                      (5.1)
```

Independence between copies and properness within each copy give the exact
identity

```text
E product_i F_i=kappa sum_(k=1)^K product_i a_(i,k). (5.2)
```

Indeed, a term indexed by `(k_0,...,k_(r-1))` vanishes unless all copy
indices agree: every block of equal indices is then a proper centered
subfamily of `X`.

### Proposition 5.1 (infinitesimal coefficient attenuation)

For triangular coefficient arrays, put

```text
A_(i,N)^2=sum_k a_(i,k,N)^2,
delta_(i,N)=max_k |a_(i,k,N)|.                       (5.3)
```

Then

```text
|sum_k product_i a_(i,k,N)|
 <=product_i[delta_(i,N)^(1-2/r) A_(i,N)^(2/r)].     (5.4)
```

Thus bounded marginal variances and `delta_(i,N)->0` for every role force
the top defect (5.2) to zero.

#### Proof

Holder with exponent `r`, followed by interpolation between `ell^2` and
`ell^infinity`, gives

```text
sum_k product_i|a_(i,k)|
 <=product_i ||a_i||_r
 <=product_i[||a_i||_infinity^(1-2/r)||a_i||_2^(2/r)]. (5.5)
```

This is (5.4).  QED.

For `K=N` equal CLT weights `a_(i,k)=N^(-1/2)`, (5.2) is exactly

```text
kappa N^(1-r/2).                                     (5.6)
```

If a coefficient head stays noninfinitesimal, the Cartesian observable can
retain the original defect.  It then literally contains a nonnegligible
copy of the original bad factor; it is not an ID descent.

### 5.1 One fixed infinite product

Let `S=T^(mathbb N)` be the countable Cartesian product transformation.  It is
mixing whenever `T` is mixing: verify cylinders and extend by measure
approximation.  Along the selected bad row its joining cluster is
`lambda^(tensor mathbb N)` on cylinder functions.

For fixed absolutely summable coefficient sequences satisfying

```text
sum_k |a_(i,k)| ||X_i||_infinity<infinity,           (5.7)
```

the functions

```text
F_i=sum_(k>=1)a_(i,k)X_i^(k)                         (5.8)
```

are fixed and bounded.  Absolute expansion gives

```text
lim_m E product_i F_i o S^(p_i(m))
 =kappa sum_(k>=1)product_i a_(i,k).                 (5.9)
```

Thus a fixed Cartesian extension can retain the failure, exactly as it
must because `T` is a factor.  It does not lower the failed order.

There is no hidden ID gain.  A nonconstant bounded Euclidean infinitely
divisible law cannot have bounded support.  One elementary proof writes a
real marginal of support diameter `D` as a `q`fold convolution power.  The
root then has support diameter at most `D/q`, so its variance is at most
`D^2/(4q^2)`.  Variance additivity makes the variance of the original
marginal at most `D^2/(4q)`; letting `q->infinity` makes that marginal
constant.  Applying this to every coordinate proves the vector statement.
Hence any nonproduct bounded law in (5.9) is necessarily non-ID.

More generally, for fixed `ell^2` coefficients the tail is infinitesimal
and (5.4) makes its top contribution tend to zero.  Any nonzero total
defect is stored in a finite coefficient head.  This is the precise
noninfinitesimal-head alternative.

Using `N` equal weights and then sending `N->infinity` changes the
observable from one row of the argument to the next.  Unless all these
weights are compiled into one fixed observable with a complete boundedness
and stationarity ledger, it is not a legal application of twofold mixing.

---

## 6. Fixed Bernoulli and Poisson extensions

### 6.1 A fixed Bernoulli factor supplies independent, not common, gates

Let `W` be a Bernoulli shift and consider the fixed mixing extension

```text
S=T times W.                                          (6.1)
```

Take fixed bounded local gate functions `g_i` and fixed observables

```text
F_i(x,omega)=f_i(x)g_i(omega).                       (6.2)
```

For pairwise-separated times `p_i(m)`, the shifted finite coordinate
windows supporting `g_i o W^(p_i(m))` are eventually disjoint.  Hence

```text
E product_i F_i o S^(p_i(m))
 =E product_i f_i o T^(p_i(m))
   product_i E g_i                                  (6.3)
```

for all sufficiently large `m`.  Approximation gives the same limiting
formula for arbitrary fixed bounded Bernoulli observables.

Thus a fixed Bernoulli gate has a fixed mean.  If that mean is nonzero, it
merely multiplies and preserves the original defect; if it is zero, it
kills the first-power top defect.  It creates no order descent and no ID
law.

To make all roles read one literal gate, one would have to use

```text
F_(i,m)(x,omega)
 =f_i(x)g(W^(-p_i(m))omega),                         (6.4)
```

so that shifting by `p_i(m)` cancels the role time.  The observables in
(6.4) depend on `m` and are forbidden.  Alternatively one may use a
`W`-invariant gate, but mixing makes every invariant bounded gate constant.

Likewise a parameter `q_m` in a Bernoulli law changes the extension with
the row unless it is encoded inside one fixed system.  A disjoint-tag
encoding uses measurable tag sets `E_m` with masses `p_m` satisfying
`p_m->0`.  If a bounded full interaction of size at most `M` is supported
on `E_m`, its absolute contribution is at most

```text
M p_m ->0.                                           (6.5)
```

Compensating (6.5) requires amplitudes of order at least `p_m^(-1/r)` in
an `r`fold product, which leaves the bounded-observable class and exactly
creates the non-uniform-integrability loophole.

### 6.2 Fixed Poisson extensions

A finite-intensity Poisson suspension over a probability base has invariant
total particle number and is not mixing unless it is trivial.  A mixing
Poisson suspension uses a zero-type infinite-measure base.  In the standard
disjoint-tag compilation of a prescribed bad row, the active tag for row
`m` has intensity `p_m->0`.

For compensated Poisson integrals with kernels `h_i`, whenever the
displayed finite difference is integrable (in particular in the finite
active-tag construction), the exact top Mobius difference of the
characteristic exponent is

```text
Lambda_I(t)
 =integral product_i[exp(i t_i h_i(z))-1] M(dz).     (6.6)
```

On a common active tag of intensity `p_m`,

```text
|Lambda_I(t)|<=2^r p_m ->0.                          (6.7)
```

Unbounded first-chaos kernels of size `p_m^(-1/r)` can retain the raw
`r`th cumulant, but (6.7) shows that every bounded characteristic read
still dies.  The retained cumulant is not uniformly integrable.

This is the fixed-system version of the `L_N->0` regime in Section 3.1.
The Poisson construction is legal and mixing; precisely because it is
legal, the rare tag cannot be amplified by a moving bounded read.

---

## 7. Signed, compensated, and stable gates

### 7.1 Signed Poisson marks cannot cancel positive support

Let a compound-Poisson or general Levy construction have jump map

```text
(z,u) |-> J(z,u) in R^r.                             (7.1)
```

Its Levy measure is the **positive** pushforward of the
intensity-times-mark measure.  Pair independence requires

```text
J_i(z,u)J_j(z,u)=0
   for intensity-times-mark almost every (z,u),      (7.2)
```

for every `i!=j`.  This is the axis-support conclusion (4.4).  Random
signs can cancel covariance, and compensation can change the drift, but
neither changes the positive measure in (7.2).

An exact nonnegative detector is

```text
E_(ij)(s,t)
 =2 integral (1-cos(sJ_i))(1-cos(tJ_j)) nu(dJ)>=0.  (7.3)
```

Vanishing for all rational `s,t` is equivalent to (7.2).  Independent
axis jumps satisfy it and have no top interaction.  Any common jump which
sees two roles violates it.  There is no compensated signed cancellation
of (7.3).

### 7.2 Stable gates

For `0<alpha<2`, an `alpha`-stable vector has a positive polar spectral
measure, equivalently a Levy measure of the form

```text
nu(dr,dtheta)=c(theta)r^(-1-alpha)dr Gamma(dtheta).  (7.4)
```

Pair independence forces `Gamma` to be supported on the coordinate axes,
by (4.4).  Hence the vector is fully product.  A common stable radial gate
applied to a mark with two simultaneously nonzero coordinates puts
positive spectral mass off the axes and creates pair dependence.  A
symmetric sign changes `theta` to `-theta`; both directions remain
off-axis and positive.

At `alpha=2` the law is Gaussian.  Pair independence makes its covariance
diagonal and therefore makes the full Gaussian vector product.  Gaussian
normalization is precisely the `L_N->infinity` regime and has no retained
`r`ary cumulant for `r>=3`.

Thus neither stable scaling nor signed compensation yields a pair-product
ID vector with a retained top defect.

### 7.3 Compact-group divisibility is not the Levy-axis argument

Additive Euclidean infinite divisibility must not be replaced by
multiplicative divisibility on a compact group.  On `{+1,-1}^r`, for
`0<rho<=1` the proper-product laws

```text
lambda_rho(x)=2^(-r)[1+rho product_i x_i],           (7.5)
```

satisfy, under coordinatewise multiplication,

```text
lambda_rho * lambda_eta=lambda_(rho eta).            (7.6)
```

Therefore `lambda_rho` has convolution roots of every order in the compact
group while remaining pairwise independent and nonproduct.  This is not a
counterexample to Theorem 4.1: the Euclidean Levy measure and its axis
support have been replaced by a different convolution geometry.  In fact
(7.5) shows that compact-group divisibility supplies no order descent at
all; it is already compatible with the original top secret.

---

## 8. Concrete parity stress test

Let `X_i` be Rademacher signs with

```text
Pr(X=x)=2^(-r)[1+product_i x_i].                     (8.1)
```

Then every proper coordinate family is iid Rademacher and `kappa=1`.
Its characteristic function is

```text
phi(t)=product_i cos(t_i)+i^r product_i sin(t_i),
D(t)=i^r product_i sin(t_i).                         (8.2)
```

The following finite calculations instantiate every branch of the gate
dichotomy.

1. With common Bernoulli gates `q_N=1/N` and amplitudes `a_i=1`, the top
   cumulant is exactly one.  The limit is the common compound-Poisson law
   with exponent `phi(t)-1`; its normalized pair square covariance tends
   to one, so the pair law is visibly nonproduct.

2. With deterministic common gates and `a_i=N^(-1/2)`, the top cumulant is
   `N^(1-r/2)` and the limit is a product standard Gaussian vector.

3. With independent Bernoulli gates of a common parameter `q_N` and
   variance-normalizing amplitudes `a_i=(Nq_N)^(-1/2)`, the top cumulant is

   ```text
   N^(1-r/2)q_N^(r/2),                               (8.3)
   ```

   while every proper coordinate family is independent at every `N`.
   It always tends to zero.

4. With the compensated common gate `B-1/2`, the magnitude is the constant
   `1/2`; odd top cumulants vanish identically and even ones attenuate as
   `N^(1-r/2)` after variance normalization.

These identities can be checked directly by summing over the `2^r`
signs.  They show that the square detector is not an artifact of
nonsymmetric continuous witnesses.

---

## 9. Provenance and legality audit

The following operations are legal within one fixed mixing extension:

1. a fixed Cartesian product `T^K` or `T^(mathbb N)`;
2. a fixed Bernoulli product `T times W` with fixed observables;
3. a fixed mixing zero-type Poisson suspension with fixed bounded reads;
4. subsequential weak limits of the resulting fixed-observable row laws.

The following apparently useful operations are not licensed:

1. choosing `N=N_m` copies and the normalized sum observable after seeing
   row `m`;
2. choosing a Bernoulli parameter `q_m` by changing the extension with
   `m`;
3. shifting a gate backward by each role time as in (6.4);
4. clipping an unbounded Poisson first-chaos witness at a level depending
   on `m`;
5. passing a persistent unbounded cumulant through weak convergence
   without the uniform-integrability hypothesis (4.3).

A fixed disjoint-tag compiler can encode a countable list of rows, but
bounded reads obey (6.5)--(6.7).  A fixed infinite Cartesian observable can
retain the original failure, but Section 5 shows that the defect sits in a
noninfinitesimal head and its bounded law is not ID.

Negative and unordered original times cause no special issue.  Translate
one time to zero, pass to one of the finitely many order types, and use the
same fixed extension.  None of the calculations replaces pairwise
separation by the weaker requirement that every individual time tend to
`+infinity`.

---

## 10. Exact outcome

The rare-marker/ID portfolio has the following exhaustive ledger within
the models proved above.

```text
independent coordinate gates:
    proper-product at every N; top cumulant <= C N^(1-r/2);

common deterministic-magnitude gate:
    no rare amplification; top cumulant <= C N^(1-r/2);

common random-magnitude gate:
    positive pair dependence detected by Cov(S_i^2,S_j^2);

common Bernoulli activity Nq -> infinity:
    product Gaussian cluster; bounded and cumulant defects die;

common Bernoulli activity Nq -> theta in (0,infinity):
    retained compound-Poisson top term, but nonproduct pair laws;

common Bernoulli activity Nq -> 0:
    product point-mass weak limit; only non-UI moments can survive;

fixed bounded disjoint Poisson tag:
    characteristic interaction at most 2^r p_m ->0;

signed or stable common jumps:
    positive off-axis Levy support, hence pair dependence;

axis-supported Levy noise:
    full product, hence no top defect;

fixed Cartesian extension:
    may inherit the defect in a noninfinitesimal head, but is not an ID
    order descent.                                             (9.1)
```

The strongest surviving theorem is the exact gate dichotomy (2.5),
(3.2), and (3.4), supplemented by the full characteristic formulas
(2.10)--(2.13) and (3.10)--(3.17).  An ID contradiction would require a
new one-`T` construction producing a **tight infinitesimal array with
fixed bounded reads**, asymptotically product pairs, and a persistent
bounded top characteristic defect.  Theorem 4.1 would then rule that
array out immediately.  None of Bernoulli thinning, Poissonization,
Cartesian replication, compensation, or stable scaling supplies such an
array.

**R-471 verdict:** completed/registered.  The rare-marker and
infinite-divisibility order-descent family is blocked at the construction
of a legal fixed-observable infinitesimal array; all elementary common,
independent, signed, compensated, Poisson, stable, and Cartesian variants
obey the exact dichotomy above.
