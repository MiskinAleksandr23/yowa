# R-414: Poisson/Fock rare-intensity de-Poissonization on off-diagonal rows

## 0. Scope and theorem-strength verdict

Let `T` be an invertible probability-preserving `Z`-automorphism, let
`r>=3`, and let

```text
n(m)=(n_1(m),...,n_r(m)) in Z^r,
sep(n(m))=min_(i!=j)|n_i(m)-n_j(m)| -> infinity.       (0.1)
```

For fixed events `A_1,...,A_r`, put

```text
B_(i,m)=T^(-n_i(m))A_i,
p_I(m)=mu(intersection_(i in I) B_(i,m)),
p_empty(m)=1.                                          (0.2)
```

This note audits whether finite Poissonization, Poisson/Fock second
quantization, marking or thinning, and analytic de-Poissonization can turn
twofold mixing of `T` into unrestricted multiple mixing along (0.1).

There is a useful positive analytic result.  If a Poisson mixture has
uniformly bounded coefficients and converges pointwise for every intensity
in any set having a finite accumulation point, then every **fixed**
coefficient converges.  No rate and no separately assumed local uniformity
are needed: local uniformity follows from Montel's theorem and uniqueness.
Thus an all-intensity Poisson argument really could recover the one-particle
coefficient if a legal dynamical construction put `p_[r](m)` in that fixed
coefficient and had the correct product-sector limiting coefficient.

The dynamical audit shows exactly why the standard constructions do not do
so.

* On the finite-intensity Poissonization of the original probability
  space, total particle number is invariant.  Ordinary mixing is false,
  and relative multiple mixing over particle number is equivalent to
  multiple mixing of `T`; its one-particle sector is literally `T`.
* A dissipative rare-tag Poisson suspension is Bernoulli, at every
  intensity and without any mixing assumption on `T`.  Fixed bounded void
  indicators encode the desired top intersection exactly, but as
  `lambda w_m p_[r](m)`, where the tag masses satisfy `sum_m w_m<infinity`.
  Hence `w_m->0`.  Analytic de-Poissonization correctly recovers the
  vanishing coefficient `w_m p_[r](m)`, not the desired quotient.
* Independent thinning multiplies a top term by the product of the role
  retentions.  More general nonnegative marks cannot retain an `r`-fold
  common jump after their pairwise common-jump intensities vanish.  Signed
  pair-cumulant cancellation does not give pair independence of the
  compound-Poisson law.
* Complete monotonicity and all Boolean positivity inequalities add no
  hidden rigidity.  They are exactly the nonnegativity of the membership-
  pattern atoms of the original Boolean law.  Pure-top parity laws satisfy
  every one of them while their top coefficient ranges on a nontrivial
  interval.

A regenerative stationary construction below realizes arbitrary small
summable signed pure-top defects on prescribed one-dimensional arithmetic
rows.  Its shift is mixing of every order and every proper subfamily of
fewer than `r` single-site coordinates is exactly independent.  In
particular, those exact coordinate pair laws supply no universal rate with
which to control an escaping intensity `lambda_m=1/w_m`.

The resulting classification is an exact conditional reduction plus a
sharp no-go for finite-count, disjoint rare-tag, independent-thinning, and
complete-monotonicity implementations.  It is **not** a proof of Rokhlin's
multiple-mixing conjecture.  Producing, from twofold mixing alone, an
appropriate all-order-mixing fixed-observable extension whose fixed
intensity coefficient is the unweighted `p_[r](m)` and whose limiting
coefficient is `product_i mu(A_i)` would itself be theorem strength.

All statements and constructions allow signed original times.  Only the
pairwise separation in (0.1) matters.

---

## 1. Exact Boolean Poisson and Fock identities

No mixing hypothesis is used in this section.

Let `eta_lambda` be a Poisson random measure on `X` of intensity
`lambda mu`, `lambda>0`, and define the row counts

```text
N_(i,m)=eta_lambda(B_(i,m)).                            (1.1)
```

### Proposition 1.1 (full probability-generating function)

For arbitrary complex `z_1,...,z_r`,

```text
E product_(i=1)^r z_i^(N_(i,m))
 =exp{lambda sum_(empty!=I subset [r])
                 p_I(m) product_(i in I)(z_i-1)}.      (1.2)
```

Consequently, for distinct roles `i_1,...,i_q`,

```text
cum(N_(i_1,m),...,N_(i_q,m))
 =lambda p_{i_1,...,i_q}(m).                           (1.3)
```

#### Proof

The Poisson exponential formula gives

```text
E product_i z_i^(eta(B_(i,m)))
 =exp{lambda integral_X
       [product_i z_i^(1_(B_(i,m))(x))-1]dmu(x)}.       (1.4)
```

Since

```text
z_i^(1_B)=1+(z_i-1)1_B,                               (1.5)
```

expanding the product in (1.4) gives (1.2).  Mixed
derivatives of its logarithm at `z_i=1` give (1.3).  QED.

The same identity is the first-chaos Poisson/Fock diagonal contraction:
for compensated integrals `I_1(1_B)=eta(B)-lambda mu(B)`, every mixed
cumulant of order at least two is the right side of (1.3).

### Proposition 1.2 (bounded void and stochastic-exponential extraction)

Let

```text
V_(i,m)=1_{N_(i,m)=0},
M_I(lambda,m)=E product_(i in I)V_(i,m),
M_empty=1.                                             (1.6)
```

Then

```text
M_I(lambda,m)
 =exp{-lambda mu(union_(i in I)B_(i,m))}               (1.7)
```

and, with

```text
Delta_[r] a_I=sum_(I subset [r])(-1)^(r-|I|)a_I,       (1.8)
```

one has the exact top-log identity

```text
Delta_[r] log M_I(lambda,m)
 =(-1)^r lambda p_[r](m).                              (1.9)
```

More generally, for `-1<=t_i<=0`, define the bounded nonnegative
normalized Poisson exponential

```text
E_lambda(t_i 1_B)
 =exp{-lambda t_i mu(B)}(1+t_i)^(eta_lambda(B)).        (1.10)
```

At `t_i=-1` this is the normalized void indicator.  For every
`I subset [r]`,

```text
log E product_(i in I)E_lambda(t_i 1_(B_(i,m)))
 =lambda sum_(J subset I, |J|>=2)
             p_J(m) product_(j in J)t_j,               (1.11)
```

and therefore

```text
Delta_[r] log E product_(i in I)E_lambda(t_i 1_(B_(i,m)))
 =lambda p_[r](m) product_(i=1)^r t_i.                 (1.12)
```

#### Proof

Formula (1.7) is the Poisson void formula.  Inclusion-exclusion says

```text
mu(union_(i in I)B_(i,m))
 =sum_(empty!=J subset I)(-1)^(|J|+1)p_J(m).            (1.13)
```

The Boolean Mobius transform (1.8) kills every term indexed by a proper
`J` and retains the `J=[r]` term, giving (1.9).

For (1.11), apply the Poisson exponential formula to
`product_i(1+t_i 1_(B_(i,m)))` and cancel the singleton terms using the
normalizing exponential in (1.10).  A second Boolean Mobius transform
gives (1.12).  QED.

Thus bounded indicator observables already contain the deterministic top
coefficient exactly.  The issue is not a loss in the Poisson algebra; it
is whether the lifted transformation has the required mixing and whether
the displayed coefficient stays at a fixed analytic scale.

### 1.3 The full positivity ledger

For `J subset [r]`, let

```text
q_J(m)=mu({x:{i:x in B_(i,m)}=J}).                     (1.14)
```

Then

```text
q_J(m)=sum_(K superset J)(-1)^(|K|-|J|)p_K(m)>=0,
sum_J q_J(m)=1.                                        (1.15)
```

Conversely, every probability vector `(q_J)_(J subset [r])` defines a
Boolean row law and hence all the Poisson functions above.  In terms of
these atoms, (1.2) is equivalently

```text
E product_i z_i^(N_i)
 =exp{lambda[sum_(J subset [r])q_J product_(i in J)z_i-1]}.
                                                             (1.16)
```

Each void function `lambda |-> M_I(lambda)=exp(-lambda u_I)` is completely
monotone, where `u_I=sum_(J:J intersects I !=empty)q_J`.  All joint
void/occupancy pattern probabilities are nonnegative because they come
from independent Poisson counts of the pattern atoms `q_J`.  Conversely,
their first-order small-intensity coefficients recover the `q_J`.
Therefore the positivity and complete-monotonicity content of Boolean
Poissonization is exactly (1.15); it is not an additional constraint on a
Boolean row law.

---

## 2. Pointwise all-intensity convergence really does de-Poissonize

The following lemma isolates an often misstated analytic point.

### Theorem 2.1 (rate-free analytic de-Poissonization)

Let `a_(m,q)` be complex numbers with

```text
|a_(m,q)|<=1,       m,q>=0,                            (2.1)
```

and set

```text
F_m(lambda)=e^(-lambda)sum_(q=0)^infinity
                         a_(m,q)lambda^q/q!.           (2.2)
```

Suppose `F_m(lambda)` converges for every `lambda` in a subset
`E subset C` having a finite accumulation point.  Then there is an entire
function

```text
G(z)=sum_(q=0)^infinity a_q z^q/q!                    (2.3)
```

such that

```text
e^z F_m(z) -> G(z)                                    (2.4)
```

locally uniformly on `C`, and

```text
a_(m,q)->a_q                                           (2.5)
```

for every fixed `q`.  In particular, pointwise convergence for every
real `lambda>0` recovers the one-particle coefficient without any rate or
prior uniformity assumption.

If, more generally, `|a_(m,q)|<=C^q`, the same conclusion holds with the
obvious exponential-type bound.  Quantitatively, once

```text
sup_(|z|<=R)|e^zF_m(z)-G(z)|<=epsilon,                  (2.6)
```

Cauchy's estimate gives

```text
|a_(m,q)-a_q|<=q! epsilon/R^q.                         (2.7)
```

#### Proof

Put

```text
G_m(z)=e^zF_m(z)=sum_q a_(m,q)z^q/q!.                 (2.8)
```

The bound (2.1) gives `|G_m(z)|<=exp(|z|)`, so `(G_m)` is a normal family.
Every subsequence has a further subsequence converging locally uniformly
to an entire function.  Any two such limits agree on `E`, by the assumed
pointwise convergence, and hence agree everywhere by the identity
theorem.  Thus the whole sequence converges locally uniformly to one
entire `G`.  Convergence of derivatives at zero gives (2.5), and Cauchy's
formula gives (2.7).  QED.

Convergence at only one intensity is insufficient for general Poisson
mixtures.  At a prescribed `lambda_0>0`, start with all coefficients
`a_q=1/2` and perturb

```text
delta a_1=epsilon,
delta a_2=-2epsilon/lambda_0.                          (2.9)
```

For sufficiently small `epsilon`, both perturbed arrays remain in
`[0,1]`, their values at `lambda_0` agree, and their first coefficients
differ.  The same polynomial interpolation gives a counterexample for
every finite set of intensities.  Having a finite accumulation point is
the simple analytic uniqueness hypothesis used in Theorem 2.1; no claim
is needed here about more delicate discrete uniqueness sets for entire
functions of bounded exponential type.

### Corollary 2.2 (what a successful Poisson reduction would prove)

Suppose a proposed Poissonized correlation along (0.1) has the form (2.2),
with `a_(m,1)=p_[r](m)`, and suppose a dynamical argument from twofold
mixing proves at every intensity in an interval that `F_m` tends to the
Poisson series whose one-particle coefficient is
`product_i mu(A_i)`.  Then

```text
p_[r](m)->product_i mu(A_i).                           (2.10)
```

No mixing rate uniform in intensity is needed.  Consequently, the
analytic coefficient-extraction step is not a legitimate place to hide a
gap: the unresolved step is constructing the stated fixed-coefficient
dynamical family.

---

## 3. Finite Poissonization of a probability system is tautological

Let `Pi_lambda(X)` denote the finite Poisson configuration space over
`(X,lambda mu)`.  It has the invariant decomposition

```text
Pi_lambda(X)=disjoint_union_(q>=0) X^(symmetric q),
P(N=q)=e^(-lambda)lambda^q/q!,                         (3.1)
```

and the Poisson lift `T_*` restricts on the `q`th sector to the symmetric
factor `T^(symmetric q)` of `T^(product q)`.  Thus the total count `N` is a
nonconstant invariant for every `lambda>0`; `T_*` is not even ergodic.

There is a useful exact illustration.  For an event `A`, define the
bounded multiplicative lift

```text
Phi_A(eta)=product_(x in eta)1_A(x),                   (3.2)
```

with empty product one.  Then

```text
E product_(i=1)^r Phi_(A_i) o T_*^(n_i(m))
 =exp{lambda[p_[r](m)-1]}.                             (3.3)
```

Conditionally on `N=q`, its prospective independent limit is
`(product_i mu(A_i))^q`; after Poisson mixing the corresponding relative
limit is

```text
exp{lambda[product_i mu(A_i)-1]}.                      (3.4)
```

For indicators, equality of the limits in (3.3)--(3.4) at even one
positive intensity would already imply (2.10).  But obtaining that limit
is precisely the missing multiple-mixing statement.

### Proposition 3.1 (relative-sector equivalence)

Fix `r>=2`.  The Poisson lift `T_*` is relatively mixing of order `r` over
`sigma(N)`, along every pairwise-separated integer row, if and only if `T`
is mixing of order `r` along every such row.  Hence relative mixing of all
orders of `T_*`, at one or every intensity, is equivalent to multiple
mixing of `T`.

Here relative order-`r` mixing means, for all bounded `Phi_i`,

```text
E( product_i Phi_i o T_*^(n_i(m)) | N )
 -product_i E(Phi_i|N) ->0 in L1.                     (3.5)
```

#### Proof

On the positive-probability sector `{N=1}`, the Poisson system is exactly
`(X,mu,T)`.  Applying (3.5) to functions supported on that sector proves
the forward implication.

Conversely, order-`r` mixing passes to every finite Cartesian power and
every factor.  Hence it holds on each fixed symmetric sector in (3.1).
For bounded `Phi_i`, first restrict to `N<=Q`, use the finitely many sector
limits, and then let `Q->infinity`; the Poisson tail and boundedness make
the discarded `L1` contribution tend to zero uniformly in the row.
This proves (3.5).  QED.

In Fock language, the constant function in `L2(X)` is fixed by the Koopman
operator, and all its symmetric tensor powers generate the invariant
particle-number algebra.  Removing that algebra leaves mixing
representations when `T` is twofold mixing, but it does not turn the
moving pointwise product in (0.2) into the orbit of one fixed Fock vector.
The one-particle sector remains the original obstruction.

---

## 4. Exact bounded rare-tag coding and its escaping coefficient

This section gives a bounded, fixed-observable counterpart to the
unbounded first-chaos constructions of R-065 and R-303.  It works for an
arbitrary prescribed row and for an arbitrary `T`, but the exact top term
necessarily carries a summable tag weight.

### Theorem 4.1 (bounded void coding on one-dimensional marker rows)

Let the events and integer rows in (0.2) be arbitrary; no mixing property
of `T` is assumed.  Choose

```text
w_m>0,             sum_m w_m<infinity,                 (4.1)
L_m positive, pairwise distinct, L_m->infinity,
tau_i(m)=(i-1)L_m,       1<=i<=r.                      (4.2)
```

There is, for every `lambda>0`, a Bernoulli probability automorphism
`S_lambda` and fixed bounded indicator observables `V_1,...,V_r` such that
the auxiliary rows `(tau_1(m),...,tau_r(m))` are pairwise separated and

```text
Delta_[r] log E product_(i in I)
             V_i o S_lambda^(tau_i(m))
 =(-1)^r lambda w_m p_[r](m)                           (4.3)
```

for every `m`.  The underlying measurable sets defining the `V_i` do not
depend on `lambda`; only the scalar Poisson intensity does.  The notation
denotes a `lambda`-indexed family of probability systems
`(Omega_lambda,P_lambda,S_lambda)`, not one probability measure carrying
all intensities simultaneously.

#### Construction and proof

Put

```text
D=disjoint_union_(q>=1)({q} times X),
rho=sum_q w_q(delta_q times mu),
Y=D times Z,
Lambda_lambda=lambda rho times counting,               (4.4)
R(q,x,k)=(q,Tx,k+1).                                   (4.5)
```

Let `S_lambda=R_*` be the Poisson suspension.  The restrictions of the
Poisson configuration to the levels `D times {k}`, `k in Z`, are iid and
have a finite-intensity one-level law because `rho(D)=sum_qw_q<infinity`.
Recoding the level-`k` configuration by `T^(-k)` conjugates `S_lambda` to
the plain bilateral shift of these iid level configurations.  It is
therefore mixing of every finite order along arbitrary pairwise-separated
integer rows.

For `1<=i<=r`, define the fixed finite-measure set

```text
C_i=disjoint_union_(q>=1)
 {q} times T^(tau_i(q)-n_i(q))A_i times {tau_i(q)}
 subset Y,                                             (4.6)
```

and the fixed void indicator

```text
V_i(eta)=1_{eta(C_i)=0}.                               (4.7)
```

At the selected auxiliary time `tau_i(m)`, this is the void indicator of
`R^(-tau_i(m))C_i`.  On tag `q`, its level is

```text
tau_i(q)-tau_i(m)=(i-1)(L_q-L_m).                      (4.8)
```

Its `X`-section is

```text
T^(-tau_i(m))T^(tau_i(q)-n_i(q))A_i.                  (4.8a)
```

If a point lies in all `r` shifted sets, the `i=1` level is zero.  Equality
with the `i=2` level forces `L_q=L_m`, hence `q=m`.  Conversely tag `m` is
common to every role at level zero, and (4.8a) then becomes
`T^(-n_i(m))A_i`.  Therefore

```text
Lambda_lambda(intersection_(i=1)^r
                    R^(-tau_i(m))C_i)
 =lambda w_m mu(intersection_i T^(-n_i(m))A_i)
 =lambda w_m p_[r](m).                                (4.9)
```

Apply the void top-log formula (1.9) on `(Y,Lambda_lambda)` to obtain
(4.3).  QED.

Writing

```text
d_m=p_[r](m)-product_i mu(A_i),                        (4.9a)
```

the product-normalized version of the same exact identity is

```text
(-1)^r Delta_[r] log E product_(i in I)
             V_i o S_lambda^(tau_i(m))
 -lambda w_m product_i mu(A_i)
 =lambda w_m d_m.                                     (4.9b)
```

Thus the actual multiple-mixing defect, not only the raw intersection,
has the same forced rare multiplier.

### Corollary 4.2 (all fixed intensities are silent)

Because of (4.1), `w_m->0`; hence the right side of (4.3) tends to zero for
every possible sequence `0<=p_[r](m)<=1`, uniformly for `lambda` in each
fixed compact interval.  The all-order mixing of `S_lambda` predicts the
same zero limit and supplies no information about `p_[r](m)`.

Theorem 2.1 causes no contradiction.  It recovers the fixed Taylor
coefficient `w_m p_[r](m)`, which really does vanish.  The desired number
is the unboundedly renormalized derivative

```text
w_m^(-1) partial_lambda|_(lambda=0) of (4.3).           (4.10)
```

Equivalently, one could evaluate at an escaping intensity
`lambda_m=lambda/w_m`, but separate mixing at every fixed `lambda` gives
no control on this diagonal.  More generally, if `sum_m w_m=infinity` and
`mu(A_i)>0`, then
`Lambda_lambda(C_i)=lambda mu(A_i)sum_m w_m=infinity`, so its void indicator
is zero almost surely.  Thus the attenuation is forced inside this
disjoint-tag, fixed bounded-event architecture.

### Proposition 4.3 (complete monotonicity does not recover a rare scale)

Let `w_m->0` and let `c_m` be an arbitrary sequence in `[0,1]`.  Then

```text
H_m(lambda)=exp(-lambda w_m c_m)                       (4.11)
```

is completely monotone on `[0,infinity)` and

```text
sup_(0<=lambda<=L)|H_m(lambda)-1|<=Lw_m                (4.12)
```

for every fixed `L`.  Thus `H_m->1` even locally uniformly, every fixed
Taylor coefficient has its required limit, and `c_m` may still oscillate
arbitrarily.  Complete monotonicity, log convexity, positivity, and
all-compact-intensity convergence do not control the quotient by `w_m`.

#### Proof

`H_m` is the Laplace transform of the point mass at `w_mc_m`, so it is
completely monotone.  The estimate follows from
`0<=1-exp(-x)<=x`.  QED.

---

## 5. Marking and thinning ledgers

Let each Poisson point receive an iid mark
`M=(M_1,...,M_r) in {0,1}^r`, independent of its location, and count the
point in role `i` only when `M_i=1`.  Write

```text
rho_I=E product_(i in I)M_i.                           (5.1)
```

The proof of Proposition 1.1 gives the marked identity

```text
log E product_i z_i^(N_i^M)
 =lambda sum_(empty!=I subset [r])
       rho_I p_I(m) product_(i in I)(z_i-1).           (5.2)
```

For independent role thinnings with retentions `theta_i`,

```text
rho_I=product_(i in I)theta_i,                         (5.3)
```

so the top coefficient is multiplied by `product_i theta_i`.  A common
Bernoulli gate of retention `theta` gives `rho_I=theta` for every
nonempty `I`; it retains a larger top term only by retaining the same
order of common pair jumps.

For arbitrary nonnegative Boolean marks and every pair `i!=j`,

```text
0<=rho_[r]<=rho_{i,j}.                                 (5.4)
```

Consequently, a marking scheme whose common pair-jump intensities vanish
cannot leave a nonvanishing common `r`-jump intensity.  Mutually exclusive
colors have `rho_{i,j}=0` and erase the top term identically.  This is the
elementary positive-measure core of the Levy-axis rigidity audited in
R-400.

Centering signed marks can make pair covariances zero, but it does not make
the compound-Poisson coordinates independent.  An exact example is given
in Section 6.2.  Therefore covariance cancellation is not a substitute for
the pairwise factorization needed by a multiple-mixing argument.

As with the intensity parameter, a genuinely fixed thinning parameter
would not obstruct analytic recovery.  If a uniformly bounded analytic
family converged for every `theta` in an interval and had
`p_[r](m)` as its fixed `theta^r` coefficient, Theorem 2.1 (with `theta` in
place of `lambda`) would recover it.  Every automatic rare-marker
construction instead supplies a moving multiplier such as
`w_m product_i theta_i(m)`.

---

## 6. Countermodels to false positivity and uniformity claims

### 6.1 Abstract pure-top Boolean laws

For `-1<=delta<=1`, define a law on `{+1,-1}^r` by

```text
P_delta(Y=y)=2^(-r)[1+delta product_(i=1)^r y_i].       (6.1)
```

It is nonnegative and sums to one.  Summing over any omitted coordinate
kills the top Walsh character, so every proper subfamily is a tuple of
independent uniform signs.  On the other hand,

```text
E_delta product_iY_i=delta.                            (6.2)
```

For `A_i={Y_i=+1}` this gives

```text
p_I=2^(-|I|)                    (I proper),
p_[r]=2^(-r)(1+delta).                                (6.3)
```

Every membership atom in (1.15) is explicitly

```text
q_J=2^(-r)[1+delta(-1)^(r-|J|)]>=0.                    (6.4)
```

Thus pairwise independence, independence of every proper subfamily,
Boolean positivity, and complete monotonicity of every Poisson void
function allow a whole interval of top coefficients, with defects of
either sign.  No inequality obtained solely from those properties can
force `delta=0`.

### 6.2 Why common Poissonization destroys the pair independence

Let `N~Poisson(lambda)` and let `Y^(1),Y^(2),...` be iid with law (6.1),
independent of `N`.  Define compound-Poisson sign sums

```text
S_i=sum_(a=1)^N Y_i^(a).                               (6.5)
```

Although `Cov(S_i,S_j)=lambda E(Y_iY_j)=0`, for `i!=j`

```text
log E exp(i(sS_i+tS_j))
 =lambda[cos(s)cos(t)-1].                              (6.6)
```

The sum of the two marginal exponents is

```text
lambda[cos(s)-1]+lambda[cos(t)-1],                     (6.7)
```

and the difference between (6.6) and (6.7) is

```text
lambda[cos(s)-1][cos(t)-1]>=0.                         (6.8)
```

It is nonzero for generic `s,t`.  The shared Poisson count creates pair
dependence even though the jump marks themselves are pairwise independent
and have zero pair covariance.  Giving each coordinate its own Poisson
clock removes (6.8), but also removes the shared atom carrying (6.2).

### 6.3 A realizable stationary, all-order-mixing rate stress test

The abstract laws (6.1) are not by themselves off-diagonal stationary
laws.  The next theorem realizes small copies of them on prescribed
one-dimensional rows while keeping the ambient process mixing of every
order.

### Theorem 6.1 (regenerative pure-top gadgets on arithmetic rows)

Fix `r>=3`, distinct positive integers `m_k->infinity`, and nonzero real
numbers `a_k` satisfying

```text
A=sum_k |a_k|<1/r.                                     (6.9)
```

There is a stationary process `(X_n)_(n in Z)` with values in
`{+1,-1}` such that:

1. its shift is mixing of every finite order;
2. every set of fewer than `r` distinct coordinates is jointly
   independent and uniform;
3. for every `k`,

```text
Law(X_0,X_(m_k),...,X_((r-1)m_k))=P_(a_k),             (6.10)
E product_(j=0)^(r-1)X_(j m_k)=a_k,                   (6.11)
```

   where `P_(a_k)` is (6.1); hence

```text
P(X_0=...=X_((r-1)m_k)=+1)=2^(-r)(1+a_k).             (6.12)
```

#### Construction

Put

```text
B=sum_k |a_k|/m_k,
D=1+B-rA>0,
Lbar=1/D,                                              (6.13)
q_k=Lbar |a_k|/m_k,
q_0=(1-rA)/D.                                         (6.14)
```

The identities

```text
q_0+sum_kq_k=1,
q_0+sum_k(rm_k)q_k=Lbar                               (6.15)
```

follow directly from (6.13)--(6.14).  Form iid renewal blocks.  A block
has length `1` with probability `q_0`, and length `rm_k` with probability
`q_k`.  A length-one block carries one uniform sign.

In a block of length `rm_k`, partition its sites into the `m_k` groups

```text
{j,j+m_k,...,j+(r-1)m_k},       0<=j<m_k.              (6.16)
```

Independently for the different groups, put on each group the uniform law
on sign vectors whose full product is `sign(a_k)`.  This is (6.1) with
`delta=sign(a_k)`; every proper part of a group is independent uniform.

Take the stationary renewal version.  Equivalently, use the countable
Markov chain whose state records the current allowed marked block and the
current position in it.  Inside a block the position advances
deterministically; at its end a fresh marked block is sampled.

#### Proof of stationarity and mixing

The stationary probability of a particular block type and a particular
position in it is its sampling probability divided by `Lbar`.  Equation
(6.15) normalizes this measure.  The marked-block/position chain is
irreducible on its countable state space: from every state one reaches a
renewal and can then sample any allowed marked block.  It is aperiodic
because a length-one marked state has a positive self-loop, and it is
positive recurrent because the displayed stationary probability measure
exists (equivalently, the mean renewal length is `Lbar<infinity`).

For an irreducible aperiodic positive recurrent countable Markov chain,

```text
||P^n(s,.)-pi||_TV ->0                                (6.17)
```

for every state `s`.  Integrating (6.17) against `pi` and using dominated
convergence shows that the stationary chain is absolutely regular:

```text
beta(n)<=sum_s pi(s)||P^n(s,.)-pi||_TV ->0.            (6.18)
```

Absolute regularity makes finite collections of coordinate blocks
asymptotically independent when their intervening gaps tend to infinity;
an induction over the blocks proves mixing of every finite order.  The
sign process is a factor, so it has the same mixing conclusion.

#### Proof of the exact finite-dimensional laws

Condition on the renewal partition.  Any selection of fewer than `r`
sites meets every gadget group (6.16) in a proper subset.  Those selected
signs are therefore independent uniform, conditionally and hence
unconditionally.  This proves item 2.

The `r` sites

```text
0,m_k,...,(r-1)m_k                                    (6.19)
```

form one complete gadget group exactly when time zero lies at one of the
first `m_k` positions of a stationary block of length `rm_k`.  That event
has probability

```text
m_k q_k/Lbar=|a_k|.                                   (6.20)
```

On it the full sign product is `sign(a_k)`.  Off it, every gadget group
met by (6.19) is proper, so all `r` selected signs are independent uniform.
The resulting mixture is precisely (6.1) with `delta=a_k`, proving
(6.10)--(6.12).  QED.

### Corollary 6.2 (there is no universal higher-order rate)

Let `epsilon_m->0` be any proposed rate.  Choose a summable positive
sequence `a_k` with sum below `1/r`, then choose `m_k` so far out that
`epsilon_(m_k)<a_k`.  The process in Theorem 6.1 has **exactly independent
single-site coordinate pairs** (indeed, exactly independent single-site
subfamilies of size below `r`) but its `r`-fold defect at the row
`(0,m_k,...,(r-1)m_k)` is `a_k>epsilon_(m_k)`.

This does not contradict multiple mixing—the numbers `a_k` tend to zero.
It proves that these coordinate two-point data, even perfect pairwise
independence, cannot supply a uniform quantitative estimate needed to pass
from fixed intensities to an arbitrary escaping diagonal `lambda_m`.  It
does not rule out an estimate which assumes a quantitative mixing profile
for all shifted cylinder observables of the transformation.

---

## 7. Cross-audit with R-065, R-303, and R-400

R-065 proves exact unweighted cumulant coding with first-chaos variables
of amplitudes `w_m^(-1/r)`.  Its retained product is unbounded and not
uniformly integrable; bounded Poisson characters see only `O(w_m)`.
Theorem 4.1 identifies that bounded remainder exactly for void indicators:
the top log interaction is `lambda w_m p_[r](m)`.

R-303 uses the same rare-intensity budget after conditional-replica
diagonalization.  For arity at least three, its unbounded first-chaos
variables can pay `w_m^(-1/r)` per role while remaining in `L2`; their
full product has height `w_m^(-1)` on an event of size `w_m`.  The bounded
void coding here has no amplitude lever and therefore cannot remove the
factor `w_m`.

R-400 proves the broader Levy-axis rigidity for tight infinitely divisible
laws and bounded characteristic reads.  Section 5 gives the elementary
Boolean-mark version, while (6.6)--(6.8) explicitly show why
pairwise-independent or zero-covariance jump marks do not make a common
compound-Poisson carrier pairwise independent.

The new point not supplied by those audits is the exact rate-free
de-Poissonization dichotomy:

```text
fixed analytic coefficient + pointwise all-intensity convergence
    ==> coefficient recovery, with no rate;             (7.1)

rare moving coefficient w_m p_[r](m)
    ==> only the attenuated coefficient is recovered.   (7.2)
```

Theorem 6.1 then rules out extracting the missing diagonal uniformity from
the single-site coordinate pair laws alone, even within realizable
all-order-mixing stationary systems.

---

## 8. Final classification

1. **Exact proved identities.**  Equations (1.2), (1.9), and (1.12)
   recover every deterministic Boolean intersection as a Poisson
   generating-function, count-cumulant, or bounded void-log coefficient.

2. **Exact proved analytic recovery.**  Pointwise convergence on an
   all-intensity set with a finite accumulation point recovers every fixed
   Poisson coefficient.  Neither a rate nor assumed uniformity in
   intensity is necessary.

3. **Exact finite-Poisson obstruction.**  Ordinary mixing fails because
   particle number is invariant.  Relative all-order mixing is equivalent
   to all-order mixing of `T` and therefore cannot be used as an
   independent consequence of twofold mixing.

4. **Exact bounded rare-tag obstruction.**  One all-order-mixing Bernoulli
   suspension and fixed void indicators encode an arbitrary off-diagonal
   row, but only with the forced summable multiplier `w_m`.  All fixed
   intensities, even locally uniformly and with complete monotonicity,
   are silent about the quotient.

5. **Exact marking obstruction in the nonnegative class.**  Independent
   thinning multiplies the top coefficient; vanishing common pair-jump
   mass forces vanishing common top-jump mass.  Signed covariance
   cancellation does not yield pair independence.

6. **Exact stress limits.**  Pure-top Boolean laws satisfy every ordinary
   positivity constraint, and regenerative stationary processes realize
   arbitrary small summable signed defects on separated arithmetic rows
   while being all-order mixing and exactly proper-wise independent.

7. **Unresolved theorem-strength step.**  One would need a non-tagwise
   fixed-observable construction whose unweighted deterministic top
   correlation is a fixed analytic coefficient with the correct product
   limiting coefficient, together with a proof of all-order mixing of that
   construction from twofold mixing of `T`.  The analytic lemma would then
   finish the recovery.  No such
   construction is proved here, and no unrestricted multiple-mixing
   conclusion is claimed.
