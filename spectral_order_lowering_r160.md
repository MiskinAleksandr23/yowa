# R-160: fixed spectral overlap, convolution descent, and the missing cyclic tag

## 0. Scope and outcome

Let `r=s+1>=3` be a least failed order of mixing.  Thus `T` is mixing of
every order at most `s`, and, after translating all times by the first time
and taking a subsequence, there are real bounded centered functions
`f_0,...,f_s`, integers

```text
d_(0,m)=0,
min_(0<=i<j<=s)|d_(i,m)-d_(j,m)| -> infinity,          (0.1)
```

and `a!=0` such that

```text
integral f_0 product_(i=1)^s U^(d_(i,m))f_i dmu -> a. (0.2)
```

Here `Uf=f o T`.  Passing to real functions loses no generality when the
starting failure is stated for sets: expand the indicators into constants
and centered real parts.  Least-order mixing kills every proper-support
term, so a full centered real term retains a nonzero limsup.  Negative
values of the `d_(i,m)` cause no change in any argument below.

Put

```text
v_m=product_(i=1)^s U^(d_(i,m))f_i.                   (0.3)
```

The exact conclusions of this note are:

1. every weak limit `v` of the row (along the chosen joining subsequence)
   is a bounded centered conditional expectation from an `s`-fold product
   system;
2. if `tau=sigma_(f_1)*...*sigma_(f_s)`, then

   ```text
   sigma_(v_m) -> tau weakly,       sigma_v <= tau;   (0.4)
   ```

3. there is a fixed nonzero finite measure `rho` with

   ```text
   rho <= sigma_(f_0),              rho <= tau.       (0.5)
   ```

   In particular, for a maximal centered spectral type `sigma`,

   ```text
   0!=rho << sigma and rho << sigma^(*s).             (0.6)
   ```

4. this common component is Rajchman and has no atom.  Neither Wiener's
   lemma nor convolution iteration returns it to a nondecaying two-point
   coefficient;
5. a symmetric Bernoulli proper-product joining makes the first natural
   convolution tree nonzero and the second exactly zero.  A second,
   hard-parity Bernoulli joining keeps the convolution tree at norm one at
   every depth and has Haar spectral type at every depth, while every
   nonzero-lag two-point coefficient is exactly zero.

Thus (0.5) is a genuine, fixed, order-lowering spectral consequence.  The
claim that its off-diagonal origin forces an eigencomponent, a nonzero
two-point tail, or a nonvanishing synchronized convolution descent is not
a consequence of the presently retained spectral/Markov identities.  The
only property missing from the stress models is literal realization as a
separated tuple of powers of one fixed transformation at every finite
stage.

---

## 1. The cluster Markov operator and the complete fixed-row ledger

Let

```text
kappa_m=(Id,T^(d_(1,m)),...,T^(d_(s,m)))_*mu.         (1.1)
```

After a subsequence, `kappa_m` converges weakly on a fixed standard compact
model (equivalently, on every finite measurable partition) to a joining
`kappa`.  Every `kappa_m`, hence `kappa`, is invariant under the diagonal
action `T^(x(s+1))`.  Since `r=s+1` is the least failed order, every proper
coordinate marginal of `kappa` is product.  In particular its remote
marginal is `mu^s`.

Let

```text
H=L2(mu),                 W=U^(tensor s) on L2(mu^s),
QF(x_0)=E_kappa(F(x_1,...,x_s)|x_0).                  (1.2)
```

Then `Q:L2(mu^s)->L2(mu)` is a positive unital contraction, is a
contraction on every `L^p`, `1<=p<=infinity`, and satisfies

```text
QW=UQ.                                                       (1.3)
```

For bounded `F`, the finite graph pullbacks

```text
Q_mF(x)=F(T^(d_(1,m))x,...,T^(d_(s,m))x)              (1.4)
```

converge weakly to `QF`.  Taking

```text
F=f_1 tensor ... tensor f_s                          (1.5)
```

therefore gives

```text
v_m -> v=QF weakly,              <f_0,v>=a!=0.        (1.6)
```

Weak-star compactness in `L^infinity` also gives

```text
||v||_infinity <= product_i ||f_i||_infinity.         (1.7)
```

The product-marginal condition has a useful exact form.  In the Hoeffding
decomposition

```text
L2(mu^s)=direct_sum_(J subset {1,...,s})
          H_0^(tensor J),                             (1.8)
```

where absent coordinates are constants, `Q` kills every nonempty proper
sector.  Indeed, the joint marginal of `x_0` and the coordinates in `J` is
product.  Consequently

```text
Q^*H_0 subset H_0^(tensor s).                         (1.9)
```

This records all proper-marginal cancellation without assuming that a
pairwise-independent joining is product.

There is also a complete finite-window description of the remote row.  For
fixed integers `k_1,...,k_l` and nonnegative integers `p_j,q_j`, direct
regrouping gives

```text
 integral product_j (U^(k_j)v_m)^(p_j)
                    conjugate(U^(k_j)v_m)^(q_j) dmu

 = integral product_(i=1)^s U^(d_(i,m))
       [product_j (U^(k_j)f_i)^(p_j)
                  conjugate(U^(k_j)f_i)^(q_j)] dmu.   (1.10)
```

Order-`s` mixing sends (1.10) to the product of the `s` bracketed
expectations.  Polynomial approximation on the compact range of the
bounded variables shows that the stationary process `v_m o T^k` converges
in all finite-dimensional distributions to

```text
Y_k=product_(i=1)^s f_i(T^k x_i)                      (1.11)
```

on `s` independent copies of `(X,mu,T)`.  This strong process-marginal fact
still does not identify `v` with `Y_0`: `v=E(Y_0|x_0)` in the joining
`kappa`, and conditional expectation can lose norm.

---

## 2. Exact spectral convergence and the fixed common submeasure

For a vector `h`, use the convention

```text
hat(sigma_h)(k)=<h,U^k h>.                            (2.1)
```

For each fixed `k`, order-`s` mixing and (0.3) give

```text
<v_m,U^k v_m>
 = integral product_(i=1)^s U^(d_(i,m))
              (conjugate(f_i) U^k f_i) dmu
 -> product_(i=1)^s <f_i,U^k f_i>.                   (2.2)
```

The right side is the `k`-th Fourier coefficient of

```text
tau=sigma_(f_1)*...*sigma_(f_s).                      (2.3)
```

Fourier coefficients determine finite measures on the circle, so

```text
sigma_(v_m) -> tau weakly.                            (2.4)
```

The limiting conditional expectation gives more than lower
semicontinuity.  From (1.3), `Q` intertwines all Borel spectral projections:

```text
E_U(A)Q=QE_W(A).                                      (2.5)
```

Since the spectral measure of `F` for `W` is exactly `tau`,

```text
sigma_v(A)=||QE_W(A)F||_2^2
             <=||E_W(A)F||_2^2=tau(A)                (2.6)
```

for every Borel `A`.  This proves the second assertion in (0.4).

There is an exact escaped-noise identity as well.  Weak convergence in
(1.6) and (2.2) imply, coefficient by coefficient,

```text
sigma_(v_m-v) -> tau-sigma_v weakly.                  (2.7)
```

The positivity of the right side is also immediate from (2.6).  Thus no
spectral energy is missing from the ledger: it either remains in the fixed
shadow `v` or escapes in the weak-null row `v_m-v`.

We next prove the fixed common-submeasure statement, including domination
rather than merely non-singularity.  Put

```text
q=Q^*f_0 in H_0^(tensor s).                           (2.8)
```

By (1.6), `<q,F>=a`, so `q!=0`.  Let `K_F` be the reducing cyclic subspace
of `W` generated by `F`, let `P_F` be its projection, and put

```text
q_F=P_Fq.                                             (2.9)
```

Again `<q_F,F>=a`, hence `q_F!=0`.  The adjoint intertwining and contraction
give, for every Borel `A`,

```text
sigma_(q_F)(A)
 <=sigma_q(A)
 =||Q^*E_U(A)f_0||_2^2
 <=sigma_(f_0)(A).                                   (2.10)
```

In the cyclic spectral representation of `K_F`, there is a nonzero
`g in L2(tau)` such that

```text
sigma_(q_F)=|g|^2 tau.                                (2.11)
```

Define

```text
d rho=min(|g|^2,1) d tau.                             (2.12)
```

Then `rho!=0`, and (2.10)--(2.12) prove

```text
rho<=tau,                    rho<=sigma_(f_0).         (2.13)
```

If `sigma` is a representative of the maximal spectral type on `H_0`, then
each `sigma_(f_i)<<sigma`, whence

```text
tau<<sigma^(*s).                                      (2.14)
```

This proves (0.5)--(0.6).  In particular, the familiar criterion

```text
sigma perpendicular sigma^(*s)
   => no failure at order s+1 once lower orders hold                 (2.15)
```

is completely rigorous.  No singular-spectrum assumption is available in
the general problem, however.

---

## 3. Rajchman, Wiener, and convolution powers

Recall that a finite measure `eta` on the circle is Rajchman if
`hat eta(n)->0` as `|n|->infinity`.

### Lemma 3.1 (the Rajchman band)

If `eta` is Rajchman and `rho<<eta`, then `rho` is Rajchman.

### Proof

Write `d rho=h d eta`.  Approximate `h` in `L1(eta)` by a trigonometric
polynomial `p`.  The Fourier coefficients of `p eta` are finite linear
combinations of translates of `hat eta(n)`, hence tend to zero.  Moreover
`|hat(rho-p eta)(n)|<=||h-p||_(L1(eta))` uniformly in `n`.  Let the
approximation error tend to zero.  The same proof treats complex measures
by polar decomposition.  QED.

Strong mixing says that every centered spectral measure is Rajchman.  A
probability representative of the maximal centered type can be made
Rajchman by taking a summable positive combination of the spectral measures
of a dense sequence of vectors.  Lemma 3.1 and (2.13) therefore give

```text
hat rho(n)->0.                                        (3.1)
```

Thus the fixed common component supplied by a bad row is itself invisible
to every remote two-point test.  Wiener's lemma only repeats this fact:

```text
lim_(N->infinity) 1/(2N+1) sum_(|n|<=N)|hat rho(n)|^2
   =sum_z rho({z})^2=0.                               (3.2)
```

Convolution does not improve the situation.  If one factor is Rajchman,
then its convolution with any finite measure is Rajchman, since Fourier
transforms multiply.  Hence every positive convolution power of `sigma` is
Rajchman.

For completeness, if `nu` is a continuous probability measure, then

```text
nu^(*k) -> m_T weakly as k->infinity.                 (3.3)
```

Indeed `|hat nu(n)|<1` for every `n!=0` (equality would put `nu` on a coset
of the finite kernel of `z^n`), and Fourier coefficients of the convolution
powers are `hat nu(n)^k`.  Therefore, even a hypothetical uniform family

```text
rho<=C nu^(*s^j) for every j                          (3.4)
```

would imply only `rho<=C m_T`, by testing (3.4) on nonnegative continuous
functions and using (3.3).  It would produce a Lebesgue component, not an
eigencomponent.  A mixing transformation is allowed to have Lebesgue
spectrum.

The actual argument gives only the first overlap `sigma` versus
`sigma^(*s)`.  Applying the Markov operator in a formal `s`-ary tree does
not repair this.  Define

```text
Q_[1]=Q,
Q_[j+1]=Q (Q_[j] tensor ... tensor Q_[j]).            (3.5)
```

Every `Q_[j]` is a contraction intertwiner, but `Q!=0` on the top sector
does not imply `Q_[2]!=0` on a chosen witness, much less that one fixed
spectral submeasure survives all depths.  The next section gives an exact
symmetric mixing model where the first witness dies at depth two.  It then
gives a second model where it survives isometrically at every depth and
still yields no two-point obstruction.

---

## 4. Symmetric Bernoulli stress I: a top witness that dies at depth two

Let

```text
A={-1,1}^2,       m=uniform measure,
a(z)=z_1,         b(z)=z_2.                           (4.1)
```

Thus `a,b` are independent centered signs.  Fix `0<|epsilon|<1/(s+1)` and
define a one-time probability law `nu_epsilon` on `A^(s+1)` by

```text
d nu_epsilon/d m^(s+1)
 =1+epsilon sum_(j=0)^s a(z_j) product_(i!=j)b(z_i).  (4.2)
```

The density is strictly positive because the sum has absolute value at most
`s+1`.  It is invariant under every permutation of the roles.  Integrating
out any one coordinate kills every summand in (4.2), since that coordinate
appears as either `a` or `b`, both centered.  Hence every proper marginal is
exactly product.

Let

```text
X=A^Z,       mu=m^Z,       T=the bilateral shift,
lambda_epsilon=nu_epsilon^Z.                          (4.3)
```

Then `lambda_epsilon` is a symmetric `(s+1)`-fold self-joining of `T`, all
proper coordinate subjoinings are product, and its diagonal action is a
Bernoulli shift, hence mixing.  Let `Q` be its remote-to-anchor conditional
expectation operator.  Direct integration in (4.2) gives

```text
Q(b tensor ... tensor b)=epsilon a,
Q(a tensor ... tensor a)=0                            (4.4)
```

for `s>=2`.  Therefore

```text
Q_[1](b^(tensor s))=epsilon a!=0,
Q_[2](b^(tensor s^2))
 =epsilon^s Q(a^(tensor s))=0.                        (4.5)
```

All functions in (4.4) are time-zero Bernoulli characters and have Haar
spectral measure.  Thus (4.2)--(4.5) satisfy positivity, the Markov/Jensen
identities, diagonal invariance and mixing, full role symmetry, all proper
product marginals, top-Hoeffding support, and the exact spectral domination
ledger.  They disprove any attempt to infer a nonzero second convolution
tree from the first one using only those properties.

This is not claimed to be an off-diagonal power limit of the Bernoulli
shift.  In fact it cannot be one, because disjoint cylinder blocks prove
directly that the Bernoulli shift mixes of all orders.  Literal
single-generator off-diagonal provenance is exactly the property absent
from this audit model.

---

## 5. Symmetric Bernoulli stress II: norm-one survival at every depth

The opposite endpoint is equally important.  On `{-1,1}^(s+1)` define

```text
d nu_theta/dm^(s+1)=1+theta product_(j=0)^s x_j,
                   -1<=theta<=1.                     (5.1)
```

Again every proper marginal is product and the law is fully symmetric.
Let `lambda_theta=nu_theta^Z`, a mixing Bernoulli self-joining of the fair
binary shift, and write `e(x)=x_0` for the time-zero sign.  Its Markov
operator satisfies

```text
Q(e^(tensor s))=theta e.                              (5.2)
```

For the tree (3.5), induction gives

```text
Q_[j](e^(tensor s^j))
 =theta^((s^j-1)/(s-1)) e.                           (5.3)
```

At the hard-parity endpoint `theta=1`, every map in (5.3) preserves norm on
this witness.  The spectral measure at the root and at every leaf
convolution is normalized Haar measure:

```text
sigma_e=m_T=m_T^(*k) for every k>=1.                  (5.4)
```

Nevertheless

```text
<e,U^n e>=0 for every n!=0,                           (5.5)
```

and the underlying shift is mixing of all orders.  Thus even the following
simultaneous strengthening would not yield the desired contradiction:

* one fixed nonzero common measure at every convolution depth;
* uniform domination constants;
* norm-one survival of the full `s`-ary Markov tree;
* full role symmetry and a mixing diagonal joining.

The common measure can simply be Haar.  A spectral proof must therefore
derive a property tied to the *finite-stage powers of one generator* that
is not present in an arbitrary symmetric proper-product self-joining.

---

## 6. Strength classification and exact unresolved clause

The proved fixed-overlap lemma (2.13) is strictly weaker than multiple
mixing.  It yields the valid special spectral criterion (2.15), and it
retains the actual off-diagonal cluster through the Markov operator `Q`.

The following proposed exits have been falsified at the exact abstract
level stated:

1. **Common convolution spectrum implies an atom.**  False by (5.4).
2. **Wiener or Rajchman descent produces a nondecaying coefficient.**
   False by (3.1), and sharply by (5.5).
3. **A nonzero first top channel has a nonzero homogeneous second
   iterate.**  False by (4.5).
4. **Survival at every convolution depth forces two-point nonmixing.**
   False by (5.3)--(5.5), even at norm one.
5. **Weak convergence of tensor vectors may be tested by diagonal
   multiplication.**  Not used here; (1.10) is proved before taking limits,
   while (1.2) is an honest conditional expectation.  No unbounded
   diagonal functional is declared Hilbert-continuous.

What remains is the following origin-sensitive clause:

> Starting from the graph operators associated with the actual separated
> powers `d_(i,m)` of one fixed mixing `T`, prove that a nonzero top channel
> creates a synchronized finite-stage word whose value is a fixed
> two-coordinate coefficient, or prove some other finite-stage identity
> excluding both Bernoulli stress channels above.

If the conclusion of this clause is stated merely as `Q=0`, it is exactly
the least-order multiple-mixing assertion.  If the finite-stage cyclic tag
is deleted, the clause is false by Sections 4 and 5.  Therefore the next
spectral step must be an explicit identity involving the same integer
power schedules before the limit; another statement about maximal spectral
types, convolution powers, positivity, or arbitrary invariant Markov
intertwiners cannot close the argument.

