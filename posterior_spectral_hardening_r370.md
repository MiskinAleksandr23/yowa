# R-370 — Posterior spectral hardening, top-band multiplicity, and the missing reverse graph identity

## 0. Outcome

Let `r=s+1>=3`, let

```text
lambda_m=(id,T^(p_1(m)),...,T^(p_s(m)))_*mu -> lambda,       (0.1)
min_(i!=j)|p_i(m)-p_j(m)|->infinity,
p_0(m)=0,                                                   (0.2)
```

and suppose that `lambda` is an ergodic nonproduct joining all of whose
proper role marginals are product.  Disintegrate, with `Y=X^s`,

```text
lambda(dx,dy)=mu(dx)kappa_x(dy)=mu^s(dy)kappa_y^*(dx),       (0.3)
QF(x)=int F(y)kappa_x(dy).                                  (0.4)
```

On centered spaces the pure-top response is `C=Q|H_0^(tensor s)` and

```text
K=CC^*=QQ^*|H_0.                                            (0.5)
```

This note asks whether ergodicity, threshold minimality, and the genuine
same-sequence origin (0.1) force either

```text
r_sp(K)=1                                      (0.6)
```

or a nonzero fixed vector of `K`, after which equality in conditional
expectation would give a one-line multiplicative-domain factor.

The exact verdict is:

1. Put `R=||K||`.  Then

   ```text
   0<R<=1,
   r_sp(K)=||K||=||K||_ess=R.                            (0.7)
   ```

   Every nonempty spectral band immediately below `R` is
   infinite-dimensional.  This is the sharp extra consequence of mixing
   and R-366.  It gives infinite near-top multiplicity, not `R=1`.
2. The bounded fixed algebra is exactly the multiplicative domain of the
   reverse conditional channel:

   ```text
   Fix(K)=L2(C_det),
   MD(Q^*)=L-infinity(C_det),                            (0.8)
   ```

   where `C_det` is the deterministic common factor between the anchor and
   the full remote coalition.  Thus a nontrivial fixed space really would
   give the desired one-line hard factor.  Spectral radius one alone does
   not: `1` may be only continuous spectrum.
3. For every finite `j`, posterior powers have the exact alternating-chain
   law

   ```text
   mu(dx_0) product_(a=1)^j
     [kappa_(x_(a-1))(dy_a) kappa^*_(y_a)(dx_a)],       (0.9)
   ```

   and every `K^j` still generates the whole minimal sufficient factor.
   If the fixed algebra is trivial, nevertheless `K^j->0` strongly on
   `L2_0`; if `R<1`, the convergence is in norm at rate `R^j`.
4. Same-sequence graph origin supplies a different family: ordered distinct
   stages give the forward relative-iid star

   ```text
   mu(dx) product_a kappa_x(dy^a).                      (0.10)
   ```

   It does not supply the reverse posterior match in (0.9).  At every
   finite graph stage the remote row determines the anchor and the reverse
   posterior is the identity.  The remote marginal and its `L2` space move
   with the stage, so these identities are discontinuous under (0.1).
5. The strongest exact stress is the ergodic, mixing, same-marginal noisy
   parity joining.  For every `r` it is proper-product and response-minimal,
   and

   ```text
   K chi_A=rho^(2|A|)chi_A,
   r_sp(K|H_0)=rho^2<1,                                 (0.11)
   ```

   with the top eigenvalue of infinite multiplicity.  Passing to any
   nonzero threshold-minimal factor preserves the strict upper bound.  The
   joining and all its posterior powers are ergodic and mixing.  It lacks
   only cyclic off-diagonal origin.
6. Replacing the parity noise by a mixing zero-entropy process makes the
   extension over the independent remote roles relatively mixing with zero
   relative entropy and keeps every individual nontrivial posterior
   character strictly below one.  The role marginal is still Bernoulli,
   however.  An unconditional nontrivial PI self-joining of a nontrivial
   mixing zero-entropy `Z`-system is itself the zero-entropy PID frontier.
   No such example may be manufactured by an invariant convex mixture or
   by ergodic decomposition while claiming graph origin.

The first missing graph statement is therefore precise: realize one reverse
posterior square, or any nonzero spectral cut of it, as an **unweighted**
two-anchor off-diagonal limit with fixed observables; alternatively prove
continuity of the finite-stage deterministic inverse through the moving
remote `L2` spaces.  The first statement would contradict twofold mixing,
and the second would force `K=I`.  Neither follows from the licensed forward
replicas, threshold minimality, ergodicity, functional calculus, or
infinite top-band multiplicity.

---

## 1. The response and posterior operator

Every proper marginal of `lambda` is product.  Therefore `Q` kills every
centered tensor depending on fewer than all `s` remote roles.  With

```text
H=L2_0(mu),
H_top=H^(tensor s),                                      (1.1)
```

we may write on full `L2`

```text
Q=Pi + C P_top,                                         (1.2)
QQ^*=Pi+CC^*.                                           (1.3)
```

Diagonal invariance gives

```text
CU_s=UC,
KU=UK,                                                  (1.4)
```

where `U_s=U^(tensor s)`.  Nonproductness is equivalent to `C!=0`, so
`K!=0`.  The operator `K` is positive, self-adjoint, and contractive.

The Markov kernel of the full posterior operator is

```text
k(x,dx')=int kappa_x(dy)kappa_y^*(dx'),                 (1.5)
```

and detailed balance follows directly from (0.3):

```text
mu(dx)k(x,dx')=mu(dx')k(x',dx).                         (1.6)
```

Thus `K` is not an arbitrary commutant element: it is a reversible Markov
centralizer.  The calculations below show exactly what this extra structure
does and does not imply.

---

## 2. Exact powers and replica laws

For `j>=1` define the alternating chain measure

```text
Theta_j(dx_0,dy_1,dx_1,...,dy_j,dx_j)
 =mu(dx_0) product_(a=1)^j
   [kappa_(x_(a-1))(dy_a)kappa^*_(y_a)(dx_a)].          (2.1)
```

Every `x_a` has law `mu`, every `y_a` has law `mu^s`, and reversal of all
indices preserves `Theta_j`.  For bounded `f,g`,

```text
<f,K^j g>
 =int conjugate(f(x_0))g(x_j)dTheta_j.                  (2.2)
```

For `j=1`, integrating out the two anchors in the other order gives the
reverse relative square

```text
theta_1(dx_0,dx_1)
 =int mu^s(dy)kappa_y^*(dx_0)kappa_y^*(dx_1),           (2.3)
```

whose Markov operator is `K`.  The endpoint law of (2.1) is the `j`-fold
Markov product of `theta_1` and has operator `K^j`.

This must not be confused with the forward shared-anchor replicas.  Ordered
distinct graph stages give, by R-211,

```text
Lambda_N(dx,dy^1,...,dy^N)
 =mu(dx)product_(a=1)^N kappa_x(dy^a).                  (2.4)
```

Formula (2.4) repeats `x -> y`; formula (2.1) alternates

```text
x -> y -> x' -> y' -> x'' -> ... .                     (2.5)
```

The reverse arrows in (2.5) require matching the **entire** remote
coalition.  They are not obtained by taking more forward arms in (2.4).

### Proposition 2.1 (finite posterior powers preserve the response factor)

Let

```text
B=sigma(Q L-infinity(mu^s)).                            (2.6)
```

Then for every fixed `j>=1`,

```text
sigma(K^jL-infinity(mu))=B.                             (2.7)
```

#### Proof

For bounded operators,

```text
closure Ran(QQ^*)=closure Ran(Q).                       (2.8)
```

Since `K>=0`, `ker K^j=ker K`, and therefore

```text
closure Ran(K^j)=closure Ran(K)=closure Ran(Q).         (2.9)
```

The Markov operators preserve bounded functions.  Thus the left side of
(2.7) is contained in `B`.  Conversely, approximate any bounded `QF` in
`L2` by `K^j f_n`, first replacing `f_n` by bounded functions.  An almost
everywhere convergent subsequence makes `QF` measurable over the left side
of (2.7).  QED.

In a threshold-minimal reduction, `B` is the whole retained factor.  The
statement is algebraic density, not quantitative inversion: the norms of
the approximating preimages can diverge with `j`, the test, and the desired
accuracy.

---

## 3. Spectral radius and the R-366 essential-norm consequence

Put

```text
R=||K|H||.                                               (3.1)
```

Because `K` is positive self-adjoint,

```text
r_sp(K|H)=R.                                             (3.2)
```

### Proposition 3.1 (every top band is infinite-dimensional)

For the response of a mixing marginal,

```text
||K|H||_ess=||K|H||=R>0.                                (3.3)
```

Moreover, for every `a<R`,

```text
E_K((a,R])H                                             (3.4)
```

is nonzero and infinite-dimensional.

#### Proof

The spectral projection in (3.4) is nonzero by the definition of `R` and
commutes with `U` by (1.4).  If (3.3) failed, choose `a` strictly between
the essential norm and `R`; the spectral projection above `a` would be a
nonzero finite-rank projection.  Its range would be a finite-dimensional
`U`-invariant subspace of `H`, impossible because `T` is weakly mixing.
The same argument shows that every nonzero band (3.4) has infinite rank.
QED.

Equivalently, R-366's rectangular equality

```text
||C||_ess=||C||                                         (3.5)
```

passes through `K=CC^*` by the Calkin identity

```text
||CC^*||_ess=||C||_ess^2.                               (3.6)
```

This is stronger than mere noncompactness.  It is also saturated by noisy
parity: the top value can be a strict number `R<1` of infinite
multiplicity.

### 3.1 Radius one need not be a fixed vector

If `R=1` but `E_K({1})H=0`, then for every `epsilon>0` the space

```text
E_K((1-epsilon,1))H                                    (3.7)
```

is infinite-dimensional.  Taking orthonormal `f_n` in successively thinner
bands gives

```text
||Kf_n-f_n||_2->0,
f_n->_weak 0,                                          (3.8)
```

with no nonzero strong limit.  Bounded vectors may be used: approximate
each `f_n` in `L2` by a bounded vector before fixing the band error.  The
bounds need not be uniform.

Thus even a proof of `R=1` would leave a second, genuine attainment problem.
The essential-norm equality makes compactness least available precisely at
that point.

### 3.2 Bounded functional calculus does not create a factor

For every bounded Borel `phi`, `phi(K)` commutes with `U`.  If `phi>=0`, it
is positive in the Hilbert-space order.  This does **not** make it a positive
map on the function lattice or a Markov operator.  In particular, the cuts

```text
E_K([a,R])=1_[a,R](K)                                  (3.9)
```

need not preserve constants, products, absolute values, or any sigma
algebra.

The licensed Markov functional calculus includes convex power mixtures

```text
Phi(K)=sum_(j>=0)c_jK^j,
c_j>=0, sum_j c_j=1.                                  (3.10)
```

These have exactly the same fixed algebra as `K` whenever some `c_j` with
`j>=1` is positive.  They average posterior chains; they do not turn a top
spectral band into a deterministic factor.  Rescaling `K/R` when `R<1`
preserves Hilbert positivity but sends the constant to `1/R`, so it is not
a Markov hardening.

---

## 4. The exact multiplicative-domain endpoint

Let `C_det` be the common deterministic factor: `f` is measurable over
`C_det` iff there exists `g(y)` with

```text
f(x)=g(y)                         lambda-a.s.            (4.1)
```

### Proposition 4.1 (fixed space equals one-line MD)

```text
Fix(QQ^*)=L2(C_det),
MD(Q^*)=L-infinity(C_det).                               (4.2)
```

#### Proof

For `f in L2(mu)`,

```text
<QQ^*f,f>=||Q^*f||_2^2<=||f||_2^2.                     (4.3)
```

If `QQ^*f=f`, equality in conditional expectation gives

```text
f(X)=Q^*f(Y)                         lambda-a.s.,        (4.4)
```

which is (4.1).  Conversely (4.1) implies `Q^*f=g` and `Qg=f`, hence
`QQ^*f=f`.

For bounded `f`, Kadison's inequality gives

```text
Q^*(|f|^2)-|Q^*f|^2>=0,                                (4.5)
```

and its integral is

```text
||f||_2^2-||Q^*f||_2^2=<f,(I-QQ^*)f>.                  (4.6)
```

It vanishes exactly on `Fix(QQ^*)`; in the commutative setting this is
exactly equality for both `f^*f` and `ff^*`, hence the multiplicative
domain.  If the fixed `L2` space is nonconstant, bounded truncations inside
the same factor give a nonconstant bounded MD element.  QED.

Consequently a nontrivial fixed space really reaches R-288's hard one-line
endpoint.  In contrast, an approximate top vector only gives

```text
int [Q^*|f_n|^2-|Q^*f_n|^2]
 =<f_n,(I-K)f_n>->0,                                  (4.7)
```

with moving `f_n`.  Qualitative mixing and factor generation are not
uniform over such a sequence.

The spectral theorem gives the ordinary posterior limit

```text
(QQ^*)^j -> E(.|C_det)                  strongly.        (4.8)
```

If `C_det` is trivial, `K^j->0` strongly on `H`.  If `R<1`, then more
sharply

```text
||K^j|H||=R^j.                                           (4.9)
```

Equations (2.7) and (4.9) are fully compatible: an arbitrarily small
bounded operator may have a range whose functions sigma-generate the whole
factor.

---

## 5. What finite graph stages really say

Let

```text
nu_m=(T^(p_1(m)),...,T^(p_s(m)))_*mu                    (5.1)
```

be the remote marginal of `lambda_m`.  It is singular in general and only
converges weakly to `mu^s`.  Define the finite-stage channel on its natural
space,

```text
Q_m:L2(nu_m)->L2(mu),
Q_mF(x)=F(T^(p_1(m))x,...,T^(p_s(m))x).                 (5.2)
```

Since any one remote coordinate determines `x`,

```text
Q_mQ_m^*=I                                             (5.3)
```

exactly.  Hence every finite-stage posterior power is the identity.

This does not imply `QQ^*=I`: the domains `L2(nu_m)` change, their measures
converge only weakly, and conditional disintegration is discontinuous.
The escaping inverse is explicit.  For centered bounded `f` and any remote
role `i`, put

```text
D_(m,i)f(y)=f(T^(-p_i(m))y_i).                          (5.4)
```

Then

```text
D_(m,i)f(Y)=f(X)                         lambda_m-a.s., (5.5)
```

while, as a function in the limiting product remote space,

```text
D_(m,i)f ->0 weakly in L2(mu^s).                        (5.6)
```

The last assertion is ordinary twofold mixing and `|p_i(m)|->infinity`.
Thus graph origin supplies exact norm-one decoders, but only as a moving
weakly-null family.

### 5.1 Fixed partitions expose the singular match

For a finite partition `P={A_b}`, set

```text
W_P(u,v)=sum_b 1_(A_b)(u)1_(A_b)(v)/mu(A_b).            (5.7)
```

Two distinct graph rows `m,l` give the exact compressed reverse-square
coefficient

```text
int int f(x)g(x')
 product_(i=1)^s W_P(T^(p_i(m))x,T^(p_i(l))x')
 dmu(x)dmu(x').                                        (5.8)
```

At fixed `P`, late distinct stages converge to the corresponding
compression of `K`.  Refining `P` makes each `W_P` concentrate on equality
of a complete remote coordinate; its `L-infinity` norm diverges and no
mixing estimate is uniform in `P`.

Literal equality in (5.8) would require

```text
T^(p_i(m))x=T^(p_i(l))x'                 for every i.   (5.9)
```

Hence

```text
x'=T^(p_i(m)-p_i(l))x                    for every i.   (5.10)
```

One common power exists only if all row differences in (5.10) agree.  This
is the R-272 affine-rank-one congruence.  Pairwise separation of each row
does not supply it.

For `K^j`, (5.8) is replaced by `j` successive complete-row matching
kernels and `j+1` anchor variables.  The physical arity and the matching
weights grow.  No cancellation converts them into an unweighted fixed
two-point coefficient.

### 5.2 The two decisive but unproved continuity statements

Either of the following would close the route:

1. pass (5.3) through (0.1), obtaining `QQ^*=I` and a one-line MD;
2. realize (2.3), or a nonzero spectral part of it, as an unweighted
   separated two-coordinate graph limit of `T`.

The first is reverse-posterior continuity across mutually singular moving
remote laws.  The second would make twofold mixing force (2.3) to be
`mu tensor mu`, hence `K=0`, contradicting the retained response.  Neither
is a formal consequence of one common graph sequence.

---

## 6. Ergodicity and origin do not commute

Each `lambda_m` in (0.1) is diagonally ergodic, since it is isomorphic to
`(X,mu,T)`.  Its weak limit need not be ergodic.  If

```text
lambda=int lambda_omega dP(omega),                       (6.1)
```

then every proper marginal of `lambda_omega` is product for almost every
`omega`: the corresponding Cartesian product action is ergodic, so its
product measure is extreme among invariant probabilities.

The same argument does **not** preserve graph origin.  Since the whole
sequence in (0.1) converges to `lambda`, no subsequence can converge to a
proper component `lambda_omega!=lambda`.  An invariant component selector
has no nonconstant pullback on any finite graph row, whose diagonal action
is ergodic.  Approximating the selector by slow windows produces weighted
or conditioned graph measures, not an unweighted off-diagonal cluster.

Therefore:

- if ergodicity of `lambda` is assumed at the outset, it is legitimate and
  no decomposition is needed;
- projecting all roles through a genuine factor of `T` preserves graph
  origin and ergodicity;
- selecting an ergodic component of `lambda`, of its reverse square, or of
  a convex softening does not preserve the marked sequence without a new
  selection theorem.

Ergodicity also does not force `K` to be ergodic as a Markov operator.
`Fix(K)` concerns the common factor of one anchor and one coalition, not
the invariant sigma algebra of the full diagonal joining.  The noisy-parity
stress below has both the full joining and every posterior-chain endpoint
mixing, yet `R<1`.

---

## 7. Exact arbitrary-order strict-radius stress

Let the marginal be the fair Bernoulli shift

```text
(X,mu,T)=({-1,1}^Z,beta,shift).                          (7.1)
```

Take independent fair Bernoulli role processes `Y_1,...,Y_s` and an
independent iid sign process `N` with

```text
E N_0=rho,
0<|rho|<1.                                               (7.2)
```

Set

```text
X_0=N product_(i=1)^s Y_i.                               (7.3)
```

Then every role has law `beta`.  Every proper family of roles is product:
if it includes `X_0` but omits some `Y_i`, that omitted Haar process is a
whole-process one-time pad.  The map

```text
(Y_1,...,Y_s,N) -> (X_0,Y_1,...,Y_s)                     (7.4)
```

is invertible, with inverse `N=X_0 product_iY_i`.  Hence the diagonal
joining system is Bernoulli, in particular mixing and ergodic.  It is not a
convex mixture of invariant branches.

For a nonempty finite `A subset Z`, write

```text
chi_A(x)=product_(t in A)x_t.                             (7.5)
```

The exact channel equations are

```text
Q^*chi_A=rho^|A| product_(i=1)^s chi_A(Y_i),
Kchi_A=rho^(2|A|)chi_A.                                  (7.6)
```

Therefore

```text
r_sp(K|H)=||K|H||=rho^2<1,
Fix(K|H)=0.                                              (7.7)
```

The eigenvalue `rho^2` occurs on all translated singleton characters and
has infinite multiplicity.  Thus

```text
||K||_ess=||K||=rho^2,                                  (7.8)
```

exactly saturating Proposition 3.1 at a strict radius.

The conditional kernel map is injective: all Walsh coefficients in (7.6)
are nonzero.  Consequently its minimal sufficient response factor is the
full Bernoulli factor, and every `K^jL-infinity` generates it.  If one
instead performs the R-292 threshold-minimal factor reduction at any
positive retained threshold, the projected joining remains a mixing
ergodic proper-product same-marginal joining, while compression cannot
increase `||C||`.  More explicitly, for one homogeneous invariant factor
`B` with conditional expectation `E_B`, its response is

```text
C_B=E_B C(E_B^(tensor s)),                              (7.8a)
```

so `||C_B||<=|rho|`; its posterior radius is still at most
`rho^2<1` and is nonzero by the retained threshold.  Thus threshold
minimality itself does not harden the spectrum.

The reverse square is also explicit.  A posterior move sends

```text
x -> xE,                                                 (7.9)
```

where `E` is iid with `E E_0=rho^2`.  Its `j`-th power has iid multiplier
mean `rho^(2j)`.  Every endpoint joining is Bernoulli and mixing.  Hence
adding ergodicity of all posterior powers would not change (7.7).

This model satisfies proper product, diagonal invariance, symmetry after
role symmetrization, minimal sufficiency, threshold reduction, full
ergodicity, strict radius, and infinite top multiplicity.  Its one missing
tag is (0.1): the Bernoulli marginal mixes of all orders, so this nonproduct
joining cannot be its separated off-diagonal cluster.

### 7.1 Zero-relative-entropy strengthening

Let `(Z,nu,R_Z)` be a nontrivial mixing zero-entropy system.  Choose a sign
observable `n` with

```text
0<|int n dnu|<1                                        (7.10)
```

and so that no nonempty finite product
`product_(t in A)n o R_Z^t` is almost surely constant.  Such an `n` exists:
in the complete metric space of sign observables, each relation

```text
product_(t in A)n o R_Z^t=c,             c in {-1,1},       (7.10a)
```

is closed and nowhere dense.  Closedness follows from convergence in
measure.  To destroy one relation inside an arbitrary neighborhood, choose
a positive set `B` so small that its translates by the finite difference
set `A-A` are disjoint (a finite Rokhlin-tower argument), and flip `n` on
`B`.  On each `R_Z^(-t)B`, exactly one factor in (7.10a) changes.  Baire's
theorem avoids all countably many pairs `(A,c)`, and intersecting with the
open set `0<|int n|<1` gives the stated choice.  Put

```text
N_t(z)=n(R_Z^t z)                                      (7.11)
```

in (7.3).  The same one-time-pad proof gives all proper role-process
marginals product and all role marginals equal to the fair Bernoulli shift.
The joining system is isomorphic to

```text
beta^s times (Z,nu,R_Z),                               (7.12)
```

so it is mixing and ergodic.  Over the displayed remote coalition it has
relative entropy zero and is relatively mixing.

For every finite `A`,

```text
Q^*chi_A=hat(nu)(A) product_i chi_A(Y_i),
Kchi_A=|hat(nu)(A)|^2chi_A,                            (7.13)
```

where

```text
hat(nu)(A)=int product_(t in A)n(R_Z^t z)dnu(z).        (7.14)
```

Every individual nonconstant eigenvalue in (7.13) is strictly below one,
so the one-line fixed algebra is trivial, while the singleton response is
nonzero.  The supremum over growing `A` need not be uniformly below one;
zero entropy supplies no spectral gap for these moving parity characters.
This is the sharp zero-relative-entropy stress, not a total-zero-entropy
marginal example.

### 7.2 Why a total-zero-entropy PI stress cannot be silently inserted

If `T` is a nontrivial mixing zero-entropy automorphism and `eta` is an
ergodic nonproduct proper-product self-joining, then `eta` is already a
nontrivial PI self-joining of a weakly mixing zero-entropy system.  Producing
such an unconditional example is the zero-entropy PID problem.  It cannot
be obtained by placing a Haar/parity operation on an arbitrary Lebesgue
realization: equivariance with `T` is an additional equation, and an
ergodic compact-group automorphism would have positive entropy.

Likewise,

```text
c eta+(1-c)mu^r                                         (7.15)
```

has a soft strict posterior only because it has two invariant components.
Taking an ergodic component returns one of the original components and
does not preserve any claimed graph sequence.  Thus (7.15) is expressly
excluded from the stress ledger.

If a hypothetical least-order failure has already been localized to its
Pinsker factor, then it conditionally supplies a zero-entropy PI joining;
that is part of the contradiction hypothesis, not an independent model
against hardening.  No strict-radius conclusion follows from that
localization.

---

## 8. Comparison with predecessor routes

1. **R-018.**  The noisy-parity construction above is the arbitrary-order
   ergodic extreme PI stress from the FZ audit, now with the exact posterior
   spectral radius and all posterior endpoint joinings recorded.  FZ
   relative weak mixing and ergodicity do not harden `K`.
2. **R-211.**  Equations (2.1)--(2.7) retain its posterior-chain and factor-
   generation theorems.  The new point is the full spectral-band statement
   (3.3)--(3.4), combined with a strict-radius saturation.
3. **R-253.**  Complete-slab recursion conserves the base posterior.  The
   nonergodic convex softening used there is not reused; Section 7 separates
   an honest ergodic positive-entropy strict model, an honest zero-relative-
   entropy model, and the unavailable total-zero-entropy frontier.
4. **R-258.**  Forward common-anchor powers have graph origin; the reverse
   anchor square has the desired lower arity but no unweighted provenance.
   Sections 2 and 5 give the exact spectral-power version of that directional
   mismatch.
5. **R-272.**  The equality system (5.9)--(5.10) is its product-power
   affine-rank-one obstruction.  More posterior powers add complete-row
   matches rather than repair that exponent table.
6. **R-288.**  Proposition 4.1 verifies the hard endpoint exactly: a fixed
   vector is a one-line MD element.  What fails is the proposed passage from
   near-top spectrum or infinite replica recovery to that fixed vector.
7. **R-292.**  Threshold-minimal factor circuits constrain joins of typed
   factors but not the singular values of the external response channel.
   Threshold-minimal projection of noisy parity retains strict radius.
8. **R-359.**  Compact relative modules would offer attainment, but the
   top-band spaces here are infinite-dimensional and lie in the relative-
   weak-mixing side.  Pinsker localization does not make spectral cuts
   multiplicative.
9. **R-366.**  Its essential-norm theorem is used at full strength in
   Proposition 3.1.  Infinite near-top multiplicity is exact positive
   information, but (7.8) shows it is compatible with an arbitrary strict
   soft endpoint.

---

## 9. Exact frontier and reopen criterion

### Strongest proved statement

For every nonzero pure-top posterior of a mixing marginal,

```text
r_sp(K)=||K||=||K||_ess>0,                              (9.1)
```

and every upper spectral band is infinite-dimensional.  A fixed vector is
equivalent, with no loss, to a bounded deterministic common factor and to a
one-line multiplicative-domain element.  Every finite posterior power has
the explicit chain law (2.1) and sigma-generates the entire response factor.

### Exact unresolved origin statement

One needs at least one of:

```text
(A) continuity of Q_mQ_m^*=I through the moving laws nu_m;
(B) an unweighted two-coordinate graph realization of theta_1;
(C) a fixed-observable nonzero spectral cut of theta_1 with the same
    realization;
(D) a compactness/attainment theorem for the moving exact decoders D_(m,i)
    using a new same-sequence identity.                              (9.2)
```

Statement (A) forces the hard endpoint.  Statements (B)--(C) contradict
twofold mixing.  Statement (D) must do more than invoke bounded functional
calculus or top-band multiplicity, since both are saturated by (7.6)--(7.8).

### Reopen criterion

Reopen posterior hardening only with an identity that matches two complete
remote graph rows without the refining weight (5.7), or with a uniform
estimate that makes the inverse family (5.4) precompact in one fixed remote
`L2` space.  Further powers of `K`, spectral projections, ergodic
decomposition, threshold minimization, or replica count do not supply that
identity.

---

## 10. Quantifier and circularity audit

1. All times in (0.1)--(0.2) are arbitrary signed integers.  Normalizing
   the anchor uses one common row translation; no positive cone is assumed.
2. Every forward-replica number and every posterior power is fixed before
   graph stages are sent to infinity.
3. Formula (2.1) is a joining-kernel identity after the limit.  It is not
   called an off-diagonal graph law.
4. Formula (5.3) lives on `L2(nu_m)`, not on the limiting
   `L2(mu^s)`.  No varying-domain identity is passed through weak
   convergence.
5. Spectral radius one is never identified with a fixed vector.  Spectral
   cuts are not called factors or Markov maps.
6. Approximate MD vectors in (3.8) are moving bounded tests and are never
   inserted into qualitative mixing.
7. Proper marginals survive ergodic decomposition; unweighted graph origin
   is explicitly not asserted to survive it.
8. The iid noisy-parity stress is an ergodic mixing same-marginal joining,
   not an off-diagonal cluster.  Its entropy is positive.  The
   zero-relative-entropy stress is not mislabeled as total zero entropy.
9. The total-zero-entropy PI construction is not assumed: using it as a
   stress would import a theorem-strength existence problem.
10. All channel and one-time-pad calculations hold for every finite
    `r=s+1>=3`; no order-three induction is hidden.

**Status.**  Posterior spectral hardening stops before radius one.  Genuine
graph origin gives moving exact inverses and honest forward stars, whereas
`K=CC^*` uses reverse complete-row matches.  Mixing forces infinite
near-top multiplicity but supplies neither a top value of one nor
attainment.  The missing statement is an unweighted reverse-origin or
varying-domain continuity theorem, not another power, spectral cut, or
ergodicity argument.
