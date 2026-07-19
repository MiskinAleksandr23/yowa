# R-668: common-orbit Stein pairs and the diagonal Dirichlet obstruction

## 0. Operation and status

Fix an invertible probability-preserving transformation `T` of a standard
probability space.  For an arbitrary finite arity `r`, fixed measurable
readers `f_i:X->E_i` into standard-Borel spaces, and an arbitrary signed
integer row

```text
n_m=(n_(1,m),...,n_(r,m)),
```

put

```text
W_m(x)=(f_i(T^(n_(i,m))x))_(i<=r),
nu_m=(W_m)_*mu.                                     (0.1)
```

The new operation is the Stein exchangeable pair obtained by moving the
**common orbit source**, rather than resampling roles.  Let `eps` be an
independent fair sign and set

```text
W_m'=W_m(T^eps x).                                  (0.2)
```

This construction is literal for one scalar `T`, is valid for negative
times, needs no separation or limiting argument, and keeps the entire row
shape fixed because every time is shifted by the same amount.

When correlations are formed below, the readers are bounded, real, and
centered.  The verdict has two exact parts.

1. The pair gives a reversible conditional kernel and an exact
   carré-du-champ identity on every finite row law.
2. Neither a Poincare gap nor the Stein identity by itself controls the
   desired top **mean**.  Moreover the common `Z` shift has no uniform gap,
   even in a Bernoulli automorphism.  A long-common-shift repair with one
   fixed symmetric law has the same low-frequency obstruction.

The only target-sufficient repair would be an origin-sensitive
mean-to-proper-drift identity for the special top-response sector.  No such
identity follows from the operation; Section 7 records its exact conditional
form and explains why quotienting diagonal invariants cannot supply it.

## 1. The exact standard-Borel row kernel

Let `E=product_i E_i`.  Define a probability measure on `E times E` by

```text
pi_m
 =1/2 (W_m,W_m o T)_*mu
  +1/2 (W_m,W_m o T^(-1))_*mu.                      (1.1)
```

Changing variables by `T` in the first summand and by `T^(-1)` in the
second proves that `pi_m` is invariant under swapping its two coordinates.
Both marginals are `nu_m`.  Standard-Borel disintegration therefore gives
a Markov kernel `K_m`, unique `nu_m`-almost everywhere, such that

```text
pi_m(dw,dw')=nu_m(dw)K_m(w,dw').                   (1.2)
```

The symmetry of `pi_m` says exactly that `K_m` is reversible on
`L2(nu_m)`.  For bounded real `F,G` one has

```text
<F,(I-K_m)G>_(nu_m)
 =1/2 E[(F(W_m')-F(W_m))(G(W_m')-G(W_m))].          (1.3)
```

In particular

```text
E_m(F,F):=<F,(I-K_m)F>
          =1/2 E[(F(W_m')-F(W_m))^2]>=0.            (1.4)
```

If `U h=h o T` and `J_mF=F o W_m`, then the same identity is the exact
compression formula

```text
K_m=J_m^* A J_m,
A=(U+U^(-1))/2.                                    (1.5)
```

Thus (1.3) is genuinely tied to the one-source diagonal orbit motion.

## 2. First false inference: a gap does not kill the top mean

Suppose a least-failed order-`r` row is tested by fixed bounded centered
real readers.  On `E=product_i R`, put `Phi(w)=product_i w_i`, so that

```text
Phi(W_m(x))=product_i f_i(T^(n_(i,m))x),
rho_m=E Phi(W_m).                                   (2.1)
```

A Poincare inequality for `K_m` has the form

```text
Var_(nu_m)(F)<=gamma^(-1) E_m(F,F).                 (2.2)
```

It controls `F-EF`, while the desired defect is precisely `E Phi(W_m)`.
Constants have zero Dirichlet energy, and applying (2.2) to `Phi` leaves
`rho_m` untouched.  Consequently the implication

```text
uniform sectoral Poincare gap  =>  rho_m->0          (2.3)
```

is false unless one first proves a separate identity expressing `rho_m`
as a proper-role drift or carré-du-champ pairing.

The literal one-step energy also stays at full arity.  Expanding (1.4)
gives

```text
E_m(Phi,Phi)
 =E Phi(W_m)^2
  -E product_i[(f_i f_i o T)(T^(n_(i,m))x)].        (2.4)
```

The second term is another order-`r` correlation along the same signed row,
now with fixed paired readers `f_i(f_i o T)`.  Formula (2.4) is exact but is
not an order descent.

## 3. Exact Bernoulli no-gap stress

Let `T` be the two-sided fair Bernoulli shift, let `xi_k(x)=x_k`, and put

```text
H_N=N^(-1/2)sum_(k=0)^(N-1)xi_k.                   (3.1)
```

Then `EH_N=0`, `||H_N||_2=1`, and independence gives

```text
<H_N,U H_N>=(N-1)/N,
<H_N,(I-A)H_N>=1/N.                                (3.2)
```

Equivalently, the exchangeable pair `(H_N(x),H_N(T^eps x))` has

```text
1/2 E[(H_N(T^eps x)-H_N(x))^2]=1/N.                (3.3)
```

Thus even an all-orders-mixing Bernoulli automorphism has no positive
Poincare gap for the common-orbit walk.  This stress uses moving block
statistics `H_N`; it does not claim that one fixed finite-arity row response
has vanishing energy.

## 4. Every fixed long-common-shift law still has zero gap

Let `q` be one fixed symmetric probability law on `Z`, choose `K~q`
independently, and replace (0.2) by `W_m'=W_m(T^Kx)`.  The pair remains
exchangeable and

```text
A_q=sum_(k in Z)q(k)U^k,
E_(m,q)(F,F)=<J_mF,(I-A_q)J_mF>.                   (4.1)
```

For the Bernoulli block (3.1), the overlap count is exact:

```text
<H_N,U^kH_N>=(N-|k|)_+/N.                           (4.2)
```

Consequently

```text
<H_N,(I-A_q)H_N>
 =sum_k q(k) min(1,|k|/N) ->0.                     (4.3)
```

The convergence follows by dominated convergence and requires no moment of
`q`.  If `sum q(k)|k|<infinity`, the explicit upper bound is
`E|K|/N`.  Hence no single fixed symmetric long-shift law supplies a
Poincare gap, even on a Bernoulli automorphism.

Allowing `q=q_m` to escape with the row can defeat the particular test
`H_N`, but then the Stein kernel itself moves with `m`; more importantly,
the mean obstruction in Section 2 remains unchanged.

## 5. State-dependent stopping and the orbit-kernel no-gap theorem

A state-dependent orbit proposal has the form

```text
Lh(x)=sum_(k in Z)a(x,k)h(T^k x),
a(x,k)>=0,                 sum_k a(x,k)=1.          (5.1)
```

For a free action, reversibility with respect to `mu` is equivalent to the
exact
edge balance

```text
a(x,k)=a(T^k x,-k)                                 (5.2)
```

almost everywhere.  After observing `W_m`, exchangeability of the row pair
is equivalent to the (possibly weaker) row-level identity
`nu_m(dw)Q_m(w,dw')=nu_m(dw')Q_m(w',dw)`.  An arbitrary stopping rule
depending on the current row need not satisfy either relevant
detailed-balance identity, so exchangeability cannot be inferred from
stationarity alone.

Even after a Metropolis or conductance repair, no **fixed** orbit-supported
reversible kernel has a spectral gap.

### Proposition 5.1 (fixed orbit kernels have zero Poincare gap)

Let `T` be aperiodic and let `L` be a reversible Markov operator of the
form (5.1).  Then

```text
inf_(h perpendicular 1) <h,(I-L)h>/||h||_2^2=0.   (5.3)
```

**Proof.**  Given `eta>0`, choose `R` so that

```text
int sum_(|k|>R)a(x,k)dmu(x)<eta.                    (5.4)
```

Take a Rokhlin tower of height `H` covering more than `1-eta` of the space,
where `H` is so large that `R(R+1)/H<eta`, and let `A` be the union of its
first `floor(H/2)` levels.  For `|k|<=R`,

```text
mu(A triangle T^(-k)A)<=2|k| mu(B),                (5.5)
```

where `B` is the tower base.  Since `a(x,k)<=1`, applying the Dirichlet form
to `1_A-mu(A)` bounds the bounded-jump contribution by
`sum_(|k|<=R)|k|mu(B)<=R(R+1)/H<eta`, and the tail is
at most `eta/2` before normalizing.  Since

```text
(1-eta)floor(H/2)/H < mu(A) <= 1/2,                (5.6)
```

we may choose `H` still larger so that `1/H<eta`; then `mu(A)->1/2` and
its variance tends to `1/4` as `eta->0`, whereas the Dirichlet energy is
less than `3eta/2`.  Thus the normalized Rayleigh quotient is `O(eta)`.
Letting `eta` decrease to zero proves (5.3).  QED.

This proposition concerns the fixed operator on `L2(mu)`.  A finite row
compression `K_m` can have a positive, even maximal, gap.  The next example
shows why that still does not touch the top mean.

## 6. A Bernoulli graph catalogue with gap one and nonzero top mean

Fix `r>=3`, `|rho|<=1`, and any prescribed distinct signed integers
`b_1,...,b_r`.  Let the Bernoulli symbol be a sign vector with law

```text
lambda_rho(z)=2^(-r)(1+rho product_i z_i),          (6.1)
```

take iid symbols over `Z`, and use the shift convention
`(Tx)_k=x_(k+1)`.  Define fixed readers for this catalogue by

```text
f_i(x)=x_(-b_i)^(i).                                (6.2)
```

Then

```text
W=(f_i o T^(b_i))_i=(x_0^(i))_i ~lambda_rho.       (6.3)
```

The common-shift neighbor is the symbol at site `eps`, independent of the
site-zero symbol.  Therefore the conditional Stein kernel is complete
refresh:

```text
K F=int F dlambda_rho,
gap(K|L2_0(lambda_rho))=1,                          (6.4)
```

while

```text
int product_i z_i dlambda_rho=rho.                 (6.5)
```

This includes hard parity.  It is a literal finite graph catalogue inside
one all-orders-mixing Bernoulli automorphism, for arbitrary signed tuple and
every finite arity.  The readers encode that one tuple, so it is not a
persistent row with one fixed reader catalogue.  It proves the exact logical
point: even maximal sectoral gap plus one-`T` graph origin does not annihilate
the top expectation.

## 7. Fredholm obstruction and the strongest valid conditional descent

For every reversible Markov kernel,

```text
int (I-K_m)G dnu_m=0.                               (7.1)
```

Thus the Poisson equation

```text
(I-K_m)G_m=Phi                                      (7.2)
```

has no solution whenever `rho_m=int Phi dnu_m` is nonzero.  A spectral
gap solves only

```text
(I-K_m)G_m=Phi-rho_m.                               (7.3)
```

and therefore removes exactly the scalar one is trying to estimate.  This
is the precise Fredholm form of the mean objection.

There is a correct conditional theorem.  Suppose `T` mixes at every order
below `r`, the signed row is pairwise separated, and one can prove an exact
decomposition

```text
Phi=(I-K_m)G_m+R_m,                                 (7.4)
```

Here `G_m` is integrable, and the required quantifiers on the proper-role
remainder are the following exact ones:

```text
R_m(w)=sum_(ell=1)^L c_(ell,m)
             product_(i in J_ell) h_(ell,i)(w_i),
1<=|J_ell|<r,       sup_(ell,m)|c_(ell,m)|<infinity. (7.5)
```

The integer `L`, the proper subsets `J_ell`, and the fixed bounded functions
`h_(ell,i):R->R` are all independent of `m`, and each function is centered
in its fixed coordinate marginal:
`int h_(ell,i)(f_i(x))dmu(x)=0`.  Only the coefficients `c_(ell,m)` may
vary with `m`, subject to the displayed uniform bound.  Integrating (7.4),
applying lower-order mixing separately to the finitely many terms in (7.5),
and then using the uniform coefficient bound gives

```text
rho_m=int R_m dnu_m ->0.                            (7.6)
```

This covers arbitrary signed rows and every fixed finite arity, with
ordinary full-sequence convergence.  However, (7.1) shows that constructing
the proper-role source `R_m` is the entire descent: its expectation already
equals `rho_m`.  Neither exchangeability, a gap, a long fixed shift, nor
state-dependent detailed balance supplies (7.4).

Quotienting diagonal invariants does not repair this.  The constancy claim
used here is strictly finite-`m`: diagonal invariants are constant for each
finite graph law `Lambda_m` and its genuine observed orbit factor.  On the
one-time observed law, (1.4) likewise gives
`ker(I-K_m)=constants`, so its invariant quotient is precisely the centered
space on which (7.3) lives.  The missing top mean has already been quotiented
out.  No ergodicity claim is made here for a weak cluster law; Section 8
separates that issue explicitly.

By the usual finite multilinear centering expansion, proving (7.6) for all
fixed bounded centered readers proves the corresponding raw event
factorization.  Thus, if (7.4) were available at each least failed `r`,
ordinary induction beginning with twofold mixing would give every finite
mixing order, with no rate and no sign restriction.

## 8. Cluster action and theorem-strength classification

At the level of graph joinings,

```text
Lambda_m=(T^(n_(1,m)),...,T^(n_(r,m)))_*mu          (8.1)
```

Write `Gamma_m(x)=(T^(n_(i,m))x)_(i<=r)`.  The exact intertwining identity

```text
Gamma_m o T=(T^(times r)) o Gamma_m                (8.2)
```

shows that `(X^r,Lambda_m,T^(times r))` is a factor of the ergodic source
`(X,mu,T)`.  Hence it is ergodic for every fixed `m`.  The factor generated
by all diagonal translates of the coordinate observation
`Psi(x_1,...,x_r)=(f_i(x_i))_i` is also ergodic and has one-time marginal
`nu_m`.  Equivalently, if `F in ker(I-K_m)`, (1.4) makes
`F(W_m)o T=F(W_m)` almost surely, so source ergodicity makes `F` constant.
These are the finite-graph and observed-factor constancy statements used in
Section 7.

Every weak cluster point of `Lambda_m` retains diagonal invariance, but it
may be nonergodic: weak limits of ergodic invariant laws need not be
ergodic.  No cluster-point ergodicity is asserted or used anywhere in this
report.  Equations (1.3)--(1.5) and the Fredholm obstruction are exact at
each finite `m`; the cluster law is mentioned only to record the surviving
one-source invariance.  That invariance leaves invariant-measure
expectations untouched.

The first false inference is therefore

```text
one-T exchangeable common-shift pair + sectoral gap
       => vanishing top expectation.                (8.3)
```

The Bernoulli catalogue (6.1)--(6.5) refutes it with gap one.  The first
potential repair, the proper-source decomposition (7.4), is target-sufficient
and, at the level of its integrated conclusion, theorem-strength.  R-668
therefore supplies a new exact origin identity and closes the Stein/Poincare,
fixed-long-shift, state-dependent fixed-kernel, and diagonal-quotient routes,
but does not prove unrestricted multiple mixing.

No subsequence limit is substituted for an ordinary row limit, and no
positive-time ordering is used.

## 9. Verification

The exact rational ledger checks finite-cycle exchangeability and the
carré-du-champ identity, stationary nonreversible motion, vanishing tower
and Bernoulli-block Rayleigh quotients, fixed symmetric long shifts, the
constant-mean obstruction, pure-top Bernoulli laws with refresh gap one,
signed-role alignment, and the audited remainder/cluster quantifier guards.

```text
$ python verify_r668_independent_mechanism.py
R-668 exchangeable-pair, Dirichlet, no-gap, and mean ledgers passed

$ python -m py_compile verify_r668_independent_mechanism.py
[exit 0]

$ git diff --check -- independent_mechanism_r668.md verify_r668_independent_mechanism.py
[exit 0]
```

Checker SHA-256:
`2a71ca61921f2e0c97bacdb28a73dd06c2203e5a5cb5b2997f6c3275e785d6fc`.
