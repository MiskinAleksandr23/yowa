# R-155: iterated response entropy and the plateau balance

## 0. Scope and outcome

Let `A={-1,1}`, let `sigma` be the shift on `A^Z`, and let `mu_0` be the
stationary name law of the homogeneous sign produced in R-141.  For a
binary Laurent polynomial `p`, write `Phi_p` for the cellular parity map

```text
(Phi_p x)_t=product_(a in supp(p)) x_(t+a).             (0.1)
```

R-148 associates to a separated `r`-term row sequence `(p_m)` a local
weak response

```text
mu_1=lim_m (Phi_(p_m))_*mu_0.                          (0.2)
```

This note iterates (0.2), keeping separate the facts which hold for every
cellular local limit from the stronger proper-product facts supplied by an
ordered off-diagonal construction.  Put `h_d=h(mu_d)`.

The exact entropy ledger is as follows.

1. Every nonzero one-dimensional binary cellular filter is onto and
   finite-to-one.  Its kernel has `2^D` points, where `D` is its normalized
   span, and it has zero relative entropy for every invariant input law.
   Consequently every response chain satisfies

   ```text
   h_(d+1)>=h_d,       sum_d(h_(d+1)-h_d)<=1-h_0.       (0.3)
   ```

2. If the response comes with the proper-product `r`-row process joining
   `Lambda_d`, and `Z` is its coordinatewise top parity, then for every
   block length `N`

   ```text
   I(Z_N; first r-1 row blocks)
    -D((Lambda_d)_N || (mu_d)_N^tensor r)
       =H_(mu_(d+1))(N)-H_(mu_d)(N).                   (0.4)
   ```

   At the rate level, entropy plateau says only that two nonnegative
   information rates are equal.  It does not make either one zero.
   Shearer's inequality gives the useful sharp bounds

   ```text
   h_d<=h_(d+1)<=h(Lambda_d)<=r h_d.                   (0.5)
   ```

   In particular, if `h_0=0`, every iterated response state and every row
   joining has entropy exactly zero.  Thus the entire entropy tower is
   already on a perfect plateau; all of it lies in the Pinsker sector.
3. Vanishing increments do not imply strong convergence, a deterministic
   graph limit, a fixed Laurent character, or contraction of the scalar
   top coefficient.  There are exact Bernoulli cellular graph limits with
   constant entropy whose deterministic graphs converge to the product
   joining.  There are also iid-in-time proper-product response joinings
   with a constant small nonzero response mean and exact entropy plateau
   at every depth.  The latter fail only the one-fixed-source graph origin.
4. To transfer a response coefficient to a binomial `p_mq_m=1+u^L`, a
   coupling error `epsilon_m` must satisfy

   ```text
   wt(q_m) epsilon_m ->0.                              (0.6)
   ```

   Entropy convergence gives neither such a coupling nor this weighted
   rate.  Certificate weights can grow arbitrarily faster than the
   summable entropy increments.

Thus response entropy supplies an exact localization and accounting
device, but no order lowering.  A closing plateau theorem would have to be
specific to the infinite cellular graphs of one fixed mixing generator.
It cannot be an equality case of upper semicontinuity, Shearer, Pinsker,
or the response interval alone.

All entropy and relative entropy below are in bits.

---

## 1. Cellular factors and the monotone response chain

Normalize a nonzero Laurent polynomial by a monomial so that

```text
p=1+sum_(j=1)^(D-1)c_j u^j+u^D.                       (1.1)
```

The endpoint coefficients are one because the field is binary.

### Lemma 1.1 (exact fibers and zero relative entropy)

The map `Phi_p:A^Z->A^Z` is onto and every fiber has exactly `2^D`
points.  For every shift-invariant probability `theta`, if
`theta_p=(Phi_p)_*theta`, then

```text
h(theta_p)=h(theta),
h_theta(sigma | Phi_p^(-1)B)=0.                       (1.2)
```

#### Proof

Use additive `F_2` coordinates.  Once `D` consecutive input bits and the
whole output are prescribed, the recurrence `p*x=y` determines the input
uniquely in both directions.  Conversely every choice of the `D` initial
bits extends in both directions, so every fiber has `2^D` points.  This
also proves surjectivity.  Equivalently, the dual map is multiplication by
the nonzero polynomial `p` in the Laurent domain and is injective.

For an input block of length `N+D`, the corresponding output block of
length `N`, together with at most `D` initial bits, determines the input
block.  Thus the conditional block entropy is at most `D`, independently
of `N`.  Its rate is zero.  The Abramov--Rokhlin entropy formula, or the two
elementary block inequalities in the preceding sentence, gives (1.2).
QED.

The number `D` depends on the row.  Pairwise separation forces these spans
to escape, so Lemma 1.1 contains no uniform finite-fiber estimate along a
response sequence.

Choose subsequences successively so that, at every fixed depth,

```text
mu_(d+1)=lim_j (Phi_(p_(m_j^d)))_*mu_d                (1.3)
```

exists locally weakly.  Compactness of stationary binary laws and a
countable diagonal extraction suffice.  The different depths may use
nested subsequences; no interchange of two ordinary limits is asserted.

### Proposition 1.2 (monotonicity and vanishing increments)

Every chain (1.3) satisfies

```text
0<=h_d<=h_(d+1)<=1.                                   (1.4)
```

Consequently, with `Delta_d=h_(d+1)-h_d`,

```text
sum_(d>=0) Delta_d<=1-h_0,       Delta_d->0.           (1.5)
```

#### Proof

Lemma 1.1 gives

```text
h((Phi_(p_(m_j^d)))_*mu_d)=h_d                       (1.6)
```

for every `j`.  Entropy is upper semicontinuous on the finite-alphabet
full shift, so

```text
h_(d+1)>=limsup_j h((Phi_(p_(m_j^d)))_*mu_d)=h_d.      (1.7)
```

The upper bound is the logarithm of the binary alphabet.  Telescoping
proves (1.5).  QED.

The direction in (1.7) is important.  Entropy can be created in a local
limit because constraints and finite inverse data escape to infinity.
The finite cellular factors themselves never increase entropy.

### Example 1.3 (the sign of semicontinuity is sharp)

Let `w_N` be a binary de Bruijn cycle of order `N`, and let `theta_N` be
the uniform measure on the finite shift orbit of the periodic repetition
of `w_N`.  Then `theta_N` is an ergodic periodic measure and

```text
h(theta_N)=0.                                          (1.8)
```

Every binary word of length `L<=N` occurs in the cycle with frequency
`2^(-L)`.  Therefore

```text
theta_N -> beta_(1/2) locally weakly,
h(beta_(1/2))=1.                                       (1.9)
```

Thus upper semicontinuity here is exactly

```text
limsup_N h(theta_N)=0 <=1=h(beta_(1/2));               (1.10)
```

the limit may gain a full bit of entropy.  The same example can be written
without de Bruijn terminology by mixing uniformly over all `N`-periodic
words and a uniform phase; the measures are then nonergodic but every
fixed window of length at most `N` is exactly fair iid.

Corollary 2.2 below does not contradict this example.  Its zero-entropy
conclusion uses the additional full-process proper-product row joining and
Shearer's inequality.  An arbitrary local limit of zero-entropy cellular
images can have positive entropy.

---

## 2. The proper-product row joining and the exact information balance

Suppose one response step is obtained together with a stationary
`r`-row joining `Lambda` such that

```text
(X^i:i in J) has law mu^tensor J
for every proper J subset {0,...,r-1}.                 (2.1)
```

This is the full-process version of the proper-moment conclusion in
R-148.  Put

```text
Z_t=product_(i=0)^(r-1) X_t^i,        Law(Z)=nu.       (2.2)
```

For `I_N={0,...,N-1}`, abbreviate the corresponding block entropies by
`H_mu(N),H_nu(N),H_Lambda(N)`.

### Proposition 2.1 (block balance)

Define

```text
TC_N=D((Lambda)_(I_N) || (mu_(I_N))^tensor r)
    =r H_mu(N)-H_Lambda(N),                            (2.3)

MI_N=I(Z_(I_N);X^0_(I_N),...,X^(r-2)_(I_N)).          (2.4)
```

Then

```text
MI_N-TC_N=H_nu(N)-H_mu(N).                             (2.5)
```

Moreover

```text
H_Lambda(N)
 =(r-1)H_mu(N)
   +H(Z_(I_N)|X^0_(I_N),...,X^(r-2)_(I_N)),            (2.6)
H_Lambda(N)<=r H_mu(N).                                (2.7)
```

#### Proof

Every one-role marginal is `mu`, so the standard total-correlation
identity gives (2.3).  By (2.1), the first `r-1` row blocks have product
law and entropy `(r-1)H_mu(N)`.  The coordinatewise map

```text
(X^0,...,X^(r-1))
 <->(X^0,...,X^(r-2),Z)                               (2.8)
```

is a bijection.  This proves (2.6).  Expanding (2.4) with (2.6) gives

```text
MI_N=H_nu(N)+(r-1)H_mu(N)-H_Lambda(N).                 (2.9)
```

Subtract (2.3) to obtain (2.5).

For (2.7), apply Shearer's inequality to the `r` row blocks and the `r`
subsets which omit one row.  Every row occurs `r-1` times, while every
omitted-row marginal has entropy `(r-1)H_mu(N)` by (2.1).  Hence

```text
(r-1)H_Lambda(N)
 <=r(r-1)H_mu(N).                                     (2.10)
```

QED.

Divide by `N`.  All entropy rates exist, and therefore the limits

```text
tau=lim_N TC_N/N=r h(mu)-h(Lambda),
iota=lim_N MI_N/N=h(nu)+(r-1)h(mu)-h(Lambda)           (2.11)
```

exist and are nonnegative.  Thus

```text
h(nu)-h(mu)=iota-tau.                                  (2.12)
```

Combining Proposition 1.2 and (2.7), for an actual cellular response,

```text
h(mu)<=h(nu)<=h(Lambda)<=r h(mu).                      (2.13)
```

The central equality-case warning is now exact:

```text
h(nu)=h(mu)  implies iota=tau,
not iota=tau=0.                                       (2.14)
```

Even `tau=0` is only zero *rate* total correlation.  It does not say that
`Lambda` is the product joining; a zero-entropy common factor can carry a
positive finite-block defect.

### Corollary 2.2 (zero entropy is an exact plateau)

If `h(mu)=0`, then

```text
h(Lambda)=h(nu)=0.                                    (2.15)
```

Hence a proper-product iterated response chain beginning at entropy zero
has `h_d=0` at every depth.

#### Proof

Equation (2.7) gives `h(Lambda)=0`; `nu` is a factor of `Lambda`.  Apply
this at every depth.  QED.

This is particularly relevant after Pinsker localization of a least-order
defect.  Entropy iteration cannot squeeze a soft coefficient there: the
entire response hierarchy is already Pinsker measurable.

---

## 3. One-site response intervals and scalar noncontraction

Let

```text
a=E_mu X_0,              b=E_nu Z_0.                  (3.1)
```

Proper-productness determines the one-site row law exactly:

```text
P_(a,b)(x)
 =2^(-r)[product_i(1+a x_i)+(b-a^r)product_i x_i].    (3.2)
```

Its nonnegativity is precisely the R-148 response interval.  Let

```text
hb(a)=H_2((1+a)/2),       cb(a)=1-hb(a).               (3.3)
```

The following consequences are immediate but useful for auditing a
purported contraction.

### Proposition 3.1 (one-site and rate inequalities)

For a cellular proper-product response,

```text
h(mu)<=h(nu)<=hb(b),                                  (3.4)
cb(b)<=1-h(mu).                                       (3.5)
```

At one site,

```text
TC_1=D(P_(a,b)||Bern(a)^tensor r)
    >=D(Bern(b)||Bern(a^r)),                           (3.6)
MI_1-TC_1=hb(b)-hb(a).                                (3.7)
```

If `a=0`, then

```text
TC_1=cb(b),             MI_1=0.                        (3.8)
```

#### Proof

The entropy rate of a binary process is at most its one-site entropy,
which gives (3.4); (3.5) is the same inequality rearranged.  Formula (3.6)
is data processing for the parity map, under which `P_(a,b)` and the
product reference have parity means `b` and `a^r`.  Formula (3.7) is
(2.5) at `N=1`.  When `a=0`, (3.2) is uniform within each parity class;
the parity is a sufficient statistic for the likelihood ratio, giving
equality in (3.6), while it is independent of the first `r-1` signs.  This
proves (3.8).  QED.

For the original centered defect, (3.5) yields the genuine restriction

```text
h(mu_0)<=h(mu_1)<=hb(rho)<1.                           (3.9)
```

It is an entropy localization, not an order reduction.

### Proposition 3.2 (an exact soft plateau response chain)

For every `r>=3` and every

```text
0<a<=2^(-r),                                           (3.10)
```

the law `P_(a,a)` in (3.2) is strictly positive.  Taking this law
independently at every ordinary time gives a Bernoulli `r`-row joining
whose every proper process marginal is a product of iid signs of mean
`a`, while its parity process is again iid of mean `a`.

Consequently the same one-step joining may be used at every formal
response depth, with

```text
mu_d=Bern(a),
h_d=hb(a),
b-a^r=a-a^r!=0                                        (3.11)
```

for all `d`.

#### Proof

Put `delta=a-a^r`, so `0<delta<=a`.  In (3.2), every product
`product_i(1+a x_i)` is at least `(1-a)^r`.  Bernoulli's inequality and
`r/2^r<=3/8` give

```text
(1-a)^r>=1-ra>=5/8>a>=delta.                           (3.12)
```

Thus both parity signs in (3.2) have positive mass.  Fourier inversion
shows that all proper moments are `a^|J|` and the full moment is `a`.
Independence over ordinary time upgrades these statements to full-process
proper products, and the parity coordinates are iid of mean `a`.  The
entropy assertion is immediate.  QED.

This chain is not claimed to be a sequence of off-diagonal graph limits
of one fixed transformation.  It proves exactly that stationarity,
mixing of every displayed response state, proper-product process
marginals, the response interval, and exact entropy plateau do not force
top-coefficient contraction.  Any valid contraction must use the missing
one-source graph origin.

Also, the interval permits `b=0` for a nontrivial range of small `a`.
Thus the original coefficient can disappear from the scalar response
means after one level while surviving in the line channels and new
martingale layers of R-151.  A plateau found at large depth need not still
carry the original `rho` in its one-site mean.

---

## 4. Entropy equality does not give a strong graph limit

The cleanest exact stress test already lives in the binary cellular
category.

### Proposition 4.1 (Haar graph escape)

Let `beta` be the fair Bernoulli measure and let `(p_m)` be any normalized
separated nonmonomial row sequence.  Then

```text
(Phi_(p_m))_*beta=beta,
h((Phi_(p_m))_*beta)=h(beta)=1.                        (4.1)
```

Nevertheless, for the deterministic graph joinings

```text
gamma_m=(id,Phi_(p_m))_*beta,                          (4.2)
```

one has

```text
gamma_m -> beta tensor beta                            (4.3)
```

locally weakly.  Thus the conditional entropy of the second process given
the first jumps from zero at every finite stage to one in the limit.

#### Proof

`Phi_p` is a continuous onto homomorphism of the compact binary group, so
it sends Haar measure to Haar measure, proving (4.1).  On a fixed time
window, the input blocks occurring at the separated row translates become
disjoint.  Under Haar they are independent Bernoulli blocks.  In the
limit write the output block as

```text
Y=product_(i=0)^(r-1) X^i                             (4.4)
```

with independent Haar processes `X^i`, one of which is the displayed
anchor process.  Multiplication by any one unused Haar process makes `Y`
Haar and independent of the anchor.  This proves (4.3).  QED.

For a superlacunary choice of the rows, the same example gives an
orthonormal sequence of physical row characters `chi_(p_m)` in
`L^2(beta)`.  Hence not even a strongly convergent subsequence of the
actual graph observables exists.  Output-law equality and entropy equality
do not see this escape.

There is a second, complementary warning about Pinsker factors.

### Proposition 4.2 (mixing approximants can create a selector at plateau)

Fix `0<|a|<1`.  Let `S^epsilon` be the stationary fair two-state Markov
chain which flips with probability `epsilon`, let `V` be an independent
iid sign process of mean `a`, and put

```text
X_t^epsilon=S_t^epsilon V_t.                           (4.5)
```

Then `mu_epsilon=Law(X^epsilon)` is mixing and

```text
mu_epsilon ->
 mu_0=(1/2)Bern(a)+(1/2)Bern(-a)                       (4.6)
```

locally weakly as `epsilon->0`.  Moreover

```text
hb(a)<=h(mu_epsilon)<=hb(a)+hb(1-2epsilon),            (4.7)
h(mu_epsilon)->h(mu_0)=hb(a),                          (4.8)
```

where `hb(1-2epsilon)=H_2(epsilon)`.  Despite weak and entropy
convergence,

```text
bar-d(mu_epsilon,mu_0)>=|a|/2.                         (4.9)
```

#### Proof

The source `(S^epsilon,V)` is a mixing finite-state hidden Markov process,
so its factor `X^epsilon` is mixing.  A fixed window sees no selector flip
with probability tending to one, giving (4.6).  Conditional on the
selector path, multiplication is a bijection on the iid noise, so the
conditional entropy rate is `hb(a)`.  The selector entropy rate is
`H_2(epsilon)`, which gives the two bounds in (4.7); (4.8) follows.

In any stationary joining with `mu_0`, condition on its invariant mixture
label `C`.  The ergodic marginal `mu_epsilon` cannot be decomposed by this
invariant label, so its conditional law is still `mu_epsilon` and its time
mean is zero.  The other coordinate has time mean `Ca`.  For sign
processes, disagreement density is at least half the absolute difference
of the means.  This gives (4.9).  QED.

The approximants in Proposition 4.2 have trivial Pinsker algebra (they are
finite-state hidden Markov Bernoulli factors), while the limit has the
nontrivial invariant selector.  Thus equality at the upper-semicontinuity
bound does not stabilize Pinsker algebras.  This example is not itself a
cellular response chain; Proposition 4.1 supplies the cellular graph
failure.  Together they isolate the two invalid inferences.

---

## 5. Relative entropy and Pinsker bookkeeping

At a finite cellular stage the factor map has zero relative entropy, and

```text
Phi_p^(-1) Pi((Phi_p)_*mu) subset Pi(mu).               (5.1)
```

Equality need not hold: a finite zero-relative-entropy extension can add
a compact or otherwise zero-entropy fiber.  More importantly, the maps
`Phi_(p_m)` vary, so even the inclusion (5.1) lives in a different
subalgebra at every stage and has no limit without an additional graph
compactness statement.

Let a subsequential graph limit be

```text
gamma=lim_m (id,Phi_(p_m))_*mu,
marginals mu,nu.                                       (5.2)
```

Define its two relative entropy rates

```text
kappa_(Y|X)=h(gamma)-h(mu),
kappa_(X|Y)=h(gamma)-h(nu).                            (5.3)
```

They are nonnegative and satisfy the exact identity

```text
kappa_(Y|X)-kappa_(X|Y)=h(nu)-h(mu).                   (5.4)
```

Thus a small response increment only says that the two graph leaks are
nearly equal.  Both may be large; in Proposition 4.1 both equal one.
Even if both rates were zero, a common zero-entropy extension need not be
measurably deterministic in either direction.  A one-time or finite-block
conditional-entropy bound, rather than a rate equality, would be needed
to obtain a fixed graph factor.

In the zero-entropy case (2.15), every algebra under discussion is
Pinsker.  Entropy and relative Pinsker theory then make no distinction at
all between the zero face, a new response layer, and a soft secret stored
at infinity.  This is why an equality theorem based only on Pinsker
inclusions cannot lower the order.

---

## 6. Why a plateau does not produce a fixed binomial

For every normalized nonzero `p_m`, choose a binomial multiple

```text
p_m q_m=1+u^(L_m),             C_m=wt(q_m).            (6.1)
```

At the finite stage,

```text
muhat(1+u^(L_m))
 =widehat((Phi_(p_m))_*mu)(q_m).                       (6.2)
```

Local weak convergence of the output laws controls the right side only
for a fixed character.  Here `q_m` moves and its weight can be unbounded.
Even an explicit stationary coupling of two output laws with one-site
disagreement probability `epsilon_m` gives only

```text
|E chi_(q_m)(Y)-E chi_(q_m)(Y')|
 <=2 C_m epsilon_m.                                   (6.3)
```

Indeed the two products differ only if at least one of their `C_m`
coordinates disagrees; use the union bound.

Ornstein entropy continuity gives an implication in the wrong direction:
small `bar-d` implies small entropy difference.  Entropy difference alone
does not bound `bar-d`, as Proposition 4.2 shows.  Therefore
`Delta_d->0` supplies no `epsilon_d` in (6.3).  Even a hypothetical modulus
`epsilon_d<=Psi(Delta_d)` would still need

```text
C_d Psi(Delta_d)->0.                                  (6.4)
```

Summability of `(Delta_d)` does not imply (6.4) for an arbitrarily fast
growing certificate sequence.  For example `Delta_d=2^(-d)` is summable
while `C_d=2^(2d)` defeats every linear estimate.  The Frobenius quotient
weights in R-149 already grow exponentially, and superlacunary rows can be
worse.

Strong convergence of the *laws* would still be insufficient unless the
couplings are compatible with the original graph observables.  Strong
convergence of the physical characters would be a genuinely new
fixed-source assertion, of the kind isolated in R-125/R-130; entropy
plateau does not provide it.

---

## 7. Adversarial model audit

### 7.1 Bernoulli

For fair Bernoulli input every nonzero cellular response is exactly fair
Bernoulli, so all entropy increments vanish.  Proposition 4.1 shows that
the graph can nevertheless escape completely.  For iid input of mean
`a`, a separated `r`-row response is iid of mean `a^r`; in that special
model the means contract and the entropy rises to one.  Proposition 3.2
shows that this is an independence feature, not a consequence of the
response interval or entropy plateau.

### 7.2 R-144 finite Markov recurrence

For the one-filter recurrence with innovation mean `rho`, the observed
process is finite-to-one over the iid innovation process and has entropy

```text
hb(rho)=1-cb(rho).                                     (7.1)
```

As the register span tends to infinity, the base processes converge
locally to fair Bernoulli, so the entropy jump is exactly `cb(rho)`, while
the moving row retains coefficient `rho`.  This is a real entropy price
for an isolated independent syndrome family.  It cannot be charged once
per response depth when the constraints at different depths are
redundant.  The multi-filter weight enumerator and the zero-density check
ranks in R-144/R-149 are the exact obstruction to that additivity.

### 7.3 R-139 noisy simplex/Reed--Muller tower

The projective simplex tower has a fixed soft line defect at every depth,
proper-product lower faces, and only boundary-order redundancy.  Giving
one sampled tower configuration the constant ordinary-time action makes
every displayed process and response entropy zero while preserving every
finite-dimensional privacy and response-interval identity.  This lift is
not mixing and not a one-orbit cellular graph tower; it stress-tests the
entropy equality step only.  The actual noisy Frobenius tower can also
move the recoverable secret into a new remote layer while leaving the
preceding zero face unchanged.  Thus the scalar entropy plateau does not
align the defect across levels.

### 7.4 Toral Frobenius model

In the R-148 toral process,

```text
muhat(1+u^n)=0                for every n!=0,
muhat((1+u+u^2)^(2^k))=1/32  for every k.              (7.2)
```

Its sign entropy is the conditional-noise entropy over the zero-entropy
toral base; every finite Frobenius filter preserves that rate, while local
response limits may gain entropy by acquiring further latent phase
coordinates.  The bounded response rates therefore again have vanishing
increments, but (7.2) never yields a fixed binomial.  The model is not
mixing because the slope coordinate is invariant.  It proves that
entropy, positivity, pair independence, and Frobenius compatibility do
not replace the required use of full transformation mixing.

---

## 8. Strength classification

The strongest general entropy conclusions are (0.3)--(0.5), the exact
balance (2.5)/(2.12), zero-entropy propagation (2.15), and the weighted
binomial transfer bound (6.3).  None lowers the number of separated
coordinates.

A useful closing theorem would have to establish at least one of the
following from the one-fixed-mixing-generator origin:

1. a uniform positive increment

   ```text
   |top defect|>=epsilon
      => h_(d+1)-h_d>=psi_r(epsilon)>0;                (8.1)
   ```

2. physical graph compactness at a rate beating every relevant Laurent
   certificate,

   ```text
   C_d epsilon_d->0;                                   (8.2)
   ```

3. a fixed zero-face factor which captures the new response layer and
   converts its moving parity into a fixed binomial character.

Statement (8.1) is false for abstract stationary proper-product response
joinings by Proposition 3.2 and vacuous on the zero-entropy tower.
Statement (8.2) is false for arbitrary finite-to-one cellular graph limits
by Proposition 4.1.  Statement 3 is false for static/projective towers by
R-139/R-151.  Proving one of them for the actual infinite off-diagonal
response tower would therefore be an origin-sensitive theorem of the same
order-lowering strength as the homogeneous soft-parity problem, not an
entropy equality case already available.

### Quantifier audit

* Every use of entropy upper semicontinuity holds at one fixed response
  depth after its subsequence has been chosen; no nested limits are
  interchanged.
* Proper-product process marginals are explicitly assumed in Section 2;
  they are not inferred for an arbitrary weak cellular response.
* `Delta_d->0` concerns the depth index.  It supplies no estimate uniform
  in row span, time lag, or certificate weight.
* The Bernoulli, iid plateau, Reed--Muller, Markov, and toral models are
  used only against the intermediate entropy implications they satisfy.
  None is asserted to be a mixing `Z`-counterexample to multiple mixing.
* Zero relative entropy is never replaced by finite one-block
  determinism, and equality of entropy rates is never replaced by product
  joining or strong convergence.
