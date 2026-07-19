# R-448: conditional-square information recursion and the no-hardening ledger

## 0. Scope and outcome

Let `r=s+1>=3`, let all individual coordinate spaces be copies of a
standard probability space `(X,mu)`, and let `lambda` be a nonproduct
`r`-fold law whose every proper coordinate marginal is product.  Fix a
target role `a` and disintegrate

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),       y in X^s.       (0.1)
```

Write

```text
Qh(x)=int h(y)kappa_x(dy),                            (0.2)
```

and form the R-425 anchor-deleted conditional square

```text
rho(dy^0,dy^1)
 =int kappa_x(dy^0)kappa_x(dy^1)dmu(x).               (0.3)
```

The conclusions are as follows.

1. If `J_i f=E(f(X_i)|X_(-i))` is the centered cochannel at role `i`, then
   every new one-coordinate cochannel has the exact factorization

   ```text
   J'_(epsilon,b)
    =tau_(epsilon,b)(I_(B) tensor J_a)J_b,             (0.4)
   B=[r]\{a,b}.
   ```

   Here `tau` only reorders tensor factors.  Thus, for the HGR maximal
   correlations `gamma_i=||J_i||`,

   ```text
   gamma'_(epsilon,b)<=gamma_a gamma_b.                (0.5)
   ```

   Under arbitrary repeated choices of the deleted anchor,

   ```text
   Gamma_(n+1)<=Gamma_n^2,
   Gamma_n<=Gamma_0^(2^n),                             (0.6)
   Gamma_n=max_i gamma_(n,i).
   ```

2. A norm-one vector cannot first appear under this iteration.  Equality
   in (0.4) at norm one already gives a norm-one vector for `J_b` at the
   preceding stage.  Moreover, the maximal deterministic common factor of
   the two complete sibling arms in (0.3) is exactly the maximal common
   factor of the deleted anchor and one complete arm.  Conditional
   squaring copies hard common data; it does not create it from a genuinely
   soft finite stage.

3. If `lambda` has an `L2` density `1+F` relative to `mu^r`, then `F` is in
   the full Hoeffding tensor sector.  If `(sigma_j)` are the singular values
   of the anchor cochannel, then

   ```text
   chi2(lambda||mu^r)=sum_j sigma_j^2,
   chi2(rho||mu^(2s))=sum_j sigma_j^4.                 (0.7)
   ```

   The complete-arm Markov operator of `rho` is `Q^*Q` and has nonzero
   spectrum `(sigma_j^2)`.  At the next R-425 step one must reorient one
   individual leaf; its singular spectrum is governed by (0.4), not by a
   further power of `Q^*Q`.  For finite initial chi-square energy,

   ```text
   D_n<=D_0 Gamma_0^(2(2^n-1)).                       (0.8)
   ```

4. When the mutual informations are finite, the exact one-step identity is

   ```text
   I(Y^0;Y^1)
    =I(X;Y^1)-I(X;Y^1|Y^0)
    =2I(X;Y)-I(X;Y^0,Y^1).                            (0.9)
   ```

   Hence information is nonincreasing.  It is not a function of the
   singular values alone.  Under the hypotheses of (0.8),

   ```text
   I(lambda_n)<=log(1+D_n)->0.                        (0.10)
   ```

5. For finite alphabets there is a sharp dichotomy.  Either some cut has a
   nontrivial deterministic common factor, or compactness gives
   `Gamma_0<1` and every chosen-coordinate correlation, finite chi-square
   divergence, and finite mutual information decay superexponentially.
   This dichotomy is false on arbitrary standard spaces: a countable
   product of noisy-parity channels with coefficients `rho_k↑1` has
   `Gamma_n=1` at every stage, no norm-one vector and no deterministic
   common factor, while every fixed Walsh mode is squared at each lift.

6. Infinitely many conditionally iid arms over one fixed anchor do recover
   the directing kernel `kappa_X`.  Two disjoint infinite subfamilies both
   recover that same factor.  This posterior hardening is not the R-425
   binary iteration: three or more complete arms leave a nonproduct
   two-arm proper marginal, and the R-425 iteration deletes the old anchor
   and changes the channel after exactly two arms.

7. For noisy parity, if the initial coefficient is `rho`, then after `n`
   lifts

   ```text
   r_n=2^n(r_0-2)+2,       theta_n=rho^(2^n),          (0.11)
   Gamma_n=|theta_n|,
   D_n=theta_n^2.
   ```

   Conditional replica averaging can algebraically cancel the physical
   R-442 coefficient `beta_d`, without `L2` blowup if the replica count is
   much larger than `(beta_d theta_n)^(-2)`.  It does so only on a
   shared-anchor replica law of growing arity and in the wrong Markov
   direction.  It neither gives a positive common-to-independent map for
   the R-438 statistics nor preserves the proper-product hypothesis.

All operator statements below hold on arbitrary standard probability
spaces.  Finite alphabet, compactness, or absolute continuity is invoked
only in sections explicitly carrying that hypothesis.

---

## 1. The family of one-coordinate cochannels

Let `I={0,...,r-1}`.  Put `H=L2_0(mu)`.  For each `i in I`, define

```text
J_i:H->L2(mu^(I\{i})),
J_i f=E_lambda(f(X_i)|X_j,j!=i).                       (1.1)
```

Every proper marginal of `lambda` is product.  Consequently `J_i f` is
orthogonal to every function which omits at least one complementary role.
Under the usual product-space Hoeffding decomposition it therefore lies in

```text
H^(tensor(r-1)).                                      (1.2)
```

The HGR maximal correlation across the cut `i|-i` is exactly

```text
gamma_i=||J_i||.                                      (1.3)
```

Indeed, the adjoint of `J_i` is the centered conditional expectation in
the reverse direction, and the supremum of the normalized two-block
correlation is the operator norm.  No norm attainment is asserted.

For the distinguished role `a`, the operator in (0.2) has, on centered
spaces,

```text
Q=J_a^*.                                              (1.4)
```

The conditional privacy identity used repeatedly below is

```text
(kappa_x)_B=mu^B
for every proper B subsetneq I\{a}, for mu-a.e. x.    (1.5)
```

It follows by disintegrating the product marginal on `{a} union B`, on a
simultaneous conull set obtained from a countable determining class.

---

## 2. Exact cochannel factorization after deleting the anchor

Fix `b!=a` and put

```text
B=I\{a,b}.                                            (2.1)
```

Write the two arms in (0.3) as

```text
Y^epsilon=(X_b^epsilon,X_B^epsilon),
epsilon in {0,1}.                                     (2.2)
```

R-425 proves that `rho` has product law on every proper collection of its
`2s` individual coordinates.  Let

```text
J'_(0,b)f
 =E_rho(f(X_b^0)|X_B^0,Y^1)                           (2.3)
```

be its cochannel at the indicated leaf.

### Theorem 2.1 (two-old-channel factorization)

After the canonical tensor reorderings,

```text
J'_(0,b)=(I_(H^tensor B) tensor J_a)J_b.              (2.4)
```

The analogous identity holds for the other arm.  Hence

```text
gamma'_(epsilon,b)<=gamma_a gamma_b.                  (2.5)
```

#### Proof

First take bounded `f`.  In the original joining set

```text
h(x,z)=E_lambda(f(X_b)|X_a=x,X_B=z).                  (2.6)
```

This is `J_bf`, with its complementary coordinates ordered as `(a,B)`.
In the conditional star before deleting `X_a`, the two complete arms are
independent given `X_a`.  By (1.5), `X_B^0` is also independent of
`(X_a,Y^1)` and has law `mu^B`.  Therefore

```text
E(f(X_b^0)|X_B^0=z,Y^1)
 =E(h(X_a,z)|Y^1).                                    (2.7)
```

For almost every fixed `z`, the function `h(.,z)` is centered.  Indeed,
the marginal `(X_a,X_B)` is product and `X_b` is independent of `X_B`, so

```text
int h(x,z)dmu(x)=E(f(X_b)|X_B=z)=0.                   (2.8)
```

The right side of (2.7) is thus precisely `J_a` applied in the `X_a`
variable, with `z` retained as an independent tensor factor.  This proves
(2.4) for bounded functions.  Conditional expectations are contractions,
so truncation and `L2` density prove it on all of `H`.  Taking norms gives
(2.5).  QED.

### Corollary 2.2 (binary maximal-correlation recursion)

Let `lambda_n` be obtained by repeated R-425 lifts, with an arbitrary
target role selected at every stage, and put

```text
Gamma_n=max_i||J_(n,i)||.                             (2.9)
```

Then

```text
Gamma_(n+1)<=Gamma_n^2,
Gamma_n<=Gamma_0^(2^n).                               (2.10)
```

The first inequality follows from (2.5) for every new role, and the second
is induction.

The exact identity (2.4), rather than merely (2.10), is the strongest
singular-spectrum recursion available at an individual-coordinate cut.
The spectrum of a product of two contractions is not determined by the
two separate singular-value lists.

---

## 3. Deterministic common factors cannot first appear

For two random objects `U,V`, write `C(U,V)` for their maximal deterministic
common factor, namely the completed intersection of their two sigma
algebras in the joint probability space.

### Proposition 3.1 (unit vectors propagate backward)

If, at a new role `(epsilon,b)`, there is a nonzero `f` with

```text
||J'_(epsilon,b)f||_2=||f||_2,                       (3.1)
```

then already

```text
||J_bf||_2=||f||_2.                                  (3.2)
```

Thus `f(X_b)` is measurable with respect to the old complementary
coalition.

#### Proof

Both factors in (2.4) are contractions.  Equality at the end of their
composition forces equality for the first contraction `J_b`.  Equality in
the `L2` conditional-expectation inequality is equivalent to the original
variable already being measurable in the conditioning sigma algebra.
QED.

Iterating Proposition 3.1 shows that a norm-one vector at any finite leaf
cut descends to a norm-one vector at an initial cut.  Conditional-square
iteration cannot manufacture an exact single-role secret from channels
which were genuinely soft at every initial cut.

There is also an exact statement for the two complete arms created in one
lift.

### Proposition 3.2 (the sibling common factor is old common data)

Under `rho`,

```text
C(Y^0,Y^1) is isomorphic to C(X_a,Y) under lambda.    (3.3)
```

#### Proof

Suppose bounded random variables satisfy

```text
u(Y^0)=v(Y^1)                rho-a.s.                 (3.4)
```

Conditionally on `X_a`, the two sides are independent.  Two conditionally
independent random variables which agree almost surely have zero
conditional variance.  Hence both sides equal a function `g(X_a)` almost
surely.  It follows that `g(X_a)=u(Y)` in the original joining.  Conversely,
if `g(X_a)=u(Y)` under `lambda`, then both sibling copies of `u` equal the
same `g(X_a)` in the relative square.  Applying the argument to a countable
generating family of bounded functions identifies the completed factor
sigma algebras.  QED.

Thus the canonical two disjoint coalitions produced by anchor deletion
share nontrivial deterministic data if and only if the old anchor and one
complete remote arm already shared it.  Arbitrary mixed repartitions of the
two arms are not identified by (3.3); the R-425 induction needs the
single-coordinate cuts controlled by Proposition 3.1.

---

## 4. Chi-square divergence and the singular-spectrum ledger

Assume in this section that

```text
lambda<<mu^r,
d lambda/d mu^r=1+F,       F in L2(mu^r).             (4.1)
```

Every proper marginal is product, so integrating `F` in any one coordinate
gives zero.  Therefore

```text
F in H^(tensor r).                                    (4.2)
```

For the anchor `a`, `J_a` is the Hilbert--Schmidt operator whose kernel is
`F`, flattened across `a|-a`.  If `(sigma_j)` are its singular values, then

```text
D(lambda):=chi2(lambda||mu^r)
 =||F||_2^2=||J_a||_HS^2=sum_j sigma_j^2.             (4.3)
```

The value is independent of which coordinate is used to flatten `F`, even
though the individual singular values need not be.

Expanding the two conditional densities in (0.3), the two linear terms
vanish after integration in `x`, and

```text
d rho/d mu^(2s)=1+F'(y,z),
F'(y,z)=int F(x,y)F(x,z)dmu(x).                       (4.4)
```

As an operator on the complete-arm space, the kernel `F'` is

```text
J_aJ_a^*=Q^*Q.                                       (4.5)
```

Consequently

```text
D(rho)=||J_aJ_a^*||_HS^2=sum_j sigma_j^4,             (4.6)
rho_HGR(Y^0,Y^1)=gamma_a^2,                           (4.7)
```

and the nonzero spectrum of the centered complete-arm Markov operator is
`(sigma_j^2)` with multiplicity.

At the next R-425 lift, one individual coordinate of `F'` is made the new
anchor.  This is a one-leg realignment of the kernel (4.5), not another
complete-arm posterior power.  Equation (2.4) is its exact typed formula.
Thus the tempting recursion

```text
new individual spectrum=(sigma_j^4)                  (4.8)
```

is false in general.  Only the complete-arm posterior obtained by treating
an entire arm as one super-coordinate has powers `(Q^*Q)^k`; that operation
is not the individual-coordinate proper-product arity lift of R-425.

Now let `D_n=D(lambda_n)` whenever it is finite, and let `(sigma_(n,j))`
be the singular values at the anchor selected for the next lift.  Equations
(4.3)--(4.6) give the exact recursion

```text
D_(n+1)=sum_j sigma_(n,j)^4.                          (4.9)
```

In particular,

```text
D_(n+1)<=Gamma_n^2D_n.                               (4.10)
```

Combining this with (2.10) yields

```text
D_n<=D_0 Gamma_0^(2(2^n-1)).                         (4.11)
```

No positivity lower bound forces a finite nonzero `D_n` to vanish at a
finite step: `J_a!=0` implies `J_aJ_a^*!=0`.  The iteration can therefore
produce nonproduct proper-product laws of arbitrarily small chi-square
energy without a contradiction.

---

## 5. Mutual information

Assume the quantities below are finite.  In the conditional star let

```text
I_n=I(X_a;Y^0)=I(X_a;Y^1).                            (5.1)
```

Because the two arms are conditionally independent over `X_a`,

```text
I(X_a,Y^0;Y^1)=I(X_a;Y^1)=I_n.                       (5.2)
```

Expanding the left side in the other order gives the exact identity

```text
I(Y^0;Y^1)
 =I_n-I(X_a;Y^1|Y^0)
 =2I_n-I(X_a;Y^0,Y^1).                               (5.3)
```

The output `rho` has product law within each complete arm, so its total
correlation relative to `mu^(2s)` is exactly `I(Y^0;Y^1)`.  Thus, along the
R-425 iteration,

```text
0<=I_(n+1)<=I_n.                                     (5.4)
```

There is no exact KL recursion in terms of the singular values alone: KL
depends on the full likelihood kernel, whereas (4.9) is a Hilbert-space
identity.  When `D_n<infinity`, the standard likelihood inequality gives

```text
I_n<=log(1+D_n)<=D_n.                                (5.5)
```

Hence (4.11) implies superexponential decay of finite mutual information
whenever `Gamma_0<1`.

Equality in the nontrivial part of (5.4) would require the reverse Markov
condition `X_a -- Y^0 -- Y^1` in addition to
`Y^0 -- X_a -- Y^1`.  In finite alphabets, the double-Markov lemma locates
such retained information in deterministic common data.  This is
consistent with Proposition 3.2 and supplies no soft hardening.

---

## 6. Finite kernels and the infinite-dimensional boundary

### Theorem 6.1 (finite-alphabet dichotomy)

Suppose the one-coordinate alphabet is finite.  Exactly one of the
following holds.

1. Some `J_i` has a nonconstant norm-one vector.  Equivalently, coordinate
   `i` and its full complement have a nontrivial deterministic common
   factor.
2. There is a number `Gamma_0<1` such that every repeated R-425 iteration,
   with arbitrary anchor choices, obeys (2.10), (4.11), and (5.5).

#### Proof

Every `J_i` is finite dimensional.  If `||J_i||=1`, its norm is attained,
and equality for conditional expectation gives the deterministic common
factor.  If no such factor exists, each of the finitely many numbers
`||J_i||` is strictly below one, so their maximum is below one.  The stated
recursions have already been proved.  QED.

The same conclusion holds whenever the relevant cochannels are compact
and there are finitely many roles.  It must not be promoted to arbitrary
standard spaces.

### Proposition 6.2 (unattained norm-one soft stress)

Choose `0<rho_k<1` with `rho_k->1`.  At every `k`, independently, put the
pure noisy-parity law of coefficient `rho_k` on `r` fair signs.  Give each
role its entire sign sequence and take the product over `k`.

Every proper role marginal is product.  On the Walsh basis, the cochannel
singular value of a nonempty finite set `A` of modes is

```text
product_(k in A)|rho_k|<1.                            (6.1)
```

Therefore every one-coordinate cut has HGR norm one, but the norm is not
attained and there is no nonconstant deterministic common factor.  After
`n` R-425 lifts, mode `k` has coefficient

```text
rho_k^(2^n).                                         (6.2)
```

For every fixed mode this tends to zero, while the supremum over `k`
remains one at every finite `n`.  This standard probability kernel has
simultaneous fixed-mode decay and supremal soft persistence.  Its
chi-square divergence is generally infinite; precisely that lack of
compactness prevents (4.11) from yielding a uniform gap.

This is an abstract channel stress.  It is not asserted to be a separated
off-diagonal cluster of one transformation.

---

## 7. Posterior reconstruction from replica leaves

For a fixed channel `x mapsto kappa_x`, form countably many conditionally
iid arms:

```text
Lambda_infinity(dx,dy^1,dy^2,...)
 =mu(dx)product_(m>=1)kappa_x(dy^m).                  (7.1)
```

Let

```text
Theta(x)=kappa_x in Prob(X^s).                        (7.2)
```

Equip the standard Borel arm space with a compatible Polish realization
and choose a countable determining family `(phi_l)`.  Conditional strong
laws give, simultaneously in `l`,

```text
N^(-1)sum_(m<=N)phi_l(Y^m)
 ->int phi_l dTheta(X)                a.s.            (7.3)
```

Hence `Theta(X)` is measurable from the infinite arm sequence.  Conversely
the conditional law of that sequence depends on `X` only through
`Theta(X)`.  The conditional Hewitt--Savage theorem therefore identifies
the exchangeable tail with

```text
sigma(Theta(X)).                                      (7.4)
```

Each of two disjoint infinite subsequences, for example the even and odd
arms, separately recovers the same factor `Theta(X)`.  Thus infinite
coalitions do acquire exact common data whenever the directing kernel is
nonconstant, even when every finite arm-to-anchor channel is soft.

This does not contradict Sections 2--6.  The R-425 proper-product lift uses
exactly two arms.  With three arms, the proper marginal retaining two
complete arms is already the nonproduct law `rho`.  Moreover, repeated
R-425 lifting deletes the current anchor and selects a new individual
coordinate; it does not leave one fixed anchor above `2^n` iid copies of
the original channel.  Posterior reconstruction by (7.3) therefore changes
both the arity and the marginal hypothesis required by the induction.

---

## 8. Noisy parity

Let the original law on fair signs be

```text
P(x_0,...,x_(r-1))
 =2^(-r)(1+rho product_i x_i),       0<|rho|<=1.      (8.1)
```

For every role, the centered cochannel is rank one:

```text
J_i e=rho e^(tensor(r-1)),                            (8.2)
```

where `e(x)=x`.  R-425 gives the same law at arity `2r-2` with coefficient
`rho^2`.  Iterating,

```text
r_n=2^n(r_0-2)+2,
theta_n=rho^(2^n).                                    (8.3)
```

Consequently

```text
Gamma_n=|theta_n|,
D_n=theta_n^2=|rho|^(2^(n+1)).                        (8.4)
```

The finite mutual information, in nats, is

```text
I_n=I(theta_n),
I(t)=1/2[(1+t)log(1+t)+(1-t)log(1-t)].                (8.5)
```

Thus `I_(n+1)=I(theta_n^2)`.  At the hard endpoint `|rho|=1`, every stage
has a deterministic parity secret.  At every strict-soft endpoint, all
three quantities in (8.4)--(8.5) decay superexponentially.

On the other hand, for infinitely many replicas over the *original* fixed
anchor, the complete-arm parity observations are iid signs of mean
`rho X_0`.  Their empirical mean or majority reconstructs `X_0` almost
surely.  This is exactly the distinction between the star reconstruction
of Section 7 and the coefficient-squaring R-425 iteration.

---

## 9. The physical `beta_d` coefficient and replica averaging

Fix a lifted noisy-parity stage `n`, put

```text
r=r_n,       s=r-1,       theta=theta_n.              (9.1)
```

At physical word depth `d`, let

```text
N=r^d,
beta_d=N^((1-s)/2)=r^(-d(r-2)/2).                    (9.2)
```

For the normalized sign `e`, the base cochannel is (8.2).  R-442 therefore
gives the exact physical identities

```text
C_(a,d)^*D_[d](e^tensor s)
 =beta_d theta A_[d]e,                                (9.3)

C_(a,d)C_(a,d)^*D_[d](e^tensor s)
 =beta_d theta^2 B_[d](e^tensor s).                   (9.4)
```

Thus every canonical root switch retains the Hellinger/address coefficient
`beta_d`; arity lifting additionally replaces `rho` by `theta_n` and does
not invert either scalar.

There is one algebraic way to remove the coefficient which must be typed
correctly.  Over the same anchor cluster take `K` conditionally iid remote
blocks, and in block `k` put

```text
Z_k=D_[d](e^tensor s).                                (9.5)
```

Then

```text
E(Z_k|anchor)=beta_d theta A_[d]e.                    (9.6)
```

Define

```text
Zbar_(K,d)
 =(K beta_d theta)^(-1)sum_(k=1)^K Z_k.              (9.7)
```

Conditional independence gives the exact `L2` identity

```text
||Zbar_(K,d)||_2^2
 =1+(1-beta_d^2theta^2)/(K beta_d^2theta^2).          (9.8)
```

Its conditional expectation is exactly `A_[d]e`, and applying the forward
cochannel gives

```text
C_(a,d)E(Zbar_(K,d)|anchor)
 =theta B_[d](e^tensor s).                            (9.9)
```

Hence choosing

```text
K beta_d^2theta^2 ->infinity                         (9.10)
```

cancels the scalar without `L2` blowup.  This does **not** construct the
missing R-438 comparison:

1. `Zbar` lives on a shared-anchor replica law, not on the product remote
   state on which `D_[d]` has the decoupled-chaos fourth moment.
2. For `K>=3`, deleting the anchor leaves the nonproduct two-complete-arm
   law as a proper marginal.  The source is not a new proper-product
   joining at the same arity.
3. The required `K` grows at least like `(beta_d theta)^(-2)`, hence with
   the physical depth.  It is not one fixed finite-order construction.
4. The positive Markov direction in (9.9) is replica bundle to common
   response.  It is not a common-word to independent-word map.

For unconditionally independent replicas, a normalized sum is sent to the
same normalized sum with the scalar `beta_d` still in front.  Dividing it
out multiplies the `L2` norm by `beta_d^(-1)`; increasing the replica count
does not change that ratio.  Cartesian coordinate permutations have the
same Hellinger coefficient, as computed in R-434.  Thus replica averaging
does not canonically cancel `beta_d` inside the physical R-438 source and
target laws.

For reference, the R-438 fourth-moment gap for the rank-one payload
`theta e^(tensor s)` is

```text
theta^4(3^s-3).                                       (9.11)
```

Arity lifting may enlarge or shrink this number depending on `rho`, but it
does not change any of the four typing failures above.

---

## 10. One-transformation provenance

R-425 proves that every finite conditional square and every finite
iteration used here is an ordinary pairwise-separated off-diagonal cluster
of the same transformation `T`.  The operator and information identities
in Sections 1--9 therefore apply to those physical limiting laws.

What physical provenance does not supply is equally important.

1. The two sibling arms are realized by two different moving complete-row
   shapes.  A common factor of those arms is a function of an entire moving
   row, not two translates of one fixed base observable.  Twofold mixing
   cannot be applied to it without a uniform moving-test theorem.
2. The posterior operator `Q^*Q` is the limit relative square.  It is not
   automatically an unweighted two-coordinate off-diagonal limit; relative
   products are not weakly continuous along the finite graph laws.
3. Infinite-star reconstruction uses a replica number tending to infinity.
   Every fixed replica count has a valid finite separated realization, but
   there is no fixed arity or fixed decoder to which ordinary mixing
   applies.
4. The finite-alphabet decay theorem proves that the amplified cluster can
   become arbitrarily close to product while remaining nonproduct at every
   finite stage.  Qualitative twofold mixing supplies no positive lower
   bound on the strength of a higher-order defect.

Accordingly, neither branch of the finite dichotomy completes order
descent.  A hard coalition factor still has a moving composite shape, while
a soft channel can be lifted to nonzero defects of rapidly decreasing
information.  On general standard spaces even the strict spectral gap may
be absent without an attained common factor.

---

## 11. Quantifier and status audit

1. Equations (2.4), (3.3), and (5.3) are identities of one fixed limiting
   probability law; no exchange of graph-stage limits is made.
2. The chi-square formulas are asserted only under the stated `L2` density
   hypothesis.  Infinite divergence is allowed and is essential in
   Proposition 6.2.
3. Finite-alphabet compactness is used only in Theorem 6.1.  Norm one is
   not equated with norm attainment on a general standard space.
4. Posterior recovery identifies `kappa_X`, not necessarily the entire
   anchor `X`.  It recovers `X` only when the directing-kernel map is
   injective modulo null sets.
5. The R-425 arity sequence is exactly
   `r_n=2^n(r_0-2)+2`; it does not provide every larger integer arity.
6. The physical R-442 attenuation is not removed by treating a growing
   shared-anchor replica average as the original independent-word source.
7. No deterministic common factor, posterior square, or replica law is
   declared to have two-point off-diagonal provenance without a separate
   fixed-observable realization.

**Status.**  Completed exact information-level audit of the R-425 binary
arity lift.  The strongest new mechanism is the cochannel factorization
(2.4), giving the superexponential maximal-correlation recursion and
backward propagation of every attained hard factor.  Finite kernels obey a
hard-factor/soft-decay dichotomy; arbitrary standard kernels need not.
Conditional replicas can offset the scalar `beta_d` only after changing the
law, arity, and Markov direction, so no positive common-to-independent
bridge or unrestricted order descent is obtained.
