# R-486: full-face kernel-label prediction after sufficient compression

## 0. Outcome

Let `r=s+1>=3` and let

```text
lambda(dx_0,dx_1...dx_s)=mu(dx_0)kappa_(x_0)(dx_1...dx_s)  (0.1)
```

be a nonproduct proper-product joining.  Thus every proper coordinate
marginal is the corresponding product marginal.  R-484 shows that a
proper face of one conditional block has exactly zero return to a centered
anchor response.  This note treats the first remaining case: all `s`
remote coordinates of one block are replaced by their complete
kernel-label factors.

The answer is exact and negative in general.  Use the rolewise minimal
sufficient factors of R-243 and write the compressed joining as `eta`.
Let

```text
K:L2(beta_1 tensor ... tensor beta_s)->L2(beta_0)            (0.2)
```

be its role-zero conditional-expectation operator.  If `f` is a remote
test, `bar f` is its fiberwise compression, and

```text
bar q=K bar f,                                               (0.3)
```

then the optimal prediction of the row response from the complete label
face of one block is

```text
E(bar q(Z_0)|Z_1,...,Z_s)=K^*bar q=K^*K bar f.               (0.4)
```

In particular,

```text
inf_D E|bar q(Z_0)-D(Z_1,...,Z_s)|^2
 =||bar q||_2^2-||K^*bar q||_2^2.                            (0.5)
```

Minimal sufficiency says that the **law**
`eta(dz_(-0)|z_0)` determines `z_0`.  It does not make one draw from that
law determine `z_0`, and it does not make the right side of (0.5) zero.
Vanishing of (0.5) is precisely the new norm-one return

```text
KK^*bar q=bar q.                                             (0.6)
```

This is not supplied by the R-474 grid, Banach--Saks accuracy, or R-243
compression.

For a countable kernel-label encoding, the best predictors based on the
first `L` coordinates converge in `L2` to (0.4), not to `bar q` unless
(0.6) already holds.  By contrast, `N` conditionally iid **complete
blocks** do approximate `bar q`: their compressed sample average has
mean-square error exactly `O(1/N)`.  This is ordinary posterior
replication and does not turn one complete face into a return.

Soft noisy parity is sharp.  For

```text
d eta_rho=(1+rho x product_j y_j)dmu^(s+1),
0<|rho|<1,                                                  (0.7)
```

all minimal response factors are already the full sign factors.  With
`f=product_j y_j` and `q=rho x`,

```text
E(q(X)|Y_1,...,Y_s)=rho^2 product_jY_j,
inf_D E|q-D(Y)|^2=rho^2(1-rho^2),
KK^*q=rho^2q.                                               (0.8)
```

Thus minimal sufficient compression is idempotent and leaves `rho`
unchanged, whereas alternating linear prediction attenuates by `rho^2`
per round trip.  Equating these two different operations is the only way
an identity such as `rho=rho^k` appears.  No such equality follows from
the physical construction.

The note grants the strongest favorable interpretation of the transverse
decoder: every remote role supplies its correct **typed** R-243 label.  If
the literal R-474 construction supplies only one common orientation label
at all remote cells, its sigma-algebra is smaller and the prediction error
can only increase.

## 1. Simultaneous sufficient compression

It is useful to state the construction for typed standard probability
spaces `(X_i,A_i,mu_i)`, `0<=i<=s`.  Put

```text
lambda_i(dx_(-i)|x_i)=Law_lambda(X_(-i)|X_i=x_i),             (1.1)
```

and let

```text
B_i=sigma(x_i mapsto lambda_i(.|x_i)).                        (1.2)
```

Choose standard factor realizations

```text
pi_i:X_i->Z_i,             beta_i=(pi_i)_*mu_i,               (1.3)
```

and disintegrate the marginal measure over the factor:

```text
mu_i(dx_i)=integral beta_i(dz_i)r_i(z_i,dx_i).                (1.4)
```

Finally set

```text
eta=(pi_0,...,pi_s)_*lambda.                                 (1.5)
```

Every proper marginal of `eta` is product, since it is a deterministic
pushforward of a proper product marginal of `lambda`.

### Proposition 1.1 (simultaneous product-fiber reconstruction)

One has

```text
lambda(dx_0...dx_s)
 =integral eta(dz_0...dz_s) product_(i=0)^s r_i(z_i,dx_i).
                                                                    (1.6)
```

Equivalently, conditional on the complete label tuple `Z`, the original
coordinates are independent and

```text
Law(X_i|Z)=r_i(Z_i,.).                                      (1.7)
```

#### Proof

Minimal conditional sufficiency gives

```text
Law_lambda(X_i|Z_i,X_(-i))=r_i(Z_i,.).                       (1.8)
```

Indeed, `X_i` and `X_(-i)` are conditionally independent over `B_i`, and
the conditional marginal of `X_i` over `B_i` is (1.4).  Since every
`Z_j`, `j!=i`, is a function of `X_(-i)`, (1.8) remains true after adding
the complete tuple `Z` to the conditioning.

Let `H` be a bounded function of `Z` and let `a_i` be bounded functions of
`X_i`.  Starting with

```text
E[H(Z)product_i a_i(X_i)],                                  (1.9)
```

condition successively on `(Z,X_(-i))` for `i=0,...,s` and use (1.8).
This replaces each `a_i(X_i)` by

```text
R_i a_i(Z_i)=integral a_i(x_i)r_i(Z_i,dx_i).                 (1.10)
```

The result is

```text
E[H(Z)product_i R_i a_i(Z_i)].                              (1.11)
```

Product tests and a monotone class prove (1.6).  QED.

This is also obtained by composing the one-role R-243 reconstruction
kernels.  Those kernels commute because each acts only on its own fiber
and preserves every label.

### 1.1 The fiber-compression operator

For remote functions define the contraction

```text
C_-:L2(product_(j=1)^s mu_j)->L2(product_(j=1)^s beta_j),

(C_-f)(z_1,...,z_s)
 =integral f(y_1,...,y_s)product_(j=1)^s r_j(z_j,dy_j).
                                                                    (1.12)
```

It is the tensor product of the coordinate conditional expectations.  If
`f` lies in the full product Hoeffding sector, meaning

```text
E_(mu_j)(f | all coordinates except j)=0
for every j,                                                   (1.13)
```

then `bar f=C_-f` lies in the full Hoeffding sector over
`beta_1 tensor ... tensor beta_s`.  To see this, integrate (1.12) in any
one `z_j`; (1.4) replaces `r_j` by `mu_j`, and (1.13) gives zero.

## 2. The compressed response operator and one-block prediction

Let

```text
H_0=L2(beta_0),
H_-=L2(beta_1 tensor ... tensor beta_s).                      (2.1)
```

The Markov operator and its Hilbert adjoint are

```text
(KF)(z_0)=E_eta(F(Z_(-0))|Z_0=z_0),

(K^*g)(z_1,...,z_s)=E_eta(g(Z_0)|Z_(-0)=(z_1,...,z_s)).       (2.2)
```

Both preserve constants and are contractions.  If

```text
Qf(x_0)=E_lambda(f(X_1,...,X_s)|X_0=x_0),                    (2.3)
```

Proposition 1.1 gives the type-correct factorization

```text
Qf=(K C_-f) o pi_0.                                         (2.4)
```

Indeed, after conditioning on `X_0`, the label `Z_0=pi_0(X_0)` is fixed;
the conditional law of `Z_(-0)` is the `eta` kernel over `Z_0`, and the
old remote fibers are reconstructed by (1.12).

Write

```text
bar f=C_-f,                    bar q=K bar f.                 (2.5)
```

If `f` is centered full-top, then so are `bar f` and `bar q` in the
appropriate senses.  In particular `E bar q=0`.

### Theorem 2.1 (exact complete-label-face projection)

Among all square-integrable functions of one complete remote label face,
the unique best predictor of the anchor response is

```text
D(Z_(-0))=K^*bar q(Z_(-0))=K^*K bar f(Z_(-0)).                (2.6)
```

Its error is

```text
E_eta|bar q(Z_0)-D(Z_(-0))|^2
 =||bar q||_2^2-||K^*bar q||_2^2.                            (2.7)
```

#### Proof

The first equality in (2.6) is the definition of `K^*` in (2.2).  It is
the orthogonal projection of `bar q(Z_0)` onto `L2(sigma(Z_(-0)))`.
Pythagoras gives (2.7).  The second equality in (2.6) uses (2.5).  QED.

### Corollary 2.2 (the exact norm-one boundary)

For a fixed response `bar q`, the following are equivalent:

```text
(a) bar q(Z_0) is measurable with respect to Z_(-0) under eta;
(b) inf_G E|bar q(Z_0)-G(Z_(-0))|^2=0;
(c) ||K^*bar q||_2=||bar q||_2;
(d) KK^*bar q=bar q;
(e) bar q(Z_0)=K^*bar q(Z_(-0)) eta-a.s.                     (2.8)
```

#### Proof

Theorem 2.1 gives `(a)<->(b)<->(c)<->(e)`.  Since `KK^*` is a positive
contraction,

```text
<KK^*bar q,bar q>=||K^*bar q||_2^2.                          (2.9)
```

Equality of norms in (c) therefore implies
`||(I-KK^*)^(1/2)bar q||=0`, which is (d).  Conversely (d) and (2.9)
give (c).  QED.

Condition (2.8) is a deterministic common datum between the anchor and
the **complete** remote coalition.  For a whole algebra of such functions
it gives the usual common-factor/multiplicative-domain algebra.  For one
function it is best described as the isometric subspace of `K^*`.
Response minimality alone does not put any nonconstant vector in this
subspace.

### 2.1 Complete-face, not lower-face, information

Let `J subsetneq {1,...,s}`.  Proper-productness gives

```text
Law_eta(Z_0,Z_J)=beta_0 tensor product_(j in J)beta_j.        (2.10)
```

Therefore, for centered `bar q`,

```text
E(bar q(Z_0)|Z_J)=0.                                        (2.11)
```

Taking conditional expectation of (2.6) once more gives

```text
E(D(Z_(-0))|Z_J)=0.                                         (2.12)
```

Thus `D=K^*bar q` lies in the full remote Hoeffding sector.  R-484's
proper-face zero return and Theorem 2.1 meet exactly at this boundary: all
remote roles may carry a nonzero soft prediction, but it need not carry
the anchor response itself.

## 3. Finite kernel coordinates and the martingale plateau

Choose countable measure-determining coordinate families for every typed
conditional-law map.  Write

```text
Theta_j(x_j)=(theta_(j,t)(x_j))_(t>=1),
B_j=sigma(theta_(j,t):t>=1).                                (3.1)
```

For a remote block put

```text
G_L=sigma(theta_(j,t)(X_j):1<=j<=s,1<=t<=L),
G_infinity=join_L G_L=sigma(Z_1,...,Z_s).                    (3.2)
```

Let

```text
D_L=E_lambda(Qf(X_0)|G_L).                                  (3.3)
```

### Proposition 3.1 (finite-label predictions converge only to `K^*bar q`)

One has

```text
D_L -> (K^*bar q)(Z_(-0))                    in L2,           (3.4)

E|Qf-D_L|^2
 =||bar q||_2^2-||D_L||_2^2
 ->||bar q||_2^2-||K^*bar q||_2^2.                          (3.5)
```

#### Proof

The sigma-algebras `G_L` increase to `G_infinity`.  The forward
martingale convergence theorem gives convergence to
`E(Qf|G_infinity)`.  Equations (2.4) and (2.6) identify this limit as
`K^*bar q`.  Orthogonal-projection Pythagoras gives (3.5).  QED.

Consequently, transverse Banach--Saks recovery of arbitrarily many fixed
kernel coordinates implements arbitrarily good finite-coordinate
statistics of `D`; it does not make the positive residual in (3.5)
disappear.  For finite-valued quantizations, choose boundaries with zero
label mass.  The `L2` decoder error then makes the quantized physical
labels converge in probability, and every fixed bounded statistic follows
by finite approximation.

This conclusion concerns the sigma-algebra generated by the recovered
labels.  An arbitrary discontinuous statistic of small raw decoder errors
could in principle use information not stable under `L2` convergence.
Controlling every such statistic would require a separate uniform
information theorem; it is not a consequence of Banach--Saks accuracy.

If one applies the same untyped factor `Theta_0` to every remote role
instead of the correct typed factors `Theta_j`, the limiting sigma-algebra
is a subfactor of the one in (3.2) only when the relevant inclusions have
been proved.  In the favorable inclusion case its optimal projection has
norm no larger than (2.6), so it cannot repair a failure of (2.8).  No
identification of the differently typed factors is silently assumed here.

## 4. Why many complete blocks are different

The compressed conditional star with `N` blocks is

```text
eta_N(dz_0,dz^1...dz^N)
 =beta_0(dz_0)product_(b=1)^N K(z_0,dz^b),                   (4.1)
```

where `K(z_0,.)` now denotes the conditional probability kernel associated
with the operator in (2.2).  Put

```text
qhat_N=N^(-1)sum_(b=1)^N bar f(Z^b).                         (4.2)
```

Conditional independence gives the exact identities

```text
E(qhat_N|Z_0)=bar q(Z_0),                                   (4.3)

E|qhat_N-bar q(Z_0)|^2
 =N^(-1)E Var(bar f(Z^1)|Z_0)
 =N^(-1)(||bar f||_2^2-||bar q||_2^2).                      (4.4)
```

Thus all typed labels from `N` blocks do estimate the row response.  In
the original uncompressed star, Proposition 1.1 also gives

```text
E(f(Y^b)|X_0,Z^b)=bar f(Z^b).                               (4.5)
```

Hence replacing every raw full-face sample by its compressed-label
statistic preserves its conditional mean; averaging makes the residual
fiber noise `O(N^(-1/2))`.

There is a stronger infinite-replica statement.  At the R-243 fixed point,
the map

```text
z_0 mapsto K(z_0,.)                                          (4.6)
```

generates the whole algebra of `Z_0`.  The empirical law of an infinite
iid sequence `Z^1,Z^2,...` determines `K(z_0,.)`, and hence determines
`z_0` modulo the response factor.  Therefore

```text
E(g(Z_0)|Z^1,...,Z^N)->g(Z_0)                in L2           (4.7)
```

for every `g in L2(beta_0)`.  This is posterior consistency in the exact
form used by conditional replication.

Equations (4.4)--(4.7) do not contradict Theorem 2.1: they use an
increasing number of independent **complete** observations.  The proposed
full-face return uses one observation.  Replacing one by infinitely many
would merely rebuild the already licensed row conditional-star decoder.

## 5. Iteration: compression versus round-trip regression

There are two different iterations, and conflating them produces a false
contraction identity.

### 5.1 Linear prediction round trips

On the anchor and remote Hilbert spaces define

```text
A=KK^*:H_0->H_0,             B=K^*K:H_->H_-.                 (5.1)
```

These are positive self-adjoint contractions.  Starting with a response
`bar q`, repeated complete-face prediction and return gives

```text
bar q, A bar q,A^2bar q,... .                                (5.2)
```

The spectral theorem yields

```text
A^nbar q -> P_(Fix A)bar q                 in L2.             (5.3)
```

Thus the soft singular-value part attenuates and only the norm-one common
part survives.  There is no reason for the first vector in (5.2) to equal
the second.  As Corollary 2.2 shows, asserting that equality is exactly the
new one-block return.

### 5.2 Minimal sufficient compression

Rolewise sufficient compression sends `lambda` to `eta`; it does not send
`bar q` to `Abar q`.  At `eta`, every coordinate is already generated by
its conditional-law parameter.  R-243 persistence makes a second
compression canonically the identity:

```text
Compress(Compress(lambda)) isomorphic to Compress(lambda).  (5.4)
```

The binary experiment `lambda` versus the product law is Blackwell-
equivalent to its compressed experiment: every old test has the
fiber-compressed representative supplied by (1.6), and all
data-processing defects are preserved exactly.  Therefore sufficient
compression itself does not square, power, or attenuate the defect.

Nonlinear kernel-label coordinates also permit normalization.  If a
nonzero scalar response `q(x)` determines a sign label, the label decoder
uses the sign or divides by the known coefficient.  Replacing the label by
the unnormalized scalar `q` inside a multilinear product is a different
operation and accumulates powers of that coefficient.  No equality between
the normalized and unnormalized operations has been proved.

## 6. Sharp soft/noisy parity audit

Let every coordinate be a fair sign and put

```text
phi(y_1,...,y_s)=product_(j=1)^s y_j,

d eta_rho/dmu^(s+1)(x,y)=1+rho x phi(y),
0<|rho|<1.                                                  (6.1)
```

Every proper marginal is product.  Since the conditional law changes with
the sign of every role, every minimal response factor is the entire
two-point factor.  Thus the typed compression is already at the R-243
fixed point.

For arbitrary `F in L2(mu^s)` and `g in L2(mu)`, direct integration gives

```text
KF=E F+rho x <F,phi>,
K^*g=E g+rho phi <g,x>.                                     (6.2)
```

In particular, with

```text
f=phi,                 q=Kf=rho x,                           (6.3)
```

one has

```text
K^*q=rho^2phi,
KK^*q=rho^3x=rho^2q.                                       (6.4)
```

Theorem 2.1 therefore becomes

```text
E(q(X)|Y)=rho^2phi(Y),                                      (6.5)

inf_D E|q(X)-D(Y)|^2
 =rho^2-rho^4=rho^2(1-rho^2)>0.                            (6.6)
```

Even the complete one-block face cannot approximate `q` arbitrarily well.
The fixed point remains soft and has scalar multiplicative domain.

For `N` conditional blocks, (4.4) gives

```text
E|N^(-1)sum_b phi(Y^b)-rho X|^2=(1-rho^2)/N.                (6.7)
```

Thus posterior hardening and the one-block obstruction coexist exactly.

The false power identity can be seen explicitly.  At a remote anchor,

```text
q(Y_j)=rho Y_j,
product_(j=1)^s q(Y_j)=rho^s phi(Y),                         (6.8)
```

and hence

```text
E(product_j q(Y_j)|X)=rho^(s+1)X=rho^s q(X).                 (6.9)
```

Equation `q(X)=E(product_jq(Y_j)|X)` would force
`rho^s=1`, but it is not a conditional-expectation identity.  The actual
kernel label is

```text
Theta(Y_j)=Y_j=q(Y_j)/rho,                                  (6.10)
```

so the minimal sufficient decoder cancels the factor `rho` before taking
the product.  Compression leaves (6.1) with coefficient `rho`; it does not
replace it by `rho^(s+1)`.

At `|rho|=1`, (6.6) vanishes and the complete remote face determines the
anchor by hard parity.  At `rho=0`, the response itself is zero.  The
entire interval between these endpoints is the sharp soft obstruction.

The process version of (6.1) is an abstract stationary stress, not a
separated off-diagonal cluster of the Bernoulli shift.  It nevertheless
proves that no argument using only proper-productness, positivity,
conditional expectation, minimal sufficiency, and iteration of those
operations can establish (2.8).  A successful argument must use an
additional property peculiar to one-`T` off-diagonal origin.

## 7. Placement in the R-474 grid and strength audit

Use the literal row-ordered table

```text
t_(a,b;i,j)=p_i(m_a)+p_j(n_b).                              (7.1)
```

Fix one conditional block `b=b_0`.  R-474's transverse Banach--Saks
construction estimates finitely many response coordinates at every column
anchor `Y_j^(b_0)`.  Suppose, in the strongest favorable typed version,
that these coordinates generate `pi_j(Y_j^(b_0))` for every `j`.  Then
Proposition 3.1 is the exact limiting information ledger for every stable
finite statistic of all decoder outputs:

```text
finite label statistics -> K^*bar q,
not bar q unless KK^*bar q=bar q.                            (7.2)
```

If one repeats this for `N` conditional blocks, (4.4) supplies an accurate
label-based row estimator.  This is a positive same-sample compression of
the existing row star, but it gives no new equality between different
anchors and no reduction in the number of physical roles.

The following possible inferences are not licensed.

1. **Response minimality is not one-sample recovery.**  It proves recovery
   from the empirical law of infinitely many iid blocks, equation (4.7),
   not (2.8).
2. **Internal factor circuits are not external divisions.**  R-292 gives
   `pi_0(x)=F_0(pi_1(x),...,pi_s(x))` when all factors are evaluated at the
   same base point.  The tuple in (7.2) is
   `(pi_1(Y_1),...,pi_s(Y_s))` under the external cluster law.  Substituting
   the latter into the internal identity is invalid.
3. **A linear round trip is not sufficient compression.**  Equating them
   would assert (0.6) and is refuted by (6.4).
4. **A hard complete-coalition secret is not yet a mixing contradiction.**
   Even if (2.8) held for a nonconstant `bar q`, the remote decoder uses all
   `s` escaping coordinates.  Pairwise mixing does not forbid a fixed
   observable at one anchor from being a function of a full remote
   coalition in an off-diagonal limit.  Turning that coalition function
   into one fixed observable at one remote time requires the missing
   Latin/medial return or an equivalent order-descent mechanism.
5. **The physical origin gap is theorem-strength.**  Proving
   `KK^*bar q=bar q` for every nonzero response of every one-`T`
   off-diagonal cluster would exclude the soft endpoint by a genuinely new
   off-diagonal identity.  Neither the ordered conditional-star law nor
   transverse Banach--Saks accuracy proves it.  Identifying the row-first
   and column-first complete-face laws would reintroduce the R-437
   rectangular compatibility boundary.
6. **No hidden quantifier upgrade.**  `L`, `M`, `N`, finite quantizations,
   and tests are fixed before the physical graph diagonal is chosen.
   Increasing `L` uses the martingale limit (3.4) after each finite circuit
   is licensed.  No product-space representative is changed on an old
   singular graph carrier.

Status: completed exact full-face prediction audit.  Using every remote
kernel label of one conditional block reaches the adjoint regression
`K^*K bar f` and no farther.  Multiple complete blocks recover the anchor
response by ordinary conditional replication; one complete block does so
exactly only at the new norm-one return (2.8).  Soft noisy parity is an
idempotent minimal-sufficient fixed point with a strictly positive
one-block residual, so neither factor iteration nor posterior hardening
forces a contraction identity or a twofold-mixing contradiction.
