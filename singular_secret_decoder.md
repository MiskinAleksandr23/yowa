# R-124: singular kernels, deterministic one-row secrets, and the moving-base barrier

## 0. Verdict

Let `r=s+1>=3` be a least failed order, normalize the anchor time to zero,
and suppose that an off-diagonal subsequence has limit

```text
lambda(dx,dy)=mu(dx) eta_x(dy),       y in Y=X^s,
nu=mu^s.                                                       (0.1)
```

Every proper marginal of `lambda` is product.  In the `c=0` branch of
R-117, `lambda` is singular to `mu tensor nu` and the conditional row laws
`eta_x,eta_x'` are mutually singular for almost every pair of anchors.

The hoped-for conclusion

```text
there is a nonconstant equivariant D:Y->K and F:X->K with
                         D(y)=F(x) lambda-a.s.                 (0.2)
```

does **not** follow, even if `lambda` is ergodic, mixing, Bernoulli, and has
all proper product marginals.  For every `0<delta<1` there is an iid
proper-product self-joining `lambda_delta` with all the properties in the
previous sentence, with `lambda_delta perpendicular mu^(s+1)` and with
pairwise-singular conditional laws, but whose one-row Markov operator has

```text
||Q_delta||_(L2_0 -> L2_0)=delta<1,
MD(Q_delta)=C1.                                                (0.3)
```

Thus it has no nonconstant deterministic common factor and no one-row
decoder.  Pairwise singularity here is an infinite-time simple-hypothesis
phenomenon; it does not give a measurable partition of the observation
space which decodes a random anchor.

There is nevertheless an exact positive theorem conditional on (0.2).

* The common factor is automatically private from every proper role
  coalition under `nu`, and every centered scalar observable of it belongs
  to the full top Hoeffding sector.
* The remote common-factor algebra is exactly the multiplicative domain of
  the Markov map `Q`.  A nontrivial common factor supplies a centered
  unit-modulus top phase `g` with `Qg=f` and `g in MD(Q)`.
* Along the original graph sequence, the safe finite-stage statement is

  ```text
  for every epsilon>0 there is one fixed finite rectangular g_epsilon
  such that limsup_m ||g_epsilon(R_m x)-f(x)||_2<epsilon.       (0.4)
  ```

  A diagonal choice gives moving rectangular decoders with error tending
  to zero.  It is not legitimate in general to evaluate the `nu`-class of
  the exact decoder `g` on the singular graph marginals.

Even the existence of a perfect decoder does not force a typed rank-one
phase.  At the deterministic endpoint `delta=1`, a Hadamard-resilient
secret has arbitrary Schmidt rank `2^k`; its Markov map has a nontrivial
multiplicative domain, while every rank-one Schmidt coefficient has modulus
`2^(-k/2)`.  Tensor powers increase the rank and decrease the individual
coefficients.  Hence R-105 does not apply to the collective unit phase.

Two cross-separated graph rows do give an approximate common-secret
identity.  If

```text
R_m x=(T^(d_1(m))x,...,T^(d_s(m))x),
A_(m,l)=product_i T^(d_i(l)-d_i(m)),                            (0.5)
```

then `A_(m,l)R_m=R_l`.  Rectangular approximations to a common decoder can
be chosen so that

```text
g_k(A_(m,l)y) approximately g_k(y)
               in L2((R_m)_*mu).                              (0.6)
```

The base in (0.6) moves and is singular.  Under the product base `nu`, the
same matrix coefficient tends to zero when the two rows are
cross-separated.  Passing (0.6) to `nu` would be a new `2s`-point mixing
statement.  A fixed Bernoulli swap example below shows that weak convergence
of the bases cannot justify the passage, even for a fixed rank-one phase.

Consequently neither R-105 nor R-087 closes the `c=0` branch.  A successful
continuation needs an origin-sensitive theorem which first forces a
nontrivial multiplicative domain from the literal cyclic graph origin and
then either factorizes one of its unit phases or transfers its moving-base
identity to the product base.  The two iid models and the cyclic swap test
show that none of these conclusions follows from singularity, ergodicity,
proper marginals, complete positivity, Schmidt decomposition, tensoring, or
weak convergence alone.

## 1. Common factors and the multiplicative domain

Let `lambda` be any joining of `(X,mu)` and `(Y,nu)`, and disintegrate over
the first coordinate.  Its Markov operator is

```text
Q:L^infinity(Y,nu)->L^infinity(X,mu),
Qg(x)=integral g(y)d eta_x(y).                                 (1.1)
```

It is normal, unital, positive, and trace preserving.  Since both algebras
are commutative, it is completely positive.

Call `g in L^infinity(nu)` deterministic for the joining if there is
`f in L^infinity(mu)` such that

```text
g(y)=f(x)                         lambda-a.s.                   (1.2)
```

### Proposition 1.1 (deterministic algebra equals `MD(Q)`)

For bounded `g`, the following are equivalent.

1. `g` satisfies (1.2) for some `f`.
2. `g` belongs to the multiplicative domain of `Q`.

In that case `f=Qg` almost everywhere.  Consequently `MD(Q)` is
nontrivial exactly when the two coordinate sigma-algebras have a nontrivial
deterministic common factor under `lambda`.

#### Proof

Conditional variance gives

```text
Q(|g|^2)-|Qg|^2
 =E_lambda(|g(Y)-Qg(X)|^2 | X).                                (1.3)
```

If `g in MD(Q)`, the left side vanishes, so (1.2) holds with `f=Qg`.
Conversely, (1.2) gives

```text
Qg=f,        Q(|g|^2)=|f|^2=|Qg|^2,                            (1.4)
```

and the analogous equality for `gg*`.  This is precisely the commutative
multiplicative-domain criterion.  QED.

The formulation includes a standard equivariant version.  Suppose
`lambda` is invariant under `T x S`.  If one nontrivial common event
`A subset X`, `B subset Y` satisfies

```text
1_A(x)=1_B(y)                         lambda-a.s.,              (1.5)
```

then on one invariant conull set the orbit codings

```text
F(x)=(1_A(T^n x))_(n in Z),
D(y)=(1_B(S^n y))_(n in Z)                                    (1.6)
```

are equal and equivariant.  Thus they define one autonomous factor.  If
`T` is mixing, every such factor is mixing.  A nontrivial mixing probability
system is nonatomic: an atom in an ergodic system has a finite orbit, and a
nontrivial finite system is not mixing.  Hence a nontrivial common factor
contains a set of measure `1/2`.  Pulling that set back gives signs

```text
f:X->{-1,1},       g:Y->{-1,1},
integral f dmu=integral g dnu=0,
g(y)=f(x)                         lambda-a.s.                   (1.7)
```

By Proposition 1.1,

```text
Qg=f,             g in MD(Q).                                  (1.8)
```

This proves the exact unit-modulus conclusion **if** a nontrivial common
factor has first been obtained.  Proposition 3.1 below shows that
pairwise-singular conditional laws do not obtain it.

## 2. Proper-face privacy and the full Hoeffding sector

Now take `Y=X^s`, `nu=mu^s`, and assume every proper marginal of the
`(s+1)`-fold joining `lambda` is product.  Suppose (1.2) holds.  For every
proper role set `I proper {1,...,s}` and bounded `a` measurable in `y_I`,

```text
integral g(y)a(y_I)dnu(y)
 =integral f(x)a(y_I)dlambda(x,y)
 =integral f dmu integral a dmu^I.                              (2.1)
```

Therefore

```text
E_nu(g | y_I)=integral g dnu.                                  (2.2)
```

The same calculation with every bounded function of the common factor in
place of `g` shows that the **whole common factor** is independent of every
proper role coalition under the product law `nu`.

Write

```text
L2(mu)=C1 direct_sum H_0,
L2(nu)=direct_sum_(J subset {1,...,s}) H_J,
H_J=(tensor_(i in J)H_0) tensor (tensor_(i notin J)C1).         (2.3)
```

The conditional expectations onto coordinate coalitions are the Hoeffding
projections onto the corresponding lower faces.  Thus (2.2) implies:

### Proposition 2.1 (perfect-secret form)

If `g` is centered and deterministic for `lambda`, then

```text
g in H_{1,...,s}=H_0^tensor s.                                 (2.4)
```

If the common factor is nontrivial and `T` is mixing, the sign `g` in
(1.7) is a centered unit-modulus element of

```text
MD(Q) intersect H_0^tensor s.                                 (2.5)
```

This is exactly an autonomous perfect secret.  It is stronger than a
nonzero top-order correlation.  The next section proves that `c=0` does not
force (2.5).

## 3. An ergodic `c=0` self-joining with no one-row decoder

The example is kept inside identical coordinate systems.  Fix `s>=2` and
an integer `k>=0`.  Put

```text
V=F_2^k,       A={-1,1} x V                                  (3.1)
```

with uniform law.  Write a letter as `a=(u,v)`.  On `A^s` define

```text
h(a_1,...,a_s)
 =product_(i=1)^s u_i (-1)^(<v_1,v_2>),                        (3.2)
```

where the last factor is omitted when `k=0`; the variables `v_i` for
`i>=3` are unused.  Averaging over the sign `u_j` of any omitted role gives

```text
E(h | a_i, i!=j)=0                  for every j.                (3.3)
```

Let `X=A^Z`, let `mu` be the iid uniform law, and let `T` be the bilateral
shift.  For `0<delta<=1`, define a one-time law on `A^(s+1)` by

```text
dp_delta/dm_A^(s+1)(a_0,...,a_s)
 =1+delta u_0 h(a_1,...,a_s).                                  (3.4)
```

The density is nonnegative and integrates to one.  Let

```text
lambda_delta=p_delta^Z                                        (3.5)
```

on `X^(s+1)`.

### Proposition 3.1 (singular private noisy channel)

For every `0<delta<1`, `lambda_delta` has all of the following properties.

1. It is an ergodic, indeed Bernoulli and mixing, self-joining of `s+1`
   copies of `(X,mu,T)`.
2. Every proper coordinate marginal is the corresponding product marginal.
3. `lambda_delta perpendicular mu^(s+1)`.  Hence its R-117 coefficient is
   `c=0`.
4. In the disintegration

   ```text
   lambda_delta(dx,dy)=mu(dx) eta_x(dy),                        (3.6)
   ```

   one has `eta_x perpendicular eta_x'` for `mu^2`-almost every
   pair.
5. Its Markov map satisfies

   ```text
   ||Q_delta:L2_0(mu^s)->L2_0(mu)||=delta,
   MD(Q_delta)=C1.                                             (3.7)
   ```

   In particular, no nonconstant `F(x)` is exactly recoverable from one
   remote row `y`.

#### Proof

The law is iid in time, proving the first assertion.  If the anchor is
omitted, averaging `u_0` kills the second term in (3.4).  If any remote
role is omitted, (3.3) kills it.  This proves every proper product
marginal.

Let

```text
W_t=u_(0,t) h(a_(1,t),...,a_(s,t)).                            (3.8)
```

Under `lambda_delta`, the iid variables `W_t` have mean `delta`; under the
full product measure they have mean zero.  The two-sided strong law, applied
for example on `0,...,N-1`, gives disjoint full-measure sets.  Thus the two
stationary measures are mutually singular.

The same statistic also proves the fiberwise part of the R-117 normal
form directly.  For a fixed typical anchor `x`, under `eta_x` the average
of `u_(0,t)h(y_t)` tends to `delta`, whereas under `nu` it tends to zero.
Hence `eta_x perpendicular nu` for almost every `x`.

Conditioned on an anchor `x`, the remote time coordinates are independent
and their one-time law is

```text
dm_A^s(y_t)[1+delta u_(0,t)h(y_t)].                             (3.9)
```

For two independent anchors `x,x'`, the set

```text
J={t:u_(0,t)!=u'_(0,t)}                                       (3.10)
```

is infinite (in fact it has density `1/2`) almost surely.  Enumerate its
nonnegative part.  Under `eta_x`, the independent bounded variables
`u_(0,t)h(y_t)`, `t in J`, have mean `delta`; under `eta_x'` they have
mean `-delta`.  The strong law along this enumeration separates the two
conditional measures, proving pairwise singularity.

It remains to compute `Q_delta`.  At one time,

```text
Q_delta^(1) b(a_0)
 =integral b(y)[1+delta u_0h(y)]dm_A^s(y)
 =<b,1>1+delta <b,h>u_0.                                      (3.11)
```

Choose an orthonormal basis of the one-time remote `L2` beginning with
`1,h`, and an anchor basis beginning with `1,u_0`.  On finite time
cylinders, the product channel sends

```text
product_(t in K) h(y_t)  |-> delta^|K| product_(t in K)u_(0,t) (3.12)
```

and kills a basis tensor which contains a vector orthogonal to `1,h` at
some time.  Finite cylinders are dense in the two product `L2` spaces.
The largest singular value away from the constants is therefore `delta`,
and it is attained when `|K|=1`.  This proves the norm formula.

If `g in MD(Q_delta)`, trace preservation gives

```text
||Q_delta g||_2=||g||_2.                                      (3.13)
```

After subtracting the mean, (3.7) and `delta<1` force `g` to be constant.
Proposition 1.1 then rules out every nonconstant common factor.  QED.

This example is the exact distinction between weak and strong separation
of an uncountable family of measures.  Every two typical simple hypotheses
`eta_x,eta_x'` can be distinguished from the whole infinite row, but there
is no measurable one-row statistic which recovers the random parameter, or
even any nontrivial deterministic factor of it.  The observation gives one
noisy sample of each independent anchor bit, rather than repeated samples
of a fixed bit.

The example is also already ergodic, so passing to an ergodic component in
R-121 cannot manufacture the decoder.  In the `c=0` branch the R-121
selector has asymptotic mass one and adds no further information.

## 4. The deterministic endpoint and a high-rank Hadamard secret

At `delta=1`, (3.4) is supported on

```text
u_(0,t)=h(a_(1,t),...,a_(s,t))       for every t.               (4.1)
```

Thus the maps

```text
F(x)=(u_(0,t))_(t in Z),
D(y)=(h(y_(1,t),...,y_(s,t)))_(t in Z)                          (4.2)
```

give a nonconstant equivariant common factor.  It is a fair Bernoulli sign
process and is independent of every proper remote coalition under
`mu^s`.  The algebra generated by the process in (4.2) is the
multiplicative domain of `Q_1`; `Q_1` is conditional expectation onto that
secret, followed by the identification with the anchor sign process.

This perfect endpoint does not force a typed factorization.  Put
`q=2^k`.  For `a in V`, define on the first role and on the product of the
remaining roles

```text
e_a(u_1,v_1)=sqrt(q) u_1 1_{v_1=a},
phi_a(a_2,...,a_s)
 =u_2(-1)^(<a,v_2>) product_(i=3)^s u_i.                        (4.3)
```

Both families are orthonormal and centered.  Formula (3.2) has the exact
Schmidt decomposition

```text
h=q^(-1/2) sum_(a in V) e_a tensor phi_a.                       (4.4)
```

Hence its Schmidt rank across `1 | {2,...,s}` is `q`, and all Schmidt
coefficients are `q^(-1/2)`.  In the deterministic joining,

```text
<u_0,e_a phi_a>_(lambda_1)=q^(-1/2),                            (4.5)
```

not a unit-modulus coefficient.  The equality `u_0=h` is collective; no
individual typed tensor is forced into the equality case used by R-105.

For `N` independent tensor copies, the unit phase `h^tensor N` has Schmidt
rank `q^N` and all coefficients `q^(-N/2)`.  Thus tensor powers move away
from rank one.  For `0<delta<1`, ordinary tensor powers of the channel have
largest centered singular value `delta` (one copy may carry the test),
while the sector using every copy has coefficient `delta^N`.  Neither
operation creates a multiplicative-domain element.  Conditional iid
replicas sharing one anchor are a different construction: every finite
number still has full-support posterior when `delta<1`, while the infinite
replica tail can decode.  This is exactly the simple-versus-composite
distinction of R-117.

The functions (3.2) are resilient/Hadamard secret functions of arbitrarily
large rank.  Their extra sign coordinates make every proper conditional
mean zero, while the matrix `((-1)^(<v_1,v_2>))` supplies the Hadamard
rank.  Consequently neither perfect privacy, unit modulus, top Hoeffding
type, nor a nontrivial multiplicative domain implies the rolewise product
phase required by R-105.

## 5. What can safely be decoded at the finite graph stages

Return to an actual off-diagonal cluster.  Normalize

```text
lambda_m=(Id,R_m)_*mu ->lambda,
R_m x=(T^(d_1(m))x,...,T^(d_s(m))x),                            (5.1)
```

on all fixed coordinate rectangles.  At a least failed order, the remote
marginals `(R_m)_*mu` converge to `nu=mu^s` on fixed rectangles.

Assume now, additionally, that a common factor exists and choose the signs
`f,g` from (1.7).  Let

```text
g_k=sum_(a=1)^(N_k) product_(i=1)^s g_(i,a,k)(y_i)              (5.2)
```

be bounded algebraic-tensor functions with

```text
||g_k-g||_(L2(nu))->0.                                        (5.3)
```

Such functions are dense in `L2(mu^s)`.  For each **fixed** `k`, expansion
of the square in elementary tensors and rectangle convergence give

```text
lim_(m->infinity) ||g_k(R_m x)-f(x)||_2^2
 =integral |g_k(y)-f(x)|^2 dlambda
 =||g_k-g||_(L2(nu))^2.                                       (5.4)
```

This proves the promised safe statement:

### Proposition 5.1 (rectangular asymptotic decoding)

For every `epsilon>0`, there is one fixed bounded finite rectangular
decoder `g_epsilon` such that

```text
limsup_m ||g_epsilon(R_m x)-f(x)||_2<epsilon.                  (5.5)
```

Choosing `k=k(m)` sufficiently slowly gives moving finite rectangular
decoders whose ordinary errors tend to zero.

There are two quantifiers in (5.5): first fix `epsilon` and the decoder,
then let `m` tend to infinity.  The stronger assertion

```text
||g(R_m x)-f(x)||_2 ->0                                      (5.6)
```

is not supplied by joining convergence.  Indeed, `g` is only a
`nu`-equivalence class.  For `s>=2` and nonatomic `mu`, the remote graph
law `(R_m)_*mu` is concentrated on

```text
G_m={y:y_i=T^(d_i(m)-d_1(m))y_1, 2<=i<=s},                    (5.7)
```

which has `nu`-measure zero.  The countable union of all `G_m` is still
`nu`-null.  Changing the representative of `g` on this union can change
every value `g(R_m x)` without changing `g in L^infinity(nu)` or any
limiting identity.  Even after a Borel representative is chosen, weak
joining convergence does not control its moving singular restrictions.

Thus (5.4), not (5.6), is the invariant finite-stage consequence.  If `g`
itself belongs to the finite rectangular algebra, then (5.6) is valid by
the same calculation.  No such finite attainment follows from `c=0`.

Privacy also passes safely only in the same fixed-approximation sense.
The exact `g` satisfies (2.2).  The conditional expectations of `g_k`
onto every proper coalition have `L2` norm at most `||g_k-g||_2` after
centering.  This gives arbitrarily private fixed finite decoders in the
limit product law, but it does not make one growing decoder uniformly
private under all singular graph marginals.

## 6. Two cross-separated rows and the moving-base obstruction

Choose two rows `m,l` so that their `2s` remote primitive times are all
pairwise separated, as in the fixed-anchor replica construction of R-108.
Put

```text
a_i(m,l)=d_i(l)-d_i(m),
A_(m,l)(y_1,...,y_s)
 =(T^(a_1(m,l))y_1,...,T^(a_s(m,l))y_s).                        (6.1)
```

There is an exact coordinatewise-power identity

```text
A_(m,l)R_m x=R_l x.                                           (6.2)
```

Given `epsilon_j->0`, first choose a rectangular `g_j` as in Section 5.
Before choosing either row, replace `g_j` by its centered full Hoeffding
projection.  Since the exact `g` is centered and already belongs to the
full sector, orthogonality gives
`||P_top g_j-g||_2<=||g_j-g||_2`; the projected function is still one fixed
finite rectangular function at stage `j`.  Now choose two sufficiently late cross-separated
rows `m_j,l_j` so that the fixed projected decoder has error at most
`2epsilon_j` on both rows.  (The row thresholds are therefore chosen after
the projection, not before it.)  Equations (5.5)--(6.2) give

```text
||g_j o A_(m_j,l_j)-g_j||_(L2(nu_(m_j))) ->0,
nu_m=(R_m)_*mu.                                                (6.3)
```

Every `|a_i(m_j,l_j)|` tends to infinity.  The functions `g_j` in (6.3)
are centered and top-only by the preceding order of choices.  For one
**fixed** centered top function `b in L2(nu)`, ordinary
twofold mixing in each product coordinate gives

```text
<b,b o A_(m_j,l_j)>_(L2(nu))->0.                               (6.4)
```

This is first checked on simple tensors, where the coefficient is a product
of `s` two-point coefficients, and then extended by density.  Thus (6.3)
and (6.4) live on different bases.  The former uses the singular moving
graph base `nu_(m_j)`; the latter uses the fixed product base `nu`.

For a fixed rectangular `b`, transferring the coefficient in (6.3) to
`nu` would assert convergence of a correlation involving the `2s`
primitive times from the two rows.  Those times are cross-separated, but
mixing of order `2s` is exactly unavailable.  Weak convergence
`nu_m->nu` controls fixed tests, whereas

```text
y |-> overline(b(y)) b(A_(m,l)y)                               (6.5)
```

moves with the same pair of rows.

### 6.1 A cyclic Bernoulli swap audit

The moving-base passage is false in complete generality even when the base
measures are graph joinings of powers of one mixing automorphism.  Let
`(Z,rho,R)` be the fair-sign Bernoulli shift, take integers `p_m,q_m` with
`|p_m-q_m|->infinity`, and put

```text
nu_m=(R^(p_m),R^(q_m))_*rho ->rho^2=nu.                         (6.6)
```

For the fixed rank-one top phase

```text
b(y_1,y_2)=y_1(0)y_2(0)                                      (6.7)
```

and

```text
A_m=(R^(q_m-p_m),R^(p_m-q_m)),                                 (6.8)
```

one has

```text
b(A_m y)=b(y)                    nu_m-a.s.                      (6.9)
```

because `A_m` merely swaps the two source times on the graph.  Under
`nu=rho^2`, the four bits in (6.7)--(6.8) are independent for all large
`m`, and hence

```text
<b,b o A_m>_(L2(nu))=0,
nu{b=b o A_m}=1/2.                                            (6.10)
```

This example has a collision between the two rows and is not offered as a
cross-separated bad configuration.  Its purpose is narrower and exact: it
disproves the weak-base inference from (6.9) and (6.6) to a product-base
power identity.  Cross-separation removes the literal swap collision, but
then the missing transfer is precisely the uncontrolled `2s`-point
correlation in (6.5).

## 7. Why R-105 and R-087 do not yet apply

There are two valid conditional closures.

### 7.1 Rank-one closure

Suppose the unit sign `g` of Proposition 2.1 factors as

```text
g(y)=product_(i=1)^s g_i(y_i).                                 (7.1)
```

Since `|g|=1` under the product law, the factors can be normalized to have
unit modulus.  Since `g` is in the full top Hoeffding sector, every factor
is centered.  The exact joining identity is then

```text
overline(f(x)) product_i g_i(y_i)=1              lambda-a.s.   (7.2)
```

This is the typed norm-one sector excluded by R-105.  Hence an actual
surviving decoder cannot supply such a factorized phase.

The Hadamard endpoint in Section 4 shows why Schmidt decomposition does not
force (7.1).  Equality in conditional Jensen applies to the full unit phase
`g`, not to its orthogonal Schmidt summands.  Their individual coefficients
can be uniformly small, and tensor powers only make them smaller.

### 7.2 Autonomous-power closure

The common factor `D:(X^s,mu^s,T^s)->(K,kappa,S)` is already an autonomous
perfect secret in the sense of R-087.  If one could prove, for one
coordinatewise power vector `a` and integer `b`, the product-law identity

```text
D(T^(a_1)y_1,...,T^(a_s)y_s)=S^bD(y)          mu^s-a.s.,       (7.3)
```

then R-087 would force `a_1=...=a_s=b`.  In the cross-separated comparison
above, `b=0` and every `|a_i|` escapes, so (7.3) would be impossible.

What the graphs provide is only (6.3), on a moving singular base and, in
general, with a moving rectangular approximation to `D`.  It is not (7.3).
The Bernoulli swap audit demonstrates the logical gap.  Declaring the
secret after moving the shares to be `D o A` merely recomputes a new secret,
which is exactly the gauge freedom already isolated in R-087.

Thus the strongest origin-sensitive assertion exposed by this round has two
parts:

```text
(i)  a c=0 separated cyclic cluster forces MD(Q) != C1;
(ii) its MD contains either a rank-one unit phase or a common factor whose
     cross-row moving-base identity promotes to a product-base identity.
                                                                    (7.4)
```

Part (i) is false for abstract ergodic proper-product self-joinings by
Proposition 3.1.  Part (ii) is false for abstract deterministic private
joinings by Section 4, and weak convergence alone cannot supply the
promotion by Section 6.  Proving (7.4) from literal powers of one generator
would eliminate the `c=0` least-order branch.  It is a genuinely narrower
branch than the whole conjecture, but within that branch it is the missing
theorem-strength cyclic-origin input, not a consequence of standard
joining or operator theory.

## 8. Adversarial and quantifier audit

1. **Ergodicity.**  Both `lambda_delta` and its full product reference are
   iid Bernoulli measures.  The no-decoder example is already ergodic and
   mixing.
2. **Singularity.**  `lambda_delta perpendicular mu^(s+1)` is proved by one
   ordinary time average.  Pairwise singularity of `eta_x,eta_x'` is proved
   separately by a strong-law separator on the coordinates where the two
   anchors differ.
3. **Pairwise versus composite testing.**  No composite decoder is inferred
   from pairwise singularity.  The strict `L2` contraction proves that none
   exists.
4. **Identical systems.**  Every coordinate is the same finite-alphabet
   Bernoulli shift `(A^Z,mu,T)`; auxiliary anchor coordinates merely equalize
   the alphabets and are independent.
5. **All proper coalitions.**  Omitting any role averages one explicit fair
   sign and kills the top density.  This works for every finite `s>=2`.
6. **Finite-stage convergence.**  Equation (5.4) fixes a rectangular
   decoder before taking `m->infinity`.  It never tests weak convergence on
   an arbitrary exact decoder or on a moving equality set.
7. **Representatives modulo null sets.**  The graph supports are explicitly
   `nu`-null.  Hence (5.6) is not asserted unless the decoder has a fixed
   rectangular representative.
8. **Ordinary versus subsequential limits.**  All graph statements apply on
   the already chosen ordinary convergent subsequence.  The diagonal moving
   decoders have ordinary error tending to zero; they are not called one
   fixed decoder.
9. **Negative and interlaced times.**  Only absolute separation is used.
   The coordinatewise differences in (6.1) may have either sign.
10. **Rank-one fallacy.**  Formula (4.4) gives exact arbitrarily high Schmidt
    rank and exact coefficients, so no summand is silently promoted to the
    norm-one equality case.
11. **Tensor-power fallacy.**  The Schmidt rank and coefficient ledger is
    explicit.  Independent tensoring does not create an isometry; shared-
    anchor replication is distinguished from tensoring.
12. **R-087 circularity.**  The required product-law power identity (7.3)
    is displayed separately from the moving-base identity (6.3).  The
    latter is not substituted for the former.
13. **Stress models versus counterexamples.**  The iid joinings are not
    claimed to be off-diagonal clusters of powers of their Bernoulli shift;
    that shift is mixing of all orders.  They test only the proposed abstract
    implications.  The swap model tests only moving-base continuity and has
    an explicit collision.

## 9. Status

Complete in this round:

* the equivalence between deterministic common data and `MD(Q)`;
* autonomous orbit coding and the centered unit-sign reduction;
* privacy from all proper coalitions and top-Hoeffding localization;
* the ergodic `c=0`, pairwise-singular, no-decoder self-joining;
* the exact Markov norm and scalar multiplicative domain;
* the deterministic Hadamard endpoint of arbitrary Schmidt rank;
* the safe rectangular finite-stage decoder theorem;
* the null-representative obstruction for exact graph evaluation;
* the cross-row coordinatewise-power identity and its moving-base form;
* the cyclic Bernoulli swap audit; and
* the precise conditional entry points to R-105 and R-087.

The route does not prove the missing cyclic-origin assertion (7.4).  The
next useful attack must derive an additional property of a singular limit
which is special to the constant observables and literal powers of one
mixing generator.  Repeating pairwise singularity, ergodicity, Markov
positivity, Schmidt decomposition, or weak graph convergence cannot supply
that property, because the explicit models above retain each of those
features at the relevant step.
