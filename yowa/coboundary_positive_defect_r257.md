# R-257: positive partition defects, mixed root coboundaries, and zero capacity

## 0. Scope and outcome

Fix a least possibly failed order `r>=3`.  The purpose of this branch is to
replace a signed top correlation by a canonical nonnegative defect attached
to fixed finite measurable partitions, and then to combine nonnegativity
with the simultaneous coboundary identity in all `r` root directions.

There is one exact maximum principle which is stronger than the signed
telescoping statement in R-052.

> **Positive exact-range theorem.**  Let
> `G=Z^r/Z(1,...,1)`, let `rho_i=[e_i]`, and put
> `P=product_i(I-tau_(rho_i))`.  If `D:G->[0,infinity)` and
> `D=P A` for one bounded scalar function `A`, then `D=0`.

The proof uses the relation `sum_i rho_i=0`: in an `r`-dimensional root
box the base point occurs with multiplicity `N`, whereas the sum of `P A`
is only a `2^r`-term boundary expression.  A quantitative version says

```text
||D||_infinity
 <= 2^r||A||_infinity/N + N^(r-1)||D-P A||_infinity             (0.1)
```

for every `N>=1`.  Thus an approximate representation closes the problem
if its error `epsilon` and potential size `M` satisfy
`epsilon M^(r-1)->0`.

For a fixed finite partition the full Hoeffding chi-square defect is exactly
a nonnegative `r`-correlation of the product system `T x T`.  Bounded
mean-ergodic coboundary approximation puts it in the **uniform closure** of
`P l^infinity(G)`, with all signed-time and moving-tuple errors uniform.
Ordinary mixing, however, gives no version of the rate in (0.1).  This is
not a cosmetic gap:

* a nonnegative translation-finite WAP marker has unit superlacunary spikes,
  the full two-escaping-cluster annihilation law, every root boundary limit,
  and belongs uniformly to `closure(P l^infinity)`, while it is not in the
  exact bounded range;
* a nonnegative positive-definite Riesz-product coefficient has the same
  uniform root-coboundary closure and fixed superlacunary spikes, but fails
  the two-step annihilation law;
* a binary partition of a mixing Gaussian system can have coboundary
  approximation slower than every power.  A dual root-average estimate
  proves this for **every** bounded (indeed every `L^2`) potential, not only
  for the standard Cesaro approximants;
* an actual Bernoulli shift gives nonnegative finite-partition defects which
  are not positive definite on `G`, and a primitive finite-state Markov
  recurrence makes the origin-specific doubled-shape defect attenuate from
  `rho^2` to `rho^(2r)`.

Consequently exact bounded range (or the quantitative approximation regime
in (0.1)) would finish a least-order argument, but it is not supplied by
ordinary mixing.  The surviving origin-sensitive question is whether the
special defect profile of a bad off-diagonal **graph cluster**, unlike the
translation-finite marker, has a bounded or sufficiently low-capacity root
potential.  No such assertion is assumed below.

## 1. The fixed finite-partition defect

Let `P_i={A_(i,a):a in Omega_i}` be fixed finite measurable partitions and
discard null atoms.  Write

```text
q_i(a)=mu(A_(i,a)),              q=tensor_i q_i.                (1.1)
```

Choose a real orthonormal basis

```text
psi_(i,0)=1, psi_(i,1),...,psi_(i,d_i)                         (1.2)
```

of `L^2(Omega_i,q_i)`, and also denote by `psi_(i,k)` its pullback
to `X`.  For `n=(n_0,...,n_(r-1))`, let `nu_n` be the joint law of the
partition names at those times.  Its likelihood ratio relative to `q` has
the exact finite expansion

```text
d nu_n/dq
 = sum_(0<=k_i<=d_i) c_k(n) product_i psi_(i,k_i),
c_k(n)=int product_i U^(n_i)psi_(i,k_i) dmu.                   (1.3)
```

Parseval gives

```text
chi^2(nu_n||q)
 = sum_(k != 0) |c_k(n)|^2
 = sum_(empty != S subset [r]) D_S(n),                         (1.4)

D_S(n)=sum_(k_i>=1, i in S)
       |int product_(i in S)U^(n_i)psi_(i,k_i) dmu|^2.         (1.5)
```

The **full interaction defect** is

```text
D(n):=D_[r](n)>=0.                                             (1.6)
```

It is intrinsic: it is the squared `L^2(q)` norm of the full Hoeffding
projection of `d nu_n/dq-1` and hence does not depend on the chosen bases.

Define the centered finite-rank partition kernels on `X x X`

```text
H_i(x,y)=sum_(k=1)^(d_i) psi_(i,k)(x)psi_(i,k)(y)
         =1_(P_i(x)=P_i(y))/q_i(P_i(x))-1.                    (1.7)
```

If `V=U tensor U` is the Koopman operator of `S=T x T`, expansion and
Fubini give the exact identity

```text
D(n)=int_(X x X) product_i V^(n_i)H_i d(mu x mu).              (1.8)
```

Although the integrand in (1.8) is signed, the value is nonnegative for
every `n` by (1.5).  Notice also that `int H_i d(mu x mu)=0`.

For a binary partition of mass `p_i`, put

```text
phi_i=(1_(A_i)-p_i)/sqrt(p_i(1-p_i)).                          (1.9)
```

Then `H_i=phi_i tensor phi_i` and

```text
D(n)=|int product_i U^(n_i)phi_i dmu|^2.                       (1.10)
```

Thus a least-order failure for measurable sets supplies fixed binary
partitions, an `eta>0`, and a fully separated row `n^(m)` such that
`D(n^(m))>=eta^2`.

The usual probability distances have not been weakened.  For every full
basis coefficient `c_k`,

```text
TV(nu_n,q)>=|c_k(n)|/(2||product_i psi_(i,k_i)||_infinity).    (1.11)
```

With squared Hellinger distance
`h^2=1-sum_a sqrt(nu_n(a)q(a))`, the standard inequality
`TV<=sqrt(2)h` gives a corresponding positive Hellinger lower bound.
Conversely (1.4) is the exact chi-square decomposition.  If `T` is mixing
of every order below `r` and `n^(m)` is fully separated, all proper
`D_S(n^(m))` tend to zero, so

```text
chi^2(nu_(n^(m))||q)=D(n^(m))+o(1).                            (1.12)
```

There is no subsequence, density, or Cesaro replacement in these formulas.

### 1.1 Product systems do not change the induction hypothesis

If `T` is mixing of order `s`, then `T x T` is mixing of order `s`.
For elementary tensor observables the `s`-correlation is the product of the
two correlations for `T`; bounded simple-tensor approximation completes the
proof.  Hence at a least failed order the product system in (1.8) is mixing
of every lower order.  Only its ergodicity is needed for the coboundary
density below.

## 2. Uniform simultaneous root-coboundary approximation

Normalize time tuples modulo a common shift:

```text
G=Z^r/Z(1,...,1),       rho_i=[e_i],       sum_i rho_i=0,
(tau_y F)(x)=F(x+y).                                           (2.1)
```

For `N>=2` let

```text
E_N H_i=(1/N)sum_(k=0)^(N-1)V^kH_i,
g_(i,N)=sum_(k=0)^(N-2)((N-1-k)/N)V^kH_i,
h_(i,N)=H_i-E_NH_i=(I-V)g_(i,N).                              (2.2)
```

Mean ergodicity gives `e_i(N):=||E_NH_i||_2->0`, and

```text
||h_(i,N)||_infinity<=2||H_i||_infinity,
||g_(i,N)||_infinity<=((N-1)/2)||H_i||_infinity.               (2.3)
```

Put

```text
D_N(n)=int product_i V^(n_i)h_(i,N) d(mu x mu),
A_N(n)=int product_i V^(n_i)g_(i,N) d(mu x mu),
P=product_i(I-tau_(rho_i)).                                   (2.4)
```

Multilinearity gives, literally on all of `G`,

```text
D_N=P A_N.                                                     (2.5)
```

A telescoping expansion of the products and Cauchy--Schwarz in the one
changed factor give the uniform estimates

```text
||D-D_N||_infinity
 <=2^(r-1) sum_j e_j(N) product_(i!=j)||H_i||_infinity,

||A_N||_infinity
 <=((N-1)/2)^r product_i||H_i||_infinity.                      (2.6)
```

The first bound is uniform over arbitrary signed time tuples; in particular
it is uniform along a moving pairwise-separated row.  This proves

```text
D in closure_(||.||_infinity)(P l^infinity(G)).                (2.7)
```

It proves no rate linking the two quantities in (2.6).

For a binary partition, `H_i=phi_i tensor phi_i` and

```text
e_i(N)^2
 =N^(-2)[N+2 sum_(k=1)^(N-1)(N-k)
              |<phi_i,U^k phi_i>|^2]                          (2.8)
```

when `||phi_i||_2=1`.  Mixing makes (2.8) `o(1)` by the elementary
Cesaro lemma, but supplies no polynomial or prescribed rate.

## 3. The positive exact-range theorem

### Theorem 3.1

Let `G` be any abelian group, let `rho_0,...,rho_(r-1) in G` satisfy
`sum_i rho_i=0`, and let

```text
P=product_i(I-tau_(rho_i)).                                   (3.1)
```

If `D:G->[0,infinity)` and `A:G->C` are bounded, then for every `x in G`
and every integer `N>=1`,

```text
D(x)<=2^r||A||_infinity/N
       +N^(r-1)||D-P A||_infinity.                             (3.2)
```

In particular, `D=P A` implies `D=0`.

**Proof.**  Let

```text
S_(N,i)=sum_(k=0)^(N-1)tau_(k rho_i).
```

Commutativity and telescoping give

```text
product_i S_(N,i) P A
 =product_i(I-tau_(N rho_i))A.                                (3.3)
```

The right side has `2^r` terms and absolute value at most
`2^r||A||_infinity`.  The left side is the sum over all
`k=(k_0,...,k_(r-1)) in {0,...,N-1}^r`.  For each
`ell=0,...,N-1`, the diagonal choice `k_i=ell` contributes

```text
D(x+ell sum_i rho_i)=D(x).                                    (3.4)
```

All other `D` terms are nonnegative.  Writing `E=D-P A`, we therefore have

```text
N D(x)
 <=sum_k D(x+sum_i k_i rho_i)
 <=2^r||A||_infinity+N^r||E||_infinity.                       (3.5)
```

Divide by `N`.  If `E=0`, let `N` tend to infinity.  QED.

The same proof permits an unbounded potential if the `2^r` endpoint values
on the right of (3.3) are `o(N)` for each fixed base point.  In particular,
if every `H_i` in (1.8) were an exact `L^r` coboundary
`H_i=(I-V)g_i`, then Holder would make the correlation potential
`A(n)=int product_iV^(n_i)g_i` bounded and Theorem 3.1 would force `D=0`.
Ordinary mixing gives only closure of the coboundary range, not this exact
statement.

### Corollary 3.2 (the exact approximation threshold)

If `D>=0` and there are `A_j` with

```text
epsilon_j=||D-P A_j||_infinity ->0,
epsilon_j ||A_j||_infinity^(r-1)->0,                           (3.6)
```

then `D=0`.

**Proof.**  Choose the integer `N` nearest to
`(2^r||A_j||/((r-1)epsilon_j))^(1/r)` in (3.2).  Apart from an inessential
integer-rounding term, the optimized bound is

```text
r(r-1)^(-(r-1)/r)
 (2^r||A_j||)^((r-1)/r) epsilon_j^(1/r),                       (3.7)
```

which tends to zero by (3.6).  QED.

Thus nonnegativity really converts an exact full-root difference into a
maximum principle.  The exponent in (3.6), rather than mere density of
coboundaries, is the quantitative boundary.

The estimate is also a converse capacity obstruction.  If `D(x_0)>=delta`
and `epsilon=||D-P A||_infinity<delta/2`, optimizing (3.2) (or choosing an
integer within a factor two of the optimizer) gives

```text
epsilon ||A||_infinity^(r-1)>=c_r delta^r.                    (3.8)
```

Indeed (3.2) with `N=1` first gives
`2^r||A||>=delta-epsilon>=delta/2`.  With
`a=2^r||A||`, take `N=ceil(2a/delta)<=4a/delta`; then the first term in
(3.2) is at most `delta/2`, and rearrangement gives (3.8), with an explicit
constant depending only on `r`.

Thus every nonzero nonnegative defect forces precisely the potential blowup
which prevents (3.6); this is not an artifact of the particular Cesaro
potentials in Section 2.

## 4. A nonnegative WAP marker in the uniform range closure

This section shows that exact range cannot be replaced by uniform range
closure, even after adding all presently available WAP and two-step laws.

Identify `G` with `Z^d`, `d=r-1>=2`, so

```text
rho_0=-(1,...,1),       rho_i=e_i (1<=i<=d).                   (4.1)
```

Choose `v=(1,2,...,d)` and a superlacunary sequence
`M_k=2^(2^(k+2))`.  Put

```text
S={M_kv:k>=1},                  D=1_S.                         (4.2)
```

Then:

1. `D>=0` and `D(M_kv)=1`; these points represent the fully separated
   arithmetic-progression tuples `(0,M_k,2M_k,...,dM_k)`.
2. Every affine root line `x+Z rho_i` meets `S` in at most one point.
   Hence every fixed root slice tends to zero and every fixed-width
   collision tube is eventually disjoint from `S`.
3. Every two distinct translates of `S` have finite intersection.  The
   Grothendieck double-limit criterion therefore makes `D` WAP.  Its orbit
   closure consists of translates of `D`, singletons, and zero.  An escaping
   cluster map sends the orbit layer to the singleton/zero layers and a
   second escaping cluster sends those to zero.  Consequently every
   existing iterated limit

   ```text
   lim_i lim_j D(x+g_i+h_j)                                   (4.3)
   ```

   is zero when both translation sequences escape finite sets.  This is the
   scalar form of the two-escaping-cluster annihilation law.

Nevertheless `D` is uniformly approximable by exact full-root differences.
Let

```text
Q_(N,i)=N^(-1)sum_(k=0)^(N-1)tau_(k rho_i),
R_(N,i)=sum_(k=0)^(N-2)((N-1-k)/N)tau_(k rho_i).               (4.4)
```

Then

```text
I-Q_(N,i)=(I-tau_(rho_i))R_(N,i),
D_N:=product_i(I-Q_(N,i))D=P A_N,
A_N:=product_iR_(N,i)D.                                      (4.5)
```

The one-point root-line intersection gives

```text
||Q_(N,i)D||_infinity<=1/N,
||D-D_N||_infinity<=(2^r-1)/N,
||A_N||_infinity<=((N-1)/2)^r.                                (4.6)
```

Thus `D` satisfies (2.7), every root high-pass identity, WAP, two-step
annihilation, boundary vanishing, nonnegativity, and ordinary unit spikes.
Theorem 3.1 proves simultaneously that no bounded `A` can satisfy `D=P A`.
The potentials in (4.6) violate (3.6) by a large margin.
More strongly, (3.8) shows that **every** uniform `P`-approximation to this
marker, not only (4.5), obeys a fixed positive lower bound on
`||D-P A|| ||A||^(r-1)` once its error is small.  The marker is therefore a
sharp zero-capacity obstruction to quantitative exact-range promotion.

At the level of finite probability laws, put on `r` fair signs

```text
nu_x(z)=2^(-r)(1+1_S(x) product_i z_i).                        (4.7)
```

Every proper marginal is product and its full chi-square interaction defect
is exactly `D(x)`.  This is a pointwise compatible probability-law field,
not an off-diagonal law of one mixing `Z`-automorphism.  Its failure is
precisely the graph-origin condition still absent from the analytic package.

## 5. Nonnegative positive-definite superlacunary spikes

The WAP marker is not globally positive definite.  Positivity in the Hilbert
sense can be imposed separately, but it does not repair the closure issue.

Choose integers `L_k` with

```text
L_(k+1)>3 sum_(j<=k)L_j                                       (5.1)
```

and `0<alpha<=1/2`.  On the dual torus of `G`, form the Riesz product

```text
product_k (1+2 alpha cos(2 pi <L_kv,z>)).                      (5.2)
```

Its weak-star limit is a probability measure `sigma`.  Strong dissociation
gives the Fourier coefficient

```text
D(g)=sigma_hat(g)
 =alpha^|F| if g=sum_(k in F)epsilon_k L_kv,
                    epsilon_k in {-1,1},
 =0 otherwise.                                                (5.3)
```

In particular `D` is both nonnegative and positive definite, belongs to
`B(G) subset WAP(G)`, and

```text
D(L_kv)=alpha.                                                 (5.4)
```

Its support lies on `Zv`, so every affine root line meets the support in at
most one point.  Equations (4.4)--(4.6), with `||D||<=1`, again put it in
the uniform closure of `P l^infinity(G)`.

What fails here is exactly the two-step law:

```text
D(L_i v+L_j v)=alpha^2       (i!=j),                           (5.5)
```

so both iterated escaping limits equal `alpha^2`.  This model proves that
global Hilbert positivity, nonnegativity, WAP, superlacunarity, all root
slice limits, and approximate simultaneous coboundaries still permit fixed
ordinary spikes.  It complements Section 4 rather than replacing it.

## 6. Arbitrarily slow binary coboundary approximation

The missing rate in (3.6) cannot be recovered from mixing by choosing a
more clever bounded potential.  Here is a fixed mixing binary partition for
which every potential has a logarithmic obstruction.

Let

```text
lambda_j=1-e^(-j),        w_j=1/(j(j+1)),       j>=1.          (6.1)
```

Take independent two-sided stationary Gaussian AR(1) processes
`G^(j)` with covariance `lambda_j^|n|`, and put

```text
G_n=sum_(j>=1)sqrt(w_j)G_n^(j).                                (6.2)
```

The series converges in `L^2`, `G_n` is standard Gaussian, and its
covariance is

```text
c(n)=sum_j w_j lambda_j^|n|.                                  (6.3)
```

Since every `lambda_j<1`, dominated convergence gives `c(n)->0`; the
canonical invertible Gaussian shift is mixing (finite Gaussian cylinder
laws factor when their cross-covariance matrices tend to zero).  On the
other hand, for `j>=ceil(log n)+2`, `lambda_j^n` is bounded below by an
absolute positive constant, while

```text
sum_(j>=J)w_j=1/J.
```

Hence

```text
c(n)>=C/log(n+2).                                             (6.4)
```

Let `phi=sign(G_0)`, a centered binary-partition observable.  The Gaussian
sign formula gives

```text
a(n)=<phi,U^nphi>=(2/pi)arcsin c(n)>=C'/log(n+2).              (6.5)
```

For `H=phi tensor phi` in the product system and `V=U tensor U`,

```text
b(n)=<H,V^nH>=a(n)^2>=C''/log^2(n+2).                          (6.6)
```

Now let `g in L^2(mu x mu)`, put `h=(I-V)g`, and suppose
`||g||_2<=M`.  For

```text
q_N=N^(-1)sum_(k=0)^(N-1)V^kH                                (6.7)
```

we have `||q_N||_2<=1`,

```text
<H,q_N>=N^(-1)sum_(k=0)^(N-1)b(k)>=C''/log^2(N+2),
||(I-V^(-1))q_N||_2<=2/N.                                    (6.8)
```

Therefore

```text
||H-(I-V)g||_2
 >= <H,q_N>-|<g,(I-V^(-1))q_N>|
 >= C''/log^2(N+2)-2M/N.                                     (6.9)
```

Taking `N=ceil(M^2)+2` shows, for all sufficiently large `M`,

```text
||H-(I-V)g||_2>=c_0/log^2(M+2).                               (6.10)
```

This applies a fortiori to bounded potentials because `||g||_2<=||g||_infinity`.
Thus no sequence of individual coboundary approximations can have an error
which is a negative power of its potential norm.  In particular, the
role-by-role construction (2.2)--(2.6) cannot acquire the tradeoff required
by (3.6) from mixing plus finite partitioning alone.  Formula (6.9)
distinguishes failure of rate from failure of the standard Cesaro choice:
it is a dual lower bound for every potential.

## 7. Actual Bernoulli defects need not be positive definite

Nonnegativity of `D` must not be confused with positive definiteness on the
root lattice.  Let `T` be the two-sided fair Bernoulli sign shift and let
`X_j` be its coordinate signs.  At order three choose large integers `A,B`
with `A`, `B`, and `B-A` large, and set

```text
f_0=X_0X_1,          f_1=X_(-A),          f_2=X_(1-B).         (7.1)
```

All three are centered binary observables.  Independence of Bernoulli
coordinates gives

```text
c(a,b)=int f_0 U^a f_1 U^b f_2 dmu
 =1 for (a,b)=(A,B) or (A+1,B-1),
 =0 otherwise.                                                (7.2)
```

Indeed the four coordinate occurrences `0,1,a-A,b+1-B` have even
multiplicity only in those two cases.  Hence the genuine partition defect
`D=|c|^2` is nonnegative and has isolated fully separated spikes.  But

```text
D(0,0)=0,          D(A,B)=1,                                 (7.3)
```

which is impossible for a positive-definite function (`|D(g)|<=D(0)`).
The system is Bernoulli and mixing of all orders; the spikes are at fixed
locations, so there is no conflict with multiple mixing.  This example
rules out a universal spectral maximum principle for the positive defect
even in the most rigid probabilistic class.

## 8. Primitive Markov attenuation of the doubled shape

There is also an exact one-generator test against propagation from one
positive defect value.  Fix a finite shape

```text
S={0=a_0<a_1<...<a_(r-1)=b}                                  (8.1)
```

and `|rho|<1`.  Define a sign process by the recurrence

```text
X_(n+b)=epsilon_n product_(s in S without {b})X_(n+s),
E epsilon_n=rho,                                               (8.2)
```

where the innovations are iid.  The uniform law on `b` consecutive signs
is invariant.  Since both appended signs have positive conditional
probability, the de Bruijn state chain is irreducible and aperiodic; its
two-sided stationary shift is a primitive finite-state mixing Markov shift.

Write `C_S(n)=product_(s in S)X_(n+s)`.  Then

```text
C_S(n)=epsilon_n.                                              (8.3)
```

The characteristic-two/Frobenius word identity gives

```text
C_(2S)(n)=product_(s in S)C_S(n+s),                            (8.4)
```

and hence

```text
E C_S=rho,           E C_(2S)=rho^r.                          (8.5)
```

For the binary top-interaction defect this is

```text
D(S)=rho^2,          D(2S)=rho^(2r).                           (8.6)
```

Thus even the literal scalar-orbit doubling identity can sharply attenuate
a soft positive defect.  Any maximum/Harnack assertion propagating a fixed
lower bound from a shape to its dilation is false in an actual primitive
mixing process.  This finite-shape test does not provide an escaping bad
sequence.

## 9. Capacity and ordinary-versus-averaged convergence

The proof of Theorem 3.1 can be read as a discrete capacity calculation.
Push forward counting measure on `{0,...,N-1}^r` under
`k |-> sum_i k_i rho_i` and divide by `N`.  The resulting positive weight
has value at least one at the origin, total mass `N^(r-1)`, and its
`P^*`-boundary has `l^1` norm at most `2^r/N`.  Pairing this weight with a
nonnegative exact derivative kills every point value.  Pairing it with an
`epsilon`-approximate derivative costs `epsilon N^(r-1)`, which is exactly
(3.2).  No coarea rearrangement removes that term: the WAP marker in
Section 4 has zero point capacity but positive isolated values in the
uniform range closure.

For that marker, all standard Folner and root-box averages tend to zero,
and every bad level set has zero density, while

```text
D(M_kv)=1                                                     (9.1)
```

in the ordinary sense.  The Riesz model has the analogous fixed value
`alpha`.  Therefore Cesaro, density-one, and subsequential good convergence
cannot substitute for the required ordinary limit.

## 10. Strongest surviving lemma and the exact unresolved step

At a least failed order, fixed finite partitions canonically produce the
nonnegative defect (1.6).  It has all of the following proved properties:

* it remains bounded below along the assumed arbitrary signed,
  pairwise-separated bad row;
* it is a genuine correlation of the mixing product system and is uniformly
  approximable on the entire root lattice by `P A_N` as in (2.5)--(2.6);
* its total chi-square, TV, and Hellinger interpretations retain the same
  fixed-partition failure;
* exact bounded membership in `P l^infinity(G)`, or the quantitative
  low-capacity regime (3.6), would force it to vanish by Theorem 3.1.

The first unavailable assertion is:

> For the translate-cluster of a bad off-diagonal graph defect, prove an
> exact bounded full-root potential, or approximating potentials satisfying
> `epsilon ||A||^(r-1)->0`, from its one-fixed-`T` origin.

This does not follow from coboundary density, WAP, the two-step cluster law,
root boundary mixing, scalar nonnegativity, Hilbert positive definiteness,
finite partition geometry, or any ordinary mean-ergodic theorem.  Sections
4--8 isolate the respective countermodels.  Asserting the missing
graph-origin capacity improvement without a new identity would simply be a
uniformity step of order-`r` strength.  The route is therefore blocked only
at exact/quantitative range promotion, not at construction of a positive
defect or at the maximum principle once such promotion is available.
