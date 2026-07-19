# R-388 — multirow graph channels, Petz loss, and the non-Markov cocycle defect

## 0. Scope and outcome

Assume first that order three is the least failed order.  After a common
time shift, take an actual separated row

```text
(0,a_m,b_m),
min(|a_m|,|b_m|,|a_m-b_m|)->infinity,                 (0.1)
```

whose graph joinings converge to a nonproduct pairwise-independent
joining

```text
lambda_m=Law(x,T^(a_m)x,T^(b_m)x) -> lambda.          (0.2)
```

Write `Y=X^2`, disintegrate

```text
lambda(dx,du)=mu(dx)kappa_x(du)=mu^2(du)pi_u(dx),     (0.3)
```

and let

```text
C:L2(mu)->L2(mu^2),       Cf(u)=E(f(X)|U=u),
C*:L2(mu^2)->L2(mu),      C*h(x)=E(h(U)|X=x),
P=C*C,                    R=CC*.                     (0.4)
```

The finite graph experiment is perfectly reversible: its complete remote
pair determines the source.  Thus its source round trip is the identity,
and relative entropy is preserved exactly.  This equality does **not**
survive the graph boundary.  The remote graph marginal at stage `m` is
singular to `mu^2`, although it converges weakly to `mu^2`.  For every
fixed increasing sequence of finite remote partitions and every fixed
source statistic `f`, the exact order-of-limits formula is

```text
lim_L lim_m [||f||_2^2-||E_(lambda_m)(f|beta_L(U))||_2^2]
       =<f,(I-P)f>,

lim_m lim_L [||f||_2^2-||E_(lambda_m)(f|beta_L(U))||_2^2]
       =0.                                             (0.5)
```

Equation (0.5) is the quantified singular obstruction to passing finite
graph Petz equality to the limiting response channel.

Using two or more real rows does produce additional exact structure, but
it points in the opposite direction from a recovery proof.  If rows are
chosen in a licensed nested order, their remote pairs are conditionally
iid given the common source:

```text
Theta_N(dx,du_1,...,du_N)
  =mu(dx) product_(j=1)^N kappa_x(du_j).               (0.6)
```

Every `Theta_N` is a limit of ordinary scalar-power configurations of the
single `T`; no relative joining is inserted.  The transition between two
arms is exactly `R=CC*`.  Three arms expose the decisive cocycle defect:

```text
R-R^2=C(I-P)C* >=0.                                   (0.7)
```

For a real remote statistic `h`, the quadratic form in (0.7) is

```text
E_(Theta_3) Cov(h(U_1),h(U_3)|U_2)
 =<h,(R-R^2)h>.                                       (0.8)
```

At finite graph stages, the coordinatewise power maps taking row `m` to
row `k` are unitaries and satisfy the exact cocycle

```text
W_(mk)W_(kl)=W_(ml),       W_(mk)W_(km)=I.            (0.9)
```

Naively taking limits in (0.9) would give `R^2=R` or even `R^2=I`.
Equation (0.7) is the exact amount by which that illegal multiplication of
weak, singular-boundary limits fails.  The actual three-arm limit is a
conditionally-iid mixture over `X`, not the Markov/Petz gluing of its two
arm marginals.

There is a precise equality characterization.  One has `R^2=R` if and
only if the response parameter `kappa_X` is measurable from one remote
arm `U`.  This is one-sample recovery of the **response factor**, not
necessarily recovery of `X`.  The stronger `P=I` is equivalent to recovery
of the source from one full complementary coalition.  Neither equality is
forced by (0.6).

In fact many rows give asymptotic, not finite, Petz sufficiency.  If
`P_N` is the source round trip for the experiment
`X -> (U_1,...,U_N)`, then

```text
P_N -> E(.|sigma(kappa_X))       strongly.             (0.10)
```

Thus every bounded response-factor statistic is recovered in the limit
`N->infinity`.  A full-support noisy-XOR channel has

```text
P x=rho^2x,
P_N x=p_N x,       0<p_N<1 for every finite N,
p_N->1.                                               (0.11)
```

This is a sharp finite model showing that arbitrary finite multirow Petz
compositions need not attain equality.

Finally, conditional iid makes a lower-order localization impossible
without literal time identifications.  If each arm contributes only a
proper subset of its two remote roles, the whole retained observation is
independent of `X`.  Hence every informative multirow decoder contains a
complete two-role arm and uses at least three physical sites.  Creating a
source posterior square would instead require two translated graph rows
to share their complete remote pair.  That is an equality of oriented
time differences and is absent for globally Sidon or superlacunary rows.

The strongest surviving result is therefore the positive non-Markov
defect (0.7), together with the exact refinement discontinuity (0.5) and
the all-`N` response-factor limit (0.10).  None supplies a statistic on a
proper role coalition.  A proof through this route would need a new
origin-specific theorem forcing uniform Petz refinement **and** literal
coalition localization; the latter already fails for abstract hard XOR or
Latin joinings.

---

## 1. The one-row graph experiment and its singular reference

Put

```text
R_mx=(T^(a_m)x,T^(b_m)x),
nu_m=(R_m)_*mu,             nu=mu^2.                  (1.1)
```

The first remote coordinate determines the source:

```text
x=T^(-a_m)(R_mx)_1.                                  (1.2)
```

Consequently the graph posterior operator

```text
C_m:L2(mu)->L2(nu_m),
(C_mf)(R_mx)=f(x)                                    (1.3)
```

is unitary.  Its adjoint is composition with `R_m`, and

```text
C_m^*C_m=I_(L2(mu)),        C_mC_m^*=I_(L2(nu_m)).    (1.4)
```

If `mu` has an atom and `T` is mixing, ergodicity makes the atom orbit a
finite invariant partition; mixing then forces the one-point system.  A
nontrivial failed-order problem is therefore nonatomic.  In that case

```text
G_m={(y,z):z=T^(b_m-a_m)y}                            (1.5)
```

has `nu_m(G_m)=1` and `nu(G_m)=0`.  Hence

```text
nu_m perpendicular nu,
sup_A|nu_m(A)-nu(A)|=1,
HellingerAffinity(nu_m,nu)=0,
D(nu_m||nu)=infinity.                                (1.6)
```

On the other hand twofold mixing and `|b_m-a_m|->infinity` give

```text
nu_m ->nu                                             (1.7)
```

on every fixed finite rectangular algebra.  Thus (1.6)--(1.7) are not a
minor lack of regularity: the reference measures are maximally separated
in every strong information metric while converging on each fixed finite
test.

For a bounded density `h>=0`, `int h dmu=1`, the graph output is
`(R_m)_*(hmu)`.  Since (1.2) recovers `x`,

```text
D(hmu||mu)
 =D((R_m)_*(hmu)||nu_m).                              (1.8)
```

The reference on the right is `nu_m`, not `nu`.  Replacing it by `nu`
would turn a finite quantity into `infinity` before any limit is taken.

---

## 2. Exact finite-partition channels and classical Petz equality

Let

```text
alpha={A_i:i in I},       beta={B_u:u in U}            (2.1)
```

be finite partitions of `X` and `Y`, with all source atoms of positive
measure.  Define the complete stage-`m` table

```text
p_m(i,u)=mu(A_i intersection R_m^(-1)B_u),
r(i)=mu(A_i),
q_m(u)=sum_i p_m(i,u)=nu_m(B_u).                      (2.2)
```

Delete zero `q_m` atoms.  The forward stochastic matrix and its Bayes
reverse are

```text
A_m(u|i)=p_m(i,u)/r(i),
B_m(i|u)=p_m(i,u)/q_m(u).                             (2.3)
```

On the weighted Euclidean spaces define

```text
(C_m^[alpha,beta]f)(u)=sum_i B_m(i|u)f(i),
(C_m^[alpha,beta])^*g(i)=sum_u A_m(u|i)g(u),
P_m^[alpha,beta]=(C_m^[alpha,beta])^*C_m^[alpha,beta]. (2.4)
```

The adjoint assertion in (2.4) is with respect to weights `r` and `q_m`.
Unlike the full operator (1.3), the coarse `C_m^[alpha,beta]` need not be
an isometry.

### Proposition 2.1 (finite classical Petz ledger)

Let `h(i)>=0`, `sum_i r(i)h(i)=1`, and put

```text
bar h_m(u)=C_m^[alpha,beta]h(u).                      (2.5)
```

Then

```text
sum_i r(i)h(i)log h(i)-sum_u q_m(u)bar h_m(u)log bar h_m(u)
 =sum_u q_m(u)bar h_m(u)
      D(B_m^h(.|u)||B_m(.|u)),                        (2.6)
```

where

```text
B_m^h(i|u)=h(i)B_m(i|u)/bar h_m(u).                  (2.7)
```

The right side is nonnegative.  Equality holds exactly when

```text
h(i)=bar h_m(u) whenever p_m(i,u)>0.                  (2.8)
```

The Petz recovery of the output density is

```text
(C_m^[alpha,beta])^*bar h_m=P_m^[alpha,beta]h,        (2.9)
```

and equality is equivalent to `P_m^[alpha,beta]h=h`.

For a centered real vector `f`, the chi-square loss is exactly

```text
||f||_(L2(r))^2-||C_m^[alpha,beta]f||_(L2(q_m))^2
 =<f,(I-P_m^[alpha,beta])f>.                          (2.10)
```

#### Proof

The tilted joint table is `h(i)p_m(i,u)`.  Disintegrate its relative
entropy with respect to `p_m(i,u)` first over `u` and then over `i`.
This gives (2.6)--(2.7).  Equality in a finite relative entropy is equality
of the two conditional distributions, which is (2.8).  Summing (2.7)
back through `A_m` gives (2.9).  Finally, (2.10) is the adjoint identity in
(2.4).  QED.

### 2.1 Fixed finite tables are continuous

Suppose the limiting table is

```text
p(i,u)=lambda(A_i times B_u),       q(u)=nu(B_u),     (2.11)
```

and `epsilon_m=max_(i,u)|p_m(i,u)-p(i,u)|`.  If
`c=min_u q(u)>0`, then for all sufficiently large `m`,

```text
max_(i,u)|B_m(i|u)-B(i|u)|
 <=2(1+|I|)epsilon_m/c.                              (2.12)
```

Indeed `q_m(u)>=c/2` and

```text
|p_m/q_m-p/q|
 <=|p_m-p|/q_m+(p/q)|q_m-q|/q_m.                    (2.13)
```

Thus every finite stochastic matrix, its adjoint, and its Petz round trip
converge normally when the partition is fixed.  Under refinement,
however, the minimum atom `c` tends to zero and the number of cells grows.
Mixing supplies no rate relating `epsilon_m` to either quantity.  Formula
(2.12) records exactly where a purported uniform refinement estimate
would have to enter.

---

## 3. The exact graph-to-limit loss

For the limiting joining, the operators in (0.4) satisfy

```text
<f,(I-P)f>
 =int Var_(pi_u)(f)dnu(u)
 =||f||_2^2-||Cf||_2^2.                              (3.1)
```

For a bounded density `h`, let `lambda_h=h(x)lambda`.  Its remote density
relative to `nu` is `Ch`.  The relative-entropy chain rule gives

```text
D(hmu||mu)-D((Ch)nu||nu)
 =int (Ch)(u) D(pi_u^h||pi_u)dnu(u),                 (3.2)
```

where

```text
pi_u^h(dx)=h(x)pi_u(dx)/(Ch)(u).                     (3.3)
```

Therefore equality in (3.2) is equivalent to

```text
h(X)=Ch(U)                 lambda-a.s.,               (3.4)
```

or equivalently `Ph=h`.  The Bayes kernel `pi_u` is precisely the
classical Petz recovery map for this experiment.  In particular,

```text
P=I  iff  X is measurable from U under lambda.        (3.5)
```

### Theorem 3.1 (noncommuting graph/refinement limits)

Let `(beta_L)` be increasing finite partitions generating `B(Y)`.  Fix a
bounded source statistic `f` in a finite source algebra on which (0.2)
converges.  Put

```text
delta_(m,L)(f)
 =||f||_2^2-||E_(lambda_m)(f(X)|beta_L(U))||_2^2.     (3.6)
```

Then (0.5) holds.

#### Proof

For fixed `m`, the complete remote point `U=R_mx` determines `x` by
(1.2).  Martingale convergence in the increasing `beta_L` therefore gives

```text
lim_L delta_(m,L)(f)=0.                               (3.7)
```

For fixed `L`, (3.6) is a continuous rational function of the finite
table (2.2), after zero atoms are deleted.  Hence joining convergence gives

```text
lim_m delta_(m,L)(f)
 =||f||_2^2-||E_lambda(f(X)|beta_L(U))||_2^2.         (3.8)
```

Letting `L->infinity` and using martingale convergence under `lambda`
gives (3.1).  Equations (3.7)--(3.8) are the two orders in (0.5).  A
bounded approximation extends the assertion from the chosen finite source
algebra to every fixed `f in L2(mu)`.  QED.

### 3.1 An exact Bernoulli window audit

Let `T` be the fair Bernoulli shift and `f(x)=x_0`.  Let `beta_L` observe
the coordinates `[-L,L]` of both points in `U=(T^a x,T^b x)`.  These
windows see the source coordinates

```text
a+[-L,L]       and       b+[-L,L].                   (3.9)
```

Consequently

```text
delta_(m,L)(f)=1  if L<min(|a_m|,|b_m|),
delta_(m,L)(f)=0  if L>=min(|a_m|,|b_m|).             (3.10)
```

The first line uses independence of the unobserved bit `x_0`; the second
uses the literal occurrence of that bit in at least one remote window.
Thus even an all-orders-mixing graph system exhibits the maximal jump in
(0.5).  Recovery occurs exactly when the partition radius follows the
moving graph time.  Such a moving test is not controlled by ordinary
mixing.

---

## 4. Two real rows and the remote-side operator `R=CC*`

For two stages define the coordinatewise power map

```text
A_(mk)(y,z)
 =(T^(a_k-a_m)y,T^(b_k-b_m)z).                       (4.1)
```

On the graph carrier `G_m`,

```text
A_(mk)R_mx=R_kx.                                     (4.2)
```

Hence

```text
W_(mk):L2(nu_k)->L2(nu_m),
(W_(mk)h)(R_mx)=h(R_kx)=h(A_(mk)R_mx)                (4.3)
```

is unitary.  All the maps in (4.3) consist only of scalar powers of the
single `T`, and they obey (0.9) exactly.

For bounded fixed `h,g` on `Y`, their matrix coefficient is the ordinary
four-time expression

```text
<h,W_(mk)g>_(nu_m)
 =int overline{h(T^(a_m)x,T^(b_m)x)}
             g(T^(a_k)x,T^(b_k)x)dmu(x).              (4.4)
```

Choose `m,k` in a licensed nested order.  The repeated-graph lemma gives

```text
Law(x,R_mx,R_kx)
 ->Theta_2(dx,du,dv)=mu(dx)kappa_x(du)kappa_x(dv).    (4.5)
```

Therefore

```text
nested-lim_(m,k)<h,W_(mk)g>_(nu_m)
 =int overline{kappa_x(h)}kappa_x(g)dmu(x)
 =<h,CC*g>_(nu).                                     (4.6)
```

This proves that the only fixed-test limit of a cross-row graph unitary is
the positive contraction

```text
R=CC*.                                                (4.7)
```

It does not place the `W_(mk)` on one common Hilbert space, and it gives no
strong convergence.

### 4.1 Coarse cross-row matrices

For a finite remote partition `beta`, put

```text
q_(mk)(u,v)
 =mu(R_mx in B_u, R_kx in B_v),                       (4.8)

(D_(mk)^beta g)(u)
 =sum_v q_(mk)(u,v)g(v)/q_m(u).                      (4.9)
```

This is `E(g(U_k)|beta(U_m))`.  The matrices in (4.9) have common finite
coordinate labels, but they do **not** satisfy a cocycle.  The product
`D_(mk)^beta D_(kl)^beta` inserts conditional resampling over the coarse
middle atom, whereas `D_(ml)^beta` uses the actual three-row law.

More exactly, `D_(mk)^beta` and `D_(km)^beta` are weighted adjoints.  For
every real vector `h` on the partition atoms,

```text
<h,[D_(ml)^beta-D_(mk)^beta D_(kl)^beta]h>_(q_m)
 =E h(U_m)h(U_l)
  -E[E(h(U_m)|beta(U_k))E(h(U_l)|beta(U_k))]
 =E Cov(h(U_m),h(U_l)|beta(U_k)).                    (4.10)
```

Thus the coarse cocycle error is exactly a conditional covariance, not an
unspecified matrix remainder.

For fixed `m,k,l`, refining `beta` recovers the complete middle point;
then (4.2) makes the cocycle defect tend to zero.  For fixed `beta` and
nested `m,k,l->infinity`, every `D_(ij)^beta` tends to the finite
compression of `R`, and (4.10) tends to the compression of `R-R^2`.
The two orders of refinement and graph limit are therefore already
different at the level of finite stochastic matrices.

---

## 5. Three rows: the exact Petz cocycle defect

Three nested rows have the completely legal limit

```text
Theta_3(dx,du_1,du_2,du_3)
 =mu(dx)kappa_x(du_1)kappa_x(du_2)kappa_x(du_3).      (5.1)
```

No Markov gluing is used in (5.1).  It is the limit of the ordinary
seven-time configuration

```text
0,a_m,b_m,a_k,b_k,a_l,b_l.                            (5.2)
```

### Theorem 5.1 (positive non-Markov defect)

For every real `h in L2(nu)`,

```text
E_(Theta_3) Cov(h(U_1),h(U_3)|U_2)
 =<h,(R-R^2)h>
 =<C*h,(I-P)C*h>
 >=0.                                                (5.3)
```

#### Proof

Put `g=C*h`, so `g(x)=kappa_x(h)`.  Conditional independence over `X`
gives

```text
E h(U_1)h(U_3)=||g||_2^2=<h,Rh>.                     (5.4)
```

Exchangeability and Bayes' formula give

```text
E(h(U_1)|U_2)=Rh(U_2)=E(h(U_3)|U_2).                 (5.5)
```

The product of the two conditional means has expectation
`||Rh||_2^2=<h,R^2h>`.  Subtraction proves the first equality.  Finally,

```text
R-R^2=CC*-CC*CC*=C(I-C*C)C*=C(I-P)C*,               (5.6)
```

and `I-P>=0` by conditional variance.  QED.

At every complete finite graph stage the middle remote pair determines
the source and hence both outer pairs.  Its conditional covariance is
zero, and (0.9) holds.  The positive value (5.3) appears only after the
fixed-partition graph limit.  It is therefore an explicit arbitrary-
completion term, not a failure to choose the correct version of a
conditional probability.

### Proposition 5.2 (equality means one-arm response recovery)

The following are equivalent.

1. `R^2=R`.
2. `C*h(X)=kappa_X(h)` is measurable from `U` for every bounded `h`.
3. The probability-valued response `kappa_X` is measurable from one arm
   `U` under `lambda`.

#### Proof

By (5.3), `R^2=R` is equivalent to

```text
||C*h||_2=||C(C*h)||_2       for every h.             (5.7)
```

Equality in conditional-expectation contraction says exactly that
`C*h(X)` is `sigma(U)`-measurable.  A countable bounded determining family
of `h` then recovers `kappa_X`, proving `1=>2=>3`.  Conversely, if
`kappa_X` is measurable from `U`, every `C*h(X)` is, so (5.7) holds and
(5.3) vanishes.  QED.

This equality does not imply `P=I`: an arm may identify the response
factor while leaving private source randomness.  Conversely `P=I` says
every source statistic, not only every predictive statistic `C*h`, is
recoverable.

### 5.1 Why the inverse cocycle is even less continuous

The finite identity `W_(mk)W_(km)=I` would, after the same illegal
multiplication, suggest `R^2=I`.  A literal return has endpoint law
`(U_1,U_2,U_1)`, whereas the product `R^2` uses a newly resampled third
endpoint conditional on `U_2`.  For a fixed `h` the gap is

```text
||h||_2^2-||Rh||_2^2=<h,(I-R^2)h>.                  (5.8)
```

Since `R` is a positive contraction, equality in (5.8) holds exactly on
`Fix(R)`.  On that sector `h(U)` is deterministic common data with the
source.  No finite graph identity forces a fixed limiting `h` to lie in
this sector.

---

## 6. Arbitrarily many rows: asymptotic Petz sufficiency only

For each fixed `N`, repeated ordinary graph limits give (0.6).  Let

```text
p_(m_vec)(i,u_1,...,u_N)
 =mu(A_i intersection intersection_(j=1)^N R_(m_j)^(-1)B_(u_j))
                                                               (6.1)
```

be the exact finite multirow table for fixed partitions `alpha,beta`.
Its forward channel divides (6.1) by `mu(A_i)`; its Bayes/Petz reverse
divides by the output marginal obtained by summing over `i`.  These are
the complete finite stochastic matrices—no conditional product is imposed
at a graph stage.  In a licensed nested limit, (6.1) converges to

```text
int_(A_i) product_(j=1)^N kappa_x(B_(u_j))dmu(x).     (6.2)
```

Thus the limiting conditional product in (0.6) is derived entry by entry
from ordinary graph rows.  At complete Borel resolution every finite-row
experiment still recovers `x`; at a fixed finite resolution its matrices
converge to those of (6.2).

Now define

```text
C_N:L2(mu)->L2(Law(U_1,...,U_N)),
C_Nf=E(f(X)|U_1,...,U_N),
P_N=C_N^*C_N.                                         (6.3)
```

All these experiments may be placed in the infinite conditionally-iid
extension `Theta_infinity`.  Let

```text
mathcal R=sigma(x |-> kappa_x).                       (6.4)
```

### Theorem 6.1 (multirow response-factor limit)

One has

```text
P_N -> E(.|mathcal R)                 strongly.       (6.5)
```

#### Proof

Conditional empirical measures of the `U_j` converge almost surely to
`kappa_X`; hence `mathcal R subset sigma(U_1,U_2,...)`.  Conversely the
conditional law of the whole sequence given `X` depends on `X` only
through `kappa_X`, so

```text
E(f(X)|U_1,U_2,...)=E(f|mathcal R).                   (6.6)
```

The martingale convergence theorem gives
`C_Nf->E(f|mathcal R)` in the common extension.  Conditioning this
convergence back to `X` gives (6.5).  QED.

Since `lambda` is nonproduct, `mathcal R` is nontrivial.  Thus there is a
nonzero bounded centered `g in L2(mathcal R)` with

```text
||P_Ng-g||_2->0.                                     (6.7)
```

This is a genuine origin consequence: for each fixed `N`, the experiment
in (6.1) can be approximated by one ordinary configuration of
`1+2N` pairwise-separated scalar powers.  It is nevertheless only
asymptotic sufficiency as `N->infinity`.

The operators `P_N` must not be confused with powers of the one-arm round
trip.  In a soft experiment,

```text
P^N can tend to zero on a response mode,
while P_N tends to the identity on that same response factor.          (6.8)
```

The first expression repeatedly resamples a posterior chain; the second
collects `N` fresh observations of one fixed source.  Replacing one by the
other is an unlicensed relative-independent gluing.

For completeness, the relative-entropy statement has the same sharp
boundary.  If `h` is a bounded source density and

```text
M_N=C_Nh=E(h(X)|U_1,...,U_N),                         (6.9)
```

then

```text
D(hmu||mu)-D(M_N Law(U^N)||Law(U^N))
 =E[M_N D(Posterior_h(X|U^N)||Posterior(X|U^N))]
 >=0.                                                (6.10)
```

Equality at a finite `N` holds exactly when `h(X)=M_N(U^N)` almost surely,
equivalently when `h` lies in the multiplicative domain of the posterior
conditional-expectation map.  Since `M_N->E(h|mathcal R)` and `h` is
bounded,

```text
lim_N D(M_N Law(U^N)||Law(U^N))
 =int E(h|mathcal R) log E(h|mathcal R)dmu.           (6.11)
```

Thus a response-factor density has asymptotically vanishing Petz loss,
but no finite equality is implied.

### 6.1 Exact noisy-XOR calculation

Let `X,Y,Z` be fair signs with

```text
P(x,y,z)=2^(-3)(1+rho xyz),       0<|rho|<1.          (6.12)
```

Put `S=YZ`.  Then

```text
Cx=rho S,       C*S=rho x,
Px=rho^2x,      RS=rho^2S,                             (6.13)
```

and `R` kills the centered one-coordinate functions `Y` and `Z`.  Thus

```text
<S,(R-R^2)S>=rho^2(1-rho^2)>0.                       (6.14)
```

For `N` arms the sufficient observations are `S_1,...,S_N`, conditionally
iid with

```text
P(S_j=s|X=x)=(1+rho xs)/2.                           (6.15)
```

Their posterior mean is

```text
M_N=E(X|S_1,...,S_N)
 =tanh[atanh(rho) sum_(j=1)^N S_j].                  (6.16)
```

By sign symmetry,

```text
P_Nx=p_Nx,       p_N=E(M_N^2).                       (6.17)
```

Every word `(S_1,...,S_N)` has positive probability under both source
signs, so `p_N<1` for every finite `N`.  Since the empirical mean has sign
`X rho` almost surely, `p_N->1`.  Equations (6.13)--(6.17) give an exact
full-support stress against finite Petz attainment.

---

## 7. Proper-role coalitions and the arity floor

Write one arm as `U_j=(Y_j,Z_j)`.  Pairwise independence of `lambda`
means

```text
(pi_Y)_*kappa_x=mu,
(pi_Z)_*kappa_x=mu                for mu-a.e. x.      (7.1)
```

Under `Theta_N`, different arms are conditionally independent over `X`.
Consequently, if from each arm one retains `Y_j`, or `Z_j`, or nothing,
but never both coordinates, then

```text
Law(X,(U_j|J_j)_(j<=N))
 =mu tensor product_(j<=N)mu^J_j,
J_j proper subset {Y,Z}.                              (7.2)
```

### Proposition 7.1 (multirow proper-coalition blindness)

Every bounded statistic recoverable from an observation as in (7.2) is
constant.  Hence any informative multirow decoder contains both remote
roles from at least one arm and has physical arity at least three.

#### Proof

Condition on `X=x`.  By (7.1), the retained marginal of each arm is the
same product marginal for every `x`; by conditional independence their
joint law is also independent of `x`.  This proves (7.2), from which the
recovery assertion is immediate.  QED.

Thus Petz hardening cannot itself produce a lower-order statistic.  It
uses repeated copies of the pure two-role response.  Coordinate
identifications between arms could lower the physical arity, but those
are arithmetic properties of the chosen time rows, not consequences of a
channel equality.

### 7.1 Same anchor versus same remote coalition

All rows in (0.1) share the anchor time zero.  That is why the legal
two-row construction realizes the remote-side operator `R=CC*`.

The source-side operator `P=C*C` is a posterior square: it needs two
source copies conditionally joined over the **same complete remote pair**.
Two translated rows

```text
{t,t+a_m,t+b_m},       {s,s+a_k,s+b_k}               (7.3)
```

share two sites only if two oriented differences in the original rows are
equal.  Indeed, subtracting the two shared-site equalities gives such an
equality; conversely an equal oriented difference aligns the two sites by
a translation.

There are separated superlacunary rows for which all nonzero oriented
differences occurring in all rows are distinct.  For example, assign the
two nonzero entries of successive rows from a sufficiently superincreasing
sequence.  Concretely, use powers `2^e` whose successive exponents differ
by at least two: `2^b-2^a` has a binary block which uniquely records the
two endpoints and is never another selected power.  Distinct translated
rows then meet in at most one site.  Thus the posterior square, and a
fortiori its iterates, is not an ordinary scalar-power configuration
available from an arbitrary bad row.

Aligning only one remote site is always possible by translation, but it
moves the two anchors apart and leaves a four-site boundary.  It does not
realize `C*C` and does not lower a triple correlation to a pair
correlation.

---

## 8. Forward/adjoint slabs do not create Petz equality

In the genuine same-row hierarchy let

```text
C_d:H_d->H_d^(tensor2),       P_d=C_d^*C_d,           (8.1)
```

and let `J_d:H_(d-1)->H_d` be any certified old-face embedding.  The
forward and adjoint identities are

```text
C_dJ_d=J_d^(tensor2)C_(d-1),
C_d^*J_d^(tensor2)=J_dC_(d-1)^*.                     (8.2)
```

Therefore

```text
P_dJ_d=J_dP_(d-1),                                   (8.3)

<J_df,(I-P_d)J_df>=<f,(I-P_(d-1))f>.                (8.4)
```

The one-sample Petz loss of every persistent statistic is copied exactly
through all complete slabs.  It is neither squared nor decreased.

Fresh same-anchor rows instead produce the experiments `P_N` of Section
6.  Their asymptotic hardening uses an increasing number of complete
coalitions and is compatible with (8.4).  No forward/adjoint identity
projects an all-role decoder onto a proper Hoeffding face; by (7.2), every
such projection is actually independent of the source.

One may form the abstract powers `P^k` and `R^k` inside the limiting
Hilbert spaces.  Those are legitimate contractions, but their probabilistic
realization uses posterior or predictive resampling.  Unless the required
shared faces are present as literal time coordinates, they are not new
off-diagonal rows of the single `T`.

---

## 9. Legality ledger for two and three rows

Every operation used above has the following scalar-power representative.

1. A same-anchor two-arm law uses exactly
   `{0,a_m,b_m,a_k,b_k}`.
2. A three-arm law uses exactly the seven times in (5.2).
3. The cross unitary coefficient (4.4) is an ordinary four-time
   correlation.
4. A sum-grid composition uses literal sums of row times.  It may realize
   nested forward channels, but it does not turn a conditional resampling
   into a same-index graph identity.
5. Rerooting a row subtracts one of its entries from every entry and is a
   common scalar translation.  It is valid for negative and interlaced
   times.

The following operations have **not** been used as graph laws.

1. The posterior square defining a probabilistic realization of `C*C`.
2. The Markov gluing which replaces the actual `Theta_3` by two copies of
   its pair marginal conditionally independent over `U_2`.
3. Identification of `L2(nu_m)` with `L2(nu)` across the singular boundary.
4. A convex average or full-group matching of different graph rows.
5. A partition whose atoms depend on `a_m,b_m` inside an application of
   mixing.

For cross-separated rows, transferring (4.4) from `nu_m` to the product
base `nu` would require control of the same four primitive times.  On the
product base, coordinatewise twofold mixing gives

```text
<h,h o A_(mk)>_(mu^2)->0                              (9.1)
```

for every fixed centered full tensor `h`.  On the graph base, its nested
limit is `<h,Rh>`, which can be nonzero.  The difference is exactly an
uncontrolled four-point correlation.  Weak convergence of `nu_m` controls
only a fixed test, while `h(h o A_(mk))` moves with both rows.

Signed or superlacunary rows do not improve this ledger.  Absolute
separation suffices to choose the nested arms, and superlacunarity makes
the shared-face requirement in Section 7 still less likely.

---

## 10. Mandatory adversarial models

### 10.1 Noisy group-Latin channels

Let `G` be a finite abelian group.  Take independent uniform `X,Y` and an
independent noise `E` with full-support law `w`, and put

```text
Z=X-Y+E.                                              (10.1)
```

Every pair among `X,Y,Z` is independent uniform.  From `(Y,Z)` one sees
`X+E=Y+Z`.  On a nontrivial character `chi`, the source Petz operator has
eigenvalue

```text
|w_hat(chi)|^2.                                      (10.2)
```

For a nondegenerate full-support `w`, this can lie strictly between zero
and one.  Repeated arms recover the response class asymptotically, but no
finite number gives exact recovery.  At `w=delta_0`, (10.1) is the hard
Latin endpoint: the full pair `(Y,Z)` recovers `X`, while neither proper
one-coordinate coalition does.  Hence even exact full-coalition Petz
equality does not imply the lower-order localization requested in
Proposition 7.1.

These are static channel stresses, not claimed off-diagonal clusters of
one mixing transformation.

### 10.2 Bernoulli power graphs

The Bernoulli calculation (3.10) uses actual singular graph laws of one
all-orders-mixing automorphism.  At complete resolution every `C_m` is
unitary.  At every fixed cylinder resolution the separated graph channel
converges to the product channel, so on centered functions

```text
C=0,       P=0,       R=0.                           (10.3)
```

Thus perfect finite graph recovery can disappear completely at the
boundary even when the limiting system has no multiple-mixing defect.
This rules out any semicontinuity principle based only on invertibility,
mixing, or graph singularity.

### 10.3 Rokhlin towers and rank approximations

On a tower of height `H`, a power `T^a` transports levels
deterministically away from a boundary of relative size at most
`|a|/H` (plus the tower error).  A level partition therefore approximately
recovers the source level from the remote point when `H>>|a|`.

For the moving times `a_m,b_m`, this requires a new tower and a new level
partition whose height follows the row.  A fixed tower partition is just
a fixed finite partition and falls under (3.8).  Thus cutting-and-stacking
recovery is another realization of the moving-refinement side of (0.5),
not a uniform Petz map.  No rank assumption is present in the conjecture,
and no tower estimate here is uniform in the moving row.

### 10.4 Arbitrarily slow mixing

For each fixed partition, `epsilon_m` in (2.12) tends to zero.  The mixing
hypothesis gives no modulus uniform over a refining family, and the factor
`|I|/c` in (2.12) can diverge arbitrarily quickly.  Systems with very slow
two-point decay make this obstruction quantitative, but no example is
needed: the definition of mixing itself permits only the order

```text
partition fixed first, graph time afterward.          (10.4)
```

Any diagonal choice that first makes the partition resolve
`T^(-a_m)` or `T^(-b_m)` reverses (10.4), exactly as in (3.10).

---

## 11. Extension to a least failed order `r=s+1`

Let now `Y=X^s` and let every proper role marginal of `lambda` be product.
All formulas above remain valid with the same definitions of `C,P,R`.
The legal same-anchor `N`-arm law uses

```text
1+sN                                                 (11.1)
```

ordinary scalar powers and is conditionally iid over the anchor.

If arm `j` retains a proper role set `J_j proper [s]`, then disintegration
of the proper `(anchor union J_j)` marginal gives

```text
Law((U_j)|J_j | X=x)=mu^J_j                          (11.2)
```

independently of `x`.  Conditional independence across arms proves the
general version of (7.2).  Hence an informative decoder must contain all
`s` roles of at least one arm and has arity at least `s+1=r`.

A source posterior square would require two translated `r`-rows to share
all `s` remote times.  A globally Sidon family of rows allows at most one
shared time between distinct translates.  The legality obstruction only
strengthens as `r` grows.

Since the Petz route does not produce an order-two contradiction already
for `r=3`, no induction from `r` to `r+1` is asserted.  In particular,
asymptotic response recovery from (11.1) is not relabelled as mixing of a
lower order.

---

## 12. Quantifier and circularity audit

1. The common time is normalized to zero by an exact translation; all
   separation statements use absolute differences and include negative
   times.
2. Every `Theta_N` is obtained with `N` fixed, followed by successive
   ordinary row limits.  Only afterward may `N` increase.
3. A finite partition is fixed before graph convergence.  Equation (0.5)
   explicitly records the failure when refinement is moved across that
   limit.
4. Products of weak operator limits are never substituted for limits of
   the exact graph cocycle.  Their discrepancy is (0.7).
5. The relative posterior square, Markov gluing, and Petz recovery kernel
   are used to analyze equality conditions inside a fixed limiting
   experiment.  None is called an off-diagonal graph joining.
6. The noisy XOR and noisy Latin laws test channel implications only; they
   are not proposed counterexamples to the conjecture.
7. The Bernoulli graph audit is an actual one-`T` construction, but its
   limiting joining is product.
8. No mixing rate, finite entropy, rank, symbolic generator, absolute
   continuity, or bounded graph density is assumed.
9. Recovery from the full complementary coalition is not called a
   lower-order contradiction.  Proposition 7.1 proves that a proper-role
   recovery would be constant.
10. Nothing here assumes pairwise-independent joinings are product; the
    response channel is allowed to be nonzero throughout.

---

## 13. Registry ledger

### Proposed mechanism

Compose forward and adjoint response kernels from two or more actual graph
rows.  Use exact finite-stage reversibility and data-processing equality
to force a limiting Petz recovery or multiplicative-domain statistic, and
then localize it to a proper role coalition.

### Strongest rigorous lemmas

1. The graph/refinement limits have the exact noncommutation formula
   (0.5); full graph references are mutually singular from the limiting
   product reference.
2. Two legal nested rows realize `R=CC*`.  Three rows have the exact
   positive non-Markov defect
   `R-R^2=C(I-C*C)C*`.
3. `R^2=R` is exactly one-arm recovery of the response parameter
   `kappa_X`; `P=I` is source recovery from one full coalition.
4. The `N`-row Petz operators converge strongly to the response-factor
   projection, but finite exact recovery can fail at every `N`.
5. Any observation taking only a proper role subset from each arm is
   independent of the source.  Hence multirow Petz hardening has a strict
   physical-arity floor `r`.

### Exact unresolved step

One would need a uniform origin-sensitive passage through the singular
graph boundary which makes the exact cocycle (0.9) survive as a Petz
equality on one fixed limiting statistic.  Even that would recover at
most the response factor from a **full** complementary arm.  A second,
arithmetically stronger theorem would have to identify enough literal
times between rows to localize the decoder to a proper role coalition.

### Strength classification

Uniform Petz passage alone is a hard-response theorem and is contradicted
by actual Bernoulli graph limits without an additional nonproduct tag.
Proper-coalition localization is an order-reduction theorem: it is false
for abstract hard Latin joinings and cannot follow from channel algebra
alone.  Together the two missing statements are not weaker than the
threefold-mixing step in the required generality.

### Concrete tests

Full-support noisy XOR; noisy finite-group Latin channels; actual Bernoulli
power graphs with moving cylinder radius; exact cross-row coordinatewise
power cocycles; globally Sidon and signed superlacunary rows; Rokhlin tower
level recovery; and arbitrary slow fixed-partition convergence.

### Adversarial objections remaining

The positive defect (0.7) may be stored in the conditional dependence of
the outer arms given the middle arm.  Finite graph recovery uses partitions
moving with the row.  Multiarm response recovery needs a complete arm and
never descends below order `r`.  No legal scalar-power configuration
realizes the posterior square for arbitrary rows, and no available
estimate transfers the singular graph-base cocycle to the product base.

**Status.** Completed multirow/Petz audit; no threefold-mixing or all-orders
descent is claimed.
