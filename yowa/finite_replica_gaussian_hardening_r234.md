# R-234: finite replica hardening, the odd/even Walsh split, and loss of the anchor under grid alignment

## 0. Outcome

This note asks whether finitely many fixed-anchor replicas can turn a soft
order-three defect into a forbidden two-point correlation without taking an
infinite empirical limit or exchanging graph-stage limits.

There is a sharp positive statement and an equally sharp obstruction.

* In the binary noisy-parity kernel, the joint empirical statistic of the
  two remote roles hardens the anchor at the exact rate

  ```text
  ||N^(-1) sum_a Y_a Z_a-rho X||_2^2=(1-rho^2)/N.      (0.1)
  ```

  Majority, or the exact likelihood ratio, therefore recovers `X` with
  error tending to zero at finite replica counts.
* No role-local processing hardens the top interaction.  The operator from
  the `Y` bundle to the `Z` bundle weighted by `X` is diagonal on the odd
  Walsh levels and has norm exactly `|rho|` for every `N`.  Normalized
  Rademacher/Gaussian sums, local majorities, shared-randomness
  polarizations, and arbitrary bounded local functions are all covered by
  this one calculation.
* The two role bundles themselves already have maximal correlation
  `rho^2` when `N>=2`.  This is the squared replica signal.  In an orbit
  chart, however, the two bundles have different moving internal shapes.
  Pairwise separation does not make them two common translates of fixed
  observables.
* Forcing a common shape by passing to a literal additive square destroys
  the common anchor.  The aligned correlation has the form

  ```text
  <F_n,U^(b_m-a_m)F_n>,                                (0.2)
  ```

  and ordinary mixing sends it to zero when the inner shape `F_n` is
  frozen.  The positive squared signal and the aligned signal are different
  four-cell configurations, not two evaluations of the same moment.
* The full-support square `eta_2` of R-228 makes the distinction exact.  Two
  crossing lines are conditionally independent over their shared cell and
  give crossed moment `rho^2`, while the corresponding remote-pair
  functions in two parallel independent rows have correlation zero.  This
  same law satisfies every base-to-square forward and adjoint channel
  identity and every parallel pair-face identity.
* Finally, for every fixed dimension `N` and all sufficiently small nonzero
  `rho`, there is an explicit full-support sign law on `[3]^N` for which
  every axis line is `P_rho` and, at every cell, all `N` crossing axis lines
  are conditionally iid over that cell.  The law is invariant under the
  full Hamming-cube symmetry.  With a superlacunary additive labeling it is
  translation-consistent; the local stationary extension theorem R-188
  therefore realizes it exactly at literal, arbitrarily separated powers
  of one invertible mixing finite-state Markov shift.

The last construction changes the system and requires a smaller
neighborhood of `rho=0` when `N` grows.  It is not an all-depth
off-diagonal tower for one fixed transformation.  Its precise force is that
no fixed-finite-replica proof can use only line laws, conditional iid
bouquets, finite sum-grid commutation, stationarity, positivity, or local
mixing realization.  A successful hardening argument has to use unbounded
coherence of the marked graph sequence in the same system, together with a
new way of retaining the shared anchor after rigid block alignment.

Throughout, signs are real and `0<|rho|<1` unless an endpoint is explicitly
mentioned.

---

## 1. The exact fixed-anchor BSC star

First record the general part which does not use binary symmetry.  If
`kappa_x` is a conditional remote-row kernel, `W` is any bounded statistic
of one row, and

```text
q(x)=int W(y)kappa_x(dy),                              (1.0)
```

then for conditionally iid replicas `W_1,...,W_N` over the same anchor,

```text
||N^(-1)sum_aW_a-q(X)||_2^2
 ={1 over N}int Var_(kappa_x)(W)dmu(x).                (1.0a)
```

Thus finite empirical hardening always estimates the fixed response
`q(X)`.  It estimates a chosen anchor sign only under the additional full
response identity `q=rho X`.  This distinction is essential: a visible
three-sign marginal `P_rho` by itself determines only
`E(q|sigma(G))=rho G` for the visible anchor sign `G`, not the response
conditional on the whole anchor state.

Let `X` be a fair sign.  Conditional on `X`, take iid pairs

```text
(Y_a,Z_a),                 1<=a<=N,
P(Y_a=y,Z_a=z|X=x)=1/4(1+rho x y z).                  (1.1)
```

Equivalently, take iid fair `Y_a`, iid signs `E_a` of mean `rho`, all
independent of `X`, and put

```text
Z_a=X Y_a E_a.                                        (1.2)
```

Every proper pair among `X,Y_a,Z_a` is independent.  Formula (1.1) is the
conditional kernel of

```text
P_rho(x,y,z)=2^(-3)(1+rho xyz).                       (1.3)
```

For `A subset [N]`, write

```text
chi_A(Y)=product_(a in A)Y_a,
chi_A(Z)=product_(a in A)Z_a.                         (1.4)
```

### Proposition 1.1 (complete Walsh table)

For `epsilon in {0,1}` and `A,B subset [N]`,

```text
E[X^epsilon chi_A(Y)chi_B(Z)]
 =1_(A=B) rho^|A| 1_(epsilon+|A| is even).            (1.5)
```

#### Proof

Using (1.2), the product in (1.5) is

```text
X^(epsilon+|B|) chi_(A triangle B)(Y) chi_B(E).       (1.6)
```

The fair independent `Y` signs kill it unless `A=B`.  In that case the
`E` expectation is `rho^|A|`, and the fair `X` expectation is nonzero
exactly when `epsilon+|A|` is even.  QED.

This elementary table simultaneously audits all normalized-sum and local
nonlinear proposals below.

### Theorem 1.2 (odd top channel and even pair channel)

Let `F in L^2(Y_1,...,Y_N)` and
`G in L^2(Z_1,...,Z_N)`, with Walsh coefficients `hat F(A)` and
`hat G(A)`.  Then

```text
E[X F(Y)G(Z)]
 =sum_(|A| odd) rho^|A| hat F(A)hat G(A),             (1.7)

E[F(Y)G(Z)]-EF EG
 =sum_(A nonempty, |A| even)
       rho^|A| hat F(A)hat G(A).                      (1.8)
```

Consequently

```text
|E[XFG]|<=|rho| ||F||_2||G||_2,                       (1.9)
```

and, for centered `F,G`,

```text
|E[FG]|<=rho^2 ||F||_2||G||_2       (N>=2).           (1.10)
```

Both constants are exact: (1.9) is attained by
`F=Y_1,G=Z_1`, and (1.10) by
`F=Y_1Y_2,G=Z_1Z_2`.  For `N=1`, the `Y` and `Z` bundles are independent.

#### Proof

Expand both functions in the orthonormal Walsh bases and use (1.5).
The diagonal multiplier in (1.7) has largest absolute entry `|rho|`, on
level one.  In (1.8), centering removes the empty set and the smallest
available even level is two, whose multiplier is `rho^2`.  Cauchy--Schwarz
proves the bounds and the displayed characters prove equality.  QED.

Theorem 1.2 remains valid with an independent public random seed: condition
on the seed, apply (1.9), and integrate using Cauchy--Schwarz.  Thus shared
random signs used only to polarize a statistic do not create an amplified
role-local term.

---

## 2. Gaussian sums, local majority, and the joint likelihood decoder

### 2.1 Normalized sums saturate but do not amplify

For a deterministic sign vector `epsilon=(epsilon_a)`, put

```text
G_epsilon=N^(-1/2)sum_a epsilon_aY_a,
H_epsilon=N^(-1/2)sum_a epsilon_aZ_a.                 (2.1)
```

Their `L^2` norms are one, and Proposition 1.1 gives exactly

```text
E[XG_epsilon H_epsilon]=rho.                          (2.2)
```

Thus every Rademacher polarization saturates (1.9) and none exceeds it.
For the unweighted sums, conditional on `X=x`, the multivariate CLT gives a
centered bivariate Gaussian with correlation `rho x`.  Hence

```text
lim_(N->infinity)
 E[X sgn(G_1)sgn(H_1)]
 ={2 over pi}arcsin(rho),                             (2.3)
```

which has absolute value strictly smaller than `|rho|` for
`0<|rho|<1`.  The same calculation is the asymptotic local-majority test.
The exact finite-`N` inequality already follows from (1.9), without using
the CLT.

### 2.2 The crossed empirical mean really does harden

Define the joint statistic

```text
S_N=N^(-1)sum_aY_aZ_a.                                (2.4)
```

By (1.2), `Y_aZ_a=XE_a`, and therefore

```text
E(XS_N)=rho,
||S_N-rho X||_2^2=(1-rho^2)/N,
||S_N||_2^2=rho^2+(1-rho^2)/N.                       (2.5)
```

In particular the normalized correlation of `S_N` with `X` is

```text
{rho over sqrt(rho^2+(1-rho^2)/N)} ->sgn(rho).        (2.6)
```

For odd `N`, the majority decoder

```text
D_N=sgn(rho) sgn(sum_aY_aZ_a)                        (2.7)
```

satisfies, by Hoeffding (or the weaker exact Chebyshev ledger),

```text
P(D_N!=X)<=exp(-N rho^2/2),
P(D_N!=X)<=(1-rho^2)/(N rho^2).                      (2.8)
```

The exact posterior mean is

```text
E[X|Y,Z]
 =tanh(atanh(rho) sum_aY_aZ_a).                       (2.9)
```

So finite-replica hardening is real.  It is a joint operation on the two
remote role bundles.

### 2.3 Polarization does not localize the decoder

If `epsilon_a` are independent public Rademacher signs, then pointwise

```text
S_N=E_epsilon[G_epsilon(Y)H_epsilon(Z)].              (2.10)
```

Every integrand on the right has top correlation exactly `rho`, by (2.2).
The improved normalized correlation in (2.6) comes from cancellation of the
conditional noise in the average, not from a single product of a `Y`-local
and a `Z`-local observable.

More generally, if a joint statistic has a finite separated expansion

```text
D(Y,Z)=sum_l F_l(Y)G_l(Z),                            (2.11)
```

then Theorem 1.2 gives

```text
|E(XD)|<=|rho| sum_l||F_l||_2||G_l||_2.              (2.12)
```

Thus a likelihood polynomial may harden only by retaining a genuinely
multi-term cross-role operation.  Calling (2.11) one local observable for
either role would merge two moving time blocks and would no longer be a
two-point use of mixing.

---

## 3. Literal orbit replicas and the moving-shape ledger

Let `T` be an invertible mixing transformation, let `G` be a fair sign,
and suppose a normalized order-three row has times

```text
(0,a_m,b_m),
min(|a_m|,|b_m|,|a_m-b_m|)->infinity,                 (3.1)
```

with sign law converging to `P_rho`.  In addition, assume the full
conditional response identity for the limiting fixed-anchor kernel,

```text
E(YZ|x)=rho G(x).                                      (3.1a)
```

This is exactly the strengthened homogeneous BSC package used in R-217;
without (3.1a), the same argument reconstructs the general response `q`
from (1.0), not `rho G`.  Put

```text
H_m=(G o T^(a_m))(G o T^(b_m)).                       (3.2)
```

The fixed-anchor ordered-replica theorem gives, for every fixed `N`, a
selection of distinct late stages whose finite moments approximate the BSC
star.  In particular one may arrange

```text
<G,H_(m_j)> approximately rho,
<H_(m_j),H_(m_k)> approximately rho^2       (j!=k).   (3.3)
```

Therefore

```text
A_N=N^(-1)sum_(j<=N)H_(m_j)                           (3.4)
```

is a literal finite sum of products of powers of `T`, and its limiting
ledger is exactly

```text
||A_N-rho G||_2^2=(1-rho^2)/N.                       (3.5)
```

At a finite graph selection, (3.5) holds with an arbitrarily small
additional error.  This is an origin-preserving finite empirical decoder;
no independent product copy has been inserted.

The squared role-bundle witness for two replicas is

```text
Y=(G_(a_m),G_(a_l)),       Z=(G_(b_m),G_(b_l)),
E[(Y_1Y_2)(Z_1Z_2)] approximately rho^2.             (3.6)
```

But the two binary blocks in (3.6) are common translates of the same fixed
shape only if, for some `q`,

```text
{b_m,b_l}={a_m+q,a_l+q}.                              (3.7)
```

Equivalently, either the two role gaps `b_j-a_j` agree, or the crossed
matching satisfies `a_m+b_m=a_l+b_l`.  Neither alternative follows from
pairwise separation.  Superlacunary choices of all the `a_m,b_m` exclude
both alternatives on every pair.  For `N` replicas the exact requirement
is the equally unsupported congruence of finite multisets

```text
{b_(m_j):j<=N}={a_(m_j)+q:j<=N}.                     (3.8)
```

Hence (3.6) is a correlation of two moving, generally noncongruent blocks.
Ordinary twofold mixing is not uniform over such moving internal shapes.

---

## 4. What literal grid alignment does to the shared anchor

The additive square does produce congruent blocks, but they no longer share
an anchor.  With

```text
F_n=(G o T^(a_n))(G o T^(b_n)),
d_m=b_m-a_m,                                           (4.1)
```

the two aligned remote pairs in the physical sum grid are

```text
U^(a_m)F_n,                 U^(b_m)F_n.               (4.2)
```

Their correlation is exactly

```text
<F_n,U^(d_m)F_n>.                                     (4.3)
```

For each fixed `n`, `F_n` is one fixed bounded observable and
`|d_m|->infinity`.  Twofold mixing therefore gives

```text
lim_(m->infinity)<F_n,U^(d_m)F_n>=(int F_n dmu)^2.    (4.4)
```

The inner pair is separated, so `int F_n dmu->0`.  Consequently

```text
lim_(n->infinity)lim_(m->infinity)
 <F_n,U^(d_m)F_n>=0.                                  (4.5)
```

In contrast, the positive value `rho^2` in (3.6) comes from two rows which
both contain the same literal anchor at time zero.  Translating a whole
row to align its internal shape translates its anchor as well.  Equating
(3.6) and (4.3) is therefore not commutation of powers; it is an invalid
replacement of a crossing bouquet by parallel faces, or equivalently an
exchange of two graph-stage limits.

All signs of the times are allowed in this argument.  Only absolute
divergence of `d_m` is used in (4.4).

---

## 5. The full-support `3 by 3` stress passes the complete finite channel

The square `eta_2` of R-228 makes the preceding distinction inside one
positive finite law.  It exists for `|rho|<1/3`; every row and column has
law `P_rho`, every pair of parallel complete rows and every pair of
parallel complete columns is independent, and all forward and adjoint
base-to-square channel identities hold.

Fix a cell `B=X_(ij)` and let

```text
A=product_(t!=j)X_(it),
D=product_(s!=i)X_(sj).                                (5.1)
```

Proposition 3.1 of R-232 proves the stronger complete statement that the
crossing row and column are conditionally independent over `B`.  Hence

```text
E(A|B)=rho B,
E(D|B)=rho B,
E(AD)=rho^2.                                          (5.2)
```

This is exactly the `N=2` shared-anchor BSC star and exactly the proposed
crossed GNS square.

Now take two distinct parallel rows `i,k` and the same two remote columns
`j',j''`.  Put

```text
A_i=X_(ij')X_(ij''),       A_k=X_(kj')X_(kj'').       (5.3)
```

The complete rows are independent, and a proper pair in one `P_rho` row
has mean zero.  Therefore

```text
E(A_iA_k)=E(A_i)E(A_k)=0.                              (5.4)
```

Equations (5.2)--(5.4) are the finite probabilistic version of
(3.6)--(4.5): crossing lines retain the shared-anchor square, whereas
parallel aligned copies lose it.  Since `eta_2` is strictly positive and
satisfies both full channel orientations, no Cauchy--Schwarz equality,
conditional-square identity, normalized Gaussian calculation, or
two-direction finite sum-grid identity can identify these two moments.

This square is not asserted to be an all-depth graph cluster of one fixed
mixing system.  It is an exact audit of every finite identity used in the
proposed two-replica hardening step.

---

## 6. An arbitrary finite conditional-iid bouquet cube

The preceding two-direction stress has a useful all-finite-dimensional
extension.  It deliberately keeps only the identities relevant to a
finite bouquet: line laws, conditional iid crossing replicas, literal cell
commutation, pairwise cell independence, positivity, and symmetry.  It
does not claim the full R-151 slab channel at all depths.

Let

```text
V=[3]^N={0,1,2}^N.                                    (6.1)
```

For `v in V` and a direction `a in [N]`, let `L(v,a)` be the three-cell
axis line through `v`; it depends only on the coordinates of `v` other
than `a`.  For nonempty `A subset [N]`, define the symmetric-difference
boundary

```text
B(v,A)=triangle_(a in A)L(v,a).                       (6.2)
```

For `|A|=k`, this set consists of the `2k` noncentral neighbors of `v` in
the selected directions, and also of `v` itself exactly when `k` is odd.

### Lemma 6.1 (uniqueness of a nontrivial bouquet boundary)

If `|A|>=2`, then the set `B(v,A)` determines both `v` and `A`.

#### Proof

Every point of `B(v,A)` lies at Hamming distance at most one from `v`.
Choose two distinct directions `a,b in A`.  The two noncentral points on
the `a`-line have as their common radius-one centers exactly the three
points of that line.  The analogous pair on the `b`-line has centers on
the `b`-line.  These two lines meet only at `v`.  Thus `v` is the unique
point whose radius-one Hamming ball contains `B(v,A)`.  Once `v` is known,
the directions represented by its noncentral neighbors are exactly `A`.
QED.

For a subset `S subset V`, let `chi_S(x)=product_(w in S)x_w`.  Prescribe
Walsh moments by

```text
m(empty)=1,
m(L)=rho                                      for every axis line L,
m(B(v,A))=rho^|A|                            for |A|>=2,
m(S)=0                                       otherwise.      (6.3)
```

Lemma 6.1 makes this well-defined; a one-direction boundary is just a line
and has three possible choices of its marked center.

Define a density relative to fair product measure on `{+-1}^V` by

```text
D_(N,rho)(x)=sum_(S subset V)m(S)chi_S(x).             (6.4)
```

### Theorem 6.2 (full-support finite bouquet cube)

For every fixed `N`, there is `delta_N>0` such that
`0<|rho|<delta_N` makes (6.4) a strictly positive probability density.
Its law has all of the following properties.

1. Every cell is fair and every pair of distinct cells is independent.
2. Every axis line has law `P_rho`.
3. At every `v`, conditional on `X_v`, the `N` pairs of noncentral cells
   on the `N` crossing lines through `v` are iid with kernel (1.1).
4. The law is invariant under independent permutations of the three labels
   on every coordinate and under permutations of the `N` directions.

#### Proof

There are `N3^(N-1)` distinct lines and, by Lemma 6.1,
`3^N binom(N,k)` distinct marked boundaries of size `k>=2`.  Hence

```text
sum_(S nonempty)|m(S)|
 <=N3^(N-1)|rho|
   +3^N sum_(k=2)^N binom(N,k)|rho|^k.                (6.5)
```

Choose `delta_N` so that the right side is less than one.  Then
`D_(N,rho)>0` pointwise.  Its integral is one because every nonempty Walsh
character has fair mean zero.  Orthogonality of Walsh characters shows
that its moments are exactly (6.3).

No listed boundary has size one or two, proving item 1.  The only nonempty
listed boundary contained in one axis line is the whole line itself, so
the proper line moments vanish and the full moment is `rho`; Walsh
inversion proves item 2.

Let `U_v` be the union of the `N` lines through `v`.  A listed boundary of
size at least two contained in `U_v` has every point in the radius-one ball
of `v`; Lemma 6.1 forces its marked center to be `v`.  The only listed
lines contained in `U_v` are the lines through `v`.  Thus the marginal
density on `U_v` is

```text
sum_(A subset [N])rho^|A|chi_(B(v,A))
 =product_(a=1)^N(1+rho chi_(L(v,a))).                (6.6)
```

After conditioning on the common cell `X_v=x`, the remaining two cells on
different axes are disjoint, and (6.6) factors into the `N` kernels
`1+rho xyz`.  This proves item 3.  The collection in (6.3) and all its
coefficients are invariant under the stated Hamming-cube automorphisms,
proving item 4.  QED.

The likelihood and empirical calculations of Sections 1--2 therefore hold
simultaneously at every cell of one actual finite array.  Since the array
has full support, no deterministic finite nonlinear identity is hidden in
the construction.

---

## 7. Exact realization at separated powers of one mixing generator

The cube in Theorem 6.2 also passes a finite one-generator test.

Choose positive integers

```text
a_1,b_1,a_2,b_2,...,a_N,b_N                          (7.1)
```

so superlacunary that every relation with coefficients in
`{-2,-1,0,1,2}` is trivial, and so that every nonzero such combination has
absolute value above a prescribed gap `L`.  Label the cells by

```text
tau(v)=sum_(j=1)^N
 [1_(v_j=1)a_j+1_(v_j=2)b_j].                        (7.2)
```

These are literal additive sum-grid times, and distinct cells have gaps
above `L`.

### Lemma 7.1 (translation consistency)

Under the labeling (7.2), the law of Theorem 6.2 satisfies

```text
E chi_A=E chi_(A+t)                                   (7.3)
```

whenever `A,A+t subset tau(V)`.

#### Proof

For a singleton, both moments are zero.  Suppose `A` has at least two
points.  Translation gives a bijection `phi` between the corresponding
cell sets with

```text
tau(phi(v))-tau(phi(w))=tau(v)-tau(w).                (7.4)
```

Superlacunary dissociation separates every coefficient of every `a_j,b_j`
in (7.4).  Writing the three coordinate labels as
`e(0)=(0,0),e(1)=(1,0),e(2)=(0,1)`, one obtains

```text
e(phi(v)_j)-e(phi(w)_j)=e(v_j)-e(w_j)                (7.5)
```

for every `j`.  Hence `phi(v)_j` depends only on `v_j`, and on the labels
which occur in `A` it is an injective partial permutation.  Extend it to
some `sigma_j in S_3`.  Then

```text
phi(v)=(sigma_1(v_1),...,sigma_N(v_N))                (7.6)
```

on `A`.  The Hamming symmetry in Theorem 6.2 gives (7.3).  QED.

We now use the exact local stationary extension theorem R-188:

> For a fixed finite `F subset Z`, every probability law on
> `{+-1}^F` which is sufficiently close to fair product and whose Walsh
> moments agree on all integer-translate subsets is the exact `F`-marginal
> of a two-sided invertible mixing finite-state Markov shift.  The realizing
> shift has full support.  This follows from the finite-range Gibbs moment
> map; at the Bernoulli point its pressure Hessian is the identity on
> translation classes.

As `rho->0`, (6.4) converges uniformly to the fair density.  Shrinking
`delta_N` once more, Lemma 7.1 and R-188 yield:

### Corollary 7.2 (mixing finite-window realization)

For every fixed `N` and gap `L`, and every sufficiently small nonzero
`rho`, there are one standard two-sided mixing finite-state Markov shift
`(Omega,nu,T)`, one fair coordinate sign `G`, and the additive times (7.2)
such that

```text
Law_nu((G o T^(tau(v)))_(v in [3]^N))
```

is exactly the law of Theorem 6.2.

This is an actual invertible mixing `Z`-system and every time is a literal
power of its one generator.  The system, interaction range, observable,
and allowed neighborhood of `rho=0` depend on `N` and `L`.  Therefore the
corollary is not an off-diagonal counterexample and says nothing about one
fixed `rho` through unbounded depth.  It proves, however, that every fixed
finite bouquet/likelihood/Gaussian argument based only on the identities
listed in Theorem 6.2 has a genuine mixing one-generator stress model.

---

## 8. Strength classification and reopen condition

The strongest surviving positive lemma is the literal empirical decoder
(3.4)--(3.5): a fixed anchor observable can be approximated strongly by a
finite average of products at `2N` separated orbit times.  The exact
unresolved conversion is

```text
joint cross-role decoder with a common anchor
        -> two congruent fixed-shape blocks retaining that anchor.       (8.1)
```

Pairwise separation gives no congruence, while additive alignment translates
the anchor and changes the moment, as (4.3)--(4.5) and the positive square
(5.2)--(5.4) prove.  Postulating that (8.1) is harmless would be a uniform
moving-block form of multiple mixing, not a consequence of ordinary
twofold mixing.

The route can be reopened only with an origin-specific identity which

1. is valid for the same fixed transformation and marked bad sequence at
   unboundedly many replica depths;
2. retains the common-anchor empirical response after producing congruent
   blocks, rather than replacing crossing lines by parallel faces;
3. gives a fixed bounded observable before the final separation tends to
   infinity; and
4. is not one of the finite line, bouquet, commutation, positivity,
   stationarity, Gaussian, likelihood, forward-channel, or adjoint-channel
   identities passed by the stress models above.

No limit in this note is Cesaro in the original bad-row parameter, and no
claim uses an exchange between `N->infinity` and a graph-stage limit.
