# R-681 — Singular top fusion and the full-role/radius certificate wall

## 0. Outcome

This cross-synthesis does **not** prove an order drop.  It gives an exact
answer to the certificate question suggested by R-679 and R-680.

Let `r>=3` be a least failed order, let `lambda` be an ordinary cluster of
an arbitrary signed pairwise-separated graph row, and let the R-679
full-face multiplication map have a nonclosability sequence

```text
||F_q||_(L2(mu^r)) -> 0,
||F_q||_(L2(lambda)) -> sqrt(s)>0.                 (0.1)
```

After passing to one fixed finite name factor which still detects the bad
cluster, there is a possibly smaller but positive singular weight `gamma`
and finite cylinder events `A_q` with

```text
Q(A_q) -> 0,             lambdabar(A_q) -> gamma,  (0.2)
```

where `Q` is the product law of `r` independent copies of the name process.
Thus `1_(A_q)` is a literal finite-name nonclosability sequence with product
`L2` norm tending to zero and cluster `L2` norm tending to `sqrt(gamma)`.
The loss is quantified by

```text
0 < rho <= gamma <= s,                              (0.3)
```

where `rho` is any fixed finite-name testing defect retained from the bad
row.  If the chosen finite name is generating, then `gamma=s`.

The strongest new synthesis is the following **fusion-certificate-radius
inequality**.  For a finite-stage witness `0<=F_m<=1`, a randomized stopped
finite-name algorithm with output `0<=Z_m<=1`, full-role probability sum
`h_m`, radius-tail probability sum `t_(m,R)`, squared-norm testing error
`epsilon_m`, and maximal proper-face errors `delta_(m,-i)(R)`,

```text
| ||F_m||_(L2(P_m))^2-||F_m||_(L2(Q))^2 |
 <= epsilon_m +(h_m+t_(m,R))/2
                  +sum_(i=1)^r delta_(m,-i)(R).     (0.4)
```

There is no tree-size or rectangle-rank factor.  At a least failed order,
the face sum tends to zero for each **fixed** `R`.  Consequently, if the
norm gap tends to `gamma` and the testing error tends to zero, then:

```text
uniformly tight radius  => liminf h_m >= 2 gamma,    (0.5)
vanishing h_m           => liminf t_(m,R)>=2 gamma
                           for every fixed R.        (0.6)
```

In particular, a pure singular escape (`gamma=1`) forces the algorithm to
touch all `r` roles with probability tending to one under each of the two
experiments whenever its radius is uniformly tight.  A proper-role,
uniformly tight approximation to (0.2) would therefore contradict
lower-order mixing; its existence is a target-sufficient extra theorem, not
a consequence of nonclosability.

Marked monomial origin does add one exact operation, but it lands on the
other side of the dichotomy.  At graph stage `m`, a query `(k,u)` can be
redirected through a surviving role `j` as

```text
Y_(k,u)=Y_(j,u+t_(k,m)-t_(j,m)).                     (0.7)
```

This removes role `k`, preserves the common-source output and the number of
queries, and does not increase signed rectangle rank.  For each fixed block
it is also asymptotically faithful under `Q` by ordinary twofold mixing.
Its physical radius is exactly

```text
|t_(k,m)-t_(j,m)|+R,                                (0.8)
```

for a full symmetric radius-`R` block.  Thus the marked hypermonomial only
compiles the classifier into a row-dependent far reader.  Finite graph-stage
approximants move the classifier; they do not produce a fixed proper-role
witness.

Hard and soft stationary parity show that no origin-free certificate lemma
can do better.  The hard `L`-site parity carrier has the exact ledger

```text
product L2 norm             =2^(-L/2),
parity-joining L2 norm      =1,
signed tensor rank          =2^L,
positive rectangle cover   =2^((r-1)L),
one-certificate complexity =rL,
zero-certificate complexity=r,
deterministic query depth   =rL,
direct physical radius      =L-1.                    (0.9)
```

Every entry is sharp.  In particular signed tensor rank and projective
rectangle weight do not create a role omission.

## 1. Quantifiers and experiments

Let `T` be an invertible pmp transformation and let

```text
t_m=(t_(1,m),...,t_(r,m)) in Z^r,
min_(i!=j)|t_(i,m)-t_(j,m)| -> infinity.             (1.1)
```

The integers may have arbitrary signs and arbitrary chronological order.
Common translation changes none of the graph laws.  All limits below are
ordinary subsequential limits.  The ultrapower in R-679 is provenance
bookkeeping only; no certificate conclusion is an ultrafilter conclusion.
Throughout, `d_TV(P,Q)=sup_A|P(A)-Q(A)|=(1/2)||P-Q||_1`.

Suppose `r` is the least failed order.  Thus every proper subrow mixes in
every fixed finite collection of readers.  Choose a finite partition
`P` with alphabet `A` which detects the fixed bad correlation, and put

```text
X_u(x)=P(T^u x),
Y_(i,u)^(m)(x)=X_(t_(i,m)+u)(x).                     (1.2)
```

Let `nu` be the stationary law of `(X_u)_(u in Z)`.  The two experiments are

```text
P_m = law of the r rooted views of one orbit,
Q   = nu^(tensor r),                                 (1.3)
```

so `Q` keeps all temporal dependence inside a role and makes only the roles
independent.

For fixed `R` and `S subseteq[r]`, write

```text
delta_(m,S)(R)
 =d_TV((P_m)_(S,[-R,R]),Q_(S,[-R,R])).              (1.4)
```

Least-order mixing gives, in the ordinary limit,

```text
delta_(m,S)(R) -> 0       (S proper, R fixed).       (1.5)
```

No statement with `R=R_m -> infinity` is inserted into (1.5).

## 2. Finite-name localization of the fusion escape

### Theorem 2.1 (fixed-name singular carrier)

Let `lambda` be a nonproduct ordinary graph cluster at a least failed order.
There is one fixed finite partition `P` detecting the cluster such that the
joining `lambdabar` of its `r` complete name processes has

```text
lambdabar=(1-gamma)Q+gamma sigma,
0<gamma<=1,             sigma perpendicular Q,      (2.1)
sigma_I=Q_I             (I proper).                  (2.2)
```

There are events `A_q`, each in a finite block sigma field of that same
finite name, for which (0.2) holds.  If `P_m` is the original graph-row name
law, then for each fixed `q`,

```text
P_m(A_q) -> lambdabar(A_q).                          (2.3)
```

A slow ordinary diagonal `q=q(m)->infinity` can be chosen so that

```text
Q(A_(q(m))) -> 0,
P_m(A_(q(m))) -> gamma.                              (2.4)
```

Hence the indicators in (2.4) satisfy

```text
||1_(A_(q(m)))||_(L2(Q)) ->0,
||1_(A_(q(m)))||_(L2(P_m))->sqrt(gamma).             (2.5)
```

#### Proof and measurable-set audit

1. A nonproduct joining differs from product on a finite rectangle.  If the
   original witness is given by bounded functions, fixed simple-function
   approximation and the uniform telescoping bound first replace it by a
   finite collection of sets.  Let `P` be their common finite refinement.
   Thus a zero-coordinate event `E` in the `P`-name product has a fixed
   defect

   ```text
   rho=|lambdabar(E)-Q(E)|>0.                        (2.6)
   ```

2. The whole-name factor map is equivariant.  Therefore `lambdabar` is
   invariant under the diagonal name shift.  The name shift is a factor of
   the mixing transformation `T`, hence is mixing; its `r`-fold product law
   `Q` is ergodic.

3. Take the Lebesgue decomposition of `lambdabar` relative to `Q`.
   Invariance and uniqueness preserve both pieces.  The absolutely
   continuous density is invariant under the ergodic product shift and is
   therefore constant.  This gives (2.1).  Nonproductness gives
   `gamma>0`, and

   ```text
   d_TV(lambdabar,Q)=gamma>=rho.                     (2.7)
   ```

4. Every proper marginal of `lambdabar` is `Q_I` by the least-order
   hypothesis.  Taking proper marginals in (2.1) and using `gamma>0` gives
   (2.2).  No proper-role certificate has been assumed.

5. Choose a `Q`-null, `sigma`-conull measurable carrier `S`.  Let
   `F_q` be increasing finite cylinder sigma fields generating the complete
   role-name sigma field and put

   ```text
   h_q=E_(Q+sigma)(1_S|F_q),
   A_q={h_q>1/2}.                                    (2.8)
   ```

   Martingale convergence gives `h_q->1_S` in `L1(Q+sigma)`.  On
   `A_q symmetric_difference S`, the pointwise error is at least `1/2`, so
   `(Q+sigma)(A_q symmetric_difference S)->0`.  Hence
   `Q(A_q)->0`, `sigma(A_q)->1`, and (2.1) gives
   `lambdabar(A_q)->gamma`.

6. A fixed cylinder event is a finite union of rectangles of fixed block
   functions.  Ordinary graph-joining convergence therefore proves (2.3),
   with no moving reader.  Choose thresholds `M_q` with `M_q>=q` and
   `M_q` strictly increasing, after which
   the error in (2.3) is at most `1/q`, and set
   `q(m)=max{q:M_q<=m}`.  This proves (2.4) in the legal order: first fix
   `q`, then take `m`, then make the slow diagonal.  For the finitely many
   `m<M_1`, define `q(m)=1`; this does not affect any limit.

This proves the theorem.  `square`

### Relation with the R-679 singular mass

If the full joining has the R-679 decomposition

```text
lambda=(1-s)mu^r+s lambda_s,
lambda_s perpendicular mu^r,                         (2.9)
```

then `d_TV(lambda,mu^r)=s`.  Total variation contracts under the name-factor
map, so

```text
rho<=gamma<=s.                                       (2.10)
```

If the fixed finite name generates the full measure algebra, its whole-name
map is an isomorphism modulo null sets and `gamma=s`.  Without a finite
generator or a sufficient name factor, equality is not asserted.  Allowing
the finite partition itself to refine with `q` can recover the full carrier,
but then name complexity moves in addition to block radius.  That is not a
fixed-name input to R-680.

## 3. The fusion-certificate-radius inequality

Let a randomized stopped algorithm query pairs `(i,u)`.  Its external seed
has the same law in the `P_m` and `Q` experiments, is independent of the
input, and the algorithm makes only finitely many queries almost surely
under each experiment.  Write

```text
S_m = set of roles touched,
C_m = maximum |u| queried,
H_m = {S_m=[r]}.                                      (3.1)
```

Set `C_m=0` on an empty transcript.

For the two experiments put

```text
h_m=P_m(H_m)+Q(H_m),
t_(m,R)=P_m(C_m>R)+Q(C_m>R).                          (3.2)
```

Let `0<=F_m<=1` be any finite-name witness and `0<=Z_m<=1` the stopped
output.  Define

```text
a_m^2=E_Q(F_m^2),          b_m^2=E_(P_m)(F_m^2),
g_m=|b_m^2-a_m^2|,                                  (3.3)

epsilon_m=
 |E_(P_m)Z_m-E_(P_m)F_m^2|
 +|E_QZ_m-E_QF_m^2|.                                 (3.4)
```

`epsilon_m` is only a testing-bias error.  Joint `L1(P_m)+L1(Q)`
approximation is a stronger sufficient condition.

### Theorem 3.1 (fusion-certificate-radius inequality)

For every `m` and fixed `R`,

```text
g_m <= epsilon_m +(h_m+t_(m,R))/2
                   +sum_i delta_(m,-i)(R).           (3.5)
```

Equivalently,

```text
h_m+t_(m,R)
 >=2(g_m-epsilon_m-sum_i delta_(m,-i)(R))_+.         (3.6)
```

If `N_m` is the number of symbol queries and `K_m=|S_m|` is the number of
roles touched, then

```text
E_(P_m)N_m+E_QN_m
 >=E_(P_m)K_m+E_QK_m
 >=r h_m.                                            (3.7)
```

#### Proof

The triangle inequality and the definition of `epsilon_m` give

```text
g_m<=epsilon_m+|E_(P_m)Z_m-E_QZ_m|.                  (3.8)
```

Because `0<=Z_m<=1`, its expectation gap is at most the total variation of
its two output laws.  R-680 Theorem 3.1 bounds that variation by

```text
{P_m(H_m union {C_m>R})+Q(H_m union {C_m>R})}/2
 +sum_i delta_(m,-i)(R).                             (3.9)
```

The union probabilities are at most `h_m+t_(m,R)`.  This proves (3.5)--
(3.6).  On a full-role path both `K_m` and `N_m` are at least `r`, proving
(3.7).  `square`

### Corollary 3.2 (the exact trilemma)

Suppose `r` is least failed, `g_m->gamma>0`, and `epsilon_m->0`.

* If `h_m->0`, then for every fixed `R`,

  ```text
  liminf_m t_(m,R)>=2gamma.                          (3.10)
  ```

* If the radius is uniformly tight,

  ```text
  lim_(R->infinity)limsup_m t_(m,R)=0,               (3.11)
  ```

  then

  ```text
  liminf_m h_m>=2gamma,
  liminf_m(E_(P_m)N_m+E_QN_m)>=2r gamma.             (3.12)
  ```

* Hence vanishing full-role probability and uniform radius tightness cannot
  coexist with the escaping norm gap.

For `gamma=1`, both summands of `h_m`, each at most one, tend to one under
(3.11).  Likewise, if `h_m->0`, both radius-tail probabilities tend to one
for every fixed `R`.

The order of limits in (3.11) is essential: first `m` at fixed `R`, then
`R`.  No mixing rate is used.

### Exact PI version

If `P` and `Q` are two laws on complete role streams whose every proper
marginal agrees exactly, then a fixed a.s.-finite tree satisfies, after
sending `R->infinity` in (3.5),

```text
g<=epsilon+{P(H)+Q(H)}/2.                             (3.13)
```

Thus a tree which never touches all roles has testing error at least the
entire squared-norm gap.  Singular PI does **not** imply the existence of a
proper-role certificate; it implies the opposite obstruction for every
accurate classifier.

## 4. Rectangle, leaf, query, tensor, and radius ledgers

The full-role probability bound is independent of syntactic tree size.
There is nevertheless a separate exact positive-rectangle complexity bound.

### Lemma 4.1 (PI positive-rectangle bound)

Let `Lambda` be a law on `Omega_1 x ... x Omega_r` with all maximal proper
marginals equal to those of `Q=product_i nu_i`.  For a role rectangle
`R=product_i B_i`, put `p_i=nu_i(B_i)` and `q=Q(R)`.  Then

```text
Lambda(R)<=min_k product_(i!=k)p_i
          <=q^((r-1)/r),                             (4.1)
```

or, without fractional powers,

```text
Lambda(R)^r<=Q(R)^(r-1).                             (4.2)
```

If an event `A` is a disjoint union of at most `L` role rectangles, then

```text
Lambda(A)<=L^(1/r)Q(A)^((r-1)/r).                    (4.3)
```

If a randomized binary tree has at most `L` accepting leaves for almost
every seed, and its acceptance probabilities under `Lambda,Q` are
`alpha_Lambda,alpha_Q`, respectively, then the same argument gives

```text
alpha_Lambda<=L^(1/r)alpha_Q^((r-1)/r).              (4.3a)
```

Therefore

```text
L>=Lambda(A)^r/Q(A)^(r-1)                            (4.4)
```

for an exact classifier of `A` with `Q(A)>0`.  If
`e_Lambda,e_Q` are the respective probabilities (including the external
seed) that its binary output differs from `1_A`, the robust form is

```text
L >= (Lambda(A)-e_Lambda)_+^r
       /(Q(A)+e_Q)^(r-1).                            (4.5)
```

#### Proof

`R` is contained in the pullback of its `(-k)` rectangle, so the maximal
proper marginal identity gives the first inequality in (4.1).  The minimum
is at most the geometric mean, and

```text
product_k product_(i!=k)p_i=q^(r-1),                 (4.6)
```

which proves (4.2).  For disjoint rectangles of `Q`-masses `q_l`, sum
(4.1) and use Holder:

```text
sum_l q_l^((r-1)/r)
 <=L^(1/r)(sum_l q_l)^((r-1)/r).                     (4.7)
```

For each fixed seed, accepting decision-tree leaves are disjoint role
rectangles.  Integrate (4.3) over the seed and use concavity of
`x^((r-1)/r)`.  The error form follows by bounding the two acceptance
probabilities below by `(Lambda(A)-e_Lambda)_+` and above by
`Q(A)+e_Q`.  Formula (4.5) is read when its denominator is positive.  If
the denominator is zero, (4.3a) forces the numerator to be zero; a positive
numerator rules out every finite `L`.  `square`

For `F=1_A`, the exact norm form of (4.4) is

```text
L>=||F||_(L2(Lambda))^(2r)
     /||F||_(L2(Q))^(2(r-1)).                        (4.8)
```

Thus a carrier with nonzero joining norm and vanishing product norm needs
unbounded positive accepting-leaf complexity.  This is not a role deletion:
the leaves can all use every role.

### Query depth and physical radius

For an event `A` with `Q(A)>0`, if each symbol query has alphabet size
`a>=2` and worst-case depth is `d`, then
`L<=a^d`, so (4.4) gives

```text
d>=log_a(Lambda(A)^r/Q(A)^(r-1)).                    (4.9)
```

For a radius-`R` name block, let

```text
B_R=a^(2R+1).                                        (4.10)
```

Caching repeated queries leaves at most `r(2R+1)` distinct symbols and at
most `B_R^r` atom leaves.  Hence any exact radius-`R` classifier of an event
with positive `Q`-mass obeys

```text
Lambda(A)^r/Q(A)^(r-1)<=a^(r(2R+1)),                 (4.11)
R>=1/2{ log(Lambda(A)^r/Q(A)^(r-1))
                   /(r log a)-1}.                    (4.12)
```

This is a worst-case radius bound.  The probabilistic tight-radius theorem
(3.5) is stronger for randomized trees with rare far queries.
If `Q(A)=0`, the positive-rectangle bound forces `Lambda(A)=0` for every
finite-block event, so the displayed quotient is simply not used.

### Signed tensor rank is a different resource

Every function of `r` radius-`R` blocks has the slice expansion

```text
F(x_1,...,x_r)
 =sum_(a_1,...,a_(r-1))
    product_(i<r)1_(x_i=a_i) F(a_1,...,a_(r-1),x_r), (4.13)
```

so its signed algebraic tensor rank is at most

```text
B_R^(r-1).                                           (4.14)
```

A truth-table positive atom cover has at most `B_R^r` leaves.  Signed rank,
positive rectangle cover, leaf count, and full-role probability are not
interchangeable.  Cancellation can make signed rank exponentially smaller
than the positive cover, and neither rank forces any leaf to omit a role.

## 5. Marked graph provenance: the exact far-reader compiler

The zero-holonomy hypermonomial identity from R-679 has the following
finite-name shadow.

### Theorem 5.1 (one-role redirection)

Fix roles `j!=k` and a cylinder classifier `A` using the radius-`R` blocks
of all roles.  Put

```text
d_m=t_(k,m)-t_(j,m).                                 (5.1)
```

Define `Atilde_m` by replacing every occurrence of `Y_(k,u)` by
`Y_(j,d_m+u)`.  Then:

1. under the common-source graph experiment,

   ```text
   1_(Atilde_m)=1_A             P_m-almost surely;   (5.2)
   ```

2. the redirected truth-table tree never queries role `k`, makes the same
   number `r(2R+1)` of request occurrences (and no more after repeated
   coordinates are cached), and has deterministic physical radius

   ```text
   C_m=|d_m|+R;                                      (5.3)
   ```

3. if `A` has a signed rectangle expansion of rank `K`, then `Atilde_m`
   has an `(r-1)`-role expansion of rank at most `K` after the `j` and `k`
   factors are multiplied;

4. under the independent-copy experiment,

   ```text
   |Q(Atilde_m)-Q(A)|<=beta_R(d_m),                  (5.4)
   beta_R(d):=d_TV(Law_nu(B_R,B_R o shift^d),
                          Law_nu(B_R)^(tensor 2)),
   beta_R(d)->0       as |d|->infinity.              (5.5)
   ```

#### Proof

The address identity is coordinatewise:

```text
Y_(j,d_m+u)=X_(t_(j,m)+d_m+u)=X_(t_(k,m)+u)=Y_(k,u).
                                                               (5.6)
```

It is valid for negative, positive, and interlaced times.  This proves
(5.2).  A complete symmetric block includes offsets `d_m-R` through
`d_m+R`, whose maximum modulus is exactly `|d_m|+R`; requests are merely
relabeled, proving (5.3).  In each pure tensor, multiply the old `j` factor
by the shifted old `k` factor, proving the rank assertion.

Under `Q`, all unaffected roles remain independent.  The only replacement
is two independent radius-`R` role blocks by two blocks of one stationary
name process separated by `d_m`.  Twofold mixing of the name factor and
finiteness of the block alphabet give (5.5) in total variation; data
processing through the classifier gives (5.4).  `square`

### Corollary 5.2 (proper but necessarily moving carrier compiler)

Apply Theorem 5.1 to the events `A_q` from Theorem 2.1.  First fix `q`, then
let `m` make both (2.3) and (5.4) accurate.  A slow diagonal gives
deterministic classifiers `Atilde_(q(m),m)` such that

```text
P_m(Atilde_(q(m),m))->gamma,
Q(Atilde_(q(m),m))->0,                               (5.7)
P_m(H_m)=Q(H_m)=0.                                   (5.8)
```

They omit the fixed role `k`, but

```text
C_m=|t_(k,m)-t_(j,m)|+R_(q(m))->infinity.            (5.9)
```

For every fixed cutoff, their two radius-tail probabilities are eventually
one.  They therefore realize exactly the escape alternative (3.10).

This is the precise extra content of marked graph origin for certificates.
In crossed-product language, redirection is multiplication by the marked
monomial `u^(t_(k,m)-t_(j,m))`; in physical language, it moves the reader by
one row gap.  The hypermonomial becomes an escaping element in the
ultrapower, not a fixed local reader.  Nothing in zero holonomy, signed
tensor rank, or finite-stage exactness makes (5.9) tight.

For an iid name process, once the native and shifted `j` blocks are
disjoint, `beta_R(d_m)=0` exactly.  Thus even Bernoulli literal graph stages
exhibit the same sharp role-for-radius trade.

## 6. Mandatory parity adversaries

### 6.1 Hard stationary parity tail

At the relative sites `ell=0,...,L-1`, take `r-1` independent fair signs
and let the last sign be their product.  Different times are independent.  Let
`Sigma_L` be this law and `Q_L` the product law of all `rL` signs.  Every
proper role-block marginal of `Sigma_L` is exactly the corresponding
product marginal.  Define

```text
A_L={product_i X_(i,ell)=1 for every 0<=ell<L}.       (6.1)
```

Then

```text
Q_L(A_L)=2^(-L),              Sigma_L(A_L)=1.        (6.2)
```

The signed Fourier rectangle expansion is

```text
1_(A_L)=2^(-L)sum_(S subseteq[L])
                   product_(i=1)^r chi_S(X_i).       (6.3)
```

All `2^L` coefficients are nonzero.  Flattening the tensor between one role
and the other `r-1` roles gives a matrix whose columns are repeated standard
basis vectors and which contains every basis vector.  Hence

```text
signed tensor rank=2^L.                              (6.4)
```

The bounded projective rectangle weight in (6.3) is exactly one: the
coefficient absolute values sum to one, while the projective norm dominates
the sup norm of `1_(A_L)`.

A nonempty positive rectangle contained in `A_L` must be a singleton in
every role.  Indeed, after fixing values in the other roles the parity
equations determine the remaining entire `L`-bit word uniquely.  Since the
support has `2^((r-1)L)` points,

```text
positive rectangle cover=2^((r-1)L).                (6.5)
```

This attains (4.4) with equality.  On an accepting input every one of the
`rL` bits must be read, since flipping any unread bit changes acceptance.
One failed time equation gives a rejecting certificate of `r` bits.  Thus
all identities in (0.9) follow, including

```text
positive cover=(signed rank)^(r-1),
C_1=r log_2(signed rank),
||1_(A_L)||_(L2(Q_L))=(signed rank)^(-1/2).           (6.6)
```

The infinite stationary hard-parity joining is singular to `Q`; the events
`A_L` are its explicit nonclosability sequence.  By (3.13), any accurate
randomized approximation has the sum of its two full-role probabilities
at least `2(1-2^(-L)-o(1))`.  Thus both probabilities tend to one.  There is
no hidden proper-role certificate.

### 6.2 Soft stationary parity tail

Fix `0<|rho|<1`.  Independently at each time use

```text
P_rho(x_1,...,x_r)=2^(-r)(1+rho product_i x_i).      (6.7)
```

Every finite proper role-process marginal is product, hence so is every
complete proper role-process marginal.  The one-time law is absolutely
continuous, but the infinite stationary law is singular to product: under
it the empirical mean of `sign(rho) product_i X_(i,ell)` tends to `|rho|`,
whereas under product it tends to zero.

For

```text
A_L(rho)={L^(-1)sum_(ell<=L)
          sign(rho)product_i X_(i,ell)>=|rho|/2},    (6.8)
```

put

```text
k_0=min{k:2k-L>=L|rho|/2}.                           (6.9)
```

The exact masses are

```text
Q(A_L)=2^(-L)sum_(k=k_0)^L binom(L,k),               (6.10)

P_rho^(tensor L)(A_L)
 =sum_(k=k_0)^L binom(L,k)
   ((1+|rho|)/2)^k((1-|rho|)/2)^(L-k).               (6.11)
```

Hoeffding gives

```text
Q(A_L)<=exp(-Lrho^2/8),
1-P_rho^(tensor L)(A_L)<=exp(-Lrho^2/8).             (6.12)
```

Thus this is a soft finite-AC-to-singular-tail nonclosability sequence.
Equation (3.13) again forces both full-role probabilities to one for every
accurate classifier, regardless of auxiliary proper-role time queries.
At one time, the sharper R-680 identity says that transcript TV is exactly
`|rho|/2` times the full-reveal probability.  Tensor hardening changes the
testing gap, not its arity.

### 6.3 What these adversaries do and do not show

The stationary parity joinings are not off-diagonal clusters of one of
their Bernoulli coordinate shifts.  They therefore do not refute a genuinely
marked origin theorem.  They do refute every step which uses only PI
marginals, singularity, likelihood hardening, CP/Jones positivity, tensor
rank, or generic randomized certificates.  Theorem 5.1 then audits the
additional marked datum itself: at finite literal graph stages it gives a
proper-role compiler only by moving to an escaping physical address.

## 7. Audit of the tempting fusion-to-certificate proof

| Line | Proposed inference | Audit |
|---|---|---|
| 1 | A bad ordinary cluster has a singular full-fusion carrier. | Valid by R-679, including a product-plus-singular mixture. |
| 2 | Localize a nonzero part of that carrier to one fixed finite name. | Valid by Theorem 2.1, but the retained weight is `gamma<=s`; equality needs a sufficient/generating name. |
| 3 | Approximate the carrier by finite cylinder classifiers. | Valid in the fixed-`q`, then ordinary-`m` order.  Their radii and ranks may grow with `q`. |
| 4 | Randomize the classifiers until almost every leaf omits a role. | Not supplied.  Exact PI parity makes every accurate proper leaf invisible.  Equation (3.5) charges any retained gap to full reveal or radius escape. |
| 5 | Use marked monomial provenance to fill the missing role through another role. | Valid only as Theorem 5.1: the replacement offset is a row gap, so the reader moves. |
| 6 | Pass the proper-role classifier through lower-order mixing. | Valid only with a fixed radius/name reader or an independently proved uniform-tightness estimate.  Applying it to (5.9) is the forbidden moving-reader step. |
| 7 | Freeze a face atom and close least-order induction. | Conditional on line 6.  At fixed radius R-680 freezes one of finitely many atoms, but no fixed radius has been obtained. |

No full proof appears.  The induction audit is therefore conditional:
if every least-order bad row admitted outputs with a positive norm-testing
gap, vanishing full-role probability, and uniformly tight physical radius,
then (3.5), (1.5), and the fixed-atom extraction of R-680 would contradict
mixing through order `r-1`.  Starting at twofold mixing would then give all
finite orders.  This certificate-existence assertion is target-sufficient
and unproved; it is not smuggled into the finite-name approximation.

The measurable-set extension actually used in this report is fully listed
in Theorem 2.1: fixed simple approximation, one finite refinement, factor
ergodicity, invariant Lebesgue decomposition, cylinder martingale
approximation, fixed-cylinder joining convergence, and only then a slow
diagonal.  There is no density-one, Cesaro, one-sided, or rate-based limit.

## 8. Strength and overlap audit

The new scoped package is:

1. fixed-finite-name localization (2.1)--(2.5) of a nonzero portion of the
   R-679 fusion escape, with `rho<=gamma<=s`;
2. the squared-`L2` fusion-certificate inequality (3.5), including its
   full-role, expected-query, and radius-tail constants;
3. the exact PI positive accepting-leaf bound (4.1)--(4.8) organized with
   signed tensor rank and physical radius; and
4. the marked one-role redirection theorem (5.1)--(5.9), showing that
   literal provenance preserves the classifier only by moving it one row
   gap.

The borders with earlier entries are as follows.

* **R-679 / R-605 / R-077.**  R-679 supplies the cluster-specific
  monomial-inner nonclosable top map and moving-vector escape; R-605 already
  locates the synchronized CP/singular multiplication boundary; R-077
  already has generic fusion nonclosability.  R-681 does not recount those
  as new.  It measures what a stopped finite-name algorithm would have to
  do with the escaping vector.

* **R-680.**  Its canonical-omission theorem is the probabilistic input to
  (3.5).  R-681's addition is the precise squared-fusion-norm bridge, the
  finite-name singular localization, and the graph redirection/rank ledger.
  The absence of a tree-size loss and the fixed-radius face convergence are
  inherited and credited.

* **R-102 / R-393.**  Exact pure-top full revealment and stochastic
  localization already rule out a generic parity deletion.  The parity
  calculations here are mandatory stresses and the sharp complexity ledger,
  not a new assertion that XOR is synergistic.

* **R-609.**  It already proves likelihood hardening, projective rectangle
  bounds, communication inequalities, and that a lower-order static
  approximation must pay the testing gap.  Lemma 4.1 is compatible with
  that entry and specializes the issue to positive accepting leaves.  No
  likelihood-to-role-deletion claim is made here.  The distinction between
  signed tensor rank `2^L` and positive cover `2^((r-1)L)` is the relevant
  certificate audit.

* **R-624 / R-670 / R-660.**  Moving readers, norm-precompact reader hulls,
  and fixed finite-presentation descent already identify complexity escape
  as a frontier.  R-681 gives the literal monomial formula for that escape;
  it does not infer the compactness those entries leave open.

The gap strength is therefore exact.  Proving a universal proper-stop,
uniform-tightness theorem for the finite-name carrier would close the
least-order induction.  Proving only bounded tensor rank, subexponential
leaf count, finite stagewise certificates, or radius `o(min gap)` would not:
qualitative lower-order mixing controls fixed readers, not those moving
families.

## 9. Reproducibility

Run

```text
python3 verify_r681_fusion_certificate.py
python3 -m py_compile verify_r681_fusion_certificate.py
```

The checker uses exact integers and `fractions.Fraction`.  It verifies:

1. the hard parity norm, signed-rank, positive-cover, certificate, query,
   and radius identities for `3<=r<=5`, `1<=L<=4`;
2. the tensor flattening rank and Fourier expansion exactly;
3. all `16^3=4096` role rectangles for the three-role, two-time PI law,
   including the root-free inequality `Lambda(R)^r<=Q(R)^(r-1)`;
4. exact binomial soft-parity tail masses for three rational biases through
   block length twelve;
5. the constants in the norm/full-role/radius/face ledger;
6. arbitrary-signed address redirection, exact radius, query count, and
   omitted-role count;
7. exact iid preservation of a redirected parity classifier; and
8. the finite-block tensor-rank, positive-leaf, query, and radius bounds.

Expected deterministic ledger SHA-256:

```text
6deadd4e56825c382b0b2805cc5d40609a975d397e8ca31ddd84bfb98ead6154
```

Verifier source SHA-256 at freeze:

```text
f7c76e92695cecf9a5a7b0ca2363d9d36b613fc59910486ef51ae63c49a15c60
```

The Markdown hash is reported externally after final freeze to avoid a
self-referential hash.  Neither `registry.md` nor `RESERVATIONS.md` is edited.
