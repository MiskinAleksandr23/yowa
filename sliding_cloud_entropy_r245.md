# R-245 — Sliding cloud decoders, packing density, and the zero-rate boundary

## 0. Outcome

Let `r>=3`, put `s=r-1`, and suppose the R-235/R-237 response kernel has
been converted into a finite physical cloud.  For a bounded full-role test
`psi`, write

```text
g(x)=int psi(y)dkappa_x(y),       int g dmu=0,       ||g||_2>0.
```

For every `q`, one may choose `q` late graph rows and one finite set of
physical offsets `A_q` so that the fixed statistic

```text
D_q(x)=q^(-1)sum_(j=1)^q
       psi((T^(a_(j,i))x)_(i=1)^s)                         (0.1)
```

satisfies

```text
||D_q-g||_2^2 <= q^(-1)sigma_psi^2+epsilon_q,
epsilon_q ->0,                                           (0.2)
```

where `sigma_psi^2=int Var_(kappa_x)(psi)dmu(x)`.  Once the
finite pattern has been chosen, stationarity gives, with no further
diagonal selection,

```text
D_q(T^n x)=q^(-1)sum_j
 psi((T^(n+a_(j,i))x)_i),
||D_q o T^n-g o T^n||_2=||D_q-g||_2                    (0.3)
```

for every `n in Z`.  Thus the R-235 decoder really is one sliding block
decoder at every anchor, not merely a decoder at time zero.  Every fixed
finite table from a proper role subcloud can simultaneously be made as
close as desired to its product table, again with the same error at every
anchor.

There is a genuine diameter-free packing fact.  If `A` has `K` points,
then there is a set `I` of anchors of lower density at least

```text
1/(1+|(A-A) intersect N|) >= 1/(1+K(K-1)/2)             (0.4)
```

such that the sets `A+n`, `n in I`, are pairwise disjoint.  No bound on
`diam(A)` occurs.  For all anchors at once, every physical site belongs to
exactly `K` translated clouds away from the boundary, and translated-edge
weight `1/K` is the sharp elementary fractional cover.

The conclusion stops there.  Geometric packing is not information
packing.  The variables `D_q(T^n x)` form one factor process of `T`.
Inside a zero-entropy factor their entropy on every positive-density set of
anchors is `o(N)`, even when their finite supports are disjoint.  Shearer
gives an entropy **upper** bound from each local deficit, while Fano gives
only

```text
H(g_I | cloud_I) <= |I| eta_q.                          (0.5)
```

The entropy `H(g_I)` which could make (0.5) useful is itself sublinear.
Proper role independence at one anchor, and even a product of finitely many
zero-entropy role processes, has entropy rate zero.  Ordinary mixing can
make a recursively spaced family of whole clouds nearly independent, but
the recursion gives no density or slow-entropy scale.

Neither Ornstein `bar d` nor overlap alignment repairs this.  The coupled
processes `D_q` and `g` are `bar d`-close after finite quantization, but the
target is a nontrivial mixing zero-entropy process.  Conversely, finite
graph-track laws may converge weakly to a product while staying a fixed
positive `bar d` distance from it.  Finally, if `k_q->infinity`, then strong
convergence in (0.2) and ordinary mixing give

```text
<D_q,U^(k_q)D_q> ->0.                                  (0.6)
```

Thus an escaping two-point obstruction would require a new lower bound on
that covariance; stationarity and site overlap supply none.

An exact construction makes the obstruction concrete.  In one fixed
countable product of copies of any nonatomic mixing zero-entropy system,
one can place, at arbitrary prescribed and even superlacunary offsets,
conditionally iid noisy `s`-out-of-`s` share rows.  Every proper role
subcloud at one anchor is exactly product and independent of the secret,
while the empirical row parities satisfy

```text
||D_q-rho H||_2^2=(1-rho^2)/q                         (0.7)
```

at every anchor.  The ambient transformation and the decoded secret factor
are mixing and have KS entropy zero.  At `rho=1` the decoder is exact for
every `q`.  This model discards the still-unexploited cyclic tag that the
same role observables arise from the particular R-235 graph sequence; it
therefore does not model a failed mixing row.  It does prove that every
packing, Shearer, Fano, sequence-entropy, slow-entropy, and local-coding
argument which has already forgotten that tag cannot work.

The mandatory adversaries agree with this verdict.  A zero-entropy finite
generator is predicted by every remote past and hence has sliding finite
decoders whose radii escape.  R-231 singular-spectrum erasure codes provide
linear sliding decoders, while zero-entropy Lebesgue-spectrum examples give
nonlinear ones.  Mixing rank-one systems have zero entropy and the full
temporal redundancy needed to absorb all translated constraints.  A
superlacunary cloud can have bounded nonzero overlap multiplicity while its
diameter outruns every decoder-accuracy scale.

Accordingly, this branch finds a rate-free positive-density **geometric**
mechanism but no positive-density information increment, positive KS
entropy, invariant event, or two-point coefficient.  A successful reopening
must prove, from the same-observable cyclic graph origin, either a uniform
conditional-information increment on positive-density anchors or a fixed
escaping overlap covariance.  Either statement goes beyond sliding
decodability itself.

---

## 1. The stationary finite-cloud decoder

### 1.1 Kernel and replica normalization

Reroot the least failed row at role zero and write

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),       y in X^s.        (1.1)
```

Every proper coordinate marginal of `kappa_x` is the appropriate product
measure and is independent of `x`.  Choose a bounded test `psi` with

```text
g(x)=int psi(y)dkappa_x(y)                              (1.2)
```

nonconstant.  Subtract its mean.  The R-235 conditional-iid star law gives
rows `Y^1,...,Y^q` with law

```text
mu(dx) product_(j=1)^q kappa_x(dy^j).                  (1.3)
```

Put

```text
D_q^star=q^(-1)sum_j psi(Y^j).                         (1.4)
```

Conditional independence gives the exact identity

```text
||D_q^star-g(X)||_2^2
 =q^(-1)int Var_(kappa_x)(psi)dmu(x)
 =q^(-1)sigma_psi^2.                                  (1.5)
```

No entropy and no rate of mixing enters (1.5).

R-235/R-237 then diagonalize the nested graph limits.  Given `q`, a finite
list of bounded tests, a physical separation request, and `epsilon>0`, one
can choose honest row indices `m_1,...,m_q` so that all physical times are
distinct and the actual graph cloud approximates (1.3) on that list.  In
particular, after making the list contain the first and second moments in
(1.5), there are offsets

```text
A_q={a_(j,i):1<=j<=q, 1<=i<=s}                        (1.6)
```

and the actual statistic (0.1) obeys

```text
||D_q-g||_2^2 <=sigma_psi^2/q+epsilon.                 (1.7)
```

Choose the physical accuracy after choosing `q`, for example
`epsilon_q<=1/q`.  Then `D_q->g` strongly.  The diameter

```text
L_q=max A_q-min A_q                                   (1.8)
```

is finite for every `q` but is completely uncontrolled as a function of
`q`.  Enforcing additional finite separation or avoidance conditions can
make it grow faster than any prescribed function.

### 1.2 Simultaneous anchoring is free, but only marginally

Once `A_q` and `D_q` have been fixed, (0.3) follows simply by composition
with `T^n`.  In particular,

```text
E[1/N sum_(n=0)^(N-1)|D_q(T^n x)-g(T^n x)|^2]
 =||D_q-g||_2^2.                                      (1.9)
```

Since a mixing transformation is ergodic, the pointwise ergodic theorem
also gives, for every fixed `q`,

```text
1/N sum_(n=0)^(N-1)|D_q(T^n x)-g(T^n x)|^2
 ->||D_q-g||_2^2                                      (1.10)
```

for almost every `x`.  Thus there is no finite-union loss when the same
decoder is used at all anchors.

What (1.9) does **not** say is that the errors or clouds at distinct
anchors are independent.  For anchors `n_1,...,n_M`, their joint law is the
law of one orbit on

```text
union_(ell=1)^M (n_ell+A_q).                           (1.11)
```

The R-235 star theorem determines one anchored marginal.  It does not turn
(1.11) into an independent product for consecutive, packed, or overlapping
anchors.

### 1.3 Proper role subclouds

For `J proper {1,...,s}`, the limit law (1.3) gives

```text
Law((Y_i^j)_(j<=q,i in J))
 =mu^(tensor q|J|),                                   (1.12)
```

and this subcloud is independent of `X`.  At the physical stage, every
fixed finite partition table in (1.12) is approximated to any prescribed
accuracy.  Stationarity repeats that same table at every anchor.

There are two important quantifiers.

1. `q`, the finite tables, and their accuracy are fixed before the graph
   stages are selected.
2. The approximation is for the one-anchor marginal.  It is not a uniform
   process-mixing statement over the growing join (1.11).

Even if one passes to a process joining in which a proper role family is a
literal product of finitely many copies of the source process, this costs no
entropy rate after Pinsker localization: a finite product of zero-entropy
processes again has entropy zero.

### 1.4 A finite response symbol

Entropy and coding statements may be reduced to a finite nontrivial symbol.
Choose a continuity point `t` of the distribution of a real bounded version
of `g` such that

```text
0<mu{g>t}<1.                                            (1.13)
```

Let `B=1_(g>t)`.  For `delta>0`, threshold `D_q` at `t` and call the result
`widehat B_q`.  Then

```text
P(widehat B_q!=B)
 <=mu{|g-t|<=delta}+delta^(-2)||D_q-g||_2^2.           (1.14)
```

First choose `delta` and then `q`; the right side tends to zero.  More
generally, a finite continuity partition of the range of `g` gives a finite
response process `B_n=B o T^n` and finite decoded symbols with one-site
error `e_q->0`.

This reduction loses no entropy obstruction: if a positive-entropy or
two-point conclusion followed from the real decoder, a suitable nontrivial
finite quantization would witness it.

---

## 2. Exact incidence and packing geometry

Translate `A` so that `min A=0`, let

```text
K=|A|,             L=diam(A),
Delta_+=(A-A) intersect {1,2,...}.                     (2.1)
```

The anchor itself may be adjoined to `A`; every assertion below then uses
`K+1` instead of `K`.  The physical R-235 construction can be selected with
all remote times and the anchor distinct.

### Lemma 2.1 (all-anchor multiplicity)

For finite `I subset Z`, put `V=A+I` and

```text
d_I(v)=|{n in I:v in A+n}|.                            (2.2)
```

Then

```text
d_I(v)<=K,
sum_(v in V)d_I(v)=K|I|.                              (2.3)
```

For `I=[0,N)`, every site in the common interior of the `K` shifted
intervals has multiplicity exactly `K`; only `O(KL)` incidences are affected
by the two boundaries.

#### Proof

For fixed `v`, an incident translate is uniquely specified by the choice
`a in A`, namely `n=v-a`.  This gives the first assertion.  Counting pairs
`(a,n) in A times I` gives the second.  The interval statement is immediate
from `0<=a<=L`.  QED.

Thus weight `1/K` on every translated cloud is a fractional packing/cover
coefficient with no dependence on `L`.

### Lemma 2.2 (diameter-free disjoint packing)

There is `I subset N` with

```text
lower-density(I)>=1/(1+|Delta_+|)
                 >=1/(1+K(K-1)/2)                    (2.4)
```

such that the sets `(A+n)_(n in I)` are pairwise disjoint.  Conversely,
every such `I` has upper density at most `1/K`.

#### Proof

Scan the nonnegative integers from left to right.  Select `n` unless a
previously selected `m` has `n-m in Delta_+`.  Two selected anchors have no
difference in `A-A`, so their clouds are disjoint.

Each selected `m` can be responsible for rejecting at most
`|Delta_+|` future integers, one for each `d in Delta_+`.  Hence among the
first `N` integers the number selected is at least
`N/(1+|Delta_+|)-O(1)`, proving (2.4).  There are at most `K(K-1)/2`
distinct positive ordered differences.

For the converse, the `K|I intersect [0,N)|` sites in the disjoint clouds
are contained in `[-L,N+L]`.  Divide by `N` and let `N->infinity`.  QED.

The lower and upper bounds are deliberately only combinatorial.  They do
not assert that the sigma-algebras on disjoint clouds are independent.

### Lemma 2.3 (overlap autocorrelation ledger)

Define

```text
R_A(k)=|A intersect (A+k)|.
```

Then

```text
R_A(0)=K,
sum_(k in Z)R_A(k)=K^2,
sum_(k!=0)R_A(k)=K(K-1),                              (2.5)
```

and `R_A(k)=0` for `|k|>L`.

For a Sidon/dissociated set whose nonzero ordered differences are unique,

```text
R_A(k)<=1                 (k!=0),                      (2.6)
```

whereas for `A={0,...,K-1}`,

```text
R_A(k)=K-|k|              (|k|<K).                    (2.7)
```

#### Proof

`R_A(k)` counts ordered pairs `(a,b)` with `a-b=k`.  Summing over `k`
counts all `K^2` pairs, and the remaining statements are immediate.  QED.

This is the complete dependence on arbitrary pattern geometry available
from site incidence alone.  Large diameter may coexist with overlap one;
large overlap may occur in a short interval.  Neither case gives a sign or
lower bound for the covariance of nonlinear full-arm statistics.

### Arm alignment

Write the cloud as `q` labeled arms `A_1,...,A_q`, each with `s` sites.  A
translate `k` gives an exact complete-arm alignment when

```text
A_j+k=A_l.                                               (2.8)
```

If the labeled arm sets are distinct, for each `j` and `k` there is at most
one `l`, so the number `M_q(k)` of exact aligned ordered arm pairs is at most
`q`.  In the empirical covariance

```text
<D_q,U^kD_q>=q^(-2)sum_(j,l)<Z_j,U^kZ_l>,              (2.9)
```

the total coefficient of exact duplicated-arm terms is therefore at most
`1/q`.  Partial site overlaps are controlled only by the corresponding
larger joining.  Proper-role independence often kills their limiting
moment, but it never makes them positive.  A positive fraction of aligned
**terms** in (2.9) would require `M_q(k)` of order `q^2`, which translation
of finitely many distinct arms cannot supply.

---

## 3. Shearer, Fano, and the zero-rate ledger

### 3.1 The exact one-shape fractional-cover inequality

Let `alpha` be a finite partition, put `H_0=H(alpha)`, and define the local
total-correlation deficit

```text
delta_A=K H_0-H(join_(a in A)T^(-a)alpha)>=0.          (3.1)
```

For finite `I`, `V=A+I`, Lemma 2.1 and weighted Shearer give

```text
H(alpha_V)
 <=|V|H_0-|I|delta_A/K.                               (3.2)
```

Indeed, give every edge `A+n` weight `1/K` and give vertex `v` the
singleton weight `1-d_I(v)/K`.  Every vertex then has total cover weight
one.  Stationarity makes every edge entropy `KH_0-delta_A`, and

```text
sum_v(1-d_I(v)/K)=|V|-|I|.                            (3.3)
```

For `I=[0,N)`, `|V|<=N+L`, so

```text
H(alpha_[0,N))
 <=(N+L)H_0-N delta_A/K.                              (3.4)
```

The limit `N->infinity` is taken with the one pattern fixed.  Formula (3.4)
is an upper bound and is perfectly compatible with entropy zero.  Repeating
it for many cloud shapes gives only a convexly weighted average of their
deficits once total vertex weight is normalized to one; it does not add the
deficits with coefficient one.

Disjoint packing does not reverse the sign.  If `A+n`, `n in I`, are
disjoint, subadditivity gives

```text
H(alpha_(A+I))<=sum_(n in I)H(alpha_(A+n)),            (3.5)
```

so local deficits add only to another upper bound.  Independence would give
equality in (3.5), but disjointness of coordinate positions in a general
stationary process is not independence.

### 3.2 Fano for all anchors

Let `B_n` be a finite response symbol with alphabet size `b`, and let
`widehat B_(q,n)` be the translated cloud decoder.  If

```text
P(widehat B_(q,0)!=B_0)<=e_q,
```

then stationarity and Fano give

```text
H(B_n|widehat B_(q,n))
 <=eta_q:=h_2(e_q)+e_q log(b-1)                       (3.6)
```

for every `n`.  For any finite anchor set `I`, if `C_I` denotes the join of
all cloud observations,

```text
H(B_I|C_I)
 <=sum_(n in I)H(B_n|widehat B_(q,n))
 <=|I|eta_q.                                          (3.7)
```

Consequently

```text
H(C_I)>=H(B_I)-|I|eta_q.                              (3.8)
```

This is the useful direction of the coding inequality.  For consecutive
anchors in a zero-entropy response factor,

```text
H(B_[0,N))=o(N),                                      (3.9)
```

so (3.8) has no positive linear term.  If `I` has positive lower density,
then `H(B_I)=o(|I|)` as well: the selected name is a factor of the interval
name, and the interval span is `O(|I|)` along the density bound.  Thus even
the disjoint positive-density packing of Lemma 2.2 cannot turn (3.7) into
positive KS entropy.

The missing statement would be a conditional increment such as

```text
I(B_n;C_n | C_(earlier packed anchors))>=c>0           (3.10)
```

on a positive-density family.  Summing (3.10) would force a linear entropy
or total-correlation cost.  Neither one-site decoding nor proper-role
privacy implies (3.10): the translated decoders may all reveal the same
zero-rate process.

### 3.3 The time-redundancy reservoir

For a finite stationary symbol `B`, define

```text
R_B(N)=N H(B_0)-H(B_[0,N)).                            (3.11)
```

At entropy zero,

```text
R_B(N)=N H(B_0)-o(N).                                 (3.12)
```

Thus there is a linear reservoir of temporal redundancy.  `N` local
decoder relations, each carrying a fixed one-site amount of information,
can all describe one sublinear-information `N`-name.  This is the same
time-versus-role identity audited in R-131, now applied to the response
process produced by the sliding cloud.

Proper role independence does not remove the reservoir.  If `k` proper
role tracks are a product of copies of a zero-entropy process, their
length-`N` entropy is exactly `kE(N)=o(N)`.  Their one-time entropy can be
`kH_0`, so all of the missing rate is temporal redundancy rather than a
failure of the proper product law.

---

## 4. Pattern diameter, sequence entropy, and slow entropy

### 4.1 The fixed-block entropy bound

Let `alpha` be a finite input partition from which the cloud statistic is
computed.  After translating `A` into `[0,L]`, the length-`N` decoded name
is measurable with respect to

```text
alpha_(A+[0,N)) subseteq alpha_[0,N+L).                (4.1)
```

Hence, with `E_alpha(M)=H(alpha_[0,M))`,

```text
H(D_q^[0,N))<=E_alpha(N+L_q).                          (4.2)
```

For each fixed `q`, first let `N->infinity`.  If `h(T,alpha)=0`, (4.2)
gives entropy rate zero for the decoded process.  The arbitrary value of
`L_q` is harmless in this order.

It is fatal to a common moving scale.  To amortize the graph diameter one
would want

```text
L_q=o(N_q).                                            (4.3)
```

To transfer an `N_q`-block law from a one-site error `e_q` by the elementary
same-coupling bound one needs

```text
N_q e_q->0.                                           (4.4)
```

There is no estimate relating `L_q` to `e_q`.  A superlacunary graph
selection can make `L_q e_q` diverge arbitrarily fast, leaving no
`N_q` which satisfies both (4.3) and (4.4).  Fano avoids the union bound but
then loses `N_q eta_q`, which is equally useless at a prescribed sublinear
slow-entropy scale.

### 4.2 Sparse sequence entropy

Ordinary mixing can make a recursively chosen sequence of fixed finite
cloud partitions almost independent.  Given cloud partitions `C_j`, choose
translations `t_j` one at a time so that

```text
I(T^(-t_j)C_j ; join_(i<j)T^(-t_i)C_i)<=epsilon_j.     (4.5)
```

At stage `j` both partitions in (4.5) are fixed, so ordinary mixing is
enough.  The translations may be required to exceed any finite bound.  The
chain rule then gives positive, often maximal, entropy per **selected**
cloud.

The recursion supplies no bound on `t_j` in terms of `j`, the cloud size,
or the preceding span.  Its lower density can be zero and its gaps can be
superlacunary.  Positive sequence entropy along such a set is compatible
with zero KS entropy.  In fact every nontrivial mixing system already has
positive sequence entropy independently of the failed-order response.

Conversely, keeping the positive-density packing from Lemma 2.2 gives no
independence recursion.  In a zero-entropy factor every positive-density
subsequence of a fixed finite response partition has zero entropy per
selected coordinate, by the interval comparison following (3.9).

Thus the two available conclusions live on different anchor sets:

```text
positive density + no information increment,
positive sequence information + no density control.                  (4.6)
```

### 4.3 No universal slow scale

Inequality (4.2) is also the complete universal comparison for Shannon
slow-growth functions.  Covering-number and Hamming-name versions have the
same fixed-radius form: an input name on `[0,N+L_q)` determines the decoded
name on `[0,N)`.  A fixed `L_q` changes no asymptotic rate, but a moving
`L_q` destroys uniformity.

Zero-entropy mixing systems can have widely different sublinear name
growth, and Rokhlin/rank-one tower parameters can be made to outrun any
finite list of proposed scales.  The hypotheses here provide no bound on
the mixing threshold of the moving cloud partition and no relation between
that threshold and `L_q`.  Consequently no polynomial, logarithmic, or
other prescribed slow-entropy lower scale is forced.

---

## 5. Ornstein `bar d` and the two-point audit

### 5.1 What the decoder does imply in `bar d`

For finite response symbols, the actual common-source coupling is a
stationary joining of the decoded process and the response process.  Hence

```text
bar-d(Law(widehat B_q),Law(B))<=e_q.                   (5.1)
```

Thus the decoded processes converge in `bar d` to `B` if `e_q->0`.  This is
not an entropy obstruction: `B` is a factor of the mixing zero-entropy
system and may itself be mixing and zero entropy.  The limit in (5.1) is
not a Bernoulli or positive-entropy process.

### 5.2 Proper finite tables do not give process `bar d`

There is an exact one-generator countertest.  Let `Y=(Y_n)` be a nontrivial
finite coding of a mixing zero-entropy transformation, with one-letter law
`p`, and put

```text
Gamma_k=Law((Y_n,Y_(n+k))_(n in Z)).                   (5.2)
```

Mixing gives weak convergence

```text
Gamma_k ->Law(Y) tensor Law(Y)        as |k|->infinity, (5.3)
```

and both sides have entropy zero.  Nevertheless

```text
bar-d(Gamma_k,Law(Y) tensor Law(Y))
 >=(1/2)(1-sum_a p(a)^2)>0.                            (5.4)
```

Indeed, in the graph process the identity `Y_(n+k)^first=Y_n^second`
holds.  In an independent product the corresponding two symbols disagree
with probability `1-sum p(a)^2`.  In any stationary coupling, changing
the two time-zero vector symbols can repair that identity with probability
at most twice the coupling mismatch.  This proves (5.4).

Projection of a larger proper role cloud onto two graph tracks cannot
increase `bar d`.  Therefore arbitrarily accurate fixed-window product
tables, equality of entropy rates, and literal one-generator origin still
do not give the process-level `bar d` product estimate which a copying
argument would need.

### 5.3 Strong approximation kills every escaping decoded pair coefficient

Let `U` be the Koopman operator and suppose `D_q->g` in `L2`, with all
functions centered.  For arbitrary integers `k_q`,

```text
|<D_q,U^(k_q)D_q>-<g,U^(k_q)g>|
 <=||D_q-g||_2(||D_q||_2+||g||_2).                    (5.5)
```

If `|k_q|->infinity`, mixing makes the second coefficient tend to zero,
and (5.5) proves (0.6).

This is useful because it locates the exact missing step.  A packing or
overlap proof cannot merely produce two translated copies of the moving
decoder.  It must prove a fixed positive lower bound on their covariance.
Complete-arm coincidences have normalized weight at most `1/q` by (2.9),
superlacunary site coincidences can have multiplicity one, and disjoint
packing has none.  All remaining terms involve the unproved multi-anchor
joining.  Stationarity alone supplies no positive sign.

There is likewise no invariant event.  The recovered algebra
`sigma(g o T^n:n in Z)` is a `T`-invariant **factor algebra**, but its
individual functions move under `T`.  Since it is a factor of a mixing
system, it is mixing; its invariant events are trivial.

---

## 6. Exact mixing zero-entropy sliding threshold code

This section gives the promised exact construction.  Its purpose is to
isolate what all entropy-only arguments have forgotten.

### Theorem 6.1 (arbitrary-pattern zero-rate sliding shares)

Fix `s>=2`, `q>=1`, `rho in [-1,1]`, and arbitrary distinct integers

```text
a_(j,i),       1<=j<=q, 1<=i<=s.                       (6.1)
```

There are a mixing zero-KS-entropy automorphism `T`, a fair sign process
`H_n=H o T^n`, and finitely many sign observables `F_(j,i)` such that, for

```text
Y_(j,i,n)=F_(j,i)(T^(n+a_(j,i))x),                    (6.2)
```

the following hold.

1. Conditional on `H_n`, the `q` complete rows
   `Y_(j,n)=(Y_(j,1,n),...,Y_(j,s,n))` are iid, with
   ```text
   P(Y_(j,n)=y | H_n=h)
    =2^(-s)(1+rho h product_i y_i).                    (6.3)
   ```
2. For every proper `J subset {1,...,s}`, the whole one-anchor subcloud
   `(Y_(j,i,n))_(j<=q,i in J)` is a family of independent fair signs and is
   independent of `H_n`.
3. The fixed sliding statistic
   ```text
   D_q(T^n x)=q^(-1)sum_(j=1)^q product_(i=1)^s
                         F_(j,i)(T^(n+a_(j,i))x)       (6.4)
   ```
   satisfies, at every anchor,
   ```text
   ||D_q-rho H||_2^2=(1-rho^2)/q.                     (6.5)
   ```

The same one fixed countable-product system can carry these constructions
for every `q` simultaneously and for any preassigned countable family of
offsets.  The offsets may be superlacunary and their diameter is arbitrary.
At `rho=1`, `D_q=H` pointwise for all `q`.

#### Construction and proof

Let `(Z,nu,S)` be any nonatomic mixing zero-entropy system.  On a countable
product of independent copies take:

```text
one fair sign process H_n,
independent sign processes E_(j,n) with E E_(j,0)=rho,
independent fair pad processes P_(j,i,n), 1<=i<s.       (6.6)
```

The signs are obtained from measurable sets of the required measures in
the nonatomic base.  All copies carry the same time action `S`.  Define the
unshifted shares

```text
Y_(j,i,n)=P_(j,i,n)                         (i<s),
Y_(j,s,n)=H_n E_(j,n) product_(i<s)P_(j,i,n).           (6.7)
```

For each prescribed offset, put

```text
F_(j,i)(x)=Y_(j,i,-a_(j,i))(x).                        (6.8)
```

Then (6.2) is exactly (6.7) at time `n`.  A block map uses one fixed finite
partition containing the vector `(F_(j,i))_(j,i)` and, at relative position
`a_(j,i)`, reads its `(j,i)` component.  Thus (6.4) is an ordinary fixed
finite-pattern sliding block statistic.

Given `H_n=h`, the pads and noises belonging to different `j` are
independent and identically distributed.  The first `s-1` shares determine
the pad product, and the last share records `hE_j` times that product.  This
gives (6.3).

If a proper role set omits the last role, all selected variables are
independent pads.  If it contains the last role, it omits at least one fair
pad in every row.  Conditional on all retained variables and on `H_n`, that
omitted pad makes the last share a fresh fair sign.  Applying this row by
row proves assertion 2.

Finally,

```text
product_iY_(j,i,n)=H_nE_(j,n),                         (6.9)
```

so (6.4) equals `H_n q^(-1)sum_jE_(j,n)`.  Independence across `j` gives
(6.5).

A countable product of mixing transformations is mixing: prove it first on
finite-coordinate rectangles and approximate arbitrary measurable sets.
It has entropy zero: every finite partition is approximated in partition
metric by one depending on finitely many coordinates, and every finite
coordinate product has entropy zero.  Hence the ambient `T`, every finite
share factor, and the secret factor `H` all have zero KS entropy.  QED.

### What the construction does and does not model

Theorem 6.1 has all of the finite information used by the proposed entropy
route:

```text
one fixed pattern,
the same per-anchor decoder error,
conditional iid replica rows,
exact proper-role privacy,
arbitrary overlap geometry,
mixing and zero entropy.                               (6.10)
```

In particular, all packed decoded secrets are the translates of the one
zero-rate process `H`, so their apparent local information is maximally
redundant in time.

The construction uses position-labeled components of one finite partition.
It does not assert that one fixed scalar role observable, reused at every
replica position, is generated by the particular singular graph sequence
which produced `kappa`.  Nor does it make the full `X`-valued graph
coordinates product; it realizes exactly the finite share tables on which
Shannon, Fano, and coding bounds operate.  Therefore it is not a candidate
counterexample to multiple mixing.  It is an exact counterexample to any
proposed implication which uses only the data in (6.10) after dropping the
same-observable cyclic provenance.

---

## 7. Mandatory stress tests

### 7.1 Zero-entropy finite generators are remotely predicted

Let `alpha` be a finite generator of an invertible zero-entropy system and
write `X_n=alpha o T^n`.  The entropy-rate identity gives

```text
H(X_0 | sigma(X_n:n<=-1))=0.                          (7.1)
```

Shifting and finite induction show that for every `R>=1`,

```text
X_0 in sigma(X_n:n<=-R).                               (7.2)
```

Martingale approximation then gives, for every `epsilon>0`, a finite
`M=M(R,epsilon)>R` and a decoder

```text
phi_(R,epsilon)(X_[-M,-R])                            (7.3)
```

whose error in predicting `X_0` is below `epsilon`.  Translating (7.3)
gives the same decoder and error at every anchor.

If the system is nontrivial and mixing, the widths `M-R` cannot remain
bounded as `R->infinity`.  Otherwise one of the finitely many bounded-window
decoders would recur, while mixing would make that remote window independent
of `X_0`; its error would tend to at least
`1-max_aP(X_0=a)`.  Thus zero entropy supplies exactly the sliding decoder
and exactly the escaping-diameter obstruction found above.

This stress is already enough to reject the inference

```text
nontrivial response predicted at every anchor
   => positive entropy or nonmixing.                                  (7.4)
```

### 7.2 R-231 singular-spectrum erasure codes

Let `f` be a centered generator observable of a mixing zero-entropy source
and let `M_n` be an independent Bernoulli-`p` mask.  The raw visible scalar
is `Z_n=M_nf_n`.  R-231 proves:

```text
f in closure span{Z_n:n in Z}
   iff the spectral measure of f is singular to Haar.                 (7.5)
```

For a singular-spectrum mixing rank-one source, a spectral projection gives
an exact global linear decoder and finite Laurent filters approximate it.
Every such finite filter slides, so its error is the same at every anchor.
Its support radius and norm have no uniform control as `p->0`.

More generally, every finite-alphabet zero-entropy source is measurably
recoverable from every positive visible erasure and every nondegenerate
BSC.  Zero-entropy examples with Lebesgue spectrum show that the decoder can
be genuinely nonlinear.  Thus neither spectral singularity nor linearity is
available from sliding recovery alone.

If several conditionally independent erasure outputs recover the source,
their common factor is exactly that source.  Their positive entropy is paid
by the independent masks, while their common recovered information has rate
zero.  In the exact R-231 ledger,

```text
sum_j h(Y_j)-h(join_jY_j)=(m-1)h(source)=0.            (7.6)
```

This is the channel version of the redundancy which defeats (3.8).

### 7.3 Mixing rank-one towers

Take a mixing rank-one probability transformation with zero entropy and a
nontrivial finite generator.  It has all of the following simultaneously:

```text
strong mixing,
zero KS entropy,
remote-past finite approximations (7.3),
NH(alpha)-H(alpha_[0,N))=NH(alpha)-o(N).               (7.7)
```

Thus its temporal redundancy is large enough to absorb a linear family of
translated one-site decoder relations.  The safe-level error of a height
`H` tower for a pattern of diameter `L` is at least of order `L/H`; choosing
`H>>L` transfers the sliding pattern but prevents a useful wrap/collision.

Known mixing rank-one probability transformations are mixing of every
finite order, so this is not a candidate bad row.  That is precisely why it
is a clean stress: per-anchor remote prediction, low name complexity, and
tower geometry coexist with all-orders mixing, and therefore cannot be the
source of a two-point obstruction.

### 7.4 Superlacunary patterns

Choose the physical offsets recursively so that every new magnitude exceeds
any prescribed function of all earlier offsets and so that all cross-row
nonzero differences avoid the previous finite difference set.  Subject to
unavoidable relations within one marked row, this makes the cloud
dissociated.  Its overlap function then has a bound depending only on the
fixed row size `s`, not on `q` or on its enormous diameter; in the fully
Sidon case (2.6) gives the bound one.

The packing density (2.4) still depends only on `K=sq`, not on the diameter.
But the scale comparison (4.3)--(4.4) becomes maximally hostile: `L_q` can
dominate every inverse error and every proposed slow scale.  Exact arm or
site overlaps have normalized empirical weight tending to zero.  Hence
superlacunarity defeats both boundary amortization and collision
amplification while leaving the one-anchor decoder estimate unchanged.

---

## 8. Exact frontier

The sliding promotion adds one useful fact to R-235/R-237:

> The finite response decoder is a genuine shift-equivariant finite block
> map at every anchor, with a diameter-free positive-density packing of its
> supports.

It does not add any of the following:

```text
independence of packed cloud sigma-algebras,
a positive conditional-information increment,
positive-density sequence entropy,
a uniform slow-entropy scale,
process bar-d convergence of proper role tracks,
a positive covariance at an escaping overlap shift,
a nonconstant invariant event.                                      (8.1)
```

The first sufficient statements which would reopen this route are:

1. **Conditional-information packing.**  Prove from the cyclic graph origin
   that, after ordering a positive-density disjoint packing, a fixed
   `c>0` fraction of the clouds satisfy (3.10), with errors summable in the
   entropy rate.
2. **Process-level role independence.**  Upgrade the finite proper-subcloud
   tables to a uniform relative-`bar d` or relative-Bernoulli estimate on a
   positive-density family of anchors.
3. **Escaping overlap coefficient.**  Produce `k_q->infinity` for which the
   left side of (5.5) has a fixed nonzero lower bound.  Strong convergence
   would then contradict mixing immediately.
4. **Diameter/error control.**  Derive from same-observable graph provenance
   a bound such as `L_q e_q->0`, together with a slow-complexity lower bound
   which survives on that common scale.

Each item explicitly uses information absent from a generic stationary
sliding code and from Theorem 6.1.  Merely asserting any one of them for the
R-235 response would constitute the missing arity descent rather than an
entropy formality.

## 9. Quantifier audit

1. All signed offsets are allowed.  A common translation puts a finite
   pattern in `[0,L]` only for incidence and boundary counting.
2. `q` and the finite tests are fixed before the physical graph rows are
   selected.  Stationarity is applied only after that selection.
3. No union bound over anchors is needed for the per-site `L2` estimate;
   (1.9) is exact.  Block-law transfer is separately charged by (4.4).
4. The diameter `L_q` is never assumed controlled by `q`, decoder error, or
   a mixing threshold.
5. Disjoint support is never called probabilistic independence.
6. Proper role product laws are distinguished from full multi-anchor
   process product laws.
7. Shearer is used with its actual upper-bound direction and explicit
   multiplicity `K`; deficits from several covers are not added with total
   vertex weight above one.
8. Positive sequence entropy is normalized per selected anchor; KS entropy
   is normalized per ambient time.  The missing density is not suppressed.
9. `bar d` closeness is asserted only for the decoded response coupling.
   Weak product convergence of graph tracks is not upgraded to `bar d`.
10. The exact construction is labeled as a finite-table/entropy stress, not
    as a cyclic off-diagonal limit or a counterexample to multiple mixing.

R-245 is therefore completed as a negative entropy-rate audit.  Sliding the
finite cloud creates positive-density geometry, but without an
origin-sensitive conditional increment it is fully compatible with a
nontrivial mixing zero-entropy response factor.
