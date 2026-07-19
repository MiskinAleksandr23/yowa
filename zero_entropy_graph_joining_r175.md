# R-175: zero-entropy graph joinings and the collapse of relative determinism

## 0. Scope and verdict

Let `r>=3` be a least failed mixing order.  After the exact Pinsker
localization of R-003, let `T` denote the resulting mixing zero-entropy
automorphism, and let a separated sequence of off-diagonal graph joinings

```text
lambda_m=(x |->(T^(n_0(m))x,...,T^(n_(r-1)(m))x))_*mu       (0.1)
```

converge to a nonproduct joining `nu`.  Every proper marginal of `nu` is
product.

All Shannon and KL entropies use one fixed logarithm base.  All sigma-algebra
equalities and intersections are modulo the relevant completed measure.

The entropy and relative-determinism route has an exact answer, but it does
not lower the order.

1. At every finite graph stage any one coordinate generates the whole graph
   system.  Hence all conditional Shannon entropies over a complete
   coordinate algebra vanish, and the extension over that coordinate is
   point-fibered.
2. This point-fiber statement is not inherited by the weak limit.  Every two
   coordinate algebras in `nu` are independent, so their intersection is
   trivial and the conditional entropy of any finite block of one coordinate
   over the entire other coordinate is its full marginal block entropy.
3. Absolute KS entropy, every relative KS entropy, and every specific
   mutual-information rate of `nu` are zero.  This is automatic for every
   joining of finitely many zero-entropy systems.  In particular, zero
   relative KS entropy is not measurable determinism: the relative Pinsker
   algebra over any coordinate factor is the whole joining algebra.
4. For a finite coding which sees the defect, the block total correlations
   satisfy
   ```text
   0<D_N<=E_N,             D_N increases to infinity,
   D_N=o(N),                                             (0.2)
   ```
   where `E_N` is the one-row block entropy.  Across every nontrivial
   bipartition of the roles, the block mutual information is the same number
   `D_N`.  The full process mutual information is infinite, but this forces
   neither a deterministic common factor nor coordinate recovery.
5. Graph origin gives a sharp noncommuting-limit profile.  For every fixed
   finite graph, its `r` tracks have normalized total correlation `r-1` at
   long block scale; after taking the separated graph limit first, proper
   independence bounds the same normalized quantity by `1`.  Fixed-block
   entropy continuity does not exchange these limits.

There is therefore no entropy-inherited theorem forcing a coordinate to be
measurable from the other `r-1` coordinates, forcing a common factor across
that complementary split, or forcing a nonproduct proper marginal.  Hard
parity and full-support noisy parity realize the first two possibilities
(deterministic and nondeterministic) with the same zero-entropy/proper-product
ledger.  They are not off-diagonal limits of their marginal rotations.  For
a mixing `Z`-automorphism, realizing either nonproduct model as a separated
graph limit is precisely the open least-order multiple-mixing obstruction.

The strongest theorem peculiar to graph origin found here is consequently a
**negative closure theorem**: even exact equality of the complete coordinate
algebras at every graph stage can converge to independence.  Any positive
theorem using the surviving synchronized `r`-coordinate origin must add a
new bounded decoder, compactness, or cross-scale identity; it cannot be an
entropy semicontinuity argument.

---

## 1. Exact localization and the R-141 compatibility warning

Write `Pi(T_0)` for the completed Pinsker algebra of an arbitrary invertible
standard probability automorphism `T_0`.  The exact input in R-003, written
out in R-075 and R-106, is the relative Pinsker--K characteristic-factor
theorem:

```text
|| E(product_i U^(n_i(m))f_i | Pi(T_0))
    -product_i U^(n_i(m))E(f_i|Pi(T_0)) ||_2 ->0              (1.1)
```

for every fixed finite number of bounded functions and every pairwise
separated integer tuple.  Thus if `r` is the least failed order for a mixing
`T_0`, its Pinsker factor is mixing through order `r-1`, fails order `r`
along the same separated sequence after conditional projection, and has KS
entropy zero.  This is the only localization used below.  It is not inferred
from the tail of an arbitrary partition.

One may use a finite common refinement of the finitely many witnessing sets.
Alternatively, the prescribed-distribution Krieger theorem gives a fair
binary generator on the nontrivial zero-entropy factor.  It does not turn
different role witnesses into the same one-time symbol, but all calculations
below allow different fixed role partitions.

R-141 is compatible with this branch only through its deterministic cyclic
root.  If `C^L=T^(times L)` and `h(T)=0`, then

```text
L h(C)=h(C^L)=h(T^(times L))=L h(T)=0.                (1.2)
```

R-141 Section 3 therefore gives one common bounded centered observable while
remaining at zero entropy.  Its Section 4 balanced-sign lift takes a product
with a Bernoulli shift.  That extension is not a zero-entropy system and must
not be silently imported into the present entropy ledger.  Nothing below
needs that lift.

Normalize no signs or order of the integers in (0.1).  Pairwise separation
alone is used:

```text
min_(i!=j)|n_i(m)-n_j(m)| ->infinity.                 (1.3)
```

After a subsequence on a countable generating family, let

```text
lambda_m ->nu,              S=T^(times r).             (1.4)
```

Then `nu` is `S`-invariant, `nu_I=mu^I` for every proper set of roles `I`,
and a finite product partition can be chosen to see `nu!=mu^r`.

---

## 2. Every entropy at a finite graph stage

Put

```text
phi_m(x)=(T^(n_0(m))x,...,T^(n_(r-1)(m))x).           (2.1)
```

For finite partitions `P_i` of `X` and a finite set `F subset Z`, define

```text
(P_i)^F=join_(t in F)T^(-t)P_i,
Q^F=join_(i<r)pi_i^(-1)(P_i)^F.                       (2.2)
```

The graph parametrization gives the exact finite-partition identity

```text
H_(lambda_m)(Q^F)
 =H_mu(join_(i<r) join_(t in F)
                 T^(-(n_i(m)+t))P_i).                 (2.3)
```

No convergence or entropy semicontinuity is used in (2.3).

Let `B_i=pi_i^(-1)B` be the complete sigma-algebra of role `i`, completed
under `lambda_m`.  On the graph,

```text
x_j=T^(n_j(m)-n_i(m))x_i,                              (2.4)
```

so for every `i`

```text
B_i=B_0 join ... join B_(r-1)        mod lambda_m.     (2.5)
```

Consequently, for every finite partition `xi` of `X^r`,

```text
H_(lambda_m)(xi|B_i)=0.                                (2.6)
```

Projection to any one coordinate is an isomorphism of
`(X^r,lambda_m,S)` with `(X,mu,T)`.  Before localization this says

```text
h_(lambda_m)(S)=h_mu(T),
h_(lambda_m)(S|B_i)=0.                                 (2.7)
```

After localization both terms in (2.7) are zero, but the two equalities have
different content: the first is a rate statement, while the second finite
graph extension actually has singleton fibers.

A nontrivial mixing probability system is nonatomic.  Hence every graph
measure is singular to the independent product and, for every nontrivial
role split `A,A^c`, the two graph subtuples are deterministically coupled
copies of the same nonatomic source.  Thus at every finite stage

```text
D_KL(lambda_m || mu^(tensor r))=infinity,
I_(lambda_m)(B_A;B_(A^c))=infinity.                   (2.7a)
```

Equations (2.7) and (2.7a) already show that infinite full mutual information
can coexist with zero relative KS rate.  Point-fiber measurability is the
extra finite-stage fact; it must not be inferred from either numerical
entropy value.

### 2.1 Long blocks on one fixed graph

For one common finite partition `P`, put

```text
P_N=P^[0,N),          E_N=H_mu(P_N),
Q_N=join_(i<r)pi_i^(-1)P_N,
d_m=max_i n_i(m)-min_i n_i(m).                         (2.8)
```

The union of the pulled-back intervals contains one interval of length `N`
and is contained in an interval of length `N+d_m`.  Hence

```text
E_N<=H_(lambda_m)(Q_N)<=E_(N+d_m).                    (2.9)
```

For every fixed `d`, stationarity and decreasing entropy increments give

```text
E_(N+d)/E_N ->1.                                      (2.10)
```

At zero entropy, indeed
`0<=E_(N+d)-E_N<=d(E_(N+1)-E_N)->0`; the positive-entropy case follows
from linear asymptotics.  Therefore, with `m` fixed first,

```text
H_(lambda_m)(Q_N)/E_N ->1.                            (2.11)
```

The same is true for every nonempty subset of the graph tracks.  If

```text
D_(m,N)=rE_N-H_(lambda_m)(Q_N)
       =D_KL((lambda_m)_N || (mu_N)^(tensor r)),        (2.12)
```

then

```text
D_(m,N)/E_N ->r-1.                                    (2.13)
```

For every nontrivial split `A,A^c` of the roles, the corresponding fixed
graph block entropies all have normalized limit one, and hence

```text
I_(lambda_m)(Y_A^[0,N);Y_(A^c)^[0,N))/E_N ->1,
H_(lambda_m)(Y_A^[0,N)|Y_(A^c)^[0,N))/E_N ->0.        (2.14)
```

This is the finite-window shadow of (2.5).  The conditioning windows required
to see it depend on the fixed diameter `d_m`; (2.14) is not uniform in `m`.

---

## 3. What survives in the limiting joining

### Proposition 3.1 (all absolute and relative KS rates vanish)

For the limiting joining `nu`,

```text
h_nu(S)=0,
h_nu(S|C)=0                                              (3.1)
```

for every invariant sub-sigma-algebra `C` of the joining.

#### Proof

For finite coordinate partitions,

```text
h_nu(S,join_i pi_i^(-1)P_i)
 <=sum_i h_mu(T,P_i)=0.                                (3.2)
```

Increasing finite coordinate partitions generate the product sigma-algebra,
so `h_nu(S)=0`.  Conditioning decreases every finite-block entropy, hence
`0<=h_nu(S,xi|C)<=h_nu(S,xi)=0` for every finite `xi`; taking the supremum
gives the second equality.  QED.

In particular,

```text
h_nu(S|B_i)=h_nu(S|B_(A))=0                            (3.3)
```

for every nonempty role set `A`.  Equivalently, the relative Pinsker algebra
over any such factor is the whole joining algebra.  This does **not** imply
`join_i B_i subset B_A`; it only says that any fiber randomness has zero
entropy per unit time.

Here and below

```text
B_A=join_(i in A)B_i.                                  (3.3a)
```

### 3.1 Exact block relative-entropy ledger

Choose a common `P` whose process joining sees `nu!=mu^r`, and in this
subsection pass to that `P`-name factor.  It is still mixing and has entropy
zero.  Proper process marginals give, for every proper role set `A`,

```text
H_nu(Y_A^[0,N))=|A|E_N.                               (3.4)
```

Define

```text
D_N=rE_N-H_nu(Y_[r]^[0,N))
   =D_KL(nu_N || (mu_N)^(tensor r)).                   (3.5)
```

Then

```text
0<D_1<=D_N<=E_N,                                      (3.6)
```

after enlarging `P` once if necessary so the one-time product partition sees
the defect.  The upper bound follows by retaining any `r-1` independent
rows.  Data processing gives monotonicity in growing symmetric windows.

There is a useful stronger conclusion.  The product row process is mixing
and hence ergodic.  If the nonproduct invariant row law `nu` were absolutely
continuous with respect to that product, its density would be invariant and
therefore constant.  Thus

```text
D_KL(nu || mu^(tensor r))=infinity.                    (3.7)
```

Because `h(T,P)=0`, the future half-line generates the whole `P`-process
factor (equivalently one may use centered intervals, whose entropy tables are
translates of intervals of the same length).  Relative entropy on these
increasing generating cylinder algebras converges to the full relative
entropy, so

```text
D_N increases to infinity.                            (3.8)
```

On the other hand, (3.6) and zero entropy give

```text
D_N/N ->0.                                            (3.9)
```

Thus the full joining is singular enough to have infinite information, but
all of that information has zero ordinary time density.

For every nonempty proper `A`, (3.4)--(3.5) give the complete bipartition
ledger

```text
I_nu(Y_A^[0,N);Y_(A^c)^[0,N))=D_N,
H_nu(Y_A^[0,N)|Y_(A^c)^[0,N))=|A|E_N-D_N.             (3.10)
```

The same `D_N` occurs across every complementary split.  If two disjoint
coalitions do not together contain all roles, their process algebras are
independent and their conditional entropies are the product values.  Hence
all dependence is genuinely full-coalition dependence.

Conditioning on the **complete** complementary process can reveal more than
the aligned length-`N` complement.  Put

```text
C_(i,N)=H_nu(Y_i^[0,N)|B_(-i)).                       (3.10a)
```

Then the exhaustive entropy bound is

```text
0<=C_(i,N)<=E_N-D_N,             C_(i,N)/N->0.         (3.10b)
```

The upper bound is (3.10) for `A={i}` followed by additional conditioning;
the rate limit follows from `C_(i,N)<=E_N=o(N)`.  For a generating `P`, the
coordinate inclusion `B_i subset B_(-i)` is equivalent to
`C_(i,N)=0` for every `N`.  Entropy supplies only (3.10b), not those exact
zeros.  This is the precise gap between a relative zero-entropy extension
and a relatively point-fibered one.

At full-process level, every complementary split has

```text
I_nu(B_A;B_(A^c))=infinity,                            (3.11)
```

by (3.7), while its specific mutual-information rate is zero by (3.9).
Neither assertion identifies a deterministic common statistic.

### 3.2 The graph/limit profile cannot be exchanged

For every fixed `N`, finite-simplex continuity of Shannon entropy gives

```text
D_(m,N)->D_N.                                         (3.12)
```

Combining (2.13), (3.6), and (3.12),

```text
lim_m lim_(N->infinity) D_(m,N)/E_N =r-1,
limsup_(N->infinity) lim_m D_(m,N)/E_N <=1.            (3.13)
```

For `r>=3` the two sides are separated by at least one.  This is an exact
graph-origin relative-entropy profile, not a failure to optimize an
inequality.  The first limit lets a block span one fixed graph diameter; the
second takes the escaping graph diameter to infinity before growing the
block.

---

## 4. Exact loss of coordinate determinism

For every distinct `i,j`, proper-product marginals give

```text
nu_(i,j)=mu tensor mu.                                 (4.1)
```

Thus `B_i` and `B_j` are independent under `nu`, and

```text
B_i intersect B_j={emptyset,X^r}       mod nu.         (4.2)
```

In particular no nontrivial coordinate is measurable from one other
coordinate.  For every finite partition `P` and finite `F`, the exact
finite-stage/limit comparison is

```text
H_(lambda_m)(pi_i^(-1)P^F | B_j)=0       for every m,
H_nu(pi_i^(-1)P^F | B_j)=H_mu(P^F).      (4.3)
```

The conditioning algebra in (4.3) is infinite, so fixed-block weak
convergence supplies no continuity theorem for it.  Formula (4.3) is the
cleanest audit against treating graph determinism as a weakly closed
relative-entropy property.

More generally, if disjoint coalitions `A,B` satisfy `A union B` proper,
then `B_A` and `B_B` are independent and have trivial intersection.  The
only split on which a deterministic common factor could survive is a
complementary split

```text
B_A  versus  B_(A^c).                                  (4.4)
```

Proper-product marginals do not decide (4.4).  In particular they do not
decide any of the following increasingly strong statements:

```text
B_A intersect B_(A^c) is nontrivial;
some nonconstant finite statistic is common to both sides;
B_i subset B_(-i);
the inclusion has a fixed finite-window decoder.       (4.5)
```

Even the last implication cannot be recovered from zero relative KS
entropy: all the relative rates in (3.3) already vanish without it.

### Theorem 4.1 (graph determinism is not weakly closed)

Let `T` be any nontrivial mixing zero-entropy automorphism and let
`|k_m|->infinity`.  Then

```text
Gamma_m=(id,T^(k_m))_*mu ->mu tensor mu.               (4.6)
```

Every `Gamma_m` is a graph copy of `T`, its two complete coordinate algebras
are equal, and the first line of (4.3) holds.  In the limit the coordinate
algebras are independent, have trivial intersection, and the second line of
(4.3) holds.  All absolute and relative KS entropies on both sides of (4.6)
are nevertheless zero.

#### Proof

Mixing gives (4.6) on rectangles, hence on the joining topology.  Graph
equality is (2.4).  Product independence gives the limiting assertions, and
Proposition 3.1 gives the entropy assertions.  QED.

Every pair projection of the hypothetical `r`-fold limit (0.1) is exactly a
sequence of the form (4.6).  Therefore the failure of pairwise graph
determinism is not an auxiliary counterexample: it occurs inside every
least-order candidate.  Any positive graph-origin theorem must use the
synchronized full `r`-tuple, not its coordinate pairs or their relative KS
entropies.

---

## 5. Zero-entropy secret-sharing stress models

The following exact family computes all the quantities which (3.1)--(4.5)
leave undecided.

Fix `s=r-1`, a prime `q>s`, and nonzero coefficients
`a_1,...,a_s in F_q` with

```text
sum_i a_i=1.                                           (5.1)
```

For `s=2` take `(2,-1)`; for `s>=3` take
`a_1=...=a_(s-1)=1`, `a_s=2-s`, after increasing `q` if needed.  Let

```text
X_1,...,X_s  iid uniform in F_q,
N independent with law kappa,
X_0=sum_i a_iX_i+N.                                   (5.2)
```

Give every coordinate the same rotation `R(x)=x+1`.  Equation (5.1) makes
the law `Lambda_kappa` invariant under the diagonal `R^(times r)` action.
Every proper marginal is product: if `X_0` is omitted this is immediate; if
`X_i` is omitted, the missing uniform term `a_iX_i` makes `X_0` uniform and
independent of all retained variables.

For every nonempty time window the complete orbit name of a role is
determined by its initial phase.  Thus all temporal KS entropies are zero,
and the exact Shannon ledger is

```text
H(X_i)=log q,
H(X_[r])=(r-1)log q+H(kappa),
D(Lambda_kappa || uniform^r)=log q-H(kappa),           (5.3)
H(X_i|X_(-i))=H(kappa)             for every i.        (5.4)
```

For `i=0` this is immediate from (5.2).  For `i>=1`, conditioning on the
other roles fixes `a_iX_i+N`; since `X_i` is uniform, the conditional law of
`N` is still `kappa` up to a bijective translate, and so is the conditional
law of `X_i`.  This proves (5.4) for every role.

There are three sharp regimes.

1. `kappa=delta_0`: perfect parity.  Every coordinate is measurable from
   its complement and (5.4) is zero.
2. `kappa` is nonuniform with full support: noisy parity.  The joining is
   nonproduct, every proper marginal remains product, (5.4) is strictly
   between zero and `log q`, and
   ```text
   sigma(X_A) intersect sigma(X_(A^c)) is trivial       (5.5)
   ```
   for every nontrivial split `A,A^c`.  Indeed the joint law has full support
   on `F_q^r`; a function measurable from both sides of a full-support
   bipartite law must be constant.
3. `kappa` is uniform: the full joining is product.

Thus zero entropy, stationarity, all proper product marginals, nonzero KL
defect, and even exact values of every complementary mutual information do
not choose between coordinate measurability and trivial deterministic common
data.

This is not only an identity-action artifact.  The same construction on the
`3`-adic odometer, with unit coefficients summing to one and a full-support
nonuniform iid digit law for `N`, is stationary and aperiodic.  At residue
resolution `3^k`, if the noise digits have law `p`,

```text
H(one role mod 3^k)=k log 3,
H(all roles mod 3^k)=(r-1)k log 3+kH(p),
D_k=k(log 3-H(p)).                                    (5.6)
```

Again these are spatial-resolution entropies, not positive temporal entropy
rates.  The nonuniform digit law is singular to Haar by the digit-frequency
law, so the full joining is singular to product and has infinite KL
information.  Nevertheless it has no coordinate/complement deterministic
common factor.  Indeed the additive-noise conditional operator sends a
nontrivial character `gamma` to the corresponding character times
`hat kappa(gamma)`, and

```text
sup_(gamma!=1)|hat kappa(gamma)|
 =|p_0+p_1 exp(2pi i/3)+p_2 exp(4pi i/3)|<1.           (5.7)
```

Thus conditional expectation is a strict contraction on the centered
coordinate space; a common factor would give a centered norm-one vector.
This aperiodic model shows directly that infinite full mutual information
still need not contain deterministic common data.

### 5.1 Exact off-diagonal-origin audit of the models

The finite rotation model cannot be an off-diagonal cluster of its marginal
`Z`-action.  There are only `q` powers of `R`; after a subsequence every
difference `n_i(m)-n_0(m)` is constant modulo `q`, so every cluster remains
a graph of fixed translations.  Its pair marginals are never product.

The odometer conclusion is identical.  Compactness of the `3`-adic group
lets all power differences converge along a subsequence, and the graph
measures converge to a graph of fixed `3`-adic translations, not to a
properly independent joining.

These models therefore test exactly the entropy/common-factor inference and
do not counterfeit the missing graph origin.

---

## 6. Can a nonproduct secret joining be a graph limit of one mixing `Z`-action?

For the present hypotheses, this is not a separate realization problem.  If
a mixing automorphism `T` and separated tuples have

```text
(T^(n_0(m)),...,T^(n_(r-1)(m)))_*mu ->nu!=mu^r        (6.1)
```

with every proper marginal product, then `T` fails mixing of order `r`
along that sequence.  If `r` is least, (6.1) is exactly the unresolved
Rokhlin multiple-mixing step.  Conversely every least-order failure gives
such a `nu`.  Calling a hard- or noisy-secret joining an off-diagonal limit
without constructing (6.1) would assume the object under investigation.

The literature boundary agrees with this audit.

- Ryzhikov's review, [*Multiple mixing, 75 years of Rokhlin's
  problem*](https://arxiv.org/abs/2411.07234), records that mixing versus
  higher-order mixing for one `Z`-automorphism remains open.
- The earlier joining survey [*Markov intertwining operators, joinings, and
  asymptotic properties of dynamical
  systems*](https://arxiv.org/abs/2103.07435) explicitly lists even the
  existence of a nontrivial pairwise-independent joining for a weakly mixing
  zero-entropy system as an open question.  Graph origin is more restrictive
  still.
- Janvresse and de la Rue, [*A Class of pairwise-independent
  Joinings*](https://arxiv.org/abs/0704.3358), obtain positive entropy (or a
  periodic alternative) under the much stronger PIJ hypothesis that one
  coordinate is a fixed continuous/finite-window function of the other two.
  The graph decoder in (2.4) moves to lag `n_j(m)-n_i(m)`, and Theorem 4.1
  shows that no fixed decoder is inherited.  Their theorem therefore cannot
  be applied without first proving precisely the missing uniform
  standardization.

No general theorem was found which turns zero entropy plus (6.1) into
`B_i subset B_(-i)`, a nontrivial complementary common factor, or a
nonproduct proper marginal.  A theorem yielding the last conclusion would
contradict the already proved proper-product marginal law and hence close the
least-order step immediately.  A theorem yielding a fixed finite-window
coordinate decoder would close it through the cited PIJ rigidity.  Either is
new theorem-strength information, not an entropy corollary.

---

## 7. Exact surviving theorem and reopen criterion

The full entropy/relative-extension ledger inherited by a hypothetical bad
graph limit is now:

```text
finite graph stage:
  one coordinate = whole graph algebra;
  point fibers over every coordinate;
  h(S)=0 and h(S|coordinate)=0;
  specific total-correlation rate=0;

least-order graph limit:
  every proper role algebra is product;
  every pairwise coordinate intersection is trivial;
  h(S|C)=0 for every invariant C;
  relative Pinsker over every C = whole joining algebra;
  D_N increases to infinity but D_N/N->0;
  full mutual information across every complementary split=infinity;
  deterministic common data across a complementary split=undecided.       (7.1)
```

The graph-specific facts which remain rigorous are the pullback identity
(2.3), the moving point-fiber identity (2.4), and the noncommuting profile
(3.13).  The first two lose their fixed coordinate content as the lags
escape; the third records that loss rather than preventing it.

This is consistent with the existing entropy branch rather than a renaming
of its frontier.  R-047 already records the joint-block noncommutation;
R-106 proves zero entropy of multitrack limits and the two-track `bar-d`
separation; R-131 proves `D_N` is unbounded but zero-rate.  The additional
R-175 ledger is the simultaneous calculation of all coordinate/complement
conditional entropies and relative KS algebras, the exact loss (4.3) of
finite-stage point fibers, the R-141 zero-entropy compatibility audit, and
the hard/noisy common-factor alternatives with their off-diagonal-origin
check.

This route should be reopened only after an additional theorem supplies at
least one of the following from the synchronized full graph sequence:

1. a decoder for one role from its complement with a window/rule drawn from
   a fixed compact family;
2. a nonconstant common statistic in a complementary intersection, together
   with a fixed finite approximation whose scale is controlled independently
   of `m`;
3. a conditional-information lower bound which survives after exposing
   finitely many translated constraints and forces a proper-role defect; or
4. a graph-limit topology stronger than fixed-cylinder weak convergence and
   proved, rather than assumed, for the given arbitrary separated sequence.

Zero entropy, zero relative KS entropy, full-process singularity, infinite
mutual information, and equality of the finite-stage coordinate algebras
supply none of these.  KS entropy semicontinuity is not invoked anywhere:
only exact graph pullback, fixed-finite-table continuity, entropy
subadditivity, and invariance/ergodicity of the product row process are used.

---

## 8. Quantifier audit

1. **Localization.**  The zero-entropy factor comes only from the relative-K
   Pinsker characteristic theorem.  No arbitrary partition tail is promoted
   to the global Pinsker algebra.
2. **Homogenization.**  R-141's zero-entropy cyclic root is allowed; its
   Bernoulli balanced-sign lift is not used.
3. **Signed times.**  Equations (2.3)--(2.4) hold for arbitrary integer
   powers.  No positivity or ordering is assumed.
4. **Weak convergence.**  Shannon entropy is passed only for one fixed
   finite block as in (3.12).  Conditional entropy over a complete coordinate
   algebra and KS entropy are never declared continuous.
5. **Limit order.**  The graph diameter is fixed before `N->infinity` in
   (2.9)--(2.14), and `N` is fixed before `m->infinity` in (3.12).  Equation
   (3.13) records rather than exchanges these quantifiers.
6. **Secret models.**  The cyclic and odometer laws are stationary
   zero-entropy self-joinings with exact proper-product marginals.  They are
   explicitly proved not to be off-diagonal clusters of their marginal
   actions and are not presented as mixing counterexamples.
7. **Graph-origin theorem.**  Theorem 4.1 is an actual one-generator mixing
   graph example showing loss of determinism, but its limit is product.  The
   additional assertion that a nonproduct top defect prevents that loss is
   exactly what remains unproved.
