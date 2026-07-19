# R-661: stationary orbit keys, bounded circuits, and the one-chart frontier

## 0. Scope and current verdict

Let `T` be an invertible mixing automorphism of a standard probability
space, and write

```text
U f=f o T^(-1).
```

This note tests whether the chart-independent obstruction

```text
h_(2n-1)=r_n,       h_(2n)=r_0 r_n                 (0.1)
```

from R-639 can be removed by stationarity strongly enough to complete the
one-product-chart construction of R-635/R-637.

There are three rigorously different regimes.

1. A fixed circuit whose input times stay in one bounded-diameter cluster,
   with one cluster anchor tending to infinity in absolute value (hence all
   input addresses escaping), is one common translate of a fixed observable.
   Mixing rules out every nonconstant strong, or bounded probability, limit.
   In this exact common-translate sector the statement holds for arbitrary
   Borel circuits because no weak joining passage is used.

2. A finite phase monomial at distinct nonzero signed linear slopes is
   excluded by R-639's cancellation induction.  More generally, a fixed
   unit-valued separated monomial converging strongly to a fixed unit-valued
   key produces a norm-one off-diagonal phase relation.  R-332 closes this
   endpoint for arities two and three under ordinary mixing, and at arbitrary
   arity only when every proper limiting marginal is product, as at a least
   failed order.  It is not a general higher-arity consequence of twofold
   mixing.

3. At a least failed order, a regular fixed decoder on fair binary role signs is
   rigid: product proper faces force its truth table to flip on every cube
   edge, hence it is parity up to sign and falls into the hard phase endpoint.
   Outside that binary/full-proper-face sector, a fixed finite-state decoder
   or a compact continuous/Lipschitz decoder on finitely many
   pairwise-separated orbit inputs gives a stationary hard-secret graph
   constraint in the corresponding pushed off-diagonal law.
   Pairwise mixing alone gives only the two-coordinate product faces.  It
   does not make every proper coalition product, make the decoder Latin, or
   exclude non-Latin perfect-secret tensors.  Thus the blanket assertion for
   arbitrary finite alphabets is not proved by finite-word rigidity.

Growing regular circuits are not a removable pathology.  If a mixing zero-entropy
system has a finite generator `P`, then every remote future half-line
generates the whole probability algebra.  Consequently every fixed finite
partition, and every fixed bounded observable, is approximated by Boolean
circuits of finite but potentially increasing collections of names `T^n P`
with all input times beyond an arbitrary cutoff.  These are exact stationary
moving-key circuits.  The theorem gives no uniform complexity bound and does
not prove that minimal complexity diverges.  R-635's nonsummability theorem
is the quantitative ledger which prevents pointwise small deletion errors
from being summed through an uncontrolled decoder.

Therefore absence of finite phase keys does not supply the missing compactness
for a Maharam/back-and-forth construction.  The strongest surviving fusion
statement is still R-637's conditional theorem: summably Cauchy two-sided
chart moves, consecutive no-gap intervals, and summable later movement of
each protected code yield one generating chart.  Producing those stage data
from qualitative mixing remains the one-chart assertion itself.  No full
multiple-mixing proof is obtained here.

---

## 1. Circuits and convergence conventions

### 1.1 Raw Borel circuits versus regular fixed complexity

Fix compact metric input spaces `K_1,...,K_q`, bounded observables

```text
f_j:X->K_j,
```

and a bounded row-independent Borel circuit

```text
Phi:K_1 x ... x K_q -> C.                            (1.1)
```

For integer addresses `k_(j,m)`, put

```text
X_m=Phi(U^(k_(1,m))f_1,...,U^(k_(q,m))f_q).          (1.2)
```

Fixed offsets can be absorbed into the observables.  Merely requiring `q`,
the observables, and the Borel function `Phi` not to depend on `m` is **not**
a legitimate bounded-complexity condition: one Borel function can memorize
countably many moving graph carriers, as the Borel countermodel in Section 4
shows.

The regular fixed-complexity sectors used below are instead:

```text
(F) finite-valued inputs and one fixed truth table;
(C) fixed compact input/output models and a continuous decoder;
(L) a decoder with one fixed coordinatewise Lipschitz bound. (1.2a)
```

In (F), convergence is taken for the pushed finite laws.  In (C)--(L), the
pushed compact laws are required to converge weakly; for fixed measurable
factor maps this follows from ordinary joining convergence because
continuous target-coordinate tests pull back to bounded measurable
rectangle tests.  The factor maps need not be continuous on `X`.  A family
of increasing arity, changing finite truth table, or unbounded Lipschitz
load is not uniformly regular fixed complexity.  Raw Borel circuits remain
valid in the exact common-translate calculation of Section 2, where no
joining limit is passed.

For uniformly bounded `X_m`, convergence in probability to a bounded `S`
implies convergence in every `L^p`, `p<infinity`, after the usual uniform-
integrability estimate.  In particular, throughout the bounded circuit
problem,

```text
convergence in probability <=> convergence in L2.   (1.3)
```

The reverse implication is Chebyshev.  Thus it is enough to audit strong
`L2` limits.

### 1.2 Address clusters

After passing to a subsequence, every fixed finite address family admits a
partition into clusters such that

```text
k_(j,m)-k_(ell,m) stays constant in m within a cluster,
|k_(j,m)-k_(ell,m)| -> infinity between clusters,   (1.4)
```

provided all bounded differences are first thinned to constant values.
Indeed an integer sequence which does not escape has a constant subsequence;
iterate over the finitely many pairs.  The cluster anchors may have arbitrary
signs and need not be monotone.

Inside one cluster, the fixed offsets are absorbed into one vector-valued
observable.  A one-cluster circuit is therefore one common translate.  Two
or more clusters are the genuine off-diagonal secret problem.

---

## 2. Complete one-cluster rigidity

### Theorem 2.1 (bounded-diameter stationary circuit rigidity)

Let `T` be mixing.  Let `a_m` be integers with `|a_m|->infinity`, let
`b_1,...,b_q` be fixed integers, and let `Phi` be any bounded Borel circuit
as in (1.1).  If

```text
Phi(U^(a_m+b_1)f_1,...,U^(a_m+b_q)f_q) -> S          (2.1)
```

in probability, then `S` is constant almost surely.  In fact the fixed
observable

```text
F=Phi(U^(b_1)f_1,...,U^(b_q)f_q)                    (2.2)
```

is already constant.

#### Proof

Multiplicativity of the Koopman action and functional calculus give

```text
Phi(U^(a_m+b_j)f_j:j<=q)=U^(a_m)F.                  (2.3)
```

The sequence is uniformly bounded, so probability convergence is strong
`L2` convergence.  Mixing gives

```text
U^(a_m)F -> int F dmu                              (2.4)
```

weakly.  Hence the strong limit is the constant `int F dmu`.  Norm
preservation and strong convergence give

```text
||F||_2=|int F dmu|.                                (2.5)
```

Equality in Cauchy--Schwarz forces `F` to be constant.  This proof uses
`|a_m|->infinity`, so arbitrary signs are allowed.  QED.

### Corollary 2.2 (finite bounded-diameter clusters)

If `max_(j,ell)|k_(j,m)-k_(ell,m)|` is bounded while every address escapes,
then after any subsequence on which the circuit has a probability limit,
the limit is constant.  The finitely many bounded integer differences can
be made constant by a further subsequence, and Theorem 2.1 applies.

This closes same-time circuits, fixed offsets, parity, majority, threshold
gates, and arbitrary finite truth tables moving as one block.  It does not
address two or more mutually escaping clusters.

---

## 3. Phase monomials and exact hard endpoints

### 3.1 Signed linear slopes

R-639 proves the following exact theorem.  If `T` is weakly mixing,
`c_1,...,c_q` are distinct nonzero signed integers, `|F_j|=1`, and

```text
product_(j=1)^q U^(c_j n)F_j -> S in L2,            (3.1)
```

then `S` is constant.  Repeated slopes group, fixed offsets absorb, and a
zero-slope factor is exactly an explicit fixed reader.  The proof forms

```text
U^(c_1)X_n conjugate(X_(n+1)),                      (3.2)
```

cancels the first slope, and inducts.  Weak mixing removes the final
eigenfunction.  It works for positive and negative slopes.

The argument depends on the affine relation between row `n` and row `n+1`.
For arbitrary superlacunary address arrays there need be no fixed translate
which aligns one input in two consecutive rows, so (3.2) has no analogue.

### 3.2 What an arbitrary separated phase key gives

Let `S,F_1,...,F_q` be unimodular, assume

```text
min_j |k_(j,m)| -> infinity,
min_(j!=ell)|k_(j,m)-k_(ell,m)| -> infinity,         (3.3)
```

and suppose

```text
X_m=product_j U^(k_(j,m))F_j -> S in L2.            (3.4)
```

Then

```text
int conjugate(S) X_m dmu -> 1.                      (3.5)
```

This is a norm-one `(q+1)`-point phase coefficient.  Every variable in the
limiting relation

```text
S=product_j Y_j                                     (3.6)
```

is recovered from all the others by multiplication and conjugation.  Thus
the endpoint is hard and full-division.  It is substantially stronger than
a general deterministic Boolean decoder.

Equation (3.5) is useful classification, but it is not by itself a twofold-
mixing contradiction: asserting that every such norm-one off-diagonal phase
joining is impossible requires the separate hard-phase/compact-factor
endpoint theorem.  The present chart argument must not silently extend that
endpoint from monomials to soft or non-Latin circuits.

### 3.3 Fixed Lipschitz decoders and deletion cores

For a probability subalgebra `A`, put

```text
d_A(f)=||f-E_A f||_2.                               (3.7)
```

If `Phi` is coordinatewise Lipschitz on a fixed bounded polydisc with total
constant `L_Phi`, then conditional expectation as best approximation gives

```text
d_A(Phi(f_1,...,f_q))
 <= L_Phi sum_j d_A(f_j).                           (3.8)
```

Consequently, if a fixed circuit output converges strongly to `S` and every
input becomes asymptotically `A_i`-measurable for every fixed deletion
`A_i`, then `S` lies in every deletion range.  A scalar common core forbids
a nonconstant `S`.  This is the exact way a fixed key would obstruct a
candidate chart.  It says nothing when `q L_Phi` grows with the row.

---

## 4. Regular fixed circuits and the Borel row-memorization wall

Assume the cluster anchors, together with time zero, are pairwise separated.
Passing to a joining subsequence gives a stationary joining

```text
lambda=lim_m (Id,T^(a_(1,m)),...,T^(a_(d,m)))_*mu.  (4.1)
```

Let `Z_(j,m)` be fixed finite- or compact-valued coordinate observations of
the `j`th cluster, let `S_m=S(x)` be a fixed root observation, and pass
further so that their pushed laws `nu_m` converge weakly to `nu`.  This
passage is automatic for fixed compact factor maps: products of continuous
coordinate tests pull back to the rectangle tests defining joining
convergence.

If the variables are finite-valued and a fixed truth table satisfies

```text
Pr{S_m != Psi(Z_(1,m),...,Z_(d,m))}->0,             (4.2)
```

then `nu` is supported on the corresponding finite graph, because its
mismatch set is clopen.  If the variables are compact-valued, `Psi` is
continuous, and the circuit output converges to `S_m` in probability, then
boundedness upgrades this to `L2` and weak convergence of `nu_m` applied to
a continuous distance-to-graph function again gives graph support.  More
generally the same conclusion holds when the mismatch set is a
`nu`-continuity set.

Conversely, in the finite-valued case, support of `nu` on the graph gives

```text
Pr{S_m != Psi(Z_(1,m),...,Z_(d,m))} ->0,            (4.2a)
```

and for compact variables with continuous `Psi` the analogous conclusion
follows by testing the continuous graph distance.  No graph passage in
either direction is asserted for an arbitrary Borel decoder without a
continuity-set hypothesis.

### Borel countermodel: one decoder memorizes all Bernoulli rows

Let

```text
X={-1,1}^Z,       mu=(fair sign)^Z,                 (4.2b)
```

let `T` be the two-sided shift, and let `S(x)=x_0`.  This is a compact
Bernoulli mixing system and `S` is a fair nonconstant sign.  For `m>=1` put

```text
G_m={(z,T^(-m)z):z in X},
H_m=G_m setminus union_(1<=ell<m)G_ell.             (4.2c)
```

The `G_m` are closed.  Their pairwise intersections consist of periodic
points and are `mu`-null.  Define one bounded Borel decoder on `X^2` by

```text
Psi(z,w)=S(T^m z) if (z,w) in H_m,
Psi(z,w)=1         outside union_m G_m.             (4.2d)
```

The priority sets `H_m` make this definition single-valued.  For every fixed
`m`, outside the null set of periodic `x`,

```text
Psi(T^(-m)x,T^(-2m)x)=S(x).                         (4.2e)
```

Nevertheless Bernoulli mixing of all orders gives

```text
(x,T^(-m)x,T^(-2m)x)_*mu -> mu^3.                  (4.2f)
```

Since `mu` is nonatomic, Fubini gives

```text
(mu tensor mu)(union_m G_m)=0.                     (4.2g)
```

Thus `Psi=1` for `mu^2`-almost every limiting input pair, while the limiting
root sign is fair and independent.  The product limit is not supported on
the Borel graph `S=Psi`.  This is an exact stationary **mixing** countermodel
to treating one row-independent Borel decoder as bounded complexity.  It is
not a multiple-mixing counterexample: the underlying Bernoulli shift is
mixing of all orders, and the decoder stores the moving graph index in a
discontinuous null carrier.

Twofold mixing gives only

```text
(x_0,z_j) has product law,
(z_j,z_ell) has product law                         (4.3)
```

for distinct clusters.  It does not make all proper marginals of (4.1)
product.  Even if one separately works at a least failed order so that every
proper marginal is product, the resulting regular graph support is merely a
perfect-secret relation.  A deterministic output can be independent of
every proper coalition without
the relation being invertible in every input.  Balanced non-Latin secret
tensors on larger alphabets (for example four-symbol shares with a binary
secret) are finite exact examples.

Concretely, let `Y_1,...,Y_d` be independent uniform elements of `Z/4Z` and
put

```text
S=(-1)^(sum_j Y_j).                                  (4.3a)
```

Omitting any one share leaves an independent uniform parity mask, so every
proper marginal of `(S,Y_1,...,Y_d)` is the corresponding product.  The
secret is deterministic from all shares.  But after fixing `S` and all
shares except `Y_i`, exactly two values of `Y_i` remain possible.  Thus no
share is recoverable and the graph is not a full-Latin relation.  This is
the larger-alphabet stress used below; it does not contradict the binary
edge-flip theorem.

### Proposition 4.1 (fair binary least-order circuits are parity)

Let `d>=2`.  Let `(S,Y_1,...,Y_d)` be fair signs such that every proper
coordinate marginal is the corresponding fair product.  Suppose

```text
S=Phi(Y_1,...,Y_d) a.s.                             (4.4)
```

for a Boolean truth table `Phi:{-1,1}^d->{-1,1}`.  Then there is one
`epsilon in {-1,1}` such that

```text
Phi(y_1,...,y_d)=epsilon product_j y_j              (4.5)
```

on the whole cube.

#### Proof

Fix `i` and `y_(-i)`.  The marginal `(S,Y_(-i))` is product, so conditional
on `Y_(-i)=y_(-i)` the sign `S` is fair.  The remaining input `Y_i` is also
fair and the output is deterministic.  Hence the two values

```text
Phi(1,y_(-i)), Phi(-1,y_(-i))                       (4.6)
```

are opposite.  Thus `Phi` flips on every edge of the Boolean cube.  The
ratio

```text
R(y)=Phi(y)/(product_j y_j)                         (4.7)
```

is unchanged on every edge.  The cube is connected, so `R` is the constant
`epsilon`.  QED.

At a least failed mixing order, lower-order mixing gives all proper product
marginals.  Thus strong convergence of a fixed Boolean circuit of fair role
signs gives (4.4), and Proposition 4.1 turns it into

```text
S product_j Y_j=epsilon a.s.                        (4.8)
```

Equivalently the separated all-role correlation has modulus one.  Apply the
registered R-332 hard-phase endpoint with exactly the following data: one
fixed finite `r=d+1`, fixed unimodular observables in all roles, an arbitrary
signed pairwise-separated row, a limiting joining whose every proper
marginal is product, and a correlation of modulus one.  R-332 proves, via
Pinsker localization and the resulting compact-Haar affine response factor,
that every responding phase is constant; a nontrivial mixing compact
abelian `Z`-factor would be Bernoulli of positive entropy and cannot lie in
the Pinsker factor.  Relation (4.8) has nonconstant fair phases and is
therefore impossible.  Thus the fair-binary fixed-circuit sector is excluded
for arbitrary signed pairwise-separated rows.  No endpoint with weaker
proper-marginal or subunit-correlation hypotheses is invoked.

The hypotheses are essential.  Pairwise product faces alone do not give the
conditional fairness used in (4.6).  For alphabets larger than two, balanced
coordinate lines need not be bijections, and deterministic perfect-secret
graphs outside the Latin convex hull exist.  A soft bounded output without
the norm-one equality also does not enter the hard-phase endpoint.

For raw Borel decoders the following proposed implication is false by the
preceding Bernoulli countermodel:

```text
mixing + fixed finite-input raw Borel circuit + separated addresses
       + strong fixed key => contradiction.         (4.9)
```

For regular finite/continuous/Lipschitz decoders it is proved here only for
the one-cluster case, the phase-monomial sectors in Section 3, and the
least-order fair-binary sector of Proposition 4.1.  For a general regular
multi-cluster circuit, proving (4.9) would be an origin-sensitive hard-secret
exclusion of higher-order strength, not a consequence of ordinary
weak-nullity.

---

## 5. Growing stationary keys are unavoidable at zero entropy

### Theorem 5.1 (remote-future circuit recovery)

Let `T` be invertible and let `P` be a finite generating partition with
entropy rate zero.  Then for every integer `N`,

```text
bigvee_(n>=N) T^n P = B mod 0.                      (5.1)
```

Consequently, for every finite partition `Q` and every `epsilon>0`, there
are a finite set `K subset [N,infinity) intersect Z` and a finite Boolean
circuit of the labels `(T^n P)_(n in K)` whose output partition `Q_(N)`
satisfies

```text
Pr{Q_(N) != Q}<epsilon.                             (5.2)
```

For every bounded `f` and `epsilon>0`, a bounded finite-valued circuit of
the same remote names approximates `f` in `L2` within `epsilon`.

#### Proof

Apply the entropy-rate identity to `T^(-1)` (which has the same zero entropy)
to get, in the displayed partition orientation,

```text
H(P | bigvee_(n>=1)T^nP)=0.                         (5.3)
```

Thus `P` is measurable in its strict positive half-line.  Applying `T^(-1)`
to this inclusion puts `T^(-1)P` in `bigvee_(n>=0)T^nP`; induction recovers
every negative iterate.  A common translation gives the same assertion from
every cutoff `N`, and generation proves (5.1).  The consecutive finite joins
`bigvee_(n=N)^M T^nP` increase to (5.1).  Martingale convergence approximates
every atom of `Q` in measure by a union of atoms of one such join.  Resolving
overlaps by a fixed label order gives (5.2), with `K=[N,M]`.  Simple-function
approximation proves the bounded-observable statement.  QED.

Choosing `N->infinity` and `epsilon_N->0` yields a sequence of genuine
stationary orbit circuits converging strongly to any prescribed fixed key.
The construction uses a consecutive remote window, so its sites are not
pairwise separated: their minimum gap is one.  Its window length and truth
table are allowed to grow, and the theorem supplies no uniform arity or
influence bound.  It therefore stresses unbounded-complexity compactness; it
is not a separated-row counterexample and does not contradict Section 4.

### Proposition 5.2 (exact entropy and heat-bath nonsummability)

Let `A` be a probability subalgebra and let `P=(P_a)_(a=1)^M` be a finite
zero-entropy generator.  Put

```text
p_(n,a)=E_A 1_(T^nP_a),
r_n=sum_a int p_(n,a)(1-p_(n,a))dmu
   =sum_a ||1_(T^nP_a)-p_(n,a)||_2^2.               (5.4)
```

If `A` is proper, then

```text
sum_(n>=0) r_n=infinity,
sum_(n>=0) H(T^n P | A)=infinity.                  (5.5)
```

#### Proof

Take the relatively independent self-coupling `mu tensor_A mu`.  Conditional
on `A`, the two `T^nP` labels are iid with probabilities `p_(n,a)`, so their
mismatch probability is exactly `r_n`.  If `sum_n r_n<infinity`, the first
Borel--Cantelli lemma says that the two future label sequences differ only
finitely often almost surely.  Hence for some random integer `N_0` they agree
at every `n>=N_0`.  By (5.1), the name map from every deterministic future
cutoff is generating and therefore injective modulo null sets.  Taking the
countable union over possible `N_0` shows that the relative coupling is
supported on the diagonal.  A relatively independent self-coupling is
diagonal exactly when `A=B` modulo null sets, contrary to propriety.

For every probability vector `p`, the elementary inequality

```text
1-sum_a p_a^2 <= -sum_a p_a log p_a               (5.6)
```

follows from `-log p_a>=1-p_a`.  Integrating gives
`r_n<=H(T^nP|A)`.  Thus summable conditional entropies would imply summable
`r_n`, already excluded.  QED.

In particular, for a proper product deletion algebra the exact influence
series is nonsummable.  This is stronger than merely saying that some
remote decoder has a large formal Lipschitz constant.

If a remote decoder uses inputs at `K_N` and has a bounded-difference or
Lipschitz ledger

```text
d_A(Q) <= decoding_error_N
          + sum_(n in K_N) L_(n,N) d_A(T^nP),       (5.7)
```

then pointwise convergence `d_A(T^nP)->0` does not make the row sum vanish.
The remote-future theorem supplies exactly the growing circuits on which
that exchange of limits fails.

Parity and majority illustrate opposite loads.  Parity has maximal total
influence even when every proper raw coalition is independent of the output.
Majority has vanishing individual influence but a growing total influence.
Error-correcting decoders trade individual robustness for increasing block
size.  None gives the uniform row-sum estimate needed to put the recovered
key into the fixed deletion core.

### 5.3 A stronger invariant: remote decoder load

The exact replacement for the false no-key principle is a load, not an
existence predicate.  Fix bounded `f`, a subalgebra `A`, and a finite
generator `P`.  For `N` define `Lambda_A(N,f)` as the infimum of

```text
||f-Phi(g_1,...,g_q)||_2 + sum_(j=1)^q L_j d_A(g_j) (5.8)
```

over all finite lists of bounded scalar functions `g_j` of individual
labels `T^(n_j)P`, with `n_j>=N`, and all coordinatewise Lipschitz decoders
`Phi`, defined on a convex bounded set containing the label values and their
conditional averages, satisfying

```text
|Phi(z)-Phi(z')| <= sum_j L_j |z_j-z'_j|.           (5.9)
```

The best-approximation and Lipschitz argument of (3.8) gives the fully
uniform lower bound

```text
Lambda_A(N,f) >= d_A(f)             for every N.    (5.10)
```

Theorem 5.1 says that the first term in (5.8) can tend to zero as `N` tends
to infinity.  If `f` is not `A`-measurable, (5.10) forces the aggregate
weighted deletion load to remain positive.  This detects parity, majority,
moving pads, and arbitrary growing remote decoders in one formula.  It is
strictly stronger than saying that no fixed finite key exists.

The load invariant is nevertheless chart-relative and one-sided.  It gives
no upper bound which would make the next R-637 stage legal, and minimizing
circuits may change completely with `N`.  Thus it identifies the quantity a
fusion proof must redistribute but does not provide that redistribution.

---

## 6. Consequences for Maharam/back-and-forth chart fusion

R-639's finite Maharam lemma realizes every finite list of orbit observables
outside every finite deletion head.  This finite satisfiability is compatible
with the paired-key obstruction because a key can move beyond all standard
coordinates.  Stationarity excludes fixed keys only in the one-cluster,
phase, and least-order fair-binary sectors proved above.  It does not exclude
raw Borel row memorization, and the general regular multi-cluster sector is
unresolved.  Independently, Theorem 5.1 supplies genuine growing
remote-future keys in the zero-entropy case.

This defeats only the proposed **no-key compactness criterion**.  It does not
defeat (SC).  The one-chart property asks, for each fixed deletion, that the
individual quantities in (5.4) tend to zero.  Proposition 5.2 requires their
sum to diverge, and ordinary convergence is fully compatible with a
nonsummable series.  A successful SC chart would therefore coexist with the
remote decoders: their nonvanishing aggregate load across potentially growing
input sets, rather than one fixed input, would carry the recovered key.

R-637's complete positive statement remains valid.  If charts `g_s` satisfy

```text
d(g_s,g_(s-1)) <= gamma_s,       sum_s gamma_s<infinity,       (6.1)
```

if their protected time intervals are consecutive and cover a full tail,
and if every old finite code has summable later label movement, then the
two-sided complete automorphism metric gives an invertible generating limit
chart and the deletion errors tend to zero at every time.

The missing construction is the stage data.  At a prescribed next start
`a_s`, exact legality is the dependence cost

```text
d_s(a_s,L_s;g_(s-1),D_s) <= delta_s.                (6.2)
```

Qualitative mixing only gives an eventual threshold for each already fixed
length `L_s`; the threshold depends on the current chart and protected
control.  It gives neither a self-fitting horizon beginning at the forced
next start nor a uniform reachable-history envelope.  Absence of a fixed
finite phase key does not bound these thresholds and does not control the
growing circuits of Section 5.

Zero entropy adds a sharp warning: any monotone scheme which protects enough
old code to recover a growing immediate past pays a positive movement cost
when it makes the next symbol fresh.  At the same time, a summable per-time
deletion-error ledger would make a proper deletion algebra equal the whole
source.  Hence a successful construction, if it exists, must use
nonsummable pointwise errors and cannot be the monotone
protected-immediate-past scheme ruled out by R-637; it would have to
redistribute old predictors while still converging as an automorphism.  No
Maharam back-and-forth lemma proved here has those simultaneous properties.

---

## 7. Stress ledger and exact frontier

* **The R-639 pair.**  It defeats every scalar-core deletion family but is
  not a stationary orbit family; its fixed key does not translate with the
  moving masks.
* **Moving pads.**  One pad sequence is triangularly rechartable.  Retaining
  masks and pads recovers the key and exposes the nonlinear obstruction.
* **Parity and majority.**  They show respectively maximal total load and
  small individual influence with divergent aggregate load.
* **Zero-entropy mixing.**  Theorem 5.1 supplies actual stationary growing
  keys, while (5.4) forbids summable deletion-error shortcuts.
* **Rank-one mixing with trivial point homoclinic group.**  A construction
  cannot rely on pointwise finite-support coordinate changes or an ergodic
  homoclinic group.  The chart criterion is a strong Markov-operator limit,
  not a point-homoclinic assertion.
* **Superlacunary rows.**  They defeat consecutive-row cancellation.  The
  general regular multi-cluster sector remains open, while a raw Borel
  decoder can memorize even the simple Bernoulli row of Section 4.
* **Signed rows.**  The one-cluster theorem uses absolute escape, and the
  signed-slope theorem allows nonzero negative slopes.  No positivity or
  monotonicity is assumed.
* **Full eventual tail.**  Arbitrarily late good finite intervals have
  quantifiers `forall L forall M exists N`; one chart needs
  `exists N forall n>=N`.  No compactness step in this note exchanges them.

The strongest unconditional new statements are Theorem 2.1, the regular
graph-passage and Borel countermodel of Section 4, and the growing-key/load
theorems in Section 5.  They show why a proof based only on sectoral absence
of bounded stationary keys cannot close the chart fusion.

The remaining sufficient input is still a relative fixed-start repair which,
inside every prescribed chart neighborhood, appends the next consecutive
target while preserving all earlier componentwise deletion inequalities
with shrinking margins and without summable per-time errors.  Such an input
would invoke R-637, produce the R-635 chart, and therefore prove mixing of
all finite orders.  It is not derived here.

---

## 8. Verification and theorem ledger

The exact finite algebra is checked by
`verify_r661_stationary_key_chart.py`.  It verifies:

1. orthonormality and fixed-key recovery for (0.1);
2. common-translate covariance for positive and negative offsets;
3. exhaustive Boolean-line rigidity for two, three, and four input roles;
4. finite parity graph laws, all proper product faces, and exact mismatch;
5. a finite cyclic row-memorizing lookup-table stress, explicitly marked
   nonmixing and used only to check the graph-carrier algebra;
6. the `Z/4Z` deterministic perfect secret with all proper product faces and
   two possible values for every missing share;
7. an invertible finite zero-entropy name whose every consecutive remote
   three-symbol window decodes the state;
8. the conditional-iid heat-bath identity and a positive periodic
   nonsummable load;
9. maximal parity influence versus vanishing individual but growing total
   majority influence.

The checker is only a finite sanity test.  Theorem 2.1, the Bernoulli Borel
countermodel of Section 4, Theorem 5.1, and Proposition 5.2 are proved
measure-theoretically above.  The hard fair-binary endpoint imports R-332
only with its fixed unimodular, norm-one hypotheses: ordinary mixing closes
arities two and three, while arbitrary arity additionally requires every
proper limiting marginal to be product.  No finite computation is used as
evidence for an unrestricted chart or mixing theorem.

The route remains incomplete at the relative fixed-start fusion input of
Section 7.  Absence of bounded regular stationary keys is proved only in the
exact sectors listed above; raw Borel keys exist, general regular
multi-cluster keys remain unresolved, and growing remote-future decoder load
is unavoidable.
