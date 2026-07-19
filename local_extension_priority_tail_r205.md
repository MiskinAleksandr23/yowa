# R-205: local extension, priority tails, and finite-chart nonlocking

## 0. Verdict

There is a correct priority formulation of the proposed compactness route.
Fix the bad integer shapes once they are introduced, preserve their
correlation constraints at every later stage, and enumerate all ordinary
cylinder-pair mixing obligations.  There are two valid tail ledgers:

```text
eventual-uniform ledger:
  for every fixed (C,D,epsilon) there are N,J such that
  every stage j>=J and every |n|>=N obey the bound;

pointwise-envelope ledger:
  fix e_(C,D)(n)->0 and, for every fixed (C,D,n),
  preserve c_(C,D,n)<=e_(C,D)(n) from some stage onward.       (0.1)
```

Either ledger makes every weak cluster law ordinarily strongly mixing.
The second one can be scheduled using only finitely many new lag
constraints at each stage.  It is therefore an important qualification to
the sufficient uniform-tail criterion in R-144: an entire tail need not be
settled at one finite stage if every individual signed lag is later locked
against a preassigned envelope.

R-188 does not supply the finite-intersection statement needed by either
ledger.  Its inverse-function theorem realizes one prescribed finite
marginal in a neighborhood `U_F` which depends on the whole finite set
`F`.  It gives no radius uniform in a growing family of fixed nonzero bad
moments, no compatibility between the charts for successive `F`, and no
mixing estimate uniform over later extensions.

There is an exact fixed-test obstruction, stronger for this scheme than
R-144's moving-event alpha-mixing or `d_bar` warnings.  For every `q` and
`0<rho<1` there is a primitive binary `q`-step Markov law
`nu_(q,rho)` such that

```text
every q consecutive coordinates are exactly fair iid,
E X_0 X_q=rho.                                         (0.2)
```

Thus, beyond any prescribed finite chart and any proposed tail cutoff, two
primitive mixing extensions can have exactly the same chart while one has
a correlation spike of size `rho/4` for the same fixed one-site event.
Taking a product with an arbitrary R-188 realization preserves every old
bad shape globally on the first coordinate while producing the spike on a
second coordinate.  The product alphabet is fixed and finite.

The obstruction is genuinely topological.  In the compact space of
centered stationary binary laws, every closed set imposing one fixed-event
tail bound after a fixed cutoff is nowhere dense.  Its complement is dense
even in primitive finite-state hidden-Markov laws.  Consequently ordinary
strong mixing is meagre in that ambient centered space.  Moreover the
delayed-copy laws can be chosen with summable successive distance in any
compatible weak metric while their fixed-event spikes escape to infinity.
Weak-Cauchy or summable-weak perturbation schedules therefore do not
replace an explicit tail ledger.

This is a scheme-specific no-go, not a proof that the desired process does
not exist.  A bespoke construction could still prove the nonemptiness of
all finite priority intersections, in which case compactness would produce
one fixed ordinarily mixing law with all the bad shapes.  Establishing that
fixed-`rho` finite-intersection property is already the unresolved
origin-sensitive step; it is not a consequence of R-188.

---

## 1. Stationary-law topology and ordinary mixing

Let `A` be a finite alphabet and let

```text
S_A={stationary probability laws on A^Z}.              (1.1)
```

With the weak topology, `S_A` is compact and metrizable.  For cylinder
events `C,D` and `n in Z`, put

```text
c_(C,D,n)(mu)
 =|mu(C intersect T^(-n)D)-mu(C)mu(D)|.                (1.2)
```

For fixed `C,D,n`, (1.2) is continuous in `mu`.  Ordinary strong mixing is

```text
for every fixed C,D and epsilon>0 there is N such that
c_(C,D,n)(mu)<epsilon for every |n|>=N.                (1.3)
```

It is enough to verify (1.3) on one countable cylinder algebra.  Indeed,
if measurable `A,B` are approximated by cylinders `C,D`, uniformly in
`n` one has

```text
|[mu(A intersect T^(-n)B)-mu(A)mu(B)]
 -[mu(C intersect T^(-n)D)-mu(C)mu(D)]|
 <=2mu(A triangle C)+2mu(B triangle D).                (1.4)
```

No supremum over moving events occurs in (1.3).  The past--future
alpha-mixing coefficient instead takes such a supremum.  Alpha mixing is
a stronger uniform property and will not be identified with ordinary
mixing below.

For fixed data define the closed tail set

```text
H(C,D,epsilon,N)
 ={mu in S_A:
     c_(C,D,n)(mu)<=epsilon for every |n|>=N}.          (1.5)
```

It is closed because it is a countable intersection of closed fixed-lag
conditions.  With strict inequalities it is a countable intersection of
open sets, not a finite-window open condition.

### Proposition 1.1 (eventual-uniform tail passage)

Suppose `mu_j->mu` weakly.  If for every cylinder pair `C,D` and every
`epsilon>0` there are `N,J` such that

```text
c_(C,D,n)(mu_j)<=epsilon/2
       for every j>=J and every |n|>=N,                (1.6)
```

then `mu` is ordinarily strongly mixing.

#### Proof

Fix `C,D,epsilon` and the corresponding `N,J`.  For each fixed signed
`n` with `|n|>=N`, weak convergence and continuity of (1.2) give

```text
c_(C,D,n)(mu)<=epsilon/2<epsilon.                      (1.7)
```

The same `N` works for every such `n`.  Thus (1.3) holds on cylinders, and
(1.4) extends it to all measurable events.  QED.

The quantifier order in (1.6) is

```text
for all (C,D,epsilon) exists N,J for all j>=J
                                  for all |n|>=N.      (1.8)
```

Individual primitivity gives instead

```text
for all j,C,D,epsilon exists N(j,C,D,epsilon),         (1.9)
```

which does not imply (1.8).

---

## 2. The exact priority scheme and the finite-envelope alternative

Enumerate the cylinder pairs as `(C_s,D_s)`, `s>=1`.  Fix centered bounded
cylinder functions `g_0,...,g_(r-1)`; in the homogeneous sign reduction
they are one fixed centered sign `G`.  Once the `l`-th normalized integer
shape

```text
q^l=(0,q^l_1,...,q^l_(r-1))                           (2.1)
```

is introduced, keep its entries fixed.  Require

```text
min_(a!=b)|q^l_a-q^l_b| ->infinity                    (2.2)
```

and write

```text
b_l(mu)=integral product_(a<r)g_a o T^(q^l_a) dmu.    (2.3)
```

After selecting one sign subsequence, a robust bad constraint is the
closed set

```text
B_l={mu:sigma b_l(mu)>=rho},       rho>0.              (2.4)
```

If exact persistence is available, replace (2.4) by the closed equality
`b_l=tau_l`, `|tau_l|>=rho`.  Proper-row product constraints are further
fixed-cylinder equalities and cause no topological change.

### 2.1 Entire-tail priority

At stage `j`, choose cutoffs for the first `j` named pair/accuracy
obligations and work inside

```text
K_j= intersection_(l<=j) B_l
     intersect intersection_(a<=j)
       H(C_(s_a),D_(s_a),epsilon_a,N_a).               (2.5)
```

Every later stage must remain in `K_j`.  If the accuracies repeat each
cylinder pair with values tending to zero, any point in
`intersection_j K_j` has all bad shapes and is mixing by (1.3).

The difficulty is not compactness.  The `K_j` are closed subsets of a
compact space, so nonemptiness of every nested `K_j` would give a common
point.  The missing theorem is precisely their finite-intersection
nonemptiness.

### 2.2 Pointwise-envelope priority

There is a valid ledger using only finitely many new lags at a stage.  For
each `s`, fix a positive function

```text
e_s:Z->(0,1],             e_s(n)->0 as |n|->infinity, (2.6)
```

putting `e_s(n)=1` at the finitely many overlapping lags if desired.
Enumerate all signed obligations `(s,n)` and define

```text
L_(s,n)={mu:c_(C_s,D_s,n)(mu)<=e_s(n)}.               (2.7)
```

At stage `j`, retain the first `j` bad constraints and the first `j`
sets in (2.7).  If every finite intersection is nonempty, compactness gives
one `mu_infinity` satisfying

```text
c_(C_s,D_s,n)(mu_infinity)<=e_s(n)
                  for every s and every signed n.     (2.8)
```

Equation (2.6) then proves ordinary strong mixing.  Equivalently, for a
convergent approximating sequence it suffices that for every fixed
`(s,n)` there is `J(s,n)` such that all later laws obey (2.7).

This pointwise schedule does **not** follow from a finite check performed
once and then forgotten.  Each earlier fixed-lag inequality must remain
valid at all later stages.  Nor does it follow from summable weak movement;
Section 6 gives an exact countersequence.  What it does show is that
eventual uniformity over the whole tail of the approximants is sufficient
but not logically necessary if a predetermined envelope is locked one lag
at a time.

---

## 3. What the R-188 extension theorem does and does not provide

For a finite `F subset Z`, R-188 considers all nonempty subsets of `F`
modulo integer translation.  Near fair product, its Gibbs moment map is

```text
M_F(theta)=nabla P_F(theta),
M_F(0)=0,                    DM_F(0)=I.                (3.1)
```

The inverse function theorem supplies a neighborhood `U_F` of fair
product, relative to translation-consistent `F`-laws, and extends every
law in `U_F` exactly to a primitive finite-state Markov law.

This gives a powerful one-stage assertion:

```text
for every fixed F there exists a neighborhood U_F such that
every eta in U_F has some primitive Markov extension. (3.2)
```

It gives none of the following:

```text
one rho_*>0 valid for a growing sequence F_j;
compatibility of the selected extensions for F_j and F_(j+1);
preservation of the old F_j-law by every later selection;
a cutoff N(C,D,epsilon) uniform over later selections. (3.3)
```

The local-radius issue is visible already in moment coordinates.  If
`p_1,...,p_j` are distinct Walsh characters and a proposed stage law has

```text
|m(p_l)|>=rho       for every l<=j,                   (3.4)
```

then its nonconstant moment vector has Euclidean norm at least

```text
rho sqrt(j).                                           (3.5)
```

Equivalently, if `h=d eta/d beta_F` is its density relative to fair
product, Walsh Parseval gives

```text
||h-1||_2^2=sum_(empty!=A subset F)m(A)^2>=j rho^2.   (3.6)
```

Equations (3.5)--(3.6) are not an impossibility theorem: the containing
window may grow much faster than `j`, and a stationary law can absorb an
unbounded zero-density information cost.  They do show why a local chart
at the origin cannot be iterated at fixed `rho` merely by citing
`DM_F(0)=I`.  R-188 explicitly allows the neighborhood to shrink with
`F`; it proves the R-187 realization only after shrinking the soft
parameter at each fixed depth.

Even when the target law lies in `U_F`, (3.2) is purely existential.  The
next section shows that the fiber of primitive Markov extensions of one
fixed finite law contains arbitrarily late spikes for one fixed cylinder
test.  Hence no cutoff in (3.3) can be inferred from the finite marginal.

---

## 4. The delayed-copy primitive Markov chain

Fix an integer `q>=1` and `rho in (-1,1)`.  On the register
`{-1,1}^q`, from state

```text
(x_0,x_1,...,x_(q-1))                                 (4.1)
```

shift left and append a sign `z` with probability

```text
P(z | x_0,...,x_(q-1))=(1+rho z x_0)/2.               (4.2)
```

Let `nu_(q,rho)` be the stationary coordinate process.

### Proposition 4.1 (exact local iid and a remote fixed-test spike)

For `|rho|<1`, the chain (4.2) is primitive, its stationary register is
uniform, and

```text
Law_(nu_(q,rho))(X_t,...,X_(t+q-1))=beta_q,
E_(nu_(q,rho)) X_tX_(t+q)=rho                         (4.3)
```

for every `t`.  In particular `nu_(q,rho)` is exponentially alpha mixing,
hence ordinarily strongly mixing, but for the fixed event

```text
C={X_0=1}
```

one has

```text
c_(C,C,q)(nu_(q,rho))=|rho|/4.                        (4.4)
```

The same equality holds at `-q`.

#### Proof

Every allowed append sign has positive probability.  The underlying
de Bruijn graph is irreducible and has self-loops, so its weighted
transition matrix is primitive.

To check stationarity, fix a proposed next register
`(x_1,...,x_(q-1),z)`.  Under the uniform register law, its total incoming
mass is

```text
sum_(x_0=+-1) 2^(-q)(1+rho z x_0)/2=2^(-q).           (4.5)
```

Thus the uniform law is invariant.  Every `q` consecutive coordinates are
therefore independent fair signs.  From (4.2),

```text
E(X_(t+q)|X_t,...,X_(t+q-1))=rho X_t,                 (4.6)
```

and multiplication by `X_t` proves the second identity in (4.3).  A
primitive finite-state chain is exponentially alpha mixing.  Finally
`1_C=(1+X_0)/2`, so fair centering turns (4.3) into (4.4).  Stationarity and
commutativity of multiplication give the negative-lag identity.  QED.

### Corollary 4.2 (one finite marginal never locks a tail)

Let `F subset Z` be finite, let `N` be arbitrary, and fix
`0<rho<1`.  Choose

```text
q>max(N,diam(F)).                                      (4.7)
```

Then fair Bernoulli `beta` and `nu_(q,rho)` are both primitive mixing
extensions of exactly the same fair-product `F`-law, but

```text
c_(C,C,q)(beta)=0,
c_(C,C,q)(nu_(q,rho))=rho/4.                          (4.8)
```

Consequently, for every `epsilon<rho/4`, membership in
`H(C,C,epsilon,N)` is not determined by any prescribed finite marginal.
This is an ordinary fixed-cylinder statement, not an alpha-mixing
statement with events depending on `q`.

---

## 5. Exact persistence of all earlier shapes does not lock an unrelated tail

The preceding binary fiber already disproves finite-chart tail inference
at fair product.  A product version separates the tail issue completely
from persistence of an arbitrary collection of earlier bad shapes.

### Theorem 5.1 (product-fiber tail sabotage)

Let `lambda` be any primitive finite-state stationary process on a finite
alphabet `A`; in particular it may be the R-188 extension chosen at a
priority stage.  On the fixed finite alphabet

```text
A_tilde=A x {-1,1}                                    (5.1)
```

put

```text
Lambda^0=lambda tensor beta,
Lambda^q=lambda tensor nu_(q,rho).                    (5.2)
```

Then:

1. `Lambda^0` and `Lambda^q` are primitive finite-state mixing systems.
2. Their entire first-coordinate process is exactly `lambda`.  Hence every
   previously fixed shape, every proper-row law, and every correlation of
   every first-coordinate observable is identical at all times.
3. If `diam(F)<q`, their full `F`-marginals on `A_tilde^F` are exactly
   equal.
4. For the one-site event `E={(a,z):z=1}`,

```text
c_(E,E,q)(Lambda^0)=0,
c_(E,E,q)(Lambda^q)=rho/4.                            (5.3)
```

5. As `q->infinity`, `Lambda^q->Lambda^0` weakly; indeed the laws agree
   exactly on every fixed window once `q` exceeds its diameter.

#### Proof

Products of primitive transition matrices are primitive.  The first
projection in (5.2) is literally the same process in both laws.  The
remaining assertions follow from (4.3)--(4.4).  QED.

In particular, fix `F,N` and `epsilon<rho/4`.  Inside the class of
primitive extensions having the same `F`-marginal **and the same complete
first-coordinate factor** as `Lambda^0`, every weak neighborhood of
`Lambda^0` contains some `Lambda^q` outside
`H(E,E,epsilon,N)`.  Thus even this much smaller exact-persistence fiber
has no local tail lock at its product point.

Thus exact persistence of old bad shapes and locking a fixed-test tail are
logically independent requirements.  No finite marginal enlargement can
force the latter: after that enlargement choose `q` beyond its diameter.
The theorem uses a four-symbol alphabet when `A` is binary.  Corollary 4.2
is the same-alphabet binary statement at the Bernoulli chart; Theorem 5.1
adds exact global preservation of an arbitrary old factor.

This is stronger for the proposed extension scheme than the two principal
warnings in R-144.  It assumes no positive Gibbs coupling and no stationary
`d_bar` comparison, and it produces a spike for one fixed cylinder event
rather than for moving past--future events.  Every individual model is
nevertheless primitive and mixing.

---

## 6. Summable weak perturbations do not replace the tail ledger

Let `d_w` be any metric compatible with weak convergence on `S_{+-1}`.
By Corollary 4.2,

```text
nu_(q,rho)->beta               as q->infinity.         (6.1)
```

Choose `q_j` increasing so rapidly that

```text
d_w(nu_(q_j,rho),beta)<=2^(-j-2).                     (6.2)
```

The triangle inequality gives

```text
sum_j d_w(nu_(q_(j+1),rho),nu_(q_j,rho))<infinity.    (6.3)
```

Every term of the sequence is a primitive mixing Markov law and its weak
limit is the strongly mixing Bernoulli law.  Nonetheless, for the one fixed
event `C={X_0=1}` and every `N,J`, some `j>=J` has `q_j>=N` and

```text
c_(C,C,q_j)(nu_(q_j,rho))=rho/4.                      (6.4)
```

Hence the eventual-uniform condition (1.6) fails for every tolerance below
`rho/4`.

More generally, suppose stage `j` inspects only the finite lag interval
`|n|<=M_j`.  Taking `q_j>M_j` places the new spike outside the inspection,
while taking `q_j` still larger makes its weak cost as small as desired.
The same construction tensored with a fixed `lambda` preserves all of
`lambda`'s bad shapes exactly.

This example has two precise implications.

* Summability in a weak metric proves existence of a weak limit but gives
  no norm controlling `sup_n c_(C,D,n)`.
* Failure of (1.6) does not itself prove that the limit is nonmixing; the
  limit here is Bernoulli.  The point is that weak summability cannot be
  used to **verify** mixing of an unknown compact limit.

A summable stationary-name or other uniform-in-lag estimate could preserve
old tail bounds, but R-144 shows that inserting a fresh fixed nonzero row
coefficient has a fixed positive `d_bar` cost.  R-188 supplies only weak
finite-marginal control, not such a uniform norm.

The pointwise-envelope schedule of Section 2.2 remains logically valid,
because it explicitly retains every old fixed-lag inequality.  Equation
(6.4) shows that this retention is additional data, not a consequence of
small weak stage jumps.

---

## 7. Baire audit: fixed-event tail sets are nowhere dense

Let

```text
S_0={mu in S_{+-1}: E_mu X_0=0}.                      (7.1)
```

This is a compact metrizable, hence Baire, space.  Fix `0<theta<1` and set

```text
R_(N,theta)
 ={mu in S_0: |E_mu X_0X_n|<=theta
                  for every |n|>=N}.                 (7.2)
```

Each `R_(N,theta)` is closed.

### Lemma 7.1 (balanced periodic approximation)

Every `mu in S_0` is a weak limit of periodic orbit laws generated by
balanced binary words.  The word periods may be required to exceed any
prescribed integer.

#### Proof

Fix finitely many block tests.  Approximate the ergodic decomposition of
`mu` on those tests by a finite rational convex combination.  Take long
typical words for the finitely many ergodic components and concatenate
rationally many copies.  Since the full shift has no connector constraint,
the fraction of blocks meeting concatenation boundaries tends to zero.
The resulting cyclic word has the required block statistics and sign
average tending to `E_mu X_0=0`.

Make its length even and flip the excess majority signs.  The fraction of
flips tends to zero; each flip changes only a bounded number of the fixed
block tests.  The final word has equally many plus and minus signs and the
same limiting block statistics.  Repetition makes its displayed period
arbitrarily large without changing the periodic orbit law.  QED.

### Theorem 7.2 (tail nowhere density inside centered laws)

For every `N` and `0<theta<1`, `R_(N,theta)` is nowhere dense in `S_0`.
Its complement meets every nonempty relative weak neighborhood in a law
which is a factor of a primitive finite-state Markov chain and is therefore
ordinarily strongly mixing.

#### Proof

Let `U` be a relative weak neighborhood of `mu in S_0`.  By Lemma 7.1,
choose a balanced word

```text
w=(w_0,...,w_(q-1)),       q>=N,                      (7.3)
```

whose periodic orbit law is sufficiently close to `mu` for the tests
defining `U`.

On the phase space `Z/qZ`, use the transition matrix

```text
P_delta(i,j)
 =(1-delta)1_(j=i+1 mod q)+delta/q,       0<delta<1.  (7.4)
```

It is strictly positive and has uniform stationary law.  Observe the sign
`X_t=w_(S_t)`.  The resulting law `omega_(w,delta)` is centered and is a
finite-state hidden-Markov factor of a primitive chain.  For every fixed
block length it tends to the periodic orbit law as `delta->0`, because the
probability of a reset inside the block is at most its length times
`delta`.  Hence a sufficiently small `delta` puts it in `U`.

Let `S` be cyclic phase shift and `J` projection onto constants.  Since
`S` and `J` commute and `S^q=I`, (7.4) acts on the mean-zero phase subspace
as `(1-delta)S`.  The word `w` is balanced, so

```text
E_(omega_(w,delta))X_0X_q=(1-delta)^q.                (7.5)
```

Choose `delta` still smaller so that `(1-delta)^q>theta`.  Then
`omega_(w,delta) notin R_(N,theta)`.  The complement of the closed set
`R_(N,theta)` is therefore dense, proving nowhere density.  QED.

### Corollary 7.3 (ordinary mixing is meagre in the ambient centered space)

Every ordinarily strongly mixing `mu in S_0` belongs to

```text
union_(N>=1) R_(N,theta).                              (7.6)
```

By Theorem 7.2 this is a meagre set.  In particular, a Baire argument in
the ambient centered stationary-law space points generically away from
ordinary strong mixing, even though primitive finite-state mixing laws are
dense.

This does not show that mixing is meagre relative to an as-yet-constructed
closed space satisfying all bad shapes.  It shows exactly why local density
of Markov laws in unconstrained finite-cylinder neighborhoods is not a
Baire proof.  One must first build a complete nested constraint space and
prove density or finite-intersection nonemptiness of the tail obligations
inside that space.  R-188 does neither.

---

## 8. Exact answer for the R-188/R-144 priority proposal

The proposed construction has three independent obligations:

```text
(P1) choose fixed increasingly separated shapes q^1,q^2,...;
(P2) after q^l is introduced, preserve its fixed nonzero coefficient
     and all required proper-row laws at every later stage;
(P3) lock ordinary mixing, either by (1.6) or by the envelope (2.8).     (8.1)
```

R-188 proves only that a sufficiently near-product **finite** package has
some primitive Markov realization.  It does not prove (P2) at one fixed
`rho` through all depths, because the neighborhoods `U_F` have no uniform
radius or nesting.  Even granting (P2), Corollary 4.2 and Theorem 5.1 prove
that no finite chart implies (P3).  Individual Markov mixing supplies
cutoffs in the wrong order (1.9), and Theorem 7.2 prevents promotion of the
whole-tail sets to dense open Baire requirements.

The finite-envelope repair does not evade the substantive problem.  If
one could prove that every finite collection of (P2) constraints and
fixed-lag envelope constraints has a stationary realization, nested
compactness would give one fixed ordinarily mixing law with all bad shapes.
That finite-intersection theorem is already strong enough to produce the
desired counterexample.  It cannot be inferred from the local inverse
function theorem because the fixed bad moment does not shrink with the
number of obligations.

Accordingly the strongest exact conclusion is:

> **Finite-chart tail nonlocking theorem.**  No argument whose only
> extension input is R-188's exact realization of one finite marginal can
> establish a mixing cutoff stable under all later finite extensions.  The
> failure holds for one fixed cylinder pair, inside primitive mixing Markov
> laws, with exact agreement on the prescribed chart.  After a fixed finite
> product enlargement it continues to hold while every previously imposed
> bad shape is preserved globally and exactly.  It persists under
> arbitrarily small, even summable, weak stage changes.

This strictly strengthens the relevant scheme obstruction in R-144: the
problem is not only an escaping all-events alpha modulus or the absence of
a summable `d_bar` coupling.  A fixed ordinary cylinder test can escape
while all finite local data and all old first-factor defects remain exact.

No one fixed strongly mixing bad limit is constructed here.  Nor is every
possible priority construction excluded.  Reopening this route requires
one of the following genuinely new inputs:

```text
1. a fixed-rho finite-intersection theorem for all bad-shape and
   pointwise-envelope constraints;
2. a selection theorem for R-188 extensions with a tail modulus stable
   under every later selected extension;
3. a norm controlling fixed-cylinder correlations uniformly over all lags,
   together with summable stage movement in that norm.                 (8.2)
```

The first would construct the desired process.  The second or third is not
present in R-188, and R-144's coefficient-cost bounds obstruct the naive
`d_bar` implementation of the third.

---

## 9. Quantifier, convergence, and scope audit

1. **Ordinary versus alpha mixing.**  Every target tail statement concerns
   one fixed cylinder pair at a time.  Alpha mixing is mentioned only as a
   property of each finite-state model and as the stronger R-144 diagnostic.
2. **All signed times.**  The ledgers quantify over `|n|>=N`; the envelope
   enumerates every `n in Z`.  The delayed self-correlation occurs at both
   `q` and `-q`.
3. **Exact earlier shapes.**  In the priority space, equality constraints
   are closed and must be retained by every later stage.  Theorem 5.1
   preserves the full first-coordinate law, which is stronger than
   preserving finitely many earlier shapes.
4. **Weak convergence.**  Fixed-lag correlations are continuous.  Neither
   an `n` depending on the stage nor a moving cylinder is passed through a
   weak limit.  Equation (6.4) is deliberately a moving-lag obstruction to
   uniformity, not a claimed coefficient of the Bernoulli limit.
5. **Strong mixing of each model.**  The register chain (4.2) is primitive;
   the reset chain (7.4) is strictly positive.  Their output processes are
   factors and hence ordinarily strongly mixing.  No weak-mixing surrogate
   is used.
6. **Strong mixing of a candidate limit.**  Propositions 1.1 and (2.8)
   prove ordinary strong mixing on cylinders and then use (1.4) for all
   measurable sets.  Mere weak convergence of mixing laws is never used.
7. **Finite diagonal schedule.**  It is valid only with explicit permanent
   retention of every fixed-lag envelope constraint.  Summable weak
   perturbations alone do not provide that retention.
8. **Baire scope.**  Meagreness is proved in the ambient centered binary
   stationary-law space.  No relative meagreness claim is made for a
   hypothetical closed all-bad-shapes subspace.
9. **Alphabet scope.**  Corollary 4.2 is binary.  The exact global
   old-factor persistence theorem uses the fixed product alphabet
   `A x {-1,1}`; it is not silently recoded as a binary generator.
10. **Compatibility with R-144's fixed-test theorem.**  The delayed chain
    is the binomial filter `1+u^q`: the fixed pair itself is a weight-one
    syndrome certificate.  It is not a faithful escaping `r>=3` simplex,
    for which R-144 proves bounded-radius fixed-test decorrelation.  Here it
    is an auxiliary obstruction to finite-chart tail inference, not a new
    realization of the desired bad `r`-rows.
11. **No imported routes.**  No face-tower or random-walk construction is
    used.  The only countermodels are finite-state delayed-copy and reset
    chains.
