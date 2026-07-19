# R-294 -- Typed Latin endpoints, Pinsker localization, and the orbit-phase boundary

## 0. Scope and verdict

Fix `r=s+1>=3`.  Let `T` be an invertible probability automorphism and let

```text
lambda_m=(x |-> (T^(p_0(m))x,...,T^(p_s(m))x))_*mu
```

converge to an invariant joining `lambda`, where all pairwise differences
`|p_i(m)-p_j(m)|` tend to infinity.  At a least failed order every proper
marginal of `lambda` is product.

This note proves a complete exclusion theorem for a fixed **typed finite
Latin endpoint**.  The role maps are allowed to be different, their process
laws need not have been identified, the Latin operation need not be medial
or associative, and no same-point alignment of their factor algebras is
assumed.

The proof has two independent exact parts.

1. A deterministic all-but-one decoder in an actual off-diagonal limit
   localizes every finite decoded partition to the Pinsker algebra.  For a
   finite Latin check this follows from the pointwise bound

   ```text
   conditional-product success <= largest conditional atom.
   ```

   A more general finite-decoder approximation proves the same localization
   for every finite partition of a standard deterministic role factor.

2. In a stationary typed coordinatewise Latin joining with every proper
   **complete-process** marginal product, every finite block law is uniform
   on its support, even when the role laws are different.  The common
   right-extension degrees are decreasing positive integers.  Hence every
   role entropy is `log d`; at zero entropy all process supports are finite,
   which is incompatible with nontrivial mixing.

Consequently a nontrivial finite or countable typed Latin endpoint cannot
arise from a separated off-diagonal sequence of a mixing transformation at
a least failed order.

This does not close the soft or infinite-memory endpoint.  A measurable
decoder of one whole factor state by the other whole factor states can be
approximated by finite rectangles, and that is enough for Pinsker
localization.  It does **not** make finite quantizations into exact Latin
operations.  The integer extension-degree argument is discontinuous at
zero error.  The exact remaining endpoint is an atomless, zero-entropy,
infinite-memory quasigroup circuit with no nontrivial finite Latin quotient.

## 1. Relative Pinsker localization of a finite Latin check

Let `P=Pi(T)` be the completed Pinsker algebra.  We use the relative
Rokhlin--Sinai theorem: the extension over the Pinsker algebra is relatively
K.  Equivalently, there is an algebra `D` containing `P` such that, with

```text
D_n=T^(-n)D,
```

the algebras `D_n` decrease, `intersection_(n>=0)D_n=P`, and
`join_(n in Z)D_n=B`.  This is the relative version of the equivalence
between completely positive entropy and the K property.  Indeed the
relative Pinsker algebra over `P` is `P`: an intermediate factor of zero
relative entropy over the zero-entropy factor `P` has zero absolute entropy
and hence is contained in `P`; relative Rokhlin--Sinai then supplies `D`.

For completeness, the exact consequence needed here is proved next rather
than replaced by an appeal to ordinary or Cesaro mixing.

### Proposition 1.0 (ordinary relative multiple mixing)

For bounded fixed functions `f_0,...,f_s` and every pairwise-separated
integer row,

```text
|| E(product_i U^(p_i(m))f_i | P)
     -product_i U^(p_i(m))E(f_i|P) ||_2 ->0.          (1.1)
```

This convergence is an ordinary `L^2` limit, not a Cesaro limit.

#### Proof

After passing to one of finitely many temporal order types, applying the
same permutation to the functions, and subtracting the earliest time, write

```text
0=n_0(m)<n_1(m)<...<n_s(m),
min_i(n_(i+1)(m)-n_i(m))->infinity.                  (1.1a)
```

Conditional expectation is equivariant under a common shift because `P`
is invariant, so this normalization preserves the `L^2` norm in (1.1).
It also covers rows which originally contain negative times.

First suppose every `f_i` is measurable with respect to one fixed enlarged
K-algebra `D_(-M)`.  Then

```text
G_m=product_(i=1)^s U^(n_i(m))f_i
```

is `D_(n_1(m)-M)`-measurable: the later factors are measurable in smaller
members of the decreasing filtration.  Since `P subset D_(n_1-M)`, the
tower property gives

```text
E(f_0 G_m|P)
 =E(G_m E(f_0|D_(n_1-M))|P).                         (1.1b)
```

The reverse martingale theorem and
`intersection_N D_N=P` give

```text
E(f_0|D_(n_1-M))->E(f_0|P)                in L^2.    (1.1c)
```

Thus the `L^2` norm of

```text
E(f_0G_m|P)-E(f_0|P)E(G_m|P)
```

is at most

```text
||G_m||_infinity
 ||E(f_0|D_(n_1-M))-E(f_0|P)||_2 ->0.               (1.1d)
```

Apply the same argument inductively to the later tuple
`n_1(m),...,n_s(m)`; its pairwise gaps still diverge.  This proves (1.1)
for the fixed `D_(-M)` class.

For arbitrary bounded `f_i`, replace it by
`E(f_i|D_(-M))`.  As `M->infinity` these converge in `L^2` to `f_i`
because `join_M D_(-M)=B`, and their sup norms do not increase.  A
telescoping product estimate followed by the `L^2` contraction of
conditional expectation makes this approximation uniform in all the
times.  First choose `M`, then let `m->infinity`, and finally let the
approximation error tend to zero.  This proves (1.1).  QED.

The relative Rokhlin--Sinai input and this martingale proof are valid for
arbitrary invertible standard probability automorphisms; no finite entropy,
rate, rank, or smoothness hypothesis is being added.

For each role let `A_i` be a finite set and let

```text
pi_i:X->A_i
```

be measurable.  Let `R subset product_i A_i` be a typed Latin relation:
for every `i` and every choice of all coordinates other than `i`, there is
at most one `a_i` for which `a in R`.  Existence for every tuple is not
needed in the localization lemma.

Assume

```text
lambda{(x_0,...,x_s):(pi_0(x_0),...,pi_s(x_s)) in R}=1. (1.2)
```

Because `R` is a finite union of rectangles, joining convergence gives

```text
P_mu{(pi_i(T^(p_i(m))x))_i in R}->1.                  (1.3)
```

Put

```text
kappa_i(a)=E(1_{pi_i=a}|P).
```

For `x in X` define the conditional-product success probability

```text
Q_m(x)=sum_(a in R) product_i
             kappa_i(a_i)(T^(p_i(m))x).               (1.4)
```

Applying (1.1) to the finitely many rectangles in `R`, and then integrating,
gives

```text
integral Q_m dmu ->1.                                 (1.5)
```

For every fixed role `k`, condition on all proposed symbols except `a_k`.
There is at most one successful value of `a_k`.  Hence pointwise

```text
Q_m(x)<=max_(a in A_k) kappa_k(a)(T^(p_k(m))x).        (1.6)
```

The integral of the right side is independent of `m`.  Equations
(1.5)--(1.6) imply

```text
integral max_a kappa_k(a)dmu=1.                       (1.7)
```

A probability vector has largest coordinate one only when it is a point
mass.  Thus `pi_k` is `P`-measurable.  Since `k` was arbitrary, we have:

### Theorem 1.1 (finite Latin checks are Pinsker)

Under (1.1)--(1.3), every role map `pi_i` is measurable with respect to the
Pinsker algebra.

The proof uses the actual graph approximants only through (1.3).  An
abstract invariant Latin joining need not satisfy this conclusion.

## 2. Localization of a standard deterministic role circuit

The finite-alphabet argument has a useful extension which must be
distinguished from finite Latin standardization.

For each `i`, let `C_i subset B` be a countably generated `T`-invariant
factor algebra, represented by an equivariant factor map

```text
q_i:(X,mu,T)->(Y_i,nu_i,S_i).
```

Assume that under `lambda` every role factor state is determined by all the
others: for each `i` there is a measurable map

```text
F_i:product_(j!=i)Y_j ->Y_i
```

such that

```text
q_i(x_i)=F_i((q_j(x_j))_(j!=i))            lambda-a.s. (2.1)
```

No algebraic law is assumed in this section.

Fix a finite partition `alpha` in `C_i` and `epsilon>0`.  By (2.1), the
`alpha`-name of role `i` is a finite-valued measurable function of the
other factor states.  Approximation in probability on the standard product
space `product_(j!=i)(Y_j,nu_j)` supplies finite partitions `beta_j` of
`Y_j` and a finite decoder `D` such that

```text
lambda{alpha(x_i)=D((beta_j(x_j))_(j!=i))}>1-epsilon. (2.2)
```

Here the use of the product space is licensed by the proper marginal
`lambda_(-i)=mu^s`.  Pulling the fixed finite partitions back to `X`,
joining convergence transfers (2.2) to the physical row with limiting
success at least `1-epsilon`.

Apply (1.1) to the finite rectangle expansion of that decoder event.  In
the conditionally independent product over `P`, no decoder using the other
roles can predict `alpha` with probability greater than the largest
conditional atom of `alpha`.  Therefore

```text
1-epsilon <= integral max_C E(1_C|P)dmu.              (2.3)
```

Let `epsilon` decrease to zero.  The conditional law of `alpha` is a point
mass almost surely, so `alpha subset P`.  A countable generating family and
completion give:

### Theorem 2.1 (deterministic circuit localization)

If every role factor in a proper-product off-diagonal cluster is measurable
from the other role factors as in (2.1), then

```text
C_i subset Pi(T)                         for every i. (2.4)
```

Only one direction of (2.1) is needed to prove (2.4) for that one role.
Full Latin divisions give all directions.

### Important qualification

Theorem 2.1 says that each **finite partition** of the decoded factor is
Pinsker-measurable.  The approximating decoder in (2.2) may use finer and
finer partitions, longer and longer orbit windows, or unbounded memory as
`epsilon` decreases.  It does not produce a finite quotient on which the
maps `F_i` are exact Latin operations.

## 3. A typed stationary quasigroup entropy theorem

Let `A_0,...,A_s` be finite alphabets and let

```text
R subset product_(i=0)^s A_i                           (3.1)
```

be a full typed Latin relation: deleting any one coordinate maps `R`
bijectively onto the product of the other alphabets.  Let `nu_i` be
stationary laws on `A_i^Z`.  Suppose `eta` is a stationary joining of the
role processes `Y_i` such that

```text
eta_I=product_(i in I)nu_i          for every proper I, (3.2)
(Y_0(n),...,Y_s(n)) in R            for every n in Z,
                                      eta-a.s.          (3.3)
```

The countable family in (3.3) is imposed on one conull set.  The role laws
may differ.

For `L>=1`, let

```text
S_i(L)=support of Law_nu_i(Y_i[0,L)),
p_i^L(w)=nu_i{Y_i[0,L)=w}.                             (3.4)
```

### Lemma 3.1 (block supports form a typed Latin relation)

For every `L`, every choice of blocks `w_j in S_j(L)`, `j!=i`, has one and
only one coordinatewise `R`-completion `w_i`, and that completion belongs
to `S_i(L)`.

#### Proof

By (3.2), the selected proper family of blocks has probability
`product_(j!=i)p_j^L(w_j)>0`.  On this event (3.3) gives the unique
coordinatewise completion.  Its joint probability is positive, hence the
completed block belongs to `S_i(L)`.  Uniqueness is pointwise Latin
uniqueness.  QED.

For a valid completed tuple `w=(w_0,...,w_s)`, projection of `eta` after
deleting role `i` and (3.2) give

```text
eta{Y_j[0,L)=w_j for all j}
 =product_(j!=i)p_j^L(w_j).                            (3.5)
```

Comparing (3.5) for omissions `i` and `k` yields

```text
p_i^L(w_i)=p_k^L(w_k)                                  (3.6)
```

on every valid tuple.

### Lemma 3.2 (typed block uniformity)

For every `L`, each `p_i^L` is uniform on `S_i(L)`, and

```text
|S_0(L)|=...=|S_s(L)|=:N_L.                            (3.7)
```

#### Proof

Fix `i` and `a,b in S_i(L)`.  Choose distinct roles `k,l` different from
each other and from `i`; this is possible because `r>=3`.  Specify `a` in
role `i` and arbitrary supported blocks in all roles except `k`; Lemma 3.1
completes the tuple with some `u in S_k(L)`.  Equation (3.6) gives
`p_i^L(a)=p_k^L(u)`.

Now specify `b` in role `i`, the same `u` in role `k`, arbitrary supported
blocks in every role except `l`, and complete role `l`.  A second use of
(3.6) gives `p_i^L(b)=p_k^L(u)`.  Thus `p_i^L(a)=p_i^L(b)`.

Every block law is therefore uniform.  Equation (3.6) on one valid tuple
shows that their atom masses, and hence their support cardinalities, agree
across roles.  QED.

The argument also covers countable one-site alphabets: Lemma 3.2 at `L=1`
makes the positive support atoms equiprobable, so the support is necessarily
finite.  One may then discard null symbols and use the finite theorem.

### Lemma 3.3 (decreasing integer extension degrees)

The numbers

```text
d_L=N_(L+1)/N_L                                       (3.8)
```

are positive integers and satisfy `d_(L+1)<=d_L`.

#### Proof

Prefix restriction maps `S_i(L+1)` onto `S_i(L)`.  Since both block laws
are uniform, every prefix word has exactly `N_(L+1)/N_L` right extensions.
This proves integrality and constancy of the fiber size.

If `w in S_i(L+1)`, every right extension of `w` is also a right extension
of its length-`L` suffix.  The former set has size `d_(L+1)` and the latter
has size `d_L`, proving the inequality.  QED.

The decreasing positive integers stabilize at one `d>=1`.  Since
`H_nu_i(Y_i[0,L))=log N_L`, we obtain:

### Theorem 3.4 (typed Latin dichotomy)

Under (3.1)--(3.3), all roles have the same entropy

```text
h(nu_i)=log d.                                         (3.9)
```

If `d>=2`, this entropy is at least `log 2`.  If `d=1`, every sufficiently
long allowed word has a unique left and right extension, and each `nu_i` is
supported on finitely many bi-infinite sequences.

The left-extension assertion follows either by applying the same argument
to reversed blocks or by using stationarity: suffix restriction has the
same uniform fiber cardinality as prefix restriction.

If `nu_i` is mixing and `d=1`, it is supported on a single fixed sequence.
Indeed the shift permutes a finite support, and a mixing invertible system
on a finite probability space is trivial.

This theorem extends the same-law quasigroup theorem of R-058 to a fully
typed family.  No identification of factor maps, no associativity, no
medial law, and no group representation occurs in the proof.

## 4. Exclusion of the finite typed endpoint

Return to the off-diagonal cluster.  Suppose `pi_i:X->A_i` and a nontrivial
full typed Latin relation `R` satisfy (1.2).  Define the complete orbit maps

```text
Pi_i(x)=(pi_i(T^n x))_(n in Z),
nu_i=(Pi_i)_*mu.                                      (4.1)
```

Diagonal invariance of `lambda` makes the Latin relation hold at every
`n in Z` simultaneously.  Every proper state marginal of `lambda` is
product, so every proper family of the complete role processes has law
`product nu_i`.  Thus Theorem 3.4 applies.

By Theorem 1.1, `pi_i` is Pinsker-measurable.  Hence the entire orbit factor
`sigma(T^n pi_i:n in Z)` lies in `Pi(T)` and `h(nu_i)=0`.  On the other
hand `nu_i` is a factor of the mixing system `T`, so it is mixing.  The
zero-entropy branch of Theorem 3.4 makes it finite and therefore trivial.

We have proved:

### Theorem 4.1 (actual-origin typed Latin exclusion)

Let `T` be mixing and let a separated `r`-fold off-diagonal sequence,
`r>=3`, converge to a joining whose every proper marginal is product.  No
nontrivial fixed finite or countable role maps can satisfy a full typed
coordinatewise Latin relation almost surely in that joining.

All time tuples may contain negative integers.  Only pairwise separation,
not ordering or an arithmetic shape, was used.  The result holds for every
finite `r>=3` separately and is not an induction assertion.

### Corollary 4.2 (finite Latin quotients of an atomless endpoint)

If a measurable typed quasigroup endpoint has a nontrivial finite
equivariant quotient on which all divisions descend, that quotient is
excluded by Theorem 4.1.  Therefore any surviving deterministic endpoint
must have no nontrivial finite Latin quotient.  Compact abelian phase
quotients are separately excluded by R-105.

## 5. Why finite quantization does not finish the atomless endpoint

Suppose (2.1) holds for atomless standard factor states.  Theorem 2.1 puts
all `C_i` in the Pinsker algebra.  Choose a nontrivial finite partition
`alpha_i` of one role.  Its value is measurable from the other complete
factor states and can be predicted to error `epsilon` by finite partitions
of those states.  In a symbolic model those finite partitions can in turn
be approximated by orbit windows of some radius `L(epsilon)`.

Nothing proves that the resulting finite role labels obey an exact Latin
relation.  The output label may have many compatible input-label tuples,
and the division maps may require information outside every fixed window.
The exact block-support proof breaks at its first line: a proper tuple of
positive-probability quantized blocks need not have one unique supported
completion.

The quantitative obstruction is sharp.  If a deterministic relation fails
on a set of mass `epsilon`, the extension-count comparison after
conditioning on a cylinder `C` has only the form

```text
P(B)P(C)<=P(A)P(C)+epsilon,
P(B)<=P(A)+epsilon/P(C).                               (5.1)
```

Long zero-entropy cylinders can have arbitrarily small probability.  There
is no scale-free quasi-uniformity.  Likewise a per-site error `epsilon`
becomes at most `L epsilon` on an `L`-block.  Choosing the error after the
block length changes the decoder radius and is an unlicensed exchange of
limits.  This is the same exact boundary recorded in R-115's finite-width
PIJ audit.

R-279 and R-280 give a direct infinite-memory warning: in a mixing
zero-entropy system a fixed finite generator can recover a fixed process
from arbitrarily remote noisy or finite-window data with errors tending to
zero, while every accurate decoder's radius and active support escape.
Those constructions are not typed Latin off-diagonal limits, but they
falsify any rate-free inference from increasingly accurate finite
quantizations to one exact finite Latin quotient.

Thus a stable approximate-extension theorem strong enough to close the
atomless endpoint would need a new estimate specific to the fixed
off-diagonal origin.  Ordinary zero entropy and measurable divisions do not
supply it.

## 6. The same-point factor-circuit warning

There are two different probability laws in the current frontier.

* The proper-product law is the cluster law `lambda` on different role
  states `(x_0,...,x_s)`.
* Factor inclusions such as

  ```text
  B_i subset join_(j!=i)B_j                           (6.1)
  ```

  may be proved for the same-point coding
  `Gamma(x)=(q_0(x),...,q_s(x))` under `mu`.

Inclusion (6.1) under `Gamma_*mu` does not imply that `q_i(x_i)` is
measurable from `(q_j(x_j))_(j!=i)` under `lambda`.  Proper-product
marginals of `lambda` give no independence statement for the same-point
law `Gamma_*mu`, and same-point deterministic circuits do not transfer
through weak joining convergence.  This is the precise additional bridge
needed by the R-243/R-292 sufficient-factor route before Theorem 2.1 or
Theorem 4.1 can be invoked.

## 7. Orbit-phase alignment and its measurable obstructions

One might try to identify the typed role factors by choosing an origin on
each `T`-orbit and transporting one role map to the others.  The following
elementary facts audit that proposal.

### Lemma 7.1 (no integer orbit phase)

There is no measurable `tau:X->Z` on a probability-preserving aperiodic
system satisfying

```text
tau(Tx)=tau(x)+1                                      (7.1)
```

almost surely.  Indeed the law of `tau` would be a translation-invariant
probability on `Z`.

Equivalently, a free ergodic countable orbit relation has no measurable
probability-space transversal selecting one distinguished point on almost
every orbit.  This is the relevant nonsmoothness obstruction; a Borel orbit
equivalence supplies integer cocycles, not a canonical origin.

### Lemma 7.2 (finite or compact phases contradict mixing)

If `tau:X->Z/qZ`, `q>1`, obeys `tau(Tx)=tau(x)+1`, then
`exp(2 pi i tau/q)` is a nonconstant eigenfunction.  More generally, if a
measurable compact phase factors `T` onto a nontrivial group rotation, that
rotation has nondecaying character correlations.  A mixing transformation
has no such factor.

Therefore an alignment proof is complete once it genuinely produces a
finite or compact orbit phase.  The issue is producing that phase from the
typed relation, not excluding it afterwards.

For an atomless quasigroup operation, fixing auxiliary inputs produces a
measure-preserving section between two role spaces.  Under time evolution
that section is conjugated to the section whose auxiliary parameters have
also moved.  Selecting one section on every orbit of this parameter process
would require exactly the forbidden origin selector in Lemma 7.1 unless the
section orbit is already finite or compact in a way yielding Lemma 7.2.
Fubini does not permit a single atomless auxiliary point to be inserted
repeatedly into almost-everywhere quasigroup identities.

State-dependent full-group maps do not repair this.  A measurable orbit map
`Vx=T^(c(x))x` may have an unbounded cocycle which inspects the same data
being aligned.  Dye orbit equivalence gives no boundedness, integrability,
or independence of `c`; imposing a monotone enumeration collapses it to
`T` or `T^(-1)`.  Thus a full-group alignment is useful only after a new
tightness or compactness theorem for its cocycle has been proved.

Finally, superlacunary rows rule out a hidden fixed-shift normalization.
For arbitrary fixed integers `a_i`, the differences
`p_i(m)+a_i-p_j(m)-a_j` still escape.  Finite cyclic roots can normalize
residue classes of the times, but an observable role label on such a root
would be a nontrivial finite factor.  Coordinate roots retain mixing exactly
because they do not supply that measurable type label.

## 8. Exact typed stress and what it refutes

The independent-track Bernoulli construction of R-105 remains the sharp
alignment stress.  Let `Q` be any finite quasigroup, let

```text
X=(Q^r)^Z
```

with product Haar law and the shift, and let `pi_i` read track `i`.  On
`X^r`, impose the coordinatewise typed Latin relation

```text
pi_s(x_s)=F(pi_0(x_0),...,pi_(s-1)(x_(s-1))).          (8.1)
```

Fill all unused tracks independently.  Every proper complete-state marginal
is product.  The joining is invariant, and the row--column sum-grid admits
an exact completion with an iid upper-left corner, even when `F` is
nonmedial.  The same-point role maps are genuinely independent tracks and
cannot be aligned by fixed shifts or autotopies.

This joining is not an off-diagonal cluster of the Bernoulli shift, which is
mixing of all orders.  It refutes alignment from invariance, proper-product
marginals, all divisions, and one iterated typed grid alone.  Theorem 4.1
explains why actual off-diagonal origin adds decisive information in the
finite sector: it forces Pinsker localization, whereas the Bernoulli track
factors have positive entropy.

No abstract zero-entropy or static joining model is called a graph-origin
counterexample here.

## 9. Quantifier and circularity audit

1. Joining convergence is used only for fixed finite rectangle events.
   No moving decoder is passed through a weak limit.
2. Relative Pinsker mixing is applied after every finite partition and
   decoder has been fixed.  The error is then sent to zero in a separate
   outer limit.
3. Pairwise separation, not positivity or ordering of the times, is the
   hypothesis of (1.1).  Negative times cause no change.
4. Proper **state** marginals imply proper complete-process marginals after
   applying the equivariant orbit maps.  Pairwise independence is never
   promoted to joint independence; the full proper-family hypothesis is
   used exactly as stated.
5. The typed entropy theorem does not assume equal role laws.  Equality of
   their finite-block laws is not claimed; only uniformity and equality of
   support cardinalities are proved.
6. The existence of three distinct roles in Lemma 3.2 is why `r>=3` is
   essential.  At `r=2` arbitrary nonuniform invertible couplings exist.
7. The finite Latin theorem is an endpoint theorem, not a soft-to-hard
   argument.  It is not applied to the approximate or infinite-memory
   decoders of R-272/R-243.
8. Same-point factor inclusions are not treated as cluster-law divisions.
9. Compact or finite orbit phase is excluded only conditionally on having
   first constructed the phase.  No orbit selector is silently assumed.

## 10. Registry summary

The strongest new lemma is Theorem 4.1:

```text
actual separated off-diagonal origin
+ proper-product cluster
+ fixed typed finite/countable Latin endpoint
=> every role is Pinsker
=> typed block laws are uniform with integer extension degree
=> positive entropy or finite/nonmixing
=> the endpoint is trivial.                            (10.1)
```

Theorem 2.1 separately proves that an arbitrary standard deterministic
all-role circuit lies in the Pinsker factor.  It does not standardize that
circuit at a finite level.  To use (10.1) on the current R-272/R-243/R-292
frontier, one must still prove either:

```text
(a) a nontrivial fixed finite Latin quotient under the cluster law; or
(b) a compact phase quotient; or
(c) a quantitative infinite-memory theorem whose constants survive the
    block-length/decoder-accuracy order of limits.      (10.2)
```

The exact same-point/cluster-law distinction in Section 6 and the
zero-error discontinuity in Section 5 are the two bridge conditions.  The
finite typed endpoint itself is now closed.
