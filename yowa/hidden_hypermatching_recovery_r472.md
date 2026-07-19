# R-472: hidden hypermatchings in conditional-replica clusters

## 0. Result and scope

Let `r=s+1>=3`, and let

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),       y=(y_1,...,y_s),
```

be an off-diagonal cluster of one twofold-mixing automorphism `T`.  Assume
that every proper marginal of `lambda` is product.  For fixed integers
`M,K`, consider `M` independent anchors and `K` conditionally independent
remote rows above each anchor:

```text
Gamma_(M,K)
 =product_(b=1)^M [mu(dx_b) product_(k=1)^K kappa_(x_b)(dy^(b,k))].   (0.1)
```

This note proves the following exact facts.

1. `Gamma_(M,K)` has a literal one-`T` origin.  For every fixed `(M,K)` it
   is a fully separated graph-cluster limit of the original automorphism.
   First the `K` rows over one anchor are formed by a hierarchical
   conditional-star limit; then `M` entire finite stars are translated far
   apart.  No product or extension transformation is substituted for `T`.
2. Hide the source-row address by independent persistent permutations of
   the `s` roles.  The resulting unlabelled planted object is an
   `s`-partite perfect hypermatching, with

   ```text
   |H_(M,s)|=(M!)^(s-1).                                           (0.2)
   ```

   In the hard/noisy parity cluster, its likelihood, relative entropy, and
   remote-only recovery thresholds are explicit.  If the same hidden
   matching persists through all `K` replicas, then `K` of order `log M`
   is sufficient for exact recovery with probability tending to one.
   Conversely, Fano's inequality rules out recovery when the information
   per planted edge is `o(log M)`.
3. This positive decoder recovers only the unlabelled hypermatching.  The
   assignment of its `M` edges to the `M` labelled anchors remains an exact
   uniform `M!` ambiguity from remote data alone.  Breaking that ambiguity
   requires target data or some additional source label.  It cannot be
   silently included in a remote-only recovery kernel.
4. Even after the hidden hypermatching has been supplied or decoded, a
   positive unital, hence any state-preserving Markov, operator cannot turn
   the matched parity word into the complete independently rematched chaos
   with a coefficient larger than

   ```text
   beta_M=M^((1-s)/2).                                             (0.3)
   ```

   The proof is the exact `L^infinity` contraction inequality, not a linear
   projection computation.  It applies on the enlarged state containing
   all `K` replicas and the true hidden matching.  Thus logarithmic
   fingerprint recovery does not provide the missing positive Markov
   bridge in R-466.

The random hidden permutation is a finite post-processing experiment.
For each deterministic permutation, the coordinates are a relabelling of
a genuine one-`T` graph cluster.  The uniform mixture over permutations is
not asserted to be itself a single off-diagonal graph limit.  Also, every
statement with `K=K(M)` means: first construct the ordinary graph limit for
the fixed finite pair `(M,K(M))`, and only afterwards compare this family as
`M` tends to infinity.

## 1. Proper-product kernel and the physical replicated cluster

Normalize a row which realizes `lambda` as

```text
p(m)=(0,p_1(m),...,p_s(m)),
min_(i!=j)|p_i(m)-p_j(m)| -> infinity.                         (1.1)
```

Disintegration over the zero coordinate gives

```text
lambda(dx,dy)=mu(dx)kappa_x(dy).                                (1.2)
```

Proper-productness and uniqueness of disintegration imply, for every
proper `I subsetneq [s]`,

```text
(pr_I)_*kappa_x=mu^I                 for mu-a.e. x,              (1.3)
integral kappa_x dmu(x)=mu^s.                                   (1.4)
```

### Proposition 1.1 (literal one-`T` origin of `Gamma_(M,K)`)

For every fixed `M,K`, there are integers

```text
a_b(N),             1<=b<=M,
m_(b,k,N),          1<=b<=M, 1<=k<=K,                            (1.5)
```

such that the graph law of `T` at the times

```text
a_b(N),
a_b(N)+p_i(m_(b,k,N)),       1<=i<=s,                            (1.6)
```

converges to `Gamma_(M,K)`, and the minimum distance between any two
distinct times in (1.6) tends to infinity.

#### Proof

First fix one anchor.  For a bounded function `h` on `X^s`, put

```text
Q_mh(x)=h(T^(p_1(m))x,...,T^(p_s(m))x),
Qh(x)=integral h(y)kappa_x(dy).                                  (1.7)
```

Graph convergence is exactly `Q_mh -> Qh` weakly in `L2(mu)`.  For fixed
bounded `u,h_1,...,h_K`, send `m_K` to infinity, then `m_(K-1)`, and so on
in

```text
integral u(x) product_(k=1)^K Q_(m_k)h_k(x)dmu(x).                (1.8)
```

At each step the other factors are fixed and bounded.  Weak convergence
therefore changes (1.8) into

```text
integral u(x) product_(k=1)^K Qh_k(x)dmu(x),                     (1.9)
```

which is the integral under

```text
mu(dx) product_(k=1)^K kappa_x(dy^k).                            (1.10)
```

A diagonal argument on a countable determining rectangle algebra chooses
the `K` row indices successively and requires every new internal or
cross-row gap to exceed `N`.  This constructs one finite star.

Now freeze, at stage `N`, all internal offsets of that star.  A bounded
rectangle test on the `b`th translated star is one fixed bounded function
`F_(b,N)`.  Suppose `a_1(N),...,a_(b-1)(N)` have been chosen.  The product
of the earlier translated tests is one fixed bounded function `G`.  By
twofold mixing,

```text
integral G(x)F_(b,N)(T^a x)dmu(x)
 -> integral Gdmu integral F_(b,N)dmu       as |a|->infinity.    (1.11)
```

Choose `a_b(N)` far enough to meet the first `N` rectangle tests and
outside the finitely many intervals which would put a new star time within
distance `N` of an old star time.  Induction over `b`, followed by the same
countable diagonalization, makes the stars independent and gives (0.1).
Internal convergence gives (1.10) in every block, while (1.11) gives the
product over blocks.  Negative offsets in (1.1) cause no problem, since at
every finite stage only finitely many bounded forbidden intervals must be
avoided.  This proves convergence and full pairwise separation.  QED.

The order of choices in Proposition 1.1 is important.  It does not invoke
mixing with a moving observable: the internal rows are frozen before each
application of (1.11).

## 2. Persistent role hiding and the quotient matching

Under `Gamma_(M,K)`, write

```text
(X_b,Y^(b,1),...,Y^(b,K)),       1<=b<=M.                         (2.1)
```

Choose independent uniform permutations

```text
Pi=(pi_1,...,pi_s) in (S_M)^s,                                  (2.2)
```

independently of (2.1).  The same permutations are used for every replica
`k`.  Display the cells as

```text
Z_(i,pi_i(b),k)=Y_i^(b,k).                                      (2.3)
```

The set

```text
H(Pi)={(pi_1(b),...,pi_s(b)):1<=b<=M} subset [M]^s              (2.4)
```

is an `s`-partite perfect hypermatching.  Every role label occurs in
exactly one edge.

Two tuples `Pi,Pi'` give the same matching precisely when there is a
common `sigma in S_M` such that

```text
pi_i'=pi_i o sigma              for every i.                     (2.5)
```

Every fiber of `Pi -> H(Pi)` therefore has cardinality `M!`, and

```text
|H_(M,s)|=(M!)^s/M!=(M!)^(s-1).                                 (2.6)
```

Equivalently one may use the role-one labels to gauge `pi_1=id`; the
remaining `s-1` relative permutations parameterize `H`.  This gauge does
not identify the role-one labels with the physical anchor labels.

### Lemma 2.1 (one replica carries no matching information)

For every proper-product kernel satisfying (1.3)-(1.4), every fixed
matching `H`, and every replica `k`,

```text
Law((Z_(i,a,k))_(i,a) | H)=mu^(sM).                              (2.7)
```

In particular `I(H;Z^k)=0` whenever the mutual information is defined.

#### Proof

For a fixed source row `b`, (1.4) says that the complete remote vector
`Y^(b,k)` has law `mu^s` after the anchor is integrated.  The `M` source
rows are independent under (0.1), and their cells form disjoint matching
edges.  Relabelling these product cells by (2.3) leaves the full product
law `mu^(sM)`.  It does not depend on `H`.  QED.

Thus all matching information below is a cross-replica effect caused by
the same latent anchor being reused in (0.1).

## 3. Exact parity likelihood

Let every coordinate be a sign, let `mu` be the fair sign law, and take

```text
lambda_(r,rho)(x,y_1,...,y_s)
 =2^(-r)[1+rho x product_(i=1)^s y_i],
0<rho<=1.                                                       (3.1)
```

Equivalently,

```text
kappa_x(y)=2^(-s)[1+rho x product_i y_i].                        (3.2)
```

Every proper marginal is fair product.  The case `rho=1` is hard parity;
`0<rho<1` is noisy parity.

For a candidate edge `e=(a_1,...,a_s) in [M]^s`, define its remote-only
fingerprint

```text
C_(e,k)=product_(i=1)^s Z_(i,a_i,k),       1<=k<=K.              (3.3)
```

### Lemma 3.1 (planted and null fingerprints)

Conditional on a fixed hidden matching `H`:

1. if `e in H`, there is a fair latent sign `X_e` such that, conditional
   on `X_e`, the variables `C_(e,1),...,C_(e,K)` are iid signs of mean
   `rho X_e`;
2. if `e notin H`, the variables `C_(e,1),...,C_(e,K)` are iid fair signs.

The second assertion concerns one candidate edge.  Fingerprints of
different nonedges need not be mutually independent.

#### Proof

For a planted edge, all its roles come from the same source `b`, and (3.2)
gives the first assertion; different replicas are conditionally
independent given `X_b`.

For a nonedge, partition `[s]` according to the distinct source rows from
which its displayed cells came.  There are at least two blocks, so every
block is a proper subset of `[s]`.  By (1.3), its selected cells have fair
product law independent of the corresponding anchor.  This remains true
jointly over the `K` conditionally iid replicas: for every source block the
selected proper-role vectors are iid fair over `k`, independent of its
anchor.  Multiplying the independent source-block signs proves that the
fingerprint is iid fair.  QED.

Let `Q` be the fair product law on all `sMK` displayed signs.  For
`c=(c_1,...,c_K) in {+1,-1}^K`, put

```text
L_(rho,K)(c)
 =1/2 product_(k=1)^K(1+rho c_k)
  +1/2 product_(k=1)^K(1-rho c_k).                              (3.4)
```

### Proposition 3.2 (full likelihood factorization)

For every fixed matching `H`, the law `P_H` of the displayed array has
Radon--Nikodym derivative

```text
dP_H/dQ(Z)=product_(e in H)L_(rho,K)((C_(e,k))_(k=1)^K).         (3.5)
```

#### Proof

The `M` planted edges use disjoint displayed cells.  For one edge, (3.2),
conditional independence over `k`, and integration of its fair anchor give
exactly the density (3.4) relative to `K` fair parity signs.  Conditional
on `H`, different planted edges arise from different independent anchors,
so their densities multiply.  All within-edge dependence on the `sK`
cells is through their `K` parities.  This proves (3.5).  QED.

The likelihood factorization is special to the conditional-replica
origin.  It is stronger than the statement that the one-replica marginal
is product.

## 4. Mutual information and the necessary logarithmic scale

All logarithms in this section are natural.  Let

```text
h(p)=-p log p-(1-p)log(1-p),
d_rho=log 2-h((1+rho)/2).                                       (4.1)
```

Let `P_(rho,K)` be the law of one planted fingerprint and let `U_K` be the
fair product law on `K` signs.  If `X` is its latent fair sign, then

```text
D_K:=D(P_(rho,K)||U_K)
 =K d_rho-I(X;C_1,...,C_K),                                    (4.2)
```

and therefore

```text
max(0,Kd_rho-log 2)<=D_K<=Kd_rho.                               (4.3)
```

For hard parity,

```text
D_K=(K-1)log 2.                                                  (4.4)
```

Indeed, conditional on `X`, each parity sign has entropy
`h((1+rho)/2)`, so

```text
H(C^K)=K h((1+rho)/2)+I(X;C^K).
```

Subtracting this entropy from `K log 2` proves (4.2).  In the hard case
the fingerprint is one of the two constant sign vectors, each with
probability `1/2`, which proves (4.4).

### Theorem 4.1 (information upper bound and Fano obstruction)

Let `H` be uniform on `H_(M,s)` and let `Z` denote all displayed cells in
all `K` replicas.  Then

```text
I(H;Z)<=M D_K<=MKd_rho.                                         (4.5)
```

Consequently every estimator `Hhat=Hhat(Z,U)`, even with additional
independent randomization `U`, satisfies

```text
P(Hhat!=H)
 >=1-[M D_K+log 2]/[(s-1)log(M!)].                              (4.6)
```

In particular, if `K d_rho=o(log M)`, then the recovery error tends to
one.  For hard parity this applies whenever `K=o(log M)`.

#### Proof

Let `Pbar` be the mixture of `P_H` over uniform `H`.  The chain rule for
relative entropy gives

```text
E_H D(P_H||Q)=I(H;Z)+D(Pbar||Q).                                 (4.7)
```

By (3.5) and independence of the `M` disjoint planted edge blocks under
`P_H`, the left side is `M D_K`.  Dropping the nonnegative last term in
(4.7) proves (4.5).  The parameter space has size (2.6), so the standard
finite Fano inequality gives (4.6).  Independent randomization cannot
increase mutual information.  Finally
`log(M!)=(1+o(1))M log M`, which gives the last assertion.  QED.

For example, if

```text
Kd_rho<=(1-epsilon)(s-1)log M                                  (4.8)
```

along a sequence, (4.6) keeps the error at least approximately
`epsilon`; the `o(log M)` formulation is the regime in which the error is
forced to one.

If, after choosing `M` and `K`, one generates any number of additional
fingerprints from the remote array through a randomized channel which is
independent of `H` conditional on `Z`, the Markov chain

```text
H -> Z -> fingerprints                                             (4.9)
```

and data processing keep their mutual information at most the right side
of (4.5).  Thus adaptive choice of summary statistics cannot beat the
bound obtained from the entire remote array.  Additional *conditional
replicas* are different: they increase `K` in the physical law (0.1), and
their information contribution is already accounted for by (4.5).

## 5. Remote-only positive recovery from persistent fingerprints

The preceding information bound has the correct logarithmic order.

### Theorem 5.1 (hard parity decoder)

Suppose `rho=1`.  Declare a candidate edge `e` admissible when

```text
C_(e,1)=C_(e,2)=...=C_(e,K).                                    (5.1)
```

Let `Hhat` be the set of admissible candidates if that set is an
`s`-partite perfect hypermatching, and an arbitrary fixed matching
otherwise.  Then

```text
P(Hhat!=H)<=(M^s-M)2^(1-K)<=M^s 2^(1-K).                        (5.2)
```

Thus `K>=(s+epsilon)log_2 M+1` gives error at most `M^(-epsilon)`.

#### Proof

Every planted fingerprint is constant at its latent anchor sign.  By
Lemma 3.1, every fixed nonedge fingerprint consists of `K` iid fair signs,
and hence is constant with probability `2^(1-K)`.  A union bound over the
`M^s-M` nonedges proves that, except on the event in (5.2), the admissible
set is exactly `H`.  No independence between distinct nonedge tests is
used.  QED.

### Theorem 5.2 (noisy parity decoder)

Suppose `0<rho<1`.  Declare `e` admissible when

```text
|K^(-1)sum_(k=1)^K C_(e,k)|>=rho/2.                              (5.3)
```

Use the same rule for `Hhat` as in Theorem 5.1.  Then

```text
P(Hhat!=H)<=2M^s exp(-K rho^2/8).                                (5.4)
```

Thus, for every `epsilon>0`,

```text
K>=[8(s+epsilon)/rho^2]log M                                   (5.5)
```

gives error at most `2M^(-epsilon)`.

#### Proof

For a planted edge, conditional on its latent sign, the empirical mean in
(5.3) has expectation `rho X_e`.  Failure of (5.3) requires deviation at
least `rho/2`.  For a nonedge the empirical mean has expectation zero, and
passing (5.3) also requires deviation at least `rho/2`.  Hoeffding's
inequality for signs gives probability at most

```text
2exp(-K rho^2/8)                                                 (5.6)
```

for each of these errors.  A union bound over at most `M^s` candidates
proves (5.4).  On the complementary event the admissible set is exactly
the planted matching.  QED.

The decoder in Theorems 5.1-5.2 is genuinely remote-only: it uses no
`X_b`, no anchor test, and no labelled source address.  Persistence of the
same permutations through all replicas is essential to this decoder.  If
the roles are freshly relabelled in each replica, (3.3) no longer defines
a repeated fingerprint of one candidate matching; the theorem makes no
claim for that different experiment.

## 6. Exact source-label ambiguity and the target-data boundary

The likelihood of the remote array depends on `Pi` only through `H(Pi)`.
This is true for every kernel in Section 1, not only parity.

### Theorem 6.1 (remote data cannot assign edges to labelled anchors)

Let `Pi` be uniform on `(S_M)^s`, and let `Z` be the entire remote array
of all `K` replicas.  Then

```text
Law(Z|Pi)=Law(Z|H(Pi)),                                          (6.1)
Pi | (H,Z) is uniform on the M! elements of the fiber of H,      (6.2)
I(Pi;Z)=I(H;Z).                                                  (6.3)
```

In particular, for every remote-only estimator `Pihat(Z,U)`,

```text
P(Pihat=Pi)<=1/M!.                                               (6.4)
```

The same bound holds for the task of assigning all recovered matching
edges to the pre-existing labelled anchors `1,...,M`.

#### Proof

If `Pi'=Pi o sigma` in the sense of (2.5), relabel the iid latent blocks

```text
(X_b,Y^(b,1),...,Y^(b,K)) ->
(X_(sigma(b)),Y^(sigma(b),1),...,Y^(sigma(b),K)).                 (6.5)
```

Their joint law (0.1) is unchanged, and the displayed remote array has the
same law.  Hence the likelihood is constant on every fiber of `Pi -> H`,
which proves (6.1).  The prior is also uniform on each fiber, so Bayes'
formula proves (6.2).  The Markov chain

```text
Pi -> H -> Z                                                     (6.6)
```

together with the fact that `H` is a function of `Pi` proves (6.3).
Equation (6.2) gives (6.4), including randomized estimators.  An assignment
of matching edges to labelled anchors is precisely the missing common
source permutation `sigma`, so the same argument applies.  QED.

Observing labelled target variables may break some or all of this symmetry,
depending on the kernel and the realized targets.  Such observation is
not a remote-only operation.  Theorem 6.1 is the exact point at which a
decoder that compares fingerprints with `X_1,...,X_M` would import
forbidden target data.

## 7. State-preserving Markov recovery still pays `beta_M`

Remain in the parity model, hard or noisy.  Work on the enlarged finite
probability space carrying `(H,Z)`; one may also include `Pi` and the
anchors without changing the argument.  On the first replica define the
matched word and complete independently rematched chaos

```text
B_(M,H)
 =M^(-1/2)sum_(e in H) product_(i=1)^s Z_(i,e_i,1),               (7.1)

D_M
 =M^(-s/2)sum_((a_1,...,a_s) in [M]^s)
       product_(i=1)^s Z_(i,a_i,1)
 =product_(i=1)^s [M^(-1/2)sum_(a=1)^M Z_(i,a,1)].                (7.2)
```

By Lemma 2.1, conditional on every fixed `H`, the first-replica displayed
cells are `sM` independent fair signs.  Consequently

```text
||B_(M,H)||_infinity=M^(1/2),
||D_M||_infinity=M^(s/2).                                       (7.3)
```

These are essential suprema, not merely pointwise upper bounds.  The
events attaining them have positive first-replica probability.  Adding
the remaining replicas cannot turn a positive-marginal event into a null
event.

### Theorem 7.1 (positive-channel coefficient ceiling)

Let `P` be any positive unital operator between probability algebras which
contain the source observable `B_(M,H)` and target observable `D_M`.
In particular, `P` may be a state-preserving Markov operator and may use
all `K` remote replicas and the true matching `H`.  If

```text
P B_(M,H)=c D_M,                                                  (7.4)
```

then

```text
|c|<=M^((1-s)/2).                                                (7.5)
```

More generally,

```text
||P B_(M,H)-cD_M||_infinity
 >=|c|M^(s/2)-M^(1/2).                                          (7.6)
```

#### Proof

Positivity and unitality imply the `L^infinity` contraction

```text
|Pf|<=P|f|<=||f||_infinity P1=||f||_infinity.                    (7.7)
```

Thus (7.3)-(7.4) give

```text
|c|M^(s/2)=||cD_M||_infinity
 =||PB_(M,H)||_infinity<=M^(1/2),                                (7.8)
```

which is (7.5).  The reverse triangle inequality and (7.7) give
(7.6).  State preservation is not needed for this bound; positive
unitality alone suffices.  QED.

### Corollary 7.2 (arbitrarily many bounded fingerprints do not help)

Let `F=F(H,Z)` be any, possibly nonlinear, decoded common-word statistic
formed from all `K` replicas and satisfying

```text
||F||_infinity<=M^(1/2).                                        (7.9)
```

If a positive unital operator satisfies `PF=cD_M`, then again

```text
|c|<=M^((1-s)/2),
||PF-cD_M||_infinity>=|c|M^(s/2)-M^(1/2).                       (7.10)
```

In particular this applies to every recovered latent-word sum

```text
F=M^(-1/2)sum_(e in H) Xhat_e,       |Xhat_e|<=1,                (7.11)
```

regardless of how many conditional replicas were used to construct the
estimates `Xhat_e`.  It also applies to every convex average of the `K`
matched words.  The proof is the same one-line `L^infinity` contraction.
Rescaling a common-word statistic beyond the bound (7.9) merely inserts
the missing amplitude by hand and is not a recovery without loss.

The exponent in (7.5) is exactly the address-incidence coefficient from
R-466:

```text
beta_M=M^((1-s)/2).                                             (7.12)
```

The proof of Theorem 7.1 is independent of the linear conditional
projection used there.  It remains valid after a remote decoder has
recovered `H` with probability close to one, and even after an oracle has
revealed `H` without error.  Matching recovery supplies an address
selector; it does not supply a positive amplitude-preserving map from one
matched word to the complete rematching frame.

The theorem rules out the exact Markov identity (7.4), and (7.6) rules out
uniform approximation with a coefficient larger than (7.5).  It does not
by itself give an `L2` lower bound uniform in `M`, because the extremal
events used by the `L^infinity` argument can be rare.  No stronger norm
claim is silently inferred.

## 8. Quantifier and origin audit

1. **Arbitrary signs of times.**  Proposition 1.1 uses only absolute gaps
   and avoidance of finitely many intervals.  It does not assume positive
   row times.
2. **Ordinary graph limits.**  For each fixed finite `(M,K)`, all times in
   (1.6) are chosen before the final index `N` tends to infinity, and all
   pairwise gaps diverge.  No Cesaro or density-one limit appears.
3. **No moving-observable use of mixing.**  Each inner star is frozen
   before a translation is selected in (1.11).
4. **External randomization is labelled.**  Uniform `Pi` is a finite
   statistical experiment applied after the genuine graph cluster.  A
   mixture of off-diagonal limits is not called an off-diagonal limit.
5. **Persistent versus fresh hiding.**  The positive decoder requires one
   matching persistent across `K` replicas.  It is not a theorem about
   independently refreshed matchings.
6. **Remote-only versus target-assisted.**  Theorems 5.1-5.2 use only
   displayed remote cells.  Theorem 6.1 isolates the common permutation
   which no remote statistic can recover.
7. **No pairwise-to-joint inference.**  Proposition 3.2 is derived from the
   exact parity density and conditional independence in (0.1), not from
   pairwise independence.
8. **No false induction.**  Theorems 4.1-7.1 are finite-cluster statements.
   They do not establish order descent or unrestricted multiple mixing.

## 9. Registry verdict

- **Mechanism tested:** hide the address diagonal in a genuine one-`T`
  conditional-replica cluster and reconstruct it from many remote-only
  fingerprints before attempting role rematching.
- **Strongest surviving lemma:** a persistent planted hypermatching is
  remotely recoverable in hard/noisy parity with `K=O(log M)` replicas;
  the exact likelihood is (3.5), and the necessary information scale is
  (4.5)-(4.6).
- **Exact unresolved step:** convert a recovered matched word into the
  complete independently rematched chaos by a positive state-preserving
  operator without the address-incidence loss.
- **Strength classification:** in the parity stress this step is false in
  the exact Markov form, by Theorem 7.1.  Hence this implementation of the
  mechanism is blocked rather than merely equivalent to the original
  conjecture.  The theorem does not rule out a different origin-specific
  multilinear construction which is not a positive image of one matched
  word.
- **Concrete tests:** hard parity (`rho=1`), noisy parity (`0<rho<1`), the
  information-poor regime `Kd_rho=o(log M)`, and the recoverable regime
  `K rho^2` larger than `8s log M`.
- **Remaining adversarial objection:** The `L^infinity` no-go controls exact
  or uniformly approximated Markov images, not an `L2` triangular scheme
  which is permitted to fail on exponentially rare configurations.  Such a
  scheme would still have to respect Theorem 6.1 and the literal one-`T`
  provenance; no assertion about it is made here.
