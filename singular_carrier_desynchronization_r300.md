# R-300 — Random role desynchronization and finite extraction from the replica carrier

## 0. Outcome

Let `r=s+1>=3` be a least failed order and let

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),       y=(y_1,...,y_s),
```

be its proper-product cluster.  Conditional replication gives arms

```text
Y^1,Y^2,...                         iid with law kappa_X given X.   (0.1)
```

The R-272 decoder uses the synchronized statistics

```text
product_(i=1)^s h_i(Y_i^a)                                  (0.2)
```

with one common arm label `a`.  Regrouping the arms by roles produces the
singular carrier of R-255/R-288/R-295.  This note asks whether the graph and
Hamming identities force enough invariance to forget that common label and
thereby turn the tail decoder into finite one-line information.

There is a sharp probabilistic theorem.

1. Apply any fixed finite full-support observation channel to every role of
   every arm.  Independently and uniformly permute the `N` arm labels inside
   each role, and hide the permutations.  The resulting experiment is
   statistically equivalent to observing only the `s` separate role
   histograms.
2. Although the conditional one-arm law may depend arbitrarily on the root,
   all its one-role marginals are fixed by proper-productness.  A uniform
   multivariate lattice local central limit theorem shows that the histogram
   laws associated with any two positive root events retain a uniformly
   positive Hellinger overlap.  Hence no nontrivial finite root partition can
   be recovered with error tending to zero from independently desynchronized
   arms.
3. The synchronized noisy arms do recover every nontrivial finite
   quantization of the R-272 response.  Consequently their joint law stays a
   fixed positive distance in total variation from its independently
   role-scrambled law.  In particular the singular decoder is entirely
   supported by the common arm matching, even after full-rank noise; it is
   not a label-free empirical consequence.
4. Therefore any identity from the one-automorphism graph hierarchy which
   made the bouquet asymptotically invariant under **independent** rolewise
   permutations would immediately contradict a least-order defect.  This is
   weaker than constructing a product-a.e. deterministic medial operation:
   only an averaged, noisy, finite-dimensional desynchronization identity is
   required.

The current hierarchy does not supply that identity.  Conditional iid gives
only synchronous permutation of complete arms.  Hamming axis permutations
also move all roles synchronously.  Independent role permutations destroy
line incidence, and neither all target orientations, exact returned-source
maps, nor the zero entropy of the recovered response repairs that loss.
The static all-depth Hamming stress of R-288 confirms the distinction.

Thus R-300 isolates a new finite bridge sufficient for the R-288 endpoint:
prove asymptotic invariance under averaged independent role
desynchronization.  It also proves that singularity, zero entropy, exact
returns, homogeneous full-rank noise, and arbitrary finite tail
approximations do not by themselves provide this bridge.

All probability spaces are standard and all finite alphabets have their
discrete sigma-algebras.

---

## 1. Proper-product conditional arms

Let `X` have law `mu`, and for the finite experiment in this note let each
`E_i` be a finite alphabet.  Section 5 explains the reduction from arbitrary
bounded observables on standard role spaces to this case.  Given `X=x`, let

```text
Y^a=(Y_1^a,...,Y_s^a),       a=1,2,...,              (1.1)
```

be iid with common law `kappa_x` on `prod_i E_i`.  The proper-product
property says that for every proper `I subsetneq [s]`,

```text
(pi_I)_*kappa_x=product_(i in I)mu_i                 (1.2)
```

for `mu`-almost every `x`.  Indeed, the joint marginal of the root and the
remote roles in `I` is a proper marginal of the original `r`-joining and is
therefore `mu times product_(i in I)mu_i`.  In particular,

```text
(pi_i)_*kappa_x=mu_i                                 (1.3)
```

independently of `x` for every role `i`.

Only (1.3) is needed for the local central-limit theorem below.  The stronger
relations (1.2) explain why a full synchronized arm is the first object
which can carry root information.

Fix finite alphabets `A_i` and observation kernels

```text
K_i:E_i -> Prob(A_i).                                 (1.4)
```

Assume full support:

```text
rho:=min_(i,e,a)K_i(a|e)>0.                           (1.5)
```

For a general standard input partition, the identical argument uses the
essential infimum.  Apply the channels independently over roles and arms,
and denote the outputs by

```text
Z^a=(Z_1^a,...,Z_s^a).                               (1.6)
```

Conditional on `X=x`, the arms remain iid, with one-arm law `P_x` on

```text
A=product_(i=1)^s A_i.                               (1.7)
```

Equations (1.3)--(1.5) imply

```text
(pi_i)_*P_x=p_i                 independent of x,    (1.8)
P_x(z)>=rho^s                   for every z in A.    (1.9)
```

The lower bound may be replaced by any uniform positive lower bound.  A
binary symmetric channel with nonzero crossover probabilities is the main
example.

---

## 2. Independent role scrambling is exactly a histogram experiment

For fixed `N`, let `Pi_1,...,Pi_s` be independent uniform permutations of
`[N]`, independent of all other variables, and put

```text
W_i^a=Z_i^(Pi_i(a)),        i in [s], a in [N].       (2.1)
```

The permutations are not revealed.  Let

```text
H_(i,N)(c)=sum_(a=1)^N 1_{Z_i^a=c},       c in A_i,  (2.2)
H_N=(H_(1,N),...,H_(s,N)).                             (2.3)
```

### Lemma 2.1 (statistical equivalence with role histograms)

For inference about `X`, the scrambled array `W_N=(W_i^a)_(i,a)` and the
histogram vector `H_N` are Blackwell-equivalent.  More precisely:

1. `H_N` is a deterministic function of `W_N`;
2. conditional on `H_N`, the law of `W_N` is the product over roles of the
   uniform law on all words having the prescribed role histogram, and this
   reconstruction kernel is independent of `X`.

#### Proof

The first statement is immediate because permutation preserves counts.  Fix
the unsorted role words.  Applying an independent uniform permutation in
role `i` makes the output word uniform on its permutation orbit, which is
exactly the set of words with the same histogram.  The random permutations
are independent across roles, so the conditional reconstruction kernel is a
product.  It depends only on the histograms, not on the original matching,
`P_x`, or `x`.  Projection to histograms and this common reconstruction
kernel give the two Blackwell maps.  QED.

This statement avoids a common error.  Scrambling does not delete the `N`
latent complete arms; it hides their matching.  The surviving statistical
experiment is precisely the joint fluctuation of the separate empirical
role measures.

---

## 3. A uniform local central limit theorem for hidden matchings

Put `d_i=|A_i|-1` and `d=sum_i d_i`.  In each role delete one reference
symbol and encode `z=(z_1,...,z_s) in A` by the vector

```text
v(z)=(1_{z_i=c})_(i,c nonreference) in {0,1}^d.       (3.1)
```

Then `H_N` is equivalent to the lattice sum

```text
S_N=sum_(a=1)^N v(Z^a).                               (3.2)
```

The mean

```text
m=E_(P_x)v                                             (3.3)
```

is independent of `x` by (1.8).  Let `Sigma_x` be the covariance matrix of
`v` under `P_x`.

Let `mathcal K` be the compact set of all probabilities `P` on `A` whose
one-role marginals are `(p_i)` and whose atoms are at least `rho^s`.  Every
`P_x` belongs to `mathcal K`.  Because the support contains the zero vector
and every standard basis vector, its affine lattice is all of `Z^d`.  Hence
there are constants `0<c<C<infinity`, depending only on the alphabets and
`rho`, such that

```text
c I_d <= Sigma_P <= C I_d,          P in mathcal K.   (3.4)
```

### Lemma 3.1 (uniform lattice LCLT)

Let `S_N^P` be the sum of `N` iid copies of `v` with law `P in mathcal K`.
Writing

```text
phi_Sigma(u)=(2pi)^(-d/2)(det Sigma)^(-1/2)
             exp(-u^T Sigma^(-1)u/2),                (3.5)
```

one has

```text
sup_(P in mathcal K) sup_(k in Z^d)
 |N^(d/2)P{S_N^P=k}
   -phi_(Sigma_P)((k-Nm)/sqrt(N))| ->0.               (3.6)
```

#### Proof

This is the standard aperiodic multivariate lattice local central limit
theorem, and its uniformity here follows from compactness plus the fixed
full-support bound.  We record the Fourier argument to make the hypotheses
explicit.

For `theta in [-pi,pi]^d`, let

```text
chi_P(theta)=E_P exp(i theta.(v-m)).                  (3.7)
```

Uniform boundedness of `v` and (3.4) give, uniformly in `P`,

```text
log chi_P(theta)
 =-theta^T Sigma_P theta/2+O(|theta|^3)               (3.8)
```

near zero.  Since every support atom has mass at least `rho^s` and the
support differences generate `Z^d`, compactness gives, for every fixed
neighborhood `U` of zero,

```text
sup_(P in mathcal K, theta notin U)|chi_P(theta)|<1.  (3.9)
```

The same support and (3.4) give

```text
|chi_P(theta)|<=exp(-c_0|theta|^2)                   (3.10)
```

on one common neighborhood of zero.  Fourier inversion for the lattice
probability in (3.6), followed by the change of variables
`u=sqrt(N)theta`, now has three regions.  On bounded `u`, (3.8) converges
uniformly to `exp(-u^T Sigma_Pu/2)`; on the remainder of the common small
neighborhood, (3.10) is an integrable Gaussian majorant; outside that
neighborhood, (3.9) is exponentially small.  Fourier inversion of the
Gaussian gives (3.5).  The estimates are uniform in the lattice point `k`
because its Fourier factor has modulus one.  This proves (3.6).  QED.

No mixing rate or dynamical theorem is present in Lemma 3.1.  It is a
finite-dimensional statement about iid arms in the replica index.

---

## 4. Hellinger overlap survives every hidden role matching

Let `Q=Q(X)` be a nonconstant finite-valued root statistic.  Delete null
values and write its finite range as `B`, with

```text
beta_b=P{Q=b}>0.                                      (4.1)
```

Conditional on the full root `X=x`, the count law is the iid sum law from
Lemma 3.1.  Conditional only on `Q=b`, it is the mixture

```text
L_(b,N)=int Law(S_N^(P_x)) dmu(x|Q=b).                (4.2)
```

For `u in R^d`, define the positive density

```text
f_b(u)=int phi_(Sigma_x)(u)dmu(x|Q=b).                (4.3)
```

By (3.4), every `f_b` is continuous and strictly positive.  On every fixed
ball `|u|<=R`, all of them have one common positive lower bound.

### Theorem 4.1 (uniform nonseparation of scrambled root types)

For every `b,b' in B`, the Hellinger affinities satisfy

```text
liminf_(N->infinity)
 sum_(k in Z^d) sqrt(L_(b,N){k} L_(b',N){k}) >0.      (4.4)
```

Consequently there is `epsilon_Q>0` such that every estimator
`Qhat_N=Qhat_N(W_N)` obeys

```text
P{Qhat_N!=Q}>=epsilon_Q                               (4.5)
```

for all sufficiently large `N`.

#### Proof

Uniformity in Lemma 3.1 permits integration over `x` in (4.2):

```text
N^(d/2)L_(b,N){k}
 =f_b((k-Nm)/sqrt(N))+o(1),                           (4.6)
```

uniformly in `b` and `k`.  Fix a ball `|u|<=R` of positive volume.  On it,
all `f_b` are at least some `a_R>0`.  For large `N`, every lattice point in
the corresponding central region therefore has

```text
L_(b,N){k}>=a_R/(2N^(d/2))                           (4.7)
```

for all `b`.  There are asymptotically
`vol(B_R)N^(d/2)` such lattice points.  Summing the square roots in (4.7)
gives a positive lower bound in (4.4), uniform over the finite set of
pairs.

Let the lower bound be `a>0`.  Hellinger affinity and total variation obey

```text
TV(L_(b,N),L_(b',N))<=sqrt(1-a^2)                    (4.8)
```

for all late `N`.  For every decision rule, the sum of its two conditional
error probabilities under `b` and `b'` is at least `1-TV`.  Multiplication
by `min(beta_b,beta_b')` yields a positive lower bound for the total Bayes
error.  Taking one pair of distinct root values proves (4.5) for estimators
from `H_N`.  Lemma 2.1 transfers the same bound to estimators from `W_N`.
QED.

The theorem allows the entire conditional law `P_x`, including its
covariance and every higher cumulant, to depend measurably on `x`.  Full
support makes all limiting Gaussian experiments overlap; the theorem does
not replace `P_x` by its average over a root cell.

---

## 5. Synchronized noisy arms do recover the response

Let bounded centered real role observables `G_i` witness a nonzero response

```text
q(x)=int product_(i=1)^s G_i(y_i) dkappa_x(y),
||q||_2>0.                                            (5.1)
```

There is no loss in making every `G_i` finite-valued.  Approximate the
bounded `G_i` by bounded simple functions in `L2(mu_i)` and recenter them.
The remote marginal is the product, so a telescoping estimate followed by
conditional-expectation contraction makes the response in (5.1) vary
continuously in `L2`.  Sufficiently accurate simple approximations therefore
leave its norm nonzero.  Replace `E_i` by the resulting finite partition
alphabet and rename the simple observables `G_i`.

Choose finite full-column-rank observation channels with strictly positive
transition matrices and output functions
`h_i` satisfying

```text
E(h_i(Z_i)|Y_i)=G_i(Y_i),
M_i=E|h_i(Z_i)|^2<infinity.                           (5.2)
```

For BSC signs, `h_i(z)=z/alpha_i`.  On the synchronized arms put

```text
D_N=N^(-1)sum_(a=1)^N product_(i=1)^s h_i(Z_i^a).    (5.3)
```

Conditional iid and (5.2) give

```text
E(D_N|X)=q(X),
||D_N-q||_2^2
 <=N^(-1) product_i M_i.                             (5.4)
```

For the second line, roles may be correlated conditional on `X`, but this
does not factor the wrong conditional second moment.  Instead,

```text
E Var(product_i h_i(Z_i^1)|X)
 <=E product_i |h_i(Z_i^1)|^2=product_i M_i.          (5.5)
```

The last equality uses the **unconditional** full-remote marginal
`mu_1 times...times mu_s`, which is proper because it omits the root, and
the independent observation noises.  Thus (5.4) is an integrated `L2`
bound; no conditional product assertion is made.

This is the R-272 bouquet estimate.

Choose a Borel set `C subset R` such that

```text
0<P{q in C}<1,
P{q in boundary C}=0,                                (5.6)
```

and put `Q=1_{q in C}`.  Such a continuity cut exists because `q` is
nonconstant.  From `D_N->q` in probability,

```text
1_{D_N in C}->Q                         in probability. (5.7)
```

Thus one nontrivial binary root statistic is decoded from the matched noisy
arms with error tending to zero.

### Corollary 5.1 (fixed total-variation desynchronization defect)

Let `Lambda_N` be the joint law of `(Q,(Z_i^a)_(i,a))`, and let
`Scr_N Lambda_N` be its image after averaging over independent uniform
role permutations as in (2.1).  Then

```text
liminf_N TV(Lambda_N,Scr_N Lambda_N)>0.               (5.8)
```

#### Proof

Under `Lambda_N`, (5.7) supplies decision rules with error tending to zero.
Under the scrambled law, Theorem 4.1 gives the fixed lower bound
`epsilon_Q`.  If the total-variation distance in (5.8) tended to zero, the
error probability of every bounded decision test would differ by a quantity
tending to zero under the two laws, a contradiction.  QED.

This is a finite-cylinder manifestation of the singular-carrier boundary.
It holds for one fixed finite output alphabet and one fixed full-support
noise level.  It does not use a vanishing-noise diagonal or exchange two
noise limits.

---

## 6. A sufficient random-desynchronization bridge

### Theorem 6.1 (averaged independent role spreadability closes the defect)

In the R-272 bouquet, assume that for one fixed family of full-support
finite observation channels,

```text
TV(Lambda_N,Scr_N Lambda_N)->0.                       (6.1)
```

Then every response (5.1) is constant.  In particular a least-order
nonproduct cluster cannot satisfy (6.1).

The same conclusion holds if (6.1) is replaced by the weaker assertion that
the matched estimators (5.3), or some estimators with error tending to zero,
still decode the same nontrivial root cut after hidden independent role
scrambling.

#### Proof

Corollary 5.1 contradicts (6.1).  Under the weaker assertion, Theorem 4.1
directly contradicts the claimed decoded nontrivial cut.  QED.

Condition (6.1) is strictly an averaged finite-law condition.  It does not
ask for a deterministic product-law operation, a pointwise medial identity,
or invariance under every individual role permutation.  It would therefore
be enough to prove a random relabeling identity before taking the
infinite-replica tail.

---

## 7. Audit against the actual same-sequence hierarchy

The current identities stop short of Theorem 6.1 in four exact places.

### 7.1 Conditional iid supplies only synchronous permutations

Given `X`, the complete arms `Y^a` are iid.  Therefore

```text
(Y_i^a)_(i,a)  =law  (Y_i^(pi(a)))_(i,a)              (7.1)
```

for one common permutation `pi`.  It gives no invariance when the
permutation depends on `i`.  The statistic in (5.3) is unchanged by (7.1)
and is destroyed by independent permutations, exactly as (5.7) records.

### 7.2 Hamming automorphisms preserve incidence

At depth `d`, the arms through the zero cell are indexed by axes and have
cells

```text
u(a,i)=(0,...,0,i,0,...,0).                          (7.2)
```

An axis permutation sends all `u(a,i)`, for fixed `a`, synchronously to the
same new axis.  A map `u(a,i)->u(pi_i(a),i)` with different `pi_i` generally
does not preserve Hamming lines or intersections and is not an automorphism
of the cube.  R-281's axis symmetrization therefore does not imply (6.1).

### 7.3 All orientations do not identify the arm labels

Rerooting the one-line kernel changes which role is the target and gives the
Bayesian parastrophe identities.  It does not assert that an axis label
chosen in one role may be independently reassigned in another role while
preserving the joint law.  Such a reassignment is already a stochastic
row--column interchange statement.  R-288's static Hamming stress satisfies
all current rerooting and loop identities but has nonmedial row--column
compositions, so those identities cannot imply (6.1) on their own.

### 7.4 Returned-source maps preserve, rather than erase, the matching

The exact relation

```text
tau_(-H_(i,a)) j_(i,a)=Delta                          (7.3)
```

labels where each physical arm coordinate came from.  Coordinatewise return
isomorphisms preserve the singular role law by R-295.  Applying different
returns to different roles does not make the hidden arm matching uniformly
random, and independent role permutations still act on a product-null
carrier.  No estimate comparing (7.1) with independently permuted labels
follows from (7.3).

Zero entropy likewise does not help at this step.  It explains recovery
from each fixed full-rank process noise, but the local theorem above already
uses such noise and still gives the positive desynchronization defect (5.7).

---

## 8. Quantifier and failure-mode audit

1. The arm number `N` tends to infinity only after the line law and one
   fixed observation channel have been fixed.
2. The root cut `Q` is fixed using a continuity set of the fixed response
   `q`; it does not depend on `N` or on graph stages.
3. All channel alphabets and the full-support constant `rho` are fixed.
   There is no vanishing-noise or growing-alphabet diagonal.
4. Conditional on the full root, the arm laws may vary arbitrarily with
   `x`; Theorem 4.1 does not replace them by a cell average.
5. The local CLT is uniform because the finite-dimensional probability
   simplex with the lower atom bound is compact and uniformly aperiodic.
6. The proof compares ordinary finite-law total variation.  It does not use
   Cesaro convergence, density-one configurations, or a subsequential
   dynamical mixing conclusion.
7. The theorem never assumes that pairwise independence implies joint
   independence.  The synchronized full-arm law may carry the entire
   response; only its one-role marginals are fixed.
8. Independent role permutations are not silently inferred from common arm
   exchangeability, axis exchangeability, or all target orientations.
9. Exact returned-source maps do not change measure class and are not called
   a product-law standardization.
10. No finite one-line multiplicative-domain factor has been extracted from
    the present axioms.  Theorem 6.1 states a new sufficient averaged bridge;
    proving that bridge from constant-automorphism graph provenance remains
    the unresolved step.

The strongest surviving lemma is therefore Corollary 5.1: every nonzero
R-272 response creates a fixed, finite-alphabet, full-noise, positive
total-variation defect between matched and independently role-scrambled
replicas.  Eliminating that defect is enough for the desired finite
extraction, but none of the presently licensed Hamming or returned-source
identities eliminates it.
