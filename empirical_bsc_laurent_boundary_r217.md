# R-217: empirical BSC amplification, Laurent compatibility, and the fixed-shape boundary

## 0. Exact outcome

This note examines the order-three homogeneous sign package in its most
favorable amplified form.  Let `G` and `(Y_j)` be signs on one probability
space and suppose, for one `rho!=0`, that

```text
E G=0,
E(GY_j)=rho,                         j>=1,
E(Y_jY_k)=rho^2,                     j!=k.              (0.1)
```

In the one-orbit application,

```text
Y_j=(U^(a_j)G)(U^(b_j)G).                              (0.2)
```

The conclusions are exact and quantitative.

1. The empirical predictor recovers the marked sign:

   ```text
   ||N^(-1)sum_(j<=N)Y_j-rho G||_2^2=(1-rho^2)/N.      (0.3)
   ```

   Majority therefore has error at most
   `(1-rho^2)/(N rho^2)`.

2. Choose `k` different predictors uniformly from the first `N`.  Their
   joint law with `G` is within

   ```text
   k(k-1)/(2N)+k sqrt(1-rho^2)/(2sqrt(N))              (0.4)
   ```

   in total variation of the infinitely exchangeable binary symmetric
   channel star: conditional on `G`, the `k` outputs are iid signs of mean
   `rho G`.  Thus soft correlation really does produce finite
   exchangeable extendibility.  It produces an entirely consistent model,
   not a contradiction.  The check noises `C_j=GY_j` become iid biased
   signs independent of `G`.

3. For literal orbit predictors, put

   ```text
   p_j=1+u^(a_j)+u^(b_j),
   C_j(t)=G_tG_(t+a_j)G_(t+b_j).                       (0.5)
   ```

   Every sign process obeys the exact Laurent--Koszul compatibility

   ```text
   Phi_(p_k)C_j=Phi_(p_j)C_k.                          (0.6)
   ```

   The decoder is a translation-equivariant nonlinear cellular rule, and
   a fully quantified finite-depth iteration is given below.  Neither
   (0.6) nor finite-depth iteration turns the moving shapes `p_j` into
   translates of one fixed observable.

4. For every fixed number `N` of predictors and every prescribed finite
   gap, the complete noisy-parity star, all pointwise Laurent identities,
   and the cellular decoder are realized exactly by one fair sign in one
   mixing-of-all-orders finite-state process, for all sufficiently small
   nonzero `rho`.  The admissible radius may depend on `N`, but not on the
   requested gap after an explicit interleaving construction.  This is the
   strongest finite cyclic-origin stress for this route.

The remaining clause is unbounded fixed-system coherence.  In the
hypothetical bad system the predictors in (0.2) have row-dependent internal
shapes.  The exchangeable selector has forgotten those shapes; twofold
mixing cannot be applied to it as though the `Y_j` were separated translates
of one fixed bounded observable.

---

## 1. Orthogonal residuals and a rate-free decoder

Assume throughout Sections 1--3 that `G^2=Y_j^2=1` and (0.1) holds with

```text
0<|rho|<1.                                             (1.1)
```

The endpoints are audited separately.  For a finite nonempty index set
`I`, write

```text
M_I=|I|^(-1)sum_(j in I)Y_j.                           (1.2)
```

### Proposition 1.1 (exact Gram amplification)

For every finite `I`,

```text
||M_I-rho G||_2^2=(1-rho^2)/|I|.                      (1.3)
```

If `sgn(0)` is assigned arbitrarily and

```text
D_I=sgn(rho) sgn(M_I),                                (1.4)
```

then

```text
P(D_I!=G)<=(1-rho^2)/(|I|rho^2).                      (1.5)
```

#### Proof

The residuals

```text
R_j=Y_j-rho G                                        (1.6)
```

satisfy

```text
E R_j^2=1-rho^2,
E R_jR_k=E(Y_jY_k)-rho E(GY_j)-rho E(GY_k)+rho^2=0   (j!=k).
                                                               (1.7)
```

Thus they are pairwise orthogonal and averaging (1.6) proves (1.3).
On the event in (1.5), the real numbers `M_I` and `rho G` have opposite
weak signs, so

```text
|M_I-rho G|>=|rho|.                                  (1.8)
```

Markov's inequality applied to the square and (1.3) prove (1.5).  QED.

No independence, exchangeability, rate of mixing, or conditional law is
used.  The estimate applies equally to every consecutive block of indices.
Consequently, if the orbit times in (0.2) escape after deleting finitely
many indices, `G` is measurable in the corresponding remote tail of its
sign process.  If all `a_j,b_j` eventually lie in one positive cone, this
is a future-tail statement; with mixed signs it is only a bilateral remote-
tail statement.  This is the familiar Pinsker localization, not a
contradiction in the zero-entropy factor.

### Robust approximate version

For later finite graph diagonals, exact equalities are not necessary.  If

```text
|E(GY_j)-rho|<=delta,
|E(Y_jY_k)-rho^2|<=delta        (j!=k),                (1.9)
```

for `j,k in I`, then direct expansion gives

```text
||M_I-rho G||_2^2
 <=(1-rho^2)/|I|+3delta.                              (1.10)
```

The constant `3` can be slightly improved by retaining the signs of the
errors; its uniformity is what matters.  The majority-error bound is the
right side of (1.10) divided by `rho^2`.

---

## 2. Quantitative finite exchangeable extendibility

Let `B_(rho,k)` denote the law of signs

```text
(S,Z_1,...,Z_k)                                      (2.1)
```

defined by

```text
P(S=1)=P(S=-1)=1/2,
(Z_l) conditionally iid given S,
E(Z_l|S)=rho S.                                      (2.2)
```

Equivalently, `E_l=SZ_l` are iid signs with mean `rho`, independent of
`S`.  This law is the `k`-marginal of one infinite exchangeable sequence.

For `N>=k`, independently of the original probability space choose an
ordered `k`-tuple `(J_1,...,J_k)` uniformly without replacement from
`[N]`.  Put

```text
Lambda_(N,k)=Law(G,Y_(J_1),...,Y_(J_k)).              (2.3)
```

It is exactly exchangeable in its last `k` coordinates.

### Theorem 2.1 (empirical BSC theorem)

For every `1<=k<=N`, with total variation normalized as the supremum over
events,

```text
d_TV(Lambda_(N,k),B_(rho,k))
 <=k(k-1)/(2N)+k sqrt(1-rho^2)/(2sqrt(N)).             (2.4)
```

In particular, for each fixed `k`,

```text
Lambda_(N,k)->B_(rho,k)              in total variation.    (2.5)
```

The same holds for `k=k_N` whenever `k_N=o(sqrt(N))`.

#### Proof

At a sample point of the original space put

```text
m_N=N^(-1)sum_(j<=N)Y_j.                              (2.6)
```

First sample indices `K_1,...,K_k` independently and uniformly from
`[N]`.  Conditional on the original sample point, the signs
`Y_(K_1),...,Y_(K_k)` are iid with common mean `m_N`.  The iid index sample
can be coupled to uniform sampling without replacement so that the two
samples agree unless the iid indices collide.  The collision probability
is at most

```text
sum_(1<=a<b<=k)P(K_a=K_b)=k(k-1)/(2N).                (2.7)
```

For two sign laws of means `m` and `m'`, total variation is
`|m-m'|/2`.  Couple, conditional on the original sample point, each of the
`k` iid signs of mean `m_N` to a sign of mean `rho G`.  A union bound gives
conditional mismatch probability at most

```text
(k/2)|m_N-rho G|.                                    (2.8)
```

After averaging, Proposition 1.1 and Cauchy--Schwarz give

```text
E|m_N-rho G|<=sqrt((1-rho^2)/N).                     (2.9)
```

Combining (2.7)--(2.9) proves (2.4).  QED.

### 2.1 What has and has not become exchangeable

Theorem 2.1 answers the finite-extendibility question sharply.  It uses
bounded signs, so there is no uniform-integrability loss of the kind that
occurs for hypergraph likelihood products.  It also identifies the unique
limit: the soft coefficient becomes ordinary binary-channel noise.

It does **not** give exchangeable pairwise-independent fair predictors.
Indeed, under `B_(rho,k)`,

```text
E Z_j=0,
E(SZ_j)=rho,
E(Z_jZ_l)=rho^2                    (j!=l).             (2.10)
```

The predictors share the marked secret and are correlated.  On passing to
the checks

```text
E_j=SZ_j,                                             (2.11)
```

one gets iid biased signs, but the marked defect has then become the
tautology `Z_j=SE_j`.  Thus a bounded finite-de-Finetti estimate for
pairwise-independent centered vertices has no nonzero higher vertex moment
left to attack.

There is a stronger conditional-kernel formulation.

### Proposition 2.2 (exact projective star from ordered graph replicas)

Let a limiting remote-row kernel be written

```text
lambda(dx,dy)=mu(dx) kappa_x(dy),                     (2.12)
```

let `P(y)` be a fixed sign statistic of one complete remote row, and assume
the full conditional response identity

```text
integral P(y) kappa_x(dy)=rho G(x)             a.e.   (2.13)
```

For every `N`, project the ordered shared-anchor relative product

```text
mu(dx) product_(j=1)^N kappa_x(dy^j)                  (2.14)
```

by `(x,y^1,...,y^N) |-> (G(x),P(y^1),...,P(y^N))`.
The resulting law is exactly `B_(rho,N)`, and these laws are projectively
consistent in `N`.

#### Proof

Conditional on `x`, the signs `P(y^j)` are independent and each has mean
`rho G(x)`.  A sign law is determined by its mean, and this mean depends on
`x` only through `G(x)`.  Hence, conditional on `G`, the projected signs are
iid with mean `rho G`, which is (2.2).  Deleting replicas in (2.14) proves
projective consistency.  QED.

If (2.12) is a weak limit of literal graph rows, the ordered-replica theorem
has the following safe finite-stage quantifiers.  For every fixed

```text
N, finite family F of cylinder tests, epsilon>0, L<infinity,  (2.15)
```

there are distinct sufficiently late graph stages `m_1,...,m_N` such that
all remote times occurring in the selected rows are mutually more than `L`
apart and every test in `F` is within `epsilon` of its value under
`B_(rho,N)`.  The stages are chosen in a declared ordered diagonal after
`N,F,epsilon,L` are fixed.  There is no assertion

```text
exists one stage sequence working uniformly for all N and all tests.    (2.16)
```

At the literal stage, the projected input is still the matched row
polynomial `P(T^(a_m)x,T^(b_m)x)`; (2.15) does not turn it into a translate
of one fixed one-coordinate observable.

There is also a selector-free asymptotic formulation from the weaker Gram
package alone.

### Proposition 2.3 (Ramsey BSC subsequence)

There is a subsequence `(j_l)` such that, for every fixed `k`, the joint
laws

```text
Law(G,Y_(j_(l_1)),...,Y_(j_(l_k)))                  (2.17)
```

converge to `B_(rho,k)` whenever
`l_1<...<l_k` and `l_1->infinity`.

#### Proof

The probability simplex of laws on `k+1` signs is compact.  Successively
color the `k`-subsets of the indices by finite `1/n`-nets for all `k,n` and
apply infinite Ramsey, followed by the usual diagonal thinning.  This
produces a coherent limiting marked sequence invariant under every
increasing injection of its unmarked coordinates.  A spreadable sequence
is exchangeable; the standard proof by finite random sampling is unchanged
when one extra marked variable is kept fixed.

Let `M` be the conditional mean of one exchangeable output given its de
Finetti directing sigma-algebra together with the marked variable.  Passing
(0.1) to the limit gives

```text
E M^2=rho^2,
E(GM)=rho,
E G^2=1.                                             (2.18)
```

Equality in Cauchy--Schwarz forces

```text
M=rho G                         almost surely.        (2.19)
```

Conditional on the directing data the outputs are iid signs, and by (2.19)
their conditional law depends only on `G`.  Hence the marked exchangeable law is
exactly `B_(rho,infinity)`, proving (2.17).  QED.

The quantitative Theorem 2.1 is sufficient for the boundary below;
Proposition 2.3 records that passing from averaged selectors to an actual
subsequence does not create a new exotic exchangeable law.

---

## 3. The one-dimensional Laurent tag

Return to the literal orbit representation (0.2).  Write

```text
G_t=U^tG,
Y_j(t)=G_(t+a_j)G_(t+b_j),
C_j(t)=G_tY_j(t).                                    (3.1)
```

For a Laurent polynomial over `F_2`,

```text
p(u)=sum_n p_n u^n,
```

with finite support, define its multiplicative cellular action by

```text
(Phi_p x)_t=product_(n:p_n=1)x_(t+n).                 (3.2)
```

Cancellation of squared signs gives

```text
Phi_p Phi_q=Phi_(pq).                                 (3.3)
```

For

```text
p_j=1+u^(a_j)+u^(b_j),                               (3.4)
```

one has `C_j=Phi_(p_j)G`.  Commutativity of the Laurent ring proves the
following origin-sensitive identity.

### Proposition 3.1 (exact Koszul compatibility)

For all `j,k` and all integer `t`,

```text
C_j(t)C_j(t+a_k)C_j(t+b_k)
 =C_k(t)C_k(t+a_j)C_k(t+b_j).                         (3.5)
```

#### Proof

Both sides are `Phi_(p_jp_k)G(t)` by (3.3).  QED.

This identity is much narrower than an arbitrary PI joining: the check
fields are commuting cellular derivatives of one potential.  But (3.5)
involves translated checks at the moving shifts `a_j,b_j,a_k,b_k`.  The BSC
extraction in Section 2 controls checks at one marked origin.  Applying it
inside (3.5) would require joint control of a growing family of new moving
shapes.  Stationarity gives each translated local law; it does not make
different translates conditionally independent or turn any `p_j` into a
fixed polynomial.

### 3.1 A translation-equivariant approximate cellular recurrence

Put `r_0=|rho|`, `sigma=sgn(rho)`, and for a sign configuration `x` define

```text
(D_N x)_t
 =sgn( N^(-1)sum_(j=1)^N sigma x_(t+a_j)x_(t+b_j)).  (3.6)
```

If (0.1) holds for the first `N` predictors, stationarity gives

```text
P((D_NG)_t!=G_t)<=(1-rho^2)/(N rho^2)                (3.7)
```

for every `t`.  Thus `D_N` is one translation-equivariant Boolean rule for
the chosen schedule.  It is not one rule independent of `N` and of the row
shapes.

Finite iteration can be audited without any independence assumption.  Put

```text
q_d=P((D_N^dG)_0!=G_0),             q_0=0.            (3.8)
```

### Proposition 3.2 (robust finite-depth iteration)

For every `d>=0`,

```text
q_(d+1)
 <=4(1-rho^2)/(N rho^2)+(8/|rho|)q_d,                (3.9)
```

and hence

```text
q_d<=4(1-rho^2)/(N rho^2)
       sum_(l=0)^(d-1)(8/|rho|)^l.                   (3.10)
```

#### Proof

Let

```text
A(x)=N^(-1)sum_(j<=N)sigma x_(a_j)x_(b_j).            (3.11)
```

If `sgn A(D_N^dG)!=G_0`, then either

```text
|A(G)-r_0G_0|>=r_0/2                                 (3.12)
```

or

```text
|A(D_N^dG)-A(G)|>=r_0/2.                              (3.13)
```

The probability of (3.12) is at most
`4(1-rho^2)/(N rho^2)` by (0.3).  A product at the pair
`(a_j,b_j)` can change only if at least one of its two input signs is
wrong.  Translation equivariance makes the error probability at either
input equal to `q_d`.  Therefore

```text
E|A(D_N^dG)-A(G)|<=4q_d.                              (3.14)
```

Markov's inequality bounds the probability of (3.13) by `8q_d/r_0`.
This proves (3.9), and iteration proves (3.10).  QED.

For each fixed depth, (3.10) becomes small if `N` is allowed to be large
enough.  It is not uniform in depth.  The elementary all-children union
bound is even worse, with branching `2N`; treating the decoder as a binary
tree of only `2^d` gates would be an incorrect loss of the `N` predictor
branches.

---

## 4. Exact finite cyclic-origin stress

The preceding identities have an exact realization at finitely many powers
of a mixing one-generator system.

Fix `N`.  Let

```text
F_0={0,a_1,b_1,...,a_N,b_N} subset Z                  (4.1)
```

be an oriented Sidon set.  The nonzero labels may be paired arbitrarily.
On the fair product cube over `F_0`, define

```text
d eta_(N,rho)/d nu
 =product_(j=1)^N(1+rho x_0x_(a_j)x_(b_j)).           (4.2)
```

For `|rho|<1` this is strictly positive.  Its integral is one: every
nonempty term in the expansion contains each remote variable belonging to
the selected set of pairs exactly once.  Conditional on `x_0`, the `N`
remote pairs are independent and

```text
E(x_(a_j)x_(b_j)|x_0)=rho x_0.                        (4.3)
```

Thus the induced law of

```text
(x_0,x_(a_1)x_(b_1),...,x_(a_N)x_(b_N))              (4.4)
```

is exactly `B_(rho,N)`, not merely a moment match.

### Proposition 4.1 (primitive Markov realization)

For every fixed `N` there is an `epsilon_N>0` such that, whenever

```text
0<|rho|<epsilon_N,                                   (4.5)
```

the law (4.2) is the exact `F_0`-marginal of one fair sign process whose
two-sided shift is a primitive finite-state Markov shift.  For every
`L<infinity`, the same `rho` is realized at the scaled set `LF_0`, whose
minimum gap can be made larger than `L`.

#### Proof

An oriented Sidon set has no two distinct multi-site subsets which are
integer translates of one another.  All singleton moments of (4.2) are
zero.  Hence (4.2) is translation-consistent in the sense of R-188.  It
converges to fair product as `rho->0`.  The local stationary extension
theorem R-188 therefore supplies `epsilon_N>0` and an exact primitive
finite-state Markov realization at `F_0`.

It remains to check that the gap can be enlarged without shrinking the
already chosen `rho`.  Take `L` independent copies `(X_k^(s))_(k in Z)`,
`0<=s<L`, of the realizing stationary process and interleave them:

```text
Z_(kL+s)=X_k^(s).                                     (4.6)
```

The one-step shift sends the tuple of streams to

```text
(X^(1),...,X^(L-1),shift(X^(0))),                     (4.7)
```

which has the same product law; hence `Z` is stationary.  Its `L`th power
is the product of `L` mixing Markov shifts, so it is mixing of all orders.
For each residue of the time parameters modulo `L`, this also implies that
the one-step shift is mixing of all orders.  Finally,

```text
(Z_(Ln))_(n in F_0)=(X_n^(0))_(n in F_0)             (4.8)
```

has exactly the target law.  If the original sign process is presented as
a one-step chain on a finite state alphabet, the interleaved process is an
order-`L` finite-state chain: its state is the last observed state from each
of the `L` streams.  The `L`th power of its state transition is the tensor
product of the original primitive transition matrix, so the resulting
presentation is primitive.  No deterministic phase coordinate is adjoined.
QED.

### 4.1 What the realization retains

For the process in Proposition 4.1:

* the BSC star (4.4) is exact;
* the decoder identities (0.3), (1.5), and (3.7) hold at every translate;
* every Laurent--Koszul identity (3.5) holds pointwise, including identities
  using times outside `F_0`;
* every finite iterate of the cellular rule exists and satisfies (3.10);
* the system is invertible and mixing of all orders;
* the selected finite gaps are arbitrarily large.

The parameter radius is only asserted for each fixed `N`.  R-188 gives no
lower bound on `epsilon_N`, so Proposition 4.1 does **not** realize a fixed
nonzero `rho` while `N->infinity`, and it does not guarantee an
amplification regime `N rho^2->infinity`.  The system, observable, Markov
range, and interleaving degree all vary.  This is precisely why the model is
a finite-origin stress rather than a counterexample.

---

## 5. Secret-sharing and tensor/hypergraph audits

### 5.1 Entropy incidence

In the exact star let

```text
h=h_2((1+rho)/2).                                     (5.1)
```

Then

```text
H(G,Y_1,...,Y_N)=log 2+Nh,
I(G;Y_1,...,Y_N)=log 2-H(G|Y_1,...,Y_N)<=log 2.       (5.2)
```

Repeated shares use linear conditional entropy but reveal at most the one
bit secret.  For the full remote pairs in (4.2), one further fair bit per
pair gives

```text
H((x_n)_(n in F_0))=log 2+N(log 2+h).                 (5.3)
```

Thus no entropy-incidence count exceeds the number of displayed sparse
sites.

This remains compatible with a zero-entropy reduction at the level of
scales.  For a superlacunary set with span `R_N` and `N=o(R_N)`, an entropy
cost `O(N)` is `o(R_N)`, exactly the allowance supplied by zero entropy on
the containing interval.  Proposition 4.1 itself has positive entropy and
is not a zero-entropy realization; the conclusion is only that the sparse
incidence estimate does not contradict zero entropy.  A successful entropy
argument would need a positive-density reuse of the shares or a uniform
compression back to bounded intervals.

### 5.2 Noisy-parity PI joining

The star has the explicit complete-row realization

```text
G fair;
conditional on G, (A_j,B_j) iid with
P(A_j=a,B_j=b|G=g)=1/4(1+rho gab).                    (5.4)
```

Every pair among `G,A_j,B_j` in one row is independent, and every proper
role marginal of the three-variable row is product, while

```text
E(GA_jB_j)=rho.                                      (5.5)
```

Rows are conditionally iid over the shared anchor.  This is the exact
noisy-parity PI stress, not merely the unrelated XOR observation.  It
passes every finite exchangeability and posterior-decoding conclusion of
Sections 1--2.  Its missing datum is precisely that all `A_j,B_j` are
powers of one fixed coordinate in one escaping `Z`-orbit.

### 5.3 Hard endpoint and tensor code

At `|rho|=1`, (0.3) says `Y_j=rho G` almost surely for every `j`; the check
noises are constants.  The BSC star degenerates to the hard parity code and
remains infinitely exchangeable.  Proposition 4.1 deliberately does not
include this singular endpoint.  Laurent binomial certificates can exclude
hard or near-hard defects when their certificate weight times
`1-|rho|` tends to zero, as audited in R-203.  Their weights are unbounded
for escaping row polynomials and give no fixed-soft conclusion.

The static all-depth hard tensor code likewise shows that face algebra,
proper marginals, and exact parity decoding are compatible.  Its failure
to be a rank-one off-diagonal limit is not repaired by replacing hard parity
with the soft BSC star.

### 5.4 Why hypergraph finite de Finetti does not close

R-214 constructs symmetric hypergraph likelihood variables whose fixed
top face defect is paid for by exploding one-vertex norms.  The present
marked-star geometry avoids that uniform-integrability loss: all variables
are signs, and Theorem 2.1 gives the exact bounded exchangeable completion.

What changes is the incidence structure.  `G` is one distinguished vertex
shared by every predictor.  The unmarked predictors have pair correlation
`rho^2`; after multiplying by the common mark they become iid noises and
lose the defect.  Therefore a theorem saying that a bounded exchangeable
pairwise-independent **unmarked** family has small centered `r`-moment does
not apply.  Distributing the anchor over hypergraph vertices returns to the
unbounded-density and one-orbit synchronization problems of R-214.

There is a sharper locality ledger.  For order three, write one noisy-parity
row as

```text
P(G=g,A_j=a,B_j=b)=2^(-3)(1+rho gab).                 (5.6)
```

The majority decoder in this note is exactly

```text
D_N=sgn(rho) sgn sum_(j<=N) A_jB_j.                  (5.7)
```

It first groups the two remote roles carrying the **same row label** `j`.
In contrast,

```text
Law(A_j|G)=Law(B_j|G)=fair,
E(Gh(A_j))=E(Gh(B_j))=0                              (5.8)
```

for every bounded one-role function `h`.  At general order `r`, every
proper subset of the `r-1` remote roles of one row is product and independent
of `G`; the signal occurs only in

```text
Y_e=product_(i=1)^(r-1)X_(e,i),
E(GY_e)=rho.                                         (5.9)
```

Suppose independent hypergraph edge copies are synchronized at a common
root, and a vertex receives from each incident edge only a proper subset of
that edge's remote roles.  Conditional factorization over the edge copies
and the proper-marginal identity show that the vertex's entire input
sigma-algebra is independent of `G`.  Therefore every bounded local vertex
decoder `H_v` satisfies

```text
E(GH_v)=0                                             (5.10)
```

exactly.  To use (5.7), one must either co-locate all `r-1` roles of each
edge at one vertex, or use a cross-vertex coalition decoder which matches
the roles by their common edge label.  Hence the BSC majority does not
supply the uniformly bounded **vertex-local** decoder missing in R-214;
it is a matched-edge coalition decoder.

---

## 6. The exact fixed-shape boundary

The empirical and Ramsey extractions do remove the selector at the level of
finite laws.  They do not remove it at the level at which twofold mixing is
used.

At a graph stage the predictor is

```text
Y_j=U^(a_j)G U^(b_j)G.                                (6.1)
```

The Boolean majority formula is independent of the numerical values of
`a_j,b_j`, but its inputs are row-dependent quadratic observables.  No
identity above represents them as

```text
Y_j=U^(s_j)H                                          (6.2)
```

for one fixed bounded `H`.  Formally, a quadratic monomial has a fixed
translate shape only when the internal differences `b_j-a_j` stabilize;
the separated bad rows have escaping internal differences.  On a
nonfree sign factor further accidental identities may occur, but none is
implied by (0.1), stationarity, exchangeability, or (3.5).

If (6.2) with one centered `H` and `|s_j|->infinity` were available, ordinary
twofold mixing would immediately give `E(GY_j)->0`, contradicting (0.1).
Thus a fixed-shape descent really would finish this branch.  It cannot be
inserted as a relabeling: proving it, or proving a bounded-weight Laurent
combination with the same effect, is exactly the new origin-sensitive
content still required.

Proposition 4.1 gives the finite no-go statement.  For any fixed number of
row shapes, all their universal Laurent syzygies, their exact BSC star law,
and arbitrarily large finite gaps coexist inside a mixing-of-all-orders
one-generator system.  Hence a valid descent must use infinitely many
escaping shapes in the same fixed `(T,G)`, with a conclusion uniform in the
shape coefficients.  Finite stationary consistency, finite exchangeable
extendibility, a fixed-depth cellular circuit, or a bounded list of Koszul
relations cannot supply it.

---

## 7. Quantifier audit

1. Equations (0.3)--(2.5) assume the exact Gram package (0.1).  An actual
   graph diagonal with errors uses (1.10); no limit is silently exchanged.
2. Theorem 2.1 averages over a selector independent of the dynamical
   system.  It does not call the selected `Y_j` translates of one fixed
   observable.
3. Proposition 2.2 thins row indices only after all finite sign laws have
   been placed in a Ramsey diagonal.  It gives ordinary finite-dimensional
   limits, not uniform convergence over growing `k`.
4. Negative `rho` is handled by `sgn(rho)` in the decoder.  Negative orbit
   times are allowed in all Laurent formulas.
5. The cellular iteration bound counts all `2N` possible child errors.  It
   does not replace the majority gate by a fictitious binary branch.
6. Proposition 4.1 first fixes `N` and `rho`, then enlarges the finite gap
   by interleaving.  It never fixes one system and lets its selected gaps
   tend to infinity.
7. The Markov stress is mixing of all orders, but is not used to infer the
   theorem for arbitrary systems.
8. Zero entropy, the hard endpoint, and fixed-soft full support are kept
   distinct.  No positive-entropy stress is presented as a zero-entropy
   obstruction.
9. The exact unresolved step is fixed-shape or bounded-weight Laurent
   descent uniform over an escaping schedule, not pairwise-independent
   joining classification and not finite exchangeability.
