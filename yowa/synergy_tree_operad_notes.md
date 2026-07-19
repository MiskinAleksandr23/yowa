# R-096: synergy trees, operadic iteration, and reverse secret sharing

## 0. Scope and verdict

Let `r=s+1>=3` be the least order at which mixing is assumed to fail, and
let `lambda` be a nonproduct separated off-diagonal cluster joining on
`X^(s+1)`.  Every proper marginal of `lambda` is then product.  This note
iterates the resulting pure top-Hoeffding Markov channel as an `s`-ary
operation.

There are three useful exact conclusions.

1. The depth-`k` broadcast channel is again pure top Hoeffding, now between
   one root and `s^k` leaves.  If `A:H_0^(tensor s)->H_0` is the original
   channel and `beta=||A||`, its norm is at most

   ```text
   beta^N_k,        N_k=1+s+...+s^(k-1).
   ```

   The positive root channels `P_k=A_k A_k^*` decrease strongly to an exact
   nonlinear fixed point `Q=A Q^(tensor s) A^*`.  The limit is the amount of
   root information visible in the remote tail of the infinite broadcast
   tree.

2. For a finite-state channel, either there is a deterministic autonomous
   perfect secret, or `beta<1` and all root--boundary information dies
   superexponentially.  Noisy parity and a genuine one-step erasure channel
   give exact formulas.  This is a finite-state theorem, not a theorem for
   an arbitrary finite-symbol stationary process.

3. In general standard spaces the dichotomy fails sharply.  An explicit
   equivariant pure-private channel over a Bernoulli shift has `||A||=1`
   with no norm-attaining vector and no deterministic common factor;
   ordinary powers of `P=AA^*` tend strongly to zero.  Nevertheless its
   synergy-tree limit `Q` is nonzero.  Thus a nonzero tree tail does not
   force an autonomous secret, an Ellis idempotent, or a compact factor.

There is also genuine information specific to off-diagonal origin.  Every
fixed operadic tree composition can be realized, using one independently
chosen far row at each internal vertex, as an ordinary pairwise-separated
off-diagonal limit with `1+s^k` sites.  The realization raises arity; it does
not lower it.  Sharing a single scale across a rectangular grid would give
an interchange/medial identity, but the required simultaneous weak limit is
exactly an uncontrolled higher-order correlation.  Independent nested
indices prove the tree realization and at the same time destroy the grid
identity.

All Hilbert spaces below are complex unless explicitly described by real
signs.  `H_0=L^2_0(X,mu)`, and `U f=f o T`.  Every assertion is unchanged
for negative original times; the signed-time audit is in Section 11.

## 1. The pure top-Hoeffding channel

Write the coordinates under `lambda` as

```text
(Z,Y_1,...,Y_s).
```

Disintegrate the remote variables over the root:

```text
lambda(dz,dy)=mu(dz) eta_z(dy),       y in X^s.          (1.1)
```

The remote marginal is `mu^s`.  Define the Markov operator

```text
bar A:L^2(mu^s)->L^2(mu),
bar A F(z)=int F(y) eta_z(dy).                             (1.2)
```

If `E` is a proper subset of `{1,...,s}`, then for bounded `h` and `f_i`,

```text
int h(z) product_(i in E) f_i(y_i) dlambda
 = int h dmu product_(i in E) int f_i dmu.                (1.3)
```

Indeed, the displayed integrand uses the proper coordinate set
`{Z} union {Y_i:i in E}`.  Consequently every proper marginal of
`eta_z` is `mu^E` for almost every `z`, and the product-space Hoeffding
decomposition gives

```text
bar A = expectation + A Pi_top,
A:H_0^(tensor s)->H_0,          ||A||<=1.                 (1.4)
```

In particular `A` kills a tensor as soon as one leg is constant.  Diagonal
invariance of `lambda` gives the exact intertwining relation

```text
A U^(tensor s)=U A.                                      (1.5)
```

Put

```text
C=A^*:H_0->H_0^(tensor s).                               (1.6)
```

Thus `Cf(y)=E[f(Z)|Y=y]`.  The image of every centered root observable is
in the full top Hoeffding component.  This is the operator form of perfect
privacy against every proper coalition; it does not say that the full
coalition decodes the root without noise.

## 2. Broadcast trees and exact norm recursion

Let the vertices of the rooted `s`-ary tree be finite words over
`{1,...,s}`.  Give the root law `mu`.  Conditional on a vertex value `x`,
draw its ordered children with law `eta_x`, independently at different
vertices given the current generation.

Every generation has product law.  This follows inductively from

```text
int eta_x(dy) mu(dx)=mu^s(dy).                            (2.1)
```

Let

```text
C_k:H_0->H_0^(tensor s^k)                                (2.2)
```

be conditional expectation of a centered root observable given generation
`k`; set `C_0=I`.  Conditional independence of the descendant subtrees gives
the exact recursion

```text
C_(k+1)=(C_k^(tensor s)) C.                              (2.3)
```

It follows at once that `C_k(H_0)` lies in the full top component over all
`s^k` leaves.  Hence the root is independent of every proper collection of
leaves.  Equivalently, the root--leaf law is itself a proper-product joining
of arity `1+s^k`.

Let

```text
A_k=C_k^*,
P_k=A_k A_k^*=C_k^*C_k,
N_0=0,       N_k=1+s+...+s^(k-1).                       (2.4)
```

Then

```text
||C_k||=||A_k|| <= ||A||^N_k,                            (2.5)
P_0=I,
P_(k+1)=A P_k^(tensor s) A^*.                            (2.6)
```

Here `P_k` acts on `H_0`, `P_k^(tensor s)` acts on
`H_0^(tensor s)`, `A^*:H_0->H_0^(tensor s)`, and
`A:H_0^(tensor s)->H_0`; thus (2.6) is type-correct.

The exponent in (2.5) is exact at the level of the recursive bound: if
`b_k=||C_k||`, then `b_(k+1)<=b_k^s||C||`.

The positive contractions `P_k` are decreasing in operator order.  Indeed
`P_1=AA^*<=I=P_0`.  If `0<=P_k<=P_(k-1)`, then
`P_k^(tensor s)<=P_(k-1)^(tensor s)` (expand the tensor-power difference
as a telescoping sum of tensors with one positive difference factor), and
the positive sandwich in (2.6) propagates the inequality.  The monotone
convergence theorem for bounded self-adjoint operators therefore gives

```text
P_k -> Q strongly,       0<=Q<=P<=I,                    (2.7)
Q=A Q^(tensor s) A^*.                                    (2.8)
```

The operator `Q` is on `H_0`, so the domains in (2.8) are the same as in
(2.6).  Strong convergence `P_k^(tensor s)->Q^(tensor s)` follows first on
elementary tensors by a finite telescoping expansion and then everywhere
by uniform boundedness.  Sandwiching by the fixed bounded maps `A^*` and
`A` proves (2.8).  All these operators commute with `U`.

## 3. Tail meaning of `Q` and ordinary Ellis powers

Construct the infinite tree by Kolmogorov consistency.  Let `G_k` be the
sigma-field generated by all vertices at levels at least `k`, and let

```text
G_infty=intersection_k G_k.                              (3.1)
```

The tree Markov property gives

```text
E[f(Z_root)|G_k]
 =E[f(Z_root)|generation k]
 =C_k f(Z_generation_k).                                 (3.2)
```

The reverse martingale theorem therefore produces

```text
D f=E[f(Z_root)|G_infty],
Q=D^*D,
<Qf,f>=||E[f(Z_root)|G_infty]||_2^2.                     (3.3)
```

Thus `Q!=0` means only that the root is correlated with the infinite remote
tail.  It does not say that a nonconstant root factor is determined by that
tail.

The ordinary powers of

```text
P=AA^*=C^*C                                               (3.4)
```

have a different and simpler limit.  Since `P` is a positive self-adjoint
Markov contraction, the spectral theorem gives

```text
P^n -> E_D strongly,                                     (3.5)
```

where `E_D` is the projection onto `Fix(P)`.  Equality in conditional
expectation shows

```text
Pf=f
 iff ||Cf||_2=||f||_2
 iff f(Z) is measurable with respect to (Y_1,...,Y_s).   (3.6)
```

The fixed functions form `L^2` of a `T`-invariant sigma-field `D`.  For
bounded functions this follows also from equality in the Markov
square inequality, and truncation gives the whole factor.  The factor is a
deterministic autonomous perfect secret: its decoder is a function of all
`s` product-distributed shares and it is independent of every proper
coalition.

This secret need not be compact.  Pointwise XOR of Bernoulli processes has
`P=I` and the secret factor is the whole Bernoulli shift.  Consequently a
nonzero idempotent in the powers of `P` is not a contradiction to mixing.
Also, because `Q<=P`,

```text
Fix(Q) subset Fix(P).                                    (3.7)
```

Thus the idempotent obtained from powers of `Q` can see only an already
deterministic one-step secret.  Section 7 gives `Q!=0` while both fixed
spaces in (3.7) are zero.

## 4. Finite-state dichotomy and information contraction

This section assumes that the root state space itself is finite, with
`mu(x)>0` for every state, and that `eta` is a kernel from that finite space
to its `s`-fold power.  It does not apply merely because a general
stationary process has a finite alphabet.

The number

```text
beta=||C||_(L^2_0(mu)->L^2_0(mu^s))                      (4.1)
```

is the maximal correlation of the root and the full coalition.  Finite
dimension gives the exact alternative

```text
beta=1  iff there are nonconstant f,g with f(Z)=g(Y) a.s.;
no deterministic common data  ==> beta<1.                (4.2)
```

Indeed, equality in the norm of conditional expectation is precisely
equality of the random variables.  Combining (4.2) with (2.5) proves
superexponential nonreconstruction whenever there is no deterministic
secret.

For a probability `nu<<mu`, the generation-`k` density satisfies

```text
d(nu eta^[k])/d(mu^(s^k))-1
 =C_k(dnu/dmu-1).                                        (4.3)
```

Hence

```text
chi2(nu eta^[k] || mu^(s^k))
 <= beta^(2N_k) chi2(nu||mu).                            (4.4)
```

Under the stationary tree law this yields the particularly clean bound

```text
I(Z_root ; generation k)
 <= chi2(joint || product)
 <= (|supp(mu)|-1) beta^(2N_k).                          (4.5)
```

The last constant follows by averaging
`||delta_x/mu-1||_2^2=1/mu(x)-1` against `mu(x)`.

There is also a standard one-step relative-entropy coefficient

```text
eta_K=sup_(nu!=mu)
 D(nu eta || mu^s)/D(nu||mu).                            (4.6)
```

For a finite kernel, `eta_K<1` exactly when there is no nonconstant common
data.  To see strictness, compactify the finite simplex.  Near `mu`, the
limsup in (4.6) is at most `beta^2<1`.  Equality at any other `nu` in the
log-sum data-processing inequality says that `dnu/dmu` is measurable from
the output, which is common data.  Conversely a decoded event gives
equality.  Tensorization of the KL contraction coefficient and the Markov
chain through successive generations give the weaker but sometimes useful
bound

```text
I(Z_root ; generation k) <= eta_K^k H(mu).               (4.7)
```

The top-Hoeffding estimate (4.5) is much sharper.  These conclusions remain
valid for a sitewise memoryless lift of the finite kernel, but not for an
arbitrary nonmemoryless finite-symbol joining.

## 5. Exact noisy parity

Take one-site signs with Haar law and

```text
P(Y=y|Z=x)=2^(-s)(1+rho x product_i y_i),
-1<=rho<=1.                                              (5.1)
```

All proper marginals are product.  The depth-`k` root--leaf law is exactly

```text
2^(-(1+s^k))
(1+rho^N_k x product_(|v|=k)y_v).                        (5.2)
```

This follows either by summing each internal sign or from the one-dimensional
version of (2.3).  Consequently

```text
||C_k||=|rho|^N_k,
P_k=rho^(2N_k) I_(H_0).                                  (5.3)
```

For the coordinatewise Bernoulli-process lift, write
`chi_F(x)=product_(n in F)x_n` for a nonempty finite Walsh set.  Then

```text
C chi_F=rho^|F| chi_F^(tensor s),
C_k chi_F=rho^(|F|N_k) chi_F^(tensor s^k),
P_k chi_F=rho^(2|F|N_k) chi_F.                           (5.4)
```

For `|rho|<1`, both the tree and ordinary powers lose every fixed
observable.  For `|rho|=1`, the coalition deterministically decodes parity,
`P=I`, and all tree norms are one.  The deterministic endpoint is a mixing
Bernoulli factor, not a compact factor.

## 6. A genuine one-step erasure test

Let one state be `x=(f,e)`, where `f` is a fair sign, `e` is an independent
Bernoulli variable with `P(e=1)=p`, and put

```text
h(x)=f e.                                                (6.1)
```

On one root and `s` children define the joint density relative to the
product law by

```text
w(x,y_1,...,y_s)=1+f(x) product_i h(y_i).                (6.2)
```

It is nonnegative, integrates to one, and every proper marginal is product.
Given the full coalition,

```text
E[f(Z)|Y]=product_i h(Y_i).                              (6.3)
```

Thus with probability `p^s` every child flag is one and the sign is decoded
exactly; otherwise the coalition learns nothing about `f`.  This is a
literal erasure posterior at depth one.

The centered channel is rank one:

```text
Cg=<g,f> product_i h,
||C||=p^(s/2),
P=p^s |f><f|.                                            (6.4)
```

Iteration is not an error-correcting amplifier.  Since
`E[h|f]=pf`, induction gives

```text
C_k f
 =p^(N_k-1) product_(|v|=k)h(Y_v),                       (6.5)
<P_k f,f>
 =p^(2(N_k-1)+s^k).                                      (6.6)
```

For every `p<1` this tends to zero.  The calculation also exposes why a
visible erasure flag is not free under self-composition: the flag itself
must be reconstructed down every descendant branch.

## 7. Norm one unattained with a nonzero tree tail

The following equivariant example is the main adversarial test.  It obeys
all abstract pure-channel identities above.

Let

```text
X={-1,1}^(Z times N_0),
mu=Haar product,
(Tx)_(n,j)=x_(n+1,j).                                    (7.1)
```

This is a Bernoulli mixing automorphism.  Fix

```text
rho_j=exp(-s^(-2j-2)),          0<rho_j<1.                (7.2)
```

Given a root `x`, generate `s` child states as follows.  The level-zero
child bits are fresh fair signs.  For every `(n,j)`, choose independently
fair `Y_(1,n,j+1),...,Y_(s-1,n,j+1)` and a noise sign `E_(n,j)` with mean
`rho_j`, and set

```text
Y_(s,n,j+1)
 =x_(n,j) E_(n,j) product_(a<s)Y_(a,n,j+1).              (7.3)
```

Every proper collection of child processes is Haar product and independent
of the root; after averaging the root, all `s` children are independent
Haar states.  The kernel commutes with the time shift.

For a finite Walsh set `F subset Z times N_0`, let `S F` raise every level
index by one.  Bayes' formula gives

```text
C chi_F
 =product_((n,j) in F)rho_j
   tensor_(a=1)^s chi_(S F),                             (7.4)
P chi_F
 =product_((n,j) in F)rho_j^2 chi_F.                     (7.5)
```

The Walsh characters are an orthonormal basis.  Therefore

```text
||C||=1, but the norm is not attained on H_0;
Fix(P)={0}, and P^m ->0 strongly on H_0.                  (7.6)
```

At tree depth `k`, put

```text
R_(j,k)=product_(t=0)^(k-1) rho_(j+t)^(s^t).             (7.7)
```

Then

```text
C_k chi_F
 =product_((n,j) in F)R_(j,k)
   tensor_(|v|=k) chi_(S^k F),                           (7.8)
P_k chi_F
 =product_((n,j) in F)R_(j,k)^2 chi_F.                   (7.9)
```

The limit is strictly positive:

```text
R_j=lim_k R_(j,k)
 =exp(-s^(-2j-2)/(1-1/s)) in (0,1).                     (7.10)
```

Consequently

```text
Q chi_F=product_((n,j) in F)R_j^2 chi_F !=0.             (7.11)
```

Nevertheless `Q` also has norm one without an eigenvalue one, and
`Q^m->0` strongly.  Thus the infinite tree tail contains a noisy observation
of every fixed level bit, but no nonconstant root event is determined by the
tail.  There is no autonomous deterministic secret and no nonzero Ellis
idempotent from either `P` or `Q`.

This example is an abstract equivariant proper-product joining.  It is not
claimed to be an off-diagonal power limit of one transformation.  Its role
is exact: any argument that uses only positivity, equivariance, top-Hoeffding
privacy, all tree recursions (2.3)--(2.8), and martingale tails cannot deduce
a deterministic or compact factor.

## 8. What off-diagonal origin really gives: nested tree realization

Return to the least-order cluster.  After a common time translation, a
subsequence, and one fixed permutation of roles, assume

```text
0=d_0(m)<d_1(m)<...<d_s(m),
min_(0<=i<j<=s)(d_j(m)-d_i(m))->infinity.                (8.1)
```

Choosing the earliest role as root loses no information: a nonproduct
joining with all proper marginals has a nonzero top interaction no matter
which coordinate is singled out.

For bounded functions define the finite row operation

```text
Phi_m(f_1,...,f_s)
 =product_(i=1)^s U^(d_i(m))f_i.                         (8.2)
```

Along the chosen joining subsequence,

```text
Phi_m(f_1,...,f_s) -> bar A(f_1 tensor ... tensor f_s)
weakly in L^2                                             (8.3)
```

for every fixed bounded tuple.  Define the operadic iterates

```text
bar A_[1]=bar A,
bar A_[k+1]=bar A (bar A_[k]^(tensor s)).                (8.4)
```

with the evident grouping of `s^k` leaves.  Its restriction from the full
top component to `H_0` is the operator `A_k=C_k^*`; constants and proper
Hoeffding terms give the product marginals.

### Nested realization theorem

For every fixed `k`, the root--leaf tree joining determined by `bar A_[k]` is
an ordinary off-diagonal cluster joining along a sequence of
`1+s^k` integer times whose pairwise differences tend to infinity.

**Proof.**  Assign a separate row index to every internal tree vertex.
For fixed indices, the leaf at path `(i_1,...,i_k)` is placed at the sum

```text
d_(i_1)(m_empty)
+d_(i_2)(m_(i_1))+...+d_(i_k)(m_(i_1,...,i_(k-1))).     (8.5)
```

Choose an ancestor index first.  With it fixed, send the indices in one
child subtree to infinity.  Weak convergence (8.3) may be tested against
the product of the bounded functions in all other, still fixed, subtrees.
Thus that subtree can be replaced by its `bar A_[k-1]` limit.  Repeat
sequentially over all subtrees, and finally send the ancestor index to
infinity.  This proves the required iterated-limit identity.

Convert the iterated limit into one ordinary diagonal sequence on a
countable generating algebra.  At each choice impose, in addition to the
finitely many correlation tolerances, the scale condition

```text
d_1(m_v) and every gap in the row at v
 >3 times the sum of all previously chosen row diameters + stage. (8.6)
```

Condition (8.1) makes this possible beyond every prescribed lower bound.
For two different leaves, inspect the last chosen vertex at which their
path sums differ.  Its nonzero offset or within-row gap dominates the sum
of every earlier contribution by (8.6).  Hence every two leaf times, and
every leaf time and the root time zero, differ by at least the stage.  This
proves pairwise separation.  Diagonalization over the generating algebra
identifies the whole cluster joining with the tree law; bounded
approximation then gives all measurable rectangles.  QED.

The theorem is a genuine extra closure property of off-diagonal origin.
It does not approach a two-point contradiction: the arity is
`1+s^k>=s+1=r`, and increases strictly for `k>1`.  If `A_k` decays, the
higher joining approaches product; if it survives, it is merely another
higher-order obstruction.

## 9. Rectangular interchange and the missing medial identity

There is a tempting stronger construction.  Use one common outer index
`m` and one common inner index `q` on an `s by s` array.  Finite Koopman
products satisfy the exact identity

```text
product_(i,j) U^(d_i(m)+d_j(q)) f_(ij)
 =Phi_m(Phi_q(row 1),...,Phi_q(row s))
 =Phi_q(Phi_m(column 1),...,Phi_m(column s)).            (9.1)
```

If the two limits in `(m,q)` could be interchanged, (9.1) would give the
medial/operadic interchange law

```text
bar A(bar A(row 1),...,bar A(row s))
 =bar A(bar A(column 1),...,bar A(column s)).            (9.2)
```

But with one common `q`, taking `q->infinity` asks for simultaneous
convergence of `s` weakly convergent translated row products.  It is an
`s^2`-site correlation, not a consequence of (8.3).  The proof of the
nested realization theorem avoids this problem by choosing independent
indices in the `s` subtrees.  Those independent indices destroy the exact
rectangular identity (9.1).  This is the precise nested-limit ledger: one
may retain rigorous convergence or retain exact grid interchange, but the
present hypotheses do not supply both.

Norm attainment does not repair the ledger.  If `P` has a fixed vector,
the limiting joining has a measurable perfect-secret decoder.  That decoder
is defined only `mu^s`-almost everywhere, whereas every finite remote graph
measure is singular with respect to `mu^s`; it cannot be inserted into
`Phi_m` with a representative-independent norm estimate.  Weak convergence
of the graph joinings gives convergence on fixed rectangles, not strong
convergence of an arbitrary measurable decoder along the moving graphs.

There is also an exact abstract countertest.  Let `G` be a finite nonabelian
group, let `X=G^Z` be its Bernoulli shift, and decode

```text
D(y_1,...,y_s)=y_1 y_2 ... y_s                          (9.3)
```

coordinatewise in the displayed order.  Haar inputs make every proper
coalition independent of `D`, the whole state is decoded, and `P=I`.
Nevertheless row and column iteration of `D` fail (9.2) with positive
probability because the group is nonabelian.  Thus positivity, equivariance,
perfect privacy, norm-one attainment, and all tree norms do not imply a
medial law.  Any medial conclusion must use the common-scale off-diagonal
grid origin and prove the missing simultaneous-limit statement.  This is
the interface with the separate grid/medial investigation; no such identity
is assumed here.

## 10. Why reverse broadcasting still does not yield twofold mixing

The positive channel

```text
P_k=A_k A_k^*                                            (10.1)
```

is the relative square of two roots over one common block of `s^k` leaves:

```text
<P_k f,g>=int C_k f(y) overline(C_k g(y)) dmu^(s^k)(y).  (10.2)
```

To realize (10.2) from two physical tree rows, their entire leaf blocks
must be identified.  Exact identification repeats `s^k` time sites and
violates pairwise separation.  Using two separated leaf blocks loses the
relative conditioning.  Matching them with a finite-partition density is
the full-row weighted construction of R-085/R-088, now at tree arity;
ordinary mixing does not delete that moving weight.

Likewise, `P^n` and its strong idempotent limit are invariant Markov
self-joinings, not weak limits of distant unweighted powers `U^(ell_m)`.
A mixing automorphism can have many nontrivial commuting Markov operators.
The noisy-parity, erasure, and shifted-level examples make the distinction
explicit.

Finite graph channels being deterministic does not force `||A||=1` in the
limit.  Their remote `L^2` spaces are singular graph spaces, while `A` acts
on `L^2(mu^s)`.  The pair case already gives the decisive warning: the
unitary graph operators `U^n` of a mixing transformation converge weakly to
zero on `H_0`.  More generally, on nonatomic standard spaces arbitrary
bistochastic kernels are weak limits of measure-preserving graph couplings,
so graph determinism alone preserves no norm.  What is special here is the
much narrower one-orbit power form, and Sections 8--9 record exactly what
has and has not been extracted from it.

## 11. Quantifier, sign, and indicator audit

1. **Arbitrary signed tuples.**  From any failed sequence, first pass to a
   subsequence with one fixed ordering of its `r` roles.  Subtract its
   earliest time from every coordinate.  Invariance of `mu` leaves the
   correlation unchanged, all remaining offsets are nonnegative, and
   (8.1) follows.  Thus no assumption that the original times themselves
   tend to `+infinity` is made.

2. **Least failed order.**  Proper-product marginals of `lambda` use mixing
   at every order below `r`; this is legitimate only after choosing a least
   failed order.  The construction is uniform in `s=r-1` and is not an
   induction from the triple case.

3. **Ordinary limits.**  The nested proof first establishes iterated limits
   but then makes an explicit diagonal choice satisfying the first `j`
   correlation tests and separation threshold `j`.  Its conclusion is an
   ordinary sequence, not a Cesaro, density-one, or subnet-only statement.

4. **Indicators and all measurable sets.**  Every displayed joining
   identity is first proved for bounded simple tensors.  On a fixed joining,
   monotone-class extension gives all bounded measurable functions.  For
   the final moving-time correlations, replacing indicators `1_A` by
   `1_B` changes an intersection probability by at most `mu(A triangle B)`,
   independently of every time.  Summing over coordinates gives the
   required uniform extension to arbitrary measurable rectangles.

5. **No hidden finite-state assumption.**  Section 4 is explicitly a
   special theorem used to test the mechanism.  Section 7 shows why its
   compactness argument cannot be transferred to a general standard
   probability space or to an arbitrary finite-symbol process.

6. **Exact remaining compatibility.**  The tree closure property raises
   arity.  Reverse squaring repeats or weights every leaf.  The common-grid
   route requires simultaneous convergence of several weak rows.  Proving
   that convergence, or an equivalent unweighted two-root realization,
   would be an order-reduction theorem of the same unresolved strength; it
   has not been smuggled into the argument.

## 12. Registry verdict

The strongest surviving lemma is the nested realization theorem: every
fixed synergy-tree iterate of an actual least-order off-diagonal limit is
itself an ordinary separated off-diagonal limit.  Finite-state channels
without a deterministic secret die superexponentially, but general standard
channels need not: the shifted-level Bernoulli example has norm one
unattained, zero ordinary Ellis limit, and a nonzero operadic tail.

The precise unresolved step is not abstract tail reconstruction.  It is a
common-scale compatibility statement strong enough either to interchange
the rectangular limits in (9.1) or to realize a positive relative square
without repeating/weighting the full leaf block.  The nonabelian perfect
secret and shifted-level noisy-secret examples satisfy all abstract channel
and tree identities while defeating, respectively, mediality and
tail-to-idempotent promotion.  Any reopening of this route must derive a new
identity from the one-orbit common-grid provenance itself.
