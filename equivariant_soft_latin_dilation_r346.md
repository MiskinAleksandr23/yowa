# R-346 — Equivariant soft-to-Latin dilation and the local-channel boundary

## 1. Question and scope

Let `r>=3`, let `T` be a mixing automorphism, and let

```
lambda in C_r(T)
```

be an ordinary pairwise-separated off-diagonal cluster with every proper
marginal equal to the corresponding product marginal.  This note audits a
specific possible order-lowering mechanism: enlarge the coordinates by
independent mixing noise and/or synchronous tensor powers, apply fixed local
maps at the `r` roles, and try to turn a soft nonproduct cluster into a hard
full-Latin cluster (each coordinate is a measurable function of all the
others).

The conclusions are:

1. all operations in that list are exactly tensor-product Markov channels on
   the limiting joining;
2. finite full-support laws cannot be made exactly full-Latin by such a
   channel;
3. the obstruction persists under arbitrary tensor powers and weak limits
   for the full-support noisy-parity proper-product laws, by maximal
   correlation;
4. even the licensed one-anchor conditional replica star retains a soft cut
   of maximal correlation `|rho|`, although its anchor cut hardens to one;
5. a product of stars anchored at *all* roles removes this particular cut
   obstruction.  Thus the all-anchor construction is a genuinely different
   surviving target, not something excluded here.

No claim is made that noisy parity is itself an off-diagonal cluster of a
mixing `Z`-automorphism.  It is used to falsify any proposed dilation theorem
whose input consists only of proper-product marginals, tensor/replica
identities, and local channels.  A successful theorem must use additional
ordinary graph-origin compatibility.

## 2. Graph-origin operations that really are local channels

Write an off-diagonal row as

```
lambda_m = Law_mu(T^(n_0(m))x,...,T^(n_(r-1)(m))x),
```

where all pairwise differences tend to infinity, and suppose
`lambda_m -> lambda` on rectangles.

### Proposition 2.1 (synchronous products)

For every fixed `N`, the same row for `T^xN` converges, after grouping by
roles, to `lambda^xN`.  Consequently, fixed role maps

```
phi_i : X^N -> Z_i
```

produce the local deterministic image

```
(phi_0 x ... x phi_(r-1))_*(lambda^xN).
```

#### Proof

Before regrouping, the `N` tracks are independent and each has row law
`lambda_m`.  Hence the full law is literally `lambda_m^xN`.  Convergence on
finite unions of rectangles gives `lambda_m^xN -> lambda^xN`.  Applying a
fixed measurable map is justified first for finite measurable partitions;
arbitrary standard Borel targets follow by the usual finite-partition
approximation.  There is no moving representative or moving map.  QED.

### Proposition 2.2 (independent all-order mixing noise)

Let `(W,nu,R)` be mixing of order `r` and independent of `(X,mu,T)`.  Along
the same tuple, every cluster of `(T x R)` is

```
lambda(dx_0,...,dx_(r-1)) product_i nu(dw_i).
```

If role `i` applies a fixed measurable map `phi_i(x_i,w_i)`, the output law
is

```
lambda (K_0 x ... x K_(r-1)),
K_i(x_i,C)=nu{w:phi_i(x_i,w) in C}.
```

In particular, a Bernoulli auxiliary system licenses arbitrary standard
Borel local Markov kernels, but it licenses no correlated conditional lift.

#### Proof

At finite stage the `T` row and `R` row are independent.  The former tends
to `lambda`; order-`r` mixing makes the latter tend to `nu^r`.  Products of
the two limiting rectangle probabilities determine the stated limit.
Disintegration of the fixed coordinate map gives `K_i`.  QED.

### Corollary 2.3 (where a correlated Latin extension would have to come
from)

Suppose a proposed extension `Q(dz_0,...,dz_(r-1))` of `lambda` has, given
the old coordinates, a conditional law which is not a product of kernels
depending on the respective old coordinates.  Then `Q` cannot be obtained
by adjoining an independent order-`r` mixing auxiliary system and taking
fixed role factors.  An auxiliary mixing system which itself supplies a
nonproduct separated `r`-cluster merely imports another instance of the
multiple-mixing problem; it is not free independent randomness.

This distinguishes three notions which must not be conflated:

* a correlated Latin extension of a finite tensor;
* a coordinatewise stochastic lift, whose conditional law is a product of
  role kernels;
* a local factor, which goes in the opposite direction and is a
  tensor-product channel applied to the given law.

Only the latter two are licensed by Propositions 2.1--2.2.

## 3. Exact full-support obstruction

### Proposition 3.1

Let `P` be a probability law on a finite product `A_0 x ... x A_(r-1)` with
strictly positive density relative to the product of its marginals.  For a
fixed `N`, let `K_i` be arbitrary Markov kernels from `A_i^N` to a standard
probability space `(Z_i,nu_i)`, where `nu_i` is the corresponding output
marginal.  Then

```
Q=P^xN (K_0 x ... x K_(r-1))
```

is equivalent to `nu_0 x ... x nu_(r-1)`.  Hence `Q` cannot be supported on
a nontrivial full-Latin graph.

#### Proof

Put `P_0=product_i P_i`.  Finiteness and strict positivity give constants
`0<c_N<=C_N<infinity` such that

```
c_N P_0^xN <= P^xN <= C_N P_0^xN.
```

Applying the positive Markov kernel `K_0 x ... x K_(r-1)` gives

```
c_N product_i nu_i <= Q <= C_N product_i nu_i.
```

Thus the measures are equivalent.  If `Z_i` is a nonconstant measurable
function of `Z_-i`, its graph has product measure strictly below one
(zero for a nonatomic `nu_i`; in the atomic case its complement has
positive product measure whenever `nu_i` is nontrivial).  Equivalence
precludes full mass on that graph.  QED.

The lower constant can decay exponentially with `N`; therefore this
argument alone does not control a limit of moving tensor-power encoders.
The next section supplies a uniform obstruction for the canonical soft
proper-product stress.

## 4. Noisy parity and maximal correlation

For `0<|rho|<1`, let `P_rho` be the law on fair signs
`(X_0,...,X_(r-1))` with density

```
dP_rho/d(u^r) = 1 + rho product_i X_i.                 (4.1)
```

Every proper marginal is fair product and the law has full support.

For random variables `U,V`, write

```
beta(U,V)=sup |E f(U)g(V)|,
```

where `Ef=Eg=0` and `||f||_2=||g||_2=1`.  We use three elementary facts:

* data processing: `beta(phi(U),psi(V))<=beta(U,V)`, also for stochastic
  maps;
* tensorization: `beta((U_k)_k,(V_k)_k)=sup_k beta(U_k,V_k)` for independent
  pairs;
* if a nonconstant `Z` is measurable with respect to `W`, then
  `beta(Z,W)=1`.

For completeness, tensorization follows by writing the conditional
expectation operator on a product as a tensor product and decomposing the
centered tensor space according to nonempty active coordinate sets.  Its
largest centered singular value is the largest one-factor centered
singular value.  Data processing is contraction of conditional expectation.

### Lemma 4.1

For every role `i`,

```
beta(X_i,X_-i)=|rho|                                      (4.2)
```

under `P_rho`.

#### Proof

The centered space of the fair sign `X_i` is one-dimensional, spanned by
`X_i`.  Directly from (4.1),

```
E(X_i | X_-i)=rho product_(j!=i) X_j.
```

The norm of this conditional expectation is `|rho|`.  QED.

### Theorem 4.2 (no asymptotic local Latinization of tensor powers)

For arbitrary `N`, arbitrary rolewise stochastic maps

```
K_(i,N): {+-1}^N -> Z_i,
```

and output law

```
Q_N=P_rho^xN (K_(0,N) x ... x K_((r-1),N)),
```

one has for every `i`

```
beta_QN(Z_i,Z_-i)<=|rho|.                                (4.3)
```

If the output marginals are fixed and `Q_N` converges on all measurable
rectangles to `Q`, then the same inequality holds for `Q`.  In particular,
`Q` cannot be a nontrivial full-Latin joining.

#### Proof

Across the cut `i|-i`, Lemma 4.1 and tensorization give maximal correlation
`|rho|` for `P_rho^xN`.  Apply data processing.  For a limiting joining,
the integral of every fixed bounded pair `f(z_i)g(z_-i)` is the limit of
the corresponding integrals (first for simple functions, then in `L2`).
Every normalized centered pair is therefore bounded by `|rho|`; taking the
supremum gives (4.3) for `Q`.  A full-Latin joining has
`Z_i in sigma(Z_-i)` for every `i`; choosing any nonconstant centered
indicator in `sigma(Z_i)` gives maximal correlation one, a contradiction.
QED.

This theorem allows `N`-dependent alphabets internally, arbitrary local
randomness, and arbitrary nonlinear encoders.  The fixed-output-marginal
condition is exactly what is needed to discuss convergence to one joining;
it is not a quantitative mixing assumption.

## 5. The one-anchor conditional replica star

The genuine conditional replica operation is stronger than an iid tensor
power.  Fix an anchor role `a`.  For `N>=1`, define the noisy-parity star
`S_(a,N)` on a fair anchor `A` and remote blocks
`Y_j=(Y_j^1,...,Y_j^N)`, `j!=a`, by

```
dS_(a,N)/d(u^(1+(r-1)N))
  = product_(k=1)^N (1+rho A product_(j!=a)Y_j^k).        (5.1)
```

This is exactly `N` conditionally independent remote rows over the same
anchor.  In the abstract graph-cluster hierarchy such a star is licensed
at arity `1+(r-1)N` by an iterated separated-scale diagonal argument.  It
does **not** thereby become a fixed-`r` cluster after grouping blocks into
roles; that regrouping is an additional provenance question.

Deleting any one remote role from (5.1) leaves a full product law, even
with the anchor.  Deleting the anchor gives the remote density

```
1/2 [product_k(1+rho H_k)+product_k(1-rho H_k)],
H_k=product_(j!=a)Y_j^k,                                 (5.2)
```

which is nonproduct as soon as `N>=2` and `rho!=0` (for example
`E H_1H_2=rho^2`).  This is the exact bad proper face in naive reblocking.

### Proposition 5.1 (the remote soft cut does not harden)

For every remote role `j!=a`,

```
beta(Y_j ; A,(Y_l)_(l!=a,j))=|rho|.                      (5.3)
```

Consequently, arbitrary local stochastic processing of the `r` role
blocks of `S_(a,N)`, uniformly in `N`, cannot converge to a nontrivial
full-Latin joining.

#### Proof

Given the complementary variables, put

```
V_k=A product_(l!=a,j)Y_l^k.
```

The `V_k` are iid fair signs, and the joint law of `(Y_j^k,V_k)` is the
binary symmetric pair with correlation `rho`.  Moreover the conditional
law of `Y_j` given the whole complement depends only on `V=(V_k)_k` and is
the product of these binary symmetric channels.  Thus the conditional
expectation operator is, up to irrelevant independent complement
coordinates, the `N`-fold tensor power of the one-bit operator.  Its
largest centered singular value is `|rho|`.  Data processing and the limit
argument from Theorem 4.2 finish the proof.  QED.

### Proposition 5.2 (the anchor cut really does harden)

Let `H_k=product_(j!=a)Y_j^k` and `alpha=arctanh(rho)` (change all signs if
`rho<0`).  Then

```
E(A | H_1,...,H_N)=tanh(alpha sum_k H_k),

beta(A;(Y_j)_(j!=a))^2
  =E[tanh^2(alpha sum_k H_k)] -> 1.                      (5.4)
```

#### Proof

Conditional on `A`, the `H_k` are iid signs with mean `rho A`; Bayes'
formula gives the displayed posterior.  The law of large numbers makes
its absolute value tend to one, and bounded convergence proves (5.4).
Since the centered anchor space is one-dimensional, the posterior norm is
the maximal correlation.  QED.

Thus a one-anchor star has one hardening cut and `r-1` permanently soft
cuts.  Treating recovery of the anchor as recovery of every role is an
invalid induction step.

## 6. Exact boundary: stars anchored at every role

Take independent copies of `S_(a,N)` for all `a=0,...,r-1` and form
superrole `j` from its anchor in the `a=j` star together with its remote
block in every `a!=j` star.  Across the cut `j|-j`, independent-product
tensorization gives

```
beta(superrole_j ; all other superroles)
 =max(beta_N,|rho|)=beta_N ->1,                          (6.1)
```

where `beta_N` is the quantity in (5.4).  Hence the maximal-correlation
obstruction of Proposition 5.1 disappears simultaneously at all cuts.

On the other hand, deleting superrole `j` leaves, inside the star anchored
at `j`, exactly the nonproduct remote face (5.2).  Every other star becomes
product after that deletion.  Therefore the unprocessed all-anchor law is
not proper-product at fixed arity.

Equation (6.1) is important: one must not cite this note as an impossibility
proof for all symmetric replica constructions.  The precise surviving
question is whether fixed local encoders (or an origin-licensed wiring)
can simultaneously

1. remove the `r` deleted-anchor faces;
2. retain the near-unit recoverability across every cut;
3. equalize the role probability spaces and make every division exact;
4. remain an ordinary fixed-`r` separated graph cluster rather than only a
   higher-arity conditional star or a weighted/conditioned coupling.

This all-anchor problem is separated into its own registry branch.

## 7. Classification and adversarial audit

* The exact finite and asymptotic no-go theorems above are weaker than the
  multiple-mixing conjecture.  They eliminate a broad universal local
  dilation but do not use every identity peculiar to off-diagonal limits.
* Full support, proper-product marginals, tensor powers, independent noise,
  and one-anchor conditional replication are insufficient to force a hard
  Latin factor.
* A correlated finite Latin cover, even if it exists combinatorially, is
  not automatically a coordinatewise lift and is not automatically an
  off-diagonal graph cluster.
* Ordinary convergence is used throughout.  No Cesaro, density-one,
  subsequence-only, or rate-of-mixing conclusion is substituted for it.
* Negative times cause no change: Propositions 2.1--2.2 use only the given
  pairwise-separated row and invertibility.
* The noisy-parity laws are abstract/mixing Bernoulli joining stresses, not
  claimed realizable as bad clusters of a single mixing `Z`-automorphism.

The branch is complete at the local-channel boundary and remains open only
through genuinely origin-sensitive correlated wiring, most concretely the
all-anchor construction in Section 6.
