# R-253 — Zero-entropy response posteriors and the complete-slab boundary

## 0. Verdict

Let `r=s+1>=3`, let `(X,mu,T)` be a nontrivial mixing probability
automorphism with `h(T)=0`, and let

```text
eta(dx,dy)=mu(dx) kappa_x(dy),       y in X^s,
nu=mu^s.                                                     (0.1)
```

Assume that every proper coordinate marginal of `eta` is product and that
the response map `x |-> kappa_x` generates the whole source algebra.  In
the intended application `eta` is an off-diagonal cluster and its finite
conditionally iid replicas are the actual ordered R-235 stars.

There are three different statements here, and they must not be merged.

1. **One-row decoding is not an entropy-rate conclusion.**  The relative
   posterior square, every finite R-235 star, and every finite joining in
   sight have entropy zero automatically.  Thus relative KS entropy gives
   the identity `0=0`.  The posterior-square proof in R-231 works for BEC
   and BSC because it has an additional iid Bernoulli noise process,
   independent of the zero-entropy posterior pair, together with a
   pointwise channel identity.  A general response kernel has neither
   datum.
2. **Infinite forward replicas do decode, but this is a different
   multiplicative domain.**  Conditional empirical measures of countably
   many R-235 arms converge to `kappa_X`.  Response minimality therefore
   makes `X` measurable from the infinite star.  No finite replica number,
   and in particular no single row, follows from this.  Multiplicative
   domains need not commute with the countable-replica limit.
3. **The all-depth complete-slab boundary does not repair the gap.**  Let
   `C_d` be the target-to-remote cochannel for the depth-`d` slab joining
   and put `P_d=C_d^*C_d` on the target slab.  The genuine R-235
   forward and adjoint face identities give

   ```text
   P_d J_d=J_d P_(d-1).                                      (0.2)
   ```

   Hence the conditional variance of every persistent base observable is
   exactly constant through all depths.  In the zero-face inverse limit,

   ```text
   P_infty iota_0 f=iota_0 P_0 f.                            (0.3)
   ```

   Consequently the `r-1` complete infinite outer slabs determine the
   missing infinite slab **if and only if** the one-line reverse posterior
   was already Dirac.  The apparent infinite branching supplies no fresh
   posterior observations of a persistent cell.

There is an exact abstract soft stress.  Starting from any stationary
response-minimal proper-product joining `eta` on this same system, for
`0<c<1` put

```text
eta_c=c(mu tensor nu)+(1-c)eta.                              (0.4)
```

Then `eta_c` is stationary, zero entropy, proper-product and
response-minimal, while

```text
kappa_x^c=c nu+(1-c)kappa_x,
pi_y^c=c mu+(1-c)pi_y,                                      (0.5)
MD(Q_c)=C1.                                                  (0.6)
```

Thus its reverse posterior is non-Dirac, although every finite abstract
conditional-replica joining has zero entropy and the infinite replica tail
recovers `X`.  This construction is deliberately **not** claimed to retain
the unweighted same-row graph provenance of `eta`; convexifying a weak
graph limit does not convexify the individual graph maps.  It is therefore
a countermodel to the entropy, relative-joining and abstract-replica
inference, not a counterexample to multiple mixing.

There is no honest unconditional `c=0`, ergodic, mixing-zero-entropy
proper-product soft self-joining constructed here.  Producing one already
enters the zero-entropy PID problem.  Under actual cyclic provenance, the
assertion that the base posterior is Dirac remains precisely the missing
origin-sensitive multiplicative-domain assertion isolated in R-124 and
R-243.  R-253 sharpens that boundary: neither zero entropy, posterior
squaring, infinite forward replicas, nor the complete-slab inverse limit
proves it.

## 1. Setup and the three kernels

Let

```text
q=mu tensor nu,          nu=mu^s.                            (1.1)
```

Disintegrate `eta` in both directions:

```text
eta(dx,dy)=mu(dx)kappa_x(dy)=nu(dy)pi_y(dx).          (1.2)
```

The forward Markov operator and its adjoint are

```text
Q:L2(nu)->L2(mu),       Qg(x)=int g(y)dkappa_x(y),
Q* f(y)=int f(x)dpi_y(x).                             (1.3)
```

The target round trip is

```text
P=QQ*:L2(mu)->L2(mu).                                 (1.4)
```

For every `f in L2(mu)`, conditional variance gives

```text
<f,(I-P)f>
 =int Var_(pi_y)(f)dnu(y)
 =||f||_2^2-||Q*f||_2^2.                              (1.5)
```

Therefore the following are equivalent.

```text
pi_y is Dirac for nu-a.e. y;
X is measurable from Y under eta;
Q* is an isometry;
P=I.                                                  (1.6)
```

If these conditions hold and `D(Y)=X`, then for every bounded `f`, the
remote function `f o D` is in `MD(Q)` and is carried by `Q` to `f`.
Conversely, a full source copy in `MD(Q)` gives such a decoder.  This is
the full-common-factor version of R-124 Proposition 1.1.  A merely
nontrivial multiplicative domain gives only a nontrivial factor of `X`,
not necessarily the whole source.  Response minimality says instead

```text
sigma(x |-> kappa_x)=B(X).                             (1.7)
```

It is an identifiability assertion about the law-valued parameter.  It is
not any of the equivalent one-sample assertions in (1.6).

## 2. The posterior square has zero entropy for free

The relatively independent posterior square is

```text
theta(dx,dx',dy)
 =nu(dy)pi_y(dx)pi_y(dx').                             (2.1)
```

It is stationary under `T x T x T^(times s)`.  Every coordinate marginal
is a copy of a factor of a finite Cartesian power of `T`.  Consequently

```text
h_theta(T x T x T^(times s))
 <=(s+2)h_mu(T)=0.                                    (2.2)
```

The same finite-block inequality gives zero entropy to `eta`, to every
finite conditional-replica joining

```text
eta^[N](dx,dy^1,...,dy^N)
 =mu(dx) product_(j=1)^N kappa_x(dy^j),               (2.3)
```

and to every finite R-235 grid law.  In particular,

```text
h_eta(X|Y)=h_eta(X,Y)-h_nu(Y)=0.                       (2.4)
```

Equation (2.4) is not a pointwise conditional-entropy statement.  Even
the product joining of two nontrivial zero-entropy systems has conditional
entropy rate zero and posterior `mu`.  More quantitatively, for finite
partitions `alpha,beta`,

```text
H(alpha^[0,n) | beta^Z)=o(n)                          (2.5)
```

is compatible with `H(alpha_0|beta^Z)>0`.  Sublinear uncertainty may be
stored globally and cannot be divided by `n` and then promoted back to a
one-sample inverse.

Thus posterior squaring supplies the correct criterion

```text
theta{x=x'}=1                                         (2.6)
```

for a Dirac posterior, but entropy zero supplies no reason for (2.6).

## 3. The exact extra input in the R-231 proof

For visible erasure, R-231 places the posterior pair `(X,X')` beside one
iid mask `M`.  The pair has entropy zero.  Bernoulli--zero-entropy
disjointness therefore makes the full process `M` independent of
`(X,X')`.  At every retained site the common output gives

```text
1_{M_0=1}1_{X_0!=X'_0}=0.                             (3.1)
```

Independence turns (3.1) into

```text
p P(X_0!=X'_0)=0,                                     (3.2)
```

and stationarity gives equality of the paths.

For BSC signs, the analogous extra objects are

```text
E=YX,        E'=YX'=D E,        D=XX'.                (3.3)
```

Here `E` is iid, independent of the zero-entropy process `D`, and its
nonzero mean gives

```text
E E'_0=E E_0=(E E_0)E D_0.                           (3.4)
```

Thus `D_0=1` almost surely.

A general stationary kernel `kappa_x` has no canonical iid mask or noise
coordinate, no equality such as (3.1), and no multiplicative identity such
as (3.3).  Introducing an external iid selector only proves that the
selector is independent of the zero-entropy array.  It does not make one
selected response sample equal to its anchor.  Calling the randomness in a
disintegration "channel noise" does not make it Bernoulli or independent
of the posterior square.

This is also why relative entropy does not repair the argument.  Every
finite block may have a positive Bayesian information gain, but its
specific rate is zero by (2.2).  Equality in an entropy-rate inequality is
automatic for all zero-entropy inputs and has no finite-block equality
case to apply.

## 4. Infinite forward replicas: exact recovery and exact limitation

Let `(Y^j)_(j>=1)` be conditionally iid given `X`, with common law
`kappa_X`.  On a countable bounded measure-determining family
`(psi_l)`, the conditional strong law gives simultaneously

```text
1/N sum_(j<=N)psi_l(Y^j)
   ->int psi_l d kappa_X.                              (4.1)
```

Therefore the empirical measures converge weakly to `kappa_X`, and the
exchangeable tail is

```text
sigma(kappa_X).                                       (4.2)
```

Under response minimality (1.7),

```text
Law(X | sigma(Y^j:j>=1))=delta_X.                     (4.3)
```

This is exactly the infinite-star conclusion of R-235.  It uses no entropy
hypothesis.  For a bounded test `psi`, its finite quantitative form is

```text
||N^(-1)sum_j psi(Y^j)-Qpsi(X)||_2^2
 =N^(-1)int Var_(kappa_x)(psi)dmu(x).                 (4.4)
```

Nothing in (4.1)--(4.4) says that `Law(X|Y^1)` is Dirac.  In operator
language, if

```text
Q_N:L2(nu^N)->L2(mu)                                  (4.5)
```

is the `N`-replica Markov map, response minimality says that the increasing
union of the ranges of the adjoints eventually generates `L2(mu)` in the
infinite-tail sense.  It does not say `Q_1Q_1*=I`.  Finite tensor powers of
a strict channel can remain strict while the countable product experiment
identifies its parameter perfectly.

The distinction survives physical realization.  R-235 selects, for each
fixed `N`, honest pairwise separated graph rows whose empirical statistic
approximates (4.4).  The value of `N` is fixed before the graph scales are
selected.  There is no one fixed finite row which contains the infinite
exchangeable tail.

## 5. The complete-slab no-hardening theorem

We now use the genuine R-109/R-235 hierarchy rather than an abstract star.
Let `eta_d` be the depth-`d` law on `X^([r]^d)`, with `eta_0=mu`.  View
`eta_(d+1)` as a joining of its `r` complete outer slabs.  Choose slab zero
as target.  Every proper slab family is product, so the remote `s`-tuple
has law `eta_d^s`.

Let

```text
C_d:L2(eta_d)->L2(eta_d^s),
C_d f=E[f(target slab)|remote slabs],                 (5.1)
```

where the right side denotes the corresponding `L2` conditional
expectation after the usual identification.  Put

```text
A_d=C_d*,          P_d=A_d C_d=C_d* C_d.             (5.2)
```

For `f in L2(eta_d)`,

```text
<f,(I-P_d)f>
 =E Var(f(target slab)|remote slabs).                 (5.3)
```

Thus the missing target slab is determined by the other complete slabs if
and only if `P_d=I`.

Let `J_d:L2(eta_(d-1))->L2(eta_d)` be pullback from the persistent
role-zero coordinate face.  R-235's full forward and adjoint response
identities are

```text
C_d J_d=J_d^(tensor s) C_(d-1),
A_d J_d^(tensor s)=J_d A_(d-1).                      (5.4)
```

### Theorem 5.1 (persistent posterior variance is exactly conserved)

For every `d>=1`,

```text
P_d J_d=J_d P_(d-1).                                  (5.5)
```

Consequently, if `J_[d:1]=J_d...J_1`, then for every `f in L2(mu)`,

```text
||C_d J_[d:1]f||_2=||C_0 f||_2,
<J_[d:1]f,(I-P_d)J_[d:1]f>
   =<f,(I-P_0)f>.                                    (5.6)
```

#### Proof

Multiply the two identities in (5.4):

```text
P_dJ_d=A_dC_dJ_d
      =A_dJ_d^(tensor s)C_(d-1)
      =J_dA_(d-1)C_(d-1)
      =J_dP_(d-1).                                   (5.7)
```

Iteration gives the second identity in (5.6).  The first follows directly
from the first line of (5.4), since every face pullback is an isometry.
QED.

The theorem has the opposite sign from a reconstruction amplification.
If one base observable has positive posterior variance, every copy of that
observable on the persistent face has exactly the same variance at every
depth.  The many descendants in the complete slabs are recursively
coupled; they are not fresh conditional samples of the persistent cell.

### Corollary 5.2 (the infinite complete-slab boundary)

Take the zero-face projective limit and let `iota_d` embed cylinder
functions from depth `d`.  The `s` remote complete slabs also form a
projective system.  Conditional expectations of a persistent cylinder
onto their finite-depth sigma-algebras are compatible by (5.4).  The
martingale convergence theorem and (5.6) therefore give

```text
P_infty iota_0 f=iota_0 P_0 f,
E Var(iota_0 f | s complete infinite remote slabs)
   =<f,(I-P_0)f>.                                    (5.8)
```

Hence the complete remote boundary determines every persistent base
observable only if the base posterior is already Dirac.

Conversely, if the base posterior is Dirac, choose a measurable base
decoder `D:X^s->X`.  In every outer-slab line and at every cell address,
the target cell equals `D` of the `s` remote cells.  Applying this
coordinatewise decodes the complete target slab at every finite depth and
in the inverse limit.  We have proved the exact equivalence

```text
s complete infinite outer slabs determine the missing slab
 iff pi_y is Dirac for nu-a.e. y.                     (5.9)
```

This also identifies the error in the tempting branching argument.  The
countably many iid arms through a **known cell** recover that cell's
forward response.  The cells in a missing complete slab are not known
centers, and conditioning on the other slabs does not turn all of their
descendant arms into conditionally independent repetitions.  Equation
(5.5), not a tree broadcasting recursion, is the operator law supplied by
the actual grid.

## 6. A universal stationary softening stress

This section is conditional on the existence of the response-minimal
proper-product joining (0.1), as in the hypothesis of the branch.  It does
not manufacture such a joining for an arbitrary mixing zero-entropy
system.

Fix `0<c<1` and define `eta_c` by (0.4).  Both summands have the same
coordinate marginals.  Disintegration therefore gives exactly (0.5).

### Proposition 6.1 (zero-entropy response-minimal scalar-MD softening)

The joining `eta_c` has all of the following properties.

1. It is invariant under the diagonal action, and every proper marginal is
   the corresponding product.
2. Its diagonal-system entropy is zero.
3. Its response factor is the same as that of `eta` and hence is full.
4. Its reverse posterior is non-Dirac.
5. Its one-row multiplicative domain is scalar.
6. Every finite abstract conditional-replica joining has entropy zero,
   while the countable replica tail recovers `X`.

#### Proof

Invariance and proper marginals follow by linearity.  Entropy of an
invariant measure is affine over its ergodic decomposition.  Moreover,

```text
h(mu tensor nu)=(s+1)h(T)=0,
h(eta)<=sum_(i=0)^s h(T)=0.                           (6.1)
```

Hence `h(eta_c)=0`.

The affine map

```text
kappa |->c nu+(1-c)kappa                              (6.2)
```

is injective.  Thus `sigma(kappa_X^c)=sigma(kappa_X)=B(X)`.

Since a nontrivial mixing probability system is nonatomic, the measure
`c mu+(1-c)pi_y` cannot be a point mass.  This proves non-Diracness.

Let `g in MD(Q_c)`.  Conditional variance says that for almost every `x`,
`g` is constant `kappa_x^c`-almost surely.  But

```text
kappa_x^c>=c nu.                                      (6.3)
```

Therefore `g` is `nu`-almost surely equal to a constant which may a priori
depend on `x`.  Comparing two typical `x` shows that the constants agree;
`g` is constant.  Hence `MD(Q_c)=C1`.

The finite-replica entropy assertion is (2.2).  The conditional strong law
recovers `kappa_X^c`, and (6.2) then recovers `kappa_X` and `X`.  QED.

The example cleanly separates

```text
MD(Q_c)=C1,
MD(Q_c^[N])=C1 for every finite N,
full decoding from the countable experiment.          (6.4)
```

For the middle assertion, `(kappa_x^c)^tensor N>=c^Nnu^N`, so the same
positive-product argument applies.

### Provenance warning

The R-235 `N`-star of `eta` is obtained as one ordered limit of unweighted
graph maps.  The replica law of `eta_c` expands as a convex sum over which
arms used `nu` and which used `kappa_x`.  Nothing in weak graph convergence
turns that convex sum into one unweighted graph row.  A random selector
would be an additional invariant/full-coalition variable, not a power of
the original generator.  Thus Proposition 6.1 does not satisfy the
same-observable cyclic tag unless a separate realization theorem is proved.

This warning is essential.  Omitting it would turn a conditional stress
into a purported zero-entropy counterexample to the multiple-mixing
problem.

## 7. The `c=0` and ergodic audit

The softening has a positive product component and is nonergodic whenever
`eta` and product are distinct invariant components.  It cannot be used as
an ergodic `c=0` model.

There is a general reason to be cautious.  Suppose `T` is weakly mixing and
`zeta` is any invariant `r`-fold self-joining with every proper marginal
product.  In its ergodic decomposition

```text
zeta=int zeta_omega dP(omega),                        (7.1)
```

the projection of `zeta_omega` to a proper role set is the corresponding
product for almost every `omega`.  Indeed that product action is ergodic,
so its product measure is an extreme invariant measure; its decomposition
induced from (7.1) must be trivial.  If `zeta` is nonproduct, some ergodic
component is nonproduct and still has all proper marginals product.

Thus even a nonergodic unconditional construction of a nonproduct
proper-product joining over a mixing zero-entropy `T` would already produce
an ergodic zero-entropy PI joining.  This is part of the zero-entropy PID
frontier.  In particular, a Haar/parity construction cannot simply be
placed on an arbitrary Lebesgue realization of `T`: the secret-sharing
operation must commute with `T`.  Nontrivial ergodic compact-group
automorphisms do not provide a mixing zero-entropy escape.

Accordingly R-253 makes no claim of an unconditional `c=0` soft model.
The positive-entropy iid noisy-parity and R-124 BSC models remain valid
abstract kernel stresses, but replacing their time law by an arbitrary
zero-entropy mixing law destroys the required equivariance or the product
marginals.

## 8. Replica shifts and same-observable provenance

For a fixed finite R-235 empirical decoder `B_N` of a centered response
`g`, stationarity gives

```text
||B_N o T^k-g o T^k||_2=||B_N-g||_2                  (8.1)
```

for every `k`.  If `k_N->infinity` and `B_N->g` strongly, ordinary mixing
gives

```text
<B_N,U_T^(k_N)B_N> ->0.                              (8.2)
```

So shifting a replica cloud does not create a second observation of the
same anchor.  It moves the anchor from `X` to `T^(k_N)X`.  In a sum grid,
the large-overlap alignment of two bouquets moves their centers by exactly
the same graph displacement.  The limit is equivariance, not invariance.

Likewise, the posterior square (2.1) is a relative joining over one remote
row.  The R-235 star is a relative joining of remote rows over one anchor.
These are categorical transposes of different types.  Actual graph
provenance proves the latter and does not realize the former as a separated
off-diagonal cluster.  Substituting one for the other is the same
anchor-loss error isolated in R-234 and the typed-square error isolated in
R-246.

The safe same-observable conclusion is therefore exactly:

```text
finite physical forward clouds approximate Qpsi(X);
their countable ideal tail recovers kappa_X;
all complete-slab face round trips preserve P_0 on persistent functions.
                                                               (8.3)
```

No line in (8.3) yields `P_0=I`.

## 9. Exact theorem and reopen condition

Combining the preceding sections gives the following classification.

### Theorem 9.1 (zero-entropy response-posterior boundary)

Under the setup (0.1):

1. zero entropy makes the posterior square and every finite replica/grid
   joining zero entropy, but does not make the reverse posterior Dirac;
2. response minimality makes the countable conditional-forward-replica
   tail decode `X`, but makes no finite-replica multiplicative-domain
   assertion;
3. in the actual R-235 hierarchy, the target round trips satisfy
   `P_dJ_d=J_dP_(d-1)` and the complete infinite remote slabs decode the
   missing slab exactly when `P_0=I` already;
4. conditional softening by a positive product component gives a stationary
   zero-entropy, response-minimal, proper-product scalar-MD kernel and
   disproves every inference which has forgotten the unweighted cyclic
   graph tag;
5. that softening is nonergodic and untagged, and no `c=0` mixing
   zero-entropy PI countermodel is asserted.

Therefore the full cyclic claim

```text
response-minimal separated off-diagonal cluster of one mixing h=0 T
   => P_0=I                                             (9.1)
```

is neither a consequence of R-231 entropy disjointness nor of R-235
replication.  It is exactly the origin-sensitive multiplicative-domain
step `(C1)` of R-243.  Proving (9.1) requires a new identity which changes
the base round trip `P_0`; all known forward/adjoint recursion identities
instead preserve it by (5.5).

A legitimate reopening must do one of the following.

1. Construct from the same unweighted graph row an iid Bernoulli noise
   process and a pointwise equality/multiplicative identity of the R-231
   type.
2. Prove directly that the one-line round trip `P_0` is the identity from a
   same-index cyclic relation not shared by abstract stationary kernels.
3. Give an honest one-generator, `c=0`, mixing-zero-entropy soft PI model
   satisfying all R-235 grid recursions; this would be a genuine
   counterexample branch, not a static channel stress.

Until one of these is supplied, posterior-square entropy, relative entropy,
replica shifts, infinite forward stars and complete-slab boundaries are
closed at the exact statements above.

## 10. Quantifier and scope audit

1. `N` is finite before an R-235 physical star is selected; countable
   empirical recovery is an ideal inverse-limit statement.
2. Entropy zero is used only after bounding the entropy of a finite joining
   by the sum of its zero-entropy marginals.  No pointwise conditional
   entropy is inferred from a rate.
3. The BEC/BSC proofs use an actual iid noise process.  No generic
   disintegration variable is renamed iid.
4. Equation (5.5) uses both the forward and adjoint R-235 identities on the
   complete spaces; it is not a compression-only statement.
5. The inverse-limit passage uses compatible finite-depth conditional
   expectations and martingale convergence.  It does not transpose axes or
   exchange two nested graph limits.
6. The converse in (5.9) applies one already existing base decoder
   coordinatewise.  It does not derive a Latin operation from response
   minimality.
7. Proposition 6.1 starts from the joining assumed in the branch.  It is not
   an existence theorem for PI joinings of arbitrary zero-entropy mixing
   systems.
8. The convex softening and its conditional replicas are not called graph
   clusters.  A convex combination of cluster measures is not an
   unweighted off-diagonal graph limit by linearity alone.
9. The ergodic-decomposition observation preserves proper marginals because
   every proper product action is ergodic.  It does not assert that response
   minimality or scalar MD passes to each component.
10. No compact-group or pathwise parity operation is assumed to commute
    with an arbitrary `T`.

**Status.**  Completed exact entropy/replica/slab-boundary audit.  The
all-depth complete-slab hardening proposal is refuted by the conserved
round trip (5.5).  The one-line cyclic Dirac-posterior assertion remains
the same origin-sensitive open step as R-243 `(C1)`; it has not been
renamed an entropy theorem.
