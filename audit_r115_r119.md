# Independent adversarial audit of R-115 through R-119

## Scope and verdict

This audit checks the exact internal lemmas and the corresponding registry
claims in:

```text
zero_entropy_secret_factor.md
minimal_order_to_three.md
hellinger_kernel_dichotomy.md
unitary_alignment.md
cartesian_centralizer_amplification.md
```

It checks measurable disintegration, ordinary versus diagonal limits,
signed-time quantifiers, Fano and Hellinger directions, product-power
claims, conjugacy formulas, alignment counts, and the fixed-observable
claims based on cylinder martingales and Bessel's inequality.  It does not
look up, assume, or prove the unresolved multiple-mixing conjecture.  It
also does not promote any stress model to an off-diagonal counterexample.

The core exact lemmas survive.  One genuine endpoint error was found: the
tensor residual kernel in R-117, and in the parallel R-115 statement, had
been asserted without excluding `c=1`.  At `c=1` the Hellinger and total-
variation identities are trivial, but a probability singular to `nu^N`
need not exist at all.  The source now asserts the residual only for
`c<1`.  Several smaller qualifications were also made: the slow-decoding
weight is `0<w<1`; the zero-entropy-base remark in R-115 is explicitly
limited to its intended application; the integer-lamp Sidon proof now
checks differences involving the point zero; and three registry quantifiers
are narrowed as described below.

No claimed order reduction follows from the verified material.  R-115 is
still blocked at a decoder-rate estimate, R-116 at fixed invariant
multiplexing, R-117 at off-diagonal provenance for the singular part,
R-118 at cyclic overlap transfer, and R-119 at a fixed recoupling of
escaping complete hyperedges.

## R-115: secret recovery, Fano direction, and sparse entropy

### Tail measurability and disintegration

For a standard Borel row space, a countable bounded measure-determining
family may be chosen.  Conditional strong laws applied simultaneously to
that family recover every integral against `eta_x`.  Deleting any finite
initial set of rows leaves the limits unchanged, so the recovered kernel is
measurable with respect to the exchangeable tail, modulo completion.  The
map from a probability measure to its determining integrals is Borel and
injective onto a Borel image, which supplies the implicit measurable
inverse.  Thus the tail-recovery claim is not using a nonseparable space of
densities.

Posterior martingale convergence then gives decreasing finite-row Bayes
error `e_k->0`.  Cylinder approximation is performed only after `k` is
fixed, so the note correctly obtains `k(epsilon),L(epsilon)` without a joint
rate.  Equivariance shifts that one fixed decoder to every ordinary time
with the same error; it gives no uniformity as `epsilon` changes.

For a proper role set `I`, the conditional row law is the constant
`nu_I`.  Conditional iid replication therefore gives

```text
Law(x,(y_I^a)_a)=mu tensor nu_I^tensor infinity.
```

The finite hybrid-row extension uses distinct replica labels and factors in
exactly the same way.  No inference from pairwise independence to joint
independence is made.

### Two-replica top moment

Rectangle indicators determine `eta_x`.  Since every proper marginal is
constant, centering a distinguishing rectangle leaves only its full-role
term.  The barycenter makes that term mean zero, and conditional iid
replication squares it.  Hence

```text
E product_i g_i(y_i^1)g_i(y_i^2)=int q(x)^2dmu>0.
```

This proves nonindependence of the complete role bundles while preserving
independence of every proper bundle family.  It is precisely why the PIJ
hypotheses are unavailable after grouping replicas.

### Fano ledger

Let `D_(-i,N)` be all decoder data except role `i`.  It is independent of
the whole anchor and hence of the secret block.  Therefore the direction
of the mutual-information calculation is

```text
I(Z_[0,N);D_N)
 =I(Z_[0,N);D_(i,N)|D_(-i,N))
 <=H(D_(i,N)).
```

The `k` copies of role `i` are iid with law `nu_i`, even though the complete
role family is not independent, so the last entropy is exactly
`k E_i(N+2L)`.  Coordinatewise Fano followed by conditional-entropy
subadditivity gives the additive `N d_q(epsilon)` term in the asserted
upper bound.  This is an upper bound on secret entropy, not a positive-
entropy lower bound.

The order of limits is correctly fixed: first `N->infinity` with one fixed
decoder, then `epsilon->0`.  Letting `epsilon` depend on `N` would also move
both `k` and `L`, and zero KS entropy gives no uniform control of the
resulting expression.  The note's statement that the secret is already a
zero-entropy factor is now explicitly confined to the intended
zero-entropy-base application; the displayed Fano theorem itself did not
assume that about the abstract base.

### Sparse sequence and replica suspension

At the `j`th induction step in Theorem 5.1 the join of the previously
chosen partition translates is one fixed finite partition.  Ordinary
twofold mixing and continuity of entropy on a finite simplex therefore
allow one later positive time `n_j` with conditional entropy at least
`H(P)-epsilon_j`.  The chain rule gives the claimed ordinary limit and a
bounded total deficit.  The sequence constructed by that proof depends on
the prescribed partition `P`; the registry now says so explicitly.

For the bilateral replica suspension, separated powers shift the finite
source-label sets until they are disjoint.  Conditional independence then
reduces a fixed cylinder correlation exactly to the corresponding
correlation of anchor conditional expectations.  Thus the suspension
inherits each already known mixing order of the base, with signed times
allowed.  Conditional on the anchor, the time iterates of a one-row role
partition read distinct iid labels, giving relative entropy exactly
`H_(nu_i)(P_i)` per step.  This confirms rather than contradicts the claim
that making replica label literal time introduces Bernoulli entropy.

### Hellinger and stress boundaries

The product-plus-singular calculation agrees with R-117 below.  The
coordinate-swap kernel has generic simple-pair affinity zero because two
independent two-point orbits are disjoint.  Conditional on the orientation,
however, the composite mixtures have affinity
`[2 sqrt(p(1-p))]^N`; hence fixed-`N` orientation error approaches `1/2` as
`p` approaches `1/2`.  This refutes only an affinity-only composite rate and
is correctly labeled as lacking the top-only role condition.

The soft parity and finite-field hyperplane models satisfy the stated
abstract proper-coalition identities for every role number.  They are
explicitly nonmixing and are not claimed to have one-generator
off-diagonal origin.

## R-116: grouping, product powers, and replica motion

Grouping a least-order `r`-joining into three nonempty blocks makes every
two-block marginal product because it omits the third block.  The grouped
top product still detects nonproductness.  Independent padding therefore
gives the asserted static pairwise-independent self-joining of one finite
Cartesian power.

For `r>=4`, least-order minimality already gives threefold mixing of `T`.
A fixed finite or countable Cartesian power is threefold mixing by the
coordinatewise rectangle calculation followed by uniform finite-cylinder
approximation.  Factors inherit it.  Thus the padded joining cannot be a
separated off-diagonal cluster of that power.  This uses no mixing order at
or above the failed order.

For `r=4`, direct substitution verifies both graph formulas.  With
`nu_m=(Id,T^a)_*mu`, the first integral is exactly the original fourfold
coefficient; replacing `nu_m` by product inserts the centered factor
`int f_1=0`.  For the other `2+1+1` placement,
`nu_m=(Id,T^(c-b))_*mu` gives the same identity and product replacement
inserts `int f_3=0`.  The convergence of these graph measures uses only the
absolute escape of the relevant signed gap.  The test still moves, so weak
convergence cannot be applied to it.

For a finite monomial extension, a permutation-cycle power is a Cartesian
product of `T^(E_C)`.  Auxiliary twofold mixing forces every cycle sum
`E_C` to be nonzero.  Threefold mixing of nonzero powers and the finite
residue-class argument then prove threefold mixing of the extension for
arbitrary signed separated rows.  On a literal invariant common-origin
graph, one coordinate determines the new graph parameter; aperiodicity
then forces the displayed common cocycle speed and fixed within-block
offsets.  The affine-speed lemma is intentionally not a classification of
arbitrary joinings of unequal powers.

In the fixed-anchor replica extension, separated auxiliary times make the
finite source-label sets disjoint.  Conditional expectation over the rows
then yields exactly the base order-`k` correlation, proving order
inheritance without higher-mixing input.  If different roles rematch one
target row from at least two source labels, each source-label block is a
proper role set and its centered conditional moment is zero.  Comparing
with the fixed nonzero top witness proves that a measure-preserving family
of role permutations must be common across roles.  The converse is simply
conditional iid exchangeability.

## R-117: measurable Hellinger geometry and tensor common parts

### Measurability

On one increasing sequence of finite generating partitions, Hellinger
affinity is the decreasing limit of finite affinities and total variation
is the increasing limit of finite variations.  The overlap functional

```text
O_K(p,q)=int min(dp/dl,K dq/dl)dl
```

recovers the mass of the part of `p` absolutely continuous with respect to
`q` as `K->infinity`.  These formulas make equality, directed absolute
continuity, equivalence, and singularity Borel relations.  Invertible
pushforward preserves all of them, so `T x T` ergodicity makes the numerical
invariants almost surely constant and each relation zero-one.

The separable-isometric-factor lemma is also valid.  For a bounded
Lipschitz function, composing with powers of an isometry gives a uniformly
bounded equicontinuous family on a large compact set, hence an `L^2`
precompact orbit.  A sufficiently separated norm-Cauchy subsequence is
incompatible with mixing unless the function is constant.  The lemma is
used only after a common dominating measure places the relevant Hellinger
class in a separable `L^2`; it is not applied to the private singular
fibers.

### Canonical decomposition

Let `Lambda(dx,dy)=mu(dx)eta_x(dy)` and `Pi=mu tensor nu`.  Because the
actions are invertible, uniqueness of Lebesgue decomposition makes the
absolutely continuous and singular parts invariant.  Ergodicity of `Pi`
makes the absolutely continuous density one constant `c`.  Marginals of

```text
Lambda=c Pi+(1-c)Lambda_perp
```

show that the normalized singular part again has marginals `mu,nu`.
Disintegrating it gives `zeta_x`.

One measurable support `E` for `Lambda_perp` satisfies, for almost every
anchor, `zeta_x(E_x)=1` and `nu(E_x)=0`.  The barycenter identity and Fubini
then give `zeta_x'(E_x)=0` for almost every pair.  This proves both
`zeta_x perpendicular nu` and pairwise singularity of typical residual
fibers without selecting an uncountable family of supports.

For `c<1`, expanding the `N`th tensor power over nonempty coordinate
subsets shows that every residual term is singular to `nu^N`.  Comparing
two anchors, any two nonempty terms have at least one coordinate containing
one of the three singular comparisons
`zeta_x/nu`, `nu/zeta_x'`, or `zeta_x/zeta_x'`.  The residual sums are
therefore mutually singular, and the exact common part is `c^N nu^N`.
At `c=1`, `eta_x=nu` almost everywhere and the Hellinger/TV formulas still
hold, but a singular probability residual may not exist.  Proposition 4.1
and the parallel R-115 statement have been corrected at this endpoint.

The simple two-hypothesis Bayes error is consequently exactly `c^N/2`.
For a finite composite factor, the all-product branch gives only the lower
bound `c^N(1-p_*)`; joint concavity of affinity points in the opposite
direction from the upper bound needed for decoding.  Conditional strong
laws still recover each fixed directing kernel asymptotically, so there is
no contradiction between slow finite-factor decoding and eventual
recovery.

### Stress model and least-order application

In the torus selector model, omitting the last role leaves independent
auxiliaries, while retaining it and omitting any earlier role leaves one
Haar one-time pad.  This proves every proper process marginal, not merely
pairwise independence.  Averaging the Bernoulli anchor makes the full
barycenter product.  The time-zero support equation separates two typical
fibers, and the displayed character product is exactly the top channel.
The chosen bit is revealed iff at least one of the `N` selectors equals
one, so its exact Bayes error is `(1/2)(1-w_1)^N`.  Here necessarily
`0<w_1<1`, and it may be chosen arbitrarily small; that range is now stated
correctly.

Projecting the canonical decomposition of a least-order joining to a
proper role set gives the product marginal of the singular component, and
the bounded top witness gives `|q|<=1-c`.  Nothing in the decomposition
passes `lambda_perp` through the weak graph limit.  The note and registry
correctly retain that provenance step as the unresolved assertion.

## R-118: unitary alignment and collision counts

### Centered signs and Gram formulas

The annihilator of the span of balanced signs consists exactly of
constants: two equal-measure small sets with different averages may be
completed by one common disjoint set to half-measure sets.  Hahn--Banach
therefore gives density in `L^1_0`.  Since both joining measures have each
coordinate marginal `mu`, changing one tensor factor costs at most twice
its `L^1` error times the other sup norms.  Iterating this approximation
selects fixed balanced signs with a nonzero pure top coefficient on the
original system.

With the stated inner-product convention, the centered Gram entry is
exactly

```text
<V_m^a-rho_m 1,V_n^b-rho_n 1>
 =K_((a,m),(b,n))-conjugate(rho_m)rho_n.
```

The rerooting exponent is `n_a(m)-n_b(m)`.  Expanding
`Q_mn^a` shows that its two role-`a` factors occur at the same integer and
cancel pointwise.  The exponent identity
`q_a(m,n)+q_a(n,l)=q_a(m,l)` and unit modulus cancel the middle row in the
shifted cocycle.  All signs and conjugations in these formulas are
consistent.

The Gram lower bound follows by applying positive semidefiniteness to the
all-one coefficient vector and subtracting the `N` unit diagonal entries.
Taking late intervals makes both indices escape.  Weak convergence is used
only against fixed earlier vectors in the gliding-hump thinning; it is not
used against a same-index moving word.

Multiplication by `conjugate(V_m^a)` is a unitary on `L^2`, so the Gram
matrix of `C_mn^a` with a fixed base row is exactly the old rerooted Gram
matrix.  Direct expansion gives the one-vertex Schur complement and
`1-|K_mn|^2` centered norm.  An arbitrary-pair entry really is a four-row
word, so the note does not claim an iteration of cancellation from Schur
positivity alone.

### Cluster ledger

After forced anchor cancellation there are `2(r-1)` factors.  Each of the
`p` bounded cross-row pairs replaces two factors by one fixed cluster, and
each of the `k` scalar clusters deletes that last cluster.  Hence

```text
L=2r-2-p-k.
```

Within-row separation makes bounded cross-row pairs a partial matching;
after a subsequence, every bounded integer difference is constant and all
other cluster gaps escape in absolute value.  If the matching is
incomplete, one unmatched factor is a centered singleton, so lower-order
mixing gives zero whenever `L<r`.  A complete matching leaves only fixed-
lag pair observables and gives their product of means.  No higher mixing
order is used.

The small-order tables agree with this count.  For `r=3`, one forced and
one additional exact overlap leave two sites; if the remaining pair is at
a fixed lag, that is instead a complete matching and only a fixed
autocorrelation remains.  For `r=4`, a second total exact overlap leaves
four sites, exactly the failed arity, while a third leaves two sites and
gives a zero limit when that remaining pair escapes.  If it has fixed lag,
the pattern is instead a complete matching.  Signed, unordered, and
non-affine rows enter only through integer differences.

### Stress models

In the stationary tensor-code model, two distinct cyclic axis lines meet
only at zero.  Their deterministic parity factors cancel, the common noise
sign cancels, and `2r-2` biased noise signs remain.  This gives
`gamma=|rho|^(2-2/r)` and the asserted equicorrelation Gram matrix; its
centered version is positive because `gamma>=|rho|^2`.  Translating a
cyclic line by one of its points leaves it unchanged, so every rerooted
vector for that row is literally the same.  The model is a torsion-group
action, not powers of one infinite-order generator.

For the integer-lamp model, uniqueness of differences between nonzero
powers of two follows from the `2`-adic valuation.  Because the selected
exponents begin at `2` and no two differ by one, a difference of two
selected nonzero powers cannot equal a selected power; this is the extra
case needed for differences involving zero and has been added to the
source.  The rerooted hyperedges therefore meet only at the common zero
site.  The fresh petal masks make every subcritical site set iid fair, and
two complete edge products have expectation `rho^2`.  This law is
deliberately not translation invariant.

Neither stress model proves or refutes the cyclic overlap-transfer
assertion.  Together they only show that the assertion cannot follow from
the displayed Gram, cocycle, or additive-intersection identities separately.

## R-119: Cartesian conjugacies, singularity, and fixed observables

### Tensor limit and hyperedges

Regrouping `Y^r` as `(X^r)^Z` makes the finite graph joining exactly
`lambda_m^Z`.  A fixed spatial cylinder uses only a fixed finite tensor
power, so convergence of `lambda_m` gives the ordinary cylinder limit
`lambda_m^Z->lambda^Z`.  Proper role marginals and nonproductness survive
by exact projection; there is no interchange of spatial and time limits.

For role shifts `u_i`, source spatial cells are independent.  A cell sees
the role set `I_ell`; absence of a complete hyperedge says that this set is
proper.  The conclusion that the window is exactly product therefore uses
the hypothesis that **every proper marginal** of `lambda` is product.  For
`r>3`, pairwise independence alone would not suffice.  The registry's
stress-test wording has been corrected accordingly.  Pairwise divergence
of the shifts is more than enough to remove complete hyperedges from every
fixed window, while invertibility of each finite role shift preserves
global nonproductness.

### Oblique and vertical generators

For `q!=0`, the integer difference equation

```text
h(k)-h(k+q)=p
```

has a solution independently on each residue class modulo `|q|`.  Direct
coordinate substitution verifies

```text
U_h R^q U_h^(-1)=S^pR^q.
```

Thus the oblique generator is conjugate to the product of `|q|` bilateral
Bernoulli shifts and is mixing of every finite order without a hypothesis
on `T`.  The direct cylinder proof has the same signed-time quantifiers:
the source supports are `C_i+q t_i`, which are eventually disjoint for an
arbitrary pairwise-separated tuple.

For `p!=0`, the coordinate-zero factor of `S^p` is `T^p`.  Stabilizing all
time residues modulo `|p|` proves that `T` and `T^p` have exactly the same
finite mixing orders.  Conversely, a cylinder correlation for `S^p`
factors over finitely many spatial coordinates and uses only the assumed
order of `T`; finite-cylinder approximation is uniform in the moving
times.  Hence the countable product claim does not smuggle in higher
mixing.

The shear formulas follow by direct substitution:

```text
U_c R U_c^(-1)=S^(-c)R,
U_c(S^pR^q)U_c^(-1)=S^(p-cq)R^q.
```

They preserve the vertical subgroup.  Likewise
`(S^(c+1)R)(S^cR)^(-1)=S`; mixing of two commuting factors gives no theorem
about their quotient, as the nonmixing-`T` stress choice demonstrates.

### Singular tensor test and arity

A bounded simple function distinguishing `lambda` from product gives iid
spatial empirical averages with two different means.  The strong law
therefore separates `lambda^Z` and `(mu^r)^Z`.  Once the finite-stage mean
lies in the fixed interval around the limiting nonproduct mean, the same
shift-invariant event has probability one for every sufficiently late
`lambda_m^Z` and zero for product.  This is a fixed event and an ordinary
tail-of-the-sequence assertion.

Every proper role marginal nevertheless remains product.  Applying
separate deterministic maps or the tensor product of separate Markov
kernels preserves that equality.  Hence no separator can be measurable,
modulo the sum of the two measures, with respect to a proper role family.
The singularity claim is not being converted into a two-role observable.

The moving-observable identity for `A=SR^q` has the correct sign:
`S^n=A^nR^(-qn)`, so the fixed vertical coefficient becomes an oblique
coefficient only after replacing `F_i` by `F_i o R^(-qn_i)`.  Conditional
expectation onto a fixed spatial window approximates any fixed `L^2`
observable, with an error unchanged by every power of `A`.  Fixed cylinders
then have exact product correlations after separation.  Thus no one fixed
observable defeats the argument by hiding mass in successively farther
blocks.

For a centered unit cylinder, disjoint spatial translates are orthonormal,
and Bessel gives a square-summable list of its coefficients against one
fixed `L^2` observable.  This supports exactly the stated escaping-block
conclusion; it is not a uniform estimate over tuple-dependent observables.

## Registry audit

The detailed R-115 through R-119 entries agree with the source notes after
the following repairs:

1. R-115 and R-117 now branch at `c=1` before naming a singular probability
   residual; only the scalar common-part and testing formulas persist
   unconditionally.
2. R-115 now says that the maximal sparse-entropy sequence is chosen for
   each prescribed finite partition; the proof did not assert one sequence
   simultaneously for every partition.
3. R-117 now records the correct stress range `0<w<1`.
4. R-119 now says all-proper-product `r`-couplings, rather than arbitrary
   pairwise-independent `r`-couplings.  Those notions coincide for the
   three-role parity test but not for general `r`.
5. R-118 now says distinct-index aligned rows in its torsion stress model;
   aligning a row with itself is not the asserted one-intersection case.
6. Each of the five entries links this independent audit.

The portfolio summaries that R-115 proves only a rate-free zero-entropy
secret theorem, R-116 blocks the listed fixed multiplexing mechanisms,
R-117 supplies a canonical singular residual without graph provenance,
R-118 exhausts the displayed Gram/alignment consequences, and R-119
preserves rather than lowers role arity are consistent with the checked
lemmas.  They should not be read as a proof of the full multiple-mixing
conjecture.

## Final audit verdict

After the endpoint and quantifier repairs above, this audit found no further
false entropy direction, hidden higher-mixing use, signed-time restriction,
conjugacy sign error, alignment-count error, nonseparable Hellinger mistake,
or fixed-observable/Bessel promotion in the five claimed mechanisms.  This
is not a proof of the ambient conjecture.  The verified results are no-go or
normal-form statements for those mechanisms only; their stated frontier
assertions remain unproved and are correctly labeled as such.
