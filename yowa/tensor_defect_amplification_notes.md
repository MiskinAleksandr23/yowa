# R-095: tensor norms and noninteractive amplification of a pure defect

## 0. Outcome

This round reopens R-033 with the extra structure available at a least
failed order and with arbitrary local processing of finitely many independent
copies.  The tensor/Hoeffding identity and coalition bound below hold on
arbitrary standard probability spaces; finite alphabets additionally give a
strict full-support dichotomy and a spectral-gap description of the
deterministic boundary.

Let `lambda` be a law of `(X_1,...,X_r)` whose every proper marginal is the
corresponding product law.  Write `H_i=L^2_0(X_i)`, and let

```text
L(f_1,...,f_r)=E_lambda product_i f_i(X_i)             (0.1)
```

be its pure top-order form.  If `a_t` is the separated multilinear norm of
the regrouped tensor power `L^(tensor t)` on

```text
H_1^(tensor t) x ... x H_r^(tensor t),
```

then the largest normalized `r`-correlation obtainable by arbitrary local
functions of `k` iid samples is exactly

```text
R_k(lambda)=max_(1<=t<=k) a_t.                        (0.2)
```

Thus the problem is the asymptotic injective norm, not ordinary statistical
distinguishability.  More decisively, let `gamma_i` be the maximal
correlation between `X_i` and the coalition `X_(-i)`.  Then

```text
a_t <= gamma_i^t       for every i and t.             (0.3)
```

Consequently, if `gamma_*:=min_i gamma_i<1`, then

```text
sup_k R_k(lambda) <= gamma_* <1.                      (0.4)
```

Every full-support finite law has `gamma_i<1` for every role.  Hence no
full-support pure defect can be distilled noninteractively to an almost
deterministic check, no matter how many copies or how complicated the local
functions are.  Rank-one top interactions, binary noisy parity, and finite
abelian noisy quasigroup laws admit sharper exact formulas: their value is
constant under all tensor powers.

Asymptotically perfect amplification can remain only when `gamma_i=1` for
every role.  On finite alphabets this is the singular
deterministic-coalition sector: a spectral-gap estimate below shows that
every near-perfect code must concentrate on the deterministic common-data
skeleton between each role and its complement.  In infinite dimension a
norm-one coalition channel need not attain its norm, leaving an additional
approximate-common-data boundary.  Neither boundary supplies a twofold
coefficient or a bounded Laurent certificate.

## 1. Off-diagonal provenance under a fixed tensor power

Assume `T` first fails mixing at order `r`.  After taking a subsequence of a
bad separated sequence, its off-diagonal joinings satisfy

```text
lambda_m -> lambda != mu^r,                           (1.1)
```

and every proper marginal of `lambda` is product.  For a fixed positive
integer `k`, let

```text
S=T^(times k) on (X^k,mu^k).                          (1.2)
```

After regrouping coordinates by roles, the off-diagonal joining of `S` at
the same time tuple is exactly `lambda_m^(tensor k)`.  Hence

```text
lambda_m^(tensor k) -> lambda^(tensor k).             (1.3)
```

This assertion needs no topology beyond the usual joining topology: it is
first checked on rectangles, where it is a product of `k` scalar
convergences, and then extended by finite-partition approximation.

If `T` is mixing of order `s`, then `S` is mixing of order `s`.  For
rectangles the `s`-fold correlation for `S` is a product of `k` `s`-fold
correlations for `T`; approximation has an error independent of the time
tuple because all powers preserve measure.  Therefore `S` is mixing at
every order below `r`, while (1.3) and projection to one copy show that it
fails at order `r`.  The same arbitrary signed integer tuple is used, and
pairwise separation is unchanged.  Thus every **fixed** tensor power
preserves both off-diagonal origin and the least failed order exactly.

Allowing `k=k_m` is different.  It changes the system and the local
observables with the stage and is not licensed by ordinary mixing.

## 2. Exact Hoeffding/tensor formula

The following statement is valid for arbitrary standard marginal probability
spaces `(A_i,p_i)`, not only for finite alphabets or self-joinings.  All
tensor products in this section are Hilbert tensor products.

For `S subset [k]`, let

```text
H_(i,S)=tensor_(j in S) H_i,                          (2.1)
```

with constants in the coordinates outside `S`.  The product-space
Hoeffding decomposition is the orthogonal sum

```text
L^2(p_i^k)=direct_sum_(S subset [k]) H_(i,S).         (2.2)
```

For a centered local function `F_i`, write

```text
F_i=sum_(empty!=S subset [k]) F_(i,S),
sum_S ||F_(i,S)||_2^2=||F_i||_2^2.                   (2.3)
```

The centering here is with respect to the role marginal `p_i^k`, which is
also the `i`-th marginal of `lambda^k`.  For arbitrary, not necessarily
centered, `F_i`, the same decomposition includes
`F_(i,empty)=E F_i`.

Define

```text
a_t= sup {|L^(tensor t)(v_1,...,v_r)|:
          v_i in H_i^(tensor t), ||v_i||_2<=1}.       (2.4)
```

Here the `t` sample coordinates are first tensored and then regrouped by
the `r` parties.  On finite alphabets, `L` is represented by a Hilbert
tensor and (2.4) is its injective (spectral) tensor norm, equivalently the
maximal product overlap.  In infinite dimension `L` need not be represented
by a Hilbert tensor; (2.4) is the corresponding bounded separated
multilinear norm and is the formulation that remains valid without a
Hilbert--Schmidt assumption.

### Theorem 2.1 (exact local-processing formula)

For every `k>=1`,

```text
R_k(lambda)
 :=sup {|E_(lambda^k) product_i F_i|:
         E F_i=0, ||F_i||_2<=1}
 =max_(1<=t<=k) a_t.                                 (2.5)
```

### Proof

First take elementary tensors in every Hoeffding space.  For a fixed sample
coordinate `j`, the parties which contribute a centered factor are

```text
I_j={i:j in S_i}.
```

The expectation at that sample is zero if `I_j` is a nonempty proper subset
of `[r]`, because the corresponding proper marginal of `lambda` is product.
It follows that a term involving
`F_(1,S_1),...,F_(r,S_r)` can survive only when

```text
S_1=...=S_r=:S.                                      (2.6)
```

Density and the bound
`|E product_iF_i|<=product_i||F_i||_2`, obtained by Cauchy--Schwarz and a
proper product marginal, then give the exact identity

```text
E_(lambda^k) product_i F_i
 =sum_(empty!=S subset [k])
    L^(tensor |S|)(F_(1,S),...,F_(r,S)).              (2.7)
```

Put `b_(i,S)=||F_(i,S)||_2`.  Generalized Holder on the finite set of
subsets, followed by `ell^r subset ell^2` for `r>=2`, gives

```text
sum_S product_i b_(i,S)
 <=product_i (sum_S b_(i,S)^r)^(1/r)
 <=product_i (sum_S b_(i,S)^2)^(1/2)
 <=1.                                                (2.8)
```

Equations (2.7)--(2.8) prove the upper bound in (2.5).  Conversely, choose
one subset `S` of size `t` and put near-optimizers for (2.4) in precisely
that Hoeffding layer.  This proves the reverse inequality.  QED.

No common-degree hypothesis was used: each `F_i` may contain all `2^k-1`
nonconstant Hoeffding layers at once, and (2.8) controls their complete sum.
If the functions are not centered, the only additional surviving term is
the common empty layer

```text
product_i E F_i.                                      (2.9)
```

Indeed (2.6) still forces every role to choose the same subset.  This also
explains why all role means must be removed before calling (2.5) a defect
norm.  At a least failed order, expanding each observable into its mean plus
centered part leaves precisely the all-centered top term: every other term
is a proper-order correlation and already converges to its product value.

The raw norms obey

```text
a_(s+t)>=a_s a_t,                                    (2.10)
```

by using product optimizers on two blocks.  They need not obey a useful
reverse multiplicativity for an arbitrary multipartite tensor, because a
party may entangle its `s+t` local samples.  Formula (2.5), rather than an
assumed tensor-norm identity, is the exact statement needed here.

## 3. Coalition maximal correlation gives a tensor-stable barrier

Fix a role `i`.  Conditional expectation defines

```text
C_i:H_i -> L^2_0(product_(j!=i)p_j),
C_i f=E[f(X_i)|X_(-i)].                               (3.1)
```

Every Hoeffding component of `C_i f` supported on a proper subset of the
coalition vanishes.  Indeed, pairing it with a product of centered functions
on such a subset tests a proper marginal of `lambda`.  Therefore

```text
C_i H_i subset tensor_(j!=i) H_j.                    (3.2)
```

Its operator norm is exactly the Hirschfeld--Gebelein--Renyi maximal
correlation between `X_i` and the full coalition:

```text
gamma_i=||C_i||
 =sup |E f(X_i)g(X_(-i))|,                            (3.3)
```

where `f,g` are centered and have `L^2` norm at most one.  The flattening of
the top tensor `L` along role `i` is precisely `C_i`.

After regrouping tensor factors, `L^(tensor t)` is a matrix coefficient of
`C_i^(tensor t)`.  Consequently

```text
a_t<=||C_i^(tensor t)||=gamma_i^t.                    (3.4)
```

Taking the best role proves (0.3).  Combining with (2.5) proves (0.4).
Notice the two different tensorization statements: on the fully centered
`t`-sample layer the norm is `gamma_i^t`; on the whole centered product
space a local function can ignore samples, so the ultimate uniform bound is
`gamma_i`, not `gamma_i^k`.

### Lemma 3.1 (full support)

If `lambda` gives positive mass to every atom of
`A_1 x ... x A_r`, then `gamma_i<1` for every `i`.

### Proof

In finite dimension the norm is attained.  Equality `gamma_i=1` in the
conditional-expectation contraction would give nonconstant centered
functions with

```text
f(X_i)=g(X_(-i))                                      (3.5)
```

almost surely.  Full support makes (3.5) hold on the complete bipartite
support between `A_i` and `A_(-i)`.  Varying first one side and then the
other forces both functions to be constant, a contradiction.  QED.

On finite alphabets, `gamma_i=1` holds exactly when `X_i` and its complement
have a nontrivial deterministic common datum.  In general, such common data
implies norm one, and the converse holds whenever the norm is attained; a
noncompact conditional channel may instead have approximate singular
vectors with no exact common datum.  In either case this is a relation
between one role and a coalition; pairwise product marginals only rule out
common data between two individual roles.

## 4. Exact rank-one and noisy-Rademacher laws

Let `phi_i in H_i` be real with `||phi_i||_2=1`, and suppose

```text
d lambda/d(product_i p_i)
 =1+theta product_i phi_i >=0.                        (4.1)
```

Then all proper marginals are product and

```text
L(f_1,...,f_r)=theta product_i <f_i,phi_i>.           (4.2)
```

Thus

```text
a_t=|theta|^t,       gamma_i=|theta|,
R_k(lambda)=|theta|             for every k>=1.       (4.3)
```

Positivity and the conditional-expectation contraction imply
`|theta|<=1`.  Strict positivity gives a full-support tensor-stable example
whenever `0<|theta|<1`.

For fair Rademacher signs `x_i in {+1,-1}`, proper independence determines
the whole law.  Fourier inversion gives

```text
lambda_rho(x_1,...,x_r)
 =2^(-r)(1+rho product_i x_i),                        (4.4)
rho=E product_i x_i,       |rho|<=1.                 (4.5)
```

Indeed all nonempty proper Walsh coefficients vanish, leaving only the full
coefficient.  Therefore arbitrary local `L^2` functions of any number of
copies satisfy

```text
sup |E product_i F_i|=|rho|.                          (4.6)
```

Directly, if

```text
F_i=sum_(S subset [k]) hat F_i(S) chi_S,
```

then centeredness removes the empty set and

```text
E product_iF_i
 =sum_(empty!=S subset [k]) rho^|S| product_i hat F_i(S).
                                                               (4.7)
```

Holder and Parseval bound (4.7) by `|rho| product_i||F_i||_2`, and a
singleton character attains it.  Hence noisy XOR is not merely a failure of
majority or parity repetition: it defeats every noninteractive local code.

If local observables are unit-modulus and centered, then, after optimizing a
constant phase `c`,

```text
E |product_i F_i-c|^2
 =2(1-|E product_iF_i|).                              (4.8)
```

For `0<|rho|<1`, (4.6) gives a fixed positive distance from every
deterministic parity check at every tensor power.

## 5. Exact finite-abelian noisy quasigroup model

The same conclusion is not special to binary signs.  Let `G` be a finite
abelian group, take independent Haar-uniform `X_1,...,X_(r-1)`, take
independent noise `N` with law `nu`, and put

```text
X_r=N (product_(i<r)X_i)^(-1).                        (5.1)
```

Every proper subtuple is product Haar: if `X_r` is retained but one source
role is omitted, the omitted Haar variable randomizes `X_r` independently.
Let

```text
beta=max_(nontrivial chi in G^) |E chi(N)|.           (5.2)
```

### Theorem 5.1

Allowing complex local functions, for every `k>=1`,

```text
R_k(lambda)=beta.                                    (5.3)
```

### Proof

Expand each local function in characters of `G^k`.  Integration in the
independent source roles forces all parties to use the same character
vector `boldchi=(chi_1,...,chi_k)`.  The resulting term has weight

```text
w_(boldchi)=product_(j=1)^k E chi_j(N).               (5.4)
```

The all-trivial vector is absent by centeredness; hence
`|w_(boldchi)|<=beta`.  Generalized Holder and Parseval give

```text
|E product_iF_i|
 <=beta sum_(boldchi) product_i |hat F_i(boldchi)|
 <=beta product_i||F_i||_2.                          (5.5)
```

A one-coordinate character attaining (5.2), with harmless phase changes
between parties, attains equality.  QED.

Thus `beta<1` is exactly tensor-stable noise.  The case `beta=1` says that
some nontrivial character of `N` is constant, so a deterministic quotient
parity check was already present in one sample.  This supplies an explicit
finite-alphabet family far larger than the binary example.

## 6. Majority, repetition, and centralized likelihood

Let `(Z_1,...,Z_r)` be any bounded, centered, variance-one vector with
pairwise-independent coordinates.  For iid samples, the normalized sums

```text
k^(-1/2) sum_(j=1)^k Z_i^j
```

converge jointly to a Gaussian vector with identity covariance, hence to
independent standard Gaussians.  Separate threshold or majority maps whose
Gaussian boundaries have measure zero therefore become independent in the
limit.  Their centered top correlation tends to zero.  This applies even
to deterministic coordinatewise XOR: majority loses the relation.

Parity repetition in the Rademacher model retains the separated form but
changes the bias to `rho^k`.  It is worse for `|rho|<1`.  In the group model,
any nonempty multi-sample character has bias (5.4), again at most `beta`.

By contrast, `lambda^k` and the product law are statistically distinguishable
with error tending to zero whenever `lambda` is a distinct finite law.  The
likelihood ratio, however, is a joint function of all roles.  For noisy XOR
its one-sample factor is

```text
1+rho product_i x_i,                                 (6.1)
```

so even reading one likelihood increment requires the forbidden
cross-party product.  Expanding a centralized test into separated products
does not produce one amplified separated coefficient; Theorems 4.1 and 5.1
bound every such coefficient.  Ordinary hypothesis testing and
noninteractive correlation distillation are therefore different problems.

## 7. The only surviving sector: deterministic coalition skeletons

For finite alphabets let

```text
D_i={f in H_i: f(X_i) is measurable with respect to X_(-i)}.  (7.1)
```

This is the unit-singular-value subspace of `C_i`.  Together with constants
it is the `L^2` space of the maximal deterministic common-data sigma algebra
between role `i` and its coalition.  Let `P_i` be its orthogonal projection,
and let `delta_i<1` be the largest remaining singular value of `C_i` (take
`delta_i=0` if there is no remaining sector).

Suppose unit vectors `v_j in H_j^(tensor t)` obey

```text
|L^(tensor t)(v_1,...,v_r)|>=1-epsilon.               (7.2)
```

For every role `i`, the singular values of `C_i^(tensor t)` on the
orthogonal complement of `D_i^(tensor t)` are at most `delta_i`: at least
one tensor factor lies outside the unit singular subspace.  Hence

```text
||(I-P_i^(tensor t))v_i||_2^2
 <= [1-(1-epsilon)^2]/(1-delta_i^2)
 <= 2epsilon/(1-delta_i^2).                          (7.3)
```

Thus any asymptotically perfect tensor code must, for every party,
asymptotically discard all noisy information and live on independent copies
of its deterministic role-versus-coalition skeleton.  In particular,

```text
sup_k R_k(lambda)=1
 => gamma_i=1 for every i.                            (7.4)
```

This is a weaker amplification statement that survives: it reduces the
static problem to a finite secret-sharing support relation.  It does not
make the skeleton common to two individual parties, and it does not imply
that the coalition decoder factors as a product of one local function per
role.  XOR and Latin-hypercube laws are the exact boundary examples.

For unit phases, a correlation tending to one additionally gives the
approximate deterministic check (4.8).  For unrestricted normalized `L^2`
functions, equality in Cauchy--Schwarz gives a coalition relation but may
use increasingly peaked functions on exponentially rare atoms; no bounded
sign check follows without an extra rounding lemma.

### 7.1 Why infinite dimension has no automatic strict gap

Choose numbers `0<rho_q<1` with `rho_q->1`.  Independently for every
`q>=1`, take the noisy Rademacher law

```text
X_(r,q)=N_q product_(i<r)X_(i,q),     E N_q=rho_q,    (7.5)
```

and give party `i` its whole sequence `(X_(i,q))_(q>=1)`.  The countable
product law still has every proper role marginal product.  On the Walsh
basis, the coalition conditional operator sends

```text
product_(q in S)X_(r,q)
 ->(product_(q in S)rho_q)
   product_(i<r)product_(q in S)X_(i,q).              (7.6)
```

Every nonconstant singular value in (7.6) is strictly below one, so there is
no nonconstant deterministic common datum.  Nevertheless their supremum is
one, already along singleton sets `S={q}`.  Thus `gamma_i=1` is not attained
and there is no uniform gap.  This example proves that the finite-alphabet
compactness in Lemma 3.1 and (7.3) cannot be silently transferred to an
arbitrary standard space or to an increasing sequence of finite partitions.

## 8. Convex and ergodic-component audit

The binary law itself warns against selecting favorable extreme
components:

```text
lambda_rho=((1+rho)/2)lambda_+ + ((1-rho)/2)lambda_-, (8.1)
```

where each `lambda_+/-` has a deterministic parity sign.  In
`lambda_rho^(tensor k)` the component sign is sampled independently in each
copy.  Replacing this by a power conditioned on one common component would
be a different joining.  It is precisely the illicit centralized
amplification that (4.6) excludes.

There is also an invariant ergodic version.  Let `X_1,...,X_(r-1),N` be
independent iid sign processes on `Z`, with the source processes fair and
`E N_0=rho`, and put

```text
X_r(n)=N(n) product_(i<r)X_i(n).                      (8.2)
```

The resulting joining of `r` Bernoulli shifts is itself Bernoulli under the
diagonal shift, hence mixing and ergodic.  Every proper collection of the
role **processes** is independent, while its time-zero top coefficient is
`rho`.  Walsh expansion indexed by finite subsets of `Z times [k]` proves,
even for arbitrary functions of the entire trajectories of `k` copies,
that the maximal separated correlation is exactly `|rho|`.  Thus diagonal
invariance, mixing, and ergodic extremality of a pure joining do not imply
amplification.  This joining is not claimed to be an off-diagonal cluster
of the Bernoulli shift; Bernoulli shifts are mixing of all orders.  It is an
adversary to arguments which forget the off-diagonal-origin tag.

For completeness, if an actual invariant cluster joining has ergodic
decomposition

```text
lambda=integral lambda_omega d eta(omega),            (8.3)
```

then almost every `lambda_omega` still has all proper marginals product.
Indeed each proper marginal of (8.3) is `mu^I`, and `T^(times |I|)` is
mixing and hence `mu^I` is ergodic; uniqueness of ergodic decomposition
forces `(lambda_omega)_I=mu^I` almost surely.  Nonproduct components occur
on a positive set if `lambda` is nonproduct.  But an individual component
need not be a subsequential off-diagonal limit of the original graph
joinings.  Selecting it loses exactly the origin property that a complete
proof must retain.

## 9. Laurent-certificate and quantifier audit

At each finite off-diagonal stage `lambda_m`, one role determines every
other role by powers of `T`; in particular its role-versus-coalition maximal
correlation is one.  This does not contradict the strict barrier for a
finite-alphabet limiting law.  Operator norm of conditional expectation is
not continuous under the singular graph-to-product-marginal limit.  The
unit singular vectors at stage `m` are precisely tuple-dependent orbit
decoders such as `f o T^(n_j^m-n_i^m)`.  Extracting a nonzero fixed decoder
from them is the original compactness/uniformity problem.  Independent
Cartesian copies retain the same moving decoders and do not make them
precompact.

Suppose a fixed tensor power and fixed unit local phases produced a limiting
check with error `epsilon`.  At the finite off-diagonal stages this gives an
approximate `r`-time relation with the same error.  Multiplying `M`
translated checks and cancelling internal roles incurs, by the telescoping
inequality for unit phases, an `L^2` error at most `M epsilon`.  Therefore a
two-endpoint contradiction requires a certificate with `M` bounded
independently of the moving shape, or an error known to beat the certificate
length.

Tensor distillation supplies neither.  In the full-support/noisy sector it
cannot even make `epsilon` tend to zero.  In the deterministic skeleton
sector it still gives an `r`-role quasigroup relation, not necessarily a
group character or Laurent parity.  Shape-dependent certificates may have
unbounded length, while choosing the tensor power from the moving stage
would change the observables and violate the mixing quantifiers.

All of the preceding fixed-power statements retain arbitrary pairwise
separation, negative times, and the exact least failed order.  What they do
not provide is an order reduction.

The static identities in Sections 2--7 use only proper product marginals;
they do **not** use off-diagonal origin.  Off-diagonal provenance enters only
in Section 1, which verifies that a fixed product power is still an actual
cluster on the same tuple, and in the moving-decoder observation at the
start of this section.  Accordingly, the noisy laws refute a universal
tensor-norm amplification lemma but are not asserted to be offending
off-diagonal limits of one mixing automorphism.

## 10. Classification of the branch

The proposed universal mechanism

```text
nonzero pure defect
   -> tensor powers and local codes
   -> almost deterministic parity/check
```

is false.  It already fails on every strict rank-one top perturbation and,
more generally, on every full-support finite law by the coalition maximal
correlation barrier.  Noisy Rademacher and finite-abelian noisy quasigroup
laws give exact tensor-stable values and include unit-phase optimizers.

The strongest finite-alphabet surviving lemma is (7.3): near-perfect
amplification, if it occurs at all, is forced into deterministic
role-versus-coalition common data in every role.  In general standard spaces
one first also has to rule out nonattained norm-one coalition channels.
Exploiting either boundary would require an origin-sensitive theorem that
turns moving coalition predictors into a bounded fixed endpoint certificate.
Without such a theorem the missing step is equivalent in strength to the
desired order reduction, rather than a consequence of tensor amplification.

## 11. Final four-point audit

1. **Arbitrary local functions.**  Formula (2.7) was proved after the full
   Hoeffding decomposition of every `F_i`; the functions may mix all sample
   subsets and all degrees.  Equality of the role subsets is a consequence
   of proper independence at each sample, not an assumption.  Holder in
   (2.8) bounds the simultaneous sum and is valid for every `r>=2`.
2. **Means and constants.**  The empty Hoeffding component is exactly the
   role mean.  With arbitrary functions it contributes only
   `product_iEF_i`; with every role centered it is absent.  No term with a
   constant in only some roles survives.  This matches the least-failed-order
   centered expansion.
3. **Standard spaces.**  Multilinear continuity follows from
   `|E product_iF_i|<=product_i||F_i||_2`, using Cauchy--Schwarz and one
   proper product marginal, so the elementary-tensor proof extends by
   density.  Equations (2.5) and (3.4) therefore hold on standard spaces.
   Strict `gamma_i<1`, norm attainment, and (7.3) are asserted only in the
   finite-dimensional setting; (7.5)--(7.6) explicitly disprove a uniform
   partition gap in general.
4. **Origin.**  The tensor and maximal-correlation identities are static and
   use no graph-origin hypothesis.  A fixed Cartesian power preserves origin
   by (1.3), but it creates no new origin-sensitive constraint.  The abstract
   and Bernoulli noisy-parity laws are therefore tests of the proposed lemma,
   not claimed counterexamples to multiple mixing.
