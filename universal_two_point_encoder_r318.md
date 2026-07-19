# R-318 — Fixed two-point encoders, replica-support compactness, and clocked wreath products

## 0. Question and outcome

Fix a nontrivial invertible mixing probability automorphism

```text
T:(X,B,mu)->(X,B,mu).
```

The proposed order-drop mechanism starts with a bounded separated
`r`-point defect of `T` and tries to construct one standard probability
automorphism `S`, known to be mixing using only twofold mixing of `T`, and
two fixed bounded functions `F,G` for which

```text
|<F,U_S^(N_m)G>-int F int G| >= epsilon                         (0.1)
```

along some `|N_m|->infinity`.  Such a construction would immediately be
a proof by contradiction.  This note tests genuinely nonlinear countable
replica, random routing, common-orbit graph-bundle, Gaussian, and Poisson
implementations of that idea.

The strongest new conclusions are the following.

1.  A fixed `L2` observable cannot see a genuinely moving cloud of
    conditionally independent replicas.  If `B_m` is any sequence of sets
    of replica labels, then after a subsequence it has a pointwise limit
    `B`, and

    ```text
    E(F|core,B_m) -> E(F|core,B)                    strongly in L2. (0.2)
    ```

    Thus every persistent nonlinear infinite-replica decoder has a fixed
    replica-support shadow.  If every label eventually leaves the cloud,
    the shadow is the core and the replica contribution vanishes.  This
    includes arbitrary thresholds, majorities, empirical decoders, and
    block sizes tending to infinity.
2.  If the stage clouds have pointwise overlap multiplicity at most `L`,
    the stronger quantitative inequality

    ```text
    sum_m ||E(F|core,B_m)-E(F|core)||_2^2
       <= L ||F-E(F|core)||_2^2                              (0.3)
    ```

    holds.  For arbitrary couplings which change only stage block `B_m`,
    the resulting fixed-observable defects are absolutely summable.  This
    closes the proposed strategy “replicate a rare tag many times, amplify
    inside the tag, and then use one fixed nonlinear aggregator.”
3.  Extending the two-endpoint and independent-layer barriers of R-159 and
    the deterministic weighted permutations of R-277, there is a rate-free
    mixing theorem for a random countable wreath product.  Let a mixing
    clock route countably many independent copies of
    `X` by clock-dependent permutations and integer powers of `T`.  If a
    fixed source/target coordinate match either disappears or has exponent
    escaping every finite integer window in probability, then the wreath
    product is mixing.  The proof uses only two-point coefficients of `T`:
    bijective routing puts at most one function from each endpoint on any
    common source.  Arbitrary fixed bounded observables follow by cylinder
    approximation.  Consequently no fixed two-point coefficient in this
    architecture retains an `r`-point defect.
4.  If independent roots are replaced by a single common orbit root, the
    exact graph-bundle compatibility equation of R-083 collapses every
    clock-dependent role routing to one scalar integer skew product.  The
    exact R-100 criterion then says that this skew product is mixing if and
    only if the clock is mixing and the common integer cocycle escapes in
    probability.  Escape erases every fixed coefficient; nonescape is a
    nonmixing sector.  Thus invertible routing has the dichotomy

    ```text
    independent roots: no cloning and only pair coefficients;
    one common root: one scalar cocycle and two fixed endpoint clusters. (0.4)
    ```

5.  The nonlinear capacity inequality has an exact Poisson/Wiener-chaos
    analogue.  For carrier sets of bounded pointwise overlap, the sum of
    squared `L2` sensitivities of any fixed Poisson or Gaussian functional
    is finite.  A zero-type Poisson or Gaussian stationarization is mixing,
    so arbitrary fixed bounded observables have vanishing two-point
    correlations even though the unbounded higher-cumulant construction of
    R-065 can retain an `r`-fold interaction.

These theorems are strictly weaker than Rokhlin's conjecture.  They close a
broad architecture built from conditionally independent roots, invertible
coordinate routing, common-orbit graph bundles, and independently
scattered Fock noise.  They do not classify an arbitrary nonproduct
off-diagonal limiting joining.  In particular, replacing the independent
fiber law by an abstract XOR fiber invalidates the pair-factorization
step; no claim is made that such an XOR law has the required off-diagonal
origin.

All spaces below are standard, all observables are fixed before a time
limit is taken, and every statement is valid for `n->+infinity` and
`n->-infinity`.

---

## 1. Conditional replica products

Let `(Y,C,nu)` be a standard probability space and let `J` be finite or
countable.  For every `j in J`, let

```text
y |-> kappa_(y,j)
```

be a probability kernel on a standard Borel space `E_j`.  Put

```text
Omega=Y times product_(j in J)E_j,
P(dy,dz)=nu(dy) product_(j in J)kappa_(y,j)(dz_j).       (1.1)
```

Write `C_0` for the sigma-algebra generated by `y`.  For `B subset J`, set

```text
C_B=C_0 join sigma(z_j:j in B),
P_B F=E(F|C_B),
Q_B F=P_BF-P_emptyset F.                                (1.2)
```

The conditional product in (1.1) includes conditionally iid replica arms,
nonidentically distributed arms, arbitrary finite channels inside an arm,
and a root/directing variable in `C_0`.

### Theorem 1.1 (fixed-support shadow)

Suppose `B_m subset J` and

```text
1_(B_m)(j) -> 1_B(j)       for every j in J.             (1.3)
```

Then

```text
P_(B_m) -> P_B       strongly on L2(P).                   (1.4)
```

Every sequence `(B_m)` has a subsequence satisfying (1.3) for some
`B subset J`.  In particular, if every fixed label belongs to only
finitely many `B_m`, then, without passing to a subsequence,

```text
P_(B_m)F -> P_emptyset F       in L2(P)                   (1.5)
```

for every fixed `F in L2(P)`.

#### Proof

First let `F` be a bounded cylinder depending on `y` and on coordinates in
a finite set `A subset J`.  Condition (1.3) implies

```text
B_m intersect A = B intersect A
```

for all sufficiently large `m`.  Conditional product structure then gives
`P_(B_m)F=P_BF` eventually.  Such cylinders are dense in `L2(P)`, while all
conditional expectations are contractions.  A three-epsilon argument
proves (1.4).

Because `J` is countable, `{0,1}^J` is compact metrizable.  Equivalently, a
diagonal subsequence makes every membership indicator converge.  This
proves the second assertion.  Finite membership of every label makes the
full sequence converge pointwise to the empty set, proving (1.5).  QED.

This theorem is not a finite-window assumption on `F`.  It applies to an
arbitrary nonlinear function of all countably many replicas because every
such `L2` function has uniform finite-cylinder approximation.

### Theorem 1.2 (bounded-overlap nonlinear capacity)

Assume that

```text
sup_(j in J) |{m:j in B_m}| <= L < infinity.             (1.6)
```

Then every `F in L2(P)` satisfies

```text
sum_m ||Q_(B_m)F||_2^2
 <= L ||F-P_emptyset F||_2^2.                            (1.7)
```

#### Proof

For a finite cylinder, perform the conditional Hoeffding decomposition

```text
F=sum_(A subset J, A finite) F_A,                        (1.8)
```

where `F_emptyset=P_emptyset F`, every `F_A` depends only on `C_0` and
`(z_j)_(j in A)`, and

```text
E(F_A|C_0 join sigma(z_j:j in A\{i}))=0
```

for every `i in A`.  The nonempty components are pairwise orthogonal.
Cylinder density gives the same orthogonal decomposition for every
`F in L2(P)`.  Moreover,

```text
Q_BF=sum_(nonempty A subset B) F_A.                      (1.9)
```

Consequently Tonelli and orthogonality give

```text
sum_m ||Q_(B_m)F||_2^2
 =sum_(A!=empty) |{m:A subset B_m}| ||F_A||_2^2.         (1.10)
```

For any `i in A`, the multiplicity in (1.10) is at most
`|{m:i in B_m}|<=L`.  Summing proves (1.7).  QED.

The block `B_m` may contain an arbitrary number of arms.  Thus increasing
the number of replicas inside a rare stage does not change (1.7).

---

## 2. Arbitrary nonlinear couplings confined to a stage block

For a fixed `B subset J`, let `Lambda_B` be a coupling of two copies
`(Z,Z')` of (1.1) over the same root `y` with the following property.
Conditional on

```text
(y,(Z_j)_(j in B),(Z'_j)_(j in B)),                    (2.1)
```

the two outside families are independent and have their original
conditional product laws.  Inside `B` the coupling is arbitrary, subject
only to having the correct two conditional marginals.  Let `Lambda_empty`
denote conditional independence of the two complete replica families over
the same root.

### Lemma 2.1 (stage-coupling bound)

For `F,G in L2(P)`,

```text
|E_(Lambda_B) F(Z)G(Z')
  -E_(Lambda_empty)F(Z)G(Z')|
 <= ||Q_BF||_2 ||Q_BG||_2.                              (2.2)
```

#### Proof

Integrating the outside coordinates in (2.1) replaces `F` and `G` by
`P_BF` and `P_BG`.  Write `P_BF=P_emptyset F+Q_BF`, and similarly for
`G`.  The conditional marginal of each `Q_B` term given `y` is zero, so
the two cross terms vanish.  The difference between the coupled and
conditionally independent expectations is therefore

```text
E_(Lambda_B) Q_BF(Z) Q_BG(Z').                           (2.3)
```

Both marginals in (2.3) are the original ones.  Cauchy--Schwarz gives
(2.2).  QED.

Combining Lemma 2.1 and Theorem 1.2 gives the stronger ledger

```text
sum_m |E_(Lambda_(B_m))FG-E_(Lambda_empty)FG|
 <= L ||F-P_emptysetF||_2 ||G-P_emptysetG||_2.          (2.4)
```

Thus every fixed-observable stage signal is absolutely summable.  The
coupling inside one stage may use arbitrary replicas, majority votes,
likelihood ratios, singular decoders, or a perfect reconstruction map;
none of these changes (2.4).

Without bounded overlap, Theorem 1.1 still gives an exact qualitative
classification.  Along a subsequence, all sensitivity to the moving part
`B_m triangle B` disappears for fixed `F,G`; any surviving sensitivity is
carried by the fixed reusable set `B`.  If `B` is empty, the stage signal
vanishes.  If `B` is nonempty, stationarization must transport one fixed
replica sector through all selected times.  Sections 3--5 classify the
standard invertible coordinate-routing implementations of that transport.

---

## 3. Random countable wreath products

Let `(Y,C,nu,R)` be an invertible mixing probability automorphism and let
`I` be finite or countable.  Give `X^I` the product measure `mu^I`.  Suppose
that for almost every `y` we have

```text
sigma_y in Sym(I),       d(y,i) in Z, i in I,           (3.1)
```

and that `y |-> sigma_y(i)` and `y |->d(y,i)` are measurable for every
`i`.  Define

```text
S(y,x)=(Ry,A_yx),
(A_yx)_i=T^(d(y,i)) x_(sigma_y(i)).                    (3.2)
```

Every `A_y` preserves `mu^I`, and its inverse is another weighted
permutation.  Hence `S` is an invertible p.m.p. automorphism of the
standard probability space `Y times X^I`.

For every signed `n`, there are a permutation `rho_n(y)` of `I` and integer
displacements `D_n(y,i)` such that

```text
(S^n(y,x))_i=T^(D_n(y,i))x_(rho_n(y,i)).               (3.3)
```

The definitions for negative `n` use the inverse weighted permutation, so
no positivity assumption is present.

### Definition 3.1 (finite-route escape)

The routing cocycle has finite-route escape if for every `i,j in I` and
every `L<infinity`,

```text
nu{y:rho_n(y,j)=i and |D_n(y,j)|<=L} ->0
                                      as |n|->infinity. (3.4)
```

There are two allowed ways to satisfy (3.4): a target coordinate may leave
every fixed source label, or it may revisit that source only with a
physical `T`-displacement escaping to infinity.

### Theorem 3.2 (clocked wreath-product mixing)

If `T` and `R` are twofold mixing and (3.4) holds, then `S` is twofold
mixing.

#### Proof

It is enough first to take bounded elementary cylinders

```text
F(y,x)=a(y) product_(i in A)f_i(x_i),
G(y,x)=b(y) product_(j in B)g_j(x_j),                  (3.5)
```

with finite `A,B`.  Conditional on `y`, integrate the `x` variables in

```text
F(y,x)G(S^n(y,x)).                                    (3.6)
```

Because `rho_n(y)` is a permutation, every source coordinate carries at
most one factor from the first endpoint and at most one factor from the
second endpoint.  The fiber integral `K_n(y)` is therefore the product of
the means of all unmatched factors and, for every matched pair
`i=rho_n(y,j)`, one ordinary coefficient

```text
int_X f_i(x) g_j(T^(D_n(y,j))x)dmu(x).                 (3.7)
```

Let

```text
K_0=product_(i in A)int f_i product_(j in B)int g_j.   (3.8)
```

Given `epsilon>0`, twofold mixing of `T` supplies `L` such that every
coefficient (3.7) with `|D_n|>L` differs from the product of its means by
less than `epsilon`; there are only finitely many pairs `(i,j)`.  The union
of the exceptional matched events with `|D_n|<=L` has probability tending
to zero by (3.4).  A finite telescoping estimate, uniform boundedness, and
dominated convergence give

```text
||K_n-K_0||_(L1(nu))->0.                                  (3.9)
```

Now

```text
int F G o S^n
 =int_Y a(y)b(R^ny)K_n(y)dnu(y).                        (3.10)
```

Replace `K_n` by `K_0` using (3.9), then use mixing of `R`.  The limit is

```text
[int a product_i int f_i]
[int b product_j int g_j]
=int F int G.                                          (3.11)
```

Finite sums of (3.5) are dense in `L2(Y times X^I)`.  If `F_0,G_0` are
such approximants, invariance gives, uniformly in every signed `n`,

```text
|<F,U_S^nG>-<F_0,U_S^nG_0>|
 <=||F-F_0||_2||G||_2+||F_0||_2||G-G_0||_2.            (3.12)
```

This proves mixing for arbitrary `L2`, hence bounded, observables.  QED.

### Corollary 3.3 (no fixed encoder in the independent-root sector)

Under Theorem 3.2, for every fixed bounded `F,G` and every sequence
`|N_m|->infinity`,

```text
<F,U_S^(N_m)G> -> int F int G.                          (3.13)
```

In particular, no identity which represents a uniformly nonzero original
`r`-point defect by this coefficient can hold.

The proof says more than the conclusion “`S` is mixing.”  Formula (3.7)
shows exactly where the arity was lost: invertible routing cannot clone one
independent source into several target coordinates.  All fixed nonlinear
dependence on a clock and on infinitely many roots is harmless because the
elementary tensors (3.5) are dense.  A decoder which chooses an
increasingly complicated schedule from `y` must move its finite-rank
approximation level with `m`; a single fixed decoder cannot do so.

### Examples 3.4

1.  If `I=Z`, `sigma(i)=i+1`, and `d=0`, then label escape in (3.4) gives
    the ordinary Bernoulli coordinate shift with alphabet `(X,mu)`.
2.  If `I={0}`, then (3.2) is the scalar skew product
    `(y,x)|->(Ry,T^(d(y))x)`, and (3.4) is escape in probability of its
    signed cocycle sums.
3.  Deterministic finite coordinate cycles with nonzero accumulated
    exponent and deterministic infinite coordinate orbits are the systems
    of R-277; fixed two-endpoint orbit cylinders and independent multiplexes
    are audited in R-159.  Theorem 3.2 adds one global mixing theorem for a
    genuinely clock-dependent measurable permutation and exponent cocycle.
4.  If `I={0}` and `d=0`, (3.4) fails and the whole `X` coordinate is
    fixed.  The resulting persistent coefficient is carried by a
    nonmixing factor.  Thus the two alternatives in (3.4) are sharp for
    the direct reuse model.

---

## 4. A single common orbit root collapses to a scalar cocycle

The independent product law in Section 3 deliberately loses the common
source point needed by an original higher correlation.  We now reconstruct
the exact R-083 compatibility theorem in the notation needed here.

Let `I` be nonempty and let `a_i:Y->Z` be measurable.  For each `y`, define
the common-root graph map

```text
iota_y(x)=(T^(a_i(y))x)_(i in I),                       (4.1)
```

and put on the graph bundle the image of `nu times mu` under
`(y,x)|->(y,iota_y(x))`.  Apply the weighted routing (3.2) to graph
coordinates.

### Proposition 4.1 (graph-bundle compatibility)

Assume `T` is nontrivial and mixing.  The weighted routing maps the graph
fiber over `y` into the graph fiber over `Ry` if and only if there is a
measurable integer `c(y)` such that, for every `i in I`,

```text
d(y,i)+a_(sigma_y(i))(y)=a_i(Ry)+c(y)                 (4.2)
```

almost surely.  Under (4.2), the graph-bundle transformation is conjugate
to

```text
S_c(y,x)=(Ry,T^(c(y))x).                               (4.3)
```

#### Proof

A nontrivial mixing automorphism is essentially free.  Indeed, a
positive-measure fixed set of `T^k`, `k!=0`, is invariant; ergodicity would
make `T^k` the identity almost surely, contradicting mixing.

On a graph point (4.1), the `i`-th output coordinate of (3.2) is

```text
T^(d(y,i)+a_(sigma_y(i))(y))x.                         (4.4)
```

If it belongs to the next graph fiber, choose one reference coordinate
`i_0`.  The next root must be

```text
x'=T^(d(y,i_0)+a_(sigma_y(i_0))(y)-a_(i_0)(Ry))x.
```

Essential freeness makes equality with `T^(a_i(Ry))x'` in every other
coordinate equivalent to (4.2), with the displayed exponent defining
`c(y)`.  Conversely (4.2) turns (4.4) into
`T^(a_i(Ry))T^(c(y))x` for every `i`, which proves invariance and the
conjugacy (4.3).  QED.

Thus arbitrary clock-dependent role offsets and coordinate permutations
are gauge coordinates.  They do not create independent physical clocks on
one common source.

For completeness, let

```text
C_n(y)=sum_(t=0)^(n-1)c(R^ty),                 n>0,
C_0=0,
C_n(y)=-sum_(t=n)^(-1)c(R^ty),                n<0.       (4.5)
```

R-100 proves the following exact criterion.

### Theorem 4.2 (scalar-skew mixing criterion)

For nontrivial mixing `T`, the skew product (4.3) is mixing if and only if

```text
R is mixing, and
nu{|C_n|<=L}->0 for every L<infinity as |n|->infinity. (4.6)
```

Here is the rate-free proof of the necessity which prevents cancellation.
If (4.6) fails, then on a subsequence one finite `K subset Z` has
`nu{C_n in K}>=delta>0`.  By a tall Rokhlin tower for the aperiodic `T`,
choose a set `A` of arbitrarily small positive measure `alpha` such that

```text
mu(A triangle T^(-k)A)<=eta alpha       for every k in K. (4.7)
```

Indeed, put `M=max_(k in K)|k|`, choose a Rokhlin tower much taller than
an integer `H>>M/eta`, and let `A` be the union of `H` consecutive interior
levels.  Translation by any `k in K` changes at most `2M` of these levels,
so (4.7) holds.  Choosing the ambient tower height arbitrarily larger than
`H` makes `alpha` arbitrarily small.

For `f=1_A-alpha`,

```text
<f,U_T^k f> >= alpha(1-eta/2)-alpha^2,  k in K,
<f,U_T^k f> >= -alpha^2,                k in Z.          (4.8)
```

Therefore

```text
<f,U_(S_c)^n f>
=int <f,U_T^(C_n(y))f>dnu(y)
>=delta alpha(1-eta/2)-alpha^2>0                       (4.9)
```

after choosing `eta` and then `alpha` sufficiently small.  This contradicts
mixing.  Sufficiency follows by checking tensors `a(y)f(x)`: outside a
fixed cocycle window use mixing of `T`, inside it use (4.6), and then use
mixing of `R`.  Tensor density gives all observables.

### Corollary 4.3 (common-root no-go)

Every mixing graph-bundle system in Proposition 4.1 erases all fixed
two-point coefficients along `|n|->infinity`.  Failure of cocycle escape
cannot be used to retain a signal because it makes the graph-bundle system
nonmixing.  Hence arbitrary role-specific clocks on one common orbit do
not evade the affine/scalar boundary of R-069, R-083, R-100, R-277, and
R-296.

A countable product of independent common-root graph bundles reduces, at
the root level, to Section 3.  A bijective routing can permute roots but
cannot merge them.  A many-to-one routing can clone a root and can create a
higher interaction, but it does not preserve the independent product law
and is not an invertible probability automorphism.

---

## 5. Poisson and Gaussian nonlinear stage capacity

Let `(E,M)` be a standard sigma-finite measure space and let `N` be its
Poisson random measure.  For measurable `B subset E`, write `F_B` for the
sigma-algebra generated by `N|_B` and

```text
Q_BF=E(F|F_B)-EF.                                      (5.1)
```

### Theorem 5.1 (Poisson bounded-overlap capacity)

If measurable sets `B_m subset E` satisfy

```text
sum_m 1_(B_m)(z)<=L       for M-almost every z,          (5.2)
```

then, for every `F in L2(Poisson(M))`,

```text
sum_m ||Q_(B_m)F||_2^2<=L Var(F).                       (5.3)
```

The identical statement holds on an isonormal Gaussian space over
`L2(E,M)`.

#### Proof

Use the Poisson Wiener--Itô expansion

```text
F=EF+sum_(k>=1) I_k(f_k),
Var(F)=sum_(k>=1) k! ||f_k||_(L2(M^k))^2.               (5.4)
```

Independence of Poisson restrictions gives

```text
Q_BF=sum_(k>=1)I_k(1_(B^k)f_k).                         (5.5)
```

Hence Tonelli yields

```text
sum_m||Q_(B_m)F||_2^2
=sum_(k>=1)k! int |f_k(z_1,...,z_k)|^2
                  |{m:z_1,...,z_k in B_m}| dM^k.       (5.6)
```

For every tuple, the multiplicity in (5.6) is at most the number of sets
containing `z_1`, hence at most `L`.  This proves (5.3).  The Gaussian proof
uses the symmetric Wiener-chaos expansion and is word for word the same.
QED.

The coupling proof of Lemma 2.1 applies to independently scattered
restrictions, so arbitrary nonlinear endpoint dependence confined to
`B_m` has absolutely summable fixed-observable defects under (5.2).

### Proposition 5.2 (zero-type stationarization erases fixed tests)

Let `Q` be an invertible measure-preserving transformation of `(E,M)` such
that

```text
M(A intersect Q^(-n)B)->0                               (5.7)
```

for all finite-measure `A,B` as `|n|->infinity`.  Then the Poisson
suspension of `Q` is a mixing standard probability automorphism.  The
Gaussian action over the corresponding mixing real orthogonal
representation is also mixing.  Consequently every two fixed bounded
observables have vanishing centered correlation.

#### Proof

For Poisson cylinder functions supported on finite-measure sets, split the
two endpoint configurations into the common restriction on
`A intersect Q^(-n)B` and the two disjoint restrictions.  The common
intensity tends to zero by (5.7), so the joint law tends to the product
law.  Finite-measure Poisson cylinders generate the configuration
sigma-algebra; `L2` approximation finishes the proof.  For Gaussian
polynomials, Wick's formula reduces every cross term to a matrix
coefficient of the underlying representation; mixing makes each such
coefficient vanish.  Gaussian polynomial density finishes the proof.  QED.

R-065 realizes the original higher correlation as an unbounded Poisson
`r`-th cumulant at moving tags.  Theorem 5.1 explains sharply why replication
and a bounded nonlinear final read do not turn it into a fixed two-point
coefficient: after grouping the tags into two endpoint blocks, the two
fixed `L2` sensitivities have a square-summable capacity budget.  Constant
amplitude on disjoint tags requires leaving `L2` or moving the observable.

---

## 6. Explicit stress tests

### 6.1 Perfect moving decoders but no fixed decoder

Let

```text
Omega=product_(m>=1){-1,+1}
```

with iid fair signs `Z_m`.  For stage `m`, couple two copies by setting
`Z'_m=Z_m` and making every other cross-copy coordinate independent.  The
moving tests `F_m=G_m=Z_m` have defect one at every stage.  However, for
fixed `F,G in L2(Omega)`, Lemma 2.1 and (2.4) with `B_m={m}` give

```text
sum_m |E_m F(Z)G(Z')-EF EG|<=||F-EF||_2||G-EG||_2.     (6.1)
```

Thus the fixed defects tend to zero.  Replacing each singleton by a block
of `K_m` signs and allowing an arbitrary perfect majority or likelihood
decoder inside that block changes nothing.  This is an exact probability
model of “amplify first, aggregate later.”

### 6.2 Infinite reuse retains signal only in a nonmixing direct model

If `B_m={1}` for all `m`, then `F=G=Z_1` has unit sensitivity forever.
Implementing this by keeping `Z_1` fixed under a time transformation gives
a nontrivial invariant factor and is not mixing.  Implementing it by the
bilateral coordinate shift makes the source label leave every fixed
coordinate and Theorem 3.2 gives mixing and loss of the coefficient.

### 6.3 Sharp Hilbert/Fock budget

For disjoint Poisson carriers `B_m` and first-chaos functions

```text
F=sum_m I_1(a_m 1_(B_m)),
G=sum_m I_1(b_m 1_(B_m)),                              (6.2)
```

the stage contribution is proportional to `a_m conjugate(b_m)` and

```text
sum_m |a_m b_m| sqrt(M(B_m))sqrt(M(B_m))
 <=||F||_2||G||_2.                                    (6.3)
```

Every square-summable profile occurs, so the capacity estimate is sharp.
An unweighted contribution at every stage forces a non-`L2` endpoint,
precisely the weak-`L^r` boundary found in R-065.

### 6.4 Why fiber independence is a genuine hypothesis

Let `A,B` be independent fair signs and let `C=AB`.  The law of `(A,B,C)`
has product proper marginals but a deterministic top interaction.  If this
law replaces the independent-root fiber in Section 3, the fiber integral
need not factor into pair coefficients (3.7).  Taking iid copies in time
even gives a diagonal action which is Bernoulli and mixing of all orders.
This does not contradict any theorem above: it shows that an arbitrary
nonproduct fiber joining lies outside the independent-root architecture.
It is not asserted that this XOR joining is an off-diagonal limit of the
given mixing `Z`-automorphism along a bad row.

### 6.5 Exact moving Haar-shear encoder

There is one lossless construction which avoids every tag weight but still
has a moving transformation.  It is useful because it isolates the
remaining stationarization problem outside coordinate routing.

Use the exact phase lift of R-090.  After adjoining a relative Bernoulli
phase layer, one has fixed unit-modulus functions

```text
u_0,...,u_(r-1)
```

whose correlation on the original arbitrary signed row is the normalized
original correlation.  Normalize `n_0(m)=0` and put

```text
h_m(x)=product_(i=1)^(r-1)u_i(T^(n_i(m))x),
|h_m|=1.                                                   (6.4)
```

On the standard probability space `X times S^1`, with Haar coordinate
`z`, define the vertical shear

```text
V_m(x,z)=(x,z h_m(x)).                                    (6.5)
```

Every `V_m` is an invertible measure-preserving automorphism.  With the two
fixed unit-modulus tests

```text
F(x,z)=conjugate(z)u_0(x),       G(x,z)=z,                (6.6)
```

one has the exact identity

```text
int F (G o V_m) d(mu times Haar)
 =int u_0(x)h_m(x)dmu(x).                                 (6.7)
```

Thus arbitrary higher correlations admit an unweighted fixed-test
two-point encoding by a sequence of moving vertical shears.  The shears
even commute.  What is missing is not amplitude, standardness, or
boundedness; it is realization of the changing `V_m` by selected powers of
one fixed mixing automorphism.

For a single compact skew product

```text
S(w,z)=(Rw,z a(w)),                                      (6.8)
```

the first circle character satisfies

```text
G o S^n=z A_n(w),
A_(n+k)(w)=A_n(w)A_k(R^nw),                              (6.9)
```

with the analogous signed formula for negative `n`.  Therefore an
implementation of (6.7) at times `N_m` must place the functions `h_m`
inside one multiplicative cocycle satisfying the compatibility (6.9).
The moving shears (6.5) have no such cross-stage identity merely from their
definition.

Independent compact noise cannot manufacture the compatibility without
attenuation.  If an iid circle multiplier `xi_t`, independent of all base
data, is inserted at every step and

```text
alpha=E xi_0,
```

then every first-character coefficient of the desired cocycle is
multiplied at time `n>0` by `alpha^n`.  If `|alpha|<1`, it tends to zero.  If
`|alpha|=1`, equality in the triangle inequality makes `xi_0` constant
almost surely, and the circle character gives an eigenfunction; the direct
compact-noise extension is not mixing.  The same dichotomy holds for every
nontrivial character of a compact abelian noise group.

Consequently (6.5)--(6.7) is a genuine lossless moving-map normalization,
but neither iid compact randomization nor a formal cocycle declaration
turns it into the required one-fixed-`S` encoder.  A future route could
reopen this endpoint only by deriving a multiplicative cross-stage cocycle
from off-diagonal graph origin and proving mixing of the resulting compact
extension without using the very coefficient in (6.7).

### 6.6 Rectangle obstruction to compact-cocycle interpolation

The compatibility (6.9) gives a stronger, quantitative obstruction when
the base of the compact skew product is the original time action (or an
extension factoring onto it).

We first choose a nondegenerate version of the R-090 phase lift.  If
`g_i` is a normalized complex observable with `|g_i|<=1`, fix
`0<theta<1` and, conditionally on the base point, give the unit-circle
variable `u_i` the law

```text
(1-theta|g_i|) Haar
 +theta|g_i| delta_(g_i/|g_i|),                         (6.10)
```

with the second term omitted when `g_i=0`.  Then

```text
E(u_i|base)=theta g_i,
|E(u_i^q|base)|<=theta       for every q in Z\{0}.      (6.11)
```

Use conditionally independent copies at every role and time.  The lifted
`r`-point correlation is exactly `theta^r` times the normalized original
one, so a nonzero defect remains.

After thinning, we may assume that, for every `i>0`, the integers
`n_i(m)` are pairwise distinct.  Indeed `|n_i(m)-n_0(m)|->infinity` and we
have normalized `n_0(m)=0`.  Also pass to a subsequence on which the
auxiliary encoder times `N_m` have one sign and strictly increasing
absolute values.  We write the proof for positive `N_m`; replacing both the
base transformation and its cocycle by their inverses gives the identical
statement for negative times.  Thus no signed encoder sequence is omitted.

### Proposition 6.6 (uniform cocycle-rectangle gap)

For `h_m` from (6.4) using the phase lift (6.10), and for distinct `m,l`,

```text
|| h_m (h_l o T^(N_m))
   -h_l (h_m o T^(N_l)) ||_2
 >= sqrt(2(1-theta)).                                    (6.12)
```

Consequently there is no unit-circle function `a` such that, for its
multiplicative cocycle

```text
A_n=product_(j=0)^(n-1)a o T^j       (n>0),
```

one has, using the standard inverse-product definition for `n<0`,

```text
||A_(N_m)-h_m||_2 ->0.                                  (6.13)
```

The same assertion holds when `T` in this display is replaced by an
extension `R`, the phase-lift system is a factor of `R`, and every `h_m` is
pulled back through that factor.  It therefore covers approximate cocycles
on arbitrary extensions which preserve the fixed physical time action; it
does not claim to classify a stationarization whose base does not factor
onto that action.

#### Proof

Both terms in (6.12) have modulus one.  For a fixed role `i>0`, their phase
coordinates occur at the two multisets

```text
{n_i(m), N_m+n_i(l)}
and
{n_i(l), N_l+n_i(m)}.                                   (6.14)
```

These multisets cannot be equal.  The direct matching would imply both
`n_i(m)=n_i(l)` and `N_m=N_l`; the crossed matching would imply
`N_m=N_l=0`.  Both are excluded.  Hence, after cancelling common phase
coordinates in the quotient of the two terms in (6.12), at least one
independent phase coordinate has a nonzero integer exponent.  Conditional
independence and (6.11) show that the absolute value of the inner product
of the two unit functions is at most `theta`.  Therefore their squared
`L2` distance is at least `2-2theta`, proving (6.12).

For every abelian multiplicative cocycle and signed `N,M`,

```text
A_N(A_M o T^N)=A_M(A_N o T^M)=A_(N+M).                 (6.15)
```

If `epsilon_m=||A_(N_m)-h_m||_2`, multiplication by unit functions and
invariance give

```text
||h_m(h_l o T^(N_m))-h_l(h_m o T^(N_l))||_2
 <=2(epsilon_m+epsilon_l).                              (6.16)
```

Equations (6.12) and (6.16), with two distinct sufficiently large indices,
contradict `epsilon_m->0`.  The factor-extension version is identical
because composition by `R^N` shifts every pulled-back physical phase site
by the same integer `N`.  QED.

Thus even strong `L2` interpolation of the lossless moving shears by one
circle cocycle over the original time action is impossible before mixing
is considered.  A finite collection can be installed on the base of a
tall Rokhlin tower by defining increments level by level, but the tower
base has mass at most the reciprocal of its height.  This local
interpolation therefore has vanishing weight as the largest requested time
escapes and does not contradict Proposition 6.6.

### Proposition 6.7 (exact compact-skew mixing criterion)

Let `K` be a compact metrizable abelian group with Haar measure, let `R` be
an invertible p.m.p. automorphism, and let

```text
S_a(w,z)=(Rw,a(w)z).                                      (6.17)
```

For a character `chi in K_hat`, define the unitary twisted Koopman operator

```text
(V_chi f)(w)=chi(a(w)) f(Rw).                            (6.18)
```

Then `S_a` is mixing if and only if

```text
R is mixing, and (V_chi)^n ->0 weakly
for every nontrivial chi as |n|->infinity.               (6.19)
```

#### Proof

Fourier decomposition in the Haar coordinate gives the orthogonal sum

```text
L2(W times K)=direct_sum_(chi in K_hat)L2(W)chi.          (6.20)
```

The Koopman operator of `S_a` restricts on the `chi` summand to `V_chi`
(up to the harmless convention of complex conjugating `chi`).  The trivial
summand is the Koopman representation of `R`.  Matrix coefficients between
different character summands vanish identically.  Hence mixing on the
centered space is equivalent to mixing of the trivial summand and weak
convergence to zero on every nontrivial summand.  Finite Fourier sums are
dense, and unitary boundedness extends the conclusion to all of `L2`.
QED.

For the circle shear, the coefficient (6.7) lies in the first character
summand.  Therefore a stationary compact-cocycle construction must prove
the first-character instance of (6.19) by information not already
equivalent to the desired correlation limit.  Proposition 6.6 rules out
the strongest proposed shortcut, namely direct or asymptotically exact
interpolation of the physical `h_m` by cocycle values over `T`.

---

## 7. Application to a hypothetical bad separated row

Normalize an arbitrary signed separated row by subtracting one labeled
time.  No ordering is required.  Suppose a proposed encoder assigns to
stage `m` a countable replica cloud and an auxiliary time `N_m` with
`|N_m|->infinity`.

* If the stage cloud escapes every fixed replica label, Theorem 1.1 makes
  its effect on every fixed endpoint observable vanish.
* If the clouds have bounded overlap, the stronger absolute-summability
  estimate (2.4) applies, independently of the number and nonlinearity of
  replicas inside one stage.
* Otherwise pass to a pointwise-support subsequence.  Every persistent
  signal has a fixed countable replica-support shadow.  If its roots are
  independent and transported invertibly, Theorem 3.2 reduces its
  two-point correlation to ordinary two-point coefficients of `T` and the
  clock.  If the physical routes escape as required by the mixing proof,
  the coefficient vanishes.
* If several roles must retain one common physical source, graph-bundle
  invariance forces (4.2), hence one scalar skew product.  The exact
  mixing criterion (4.6) again forces escape and vanishing.
* If the construction instead uses independently scattered Poisson or
  Gaussian carriers, Theorem 5.1 gives the same fixed-observable capacity
  boundary and Proposition 5.2 covers every zero-type stationarization.

Therefore no construction in this composite architecture yields (0.1).
The missing architecture would have to use a fixed nonproduct fiber law
with additional off-diagonal-origin compatibility, not conditionally
independent replica petals and not a one-core orbit graph.  Establishing
that every relevant off-diagonal limit belongs to the audited architecture
would be equivalent in strength to a new order-drop theorem and is not
assumed here.

---

## 8. Quantifier, standardness, and circularity audit

1.  `J` and `I` are countable.  Countable products and the associated
    configuration spaces are standard probability spaces.  No Loeb or
    nonseparable observable is used.
2.  The support-shadow theorem first fixes `F`, then takes the stage limit.
    Cylinder approximation is uniform because conditional expectations and
    Koopman operators are contractions.
3.  The wreath-product theorem assumes only twofold mixing of `T` and of
    the clock.  It does not invoke a higher-order correlation of either
    system.
4.  All exponent cocycles and all iterates are two-sided.  Every escape
    condition is stated as `|n|->infinity` and `|D_n|->infinity` in
    probability.
5.  The functions `F,G` remain fixed.  Moving local tests such as `Z_m`,
    changing finite-rank approximants with `m`, and a decoder chosen after
    seeing the row are explicitly excluded by the proved limits rather
    than silently used.
6.  The route theorem requires bijective coordinate routing.  Allowing
    cloning is not treated as an invertible p.m.p. construction.  Allowing
    a nonproduct fiber joining is recorded as the exact remaining boundary.
7.  Proposition 4.1 does not assume that unequal clocks preserve a common
    diagonal.  It derives the scalar compatibility equation from essential
    freeness.
8.  Poisson and Gaussian conclusions concern fixed bounded, hence `L2`,
    observables.  The unbounded non-uniformly-integrable cumulant witness of
    R-065 is not truncated without an error estimate.
9.  The XOR stress is an abstract realizable joining, not a claimed bad
    off-diagonal limit.  It is used only to show that the independence
    hypothesis cannot be deleted.
10. No theorem here says that every pairwise-independent self-joining is
    product.  The unresolved nonproduct off-diagonal fiber is precisely
    outside the proved classification.

## 9. Registry verdict

The genuinely new lemmas are the fixed-support shadow (Theorem 1.1), the
bounded-overlap nonlinear capacity and coupling ledger (Theorem 1.2 and
Lemma 2.1), the clock-dependent countable wreath-product mixing theorem
(Theorem 3.2), and the Poisson/Gaussian bounded-overlap capacity theorem
(Theorem 5.1).  They rigorously exclude unweighted nonlinear reuse in a
large class which was not covered by the orthogonal-single-tag calculation
alone.

The exact unresolved step is to show that the canonical conditional
replica hierarchy of a bad off-diagonal row can be stationarized inside one
of these independent-root or common-graph architectures, or to discover a
different fixed nonproduct fiber mechanism whose mixing follows from
twofold mixing of `T`.  The first assertion is not proved and the second
would be a materially new mechanism.  This gap is weaker in formulation
than the full conjecture only after one supplies an origin-sensitive
stationarization theorem; without such a theorem it cannot be used as a
reduction.

Status: the audited universal-encoder architectures are blocked; no
complete order drop is claimed.
