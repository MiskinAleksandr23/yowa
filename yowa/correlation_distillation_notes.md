# R-033: tensor powers and noninteractive correlation distillation

Let `lambda` be an `r`-fold joining whose every proper marginal is product,
as occurs at a least failed order.  This round asks whether independent
copies of `lambda`, realized by product transformations, let the `r`
parties apply separate fixed local functions and amplify a nonzero top
interaction into an almost deterministic relation.

There are two distinct deterministic notions.  Pairwise independence rules
out nontrivial common data available separately to two parties, but it does
not rule out a deterministic `r`-way parity relation.  Tensor powers do not
bridge this gap.  For the full-support noisy-parity joining, the maximal
normalized `r`-correlation is exactly `|rho|` for every tensor power.  The
proof allows arbitrary functions of all copies at each party, not merely
coordinatewise functions.  Majority/CLT processing destroys the top defect,
while a joint likelihood test can amplify it only by combining different
parties' data and is therefore inadmissible.

## 1. Tensor powers of an off-diagonal cluster

Let `lambda_m` be the `r`-fold off-diagonal joining of `T` at a separated
tuple and suppose, along a subsequence,

```text
lambda_m -> lambda,                                   (1)
```

where every proper marginal of `lambda` is the corresponding product
measure.  For a fixed integer `k>=1`,

```text
lambda_m^(tensor k) -> lambda^(tensor k).              (2)
```

The left side is exactly the off-diagonal joining, at the same time tuple,
of the product transformation

```text
T_k=T times ... times T       on X^k.                 (3)
```

Twofold mixing of `T` implies twofold mixing of every finite `T_k`, by the
rectangle calculation and approximation.  Thus tensor powers retain genuine
off-diagonal provenance for every **fixed** `k`.

They do not change the order of the defect.  A nonproduct `r`-joining of
`T_k` still witnesses failure of order `r`, not failure of twofold mixing.
Any argument using `k=k_m->infinity` must additionally control a changing
system or changing observables; ordinary mixing supplies no uniform
threshold in `k`.

## 2. Maximal multilinear correlation

Put

```text
H_k=L^2_0(X^k,mu^k).
```

Define the maximal normalized `r`-correlation

```text
rho_r^(k)(lambda)
 =sup {| integral product_(i=1)^r F_i d(lambda^k) |:
        F_i in H_k, ||F_i||_2<=1}.                    (4)
```

Because every `(r-1)`-party marginal of `lambda^k` is product, Cauchy--
Schwarz gives

```text
|integral product_i F_i d(lambda^k)|
 <= ||product_(i<r)F_i||_2 ||F_r||_2
 =product_i ||F_i||_2.                               (5)
```

Hence

```text
0<=rho_r^(k)(lambda)<=1.                              (6)
```

If `lambda!=mu^r`, centered rectangle functions show
`rho_r^(1)(lambda)>0`.

When `lambda` has an `L^2(mu^r)` density `1+K`, its top interaction is
orthogonal to every function missing a coordinate, and

```text
rho_r^(1)=sup |<K,F_1 tensor ... tensor F_r>|.         (7)
```

This is the injective, or spectral, Hilbert tensor norm of the interaction
tensor.  Formula (4) remains meaningful for singular joinings, where no
such density exists.

The universal tensor-power relations are only

```text
rho_r^(k+l)>=max(rho_r^(k),rho_r^(l)),
rho_r^(k+l)>=rho_r^(k)rho_r^(l),                      (8)
```

obtained respectively by ignoring copies and by multiplying local
optimizers on disjoint blocks.  In particular, ordinary submultiplicativity
`rho_(k+l)<=rho_k rho_l` is impossible whenever `0<rho_k<1`, because a
party can ignore the new copies.  Arbitrary local functions may entangle
the copies within each party, so multiplicativity of a simple algebraic
tensor does not settle (4).  Whether the monotone limit

```text
rho_r^(infinity)=lim_k rho_r^(k)                      (9)
```

is larger than `rho_r^(1)` is precisely the noninteractive distillation
question.

## 3. Equality and the deterministic sector

The equality case of (5) is exact.

**Lemma 3.1.**  Let real `F_i in H_k` have `||F_i||_2=1`.  Then

```text
|integral product_i F_i d(lambda^k)|=1               (10)
```

if and only if, for one `c in {-1,1}`,

```text
F_r(x_r)=c product_(i<r)F_i(x_i)                     (11)
```

`lambda^k`-almost surely.  More generally,

```text
min_(c in {-1,1})
 ||F_r-c product_(i<r)F_i||_2^2
 =2(1-|integral product_iF_i d(lambda^k)|).           (12)
```

If also `||F_i||_infinity<=1`, equality of their `L^2` norms forces
`|F_i|=1` almost surely, so (11) is a deterministic sign relation.

**Proof.**  In (5), both vectors have norm one.  Equality and the stability
identity (12) are the equality calculation for Cauchy--Schwarz.  The last
claim follows from `E|F_i|^2=1` and `|F_i|<=1`.  QED.

This deterministic sector is not common data.  If two different parties
have functions

```text
G_i(x_i)=G_j(x_j)                                    (13)
```

almost surely, their pair marginal is product, so the two displayed random
variables are independent and equal.  For every measurable set `E`, its
probability is therefore its own square; the common variable is constant.
The same statement holds after every tensor power because pair marginals
remain product.  In particular, two balanced binary local outputs agree
with probability exactly `1/2`, not with probability tending to one.

Thus pairwise independence excludes a Gacs--Korner common factor but allows
the secret-sharing relation (11).  A deterministic XOR joining is the
basic example.

If (10) holds in an off-diagonal cluster and the `F_i` are bounded, (1)
does imply the finite-stage approximate relation

```text
|| U_k^(n_r^m)F_r
   -c product_(i<r)U_k^(n_i^m)F_i ||_2 ->0.           (14)
```

This is still an `r`-time relation with a tuple-dependent product on the
right.  Grouping the first `r-1` parties makes it a two-block relation only
by replacing one block with a moving observable.  No twofold contradiction
follows formally.  For binary relations, eliminating a shape by multiplying
translated checks requires a certificate whose size may grow faster than
the error in (14) decays.

## 4. Exact nondistillation for noisy parity

Fix `r>=3` and `|rho|<=1`.  On fair signs put

```text
lambda_rho(x_1,...,x_r)
 =2^(-r)(1+rho product_i x_i).                        (15)
```

All proper marginals are product.  Equivalently, take independent fair
`X_1,...,X_(r-1)`, independent noise `N` with `E N=rho`, and set

```text
X_r=N product_(i<r)X_i.                               (16)
```

**Theorem 4.1 (exact tensorization).**  For every `k>=1`,

```text
rho_r^(k)(lambda_rho)=|rho|.                          (17)
```

**Proof.**  Expand every local function on the Boolean cube:

```text
F_i(x_i^1,...,x_i^k)
 =sum_(S subset [k]) hat F_i(S) chi_S(x_i).           (18)
```

At one sample coordinate, a product of a nonempty proper subset of the
party signs has mean zero; the product of all `r` signs has mean `rho`.
Consequently

```text
E_(lambda_rho^k) product_i F_i
 =sum_(S subset [k]) rho^|S| product_i hat F_i(S).    (19)
```

Centeredness removes `S=empty`.  Parseval and generalized Holder give

```text
|E product_iF_i|
 <=|rho| sum_(S!=empty) product_i |hat F_i(S)|
 <=|rho| product_i
      (sum_S |hat F_i(S)|^r)^(1/r)
 <=|rho| product_i ||F_i||_2.                         (20)
```

The last inequality uses `r>=2`, so the `ell^r` norm is at most the
`ell^2` norm.  Equality in the supremum is attained by letting every party
use the same singleton character.  QED.

The theorem permits arbitrary local processing of all `k` copies.  It is
not restricted to products, low-degree functions, or symmetric functions.
Therefore:

```text
0<|rho|<1  => no tensor power approaches a deterministic relation;
|rho|=1    => the source already has a deterministic r-parity relation.
```

Taking parity across all copies gives only `rho^k`, which is worse.  The
optimal strategy may simply ignore all but one copy.

## 5. Majority and the CLT wash out the interaction

Majority does not evade Theorem 4.1.  More generally, let one iid sample be
a bounded `r`-vector `(Z_1,...,Z_r)` with centered, variance-one,
pairwise-independent coordinates.  Then

```text
(k^(-1/2)sum_j Z_1^j,...,k^(-1/2)sum_j Z_r^j)
```

converges by the multivariate CLT to a Gaussian vector with identity
covariance, hence to independent standard Gaussians.  Applying separate
sign/threshold functions is legitimate because the Gaussian boundary has
measure zero.  Balanced majority outputs therefore have joint centered
product tending to zero.

For noisy parity this holds even when `rho=1`: majority destroys a
deterministic coordinatewise parity relation, whereas parity aggregation
preserves the deterministic case but multiplies noisy biases to `rho^k`.
Neither operation distills `0<|rho|<1`.

## 6. Why a joint likelihood test is inadmissible

For `rho!=0`, the product measures `lambda_rho^k` and
`(uniform^r)^k` become asymptotically distinguishable by a likelihood-ratio
test.  At sample `j`, however, the likelihood contribution is

```text
1+rho product_i x_i^j.                               (21)
```

Computing it requires combining the data of all parties.  Majority of the
edge signs `product_i x_i^j` estimates the noise and amplifies the joint
distinguishability, but no single party can form even one edge sign.

An admissible correlation test has the separated form

```text
product_i F_i(x_i^1,...,x_i^k),                       (22)
```

or a multilinear combination analyzed one separated term at a time.
Theorem 4.1 optimizes exactly (22) and bounds it by `|rho|`.  Allowing a
coupled likelihood function of all parties would discard the
noninteractive constraint and does not produce fixed observables located in
the individual coordinates of an off-diagonal joining.

## 7. Off-diagonal provenance does not turn distillation into twofold mixing

For each fixed `k`, any local `F_1,...,F_r` chosen for `lambda^k` are fixed
observables of the mixing product system `T_k`.  Their limiting interaction
along the original time sequence is exactly the value under `lambda^k`.
Thus a hypothetical amplification `rho_r^(k) close to 1` would create an
almost deterministic `r`-fold off-diagonal relation for `T_k`.

It would not by itself create a twofold correlation.  The last party is
related to the coalition of the other parties, and that coalition occupies
`r-1` moving times.  Treating it as one observable is the same moving-block
quantifier error as in the cumulant grouping route.

Nor may one choose `k=k_m` and local codes depending on the stage.  The
definition of mixing fixes the probability system and observables before
the time tends to infinity.  Passing to the countable product would require
exhibiting actual fixed limiting functions in `L^2` and proving that the
finite codes converge to them.  An arbitrary sequence of unrelated local
codes on growing products supplies no such convergence.

The deterministic case (14) might become useful if one independently
proved a uniform elimination theorem for fixed-observable off-diagonal
relations.  Tensor powers provide no such theorem, and Theorem 4.1 shows
that a general noisy defect cannot even be driven into that case.

## 8. Further exact tests

### 8.1 Polynomial secret shares

Let `P` be a random polynomial over `F_q` of degree at most `r-2`, observed
at `r` distinct points.  Every `r-1` shares are independent uniform, while
there are nonzero coefficients `c_i` such that

```text
sum_i c_i P(t_i)=0.                                   (23)
```

Applying a nontrivial additive character gives unit-modulus local functions
whose product is one.  Hence `rho_r^(1)=1`, while every two parties still
have no nontrivial common function.  Tensoring preserves a secret-sharing
relation but does not turn it into pairwise common data or a twofold
obstruction.

### 8.2 The moving Bernoulli internal-power model

The R-017 joining consists of Bernoulli processes

```text
Z_j=X_jY_jN_j,       E N_j=rho,                       (24)
```

with `X,Y,N` independent iid.  For `k` independent copies, allow each party
an arbitrary `L^2` function of its **entire** `k` process trajectories.
Walsh expansion is now indexed by finite subsets of `Z times [k]`; the same
calculation as (19)--(20) gives maximal three-correlation exactly `|rho|`.
Thus this internal-hyperpower test passes the strongest noninteractive
nondistillation bound.  Its observables move with the stage, so it is not a
counterexample with fixed diagonal observables.

## 9. Exact outcome

Tensor powers expose a clean dichotomy:

```text
common data accessible to two parties:
    impossible under pairwise product marginals unless constant;

deterministic r-way secret-sharing sector:
    possible, rho_r=1, but remains an r-time moving-block relation;

full-support noisy-parity sector:
    rho_r^(k)=|rho| for every k and is not distillable;

joint statistical distinguishability:
    amplifiable only by forbidden cross-party likelihood tests.
```

For a general pairwise-independent joining, the stabilized quantity (9)
may depend on more detailed interaction structure; no universal
submultiplicativity follows from the hypotheses.  Even a successful
distillation to the deterministic sector would still require a new theorem
turning a coalition at moving times into a fixed twofold observable.  The
noisy-parity theorem shows that tensor-power amplification cannot be the
general route to that theorem.
