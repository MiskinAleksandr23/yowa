# R-691: configuration ghosts, Roe compactness, and the propagation loss

## 0. Scope and verdict

Fix a least failed order `r>=3`, fixed bounded centered observables, and an
arbitrary signed pairwise-separated row.  There are three natural coarse
objects, and keeping them distinct is decisive.

1.  On each ordered gap chamber the joint cumulant is a bounded scalar
    function `k_sigma` on `N^(r-1)`.  Diagonal multiplication by
    `k_sigma` has propagation zero and therefore already belongs to the
    uniform Roe algebra.  Lower-order mixing makes `k_sigma` vanish at
    every fixed proper collision face.  After those face limits are used,
    the desired order-`r` conclusion is exactly

    ```text
    k_sigma in c_0(N^(r-1)).                              (0.1)
    ```

    Thus a bad row makes the diagonal operator noncompact **and
    non-ghost**.  Property A does not turn it into a ghost.

2.  For `r=3`, both the gap-gap array and the interior-endpoint array are
    completely bounded Schur-multiplier symbols, with an exact Hilbert
    factorization independent of the gaps.  They need not be bounded
    operators as scalar matrices.  Schur multiplication preserves the
    support of a finite-propagation input, so it only samples bounded
    endpoint separation.  Sampling the target entries requires an
    unbounded-propagation partial isometry.

3.  One can always dilute a nonzero bad diagonal into growing rank-one
    blocks.  The resulting operator is a noncompact ghost.  On `Z`, or on
    any property-A bounded-geometry space, it cannot belong to the uniform
    Roe algebra.  In the explicit interval model it is not even
    quasi-local, and every propagation-`R` approximation stays a fixed
    distance away.  The spreading map must have supports of unbounded
    radius; bounded geometry gives an elementary capacity obstruction to
    any local dilution.

The exact property-A ghost theorem is proved below rather than imported as
a slogan.  Its hypothesis is membership in the uniform Roe algebra.  The
closed crossed-product word has propagation zero only after all long jumps
have cancelled, leaving a moving multiplication coefficient; retaining
the intermediate path has propagation comparable to the configuration
diameter.  Neither presentation supplies the missing quasi-local scalar
operator.

Several stresses make the frontier sharp.  A bounded sign observable in a
Bernoulli shift can have an unbounded orbit Toeplitz matrix, even though the
system is mixing of all orders.  The same occurs for a bounded sign in a
mixing Gaussian system with singular Rajchman spectrum.  Fourier decay can
be arbitrarily slow.  Fixed Bernoulli monomials, by contrast, vanish
exactly outside a finite collision set.  Row-dependent readers can force a
unit top correlation even on a zero-entropy mixing system, but they move
with the row and hence do not satisfy the fixed-observable quantifier.

No order descent or unrestricted multiple-mixing conclusion is claimed.

---

## 1. Signed rows, chambers, and the least-order cumulant

Let `U^n f=f o T^n`.  Common translation is harmless:

```text
int product_i U^(n_i+c)f_i dmu
 =int U^c(product_i U^n_i f_i)dmu
 =int product_i U^n_i f_i dmu.                           (1.1)
```

For a tuple of distinct integers, let `sigma in S_r` be the unique ordering

```text
n_(sigma(0))<n_(sigma(1))<...<n_(sigma(r-1)).             (1.2)
```

Translate the first time to zero and put

```text
g_j=n_(sigma(j))-n_(sigma(j-1)) in N,       1<=j<r,
s_0=0,  s_j=g_1+...+g_j.                                  (1.3)
```

Then

```text
min_(i<j)|n_i-n_j|=min_j g_j.                             (1.4)
```

This handles negative and interlaced original times without changing a
role: `sigma` records which fixed observable occupies each ordered site.
There are only `r!` chambers, so every bad sequence has a bad subsequence
in one fixed chamber.

Assume `r` is the least failed order.  Thus orders `2,...,r-1` hold.  A
failure for sets yields, after centering the indicators, bounded centered
`f_0,...,f_(r-1)` and a separated row on which

```text
C_sigma(g)=int product_(j=0)^(r-1) U^(s_j)f_(sigma(j)) dmu (1.5)
```

does not tend to zero.  Indeed, expansion of each indicator into its mean
and centered part leaves only correlations of proper subsets, which tend
to zero by minimality, and the full centered term.

For random variables `Y_0,...,Y_(r-1)`, write their joint cumulant as

```text
cum(Y_0,...,Y_(r-1))
 =sum_(pi in Part([r])) (|pi|-1)!(-1)^(|pi|-1)
      product_(B in pi) E product_(i in B)Y_i.             (1.6)
```

Define the chamber cumulant

```text
k_sigma(g)=cum(U^(s_0)f_(sigma(0)),...,
                   U^(s_(r-1))f_(sigma(r-1))).            (1.7)
```

It is bounded by a constant depending only on `r` and the fixed sup norms.

### Proposition 1.1 (top moment and cumulant agree in the deep cone)

If `min_j g_j -> infinity`, then

```text
k_sigma(g)-C_sigma(g) ->0.                                (1.8)
```

#### Proof

The one-block partition in (1.6) is `C_sigma(g)`.  Every other partition
has only blocks of size less than `r`.  For a nonsingleton block, its sites
remain pairwise separated, so lower-order mixing makes its moment the
product of the means, hence zero.  A singleton moment is exactly zero.
Every remaining partition term therefore tends to zero.  `QED`

### Proposition 1.2 (every fixed proper collision face vanishes)

Let a subset of the gaps tend to infinity and let every other gap be fixed.
If at least one but not all gaps tend to infinity, then

```text
k_sigma(g)->0.                                             (1.9)
```

The assertion is uniform when the nondiverging gaps range in a fixed
finite set.

#### Proof

The diverging gaps divide the ordered roles into `q` consecutive clusters,
where

```text
2<=q<=r-1.                                                 (1.10)
```

The pattern inside each cluster is fixed.  For any subset of the `r`
variables, group its variables by the occupied clusters.  If it occupies
`q' >=2` clusters, its moment is a `q'`-fold correlation of fixed bounded
cluster products at pairwise-separated cluster starts.  Since
`q'<=q<=r-1`, lower-order mixing makes this moment converge to the product
of its within-cluster moments.  If it occupies one cluster there is
nothing to take to a limit.

Consequently all subset moments converge to the moments of the product
coupling of the `q` cluster vectors.  Formula (1.6) is a finite polynomial
in those moments.  A joint cumulant is zero when its arguments split into
two nonempty independent families: this follows at once by writing it as
the coefficient of `z_0...z_(r-1)` in

```text
log E exp(sum_i z_iY_i),                                  (1.11)
```

whose logarithm is additive under an independent split.  The limiting
product coupling has such a split, proving (1.9).  A finite collection of
fixed internal patterns gives the stated uniformity.  `QED`

The word **fixed** in Proposition 1.2 is essential.  It gives no uniform
estimate when an internal reader or an internal gap is chosen after the
remote gaps.

### Corollary 1.3 (the exact configuration-space reduction)

Under least-order minimality, order `r` mixing is equivalent to

```text
k_sigma in c_0(N^(r-1)) for every sigma in S_r.            (1.12)
```

#### Proof

The forward implication follows from Proposition 1.1 in the all-diverging
case and Proposition 1.2 in every proper-face case.  More explicitly, from
any sequence leaving finite subsets of `N^(r-1)`, extract a subsequence on
which each integer coordinate is either constant or tends to infinity.
If all coordinates tend to infinity, use order `r`; if some but not all do,
use Proposition 1.2.  The case in which all are constant does not escape.

Conversely, (1.12), Proposition 1.1, and the finitely many chambers give
the centered order-`r` limit for every signed separated row.  Expanding
indicators back from their centered parts gives the set formulation. `QED`

Thus (1.12) is a precise reduction, not a proof of the missing deep-cone
limit.

---

## 2. The first coarse operator is already local, but not a ghost

Let

```text
Gamma=S_r times N^(r-1)                                  (2.1)
```

with the disjoint-union product metric, and define

```text
D_k delta_(sigma,g)=k_sigma(g)delta_(sigma,g).             (2.2)
```

Then

```text
||D_k||=sup_(sigma,g)|k_sigma(g)|,
prop(D_k)=0.                                               (2.3)
```

Hence `D_k` belongs to the uniform Roe algebra before any mixing is used.
For a diagonal multiplication operator on a countable proper discrete
space, the following are equivalent:

```text
D_k compact  <=>  D_k is a ghost  <=>  k in c_0(Gamma).   (2.4)
```

Indeed, compactness of a diagonal is exactly convergence of its diagonal
entries to zero.  The ghost condition tested at `x=y` says the same thing.

By Corollary 1.3, a least bad row makes `D_k` a propagation-zero,
noncompact, **non-ghost** operator.  Property A only says that a ghost
inside the uniform Roe algebra is compact; it has no mechanism which first
makes (2.2) a ghost.  Sparse support does not help.  For example

```text
h(a,b)=1_(a=b=N_j for some j),       N_j -> infinity       (2.5)
```

is separately `c_0` in each coordinate, has zero-density or arbitrarily
superlacunary support if desired, and diagonal multiplication by `h` has
propagation zero.  It is nevertheless a noncompact non-ghost projection.
This is an abstract kernel stress, not a claimed dynamical correlation.

---

## 3. The exact property-A ghost theorem

Let `X` be a uniformly discrete bounded-geometry metric space.  Write

```text
N_R=sup_(x in X)|B(x,R)|<infinity.                         (3.1)
```

An operator on `ell^2(X)` has propagation at most `R` if `T_(xy)=0` when
`d(x,y)>R`.  The uniform Roe algebra `C_u^*(X)` is the norm closure of the
finite-propagation operators.  A bounded operator is a ghost if for every
`epsilon>0` there is a finite `F subset X` such that

```text
|T_(xy)|<epsilon whenever x,y notin F.                    (3.2)
```

For bounded operators this standard two-indices-escaping definition is
equivalent to the apparently stronger version in which the inequality is
required whenever **either** index is outside a finite set.  Starting from
`F`, each of its finitely many rows and columns is an `ell^2` vector and
hence is `c_0`; enlarge `F` to control those finitely many rows and columns.
If an index lies in the added part but not the original `F`, the original
two-indices condition applies.  Thus no choice between the two common
wordings changes any conclusion below.

Property A may be stated in the following positive-kernel form.  There are
positive definite kernels `p_n:X times X -> C` such that

```text
p_n(x,x)=1,
p_n(x,y)=0 when d(x,y)>S_n,
sup_(d(x,y)<=R)|1-p_n(x,y)| ->0 for every fixed R.         (3.3)
```

### Theorem 3.1 (property A kills uniform-Roe ghosts)

If `X` has bounded geometry and property A, then every ghost

```text
T in C_u^*(X)                                             (3.4)
```

is compact.

#### Proof

A normalized positive definite kernel defines a unital completely positive
Schur contraction

```text
M_p(T)_(xy)=p(x,y)T_(xy).                                 (3.5)
```

First let `S` have propagation `R`.  Put

```text
delta_n=sup_(d(x,y)<=R)|1-p_n(x,y)|.
```

Every row and column of `(M_(p_n)-I)S` has at most `N_R` entries, each of
absolute value at most `delta_n||S||`.  The Schur test gives

```text
||(M_(p_n)-I)S||<=N_R delta_n||S|| ->0.                   (3.6)
```

For general `T in C_u^*(X)`, approximate it in norm by such an `S` and use
the contractivity of `M_(p_n)` to obtain

```text
||M_(p_n)(T)-T|| ->0.                                     (3.7)
```

The operator `M_(p_n)(T)` has propagation at most `S_n` and remains a
ghost.  A finite-propagation ghost is compact: outside a finite set its
entries are below `epsilon`; after also retaining the finite
`S_n`-neighborhood of that set, the discarded tail has row and column sums
at most `N_(S_n)epsilon`, hence norm at most that number.  It is therefore
a norm limit of finite matrices.  Equation (3.7) writes `T` as a norm limit
of compact operators.  `QED`

For `X=Z^d`, property A is completely explicit.  With the `ell^infinity`
metric, put

```text
xi_x=|[-L,L]^d|^(-1/2) 1_(x+[-L,L]^d),
p_L(x,y)=<xi_x,xi_y>.                                    (3.8)
```

Then `p_L` is positive definite, has propagation `2L`, and for
`||x-y||_infinity<=R`,

```text
p_L(x,y)>=1-dR/(2L+1).                                   (3.9)
```

Thus (3.3) holds.  Finite unions of chambers cause no change.

The membership condition in (3.4) cannot be omitted.  Section 7 gives a
noncompact ghost on `Z` which is not quasi-local and not in `C_u^*(Z)`.

---

## 4. The triple kernel is a Schur multiplier, not an operator matrix

Take one ordered triple at positions

```text
0<a<a+b,       a,b in N,                                (4.1)
```

and bounded centered complex functions `f_0,f_1,f_2`.  Put

```text
C(a,b)=int f_0 (U^a f_1)(U^(a+b)f_2)dmu.                 (4.2)
```

Shifting by `-a` gives the exact factorization

```text
C(a,b)=<xi_a,eta_b>_(L2),
xi_a=conjugate((U^(-a)f_0)f_1),
eta_b=U^b f_2.                                           (4.3)
```

Consequently

```text
sup_a||xi_a||_2 <=||f_0||_2||f_1||_infinity,
sup_b||eta_b||_2=||f_2||_2.                              (4.4)
```

A matrix `m_(xy)=<xi_x,eta_y>` with uniformly bounded Hilbert vectors is a
completely bounded Schur multiplier on `B(ell^2)`.  Indeed, the diagonal
maps

```text
V delta_x=delta_x tensor xi_x,
W delta_y=delta_y tensor eta_y                            (4.5)
```

satisfy `M_m(A)=V^*(A tensor I)W` (up to the harmless inner-product
convention), and hence

```text
||M_C||_cb<=||f_0||_2||f_1||_infinity||f_2||_2.           (4.6)
```

There is a second, coarse-geometrically more tempting indexing.  On all of
`Z times Z` put

```text
J_(a,c)=int f_0(U^a f_1)(U^c f_2)dmu.                     (4.7)
```

Then one has

```text
J_(a,c)=<conjugate(f_0U^a f_1),U^c f_2>.                  (4.8)
```

Thus `J` is again a completely bounded Schur symbol, with a gap-independent
bound.  The desired chamber is the subset `c>a` with `b=c-a`; no
triangular truncation is applied.  (The infinite triangular projection is
not a bounded Schur multiplier on `B(ell^2)`, which is another reason not
to insert it.)  For fixed `a`, (4.2) tends to zero as `b->infinity` by mixing the
fixed product `(U^(-a)f_0)f_1` against `U^b f_2`.  For fixed `b`, it tends
to zero as `a->infinity` by mixing `U^(-a)f_0` against the fixed product
`f_1U^b f_2`.  These are exactly the two fixed collision faces.

None of (4.3)--(4.8) says that the scalar matrix `C` or `J` is a bounded
operator on `ell^2`.  Uniformly bounded entries and a Schur-multiplier
factorization are different from operator boundedness.

If `J` were a quasi-local bounded operator, the triple problem would be
finished.  Quasi-locality says that for every `epsilon>0` some `R` has

```text
||1_A J 1_B||<epsilon whenever d(A,B)>R.                  (4.9)
```

Taking singleton sets gives `|J_(a,c)|<epsilon` whenever `|c-a|>R`.
Since the second gap is `b=c-a->infinity`, every separated triple would
have zero correlation.  Thus quasi-locality here is a theorem-strength
new estimate, not a consequence of the Schur factorization.

There is also a simple support obstruction.  Schur multiplication never
enlarges support.  If `A` has propagation `R`, then

```text
prop(M_J(A))<=R,                                          (4.10)
```

so `M_J(A)` samples only entries with `|c-a|<=R`, precisely a bounded-gap
collision sector.  To sample a bad sequence `(a_m,c_m)` with
`c_m-a_m->infinity`, one needs a partial isometry having entries at those
pairs.  That partial isometry has unbounded propagation and is not
quasi-local.  The cb Schur multiplier therefore acts perfectly on the Roe
algebra while the Roe algebra never queries the target coefficients.

For general `r`, any split of the roles into two nonempty groups gives the
same exact Hilbert factorization

```text
int product_i U^(n_i)f_i
 =<conjugate(product_(i in I)U^(n_i)f_i),
             product_(j in J)U^(n_j)f_j>,                 (4.11)
```

with a uniform norm bound after one bounded factor on each side is placed
in `L2`.  Hence every two-block flattening is a cb Schur symbol.  This
retains no propagation estimate between the two configuration index sets.

---

## 5. Crossed-product provenance and what propagation forgets

Let `A=L^infinity(X)` and let `uau^*=U(a)` in `A crossed_product Z`.  The
triple correlation is the trace of the closed word

```text
W_(a,b)=f_0u^a f_1u^b f_2u^(-(a+b)),
tau(W_(a,b))=C(a,b).                                      (5.1)
```

There are two incompatible coarse readings of (5.1).

* In the regular crossed-product representation the final group exponent
  is zero.  Thus the closed word is the multiplication operator

  ```text
  f_0(U^a f_1)(U^(a+b)f_2),                               (5.2)
  ```

  with propagation zero in the group coordinate.  But `(5.2)` is a
  different moving coefficient for every `(a,b)`.  Packaging the words
  diagonally gives a propagation-zero operator with infinite-dimensional
  fiber `L2(X)`.  Its blocks are generally not compact, so it is not a
  scalar uniform-Roe operator with locally compact coefficients.  Taking
  the trace of each block gives the analogous correlation diagonal.
  Applying the finite cumulant polynomial (1.6) to the corresponding
  subwords gives (2.2), whose ghostness is the desired conclusion.

* If one retains the intermediate path through exponents
  `0,a,a+b,0`, its propagation or localization length is at least the
  configuration diameter.  Along a separated row this tends to infinity.
  There is no uniform finite-propagation representative.

A norm-convergent sum of such moving paths can be forced by coefficients
`alpha_g` with `sum_g |alpha_g|<infinity`; truncating the sum then gives a
Roe approximation.  But `alpha_g->0`, so the weighting suppresses every
escaping bad coefficient.  Without a summability or norm-tail estimate,
the crossed-product identities do not provide a single Roe element.

Thus one-`Z` provenance supplies exact algebraic words and exact
propagation cancellation, but no origin-sensitive estimate connecting a
large interior correlation to a quasi-local scalar kernel.

---

## 6. Spectral stresses: bounded observables need not give bounded matrices

The basic obstruction already appears for an orbit Gram matrix.

### Proposition 6.1 (exact Toeplitz boundedness criterion)

Let `nu` be a finite positive measure on the circle and define on finitely
supported vectors on `Z`

```text
G_(jk)=hat(nu)(j-k).                                      (6.1)
```

Then `G` extends to a bounded operator on `ell^2(Z)` if and only if

```text
nu=w dm with w in L^infinity(m).                          (6.2)
```

In that case `||G||=||w||_infinity`.

#### Proof

For `q(z)=sum_j c_jz^j`,

```text
sum_(j,k) conjugate(c_j)G_(jk)c_k=int |q|^2 dnu.           (6.3)
```

If `G` is bounded by `M`, (6.3) is at most
`M int|q|^2dm`.  Uniformly approximate the square root of any nonnegative
continuous function by trigonometric polynomials.  It follows that
`int phi dnu<=M int phi dm` for every nonnegative continuous `phi`, hence
`nu<=M m`.  Conversely, (6.2) inserted in (6.3) gives boundedness, and
standard approximation to an essential supremum gives equality of norms.
`QED`

### 6.1 A bounded Bernoulli observable with unbounded Toeplitz Gram matrix

Let `(X_j)_(j in Z)` be iid standard real Gaussians under the two-sided
Bernoulli shift.  Choose real `a in ell^2(Z)` so that its Fourier series
`A` is in `L2(T)` but `w=|A|^2` is unbounded; for example, after
normalization take

```text
A(theta)=|theta|^(-alpha),       0<alpha<1/2.              (6.4)
```

Put

```text
Y_0=sum_j a_jX_j,       f=sign(Y_0).                       (6.5)
```

The series converges in `L2`, `f` is a centered bounded sign, and the
spectral measure `mu_Y` of `Y_0` has density `w`.  Expand the sign in
orthonormal Hermite polynomials.  Only odd degrees occur, all covariance
weights are nonnegative, and the first-chaos coefficient has square
`2/pi`.  Therefore the spectral measure `nu_f` of `f` is

```text
nu_f=sum_(q odd) beta_q mu_Y^(*q),
beta_q>=0,       beta_1=2/pi,                              (6.6)
```

so, as positive measures,

```text
nu_f >=(2/pi)mu_Y.                                        (6.7)
```

Its density is unbounded.  Proposition 6.1 says that the scalar matrix

```text
[<U^j f,U^k f>]_(j,k in Z)                                (6.8)
```

is not a bounded operator on `ell^2(Z)`.  Nevertheless the underlying
transformation is Bernoulli and hence mixing of all orders, and every
individual coefficient in (6.8) tends to zero.  Thus even the strongest
dynamical behavior does not convert generic fixed bounded orbit
coefficients into a bounded Toeplitz operator.

The singular version is equally sharp.  Let `mu` be a real symmetric
singular Rajchman probability measure and take the stationary real Gaussian
shift with spectral measure `mu`.  It is mixing because
`hat(mu)(n)->0`.  For the bounded coordinate sign, the same Hermite
calculation gives `nu_f >=(2/pi)mu`, so its Toeplitz Gram form is unbounded.
The only imported background fact here is the classical existence of
singular Rajchman probability measures; no multiple-mixing assertion is
drawn from it.

### 6.2 No rate can be extracted from mixing

Let `rho(n)>0` be any proposed rate with `rho(n)->0`.  Choose distinct
integers `N_j` so large that `rho(N_j)<2^(-j-2)` and set

```text
w(theta)=1+sum_(j>=1)2^(-j)cos(N_j theta).                 (6.9)
```

The series converges uniformly, `0<=w<=2`, and

```text
hat(w)(N_j)=2^(-j-1)>rho(N_j).                            (6.10)
```

Hence even absolutely continuous, bounded spectral densities have no
universal Fourier-decay rate.  Any finite-propagation truncation argument
which needs a rate uniform in the fixed observables has introduced an
extra hypothesis.

---

## 7. Diluting a bad diagonal produces a non-Roe ghost

Let `(z_m)` be any sequence of configurations and let bounded scalars
`lambda_m` satisfy

```text
|lambda_m|>=delta>0.                                      (7.1)
```

Choose disjoint intervals `I_m subset Z` with lengths `L_m->infinity`,
placed successively farther out, and let `P_m` be projection onto the
normalized constant vector on `I_m`.  Define

```text
G=direct_sum_m lambda_m P_m on ell^2(Z).                  (7.2)
```

### Proposition 7.1 (exact dilution and its propagation defect)

The operator `G` is a noncompact ghost.  It is not quasi-local, does not
belong to `C_u^*(Z)`, and for all sufficiently large `m`, every operator
`B` of propagation at most `R<L_m/3` satisfies

```text
||G-B|| >= |lambda_m| sqrt(|A_m^-||A_m^+|)/L_m,            (7.3)
```

where `A_m^-` and `A_m^+` are the first and last thirds of `I_m`.  In
particular its factor multiplying `|lambda_m|` tends to `1/3`.

#### Proof

Inside `I_m`, every matrix entry of `lambda_mP_m` has modulus
`|lambda_m|/L_m`; distinct blocks do not interact.  After discarding
finitely many early intervals, all entries are arbitrarily small, so `G`
is a ghost.  The orthogonal unit vectors constant on `I_m` have images of
norm `|lambda_m|>=delta`; hence `G` is not compact.

Write `q_m=floor(L_m/3)` and take exactly `q_m` points at each end.  Their
distance is

```text
L_m-2q_m+1 > L_m/3 > R.                                  (7.4)
```

Thus `1_(A_m^-)B1_(A_m^+)=0`, whereas

```text
||1_(A_m^-)G1_(A_m^+)||
 =|lambda_m|q_m/L_m.                                      (7.5)
```

This proves (7.3), since `sqrt(|A_m^-||A_m^+|)=q_m`, and violates
quasi-locality with, for example, `epsilon=delta/4`.  For every fixed
finite-propagation `B`, letting `m->infinity` even gives
`||G-B||>=delta/3`.  It directly excludes norm approximation by
finite-propagation operators, so `G notin C_u^*(Z)`.  This agrees with
Theorem 3.1. `QED`

Taking `lambda_m=k_(sigma_m)(g_m)` turns any hypothetical bad row into
(7.2).  The construction is purely a compiler: it has discarded the
dynamical location and inserted growing averaging blocks.  Proposition 7.1
shows exactly why it cannot supply the missing Roe membership.

There is a local capacity obstruction behind the example.  If `X` has
bounded geometry and a unit vector `v` is supported in `B(x,R)`, then

```text
max_y |v(y)|^2 >=1/|B(x,R)| >=1/N_R.                      (7.6)
```

Consequently a rank-one block `|v><v|` has a diagonal coefficient at least
`1/N_R`.  An escaping family of norm-one blocks, with scalar weights
bounded away from zero and supports in balls of one fixed radius, can never
be a ghost.  On `Z^d`, `N_R=O_d(R^d)`, so diluting all
entries below `epsilon` requires radius at least a constant multiple of
`epsilon^(-1/d)`.  Even on spaces of exponential ball growth the required
radius grows at least logarithmically with block capacity.  The
``log-capacity spike'' still has unbounded propagation; slow growth is not
finite propagation.

---

## 8. Concrete dynamical and finite-model tests

### 8.1 Fixed Bernoulli orbit monomials

On a Bernoulli shift with independent Rademacher coordinates indexed by
`Z times D`, let

```text
f_S(x)=product_(q in S)x_q                                   (8.1)
```

for a fixed finite nonempty support `S`.  For fixed monomials
`f_(S_0),...,f_(S_(r-1))`, their shifted product has expectation one
exactly when the symmetric difference of all shifted supports is empty,
and zero otherwise.  Once the ordered gaps exceed one fixed cross-offset
span of the finitely many supports, the shifted supports are disjoint and
the correlation is exactly zero.  Hence the chamber kernel has finite
support in the deep cone.  This test confirms the chamber normalization
and shows that local readers really do give a Roe-local object.

### 8.2 Moving readers can fake a permanent spike

Let a nonatomic probability space carry two independent Rademacher
functions `g,h`; then `g,h,gh` are centered signs.  For arbitrary times
`0,a_m,c_m`, define row-dependent observables

```text
f_0^(m)=g,
f_1^(m)=U^(-a_m)h,
f_2^(m)=U^(-c_m)(gh).                                     (8.2)
```

Then

```text
int f_0^(m)(U^a_m f_1^(m))(U^c_m f_2^(m))dmu=1.           (8.3)
```

This works for every invertible measure-preserving `T`; choosing a known
nonatomic zero-entropy mixing automorphism shows that entropy gives no
protection against moving readers.  Equation (8.3) is not a counterexample:
the second and third observables depend on `m`.  It is the exact quantifier
error committed by a propagation approximation whose local coefficient is
chosen after the configuration.

### 8.3 Sparse and block stresses

The superlacunary diagonal (2.5) satisfies fixed-row and fixed-column
decay, is a completely contractive Schur symbol, and has propagation zero
as an operator.  It is not a ghost.  The rank-one block operator (7.2) is a
ghost with entries tending to zero and persistent block norm, but it has
unbounded propagation and fails quasi-locality.  These two examples lie on
opposite sides of the exact missing conversion:

```text
nonzero point spikes + locality       -> non-ghost;
entrywise dilution + persistent norm -> nonlocal ghost.     (8.4)
```

Neither example is asserted to be the fixed-observable correlation field
of one mixing `Z`-automorphism.  Their role is to falsify generic coarse
lemmas which omit that origin.

---

## 9. Cross-check against the existing operator families

This comparison was made only after the preceding construction and stresses
were derived.

* R-078 (`coarse_fredholm_compression_notes.md`) obtains, after
  sequence-dependent gliding-hump selection, scalar-plus-trace-class
  compression corners.  Its property-A diagnosis concerns the surviving
  constant diagonal.  R-691 instead keeps the entire ordered configuration
  lattice and proves that the natural cumulant diagonal is local but
  non-ghost precisely at a failure.  The growing-block compiler in Section
  7 supplies the complementary nonlocal-ghost stress.

* R-579 (`operator_diagonal_factorization_r579.md`) gives exact projective,
  Haagerup, and crossed-product coefficient factorizations and identifies
  the unbounded Hilbert diagonal.  Equations (4.3)--(4.11) refine a
  different flattening: the scalar arrays are cb Schur symbols.  The
  spectral criterion in Section 6 shows why that fact still does not make
  them scalar bounded operators.

* R-142 (`cyclic_operator_local_universality.md`) shows that moving powers
  of one mixing unitary can have the full local `Z^d` operator calculus.
  That is consistent with the sparse diagonal stress (2.5).  R-691's new
  coarse ledger isolates the further point that a Roe element of bounded
  propagation cannot even sample the endpoint-separated entries of the
  Schur symbol.

No lemma from those reports supplies the missing ghost conversion, and no
result here strengthens their conclusions into multiple mixing.

---

## 10. All orders, induction audit, and the exact frontier

The chamber and cumulant construction is valid for every finite `r`.
It loses neither negative times nor interlaced roles, and (1.4) is the full
pairwise-separation quantifier.  Minimality supplies every fixed proper
face by Proposition 1.2, not merely arithmetic progressions or a
subsequence limit.  What remains is exactly the all-gap interior.

The strongest exact consequences of the coarse/operator route are:

1. every least-order defect is a bounded cumulant function whose proper
   fixed faces vanish;
2. its diagonal operator is an honest propagation-zero uniform-Roe
   operator, and compactness/ghostness is equivalent to the desired
   all-gap decay after the lower-order faces are included;
3. every two-block flattening of the correlation is a uniformly cb Schur
   multiplier;
4. property A forces compactness only after a genuine ghost has been shown
   to lie in the uniform Roe algebra;
5. the canonical growing-block dilution from a bad diagonal to a
   noncompact ghost loses quasi-locality quantitatively as in
   (7.3)--(7.5), while every uniformly local rank-one dilution is excluded
   by the capacity bound (7.6).

There are two possible-looking missing assertions, and both have theorem
strength.

```text
(A) prove directly that the configuration cumulant diagonal is a ghost;
(B) construct from it a noncompact ghost while preserving uniform-Roe
    membership from the one-Z origin.                                    (10.1)
```

Assertion (A) is (0.1), hence is the desired order-`r` statement.
Assertion (B), combined with Theorem 3.1, would rule out every bad row and
therefore also prove the desired statement.  The crossed-product word,
Schur factorization, lower-face limits, and finite-propagation truncations
do not prove (B).  Proposition 7.1 and the spectral examples show why the
obvious compilers and matrix realizations fail.

A reopening of this route would require a genuinely origin-sensitive
localization identity which controls moving intermediate multiplication
coefficients in operator norm while keeping propagation bounded.  It must
do more than give entrywise face decay, a cb Schur norm, an `ell^1`-weighted
sum, or a row-dependent finite truncation.  No such identity is established
here.
