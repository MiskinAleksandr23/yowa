# R-418: proper-face cumulants and the Gaussian/chaos law gap

> **R-435 scope correction.**  The cumulant and Gaussian/chaos results
> below are exact for an abstract hierarchy in which the very blocks
> averaged by `J_(d,a)` have product law on every proper family at every
> level.  This hypothesis is not certified for the literal newest-outer
> `J_(d,a)` faces of R-151/R-394.  Proper-product blocks occur in the oldest
> innermost slab direction, while the full cochannel recursion uses newest
> outer faces.  Thus Theorem 4.1 and Corollary 4.2 are abstract conditional
> comparison theorems, not physical theorems about the current one-`T`
> common-word hierarchy.

> **R-438 update.**  The abstract proof below still must not be read as a
> theorem that complete newest-outer face algebras are proper-product.
> Nevertheless its *uniform complete-grid moment conclusions* are physical.
> Before any limit, the literal word average is a composition
> `R_(m_d)...R_(m_1)` of commuting normalized Koopman polynomials.  R-438
> applies the base proper-product row law in the actual innermost limit,
> with all outer scales fixed, and proves the common/independent fourth laws
> without outer-face independence or a limit exchange.

## 0. Scope and outcome

Let `r>=3` and assume an abstract recursively proper-block hierarchy: at
each step the `r` blocks being averaged have product law on every proper
collection.  This is stronger than pairwise Hilbert orthogonality.  In this
setting normalized block sums have an exact low-cumulant recursion.

The main conclusions are as follows.

1. Every scalar cumulant of order `k<r` is multiplied by

   ```text
   r^(1-k/2)                                           (0.1)
   ```

   at each face-averaging level.
2. Fourth moments are uniformly bounded at every arity.  For `r>=5` the
   recursion is exact:

   ```text
   E Z_d^4=3 sigma^4+r^(-d)(E Z_0^4-3 sigma^4).       (0.2)
   ```

3. For `r>=5`, every finite vector of normalized face averages converges in
   joint moments through degree four to the Gaussian vector with the same
   covariance.
4. Let `s=r-1` and let `y` be a nonzero finite-rank real pure-role tensor.
   The common-word average of `y` has fourth moment tending to
   `3||y||_2^4`.  The independent-word tensor average tends to the
   decoupled Gaussian chaos associated with `y`, whose fourth moment is
   strictly larger.  Hence, at all sufficiently large depths, no
   state-preserving positive unital map can send the abstract common
   statistic exactly to the product statistic.

The last statement is an unconditional comparison no-go once such a map is
postulated.  It does not construct that map from an off-diagonal row, nor
does it turn the Hilbert direct-limit response into a probability-algebra
map.  For `r=3,4`, top face moments enter at order four, so the universal
Gaussian/chaos separation is not obtained by this argument.

## 1. Abstract proper-face recursion

Let `Z_0` be a centered real random variable with

```text
E Z_0^2=sigma^2,             E Z_0^4=m_0<infinity.   (1.1)
```

Inductively suppose `X_(d,0),...,X_(d,r-1)` each have the law of `Z_(d-1)`
and every proper subcollection is independent.  Put

```text
Z_d=r^(-1/2)sum_(a<r)X_(d,a).                        (1.2)
```

This is exactly the scalar law of

```text
A_d...A_1 h,
A_q=r^(-1/2)sum_(a<r)J_(q,a),                        (1.3)
```

when `h` is a centered block observable and, at each step, `A_q`
averages the `r` recursively proper copies.  In
particular, `E Z_d^2=sigma^2` for every `d`.  If one assumes only the
orthogonality `J_(q,a)^*J_(q,b)=0` from the abstract Hilbert setup of R-405,
the cumulant statement below need not hold.

### Proposition 1.1 (exact low-cumulant recursion)

If `2<=k<r` and `Z_0 in L^k`, then

```text
kappa_k(Z_d)=r^(d(1-k/2)) kappa_k(Z_0).              (1.4)
```

The vector version holds: every joint cumulant of order `k<r` of finitely
many averaged observables is multiplied by `r^(1-k/2)` at one level.

#### Proof

Expand the joint cumulant of the normalized sums by multilinearity.  A
term whose entries use at least two distinct face labels is a mixed
cumulant of independent blocks, because fewer than `r` distinct labels are
present.  It is therefore zero.  The only surviving terms put every entry
in one common face.  There are `r` choices, each with coefficient
`r^(-k/2)`, giving (0.1).  Iterate.  QED.

## 2. Exact fourth-moment ledger

Write `m_d=E Z_d^4`.  Expanding (1.2) gives

```text
r^2 m_d
 =r m_(d-1)+6 binom(r,2)sigma^4
  +12 sum_a sum_(b<c; b,c!=a)
        E[X_a^2 X_b X_c]
  +24 sum_(a<b<c<e)E[X_aX_bX_cX_e].                 (2.1)
```

The `3+1` terms vanish by pairwise independence and centering.  Formula
(2.1) displays exactly where the exceptional small arities enter.

### Proposition 2.1 (`r>=5`)

If `r>=5`, then

```text
m_d=3 sigma^4+r^(-d)(m_0-3 sigma^4).                 (2.2)
```

#### Proof

Every three- and four-label family is a proper family and hence product.
The last two sums in (2.1) vanish.  Thus

```text
m_d=r^(-1)m_(d-1)+3(r-1)r^(-1)sigma^4,
```

whose solution is (2.2).  QED.

### Proposition 2.2 (`r=4`)

Put

```text
theta_d=E product_(a<4)X_(d,a).
```

Then

```text
m_d=3 sigma^4+(m_(d-1)-3 sigma^4)/4+(3/2)theta_d,   (2.3)
|theta_d|<=sigma^4,                                  (2.4)
sup_d m_d<=max(m_0,5 sigma^4).                       (2.5)
```

#### Proof

Every three-label term in (2.1) factors and vanishes.  The unique
four-label term gives (2.3).  By Cauchy--Schwarz and pairwise independence,

```text
|theta_d|
 <=(E X_0^2X_1^2)^(1/2)(E X_2^2X_3^2)^(1/2)
 =sigma^4.                                           (2.6)
```

Equations (2.3)--(2.4) make the interval
`[0,max(m_0,5sigma^4)]` forward invariant.  QED.

### Proposition 2.3 (`r=3`)

Let `{b,c}=[3]\{a}` and put

```text
eta_(d,a)=E[X_(d,a)^2 X_(d,b)X_(d,c)].              (2.7)
```

Then

```text
m_d=m_(d-1)/3+2sigma^4+(4/3)sum_(a<3)eta_(d,a),     (2.8)
|eta_(d,a)|<=sigma^2 sqrt(m_(d-1)),                  (2.9)
sup_d m_d
 <=max(m_0,(21+12sqrt(3))sigma^4).                  (2.10)
```

#### Proof

Equation (2.8) is (2.1).  Pairwise independence of the other two labels
and Cauchy--Schwarz give

```text
|eta_(d,a)|
 <=(E X_a^4)^(1/2)(E X_b^2X_c^2)^(1/2)
 =sigma^2 sqrt(m_(d-1)).                             (2.11)
```

Thus

```text
m_d<=m_(d-1)/3+2sigma^4+4sigma^2sqrt(m_(d-1)).       (2.12)
```

For `K=c sigma^4`, the inequality
`K/3+2sigma^4+4sigma^2sqrt(K)<=K` is equivalent to

```text
c>=21+12sqrt(3).
```

This proves the invariant bound (2.10).  QED.

The bounds are scale-free and use no quantitative rate of mixing.  They do
not identify the limiting fourth moment for `r=3,4`; the displayed top
terms are genuine degrees of freedom.

## 3. Joint Wick convergence through degree four for `r>=5`

Let `h_1,...,h_M` be real centered `L^4` observables in the base face and
put

```text
Z_(d,j)=A_d...A_1 h_j.                               (3.1)
```

### Theorem 3.1 (finite-vector fourth-order CLT)

For `r>=5`, every joint moment of `(Z_(d,1),...,Z_(d,M))` of total degree
at most four converges to the corresponding moment of a centered Gaussian
vector `(G_1,...,G_M)` with

```text
E G_iG_j=<h_i,h_j>.                                  (3.2)
```

#### Proof

The covariance is unchanged because `A_d` is an isometry on the centered
space.  By Proposition 1.1, every joint cumulant of order three is
multiplied by `r^(-1/2)` and every joint cumulant of order four by `r^(-1)`
at each level.  They tend to zero.  The moment--cumulant formula now gives
Wick's rule for every moment of degree at most four.  QED.

No convergence in distribution or control of moments above four is claimed.

## 4. Common averages and independent-role tensor averages

Put `s=r-1`.  Let `H_j` be finite-dimensional real subspaces of centered
`L^4` observables, and let

```text
0!=y in H_1 tensor ... tensor H_s.                   (4.1)
```

The roles are carried by independent copies of the face probability space.
At depth `d`, define

```text
F_d=B_[d]y
    =r^(-d/2)sum_(w in [r]^d)J_w^(tensor s)y,        (4.2)

G_d=D_[d]y
    =(A_[d]^(tensor s))y.                            (4.3)
```

Both have variance `||y||_2^2`.  The required independence in (4.2) is
levelwise, not wordwise.  Indeed, writing

```text
F_d=B_dF_(d-1)
    =r^(-1/2)sum_(a<r)J_(d,a)^(tensor s)F_(d-1),       (4.3a)
```

the `r` displayed blocks have the same law and every proper subcollection
is independent by the abstract recursively proper-block hypothesis in
each role.  Proposition 2.1 therefore
applies recursively.  It is generally false that every proper subset of the
`r^d` individual word summands in (4.2) is independent.

For independent standard Gaussian vectors `gamma_j in H_j`, put

```text
Z_y=<y,gamma_1 tensor ... tensor gamma_s>.           (4.4)
```

### Theorem 4.1 (strict fourth-law gap)

If `r>=5`, then

```text
E F_d^4 ->3||y||_2^4,                                (4.5)
E G_d^4 ->E Z_y^4>3||y||_2^4.                       (4.6)
```

#### Proof

Equation (4.5) follows by applying Proposition 2.1 at each recursive block
decomposition (4.3a) to the scalar base variable `y` on the product of the
`s` role spaces.  In fact,

```text
E F_d^4=3||y||_2^4+r^(-d)(E y^4-3||y||_2^4).          (4.5a)
```

Expand `y` in fixed bases of the finite-dimensional `H_j`.  The fourth
power of (4.3) uses, in each role, only joint moments of at most four
averaged basis variables.  Theorem 3.1, independently in every role,
therefore gives the first equality in (4.6).

Condition on `gamma_1,...,gamma_(s-1)`.  The variable `Z_y` is centered
Gaussian in the last block with random conditional variance

```text
V=||y(gamma_1,...,gamma_(s-1),.)||_(H_s)^2.          (4.7)
```

Consequently

```text
E Z_y^4=3E V^2>=3(EV)^2=3||y||_2^4.                 (4.8)
```

Equality would make `V` constant almost surely.  Since `V` is a polynomial
in a finite Gaussian vector, it would then be the same constant
identically.  Setting `gamma_1=0` gives that constant equal to zero, and
then (4.7) forces `y=0`, contrary to (4.1).  The inequality is strict.  QED.

### Corollary 4.2 (positive exact alignment is impossible)

For every nonzero finite-rank `y` and all sufficiently large `d`, there is
no state-preserving positive unital map `P_d` between the ambient
probability algebras such that

```text
P_dF_d=G_d.                                          (4.9)
```

#### Proof

A commutative Markov operator satisfies Jensen's inequality

```text
(P_dF_d)^4<=P_d(F_d^4).
```

After integration, (4.9) would imply `E G_d^4<=E F_d^4`.  If the map is
initially specified on `L-infinity`, use its standard `L4` contraction
extension and bounded truncations; the same inequality holds for the
present `L4` variables.  Equations (4.5)--(4.6) give the reverse strict
inequality for all large `d`.  QED.

The orientation matters: this argument excludes `P_dF_d=G_d`.  It does not
exclude a Markov map in the reverse direction `P_dG_d=F_d`, for which
Jensen gives the compatible inequality `E F_d^4<=E G_d^4`.

This strengthens the exact-alignment stress in R-409/R-412 for abstract
hierarchies satisfying the levelwise proper-block hypothesis at arity at
least five, but only for a finite-rank payload.  It does not classify maps
which retain merely one nonzero matrix coefficient or payload component.

A finite partition does not automatically remove the finite-rank
qualification.  A general nonzero response has a nonzero finite-rectangle
coefficient, and its orthogonal projection to a finite tensor algebra is a
nonzero finite-rank vector.  But that projection need not itself lie in the
range of the original cochannel.  Moreover, conditional expectation onto a
non-equivariant finite partition need not commute with the face cochannel:
coarse symbols outside a face can change the posterior law inside it.  An
equivariant symbolic factor preserves the marked face recursion, but its
process `L2` space is still infinite-dimensional and its exact response need
not have finite tensor rank.  Thus no general least-order defect is reduced
to Corollary 4.2 merely by coarse finite-partition approximation.

## 5. Independent-copy Gaussianization and why it does not descend arity

The uniform fourth-moment bounds make one additional stress exact.  Let
`Z_d^(1),...,Z_d^(N)` be independent copies of the whole depth-`d` scalar
hierarchy and put

```text
Ztilde_(d,N)=N^(-1/2)sum_(l<=N)Z_d^(l).              (5.1)
```

Then

```text
E Ztilde_(d,N)^4
 =3sigma^4+(m_d-3sigma^4)/N.                         (5.2)
```

Propositions 2.1--2.3 make the error in (5.2)
`O_(r,m_0,sigma)(1/N)` uniformly in depth.  The dependence on the initial
fourth moment cannot be dropped, already at `d=0`.  Thus, for one fixed
base law, a sufficiently large finite Cartesian power makes all scalar face
sums uniformly Gaussian at the fourth-moment level.

This does not prove multiple mixing.  Applying the same independent-copy
average to a response also Gaussianizes its common and product images; the
nonzero response norm survives, while the `k`-th cumulant (when finite) is
multiplied by `N^(1-k/2)`--in particular, the third is divided by
`sqrt(N)` and the fourth by `N`.  More importantly, no Markov map (4.9) is
produced.  Finite moments cannot replace the physical one-`T` selector or
comparison whose absence is isolated in R-409/R-411/R-415.

## 6. Small-arity and quantifier audit

* For `r=4`, the unrestricted top moment `theta_d` enters (2.3).  A
  three-wise-independent parity quadruple has `theta=1`, so it already
  changes the one-level fourth law while every proper marginal stays
  product.
* For `r=3`, the mixed square-linear moments in (2.8) are not determined by
  pairwise independence.  The uniform bound (2.10) does not force their
  contribution to vanish.
  For example, take independent uniform `U,V in Z/3Z` and
  `X_0=f(U), X_1=f(V), X_2=f(U+V)` with
  `f(0)=2, f(1)=f(2)=-1`.  The variables are pairwise independent with
  `sigma^2=2`, `m_(d-1)=6`, but every `eta_(d,a)=2`; equation (2.8) gives
  `m_d=18`.
* Every limit in Theorem 3.1 is an ordinary depth limit of exact finite
  moments.  No Cesaro, density-one, or subsequential conclusion is used.
* The levelwise-block proof written here concerns an abstract recursively
  proper-block hierarchy.  R-438 supplies a different physical proof for
  the uniform complete-word `B_[d],D_[d]` statistics, using finite-scale
  commutativity and the actual nested order.  It does not promote arbitrary
  newest-outer block tests to the abstract hypothesis.
* A general response `C_0f` need not be an exact finite tensor-rank vector.
  Finite-rank `L2` projection preserves a nonzero coefficient but not
  cochannel range membership or `L4` control, and a static coarse partition
  need not preserve the conditional face recursion.  Corollary 4.2 is not
  silently extended to such a response.
* Even in an abstract hierarchy satisfying the stronger hypothesis, the
  Hilbert identity does not supply a state-preserving positive comparison
  from `B_[d]C_0f` to `D_[d]C_0f`.  Corollary 4.2 only rules out such an
  exact comparison for finite-rank payloads.

**Updated status.**  Completed abstract cumulant recursion, uniform
fourth-moment bounds, and finite-rank Gaussian/chaos comparison.  R-438
independently restores the same moment conclusions for the physical uniform
outer-word statistics.  General outer-face proper-block independence and a
nonattenuating positive common-to-independent bridge remain unproved; no
unrestricted multiple-mixing conclusion is claimed.
