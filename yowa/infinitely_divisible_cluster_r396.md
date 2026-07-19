# R-396: Infinitely divisible clusters, Levy support, and the interval-root boundary

## 1. Least-order input and a real finite-dimensional witness

Assume that `r>=3` is a least failed order.  After a common translation,
ordering, subsequence extraction, and replacement by bounded real centered
observables, a bad row gives

```
p_0(m)=0<p_1(m)<...<p_(r-1)(m),
min_(i<j)(p_j(m)-p_i(m))->infinity,
int product_i U^(p_i(m)) f_i dmu -> kappa != 0.
```

Every proper subcollection has product limit by the least-order hypothesis.
An off-diagonal cluster `lambda` therefore makes

```
X_i=f_i(x_i),       i=0,...,r-1,
```

jointly nonproduct but makes every proper subfamily independent.  In
particular all the `X_i` are pairwise independent and their mixed joint
cumulant is

```
cum(X_0,...,X_(r-1))=E product_i X_i=kappa.
```

This reduction uses ordinary convergence along the selected bad row.  It
does not assert that an arbitrary pairwise-independent joining is an
off-diagonal cluster.

## 2. Exact Levy-support rigidity on Euclidean space

**Lemma.**  Let `eta` be an infinitely divisible probability law on
`R^r`.  If every pair of its coordinate random variables is independent,
then all `r` coordinates are jointly independent.

**Proof.**  Write the Levy--Khintchine triplet as `(b,Q,nu)`, with a fixed
coordinatewise truncation.  Independence of coordinates `i,j` says that
the `(i,j)` projection of `eta` is a product.  Uniqueness of the
two-dimensional Levy triplet gives

```
Q_(ij)=0,
nu({x:x_i!=0 and x_j!=0})=0.
```

The second identity follows because the projected Levy measure is
supported on the two coordinate axes.  Taking the finite union over all
pairs shows that `nu` is supported on the union of the `r` coordinate
axes.  The Gaussian covariance is diagonal.  The drift and truncation
correction are coordinatewise.  Consequently the full characteristic
exponent is a sum

```
Psi(t_0,...,t_(r-1))=sum_i Psi_i(t_i),
```

so the characteristic function factors and the coordinates are jointly
independent.  This proves the lemma.

Thus the real witness law furnished by a bad cluster cannot itself be
classically infinitely divisible.  More generally, it cannot be the time
one member of a weakly continuous additive convolution semigroup whose
members retain pairwise-independent coordinate projections.

The conclusion is operation-sensitive.  On the compact group
`{+1,-1}^r`, the pure-top laws

```
lambda_rho(x)=2^(-r)(1+rho product_i x_i),       0<=rho<=1,
```

satisfy `lambda_rho * lambda_sigma=lambda_(rho sigma)` under coordinatewise
multiplication.  Hence `lambda_rho` has roots `lambda_(rho^(1/N))` of every
order while remaining proper-product and nonproduct.  Compact-group
divisibility, Markov composition, and additive divisibility on `R^r` must
therefore not be interchanged.

## 3. I.i.d. infinitesimalization kills the least-order cumulant

Let `X^(1),...,X^(N)` be iid copies of the witness vector and put

```
S_(i,N)=a_(i,N) sum_(k=1)^N X_i^(k).
```

Cumulant additivity and pairwise independence give exactly

```
cum(S_(0,N),...,S_(r-1,N))
  =N (product_i a_(i,N)) kappa,
Var(S_(i,N))=N a_(i,N)^2 Var(X_i).
```

If all marginal second moments are bounded, then, for `r>=3`,

```
|cum(S_(0,N),...,S_(r-1,N))|
 <= C N^(1-r/2) product_i Var(S_(i,N))^(1/2) -> 0.
```

The same obstruction survives independent coordinate thinning.  Let
`B_(i,k)` be mutually independent Bernoulli variables of means `q_(i,N)`,
independent of all `X`'s, and set

```
S_(i,N)=a_(i,N) sum_k B_(i,k) X_i^(k).
```

Every proper coordinate family is still independent and

```
cum(S_(0,N),...,S_(r-1,N))
 =N kappa product_i(a_(i,N)q_(i,N)),
Var(S_(i,N))=N a_(i,N)^2 q_(i,N) Var(X_i).
```

Therefore

```
|cum(S_(0,N),...,S_(r-1,N))|
 <= C N^(1-r/2)
      product_i(Var(S_(i,N)) q_(i,N))^(1/2) ->0
```

whenever the marginal variances stay bounded.  A common rare gate of
probability of order `1/N` would retain a compound-Poisson top jump, but it
destroys pairwise independence: the common zero/nonzero decision puts Levy
mass off the coordinate axes.  This is exactly what the lemma detects.

Consequently ordinary product powers, CLT normalization, independent
thinning, and compound-Poissonization do not turn a bad proper-product law
into a tight nonproduct infinitely divisible law while preserving the
lower-order hypotheses.

### 3.1 Cross-audit with the fixed Poisson cumulant dilation

There is a superficially stronger construction that must not be mistaken
for a contradiction.  The R-065 disjoint-tag Poisson suspension realizes
the prescribed bad numbers as

```
cum(Z_0 o S^(p_0(m)),...,Z_(r-1) o S^(p_(r-1)(m)))=kappa_m
```

for fixed `L2` Poisson integrals of one mixing system.  Every finite-`m`
vector law is infinitely divisible.  Tightness of the fixed marginals,
closedness of Euclidean infinite divisibility under weak convergence, and
twofold mixing imply that every weak cluster law is an infinitely
divisible law with pairwise-independent coordinates.  Section 2 therefore
makes that cluster law a product.

This does not imply `kappa_m->0`, because the tag kernels lie at the sharp
weak-`L^r` endpoint and their `r`-fold products are not uniformly
integrable.  On the active tag of mass `p_m`, the amplitudes are of order
`p_m^(-1/r)`; the cumulant contribution is order one, whereas every bounded
characteristic-function contribution is at most `O(p_m)` and vanishes.
Thus the Poisson dilation is an exact example in which the infinitely
divisible laws converge to product while the unbounded top cumulant does
not converge.  Any use of Section 2 on an orbit dilation must separately
prove uniform integrability or retain the defect in bounded transforms.

## 4. What interval splitting licenses for one automorphism

For a gap `d>0`, let the deterministic graph kernel be

```
K_d(x,dy)=delta_(T^d x)(dy),        P f=int f dmu.
```

There are exact identities

```
K_(a+b)=K_a K_b,
K_d=P+A_d,       A_a A_b=A_(a+b),
A_d -> 0 in WOT as d->infinity.
```

If `d=Nq+s`, then `K_d=K_q^N K_s`.  For an ordered row, splitting every
gap therefore gives an exact deterministic Markov path with hidden
intermediate orbit points.  It does **not** express the endpoint law of
the real vector `(f_i(T^(p_i)x))_i` as an additive convolution power.
Composition integrates common hidden states, whereas additive convolution
uses independent summands.  The map from a singular graph kernel to any
fixed finite observable law loses the exact inverse and semigroup
structure.

The discontinuity is already visible from

```
A_q -> 0 WOT but A_q^N=A_(Nq),
```

where no norm smallness follows.  Inserting intermediate orbit sites and
then factoring their laws would require a multiple-mixing statement for a
larger separated grid.  At a least failed order, every subfamily with less
than `r` marked observables factors, but a hidden common state can transmit
an `r`-ary secret without appearing on any proper face.

The ultrapower root statement has the same boundary.  Hyperpowers
`T^[d_m]` possess coherent quotient roots after fixing residues modulo each
standard `N`, but applying those roots separately to coordinates turns
fixed observables into internal moving observables.  Productity of the root
row for fixed standard tests gives no productity for these moving tests.
It is therefore algebraic divisibility of internal automorphisms, not
additive infinite divisibility of the standard finite-dimensional witness.

## 5. Exact frontier and stress tests

A closure through Levy support would follow from either of the following
strictly stronger provenance statements:

1. the endpoint witness law of every off-diagonal cluster is additively
   infinitely divisible on `R^r`; or
2. disjoint long orbit subintervals furnish an infinitesimal triangular
   array with asymptotically independent summands, bounded marginal second
   moments, and limiting top cumulant `kappa`.

Neither statement follows from twofold mixing: the required independence
is uniform over moving block sigma-algebras.  In the second formulation it
is precisely the step that must preserve an `r`-ary common gate while
making all of its pairwise shadows independent, which the Levy-support
lemma forbids only after the unproved array construction.

Tests:

- Gaussian/CLT scaling gives a product Gaussian and kills the top cumulant
  at the exact rate `N^(1-r/2)`.
- Pure-top noisy parity has compact-group convolution roots, showing that
  root existence without the additive operation is insufficient.
- A common rare gate retains the top cumulant but creates pair dependence.
- Independent rare gates preserve every proper-product marginal but kill
  the top cumulant under every bounded-variance normalization.
- A Bernoulli graph kernel is unitary at full resolution and WOT-product at
  every fixed resolution, so interval factorization cannot be passed
  through the weak limit.
- The fixed Poisson cumulant dilation has product infinitely divisible weak
  limits but a persistent unbounded top cumulant, exactly because `L^r`
  uniform integrability fails.
- Negative original times cause no change: first translate all times by a
  common integer and pass to an ordering subsequence; only positive gaps
  are split.

The rigorous gain is the Euclidean Levy-support theorem and the exact
infinitesimal cumulant inequality.  The off-diagonal construction does not
currently license the additive convolution roots to which they apply; no
order descent is claimed.
