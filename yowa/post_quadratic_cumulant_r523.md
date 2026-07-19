# R-523: the post-quadratic cumulant frontier

## 0. Scope and verdict

Fix one marked proper-product off-diagonal row of arity

```text
r>=5,
```

and its literal ordered physical hierarchy.  For a bounded centered real
observable `h`, write

```text
S_d=A_[d]h,             sigma^2=||h||_2^2,
q_d=S_d^2-sigma^2.                                      (0.1)
```

R-511/R-516 prove

```text
K_d=Delta_(eta_(d+1))(q_d,...,q_d)->0.                (0.2)
```

Together with R-446/R-457, this gives all joint Gaussian moments through
total degree `2r`.  This note asks whether (0.2) bootstraps to every fixed
moment in the same hierarchy.

The answer is **no at the very next degree**.  The complete one-row
cumulant ledger at degree `2r+1` has one genuinely new no-singleton load:

```text
(3,2,...,2).                                         (0.3)
```

Put

```text
p_d=S_d^3-3sigma^2S_d-E(S_d^3).                      (0.4)
```

For a marked role `a`, define

```text
M_(a,d)=Delta_(eta_(d+1))
          (p_d at role a, q_d at every role i!=a).  (0.5)
```

The strongest unconditional post-quadratic reduction is

```text
kappa_(2r+1,d+1)
 =r^(1/2-r)kappa_(2r+1,d)
  +c_r sum_(a<r)M_(a,d)+o(1),                        (0.6)

c_r=(2r+1)!/[3!(2!)^(r-1)r^((2r+1)/2)].             (0.7)
```

The joint polarized version holds for every fixed finite family of bounded
centered observables.  Every other role-load profile in (0.6) decays by the
already licensed one-cell, adjoint, and pair/cubic Hoeffding arguments.
Consequently

```text
M_(a,d)->0 for every marked orientation and every polarized payload
   => Gaussian joint moments through degree 2r+1.    (0.8)
```

For one scalar payload, the exact minimal forcing condition in (0.6) is
only `sum_aM_(a,d)->0`.  The orientationwise statement (0.8) is the
cancellation-free physical lemma which is stable under rerooting and
polarization; it is sufficient, not claimed necessary role by role.

Neither polarization of (0.2) nor the characteristic-function identity
implies (0.8).  A compact perturbation of product Gaussian measure is
constructed below with

```text
every proper marginal product Gaussian,
r^(-1/2)sum_iX_i exactly Gaussian,
every polynomial moment through degree 2r Gaussian,
E[H_3(X_0) product_(i>0)H_2(X_i)]!=0.               (0.9)
```

Thus it has zero all-quadratic coefficient and a nonzero marked
`(3,2,...,2)` coefficient.  This is an implication stress, not a physical
one-`T` counterexample.

Hard and noisy parity point in the opposite direction but do not prove the
physical theorem.  In their tensor hierarchy the marked coefficient is
identically zero for `r>=6`; at `r=5` it is exactly

```text
M_(0,d)=192 d N^(-9/2)                              (hard),
M_(0,d)=192 d N^(-9/2)tau^11                       (cell noise mean tau),
N=5^d.                                               (0.10)
```

The first formula was independently checked by exhaustive enumeration of
the `2^16` words of `W_5 tensor W_5` at `d=1`.

More generally, at degree `2r+j` the no-singleton loads are

```text
(2+m_0,...,2+m_(r-1)),       m_i>=0, sum_i m_i=j.   (0.11)
```

Hence an all-fixed-moment proof needs a hierarchy of **marked closed-load
estimates**, or one characteristic-function theorem controlling all of
them at once.  The scalar nuclear theorem (0.2) is exactly the `j=0`
member, not an induction hypothesis.  The genuinely next theorem is the
marked pair-flat estimate (0.8).

---

## 1. Exact one-row cumulant expansion

For a fixed finite family `h_1,...,h_k`, put

```text
Z_(d,j)=A_[d]h_j.                                    (1.1)
```

At the next physical row, multilinearity gives the literal identity

```text
kappa(Z_(d+1,1),...,Z_(d+1,k))
 =r^(-k/2) sum_(c:[k]->[r])
   kappa_(eta_(d+1))
     (Z_(d,1)(x_(c(1))),...,Z_(d,k)(x_(c(k)))).     (1.2)
```

This is taken at the actual innermost row, with all outer parameters
already frozen.  No two row limits are exchanged.

If `c` has image of size between two and `r-1`, the displayed cumulant is
zero because those role blocks have product law.  Constant maps give

```text
alpha_k kappa_(k,d),             alpha_k=r^(1-k/2). (1.3)
```

Every remaining map is surjective.  Its fiber sizes form a positive
composition

```text
n_0+...+n_(r-1)=k.                                  (1.4)
```

### Lemma 1.1 (partition grouping at and above `2r`)

Fix a surjective label map `c`.  In the moment--cumulant expansion of its
grouped cumulant, compare `eta_(d+1)` with the product law on its `r`
roles.  Every term is a product of:

1. ordinary within-role moments; and
2. one or more complete-role defects

   ```text
   Delta_(eta_(d+1))
      (product_(j in B_0)Z_(d,j),...,
       product_(j in B_(r-1))Z_(d,j)),               (1.5)
   ```

   where the underlying partition block `B` meets every role.

There are at most `floor(k/r)` factors of type (1.5).  If all complete-role
blocks have size at most `k-1`, their contribution is lower-triangular in
the total degree.  The sole term whose complete-role block contains every
argument has coefficient one and role loads `(n_0,...,n_(r-1))`.

#### Proof

For a block `B` of a set partition, its moment under `eta_(d+1)` differs
from its product-role moment only if `B` meets every role.  Replace every
such moment by

```text
product-role moment + complete-role defect.          (1.6)
```

Expand the finite product in the ordinary moment--cumulant formula.  A
set partition contains at most `floor(k/r)` disjoint blocks meeting all
`r` roles.  The one-block partition has coefficient one, giving the last
assertion.  Everything else uses a strictly smaller complete-role block.
QED.

This formulation retains the two-full-block terms which first appear at
degree `2r`; they are not silently discarded.  R-446/R-457 and (0.2)
make every complete-role factor of total degree at most `2r` tend to zero
in the polarized physical hierarchy.

---

## 2. The degree-`2r+1` reduction

For bounded centered `f,g,k`, let

```text
S_d(f)=A_[d]f,

Q_d(f,g)=S_d(f)S_d(g)-<f,g>,                         (2.1)

P_d(f,g,k)=S_d(f)S_d(g)S_d(k)
 -<f,g>S_d(k)-<f,k>S_d(g)-<g,k>S_d(f)
 -E[S_d(f)S_d(g)S_d(k)].                            (2.2)
```

These are the polarized second and third Wick polynomials.  Equations
(0.1) and (0.4) are their diagonal specializations.

### Lemma 2.1 (one-cell versus higher-cell decomposition)

Write `N=r^d`.  There are orthogonal cell-Hoeffding decompositions

```text
Q_d=Q_d^[1]+Q_d^[>=2],
P_d=P_d^[1]+P_d^[>=2],                               (2.3)
```

with

```text
||Q_d^[1]||_2=O(N^(-1/2)),
||P_d^[1]||_2=O(N^(-1)),                             (2.4)

J_w^*Q_d^[>=2]=0,
J_w^*P_d^[>=2]=0             for every w in [r]^d.  (2.5)
```

The constants are uniform in `d` for fixed bounded inputs.

#### Proof

For the quadratic polynomial,

```text
Q_d^[1]
 =N^(-1)sum_u J_u(fg-<f,g>)
 =N^(-1/2)A_[d](fg-<f,g>),                           (2.6)
```

and the remainder is the sum over two distinct cells, with both cell
factors centered.  This is R-457's pair decomposition.

For the cubic polynomial, group its address expansion according to one,
two, or three distinct cells.  After subtracting the three covariance
contractions in (2.2), the one-cell part is a fixed linear combination of

```text
N^(-1)A_[d](fgk-E(fgk)),
N^(-1)<f,g>S_d(k),
N^(-1)<f,k>S_d(g),
N^(-1)<g,k>S_d(f).                                  (2.7)
```

Every two-cell term has centered payload in both cells, and every
three-cell term has one centered payload in each of three distinct cells.
Conditioning either kind on a fixed cell `w` gives zero: the union uses at
most four persistent cells, which is a proper independent family because
`r>=5`.  This proves (2.4)--(2.5).  The already certified sixth moments
give the uniform `L2` bounds.  QED.

### Lemma 2.2 (every singleton profile at degree `2r+1` decays)

Let `(n_0,...,n_(r-1))` be a positive composition of `2r+1` having a
singleton.  Every complete-role defect with these loads, after Wick
centering within roles and multiplication by lower scalar moments, tends
to zero.

#### Proof

If `max_i n_i<=r-1`, this is exactly R-446 Lemma 3.3, rerooted at a
singleton role.

It remains to inspect the largest load.  Since the other `r-1` loads are
positive, it is at most `r+2`.

* If it is `r+2`, all other roles are singletons.  Reroot at the heavy
  role and use the R-442 adjoint identity.  The remaining scalar product
  has at most `r+3` complete-grid factors.  The least even Holder exponent
  at least `r+3` is at most `2r`, so the degree-`2r` moment theorem makes
  it uniformly bounded.  The factor `N^((2-r)/2)` forces decay.

* If it is `r+1`, the remaining profile is `(2,1,...,1)`.  Decompose the
  quadratic role by Lemma 2.1.  Its higher-cell part is killed exactly
  after rerooting at any singleton, because the common-word adjoint
  contains `J_w^*Q_d^[>=2]=0`.  Its one-cell part has the extra factor
  `N^(-1/2)` and leaves only singleton remote roles, so the heavy-role
  adjoint and the degree-`2r` Holder bound apply.

* If it is `r`, the remaining excess over singletons is two.  The profile
  is either `(3,1,...,1)` or `(2,2,1,...,1)` away from the heavy role.
  Apply Lemma 2.1 to the cubic role or to both quadratic roles.  Every
  term with a higher-cell component is killed after rerooting at a
  singleton.  The product of the one-cell remainders has an explicit
  factor `O(N^(-1))`; after it is removed, the heavy-role adjoint again
  sees only linear remote roles and a uniformly bounded scalar product.

These exhaust the possibilities.  The estimates are multilinear, so
fixed scalar lower-block moments do not change the conclusion.  QED.

### Theorem 2.3 (exact first post-quadratic forcing)

For a scalar bounded centered `h`, equations (0.6)--(0.7) hold.  For a
fixed finite family of bounded centered observables, the corresponding
joint recursion has as its only new degree-`2r+1` terms the polarized
forms

```text
Delta_(eta_(d+1))
 (P_d(f_1,f_2,f_3),
  Q_d(f_4,f_5),...,
  Q_d(f_(2r),f_(2r+1)))                              (2.8)
```

in every marked role orientation and argument assignment.

#### Proof

Apply (1.2).  Lemma 1.1 makes every partition term with smaller
complete-role blocks `o(1)` by the established polarized theorem through
degree `2r`.  By Lemma 2.2 every surjective fiber profile with a singleton
is `o(1)`.  A positive composition of `2r+1` into `r` parts with no
singleton is necessarily `(3,2,...,2)`.

For each choice of the triple role, the number of label maps is

```text
(2r+1)!/[3!(2!)^(r-1)].                              (2.9)
```

The row normalization is `r^(-(2r+1)/2)`.  Replacing raw powers by
(2.1)--(2.2) changes only lower-load complete-role forms, already `o(1)`.
This proves (0.6)--(0.7) and the polarized statement.  QED.

Because `|r^(1/2-r)|<1`, iteration gives the fully quantified bound

```text
|kappa_(2r+1,d)|
 <=r^(d(1/2-r))|kappa_(2r+1,0)|
   +C_r sum_(j=0)^(d-1)r^((d-1-j)(1/2-r))
       [max_a|M_(a,j)|+epsilon_j],                  (2.10)
```

where `epsilon_j->0` consists only of the classified lower-load terms.
Thus `max_a|M_(a,d)|->0` is sufficient for the next joint moment theorem.
Equation (2.10) is a stable cumulant induction, but (0.2) supplies no
bound on its new forcing sequence.

At the scalar level one may replace `max_a|M_(a,j)|` in (2.10) by the
smaller quantity `|sum_aM_(a,j)|`.  No proved symmetry of a marked row
identifies the individual orientations, so cancellation in that sum is
not promoted to an orientationwise theorem.

---

## 3. Characteristic functions expose the same boundary

For bounded real `z`, the exact one-row identity is

```text
phi_(r^(-1/2)sum_i z_i)(t)
 =phi_z(t/sqrt(r))^r
  +Delta_lambda(exp(it z/sqrt(r)),...,
                exp(it z/sqrt(r))).                 (3.1)
```

For the moving physical variable `S_d`, define the multivariate top
characteristic interaction

```text
F_d(t_0,...,t_(r-1))
 =Delta_(eta_(d+1))
    (exp(it_0S_d),...,exp(it_(r-1)S_d)).             (3.2)
```

Its Taylor coefficient at a positive multi-index `n=(n_i)` is

```text
i^(sum n_i)/product_i(n_i!)
  Delta_(eta_(d+1))(S_d^(n_0),...,S_d^(n_(r-1))).  (3.3)
```

After lower Wick contractions are removed, (0.2) controls the coefficient
`n=(2,...,2)`.  The next coefficient is

```text
n=(3,2,...,2),                                      (3.4)
```

and is (0.5), modulo already decaying lower loads.  Analyticity at each
fixed depth does not connect (3.3) and (3.4).  Indeed

```text
||S_d||_infinity<=r^(d/2)||h||_infinity,            (3.5)
```

so the complex Taylor bounds are not uniform in `d`.  Real-axis
equicontinuity follows from the fixed variance, but finitely many
derivatives at zero do not determine a characteristic function.

A single theorem of the form

```text
F_d(t_0,...,t_(r-1))->0 locally uniformly on R^r    (3.6)
```

would control every closed load simultaneously and yield a full physical
CLT.  Equation (0.2) is only one mixed derivative of (3.6), not a route to
it.

For bookkeeping, if `k=2r+j`, the no-singleton multi-indices are exactly

```text
n_i=2+m_i,        m_i>=0,       sum_i m_i=j.         (3.7)
```

Thus the next two layers are

```text
j=1: (3,2,...,2),
j=2: (4,2,...,2) and (3,3,2,...,2).                 (3.8)
```

No induction can promote the `j=0` estimate without a new relation among
these marked derivatives.

---

## 4. A Gaussian first-defect stress at exactly degree `2r+1`

Let `varphi_r` be the product standard Gaussian density on `R^r`, and let
`H_n` denote the probabilists' Hermite polynomial.  Put

```text
P_*(x)=H_3(x_0) product_(i=1)^(r-1)H_2(x_i),        (4.1)

D=partial_0...partial_(r-1),
L=sum_i partial_i^2-(1/r)(sum_i partial_i)^2.        (4.2)
```

The operator `L` is the Laplacian tangent to the hyperplanes
`sum_i x_i=constant`.  Define

```text
H=LDP_*.                                             (4.3)
```

This is a nonzero polynomial of degree `r-1`.  Indeed

```text
DP_*=3*2^(r-1)H_2(x_0)product_(i>0)x_i,             (4.4)
```

and the `partial_0^2` part of `L` gives the nonzero monomial
`product_(i>0)x_i`, which no other term cancels.

Choose a nonnegative `chi in C_c^infinity(R^r)` which is positive on an
open ball.  In `L2(chi dx)`, let `V` be the finite-dimensional space of
polynomials of total degree at most `r-2`, and put

```text
R=H-Proj_VH,             Phi=chi R,
g=LD Phi.                                            (4.5)
```

Since a degree-`r-1` polynomial cannot agree on an open set with one of
degree at most `r-2`, `R!=0`.

### Proposition 4.1 (zero quadratic coefficient, nonzero marked one)

For all sufficiently small nonzero real `epsilon`,

```text
f_epsilon=varphi_r+epsilon g                         (4.6)
```

is a probability density with:

```text
(a) every proper coordinate marginal product standard Gaussian;
(b) r^(-1/2)sum_iX_i standard Gaussian in law;
(c) every polynomial moment of total degree <=2r
    equal to its product-Gaussian value;
(d) E P_*(X)=epsilon(-1)^r||R||_(L2(chi dx))^2!=0.  (4.7)
```

In particular,

```text
E product_iH_2(X_i)=0,
E[H_3(X_0)product_(i>0)H_2(X_i)]!=0.                (4.8)
```

#### Proof

The function `g` is smooth and compactly supported.  On its support the
Gaussian density has a positive minimum, so sufficiently small `epsilon`
makes (4.6) nonnegative.

Because `D` differentiates in every coordinate and commutes with `L`,
integrating `g` in any one coordinate gives zero.  This proves total mass
one and (a).  If `F` is a smooth function of `sum_i x_i`, integration by
parts moves `L` onto `F`, where it vanishes.  Approximation proves (b).

For a polynomial `A` of degree at most `2r`, integration by parts gives

```text
int A g dx=(-1)^r int Phi LDA dx.                   (4.9)
```

The polynomial `LDA` has degree at most `r-2`, so (4.5) makes (4.9) zero.
For `A=P_*`, the right side is

```text
(-1)^r int chi R H dx=(-1)^r||R||_2^2.              (4.10)
```

This proves (c)--(d).  QED.

The stress satisfies much more than the hypotheses of a scalar cumulant
bootstrap: exact Gaussian proper faces, exact Gaussian smoothing of the
normalized sum, and all polynomial data through the newly proved degree.
It still separates (0.2) from (0.8).  What it does not possess is the
ordered one-generator graph provenance used by R-511/R-516.

### Proposition 4.2 (escaping Gaussian top-chaos array)

For every integer `m>=3`, replace (4.1) by

```text
P_m(x)=H_m(x_0)product_(i>0)H_2(x_i),
deg P_m=m+2r-2.                                      (4.11)
```

Repeating (4.3)--(4.6), with projection onto polynomials of degree at most
`m+r-5`, gives a nonproduct law `rho_m` such that

```text
all proper marginals are product Gaussian,
r^(-1/2)sum_iX_i is Gaussian,
all moments of degree <m+2r-2 are product Gaussian,
E_(rho_m)P_m!=0.                                    (4.12)
```

#### Proof

Now `LDP_m` has degree `m+r-4` and is nonzero.  Its `partial_0^2`
component contains

```text
H_(m-3)(x_0)product_(i>0)x_i                        (4.13)
```

with a nonzero coefficient.  Project it off all lower-degree polynomials
and repeat Proposition 4.1.  QED.

As `m->infinity`, every fixed polynomial window is eventually exactly
Gaussian while a nonzero top response moves to higher Hermite chaos.
This is the relevant escaping-top-chaos stress: a triangular all-fixed-
window statement does not retain a fixed response.  It does not refute a
coefficientwise all-moment theorem for one fixed physical hierarchy.

---

## 5. Hard/noisy parity audit

Let

```text
W_r={x in F_2^r:sum_i x_i=0},
CalW_d=W_r^(tensor d),       N=r^d,                  (5.1)
```

with Haar cell signs `X_u`.  In one slab put

```text
S=N^(-1/2)sum_uX_u,
q=S^2-1=(2/N)sum_(e in binom(W_d,2))X_e,             (5.2)

p=S^3-3S
 =-(2/N)S+6N^(-3/2)
      sum_(T in binom(W_d,3))X_T.                   (5.3)
```

The mean of (5.3) is zero because the dual distance is `r>=5`.

For an outer `r`-tuple of row supports `F_a`, Haar orthogonality in
`W_r tensor CalW_d` says that its expectation is nonzero exactly when,
for every `c in CalW_d`, the syndromes

```text
<F_a,c>                         (a<r)                (5.4)
```

are all equal.  Equivalently,

```text
F_a triangle F_b in CalW_d^perp       for all a,b.  (5.5)
```

### Proposition 5.1 (exact parity value)

Mark role zero for `p` and put `q` in every other role.  Then

```text
M_(0,d)=0                                  if r>=6, (5.6)

M_(0,d)=192 d N^(-9/2)                    if r=5.  (5.7)
```

After multiplying every hard cell by an independent sign of mean `tau`,
(5.6) remains zero and (5.7) is multiplied by `tau^11`.

#### Proof

Two edge rows in (5.5) have symmetric difference of weight at most four.
Since the dual distance is `r`, all remote edges must be equal.  A triple
row and that edge have symmetric difference of odd weight at most five.
For `r>=6` it cannot be a nonzero dual word and it cannot be zero, proving
(5.6).  The linear term in (5.3) is ruled out in the same way.

For `r=5`, the weight-five words of `CalW_d^perp` are exactly the
coordinate-axis lines.  Thus a surviving triple `T` and edge `e` are
disjoint and partition one axis line.  There are

```text
d5^(d-1) binom(5,2)=2dN                              (5.8)
```

choices.  Multiplying the coefficient `6N^(-3/2)` in (5.3), four copies
of `2/N` from (5.2), and (5.8) gives (5.7).

Every survivor uses `3+4*2=11` distinct noisy cells, giving `tau^11`.
QED.

At `r=5,d=1`, (5.7) equals

```text
192*5^(-9/2)=0.137384016537587....                   (5.9)
```

Direct enumeration of all even-row/even-column `5 by 5` sign arrays gives
`0.137384016537584...`.

Thus hard and noisy parity satisfy the required next decay, even at the
only dual-distance edge where it is not identically zero.  They validate
the target theorem as a plausible origin statement; they do not derive it
from (0.2).

---

## 6. Exact boundary toward excluding the PI row

The post-quadratic hierarchy now has the following rigorous ledger.

```text
proved:
  all physical joint Gaussian moments through degree 2r;

next sufficient lemma:
  every polarized marked (3,2,...,2) form (2.8) tends to zero;

then:
  all physical joint Gaussian moments through degree 2r+1;

next closed loads after that:
  (4,2,...,2) and (3,3,2,...,2).                    (6.1)
```

The new theorem is not merely another scalar moment calculation.  In the
pair-sector language it says that the R-516 flat pair coefficient remains
null after one role is marked by one additional complete-grid factor, or
equivalently after the target pair-flat matrix is tested against the
third Wick cell chaos.  R-516's trace mask has no such marked-multiplication
estimate: multiplication by `S_d` is a depth-dependent operator with
growing `L-infinity` norm and adds one occurrence address.

The exact scalar moment step needs only decay of the symmetrized sum over
the marked role.  The orientationwise version is recorded because it is
the form naturally exposed by the physical cochannels and because it
cannot rely on an unproved role symmetry of the marked row.

Even a future proof of every closed-load estimate would yield a physical
CLT for complete-grid averages.  Turning that CLT into exclusion of the
original PI row would still require an origin-preserving positive
comparison or a theorem showing that the fixed PI response is measurable
in this Gaussianized factor.  The escaping-chaos array shows why the
response cannot be allowed to change with the moment degree.  This final
boundary is separate from, and later than, the concrete next theorem
(0.8).

## 7. Quantifier and provenance audit

1. The arity is fixed before depth tends to infinity.  No arity-depth
   diagonal is used.
2. Equation (1.2) is the actual innermost-row cumulant expansion; no weak
   limits are multiplied or reordered.
3. R-511/R-516 is used exactly for the polarized degree-`2r` pair-flat
   forms.  It is not treated as an operator-norm or ideal estimate.
4. Lemma 2.2 uses the newly available degree-`2r` uniform moments only in
   Holder bounds of degree at most `2r`; it is not circular with degree
   `2r+1`.
5. The Gaussian perturbations and parity towers are abstract probability
   stresses.  Neither is asserted to be the marked off-diagonal hierarchy
   of one mixing automorphism.
6. The Gaussian stress has a fixed nonzero degree-`2r+1` coefficient; the
   escaping array moves that coefficient to increasing Hermite degree.
   These are distinct quantifier tests.
7. No common-word/independent-word positive alignment is asserted or
   denied by the cumulant calculation.  The registered advance is the
   exact next physical coefficient and its complete lower-profile audit.

## 8. Registered status

Completed/registered.  R-511/R-516 closes the `j=0` closed-load coefficient
only.  The first new theorem needed for a same-hierarchy moment bootstrap
is marked cubic-versus-pair decay (0.8); it is sufficient for degree
`2r+1`, independent of the already proved quadratic endpoint, true in the
hard/noisy parity stress, and false under all origin-free Gaussian moment
and smoothing identities through degree `2r`.
