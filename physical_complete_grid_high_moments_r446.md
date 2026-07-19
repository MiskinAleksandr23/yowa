# R-446: high moments of physical commuting complete-grid averages

## 0. Scope and verdict

Fix `r>=5` and a separated integer row

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)| -> infinity.                 (0.1)
```

Suppose its graph joinings converge to a joining `lambda` on `X^r` whose
every proper marginal is product.  Let `(eta_d)` be the literal ordered
same-row hierarchy and put

```text
A_[d]h=r^(-d/2)sum_(w in [r]^d)J_wh.                  (0.2)
```

R-438 proved the exact physical fourth law by unfolding (0.2) before any
limit as a product of commuting normalized Koopman polynomials.  This note
tests whether the same mechanism proves a full central limit theorem.

The exact outcome is sharper than fourth order but stops before a full CLT.

1. For every fixed `2<k<r`, all scalar and joint `k`-th cumulants obey the
   physical formula

   ```text
   kappa_k(A_[d]h)=r^(d(1-k/2))kappa_k(h).            (0.3)
   ```

2. The first top interaction, at order `r`, is also exactly controlled.  If

   ```text
   a=r^(1-r/2),        b=r!r^(-r/2),
   Phi_h=int_(X^r)product_(i<r)h(x_i)dlambda,         (0.4)
   ```

   for centered `h`, then

   ```text
   kappa_r(A_[d]h)
    =a^d kappa_r(h)+d b a^(d-1)Phi_h ->0.             (0.5)
   ```

   Thus every joint moment through total degree `r` has the Gaussian limit.
   Formula (0.5) is the uniform-coefficient specialization of the
   R-161/R-172 axis-sector ledger, now attached directly to R-438's
   complete-grid averages.

3. At order `r+1`, a new nonlinear top functional appears:

   ```text
   Theta_a(z)=int z(x_a)^2 product_(i!=a)z(x_i)dlambda. (0.6)
   ```

   In isolation this is not a closed linear cochannel coefficient.  A
   subcritical-cell influence estimate nevertheless controls it, and more
   generally every surjective multiplicity sector through total degree
   `2r-2`.  At degree `2r-1`, the only additional fiber pattern is
   `(r,1,...,1)`.  Rerooting at its degree-`r` role and applying the exact
   R-442 adjoint identity reduces it to a bounded `(r+1)`-st moment times
   a decaying Hellinger coefficient.  The resulting physical joint moments
   are Gaussian through total degree `2r-1`.

4. Equivalently, the one-step characteristic function contains the full
   interaction

   ```text
   Delta_lambda(exp(it z/sqrt(r)),...,exp(it z/sqrt(r))). (0.7)
   ```

   Its Taylor coefficients through order `2r-1` are controlled by the
   linear-target, low-degree conditional-influence, and heavy-role
   rerooting arguments below.  At order `2r`, the surjective multiplicity
   pattern `(2,...,2)` has no linear role and is outside both exact
   cochannel orientations.

Accordingly, a full CLT in law or in all fixed moments for one fixed arity
`r` is **not proved** by the certified hierarchy identities.  No certified
one-`T` counterexample is produced either.  The maximal universal moment
range presently forced by the commuting-average, subcritical-cell,
axis-sector, and parastrophic-adjoint package is total degree `2r-1`.

Hard and noisy parity tensor towers pass (0.3)--(0.5) and do not supply a
counterexample in this range.  A simpler factorized hard-parity grid has a
non-Gaussian, indeed degenerate, weak limit, but it fails complete-slab
productness and even R-438's fourth identity; it is retained only to show
that line laws plus formal axis commutation are insufficient.

Finally, no scale-axis transpose changes the common-word statistic into
the independent-word statistic.  Simultaneous axis permutations preserve
the diagonal word relation.  Independent role permutations produce the
known Hellinger attenuation rather than an exact unweighted transpose.

---

## 1. Literal finite polynomials and low cumulants

For a centered `h in L^k(mu)`, write

```text
R_mh=r^(-1/2)sum_(i<r)h o T^(p_i(m)).                 (1.1)
```

At finite scales the uniform grid sum is exactly

```text
R_(m_d)...R_(m_1)h.                                  (1.2)
```

The operators commute because they are polynomials in powers of one
Koopman operator.  The physical moment or cumulant of (0.2) is the literal
nested limit of (1.2), with `m_1` sent to its limit first.

### Proposition 1.1 (physical cumulants below the row arity)

For every integer `2<=k<r`,

```text
kappa_k(A_[d]h)=r^(d(1-k/2))kappa_k(h).               (1.3)
```

The polarized statement holds for every joint cumulant of `k` fixed
centered functions.

#### Proof

Fix every outer scale and put

```text
z=R_(m_d)...R_(m_2)h.                                (1.4)
```

Commutativity rewrites (1.2) as `R_(m_1)z`, with `z` fixed during the
actual innermost limit.  Expand its `k`-th cumulant by multilinearity.  A
term using two through `k` distinct row labels is a mixed cumulant of a
proper family of independent `lambda`-blocks and is zero.  Only the `r`
constant label maps survive, each with coefficient `r^(-k/2)`.  Hence one
step multiplies the cumulant by `r^(1-k/2)`.  Apply the remaining nested
limits and iterate.  Polarization gives the joint statement.  QED.

For `k=2`, the multiplier is one and covariance is preserved.  For every
`3<=k<r`, its absolute value is less than one.  The moment--cumulant formula
therefore gives joint Gaussian convergence through degree `r-1`.

No outer complete-face independence has been asserted.  The one-row
proper-product law is used only after the innermost polynomial has been
commuted next to one fixed outer observable.

---

## 2. Exact order-`r` axis injection

At order `r`, the label map in the one-step cumulant expansion can be
constant or a permutation.  Maps with image size between two and `r-1`
still vanish by proper-block independence.  Thus, for every fixed centered
`z in L^r(mu)`,

```text
lim_m kappa_r(R_mz)
 =a kappa_r(z)+b Phi_z,                               (2.1)

a=r^(1-r/2),       b=r!r^(-r/2),
Phi_z=int product_(i<r)z(x_i)dlambda.                 (2.2)
```

The full joint cumulant in the permutation term equals the displayed
centered top moment because every proper marginal of `lambda` is product.

The remaining issue is the outer limit of `Phi_z`.  Unlike the higher
nonlinear terms of Section 3, this one is exactly a linear cochannel
matrix coefficient.

### Lemma 2.1 (attenuation of the moving top moment)

For every centered `h in L^r(mu)`, put

```text
Phi_(h,d)=int_(eta_(d+1))
             product_(i<r)A_[d]h(x_i).               (2.3)
```

Then

```text
Phi_(h,d)=a^d Phi_h.                                  (2.4)
```

#### Proof

Let `s=r-1`.  Regarding `eta_(d+1)` as the proper-product joining of its
innermost slabs, its cochannel satisfies

```text
C_dA_[d]h=B_[d]C_0h.                                 (2.5)
```

Also

```text
(A_[d]h)^(tensor s)=D_[d](h^(tensor s)).              (2.6)
```

On persistent word sectors the exact common/independent angle is

```text
B_[d]^*D_[d]=N^((1-s)/2)I,
N=r^d.                                                (2.7)
```

Therefore

```text
Phi_(h,d)
 =<B_[d]C_0h,D_[d]h^(tensor s)>
 =N^((1-s)/2)<C_0h,h^(tensor s)>
 =r^(d(2-r)/2)Phi_h=a^dPhi_h.                        (2.8)
```

Only persistent word orthogonality and the physical forward identity are
used.  QED.

### Theorem 2.2 (physical cumulant at the row arity)

For every centered `h in L^r(mu)`,

```text
kappa_r(A_[d]h)
 =a^d kappa_r(h)+d b a^(d-1)Phi_h.                   (2.9)
```

In particular it tends to zero.

#### Proof

Apply (2.1) to the actual innermost scale in (1.2).  After taking the outer
limits, (2.4) gives the triangular recursion

```text
K_d=aK_(d-1)+b a^(d-1)Phi_h,       K_0=kappa_r(h).   (2.10)
```

Solving it gives (2.9).  Since `r>2`, `0<a<1`, and
`d a^(d-1)->0`.  QED.

Together with Proposition 1.1 and covariance preservation, Theorem 2.2
proves:

### Corollary 2.3 (Gaussian range through the row order)

For every finite family of bounded centered observables, all joint moments
of total degree at most `r` converge to the corresponding centered Gaussian
moments under the physical complete-grid averages.

The joint order-`r` statement follows by polarizing (2.9), with the
corresponding multilinear top coefficient.  The edge `r=5` therefore gives
physical Gaussian convergence through degree five, not merely through
degree four.

---

## 3. Subcritical influences and moments through `2r-1`

The order-`r+1` coefficient first appears nonlinear, but its cell degree is
still below the row arity and can be controlled.  We begin with the exact
illustration.  A surviving surjection of `r+1` cumulant arguments onto the
`r` row labels uses one label twice.  For centered `z`, put

```text
Theta_a(z)
 =int_(X^r) z(x_a)^2 product_(i!=a)z(x_i)dlambda.    (3.1)
```

Then

```text
lim_m kappa_(r+1)(R_mz)
 =r^((1-r)/2)kappa_(r+1)(z)
  +gamma_r sum_(a<r)Theta_a(z),                      (3.2)

gamma_r=binom(r+1,2)(r-1)!r^(-(r+1)/2).              (3.3)
```

The point is that the moving outer version of (3.1) has one linear role.
Rerooting at that role exposes only a quadratic conditional influence in
the repeated role.

### Lemma 3.1 (subcritical cell independence)

Every family of fewer than `r` distinct persistent cells of `eta_d` has
product law `mu^(tensor q)`.

#### Proof

Group the selected cells by their oldest innermost label.  If more than one
label is used, the family of used innermost slabs is proper and hence
product.  If only one is used, delete that common face coordinate.  Repeat
inductively through the remaining axes.  At depth zero nothing remains.
This is R-172 Lemma 1.1 and uses the certified innermost direction only.
QED.

For `N=r^d`, write `S_d=A_[d]h`.  If `u in[r]^d`, then `J_u^*` denotes
conditional expectation to the persistent cell `u`.

### Lemma 3.2 (one-cell influence of a low power)

For every bounded centered `h` and every integer `1<=n<=r-1`, there is a
constant `C_(n,h,r)`, independent of `d,u`, such that

```text
||J_u^*(S_d^n)-E(S_d^n)||_2<=C_(n,h,r)N^(-1/2).      (3.4)
```

The same statement holds for a fixed mixed monomial of degree `n` in
finitely many bounded complete-grid averages.

#### Proof

Expand

```text
S_d^n=N^(-n/2)sum_(v_1,...,v_n)
                  product_j h(x_(v_j)).              (3.5)
```

If `n<=r-2`, the set consisting of `u` and the distinct `v_j` has fewer
than `r` cells.  Lemma 3.1 shows that its conditional moment is exactly the
one obtained from `N` iid copies of `h`.  For iid normalized sums, replacing
the distinguished summand by an independent copy and using

```text
|x^n-y^n|<=n|x-y|(|x|^(n-1)+|y|^(n-1))              (3.6)
```

together with the standard fixed-moment bound for bounded iid normalized
sums gives an `L2` influence at most `C N^(-1/2)`.

When `n=r-1`, the same argument treats every term except those for which
`u,v_1,...,v_(r-1)` are `r` distinct cells.  R-172's physical axis-sector
classification says that the centered correlation of such a set is zero
unless it is one coordinate-axis line.  There are exactly `d` such lines
through `u`, and at most `(r-1)!` orderings per line.  Their total `L2`
contribution is bounded by

```text
d(r-1)!||h||_infinity^(r-1)N^(-(r-1)/2)
 <=C_(r,h)N^(-1/2),                                  (3.7)
```

because `d r^(-d(r-2)/2)` is uniformly bounded.  Repeated-cell collision
patterns were already included in the iid calculation.  Multilinearity
gives the mixed version.  QED.

For completeness, the multilinear form of the R-172 input follows from
its proof, not from polarization of one preferred sign.  Test the
conditional projection of a product on `r-1` cells against an arbitrary
centered bounded function on the cell `u`.  Equations R-172 (7.3)--(7.4)
kill the resulting `r`-cell matrix coefficient whenever the address word
has two nonconstant letters, and proper-slab independence kills an
intermediate innermost letter.  The only surviving word has one
permutation letter, namely a coordinate-axis line.  This works with a
different centered cell function in every role.  Thus (3.7) uses only the
single-cell multilinear axis theorem; it does not assert orthogonality of
full outer face algebras.

### Lemma 3.3 (decay of subcritical top polynomial interactions)

Let `1<=n_i<=r-1`, `i<r`, and suppose `n_b=1` for at least one role `b`.
For fixed centered polynomials `P_i` of degree at most `n_i` in finitely
many bounded complete-grid averages, with `P_b=A_[d]h_b` linear, the complete
innermost-role interaction satisfies

```text
|Delta_(eta_(d+1))(P_0,...,P_(r-1))|
 <=C r^(d(1-r/2)).                                   (3.8)
```

#### Proof

Reroot at the singleton role `b`.  The physical forward identity gives

```text
C_(b,d)A_[d]h_b=B_(b,d)C_(b,0)h_b.                  (3.9)
```

Center every remote `P_i`; the top interaction is unchanged.  Since

```text
B_(b,d)^*=N^(-1/2)sum_u(J_u^*)^(tensor(r-1)),        (3.10)
```

Lemma 3.2 bounds every centered remote factor in each summand by
`C_iN^(-1/2)`.  There are `N` words.  Cauchy--Schwarz in the base tensor
space therefore gives

```text
N^(-1/2)N product_(i!=b)(C_iN^(-1/2))
 =C N^((2-r)/2)=C r^(d(1-r/2)).                     (3.11)
```

Pairing with the fixed base response `C_(b,0)h_b` only changes `C`.  QED.

### Aggregate Bessel cross-check

There is a useful degree-free estimate which independently checks the
orientation in Lemma 3.3.  If the remote `P_i` are merely centered members
of `L2(eta_d)`, then

```text
|Delta_(eta_(d+1))(A_[d]h_b,(P_i)_(i!=b))|
 <=N^(-1/2)||C_(b,0)h_b||_2 product_(i!=b)||P_i||_2. (3.11a)
```

Indeed, the cell spaces `J_uH_0` are pairwise orthogonal, so Bessel gives

```text
sum_u||J_u^*P_i||_2^2<=||P_i||_2^2.                 (3.11b)
```

Insert (3.10).  Apply Cauchy--Schwarz to two of the `r-1` sequences
`(||J_u^*P_i||_2)_u`, and bound every remaining sequence in `l-infinity`
by its `l2` norm.  This gives (3.11a).

Estimate (3.11a) yields decay whenever the remote `L2` norms are uniform
in depth.  Through degree `2r-2` that uniformity is supplied by the moment
range proved below.  It does not alone settle the pattern `(r,1,...,1)`:
rerooting at a singleton would require a uniform `2r`-th moment of the
degree-`r` remote polynomial.  Theorem 3.5 instead reroots at that heavy
role and uses the exact R-442 adjoint identity.

### Theorem 3.4 (physical Gaussian moments through degree `2r-2`)

For every fixed family of bounded centered observables, every joint
cumulant of order

```text
3<=k<=2r-2                                           (3.12)
```

tends to zero under the physical complete-grid averages.  Consequently all
joint moments of total degree at most `2r-2` converge to the centered
Gaussian moments with the original covariance.

#### Proof

Orders at most `r` were handled in Sections 1--2.  Fix
`r<k<=2r-2`.  In the one-step label expansion, a nonzero map is constant
or surjective.  The constant maps contribute

```text
alpha_k K_(k,d-1),       alpha_k=r^(1-k/2),          (3.13)
```

with `|alpha_k|<1`.  A surjection has positive fiber sizes
`n_0,...,n_(r-1)` summing to `k`.  Since `k<=2r-2`, every `n_i<=r-1`, and
at least two roles are singletons.

Here is a direct moment--cumulant verification of the needed product
formula.  Compare the cumulant under `lambda` with the same cumulant under
the product law on its `r` roles; the latter is zero because at least two
independent role groups occur.  In the moment--cumulant expansion, a block
moment differs between the two laws only if that block meets every one of
the `r` roles.  Since `k<=2r-2<2r`, a set partition contains at most one
such full-role block.  Its difference is exactly

```text
Delta_lambda(product_(j in B_0)z_j,...,
             product_(j in B_(r-1))z_j),            (3.14a)
```

multiplied by scalar proper-marginal moments from all remaining blocks.
Centering each displayed within-role product does not change `Delta`.
Its degree in role `i` is at most `n_i`, and every original singleton role
belongs to the full-role block and remains linear.  This proves directly
that the surjective joint cumulant is a finite linear combination of the
interactions in Lemma 3.3.  That lemma bounds every outer-depth term by
`C a^(d-1)`, where `a=r^(1-r/2)<1`.  Hence

```text
|K_(k,d)|<=|alpha_k||K_(k,d-1)|+C a^(d-1).           (3.14)
```

Iteration makes the right side tend to zero.  Polarization and the
moment--cumulant formula finish the joint statement.  QED.

### Theorem 3.5 (heavy-role closure at degree `2r-1`)

Every scalar and joint cumulant of order `2r-1` tends to zero under the
physical complete-grid averages.  Hence Theorem 3.4 extends through total
degree `2r-1`.

#### Proof

As in Theorem 3.4, only constant and surjective label maps occur.  If all
fibers of a surjection have size at most `r-1`, Lemma 3.3 applies.  The
only remaining positive composition of `2r-1` into `r` parts is, up to a
role permutation,

```text
(r,1,...,1).                                        (3.15)
```

The moment--cumulant comparison used in (3.14a) is still valid because
`2r-1<2r`: a set partition contains at most one block meeting every role.
Every resulting top term therefore has the form

```text
Delta_(eta_(d+1))(P_d,A_[d]h_1,...,A_[d]h_(r-1)),   (3.16)
```

where `P_d` is the centered product of at most `r` bounded complete-grid
averages, possibly multiplied by scalar lower-block moments.

Reroot (3.16) at the role containing `P_d`.  Put `s=r-1` and

```text
q=C_(0,0)^*(h_1 tensor ... tensor h_s).              (3.17)
```

Since the `h_i` are bounded, `q` is bounded.  The remote singleton tensor
is exactly `D_(0,d)(h_1 tensor ... tensor h_s)`, so the R-442 adjoint
identity gives

```text
C_(0,d)^*D_(0,d)=beta_d A_[d]C_(0,0)^*,
beta_d=N^((1-s)/2)=N^((2-r)/2).                     (3.18)
```

Consequently the absolute value of (3.16) is

```text
beta_d |<P_d,A_[d]q>|.                               (3.19)
```

Let `v` be the least even integer at least `r+1`.  Since `r>=5`,
`v<=r+2<=2r-2`.  Theorem 3.4 makes the `L^v` norms of every fixed bounded
complete-grid average in (3.19), including `A_[d]q`, uniformly bounded in
`d`.  Hölder applied to the at most `r+1` factors in (3.19) therefore
bounds its inner product uniformly.  Hence (3.19) is `O(beta_d)` and tends
to zero.

The constant-label coefficient is
`alpha_(2r-1)=r^(1-(2r-1)/2)`, of modulus less than one.  The resulting
recursion has a decaying forcing term, so it tends to zero.  The argument
is multilinear; equivalently one may polarize the scalar statement.  QED.

### 3.6 The first unclassified incidence degree

At `k=2r`, a surjection may have fiber sizes

```text
(2,2,...,2).                                        (3.20)
```

The associated top term has a centered quadratic polynomial in every
role.  There is no linear role to which the forward identity of Lemma 3.3
can be applied, and no collection of `r-1` remote singleton averages to
which the R-442 adjoint identity (3.18) applies.  In conditional-projection
language the first unresolved object is a genuinely closed incidence
form such as

```text
Delta_(eta_(d+1))(S_(d,0)^2-ES_(d,0)^2,...,
                   S_(d,r-1)^2-ES_(d,r-1)^2).       (3.21)
```

Neither subcritical cell independence nor the single-cell axis theorem
classifies (3.21).  Decay of this quadratic-in-every-role form would extend
the theorem by one order, but no such estimate is presently certified.

---

## 4. Characteristic-function ledger

For bounded real `z`, write

```text
phi_z(t)=int exp(itz)dmu.                              (4.1)
```

Define the pure top interaction of the row joining by

```text
Delta_lambda(g_0,...,g_(r-1))
 =int product_i g_i(x_i)dlambda
  -product_i int g_i dmu.                             (4.2)
```

Because every proper marginal is product, (4.2) is unchanged if every
`g_i` is replaced by `g_i-int g_i`; it is the complete Hoeffding-top
functional.

The exact one-row characteristic-function identity is

```text
lim_m int exp(itR_mz)dmu
 =phi_z(t/sqrt(r))^r
  +Delta_lambda(exp(it z/sqrt(r)),...,
                 exp(it z/sqrt(r))).                 (4.3)
```

Formula (4.3) separates ordinary iid smoothing from the only nonproduct
row term.  Taylor expansion of the last term begins at degree `r`.
Lemma 2.1 controls its homogeneous degree-`r` coefficient on the moving
complete-grid polynomial.  Lemmas 3.2--3.3 control every coefficient
through degree `2r-2`, and Theorem 3.5 controls degree `2r-1` by rerooting
the unique heavy-role pattern.  At degree `2r`, the pattern `(2,...,2)`
first asks for the closed quadratic interaction (3.21).

A crude top-sector contraction gives only

```text
|Delta_lambda(g_0,...,g_(r-1))|
 <=product_i||g_i-int g_i||_2.                       (4.4)
```

For the exponential tests this is bounded in terms of `|t|` and the
`L2` norm of `z`, but it has no factor tending to zero with the outer
depth.  Moreover finite-stage sup norms of the normalized sums can grow
like `r^(d/2)||h||_infinity`, so a Taylor remainder cannot be passed through
all depths without a new uniform-integrability estimate.

Therefore (4.3) is not a closed scalar recursion for `phi_(A_[d]h)`.  A
proof that its top term vanishes for every fixed `t` would establish the
desired physical CLT, but that assertion is presently exactly the
higher-incidence compatibility problem.

---

## 5. Hard and noisy parity audits

### 5.1 The proper-slab tensor tower

Let

```text
W_r={x in F_2^r:sum_i x_i=0}                         (5.1)
```

and let the depth-`d` hard tensor array be Haar on `W_r^(tensor d)`.  Its
sign cells have the hard parity law on every axis line, every proper slab
family is product, and its weight-`r` cumulant sectors are exactly the axis
lines.  Adding independent biased cell noise gives the usual noisy-parity
coefficient `rho`.

For the centered unit sign, (2.9) becomes

```text
kappa_r(A_[d]h)
 =a^d kappa_r(h)+d b a^(d-1)rho.                     (5.2)
```

This tends to zero at both hard endpoints and every soft endpoint.  At
`r=5`, where `kappa_5(h)=0` for a symmetric sign, the exact fifth moment is

```text
E(A_[d]h)^5=d(120*5^(-5/2))(5^(-3/2))^(d-1)rho.     (5.3)
```

Thus hard parity is not a counterexample at the row order; its fifth
moment converges to the Gaussian value zero.  For `r=5`, Theorems
3.4--3.5 also control degrees six through nine.  The first unclassified
incidence degree is ten.

For a fixed higher moment, the tensor code reduces its computation to a
finite relation-state transfer on the dual code.  Pairings give the
Gaussian sectors, while unions of axis-line relations give additional
finite-depth sectors.  No all-order spectral-radius estimate for this
transfer is imported here.  Consequently the hard/noisy tensor tower is a
positive stress for (0.3)--(0.5), not a proof of the full CLT and not a
certified non-Gaussian limit.

It also lacks the final one-`T` origin: its iid time lift is Bernoulli and
has product separated clusters rather than the prescribed next tensor
level.  It may test a proposed finite identity but cannot refute the
one-`T` statement.

### 5.2 A counterfeit commuting hard-parity grid

The following exact construction shows why one-row line laws and formal
axis commutation alone are insufficient.  Take an even `r>=6`.  For every
axis `q`, let

```text
Y_q=(Y_(q,0),...,Y_(q,r-1))                           (5.4)
```

be independent hard-parity sign rows, and set

```text
X_(w_1,...,w_d)=product_(q=1)^d Y_(q,w_q).            (5.5)
```

Because `r` is even, multiplication of a whole row by a common sign leaves
its parity product unchanged.  Hence every axis line in (5.5) has exactly
the hard-parity law.  The uniform sum factorizes pointwise:

```text
r^(-d/2)sum_wX_w
 =product_(q=1)^d S_q,
S_q=r^(-1/2)sum_(i<r)Y_(q,i).                        (5.6)
```

The factors are iid, `ES_q^2=1`, and, for instance at `r=6`,
`E log|S_q|<0`.  Therefore (5.6) tends to zero almost surely while retaining
second moment one.  It is not Gaussian and is not uniformly integrable.

This is not a counterexample to R-438 or to the physical hierarchy.  Its
complete slabs have the form `Y_(q,a)Z` with one shared lower-dimensional
array `Z` and are not independent as probability algebras.  Indeed

```text
E|S_q|^4=3-2/r,
E|product_(q<=d)S_q|^4=(3-2/r)^d,                    (5.7)
```

whereas R-438's proper physical hierarchy has fourth moment
`3-2r^(-d)` for a unit sign.  The counterfeit fails at the first certified
complete-slab test.  It is retained to prevent the finite identity
`R_mR_n=R_nR_m` from being mistaken for a probability-law CLT by itself.

---

## 6. No transpose from common words to independent words

Let `W=[r]^d`, `N=|W|`, and let `s=r-1`.  The finite common and independent
coefficient laws on `W^s` are

```text
q(w_1,...,w_s)=N^(-1)1_(w_1=...=w_s),
p(w_1,...,w_s)=N^(-s).                                (6.1)
```

Every permutation of the depth axes, including a transpose of two scale
indices, acts by the same bijection on the word in every remote role.  It
therefore preserves the diagonal support in (6.1).  No such transpose can
turn `q` into `p` when `s>=2` and `N>1`.

A role-dependent family of word permutations sends the diagonal to only
`N` tuples

```text
(pi_1w,...,pi_sw),       w in W,                     (6.2)
```

not to all `N^s` tuples.  Averaging independent role permutations does
produce the product law, but its state-preserving Markov normalization acts
on the centered tensor statistic as

```text
B_[d]y mapsto N^((1-s)/2)D_[d]y,                     (6.3)
```

the Hellinger attenuation of R-434.  Removing the coefficient in (6.3)
requires a nonpositive Hilbert resampling operator.

At the level of physical times, a role-dependent axis permutation changes

```text
sum_q p_(w_q)(m_q)
```

into a different role-dependent assignment of the scales.  The resulting
roles are no longer one common graph row for `T^(times s)`.  Thus there is
no finite-scale transpose identity whose one iterated order is the physical
common statistic and whose reverse is the unattenuated independent
statistic.

---

## 7. Consequences for all-moment attenuation

If a full physical CLT held for one fixed `r` and every bounded top payload,
then the common statistic would converge in every fixed `L^p` to ordinary
Gaussian moments, while the independent statistic would converge to the
decoupled Gaussian chaos.  The all-moment argument of R-436 would then force
the coefficient of every exact state-preserving positive alignment to tend
to zero.

The present theorem supplies moments through degree `2r-1`.  Jensen can
therefore use any fixed even `p<=2r-2`, giving a strict coefficient bound
below one when the corresponding Gaussian/chaos moments differ, but not
the `p->infinity` conclusion for one fixed response.

R-425 may be iterated to produce proper-product rows of arbitrarily large
arity.  Hence for each preassigned finite `p`, one can first choose an
amplified arity `R` with `2R-1>=p` and obtain physical Gaussian moments
through degree `p`.  This does not yield all moments for one fixed
hierarchy: the joining, response payload, depth system, and any proposed
positive comparison change with `R`.  In particular one may not take
`p->infinity` inside one sequence of alignment identities.

There is nevertheless one exact diagonal consequence which requires no
uniform estimate in the arity.

### Corollary 7.1 (diagonal CLT across amplified arities)

Let `lambda_n` be the sequence of genuine proper-product off-diagonal rows
obtained by iterating R-425, so

```text
r_n=2^n(r_0-2)+2 -> infinity.                        (7.1)
```

For every fixed finite family of bounded centered observables
`h_1,...,h_l`, there are depths `d_n->infinity` such that, in the separate
R-109 hierarchy built from `lambda_n`,

```text
(A_[d_n]^(n)h_1,...,A_[d_n]^(n)h_l)                 (7.2)
```

converges in distribution to the centered Gaussian vector with covariance
`(<h_i,h_j>)_(i,j)`.

#### Proof

Choose integers `L_n->infinity` with `L_n<=2r_n-1`.  For fixed `n`, there
are only finitely many joint monomials in `l` variables of total degree at
most `L_n`.  Theorems 3.4--3.5 allow `d_n` to be chosen so large that all
their moments differ from the corresponding Gaussian moments by at most
`1/n`; enlarge it also so that `d_n>=n`.  Every fixed joint moment then
converges to its Gaussian value.  The preserved second moments give
tightness, and the convergent higher even moments give uniform
integrability along every fixed polynomial test.  The multivariate
Gaussian law is moment determinate, so the method of moments gives (7.2).
QED.

Corollary 7.1 is a triangular-array statement, not an order-descent
theorem.  R-448 shows why it does not retain a fixed defect: under the
conditional-square lift the individual cochannel norms satisfy
`Gamma_(n+1)<=Gamma_n^2`, and in noisy parity the top coefficient is
literally squared at each lift.  Thus the nonproduct witness, its response
vector, and the positive alignment all change with `n` and may become
arbitrarily soft.  Gaussianity of (7.2) therefore supplies no conclusion
about the original fixed joining or arbitrary separated correlations of
`T`.

---

## 8. Quantifier and boundary audit

1. All uses of the bad row occur with every outer scale fixed.  No two
   nested weak limits are exchanged and no rate of mixing is assumed.
2. Arbitrary signed times are allowed.  Only commutativity of integer powers
   and the given proper-product row limit are used; invertibility handles
   negative powers.
3. The arity edge `r=5` is included.  It gives Gaussian joint moments
   through degree nine.  Order ten is the first unclassified incidence
   degree for a general bounded observable.
4. Boundedness of `h` guarantees every fixed finite-depth moment, but the
   deterministic bound on `A_[d]h` grows like `r^(d/2)`.  It does not give
   depth-uniform integrability above the certified order.
5. Formula (2.9) is a physical persistent-sector identity.  Formula (3.5)
   is not silently replaced by a static tensor-code value or a reverse
   ordered limit.
6. The hard/noisy tensor tower is a finite-alphabet stress, not a one-`T`
   counterexample.  The factorized parity grid is weaker still and is
   explicitly rejected by the complete-slab fourth test.
7. No claim is made that failure to prove the characteristic-function
   decay is evidence against a physical CLT.  It identifies the first
   exact higher-incidence lemma that such a proof must supply.
8. The common/independent support calculation is finite and exact.  It does
   not use axis exchangeability of the ordered hierarchy.

**Status.**  Completed physical cumulant recursion and Gaussian joint
moment convergence through total degree `2r-1`, with the exact first
unclassified multiplicity pattern `(2,...,2)` at order `2r` and the
characteristic-function obstruction isolated.  No full CLT, no
non-Gaussian one-`T` counterexample, and no unrestricted multiple-mixing
conclusion are claimed.
