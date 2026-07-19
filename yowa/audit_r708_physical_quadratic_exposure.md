# Independent hostile audit of R-708

Frozen primary artifacts:

```text
physical_quadratic_exposure_r708.md
SHA-256 69c1170acdd832ecbe3bbe8eef218027e42a549cfdd40c6bd5dfd15c07f5516a

verify_r708_physical_quadratic_exposure.py
SHA-256 5ce164b15082d17330cec9326997d6605862b44ec68c9ddd7882fc7845e377b1
```

## Verdict: ACCEPT the coercive half and the stated frontier

The calibrated rank-one theorem is correct.  For one genuinely normalized
tuple of physically typed role quadratics in a common proper-product role
law, correlation `rho->1` forces, dimension-independently at fixed `r`, all
of the following:

```text
target relation defect squared = 2(1-rho),
max_i E(|Q_i|-1)^2 ->0,
an R-703 monomial/C4 rounding,
a rounded sign-product relation at every target,
and injective monomial addresses under the pure-rectangle support premise.
```

The explicit Boolean-defect estimate

```text
eta_i<=2(9^(r+1)r+9)sqrt(2 gamma)
```

is valid with no hidden small-`gamma` assumption.  It remains true for a
negative oriented correlation, where the right side is merely very large.
The Bonami/interpolation constant `1/9`, every power of nine, and the
remote-product telescope all check.

Equally importantly, the frozen report does **not** claim the still-missing
exposure.  The raw R-701 scalar is a high-mass sum of characters, not one
rank-one correlation.  R-708 correctly leaves as `(X)` the conversion to a
mass-`1+o(1)`, support-preserving physical rank-one barycenter, or an
equivalent nonlinear dual certificate.  The distinction between an
abstract role law and a literal recursively proper ordered one-`T` face
hierarchy is explicit and is forced by the report's own static hard-law
stress.

I found no mandatory repair to the frozen primary.  The result should be
registered as a completed **calibration/coercivity theorem plus a sharpened
exposure frontier**, not as completion of R-708 `(X)` and not as a proof of
multiple mixing.

---

## 1. Correlation domain and the exact every-target relation

Fix a target role `i` and put

```text
R_i=product_(j!=i)Q_j.
```

The remote roles form a proper family, so their joint marginal is the
product of the fair cubes.  Normalization gives

```text
||R_i||_2^2=product_(j!=i)||Q_j||_2^2=1,
||Q_i||_2=1.                                           (1.1)
```

Consequently Cauchy--Schwarz actually gives the two-sided bound

```text
-1<=rho=sigma E Q_iR_i<=1.                            (1.2)
```

Thus

```text
gamma=1-rho in [0,2],
delta=sqrt(2 gamma)
```

is always defined.  Direct expansion yields, for every target in the same
law,

```text
||Q_i-sigma R_i||_2^2
 =1+1-2 sigma E product_jQ_j
 =2 gamma.                                             (1.3)
```

No norm of the full product `product_i Q_i` is used.  In particular, R-708
does not incorrectly assert
`||product_iQ_i-sigma||_2^2=2 gamma`; that identity need not hold before
rounding because the full role law can be dependent.

The theorem remains valid if `rho<0`.  Then `gamma>1`, the relation defect
is large, and the near-Boolean upper bound is noninformative but true.  The
independent checker constructs exact proper-product top-interaction laws
with both positive and negative `rho`, verifies `gamma in [0,2]`, and
checks (1.3) role by role.

---

## 2. Bonami interpolation and the `1/9` lower bound

Put

```text
a_i=E_(beta_i)|Q_i|.
```

Since `E Q_i^2=1`,

```text
eta_i=E(|Q_i|-1)^2=2(1-a_i),
a_i<=1.                                                (2.1)
```

For a degree-at-most-two polynomial on an unbiased product cube, Bonami at
`p=4` says

```text
||Q_i||_4<=3||Q_i||_2=3.                              (2.2)
```

Interpolation of `L2` between `L1` and `L4` has exponent `1/3` on `L1`:

```text
1=||Q_i||_2
 <=||Q_i||_1^(1/3)||Q_i||_4^(2/3)
 <=a_i^(1/3)3^(2/3).                                  (2.3)
```

Cubing gives exactly

```text
a_i>=1/9.                                             (2.4)
```

There is no suppressed square, fourth power, or dimension-dependent
constant.  The independent checker exhausts all nonzero quadratic
coefficient vectors in `{-1,0,1}^6` on four variables, checking both the
even-moment form of (2.2) and the derived normalized `L1` floor (2.4).

The fair product cube is essential here.  Properness between role blocks
does not give hypercontractivity inside an arbitrary dependent one-role
slab.  R-708 correctly lists the honest fair marginal as part of the
rank-one exposure which `(X)` must produce.

---

## 3. Quantitative near-Boolean coercivity and constants

Taking absolute values in (1.3), applying the reverse triangle inequality,
then using the remote product marginal gives

```text
|a_i-product_(j!=i)a_j|<=delta.                       (3.1)
```

Let `P=product_i a_i`.  Multiplication by `a_i<=1` yields

```text
|a_i^2-P|<=delta.                                    (3.2)
```

Set `t=sqrt(P)`.  By (2.4), `a_i>=1/9`, so

```text
|a_i-t|
 =|a_i^2-P|/(a_i+t)
 <=9 delta.                                          (3.3)
```

Also

```text
t^2=P>=9^(-r),       0<t<=1.                         (3.4)
```

The product telescope uses only factors in `[0,1]` and gives

```text
|t^2-t^r|
 =|product_i a_i-product_i t|
 <=sum_i|a_i-t|
 <=9r delta.                                         (3.5)
```

For `r>=3` and `0<=t<=1`,

```text
t^2-t^r=t^2(1-t^(r-2))
 >=t^2(1-t)
 >=9^(-r)(1-t).                                      (3.6)
```

Combining (3.3)--(3.6),

```text
1-t<=9^(r+1)r delta,
1-a_i<=1-t+|a_i-t|
      <=(9^(r+1)r+9)delta.                           (3.7)
```

Equation (2.1) proves the frozen constant.  Every inequality is valid for
all `gamma in [0,2]`; small `gamma` is needed only to make the result
useful and eventually cross the R-703 threshold.  Exact rational grids and
continuous randomized searches in the independent checker found no scalar
counterexample, including the `delta=0` branch.  At `delta=0`, positivity
from (2.4) forces all `a_i=1`, as required.

When `rho=1`, (1.3) has zero defect and (3.7) has zero right side, so every
`Q_i` is a sign and the every-target hard relation holds.  The exact
corollary needs neither compactness nor a bound on the number of variables.

---

## 4. R-703 rounding and the remote-only telescope

Once `eta=max_i eta_i` is below the audited R-703 threshold, each role has
an exact Boolean homogeneous quadratic `H_i` satisfying

```text
||Q_i-H_i||_2<=sqrt(2 eta).                           (4.1)
```

To compare the target relation with its rounded version, first replace the
target `Q_i`, then telescope only the remote product.  Every term in that
remote telescope is a function of the proper role family
`[r] minus {i}`.  Its marginal is a literal tensor product, so the `L2` norm
factorizes exactly:

```text
||(Q_k-H_k)
  product_(j before k)Q_j product_(j after k)H_j||_2
 =||Q_k-H_k||_2
  product_(j before k)||Q_j||_2
  product_(j after k)||H_j||_2
 <=sqrt(2 eta).                                      (4.2)
```

There are `r-1` remote replacements and one target replacement.  Together
with (1.3), this gives

```text
||H_i-sigma product_(j!=i)H_j||_2
 <=sqrt(2 gamma)+r sqrt(2 eta).                      (4.3)
```

No generalized full-role Hölder estimate and no independence of all `r`
roles are hidden here.  The independent checker enumerates an exact
three-role top-interaction law with non-Boolean rational quadratics and
verifies each remote term norm and (4.3).

Because `H_i` is a sign, multiplication by it is an isometry and turns the
left side of (4.3) into

```text
||product_jH_j-sigma||_2.                            (4.4)
```

Thus R-708 obtains exactly the rounded product defect consumed by
R-700/R-707; it does not need a pre-rounding estimate on
`product_iQ_i-sigma`.  The same common law supplies (4.3) for every target,
so a role containing a C4 can be selected without constructing another
joining or rematricizing occurrence axes.

---

## 5. KS variable scope and support-preserving injectivity

If `Q_i` uses only variables in a finite set `V_i`, its sign rounding and
R-703 approximation may be performed on the reduced cube `V_i`.  A fixed
choice at zeros of `Q_i` keeps the sign function on that reduced cube.
Therefore the approximant need not introduce a genuinely irrelevant
outside variable.

Let `S_i` be the nonzero edge-coefficient support of `Q_i`.  If an edge of
the rounded `H_i` is outside `S_i`, Walsh orthogonality makes its squared
contribution to `||Q_i-H_i||_2^2` exactly

```text
1       for a monomial edge,
1/4     for a C4 edge.                                (5.1)
```

Under `2 eta<1/4`, either contribution contradicts (4.1).  Hence every
rounded edge lies in `S_i`.  The R-703 threshold is more than sufficient,
because `eta<1/128` implies `2 eta<1/64<1/4`.

Now suppose the pure coefficient rectangle

```text
S_0 times ... times S_(r-1)
```

is contained in the complete-injective selector.  Every `S_i` is nonempty
by normalization.  If supports of two different roles shared a vertex,
choose one incident edge from each and arbitrary edges from all other
supports.  The resulting Cartesian coefficient is nonzero—the coefficient
of a pure tensor is the product of the nonzero factor coefficients—but its
chosen occurrence addresses repeat that vertex.  This contradicts selector
injectivity.  Therefore

```text
Vert(S_i) intersect Vert(S_j)=empty       for i!=j.  (5.2)
```

Every rounded monomial choice is consequently globally injective.  The
independent checker exhausts finite edge-support pairs to verify the
rectangle-to-disjoint-unions implication and independently checks the
Parseval costs in (5.1).

This conclusion is correctly conditional on a **support-preserving pure
rank-one exposure**.  A signed sum of rank-one tensors can cancel outside
the selector even when the total tensor is selector-supported; its
individual rectangles need not satisfy the premise.  R-708 explicitly
retains this as part of `(X)`.

---

## 6. Positive barycentric calibration

For a probability barycenter of normalized, physically typed rank-one
correlations, orient each term so that

```text
rho_t=sigma_t E product_iQ_(i,t)<=1.
```

The two-sided Cauchy bound also gives `rho_t>=-1`, so
`1-rho_t` is a bounded nonnegative quantity.  If

```text
R=int rho_t dnu(t)->1,
```

then

```text
int(1-rho_t)dnu(t)=1-R->0.                            (6.1)
```

Markov selection may therefore choose one depthwise component with
`gamma_t->0`.  No recurrence of its address label is needed.

For a positive finite projective decomposition of total mass `A`, the
same exact identity is

```text
sum_t alpha_t
 ||Q_(i,t)-sigma_t product_(j!=i)Q_(j,t)||_2^2
 =2 sum_t alpha_t(1-rho_t)
 =2(A-R).                                             (6.2)
```

Thus `A->1` together with `R->1` forces a good component by this averaging
route.  If `A>1` remains fixed, the scalar equation `R=1` leaves a positive
average defect budget.  This does not assert that no particular
decomposition with excess mass can happen to contain a good component; it
correctly says that scalar value one alone no longer forces one.  The
independent checker verifies both the probability-mass and excess-mass
ledgers exactly.

---

## 7. Raw R-701 character mass and the one-cut norm

For the alternating matchings, a direct dynamic program gives

```text
h_3=168,       h_4=19296,       h_5=3134720.         (7.1)
```

The `h_r^2` raw characters are distinct and each has positive coefficient
`r^(-2r)`.  Hence the literal coefficient mass is

```text
A_char=h_r^2/r^(2r),                                  (7.2)
```

namely

```text
3136/81,
363609/64,
393058779136/390625.                                  (7.3)
```

The last value is approximately `1006230.47`, so normalizing this raw
decomposition to probability mass changes a crossed value one into average
correlation about `9.94e-7`.  No character correlation is forced near one.
The independent checker recomputes the balanced-map counts rather than
copying the listed `h_r` values.

The R-693/R-664 one-cut statement is also used correctly.  In the selected
`r=5` crossed cut, the normalized coefficient functional has bipartite
projective/nuclear norm

```text
A_cut=(tau_x/3125)^2>1.                               (7.4)
```

The independently checked radical lower bounds give

```text
tau_x>5390>3125,
```

so (7.4) is strict without floating point.  Scaling the polar partial
isometry by `3125^2/tau_x^2` produces crossed value one with norm strictly
below one in that single cut.  Therefore the number one is not a Cauchy
equality there.  R-693 then rejects that particular polar tensor in another
mandatory cut; it does not prove a universal all-cut optimum.

This is exactly the role assigned to the example in R-708.  The large raw
mass and the optimized one-cut norm both block a naive equality argument,
while simultaneous positivity, face identities, and all physical cuts may
still contain the missing nonlinear coercion.  R-708 does not claim that
the polar tensor is a feasible physical counterexample.

---

## 8. Abstract `lambda`, the literal hierarchy, and moving addresses

The one-law calibration theorem does not manufacture the face hierarchy
needed by the terminal contradictions.  The static density

```text
d lambda/d(tensor_i beta_i)=1+sigma product_iH_i     (8.1)
```

has every proper role marginal product and satisfies

```text
product_iH_i=sigma,
gamma=eta_i=0.                                       (8.2)
```

It can use globally injective monomials or a C4 target.  There is no
contradiction because (8.1) need not be one oldest-slab law in a persistent
same-source ordered hierarchy.  R-708 correctly lists the extra terminal
requirements: literal internal-face projectivity, inherited properness at
every depth, a fixed centered base cell-Walsh origin, and simultaneous row
and column pulls in one source.  The independent checker exhausts the
proper marginals of the static top-sign law.

The updated absence of a **fixed finite address algebra** requirement is
also correct.  Once `(X)` gives at each depth a support-preserving physical
tuple with `gamma_d->0`, all relevant estimates are uniform in the number
and names of address variables:

1. Theorem 2.1 and R-703 are dimension-independent;
2. Proposition 3.2 transfers injectivity at that depth;
3. R-700/R-707 have depth- and address-independent terminal floors for the
   fixed centered base Walsh observable.

Thus the coefficient support and rounded edge/C4 may move with depth.  What
must remain fixed is their one-`T` provenance: the base observable, actual
oldest-role grouping, selected physical state/cut, and membership of each
depthwise rectangle in the complete injective selector.  R-699/R-704 block
a generic compactness argument for freezing addresses; they do not refute
this depthwise uniform-floor route.

---

## 9. Exact remaining exposure wall

The implication proved by R-708 starts from one normalized correlation

```text
sigma E product_iQ_i=1-o(1).                         (9.1)
```

The raw R-701 number is instead a large sum of small character correlations.
A target-versus-remote coefficient such as

```text
|<B_dq_d,g_d>|>=c_r
```

does not solve the problem either: `g_d` may be entangled across the remote
roles, and the coefficient is not approaching one.  Growing tensor
dimension gives no dimension-free overlap of an arbitrary entangled unit
vector with a remote product tensor.

Accordingly the remaining `(X)` is accurately stated as an
order/multi-cut/face theorem producing mass `1+o(1)` of physically typed,
support-preserving, fully role-rank-one correlations, or an equivalent
nonlinear strict-gap/coercive dual.  Selecting a finite P/Q state and cut,
proving the rank-one exposure, and establishing literal one-`T` ordered
provenance are separate tasks.  No step in the frozen report silently
identifies them.

---

## 10. Independent checker and final classification

The independent artifact

```text
verify_audit_r708_physical_quadratic_exposure.py
```

does not import the primary checker.  It verifies:

1. raw history counts and all three exact character masses;
2. the certified R-693 one-cut lower bound `tau_x>5390`;
3. positive and negative `rho`, `gamma in [0,2]`, and every-target defects;
4. the Bonami/interpolation `L1` floor on exhaustive quadratic grids;
5. the scalar coercivity constants on rational and randomized grids;
6. the remote-only telescope in an exact top-dependent law;
7. KS support costs and pure-rectangle vertex disjointness;
8. the static hierarchy firewall; and
9. probability and excess projective-mass ledgers.

The frozen primary checker, frozen manifest, R-693 dependency checkers, and
this independent checker all pass.

**Final classification: ACCEPT.**  Register the dimension-free calibrated
rank-one coercivity, every-target rounded relation, and support-preserving
injectivity transfer as completed.  Register `(X)`—conversion of the raw
R-701 response to a physical mass-`1+o(1)` rank-one certificate—as still
open.  Do not infer a terminal contradiction from an abstract static law,
do not demand a recurring finite address set, and do not weaken the fixed
base-observable/oldest-role one-`T` provenance requirement.
