# Independent hostile audit of R-709

Frozen primary artifacts:

```text
robust_quadratic_terminal_r709.md
SHA-256 a71c6a296d207dc9e207638edd87c27fc4e0899d26019d933e05afba165d7d05

verify_r709_robust_quadratic_terminal.py
SHA-256 b4112ca66e4b1f3aa67834292435a719336ee38a0422ab8477894d2e45395358
```

## Verdict: ACCEPT in the strengthened normative physical scope

The robust terminal inequality is correct:

```text
epsilon+r(2r-1)^r sqrt(2 eta) >= 1/256,
```

for every fixed `r>=5` under the hypotheses now stated in the frozen
primary.  The R-703 normalization and threshold are used correctly;
Bonami contributes exactly the factor `2r-1`; generalized Hölder is valid
under an arbitrarily dependent full role law; the product telescope has the
advertised powers; and the two rounded terminal alternatives have floors
`1/256` and `1/4` respectively.

The normative physical-hierarchy paragraph added before freezing is
essential and sufficient.  An abstract law with fair product role cubes
and every proper role marginal product does **not** imply the conclusion.
The exact static density `1+product_i H_i` gives `eta=epsilon=0` even for
globally injective monomials.  R-700 and R-707 become applicable only when
the relation is a literal function on an oldest-slab law `eta_(d+1)` in the
same recursively proper, arbitrary-face-projective hierarchy, with fixed
centered cell-Walsh payload typing.  The frozen primary now says exactly
this.

No further mathematical edit is required.  R-709 remains a conditional
terminal theorem: it neither extracts the rank-one physical quadratic from
the raw R-701 sum nor freezes a payload along the original bad row.

---

## 1. R-703 input, normalization, and threshold

For each role put

```text
eta_i=E_(beta_i)(|Q_i|-1)^2,
eta=max_i eta_i.                                          (1.1)
```

The marginal `beta_i` is an honest unbiased product cube, and
`||Q_i||_2=1`.  These are exactly the hypotheses and normalization of
R-703.  If the maximum is strictly below

```text
eta_0=min(4c^2,1/128),                                    (1.2)
```

then every `eta_i<eta_0`, so R-703 can be applied role by role.  It returns
an exact Boolean homogeneous quadratic `H_i` with

```text
||Q_i-H_i||_2^2<=2 eta_i<=2 eta.                          (1.3)
```

Every `H_i` is pointwise a sign and is either a signed pair monomial or a
frustrated signed four-cycle on four distinct variables.  Taking the
maximum in (1.1) loses no factor.  The R-703 theorem is dimension-free, so
the number of displayed address signs does not enter (1.2) or (1.3).

The independent checker verifies the normalization on the exact rational
sharp family

```text
Q=(4 x_1x_2+3 x_3x_4)/5,
H=x_1x_2,
```

for which `E Q^2=1`, `eta=2/5`, and `||Q-H||_2^2=eta`.
This finite example is a normalization stress; the small-defect theorem
itself is the already audited R-703 input.

---

## 2. Bonami constant and the fair-cube firewall

For an unbiased-cube polynomial of degree at most `d`, the standard
hypercontractive estimate is

```text
||F||_p <= (p-1)^(d/2)||F||_2,          p>=2.             (2.1)
```

Here `d=2` and `p=2r`, hence the multiplier is exactly

```text
(2r-1)^(2/2)=2r-1.                                      (2.2)
```

Both `Q_i` and `Q_i-H_i` have degree at most two, while `H_i` is a sign.
Therefore

```text
||Q_i||_(2r)<=2r-1,
||Q_i-H_i||_(2r)<=(2r-1)sqrt(2 eta),
||H_i||_(2r)=1.                                         (2.3)
```

There is no missing square root and no accidental factor
`(2r-1)^2`.  The independent checker exhausts all 728 nonzero coefficient
vectors in `{-1,0,1}^6` on the four-variable quadratic space at
`p=10,12`, checking the equivalent exact even-moment inequality.

The product-cube premise is indispensable precisely here.  An arbitrary
one-role slab law `eta_d` may have internal Walsh dependencies and need not
satisfy (2.1).  The frozen normative paragraph correctly distinguishes:

```text
beta_i:  the exposed finite fair address vector used for R-703/Bonami;
eta_d:   the whole physical oldest slab carrying the face hierarchy.   (2.4)
```

It neither declares the entire slab iid nor replaces physical projectivity
by an abstract fair cube.

---

## 3. Generalized Hölder under arbitrary full-role dependence

For arbitrary role-local functions `f_i`, ordinary Hölder with `r` equal
exponents, applied to `|f_i|^2`, gives

```text
||product_i f_i||_(L2(lambda))^2
 =E_lambda product_i |f_i|^2
 <=product_i (E_lambda |f_i|^(2r))^(1/r).             (3.1)
```

Taking square roots and using only the one-role marginals yields

```text
||product_i f_i||_(L2(lambda))
 <=product_i ||f_i||_(L(2r)(beta_i)).                 (3.2)
```

No independence of the full `r`-tuple is used.  In fact, even the
proper-role product hypothesis is not needed for (3.2); it is needed later
for the physical hierarchy and terminal theorems.  The independent checker
tests (3.1), in exact rational arithmetic, on full top-parity laws whose
proper marginals are uniform but whose complete role tuple is maximally
dependent.

---

## 4. Product telescope and exponent ledger

The algebraic identity

```text
product_i Q_i-product_i H_i
 =sum_(k=0)^(r-1)
   (product_(j<k)Q_j)(Q_k-H_k)(product_(j>k)H_j)      (4.1)
```

is exact.  In its `k`-th term there are `k` preceding `Q` factors, one
difference factor, and only sign factors after it.  Equations (2.3) and
(3.2) therefore give

```text
||term_k||_2
 <=(2r-1)^(k+1)sqrt(2 eta).                           (4.2)
```

Since `2r-1>=1` and `k+1<=r`,

```text
sum_(k=0)^(r-1)(2r-1)^(k+1)
 <=r(2r-1)^r.                                         (4.3)
```

Thus, if `Delta_H` denotes the actual rounded sign-product defect,

```text
Delta_H
 <=epsilon+r(2r-1)^r sqrt(2 eta)=:epsilon_H.          (4.4)
```

The primary uses `epsilon_H` as an upper bound, which is logically enough:
each terminal theorem gives a lower bound on `Delta_H`, so it also gives
the same lower bound on `epsilon_H`.  The independent checker verifies
(4.1) on an exact rational grid and checks (4.2)--(4.3) through several
arities.

---

## 5. The C4 terminal branch and role-selection firewall

Suppose one rounded `H_k` is a frustrated C4.  It is a pointwise sign on
four distinct physical address words, formed from copies of the one fixed
centered cell-Walsh sign in role `k`.  All other `H_i` are arbitrary
role-local signs for purposes of R-707.  Their Fourier supports may overlap
the target and one another.

The rounded relation is a function on the same literal `eta_(d+1)` as the
original relation, so its four face pulls coexist in `eta_(2d+1)` and the
audited R-707 theorem applies.  Hence

```text
Delta_H>=1/256.                                         (5.1)
```

If the C4 occurs in role `k` rather than the role initially named zero,
one simply chooses its edge for the face pulls and reindexes the oldest
slabs in the scalar sign lemma.  This does not require invariance of the
full joining, occurrence rematricization, or a permutation of chronological
axes.  The frozen primary's new role-selection paragraph states this
correctly.

R-707 computes the target `1/16` bias using a common cell-Walsh payload.
Fair bits with address-dependent payload channels are not a substitute.
The independent checker makes this sharp: the intended common-payload C4
expansion has constant `1/16`, whereas attaching a separate channel to each
address leaves the local cubes fair but changes that constant to zero.
The fixed physical payload clause therefore carries real content.

---

## 6. The all-monomial terminal branch

If no `H_i` is a C4, every rounded payload has the form

```text
H_i=tau_i z_i(X_(a_i))z_i(X_(b_i)),
tau_i in {+-1}.                                        (6.1)
```

The product of the coefficient signs `tau_i` can be absorbed into the
relation sign `sigma` without changing the defect.  The normative physical
premise supplies the literal oldest-role hierarchy and fixed centered
payloads; the additional R-709 hypothesis supplies global injectivity of
the `2r` complete pair addresses.  These are exactly the audited R-700
scope requirements.

R-700's quantitative sandwich says

```text
1-product_(i>0)|E z_i|^8 <=4 Delta_H.                  (6.2)
```

Every exposed cell-Walsh sign is fair, so all means in (6.2) vanish.  It
follows that

```text
Delta_H>=1/4.                                          (6.3)
```

Taking the smaller of (5.1) and (6.3), then using (4.4), gives exactly
R-709 equation (0.4).  No injectivity is needed in the C4 branch, and no
C4 role is incorrectly passed to R-700.

---

## 7. Static density stress and why the new premise is necessary

Let every role carry an independent fair two-bit cube and put

```text
H_i(x_i,y_i)=x_i y_i.
```

Relative to the product of all role cubes, define

```text
d lambda=(1+product_i H_i)d beta.                       (7.1)
```

The density is nonnegative and integrates to one.  If any role is omitted,
integrating its centered `H_i` kills the second term, so every proper role
marginal is exactly its product fair-cube law.  Nevertheless,

```text
product_i H_i=1                   lambda-a.s.          (7.2)
```

Choose formally disjoint pair addresses for the roles.  Taking `Q_i=H_i`
then gives

```text
eta=0,        epsilon=0,
```

and all pairs are globally injective.  Thus (7.1) satisfies every
law-theoretic marginal and algebraic condition but violates the numerical
conclusion.  What it lacks is the persistent literal two-block face
hierarchy used by R-700/R-707.

The independent checker enumerates (7.1) for five roles, verifies every
proper marginal, the hard top product, fair one-role cubes, and injective
formal pairs.  This is not a counterexample to the frozen theorem because
the newly frozen normative premise explicitly excludes it.  It is the
decisive reason that “physically typed” cannot mean only that coordinates
have address labels.

---

## 8. Fixed-`r` quantifier and compatibility with R-708

The R-703 threshold is universal, and the final hard-line floor `1/256` is
independent of `r>=5`.  The rounding-loss coefficient, however, is

```text
B_r=r(2r-1)^r,                                         (8.1)
```

which grows rapidly with `r`.  R-709 concludes only that, for each fixed
`r`, simultaneous `epsilon->0` and `eta->0` are impossible.  It gives no
uniform assertion for a sequence in which `r` itself grows unless a rate
strong enough to overcome (8.1) is separately supplied.  The frozen
primary makes the fixed-`r` quantifier explicit.

The new R-708 calibrated rank-one coercivity result is compatible with
R-709 and may discharge the near-Boolean calibration in a future pipeline.
For one genuinely normalized, physically typed rank-one correlation,
R-708 derives `eta_i->0` dimension-independently and obtains a rounded sign
relation at every target.  Such a rounded relation can be sent directly to
R-700/R-707; if the same exposure also supplies R-709's product defect
`epsilon`, it satisfies R-709's hypotheses as well.

There is no circularity.  R-709 is an implication from `epsilon,eta` and
physical typing; it does not insist that `eta->0` be a separate primitive
assumption.  Conversely, a raw R-701 crossed scalar value is not yet the
single rank-one correlation required by R-708, and the R-708 coercive
calculation does not by itself supply the fixed one-source payload or the
ordered hierarchy.  Those exposure/tightness firewalls remain upstream.

---

## 9. Independent checker and final classification

The independent artifact

```text
verify_audit_r709_robust_quadratic_terminal.py
```

does not import the primary checker.  It checks:

1. R-703's squared-defect normalization on an exact rational example;
2. the degree-two Bonami `p=2r` exponent and constant on exhaustive finite
   coefficient grids;
3. generalized Hölder under full top-parity dependence;
4. the exact product telescope and its powers;
5. the two terminal floors and their minimum;
6. the five-role static density stress with every proper marginal;
7. global formal pair injectivity in that stress; and
8. common-payload versus address-channel C4 constants.

The frozen primary manifest, frozen primary checker, independent checker,
and independent audit manifest all pass.

**Final classification: ACCEPT.**  Register R-709 as a completed
conditional robust terminal theorem for each fixed `r>=5`, only with the
literal recursively proper ordered hierarchy, arbitrary-face projectivity,
fixed centered cell-Walsh physical typing, fair exposed address cubes,
C4 role selection inside the same oldest-role relation, and global pair
injectivity in the all-monomial branch.  Do not register it as an abstract
proper-law theorem, a uniform-in-`r` estimate, or the missing R-701/R-708
exposure theorem.
