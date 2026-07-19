# Hostile audit of R-782: common invariant reroot stress

## 0. Verdict

```text
R-782 finite probability model and conditional calculations: PASS
R-782 full-diagonal Bernoulli/mixing claim:                PASS
R-782 reader/nonorbit and residual calculations:           PASS
R-782 original minimal/exhaustive gate language:            FAIL
R-782 after explicit non-exhaustive scope correction:       PASS

FINAL AUDIT VERDICT: PASS AFTER MATERIAL SCOPE REPAIR
```

The construction is a valid stationary three-role proper-product joining
of one nine-lane Bernoulli system.  Its full diagonal action is Bernoulli
and mixing of every finite order.  The two conditional operators really
are disintegrations of that one joining, and the claimed responses hold
including the coincident case `s=0`.  Both reader packets and both output
packets are orthogonal, the R-780 one-orbit premise is false, and the
marked mirror residual is exactly `-6/25`.

The first audited draft called the proposed same-row transfer the
"minimal surviving gate" and the "remaining narrow target."  The model
does not prove either necessity or exhaustiveness: it only refutes a soft
deduction from abstract invariant reroot kernels.  During this audit those
phrases were replaced.  The corrected primary report now calls the
same-row statement one sharp sufficient target, not a necessary, minimal,
or exhaustive gate, and expressly leaves other graph-origin routes open.
That was a material logical-scope repair, not a change to the finite model.

The construction is still deliberately missing the decisive provenance
tag: it is not off-diagonal graph origin and does not instantiate the
literal R-767 compiler.  No theorem and no counterexample is certified by
this audit.

---

## 1. Identical role spaces and the dummy-lane reduction

The ambient one-coordinate Bernoulli alphabet has the same nine lanes at
each role:

```text
F, A, xi, m, B, G, C, eta, E.
```

Thus roles `0`, `1`, and `2` are three copies of exactly the same marginal
system.  The density uses only

```text
role 0: F, xi, m, C, E       (5 lanes),
role 1: A, B, G, eta         (4 lanes),
role 2: A, B, C, E           (4 lanes).
```

There are thirteen active bits and fourteen dummy lanes across the three
roles.  Every dummy is an independent fair sign absent from the density.
Consequently summing a dummy contributes one, while specifying it
contributes a factor `1/2`.  An active marginal of mass `2^(-a)` therefore
lifts to the full nine-lane marginal of mass

```text
2^(-a) 2^(-d) = 2^(-9|R|)
```

on every selected proper role set `R`.  The `2^13` enumeration is hence an
exact quotient of the common nine-lane model, not a construction with
different coordinate spaces.

---

## 2. Positivity and normalization

For

```text
alpha=4/5, beta=3/5, H=xi(alpha+beta m), c=24/25,
```

direct calculation gives

```text
E H=0,  E H^2=1,  H^2=1+cm,  |H|<=7/5.
```

The four channel characters use pairwise disjoint lanes.  Their density
factors have the bounds

```text
1+Phi_F       in {0,2},
1+(1/2)Phi_H >= 3/10,
1+Phi_G       in {0,2},
1+(1/2)Phi_E >= 1/2.
```

The density `W` is therefore nonnegative pointwise.  Each nonconstant
channel is centered under the reference product measure, and disjoint
lane support makes the expectations of the four factors multiply.  Hence
`E_product W=1`.  Independent rational enumeration confirms nonnegative
mass and total mass one on all `8192` active atoms.

---

## 3. Every proper role marginal

Expand `W` into the sixteen subsets of its four channel factors.  In any
nonconstant term, integrate out a role missing from the requested
marginal.  Every selected channel contributes one centered variable on
that missing role.  Variables from distinct channels occupy disjoint
lanes, so their product expectation factors and vanishes.  Only the
constant density survives.

This proves all seven proper role marginals (empty, the three singletons,
and the three pairs), not merely pairwise independence.  The audit checker
independently enumerates each active marginal and then verifies the exact
dummy-lane lift to the full common marginal.  Since the path law is the
time tensor product, the same result holds for the complete role
processes.

The full law is nonproduct: for example its `Phi_F` moment equals one,
whereas that moment is zero under the three-role product law.

---

## 4. Full diagonal mixing

The joining is defined as `Lambda=nu^(tensor Z)`, where `nu` is the
one-time triple-role law just checked.  Under the simultaneous shift of
all three roles, the entire triple at time `j` moves to time `j+1`.
Therefore the joining system itself is an iid Bernoulli shift with
alphabet law `nu`; possible zero-probability atoms do not alter that fact.

For finitely many cylinder functions, sufficiently separated diagonal
translates have disjoint time supports, so their joint expectation factors
exactly.  Approximation of bounded measurable functions by cylinders then
proves mixing of every finite order.  This is a claim about the full
joining, not merely about each coordinate marginal.

Stationarity also makes both role disintegrations fixed Markov operators
and gives their exact Koopman intertwinings.  No `s`-dependent kernel is
introduced.

---

## 5. Conditional responses, with the `s=0` collision checked

For root `0`, the moving and tail remote parities have conditional means

```text
E[A_1(s)A_2(s) | role 0] = F_0(s),
E[B_1(0)B_2(0) | role 0] = (1/2)H_0.
```

At `s != 0`, temporal independence of the conditional path kernel gives
their product.  At `s=0` that factorization cannot merely be inferred from
different time slices.  The same-time density must be integrated.  Since
the `F/A` and `H/B` channels use disjoint lanes, selecting both density
characters gives directly

```text
E[A_1A_2B_1B_2 | role 0] = (1/2)F_0H_0.
```

Thus for every `s`, including zero,

```text
Q_0 p_s = rho F_0(s)H_0,       rho=1/2.
```

The independent root-`1` computation gives

```text
E[C_0C_2E_0E_2 | role 1] = (1/2)G_1 eta_1,
Q_1 q_s = rho G_1(s)eta_1
```

also at `s=0`.  The audit checker constructs both conditional tables from
scratch and checks every root atom; it does not import the primary
checker.

---

## 6. Reader and output packets; why R-780 does not apply

Under each two-role remote marginal, the law is the ordinary Bernoulli
product.  For `s != t`, the product `p_s p_t` retains centered `A` signs at
two different times while its fixed `B` tail squares away.  Hence
`<p_s,p_t>=0`; each norm is one.  The identical argument applies to
`q_s` using `C` and `E`.

The outputs satisfy

```text
Q_0p_s=rho F(s)H(0),       E H^2=1,
Q_1q_s=rho G(s)eta(0),     E eta^2=1.
```

Their within-family Gram matrices are `rho^2 I`.  After identifying the
role copies with the common marginal model, the two output families are
also mutually orthogonal because their centered moving lanes and tail
lanes are disjoint.

For a nonzero shift `h`, however,

```text
U^h p_s = A_1(s+h)A_2(s+h)B_1(h)B_2(h),
p_(s+h) = A_1(s+h)A_2(s+h)B_1(0)B_2(0).
```

The two functions differ because the full shift moves the tail.  The same
is true for `q`.  Hence these orthogonal packets are not one Koopman orbit,
which is precisely the hypothesis used in the R-780 no-go.  Covariance of
the fixed operator remains valid: shifting a reader also shifts both
factors of its response.

---

## 7. Mirror residual

With `D=m`,

```text
n_0=H_Q,      t_0=H_Q+D,
t_1=H_P,      n_1=H_P+D,
H_P=rho^2(1+cm),   H_Q=rho^2,
```

the two signed differences are `-D` and `+D`, and exact multiplication
gives

```text
n_0n_1-t_0t_1 = D(H_Q-H_P).
```

Therefore

```text
E[D(H_Q-H_P)] = -rho^2 c = -(1/4)(24/25) = -6/25.
```

The matching normalization is also correct:

```text
(N/2)/sqrt(binomial(N,2)) -> 1/sqrt(2).
```

This remains only a post-Hoeffding scalar stress.  It does not manufacture
the colors, divided difference, readers, offsets, or weights of a literal
R-767 row.

---

## 8. Provenance and repaired gate scope

For the Bernoulli coordinate system used here, every pairwise-separated
off-diagonal graph row tends to the product joining: fixed cylinder
windows eventually become disjoint, and approximation completes the
argument.  `Lambda` cannot be such a graph limit because its full-role
`Phi_F` moment is one rather than zero.

Accordingly R-782 proves only this negative statement:

```text
proper marginals + diagonal invariance/mixing + two genuine fixed reroots
do not force equality of the two mirror response squares.
```

It is legitimate to pursue a common finite-row retelescope that retains
all mirror-loop vertices and routes the remainder to licensed sectors.
R-782 shows this is a sufficient graph-origin-sensitive route untouched
by its stress model.  It does not prove that route is unique or that the
displayed `G_same-row-midpoint-mirror-transfer` is logically necessary.
The corrected report states this limitation explicitly.

The binding ledger is therefore:

```text
identical nine-lane role systems:                         VERIFIED
positivity and normalization:                            VERIFIED
all proper role marginals product:                       VERIFIED
full diagonal Bernoulli mixing of all finite orders:     VERIFIED
two fixed genuine conditional reroots:                   VERIFIED
conditional formulas, including s=0:                    VERIFIED
reader and output orthogonality:                         VERIFIED
R-780 one-orbit premise:                                 FALSE HERE
mirror residual -6/25:                                  VERIFIED
pairwise-separated off-diagonal graph provenance:        ABSENT
literal R-767 compiler provenance:                       ABSENT
same-row gate necessity/minimality/exhaustiveness:        NOT CLAIMED
universal multiple mixing or counterexample:             NOT CLAIMED
```

---

## 9. Reproducibility

`verify_audit_r782_invariant_reroot_hostile.py` independently checks the
finite model with exact rational arithmetic, pins the corrected primary
bundle, checks all requested scope firewalls, and verifies the role-copy,
conditional, packet, nonorbit, residual, and normalization calculations.
The universal cylinder-approximation steps for Bernoulli mixing and graph
limits are audited in Sections 4 and 8; finite examples alone are not used
as proof of those universal statements.

The report and checker hashes are frozen in
`audit_invariant_reroot_hostile_r782.sha256`.
