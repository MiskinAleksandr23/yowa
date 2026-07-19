# R-842 hostile audit of R-838: the Schmidt cycle and trace-release boundary

## 0. Audit verdict

**PASS.  NO PRIMARY REPAIR REQUIRED.**

The frozen R-838 bundle survives the requested independent hostile audit.

1. A minimal bounded finite tensor admits the stated orthonormal Schmidt
   presentation with bounded centered coefficient functions.  The equality
   on the pairwise-product cluster gives
   `||f||_2^2=sum sigma_r^2`; no normalization is imported from a singular
   graph carrier.
2. With the primary convention `v=G^*H`, both conditional reverse-reader
   formulas have the correct conjugations.  The literal packet identity is

   ```text
   Y_j=Z_j^*,
   Y_jZ_j=M_(U^(-a_j)|f|^2),
   Z_jY_j=M_(U^(-b_j)|f|^2).                              (0.1)
   ```

   A separate complex finite-cycle calculation below checks the adjoint,
   not only the real shadow in the primary checker.
3. Graph convergence is used only on fixed bounded tests.  It gives
   `Z_jphi_r weakly ->sigma_rpsi_r` and the adjoint old-`y` limit.  Uniform
   `L2` bounds then extend from bounded tests to all `L2` tests.  No graph
   pullback of an arbitrary `L2(mu^2)` class occurs.
4. Same-row compression uses only ordinary twofold mixing of the fixed
   bounded matrix entries and yields `C_(j,j)->I_R`.  The crossed conclusion
   is an **iterated** weak-limit statement: first `k->infinity` with `j`
   fixed, then `j->infinity`.  A legal diagonal `k(j)` can simultaneously
   approximate the finitely many entries and make all six pairwise
   differences of the four packet times escape.
5. The crossed core is exactly

   ```text
   Theta=diag(sigma_r^2/s),      Tr Theta=1,              (0.2)
   ```

   while the same-row core is `I_R`.  All exterior constants are correct:
   `Tr(wedge^qTheta)=e_q(theta)`, Maclaurin gives
   `e_q<=binom(R,q)R^(-q)`, and `det Theta<=R^(-R)`.  The
   full exterior half-gain squared is `det Theta`, so its gain is strictly
   below one for `R>=2`; it is not an attained rank-one phase reader.
6. The many-row dilation is an exact positive Gram realization.  Its
   process tensoring preserves every time-window Gram/polarization identity
   but is correctly not advertised as a realization of higher process
   laws.  The balanced rank-two law separately realizes complete process
   privacy and `Theta=(1/2)I_2`, but has positive entropy and no scalar-power
   graph origin.
7. Most importantly, R-838 does **not** call the desired trace release an
   application of ordinary mixing.  Each crossed trace entry is a fixed
   four-function correlation at four pairwise-separated times.  Sending it
   to the product value would be a fourfold/same-sequence release.  That is
   exactly Lemma 5.1's open hypothesis, not a proved consequence.

R-838 therefore proves no multiple-mixing theorem and constructs no
graph-origin counterexample.  Its residual
`G_graph-origin-Schmidt-cycle-release` is stated at the correct strength.

---

## 1. Frozen primary bundle

The audited files are frozen at

```text
r838_graph_origin_protected_feature_elimination_attack.md
  56187bcf6bff32f18916664d4580ba0530ac97af78cf4afec79007d47999fb59

verify_r838_graph_origin_protected_feature_elimination_attack.py
  a93af4ae1bf3247de2aeccc62fbb29f4dfd1a78b6969db84cfd2e1b4da4a24dd

graph_origin_protected_feature_elimination_r838.sha256
  57610d4404319623e36e85ee0aa641144da95dca3f58ab7fd1b0edad49f1515f
```

The primary checker and manifest pass unchanged.  The hostile checker adds
complex adjoint tests, a nested-limit/all-six-differences ledger, a wider
exact exterior enumeration, and a two-time complete-process check of the
balanced rank-two firewall.

---

## 2. Schmidt normalization and bounded graph domains

Start from a minimal algebraic presentation

```text
v=sum_(l=1)^m conjugate(g_l) h_l,
g_l,h_l in L-infinity intersect L2_0.                    (2.1)
```

The two finite slice spaces are contained in finite-dimensional spans of
the original bounded functions.  Singular-value decomposition changes
bases only inside those spaces.  Thus every orthonormal Schmidt function
`phi_r,psi_r` remains a finite linear combination of bounded centered
functions and is itself bounded and centered.  Minimality makes every
`sigma_r>0`.

The cluster equality and its `(y,z)` product marginal give

```text
||f||_2^2
 =integral |v(y,z)|^2 dmu(y)dmu(z)
 =sum_r sigma_r^2=:s.                                    (2.2)
```

Consequently `theta_r=sigma_r^2/s` is a full-support probability vector.
For `R>=2`, each `theta_r<1`; no uniform bound on `max theta_r` away from one
is claimed.

Every graph use in the packet proof is literal for bounded functions.  In
particular `f` is bounded because it is the conditional expectation of the
bounded tensor `v` in the cluster.  The products used to test graph
convergence are therefore fixed bounded finite products.  This validates
the domain ledger independently of any abstract `L2` restriction map.

---

## 3. Conditional readers and the complex adjoint ledger

The attained identity is

```text
f(x)=sum_t sigma_t conjugate(phi_t(y))psi_t(z).          (3.1)
```

Using the product `(y,z)` marginal after substituting (3.1),

```text
E(f(x)phi_r(y)|z)
 =sum_t sigma_t psi_t(z)
       integral conjugate(phi_t)phi_r dmu
 =sigma_rpsi_r(z).                                       (3.2)
```

Conjugating (3.1) before conditioning gives

```text
E(conjugate(f(x))psi_r(z)|y)
 =sum_t sigma_t phi_t(y)
       integral conjugate(psi_t)psi_r dmu
 =sigma_rphi_r(y).                                       (3.3)
```

Thus neither reader is missing a bar.

Put `d_j=b_j-a_j`.  The unitary multiplication rule

```text
U^d M_g=M_(U^d g)U^d                                    (3.4)
```

gives

```text
Z_j^*
 =U^(d_j)M_(U^(-b_j)conjugate(f))
 =M_(U^(-a_j)conjugate(f))U^(d_j)=Y_j.                  (3.5)
```

Multiplying (3.5) in both orders yields exactly (0.1).  The equality
`d_j-b_j=-a_j` controls the first product; the second uses
`-d_j-a_j=-b_j`.  The hostile checker verifies these identities with a
genuinely complex `f` on a finite cyclic unitary model.

The normalized conditional half-maps are diagonal in the Schmidt bases:

```text
T_z phi_r=(sigma_r/sqrt(s))psi_r,
T_y=T_z^*.                                               (3.6)
```

Their full cycles have eigenvalues `theta_r`.  At rank at least two every
half singular value is strictly below one, although their squared sum is
one.

---

## 4. Weak reverse limits use only fixed bounded tests

For bounded `w`, the literal change of variables in the first packet gives

```text
<w,Z_jphi_r>
 =integral conjugate(w(T^(b_j)x))f(x)phi_r(T^(a_j)x)dmu. (4.1)
```

This is one fixed bounded test against the original graph measure
`(Id,T^(a_j),T^(b_j))_*mu`.  Passing to the cluster and applying (3.2)
gives

```text
<w,Z_jphi_r> ->sigma_r<w,psi_r>.                         (4.2)
```

The vectors `Z_jphi_r` have the uniform bound
`||f||_infinity||phi_r||_2`; density of bounded functions proves weak
convergence against all `w in L2`.  The old-`y` formula is identical after
using (3.3).  This argument neither varies `w` with `j` nor appeals to graph
convergence for an unbounded test.

For the same row,

```text
<u,Z_j^*Z_jv>
 =integral conjugate(u)v U^(-a_j)|f|^2 dmu.              (4.3)
```

There are only `R^2` fixed bounded entries.  Ordinary twofold mixing and
`|a_j|->infinity` send (4.3) to `s<u,v>`, hence finite-dimensional operator
norm convergence.  The `Y` Gram uses `|b_j|->infinity`.  No global strong
operator convergence of the multiplication operators is inferred.

---

## 5. Iterated crossed limit and the six-difference diagonal

For fixed `j`, weak convergence of the `k` packet gives

```text
lim_k C_(j,k)(r,t)
 =s^(-1)sigma_t <Z_jphi_r,psi_t>.                        (5.1)
```

Sending `j` late and using (4.2) gives

```text
lim_j lim_k C_(j,k)(r,t)
 =theta_r delta_(r,t).                                   (5.2)
```

The order in (5.2) is essential: weak convergence does not permit setting
`k=j`, and multiplication of two weakly convergent packet families is not
jointly continuous.

For one entry, the four physical times are

```text
-b_j,  a_j-b_j,  -b_k,  a_k-b_k.                        (5.3)
```

Their two within-row differences are `|a_j|,|a_k|`.  With `j` fixed, both
times in the `k` row escape every fixed integer; hence all four cross-row
differences can be made arbitrarily large.  At each outer `j`, choose `k(j)`
late enough to satisfy simultaneously:

1. the finitely many `R^2` approximation requests in (5.1);
2. all four cross-row separation requests;
3. `|a_(k(j))|` large for the second within-row request.

Then let `j->infinity`, which supplies the first within-row separation and
the outer weak limit.  This is the legal triangular quantifier order behind

```text
C_(j,k(j))->Theta                                      (5.4)
```

with all six pairwise differences escaping.

Expanding one crossed entry displays four fixed coefficient functions at
the four times (5.3).  If a fourfold product-limit theorem were available,
their centered product value would be zero.  Assumed twofold mixing does
not provide that theorem.  Thus (5.4) is not contradicted by ordinary
mixing.

---

## 6. Exterior powers and constants

Set `A_j=s^(-1/2)Z_j|E_phi`.  On `wedge^qE_phi`,

```text
(wedge^q A_j)^*(wedge^q A_k)
 =wedge^q(A_j^*A_k).                                    (6.1)
```

Finite-dimensional continuity sends the same-row limit to
`wedge^qI_R` and the crossed limit to `wedge^qTheta`.  If
`theta_1+...+theta_R=1`, then

```text
Tr(wedge^qTheta)=e_q(theta),
e_q(theta)<=binom(R,q)R^(-q),                            (6.2)
det Theta<=R^(-R).                                       (6.3)
```

The hostile checker verifies (6.2)--(6.3) over a wider exact rational
catalogue than the primary checker.

For the full exterior half-reader,

```text
||wedge^R T_z||^2=product_r theta_r=det Theta<=R^(-R),  (6.4)
```

so its gain is at most `R^(-R/2)<1`.  The fact that its exterior space is
one-dimensional does not remove this strict loss.  Renormalization would
insert the inverse gain and leave the Markov/graph class.

The determinant in (6.1) is a Hilbert Gram determinant of `R` vectors.  It
is not the pointwise wedge of one scalar-valued vector field.  R-838 keeps
these notions separate.

---

## 7. Firewall and release scope

For arbitrary `0<Theta<I`, the primary dilation

```text
J_ju=Theta^(1/2)u direct-sum
       [copy j of (I-Theta)^(1/2)u]                      (7.1)
```

has `J_j^*J_j=I` and `J_j^*J_k=Theta` for every `j!=k`.  Hence Gram
positivity, every principal minor and all exterior identities permit the
diagonal/crossed table.  Tensoring with one weakly mixing unitary preserves
the complete **second-order** time-window ledger.  The independent row-copy
label is not a scalar power of that unitary, so this is not a graph-origin
model.

The balanced rank-two law has normalized Schmidt data

```text
sigma_1=sigma_2=1/sqrt(2),
s=1,               Theta=(1/2)I_2.                       (7.2)
```

Its two reverse half-maps have singular values `1/sqrt(2)` and the full
exterior half-gain is `1/2`.  An iid time lift makes the decoder process
independent of either complete input process.  The hostile checker verifies
this on a two-time window; iid tensorization gives every finite window.
This model has positive entropy and is not a separated scalar-power graph
cluster of its Bernoulli marginal.

The release requested by R-838 is only

```text
sum_r <Z_jphi_r,Z_(k(j))phi_r> ->0.                      (7.3)
```

After expansion, (7.3) is a finite sum of four-time correlations at the
all-separated times (5.3).  Proving it from the standing graph hypotheses
would close the attained branch because R-838 independently proves that its
normalized limit is `Tr Theta=1`.  It is not a consequence of pairwise
mixing, Gram positivity, exterior functoriality, or complete process
privacy alone.

---

## 8. Final audit ledger

```text
bounded centered Schmidt bases;                              PASS
normalization s=sum sigma_r^2;                               PASS
both conditional-reader conjugations;                        PASS
complex Y_j=Z_j^* ledger;                                    PASS
both same-index multiplication products;                     PASS
weak packet limits from fixed bounded graph tests;            PASS
same-row finite compression from twofold mixing;               PASS
nested crossed limit and all-six-separated diagonal;           PASS
Theta trace/norm and exterior constants;                       PASS
strict full-exterior half-gain;                                PASS
many-row Gram firewall typing;                                 PASS
balanced complete-process firewall typing;                     PASS
trace release follows from ordinary mixing;                    FALSE
trace release is silently assumed fourfold mixing;             FALSE
fully lacunary finite-rank decoder excluded;                    NO
multiple mixing proved;                                        NO
graph-origin counterexample constructed;                       NO.
```

The primary is accepted unchanged.  The exact open statement remains
`G_graph-origin-Schmidt-cycle-release`.
