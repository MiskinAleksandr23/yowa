# Independent hostile audit of corrected R-824

## 0. Verdict

**PASS; PRIMARY UNCHANGED.**  The corrected R-824 bundle is rigorous within
its declared scope.  In particular, it no longer treats literal graph
substitution as a bounded isometry from the fixed product Hilbert space.
The exact finite test catalogue is

```text
W_d=span{1,h_x,conjugate(h_x),h_x conjugate(h_y):x,y in X_d}, (0.1)
```

and `J_j` is used only as literal substitution on this bounded admissible
catalogue, or column by column on the finitely many `h_x`.  For fixed `d`,

```text
lim_j G_(j,j;d)=Tr K_d,                                    (0.2)
lim_j lim_k G_(j,k;d)=Tr(QK_dQ^*),                         (0.3)
```

not `G_(j,j;d)=Tr K_d` at every finite row.  The exact same-row statement
is only multiplicativity on the graph carrier,

```text
J_j(|h|^2)=|J_jh|^2,
C_d(Gamma_jz,Gamma_jz)=0.                                  (0.4)
```

This domain and quantifier repair is mandatory and is present in the
frozen primary.

The central trace and conditional-replica identities are exact:

```text
bar d_d
 =Tr[(I-Q^*Q)K_d]
 =sum_x w_x(||h_x||_2^2-||Qh_x||_2^2)
 =int C_d d kappa^[2].                                     (0.5)
```

The diagonal/offdiagonal discontinuity is also typed correctly.  The
finite diagonal in (0.4) is a singular repeated graph sample; the nested
distinct-row limit is the conditional relative square.  Weak convergence
of graph joinings does not exchange them, and growing `d` adds a separate
uniformity demand.

All six proposed soft routes stop for the reasons stated in R-824:
positive marked response controls some output energy but not the input
defect; the R-799 `N_d^2` square can wash out an `N_d` leaf diagonal; R-810
identifies unbounded diagonal/same-fiber operations but supplies no bound;
R-812 preserves the common-root relative-square witness; Fejer/random-row
averages favor the offdiagonal limit; and R-804 random subcubes preserve
expected nonnegative defect.

The Bernoulli endpoint family is a valid literal scalar-power stress for
the unmarked diagonal inference.  Its top channel is zero, its average
Gamma tends to `1/2`, and the same-row kernel is exactly zero.  It has no
persistent R-791 marked response and is not a bad joining.

The product augmentation in Section 6.1 is also scoped honestly.  It
preserves the scalars, outputs, and marked phase only at the **limiting
R-791 response** level.  It changes raw finite-row squares and does not
show that the canonical unaugmented compiler family is nonsaturated.  It
is conditional on the prior existence of the very phase-persistent family
under study.  Moreover, because the chosen auxiliary factor is Bernoulli,
the construction is not an entropy-preserving firewall; it does not refute
an implication which uses a zero-entropy tag in addition to the limiting
data explicitly listed in R-824.  The primary claims only the narrower
mark/graph soft inference, so this is a scope boundary rather than a defect.

Finally, the abstract least-norm representative

```text
h_min=P_((ker Q)^perp)h                                    (0.6)
```

is not counted as a legal payload.  It need not be bounded, finite
projective, positive, multiplicative, or obtainable simultaneously from
one fixed symmetric two-endpoint payload through the full growing Cantor
catalogue.  R-824 explicitly leaves both physical response-minimal
replacement and saturation after replacement open.

No average-Gamma saturation theorem, attained decoder contradiction,
universal multiple-mixing theorem, or graph-origin counterexample follows.

---

## 1. Frozen bundle and audit target

The audited primary bundle is

```text
4ede947307a1ec5073ae8861740c0748c813bd28f6922bcd9f93e3310c4c870e  r824_marked_average_gamma_saturation_attack.md
a6480628ea6fd1fe6d94cddc3a1a349491ae4a67e789abd113f5470e7b6eeb0f  verify_r824_marked_average_gamma_saturation_attack.py
d9350291db317e4e274cf0d0aa31a82f620d5b6c2a42702462c929dc34de9045  marked_average_gamma_saturation_r824.sha256
```

The audit tests four high-risk interfaces:

1. graph substitution versus the fixed product `L2` domain;
2. the trace/relative-square normalization and order of limits;
3. what the mark-invisible augmentation actually preserves;
4. whether Hilbert response compression has been silently spatialized.

The primary passes all four after its recorded correction.

---

## 2. The finite catalogue is sufficient and no larger `J_j` exists

At fixed depth the leaf set `X_d` is finite.  Every `h_x` comes from one
fixed bounded finite-projective payload by finitely many Koopman shifts,
diagonal multiplication, and the finite Hoeffding projection.  Hence
`h_x`, its conjugate, and every `h_x conjugate(h_y)` are bounded admissible
finite tensors.  The space `W_d` in (0.1) is finite dimensional.

This catalogue contains every one-row test required by R-824:

```text
|h_x|^2=h_x conjugate(h_x) in W_d.                         (2.1)
```

The two-replica kernel expands as

```text
2C_d(a,a')
 =sum_x w_x[
   |h_x(a)|^2+|h_x(a')|^2
   -h_x(a)conjugate(h_x(a'))
   -conjugate(h_x(a))h_x(a')].                             (2.2)
```

Thus it belongs to the finite span of `u tensor v` with `u,v in W_d`.
Freezing `W_d` before choosing graph rows licenses both the one-row and
nested two-row passages.  Nothing requires evaluating an arbitrary
`L2(mu^(r-1))` class on a singular graph.

### Exact non-isometry stress

The correction is substantive, not cosmetic.  In a Bernoulli sign shift,
let the two remote times be `(j,2j)` and write `r_n` for the time-`n`
Rademacher coordinate.  On the product remote space take the fixed pure-top
finite tensor

```text
h(y,z)=r_0(y)r_0(z)-r_1(y)r_(-1)(z).                       (2.3)
```

The two product Walsh tensors in (2.3) are orthogonal, so
`||h||_(L2(mu^2))^2=2`.  At the first graph row,

```text
J_1h=r_1r_2-r_2r_1=0.                                     (2.4)
```

Hence `J_1` is not an isometry from the product Hilbert space.  For every
large `j`, the two pulled-back Walsh characters are distinct and
orthogonal, so `||J_jh||_2^2=2`.  This realizes exactly the safe statement

```text
||J_jh||_2^2 ->||h||_2^2                                  (2.5)
```

for a fixed admissible test and disproves any finite-row equality.  The
frozen primary states (2.5), not the false stronger claim.

For a finite family, summing (2.5) with `w_x` gives (0.2).  For fixed `j`,
weak graph convergence in the later index gives

```text
lim_k <J_jh_x,J_kh_x>=<J_jh_x,Qh_x>.                       (2.6)
```

Sending `j` late and using boundedness gives `||Qh_x||²`; summing proves
(0.3).  The Hilbert--Schmidt notation in the primary is only this finite
column sum.

---

## 3. Trace and conditional relative square

Let

```text
V_de_x=sqrt(w_x)h_x,
K_d=V_dV_d^*=sum_xw_x|h_x><h_x|.                           (3.1)
```

Because the leaf family is finite, `K_d` is positive trace class and

```text
Tr K_d=sum_xw_x||h_x||^2,
Tr(QK_dQ^*)=sum_xw_x||Qh_x||^2.                            (3.2)
```

For the contraction `Q` on the top sector,

```text
Tr[(I-Q^*Q)K_d]
 =||(I-Q^*Q)^(1/2)V_d||_(HS)^2>=0.                         (3.3)
```

Disintegrate the joining over the anchor and sample `a,a'` conditionally
independently.  For one leaf,

```text
1/2 E|h(a)-h(a')|^2
 =E|h(a)|^2-E|E(h(a)|anchor)|^2
 =||h||^2-||Qh||^2.                                       (3.4)
```

Weighted summation proves (0.5), including the factor `1/2`.

At one finite row the two arguments in (3.4) are the same Dirac graph
sample, so the difference is zero.  In the nested distinct-row limit they
are conditionally iid and (3.4) is generally positive.  This is precisely
the same-index versus relative-square discontinuity, not a missing algebraic
sign.

---

## 4. Hostile check of the proposed soft routes

### 4.1 Marked output energy

The quadratic marked response is

```text
Tr[M_mQK_dQ^*],                                            (4.1)
```

and the linear response is one coefficient of `Qv_d`.  The safe estimate

```text
|Tr[M_mQK_dQ^*]|<=||m||_infinity Tr(QK_dQ^*)               (4.2)
```

can force a positive output trace.  It has no access to the missing input
trace `Tr K_d-Tr(QK_dQ*)`.  A diagonal strict contraction gives an exact
finite-dimensional stress.

### 4.2 Gram, Fejer, and random selectors

For an orthonormal sequence, the positive-definite Gram kernel is
`G_(j,k)=1_(j=k)`.  Every diagonal equals one while separated entries and
their Fejer average tend to zero.  Randomly identifying the two indices
with probability `theta` only returns the convex interpolation

```text
theta Tr K_d+(1-theta)Tr(QK_dQ^*).                         (4.3)
```

It creates no equality between the endpoints.

### 4.3 Crossed `N^2`, diagonal return, and paired roots

For `N` orthonormal leaves, the average individual norm is one while the
norm square of their `1/N` barycenter is `1/N`.  This is the exact
normalization wall between average Gamma and the R-799 crossed square.
R-810's return uses source-diagonal evaluation and same-fiber covariance;
neither is bounded by product `L2` data.  R-812 keeps the common root and
therefore spatializes the positive relative-square value rather than
annihilating it.

### 4.4 Positive random subcubes

Every sampled R-804 vertex is uniform in the inherited cube.  Therefore
the expected subcube average of any fixed nonnegative defect table equals
its full-cube average.  A phase-good event need not meet a low-defect event
until small mean defect has already been proved.

These stresses establish only failure of the listed soft arguments.  They
do not show that the actual compiler family is nonsaturated.

---

## 5. Endpoint and augmentation scope

For a product graph cluster the top channel is zero.  A symmetric
two-endpoint leaf

```text
e_(d,x)=1/2(U_R^xF+U_R^(C_d-x)F)                           (5.1)
```

has norm square `1/2` away from midpoint coincidences when the two
translates are orthogonal.  Thus its average Gamma tends to `1/2`, even
though graph substitution remains exactly multiplicative on every
same-index row.  Because `Qe_(d,x)=0`, its limiting R-791 response is zero.
It attacks only the unmarked diagonal inference.

For the conditional augmentation, take an assumed old persistent family,
form its product with the independent Bernoulli system, and replace the
fixed payload by

```text
xi_new=xi_old+epsilon xi_B.                                (5.2)
```

In the product cluster the Bernoulli top leaf is orthogonal to the old
factor and its conditional output is zero.  Consequently

```text
c_new=c_old,              Qh_new=Qh_old,                    (5.3)
bar d_new=bar d_old+epsilon^2(1/2+o(1)).                    (5.4)
```

Equation (5.3) preserves the limiting response formula built from `c,Qh`.
It does not preserve prelimit graph squares; cross and Bernoulli terms are
present there.  Nor does it prove that the old persistent family exists.

The Bernoulli factor also changes entropy.  Therefore (5.2) is not a
firewall against a future proof using zero entropy in an essential way.
It is a sharp firewall against the exact narrower claim audited by R-824:
that limiting phase persistence, limiting response, and scalar graph
provenance alone force saturation for every admissible payload
representative.

---

## 6. Response-minimal compression remains abstract

For a Hilbert contraction `Q`, the affine response class of `h` is

```text
h+ker Q.                                                    (6.1)
```

Its unique least-norm point is `P_((ker Q)^perp)h`, and it has the same
output.  This proves only an abstract Hilbert statement.  The projection
may fail every compiler requirement relevant here:

```text
boundedness;
finite-projective tensor form;
one common fixed payload for all d,x;
two-endpoint symmetry;
commutation with the leaf shift/multiply compiler;
previsible reader/tail chronology;
literal graph substitution on a frozen finite catalogue.                 (6.2)
```

Even on the Hilbert quotient, injectivity of `Q` on `(ker Q)^perp` does not
make it isometric.  Minimal representatives can retain a strict positive
defect.  Hence a legal compression theorem and the subsequent saturation
estimate are two distinct missing inputs.  The primary keeps both open.

---

## 7. Final hostile ledger

```text
explicit finite W_d before graph selection;                         PASS
J_j globally bounded/isometric on fixed H_top;                       NOT CLAIMED
finite-row G_(j,j)=Tr K_d;                                           NOT CLAIMED
fixed-d limit G_(j,j)->Tr K_d;                                       PASS
nested cross limit ->Tr(QK_dQ*);                                     PASS
trace defect = conditional two-replica difference;                   PASS
same-row difference kernel exactly zero;                             PASS
same-row zero -> relative-square zero;                               OPEN
marked response -> some positive output energy;                      PASS
marked response -> saturation;                                       NO ARROW
Bernoulli endpoint stress -> marked bad family;                       FALSE
conditional augmentation -> same limiting c,Qh,phase;                PASS
conditional augmentation -> same raw finite-row square;              FALSE
conditional augmentation -> zero-entropy-preserving stress;          FALSE
P_((ker Q)^perp) -> abstract least-norm representative;               PASS
P_((ker Q)^perp) -> legal fixed graph payload;                        OPEN
legal response-minimal saturation;                                   OPEN
attained decoder/PID contradiction;                                  OPEN
universal multiple-mixing theorem;                                   OPEN
graph-origin counterexample;                                         NONE CLAIMED
```

The corrected primary is accepted without repair.

