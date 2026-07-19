# Hostile audit of R-810: current energy versus crossed variance

## 0. Verdict

**PASS / OPEN GATE.**  The frozen R-810 report, checker, and manifest have
their advertised hashes.  The common normalization, complete-polarization
order, conditional-covariance decomposition, and signed energy difference
are exact.  Both diagonal-transfer stresses and the parity fiber-covariance
stress are valid within their explicitly stated implication-firewall scope.

R-810 does not claim that either stress is a literal separated graph row.
It also does not claim that R-799 or a future proof of the R-803 centered
interchange controls the already selected current packet.  No primary
repair is required.

---

## 1. Identical normalization and complete polarization

For one elementary payload and `N=|X|`, R-799's two orientations are

```text
(A_x,B_x), (B_x,A_x),
```

so after the separate source reader `J` its tensor is

```text
S_X=1/(2N) sum_x(a_x tensor b_x+b_x tensor a_x).   (1.1)
```

Literal source-diagonal evaluation is therefore

```text
Diag S_X
 =1/(2N) sum_x(a_xb_x+b_xa_x)
 =1/N sum_x a_xb_x.                               (1.2)
```

This is exactly the normalization of the physical barycenter.  There is no
lost factor two.

For a finite-projective payload `sum_alpha gamma_alpha F_alpha tensor
G_alpha`, equations (1.1)--(1.2) are summed linearly in `alpha` first.
The norms are taken only afterward.  Thus their expansions contain every
`(alpha,beta)` cross term.  Absorbing `gamma_alpha` into the `K` factor in
both swapped orientations produces the same complex coefficient on their
common physical product.  R-810 never substitutes an estimate for an
individual signed polarization term into the final energy.

---

## 2. Exact current/crossed decomposition

For every leaf,

```text
r_x=J(A_xB_x),
c_x=r_x-a_xb_x.
```

Averaging gives, without a limit or mixing step,

```text
r_X=Diag S_X+c_X.                                  (2.1)
```

Let `S_X^0=S_X-E_(mu tensor mu)S_X`.  The subtracted expectation is a
scalar, so diagonal evaluation keeps it scalar and the source-centering
projection kills it:

```text
P_0 Diag S_X=P_0 Diag S_X^0.                      (2.2)
```

Since the current barycenter is `B_X=P_0r_X`, (2.1)--(2.2) give exactly

```text
B_X=P_0[Diag S_X^0+c_X].                           (2.3)
```

Put

```text
u=P_0 Diag S_X^0,       v=P_0c_X,
R_X^fac=||S_X^0||_2^2.
```

Then the complex Hilbert identity

```text
||u+v||^2=||u||^2+2 Re<u,v>+||v||^2
```

gives

```text
||B_X||_2^2-R_X^fac
 =[||u||_2^2-||S_X^0||_2^2]
  +2 Re<u,v>+||v||_2^2.                           (2.4)
```

This verifies every sign and centering placement in (0.6) of R-810.  The
last term is nonnegative, but the diagonal defect and mixed term are
signed; the complete difference has no fixed sign.

---

## 3. Both signs of the diagonal-transfer defect

On the uniform `n`-point source, with centered `|h|=1`, set

```text
S_n(z,w)=1_(z=w)h(z).
```

It is symmetric and centered in `L2(mu tensor mu)`, while

```text
||S_n||_2^2=1/n,
P_0 Diag S_n=h,
||P_0 Diag S_n||_2^2=1.                            (3.1)
```

Hence the defect is `1-1/n>0`, with squared amplification ratio `n`.
Every finite symmetric matrix is a finite sum of symmetrized elementary
tensors, so this is compatible with complete finite polarization.

For the symmetric mean-zero matrix

```text
[[ 0, 1,-1],
 [ 1, 0, 0],
 [-1, 0, 0]],
```

the diagonal vanishes and its tensor norm squared is `4/9`; the defect is
therefore `-4/9`.  These two exact examples disprove any sign argument and
any universal `L2(mu tensor mu)->L2(mu)` diagonal bound.

They do not disprove a new graph-specific trace estimate on the reached
frozen catalogue.  R-810 labels that implication open and does not promote
the finite matrices to literal graph rows.

---

## 4. Fiber-covariance parity stress

Let `Z,A` be independent fair signs and set `B=ZA`.  Each of the pairs
`(Z,A)`, `(Z,B)`, and `(A,B)` is uniform product.  Conditional on `Z`,

```text
E(A|Z)=E(B|Z)=0,
E(AB|Z)=Z.                                         (4.1)
```

For the one-leaf catalogue this gives

```text
a=b=0,
S_X^0=0,
c_X=Z,
B_X=Z.                                             (4.2)
```

Thus `R_X^fac=0` while `||B_X||_2^2=1`.  The example proves that pairwise
proper-face productness and positivity cannot algebraically delete the
same-fiber covariance.  Its timewise Bernoulli extension has mixing
marginals, but R-810 correctly does not identify it with a separated
same-sequence off-diagonal graph cluster.

---

## 5. Scope relative to R-799 and R-803

R-799 controls the source tensor before both operations

```text
endpoint multiplication before J,
source-replica diagonal evaluation after J tensor J.           (5.1)
```

Therefore it controls `||S_X^0||_2`, not either `P_0c_X` or
`P_0 Diag S_X^0`.

R-803's open centered cofinal gate concerns interchange with a newly
appended future-spacer Cesaro window.  If supplied, it licenses the
post-interchange crossed residual to which R-799 applies.  It does not
retroactively supply a bounded diagonal reader, recover the covariance
discarded before forming `S_X`, or prove an energy estimate for the current
phase-persistent constituent selected upstream.  That last move would also
need the separate packet-continuation bridge.

Consequently the exact live direct gate remains

```text
G_current-diagonal-covariance-release:
||P_0[Diag S_X^0+c_X]||_2=o(1),                   OPEN.         (5.2)
```

Controlling the two summands separately is sufficient but stronger.  A
graph-specific cancellation in their sum is still logically possible.

---

## 6. Audit ledger

```text
primary hashes and checker;                         PASS
same X/C and 2N-to-N normalization;                 PASS
complete polarization before squared norms;         PASS
B_X=P_0[Diag S_X^0+c_X];                           PASS
exact signed energy difference;                     PASS
positive and negative diagonal firewalls;           PASS
pairwise-product parity covariance firewall;         PASS
scope versus R-799/R-803/current chronology;         PASS

G_current-diagonal-covariance-release;              OPEN
material flaw requiring primary repair;             NONE.
```

## Frozen primary bundle

```text
r810_current_energy_crossed_variance_comparison_attack.md
verify_r810_current_energy_crossed_variance_comparison_attack.py
current_energy_crossed_variance_comparison_r810.sha256
```
