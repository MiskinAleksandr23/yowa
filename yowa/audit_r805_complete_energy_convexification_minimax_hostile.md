# Hostile audit of R-805: complete-energy convexification and minimax

## 0. Verdict

**PASS.**  The complete-energy typing, tensor-square positive definiteness,
cofinal block threshold, Banach--Saks scaling and exact minimax order all
survive independent hostile checks.  The report also keeps the decisive
scope firewall: neither the interval-vector model nor the bounded-majority
model is called a literal same-sequence four-row graph row.

The main positive statement is exactly as strong as its proof.  If an
**affine average of whole nonnegative literal energies** is small, one
literal row and then one translation can be selected.  A small norm of a
convexified response is a different quantity and has the wrong inequality
direction.  R-805 supplies no small affine-energy premise and therefore
does not prove R-803.

No repair of the primary report or checker was required.  No primary file
was modified by this audit.

The audited bundle is frozen at

```text
57d41a0fc859474c33333d1c4859f856d43db88ba339d677ddcd0cff622bedeb
  r805_complete_energy_convexification_minimax_attack.md

81831e7919bfa5a93b30acfc7744dd8504778cba3dc2c34f0b261e8156ece3d4
  verify_r805_complete_energy_convexification_minimax_attack.py

fe82d8c5ac9a3d3cfe716996ca4f6e4665e0eaec42b61adff4cbab9808eab18b
  complete_energy_convexification_minimax_attack_r805.sha256
```

---

## 1. Whole-energy typing and the only licensed selection

For one literal compound tuple `s`, R-805 defines

```text
F_M(s)=M^(-1)sum_(a=1)^M ||B_(s,a)||_mathcal K^2.  (1.1)
```

Here `B_(s,a)` is the whole finite physical response before expanding the
square.  Thus every cross-polarization already occurs inside one norm and
`F_M(s)>=0`.  This is not selection from one favorable signed summand.

For a probability vector `lambda`,

```text
sum_s lambda_s F_M(s)<=epsilon                     (1.2)
```

implies `F_M(s_*)<=epsilon` for one supported literal tuple.  Nonnegativity
of the translation summands then gives one `a_*` with
`||B_(s_*,a_*)||^2<=epsilon`.  Both selections preserve the same constituent
row; no convexified function is renamed as a graph row.

The Hilbert variance identity independently confirms the stop:

```text
sum_s lambda_s||Y_s||^2
 =||sum_s lambda_sY_s||^2
  +sum_s lambda_s||Y_s-sum_t lambda_tY_t||^2.       (1.3)
```

Mazur or Banach--Saks may shrink the first term.  They do not shrink the
nonnegative dispersion.  Therefore

```text
small convexified response
 -> small affine average of literal whole energies                FALSE.
```

This is the exact distinction required by the nonlinear same-row ledger.

---

## 2. Positive definiteness is the tensor-square coefficient

For the interval vector

```text
u_n=n^(-1/2)sum_(t=1)^n X_t,
r_n(a)=<U^a u_n,u_n>=(1-|a|/n)_+,                  (2.1)
```

the rank-one response `K_nh=<h,u_n>` gives the whole scalar energy

```text
e_n(a)=||K_nU^au_n||^2=|r_n(a)|^2.                 (2.2)
```

It is positive definite for a structural reason, not merely because its
values are nonnegative:

```text
e_n(a)=<(U tensor conjugate(U))^a
             (u_n tensor conjugate(u_n)),
             u_n tensor conjugate(u_n)>.           (2.3)
```

Hence every Toeplitz matrix `(e_n(a_p-a_q))_(p,q)` is a Gram matrix.  The
audit checker reconstructs this tensor Gram matrix exactly over rational
coefficients and tests nontrivial quadratic forms.

The word "complete" in this firewall has the correct limited meaning: (2.2)
is the entire squared norm of its rank-one response, not a chosen signed
polarization.  It is not claimed to reproduce the literal eight-group
R-794 response.  That graph-origin limitation is stated repeatedly in the
primary.

---

## 3. Cofinal block threshold has the correct direction

For `0<eta<1`, R-805 chooses

```text
N_eta(M)=ceil(2M/eta).                              (3.1)
```

If `n>=N_eta(M)` and `1<=a<=M`, then

```text
1-e_n(a)=2a/n-a^2/n^2<=2M/n<=eta.                  (3.2)
```

Thus every row in the graph-accurate late tail is close to the pointwise
limit `e_infinity(a)=1` on the whole block and satisfies

```text
M^(-1)sum_(a=1)^M e_n(a)>=1-eta.                   (3.3)
```

The quantifier direction is hostile to fusion: the translation block is
fixed first, and the accuracy requirement then forces the row into the
large-energy tail.  Adding an arbitrary row cutoff only makes the row later
and does not weaken (3.3).  Any probability mixture supported on that tail
also has affine average at least `1-eta`.

For every one fixed `n`, by contrast, `e_n(a)=0` for `a>=n`, so its Cesaro
average tends to zero.  The firewall therefore realizes the two opposing
limits without a signed cancellation or a fixed-row crossed residual.

---

## 4. Banach--Saks scaling is `1/q` versus `1/q^2`

Choose interval vectors on distinct Bernoulli color lanes.  They are
orthonormal, and

```text
z_q=q^(-1)sum_(s=1)^q u_s,
||z_q||_2^2=1/q.                                   (4.1)
```

Cross-lane correlations vanish after every common translation.  Therefore

```text
<U^az_q,z_q>=q^(-2)sum_(s=1)^q r_(n_s)(a),
|<U^az_q,z_q>|^2<=1/q^2.                           (4.2)
```

If all `n_s` lie beyond `N_eta(M)`, the affine constituent energy is instead

```text
q^(-1)sum_(s=1)^q e_(n_s)(a)>=1-eta                (4.3)
```

for every `a<=M`.  The two powers are correct.  The convexified correlation
retains diagonal coefficient mass `q*(1/q)^2=1/q`, whose square is
`O(q^(-2))`; the affine literal mixture retains mass `q*(1/q)=1`.

Every `r_(n_s)(a)` used on the block is nonnegative.  Hence (4.2)--(4.3)
are diagonal dilution, not phase or sign cancellation.  This directly
audits the proposed Banach--Saks/Mazur shortcut.

---

## 5. The infinite minimax values are exactly `0` and `1`

Let

```text
P(lambda,nu)=sum_(n,a)lambda_n nu_a e_n(a)          (5.1)
```

for countably additive probabilities on the positive integers.

Fix `lambda` first.  For every fixed row `n`, `e_n(a)->0` as
`a->infinity`.  Since `0<=e_n(a)<=1`, dominated convergence gives

```text
sum_n lambda_ne_n(a)->0.
```

The translation player may use a pure sufficiently late `a`, so

```text
sup_lambda inf_nu P(lambda,nu)=0.                   (5.2)
```

Fix `nu` first.  For every fixed `a`, `e_n(a)->1` as `n->infinity`.
Dominated convergence now gives

```text
sum_a nu_ae_n(a)->1.
```

The row player may use a pure sufficiently long `n`, and all payoffs are at
most one, so

```text
inf_nu sup_lambda P(lambda,nu)=1.                   (5.3)
```

The order in R-805 is therefore exact: max--min is zero and min--max is one.
The noncompact countable row simplex permits mass to escape to infinity;
no Sion interchange is licensed.  The audit checker verifies finite-support
shadows of both dominated-convergence arguments and the report pins the
full quantifiers.

---

## 6. Boundedness and literal graph scope

The normalized interval vectors have growing `L_infinity` norm.  R-805 does
not hide this: Section 6 gives bounded odd-majority functions and proves the
same block firewall by an explicit overlap estimate.  Each fixed window has
finite correlation support, whereas a window chosen after `M` has energy
near one on `1<=a<=M`.

The bounded model has growing window complexity.  The interval model has
moving length and color.  Neither is asserted to be a literal fixed-color,
same-sequence four-row graph compiler.  They establish only

```text
positivity + positive definiteness + mixing + convexity + boundedness
 -> literal graph cofinal fusion;                              FALSE AS A
                                                    GENERIC IMPLICATION.
```

They do not disprove a new graph-specific theorem using fixed colors and
off-diagonal provenance together.  The primary correctly leaves
`G_complete-energy-affine-cofinal-smallness`, the weaker R-803 centered
gate, and the marked-packet continuation open.

---

## 7. Final hostile ledger

```text
whole physical response before polarization
 -> nonnegative complete energy F_M(s);                         PASS

small affine average of whole literal energies
 -> one literal row and one translation;                       PASS

small norm of convexified responses
 -> small affine constituent energy;                           FALSE
                                      exact variance direction

e_n(a)=|<U^au_n,u_n>|^2
 -> positive-definite tensor-square coefficient;               PASS

n>=ceil(2M/eta)
 -> whole block eta-accurate and average >=1-eta;               PASS

orthogonal Banach--Saks block
 -> ||z_q||^2=1/q and convexified energy <=1/q^2;               PASS

same block
 -> affine literal energy >=1-eta;                             PASS

row distribution chosen first
 -> translation player drives payoff to zero;                  PASS

translation distribution chosen first
 -> row player drives payoff to one;                           PASS

interval/majority firewall
 -> literal four-row graph-origin counterexample;              NOT CLAIMED

G_complete-energy-affine-cofinal-smallness;                    OPEN

G_centered-four-row-cofinal-Fejer-fusion;                       OPEN

R-805
 -> multiple mixing or graph-origin counterexample;             NOT PROVED.
```

## Pinned inputs

```text
r805_complete_energy_convexification_minimax_attack.md
verify_r805_complete_energy_convexification_minimax_attack.py
complete_energy_convexification_minimax_attack_r805.sha256
r794_direct_adaptive_physical_diagonal_attack.md
r797_metastable_double_cesaro_fusion_attack.md
r799_crossed_partition_gram_variance_attack.md
r803_centered_four_row_cesaro_interchange_attack.md
```
