# Hostile self-audit of R-759 protected-flat uniform integrability

## 0. Verdict and audit scope

**SELF-AUDIT ACCEPT.**  The uniform `L4` theorem is correctly typed under
the R-733 finite-projective payload hypothesis and the canonical R-757
Markov source factor.  The truncation lemma is exact.  The normalized
majority collider correctly blocks every lower-frame inference from a
grouped marked scalar without source adaptation.

This is an author self-audit, not an independent agent audit.

Frozen inputs:

```text
df5709cc85dbfb581310f18c5b0ac35d6f7a16e1ce8e7fd8fb564ca28b62ab32  r759_uniform_integrability_lower_frame.md
814d369c14794983e11e2f368481c8b0b1a02a8d8a61c10a018157a35ee86b63  verify_r759_uniform_integrability_lower_frame.py
```

No direct protected lower frame, marked anchor transfer, diagonal spread,
or multiple-mixing theorem is claimed.

---

## 1. Pair-flat algebra and moment order

For one symmetrized elementary payload,

```text
sum_(u<v)[f_u g_v+g_u f_v]/2
 =[(sum_u f_u)(sum_v g_v)-sum_u f_ug_u]/2.
```

After writing `fg=m_fg+h_fg`, the coefficients in the primary formula are

```text
alpha_N=N/(2sqrt(M)),
beta_N=sqrt(N)/(2sqrt(M)),
M=N(N-1)/2.
```

Both are uniformly bounded.  The checker verifies the identity on exact
rational arrays before checking its normalized form numerically.

The `L4` norm of `A_df A_dg` uses precisely eight complete-grid factors:

```text
||A_df A_dg||_4
 <=||A_df||_8||A_dg||_8.
```

R-478 licenses moments through order `2R-1`; since the protected physical
arity is `R=2t>=6`, order eight is within range.  The centered diagonal
correction uses only order four.  Uniform `L-infinity` factor bounds and a
uniform coefficient `ell1` bound then give one constant for the whole
R-733 expansion, even when its factors move with completed depth.

The normalization `||xi_(i,d)||_2=1` is stated explicitly.  R-733 pair
synthesis makes its `M` edge copies orthonormal, hence the one-role flat has
unit `L2` norm.  A complete protected arm contains only `t` of the `2t`
physical roles, so its role marginal is product and

```text
u_d=tensor_i b_(i,d),
||u_d||_2=1,
||u_d||_4=product_i||b_(i,d)||_4.
```

No independence of the two complete arms is used.

---

## 2. Why the canonical source factor is essential

R-757 gives a de Finetti representation

```text
(Q_dF)(theta)=theta(F),
P_d^arm=Q_d^*Q_d.
```

For bounded `F`, Jensen gives `|Q_dF|^p<=Q_d|F|^p`; state preservation then
gives `L^p` contraction.  Density extends it to the relevant finite `p`.
Thus `||Q_du_d||_4<=||u_d||_4` without requiring the latent source to be a
visible graph coordinate.

The rare-spike square-root example has fixed
`K_n^*K_n=|u><u|`, unit `L2` output, and `L4` norm `n^(1/4)`.  It correctly
shows that PSD and Gram data do not control `L4` for an arbitrary Hilbert
factor.  The stress is excluded only because the canonical `Q_d` is Markov.
The primary explicitly does not attribute Markov properties to an arbitrary
square root.

---

## 3. Truncation constants

For `y_L=z1_(|z|<=L)`,

```text
<y_L,z>=E|z|^2-E[|z|^2 1_(|z|>L)].
```

On the tail,

```text
|z|^2<=L^(-epsilon)|z|^(2+epsilon).
```

Therefore a uniform `L^(2+epsilon)` bound and the separate lower bound
`||z||_2^2>=eta` give response at least `eta/2` at the stated fixed
threshold.  The reader budget is at most `||z||_2^2<=1` because both `u_d`
and the Markov factor are `L2` contractions.

The logical direction is explicit: truncation regularizes a reader after a
lower frame is known.  Paley--Zygmund or uniform integrability alone cannot
make `eta` positive.

---

## 4. Majority collider typing

For odd `M`, the products `F_e=A_eB_e` are iid fair signs and their sum is
never zero.  Hence

```text
m=sgn(sum_eF_e),
M^(-1/2)sum_eE[mA_eB_e]
 =E|M^(-1/2)sum_eF_e|>=1/sqrt(2).
```

Conditioning on the entire `A` arm, multiplication by the fixed `A_e`
leaves `(F_e)` iid fair; the mark remains fair and is independent of that
arm.  The same holds for `B`.  The checker exhaustively verifies these
conditional statements through a nontrivial range of odd `M`.

Two source fields must not be conflated:

1. The unmarked iid directing source is trivial.  It makes every centered
   arm conditional mean zero and hence the protected product Gram zero.
   It is also the unique iid directing source: equality of the two-sample
   iid law forces zero variance for every atom mass of the random directing
   measure.  The mark is not measurable on this source.
2. On `sigma(m)`, the mark is measurable and each arm mean is still zero,
   but the arms are no longer conditionally iid.  The positive scalar is
   exactly the conditional-covariance term over this marked field.

The corrected primary states these as separate alternatives.  It does not
write the false identity `E[mAB]=E[m Cov(A,B|C)]` for the trivial unmarked
source.

The collider has no R-519 pair-address graph tag and its mark is derived
from both arms.  It is therefore a sharp implication stress, not a completed
counterexample.

---

## 5. Final dependency audit

The note proves only

```text
R733 finite-projective pair payload
+ R478/R446 moments through order eight
+ canonical R757 source factor
 -> uniform protected-flat L4;                             PROVED

protected L2 lower frame
 -> bounded same-source truncation reader;                 PROVED

R749 grouped label response
 -> protected Cartesian L2 lower frame;                    OPEN
```

The last arrow requires both a marked same-source/PSD alignment and, when
starting at the all-common-edge node, the separate normalized diagonal
spread.  No moment estimate compares those sources or address supports.
