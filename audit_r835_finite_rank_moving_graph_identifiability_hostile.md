# R-837 hostile audit: finite-rank moving-graph identifiability

## 0. Verdict

**PASS / PRIMARY ACCEPTED WITHOUT REPAIR.**  The frozen R-835 bundle is
correctly typed and correctly scoped.  The complex feature is

```text
P=conjugate(G) tensor H,             c=vec(I_R),
v=G^*H=c^*P,                                             (0.1)
```

so its product covariance is `C_G^T tensor C_H`, not `C_G tensor C_H` in
general.  Conditional covariance gives a positive defect
`N=Sigma-Gamma`; the attained decoder makes `c^*(P-m)=0` fiberwise and
hence gives the full vector identity `Nc=0`.  The whitened relative
contraction therefore fixes `Sigma^(1/2)c` exactly.

The literal graph limits are legal only in the nested same-sequence order
already declared in R-835.  At fixed feature dimension, every tested entry
is one fixed bounded tensor.  The one-row Gram tends to `Sigma`; the nested
two-row Gram tends to the conditional replica covariance `Gamma`.  No
moving graph test is smuggled into weak convergence.  On the product
carrier, the two coefficient correlations factor and vanish when both row
increments escape, giving the exact scalar product gap
`2 c^*Sigma c=2||f||_2^2`.

The finite-window statement remains valid when `Sigma_I` is singular.
With Moore--Penrose whitening on its support, the relative contraction is
the identity on `range(Sigma_I^(1/2)J_I)`.  The audit checker includes a
duplicated-time singular block stress, which is not covered merely by the
invertible one-time calculation.

The balanced rank-two firewall also checks exactly:

```text
Sigma=(1/2)I_4,
Gamma=(1/4)(1,0,0,1)^T(1,0,0,1),
A=2Gamma=P_span{(1,0,0,1)},                            (0.2)
```

the conditional-replica scalar gap is zero, the whitened vector-feature
gap is `6`, and the independent scalar gap is `2`.  Its iid lift has full
process privacy and all decoder time moments, but it is Bernoulli,
positive-entropy, and is not the separated scalar-power graph cluster of
one transformation.  It is a channel/process firewall, not a theorem
counterexample.

Thus R-835 rigorously rules out a proof using finite-dimensional Gram
positivity, time polarization, or process moments alone.  It does not
eliminate the protected direction using literal one-`T` graph origin.  The
fully lacunary attained rank-at-least-two branch, multiple mixing, and the
existence of a graph-origin counterexample all remain open.

---

## 1. Complex feature and covariance typing

Use the minimal bounded centered decomposition

```text
v(y,z)=sum_r conjugate(g_r(y))h_r(z)=G(y)^*H(z).       (1.1)
```

Index `P` by `(r,s)` and set

```text
P_(r,s)(y,z)=conjugate(g_r(y))h_s(z).                  (1.2)
```

Then `c_(r,s)=1_(r=s)` gives (0.1).  With the convention
`C_G=E[GG^*]`, `C_H=E[HH^*]`, direct entrywise calculation gives

```text
Sigma_((r,s),(u,w))
 =E[conjugate(g_r)g_u] E[h_s conjugate(h_w)]
 =(C_G^T)_((r,u))(C_H)_((s,w)).                        (1.3)
```

The transpose is essential for complex coefficients.  Both coefficient
families are linearly independent by minimality, hence their Gram matrices
and `Sigma=C_G^T tensor C_H` are positive definite.  Centering of each
coefficient also gives `E[P]=0`.

The audit checker uses non-real, nondiagonal coefficient Grams and verifies
(1.3) directly; replacing `C_G^T` by `C_G` fails in that test.

---

## 2. Conditional covariance and the protected vector

Disintegrate the joining over the root and write

```text
m(x)=E[P|x],
Gamma=E[m m^*],
N=Sigma-Gamma=E[Cov(P|x)]>=0.                          (2.1)
```

The attained equality `c^*P=f(x)` is constant on each conditional fiber,
so

```text
c^*(P-m)=0,
c^*Nc=E|c^*(P-m)|^2=0.                                (2.2)
```

For a positive semidefinite matrix, a zero quadratic form implies the
vector is in its kernel.  Therefore

```text
Nc=0,                 Gamma c=Sigma c.                 (2.3)
```

With `A=Sigma^(-1/2)Gamma Sigma^(-1/2)` and
`z=Sigma^(1/2)c`, (2.3) gives `Az=z`.  This is a genuine eigenvector
identity, not merely equality of two scalar quadratic forms.  Also
`0<=A<=I`, and two conditionally independent whitened replicas satisfy

```text
E||Z_1-Z_2||^2=2 Tr(I-A).                              (2.4)
```

The decoder sees none of this complement because
`z^*(Z_1-Z_2)=0` identically.

---

## 3. Same-sequence graph limit order

For one literal graph row,

```text
P_j(x)=P(T^(a_j)x,T^(b_j)x).                           (3.1)
```

Every entry of `E[P_jP_j^*]` is a product of the two fixed bounded
functions

```text
conjugate(g_r)g_u,              h_s conjugate(h_w).    (3.2)
```

The within-row gap escapes, so ordinary twofold mixing gives `Sigma`.

For two rows, every cross entry is one fixed bounded four-remote-coordinate
tensor `P_(r,s)(y_1,z_1) conjugate(P_(u,w)(y_2,z_2))`.  R-789's licensed
relative-power selection takes the row indices in nested order and yields
two conditionally independent remote replicas over the same root.  The
limit of the cross entry is therefore

```text
E[m_(r,s)(x) conjugate(m_(u,w)(x))]=Gamma_((r,s),(u,w)). (3.3)
```

This proves R-835's `Gamma_(j,k)->Gamma` in that declared nested/diagonal
order.  It does not assert a uniform limit over arbitrary late pairs.
Because the feature dimension is fixed before selection, finite entrywise
convergence is matrix-norm convergence.

Contracting the two-row Gram identity with the fixed `c` and using (2.3)
gives

```text
E|c^*P_j-c^*P_k|^2 ->2c^*(Sigma-Gamma)c=0.            (3.4)
```

No moving test has been passed through graph weak convergence.

---

## 4. Product packet gap

For row increments `p=a_j-a_k`, `q=b_j-b_k`, the product-carrier cross
matrix has entries

```text
<U^p g_r,g_u> conjugated as typed
 times <U^q h_s,h_w>.                                  (4.1)
```

All coefficient functions are centered.  Along the fully lacunary
selection both `|p|` and `|q|` tend to infinity, so mixing makes both finite
packet cross Grams vanish.  Hence

```text
R_(p,q)->0,
||v o(T^p times T^q)-v||_2^2
 ->2c^*Sigma c=2||v||_2^2=2||f||_2^2.                 (4.2)
```

The last norm equality uses the attained joining and its product `(y,z)`
marginal.  Equations (3.4) and (4.2) concern the same moving algebraic
function on different carriers.  Passing from the singular moving carrier
to product measure is exactly the still-open origin gate; ordinary weak
graph convergence does not test that moving function.

---

## 5. Singular finite-window Moore--Penrose whitening

For a finite time window let

```text
N_I=Sigma_I-Gamma_I>=0,
(J_I alpha)_t=alpha_t c.                               (5.1)
```

Every time polarization of the same decoder is conditionally deterministic,
so `J_I^*N_IJ_I=0`.  Positivity gives the stronger operator identity

```text
N_IJ_I=0.                                              (5.2)
```

Let `S` be the support projection of `Sigma_I`.  Order gives
`ker Sigma_I subset ker Gamma_I`, hence both matrices act on `S`.  Define

```text
A_I=Sigma_I^(dagger/2) Gamma_I Sigma_I^(dagger/2)
       on S,
Z_I=range(Sigma_I^(1/2)J_I).                           (5.3)
```

For `u=J_I alpha`, decompose `u=Su+(I-S)u`.  Both `Sigma_I` and `Gamma_I`
kill the second term.  From (5.2), `Gamma_I Su=Sigma_I Su`; therefore

```text
A_I Sigma_I^(1/2)u
 =Sigma_I^(dagger/2)Gamma_I Su
 =Sigma_I^(dagger/2)Sigma_I Su
 =Sigma_I^(1/2)u.                                     (5.4)
```

Thus `A_I` is the identity on `Z_I` even when the block covariance is
singular.  The audit checker duplicates one time feature exactly, producing
a rank-deficient `Sigma_I`, and verifies (5.3)--(5.4) with the explicit
Moore--Penrose square root.  It also confirms that `dim Z_I` can drop below
`|I|`; R-835 only claims the correct upper bound.

---

## 6. Exact balanced rank-two firewall

The displayed factorization of the balanced `4 by 4` sign matrix has rank
two.  Every row and every column has two signs of each kind, so the joining
constructed in R-835 has all role pairs product.  Direct enumeration gives
(0.2), with `c=(1,0,0,1)` and

```text
c^*Sigma c=c^*Gamma c=1.                               (6.1)
```

For two conditional replicas, the decoder is the same root sign, so its
mean-square difference is zero.  Whitening multiplies the feature
covariance by two, and

```text
2Tr(I_4-A)=2(4-1)=6.                                   (6.2)
```

For independent replicas the centered decoder signs are independent, so
their mean-square difference is `2`.  These are the exact R-835 constants.

The iid time lift makes `Sigma_I` and `Gamma_I` block diagonal and yields
`A_I=I_I tensor A`.  Since every time coordinate is an independent copy of
the pairwise-product one-time law, the complete decoder process is
independent of either complete input process.  Thus all finite-window laws,
all time polarizations, and all decoder mixed moments coexist with the
three-dimensional feature-noise complement.

---

## 7. Scope firewall

The rank-two model is Bernoulli and has positive entropy.  Its separated
scalar-power graph rows converge to the product joining, not to the hard
secret joining used in the firewall.  Consequently it proves only

```text
pair-product process laws + finite rank + all decoder moments
 do not eliminate the protected feature abstractly.          (7.1)
```

It does not prove that the protected feature survives in a zero-entropy
mixing literal graph cluster.  Conversely, the positive vector gap in the
feature complement is not a licensed fixed scalar reader.  Selecting such
a direction would change the attained tensor.

The precise surviving gate is R-835's
`G_graph-origin-protected-feature-elimination`.  No coefficient-packet
recurrence, matrix autotopy, fully lacunary decoder exclusion,
multiple-mixing theorem, or graph-origin counterexample is proved.

---

## 8. Audit ledger

```text
complex feature conjugation and C_G^T tensor C_H;           VERIFIED

minimality -> Sigma positive definite;                       VERIFIED

conditional covariance order and full vector Nc=0;           VERIFIED

whitened protected decoder eigenvector;                       VERIFIED

fixed-dimension one-row graph Gram ->Sigma;                   VERIFIED

nested same-sequence two-row graph Gram ->Gamma;              VERIFIED

arbitrary simultaneous late-pair Gamma limit;                 NOT CLAIMED

fully escaping product packet cross Gram ->0;                 VERIFIED

singular-window Moore--Penrose protected subspace;             VERIFIED

rank-two Sigma, Gamma, A and gaps 0/6/2;                       VERIFIED

iid firewall has complete process privacy;                     VERIFIED

all process moments imply literal one-T graph origin;          FALSE

same-sequence graph origin eliminates protected feature;       OPEN

fully lacunary attained rank-at-least-two decoder;              OPEN

threefold/multiple mixing theorem;                              OPEN

graph-origin counterexample;                                    NONE.
```

The R-835 primary is accepted unchanged.

---

## 9. Frozen provenance

The primary bundle and the R-837 audit artifacts are pinned in
`audit_finite_rank_moving_graph_identifiability_r837.sha256`.
