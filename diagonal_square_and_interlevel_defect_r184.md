# R-184: full diagonalization of the orthogonal soft square and its first interlevel defect

## 0. Outcome

R-181 modifies the R-180 square so that its complete outer faces are
pairwise independent, and then constructs a positive next-level law
satisfying every cochannel and adjoint face identity.  This note supplies
two exact audits.

First, the entire seven-dimensional cochannel of the modified square is
diagonal in an explicit orthonormal basis.  Second, the simple R-181
next-level density does not yet satisfy the stronger interlevel
cross-face identity from R-179.  On one nested parity vector its defect is
exactly `-rho^2`.  That scalar defect can itself be repaired by an allowed
pure-top correction without altering any single-face channel identity.

Thus the calculation distinguishes three successively stronger packages:

1. first-level face reduction;
2. two consecutive face reductions;
3. the same-source interlevel cross-face identity.

The first two admit the R-181 soft model.  Its simplest extension misses
the third, but the missed scalar is not a positivity contradiction.

---

## 1. The modified square

Use the R-180 row and column parities `R_a,C_j`, and let

```text
Dtilde_rho
 =Q(C)[1+rho(R_0+R_1+R_2)]
  +rho^2(R_0R_1+R_0R_2+R_1R_2)+rho^3R_0R_1R_2.       (1.1)
```

For all sufficiently small nonzero `rho`, this is the positive R-181
density.  Write `eta_1=P_rho`, let `eta_2` be (1.1), and set

```text
s=sqrt(1-rho^2).                                      (1.2)
```

On one column `x=(x_0,x_1,x_2)` define, with
`{a,b,c}={0,1,2}`,

```text
e_c=x_c,
u_c=(x_ax_b-rho x_c)/s,
h=(x_0x_1x_2-rho)/s.                                  (1.3)
```

### Lemma 1.1 (explicit orthonormal basis)

```text
{e_0,e_1,e_2,u_0,u_1,u_2,h}                          (1.4)
```

is an orthonormal basis of `H_1=L^2_0(P_rho)`.

#### Proof

Under `P_rho`, every nonempty proper sign character has mean zero and the
full character has mean `rho`.  The only nonzero inner products between
distinct raw proper characters occur for complementary characters, and
equal `rho`.  Subtracting `rho x_c` in (1.3) is exactly the Gram--Schmidt
step for the complementary pair `x_ax_b,x_c`.  The centered full
character is orthogonal to every proper character.  Direct substitution
gives norm one for all seven functions.  Since `dim H_1=7`, they form a
basis.  QED.

---

## 2. Complete cochannel diagonalization

Distinguish column zero of `eta_2`, and let

```text
C_1:H_1->H_1 tensor H_1                              (2.1)
```

be its cochannel.  R-181 already gives

```text
C_1e_c=rho e_c tensor e_c.                            (2.2)
```

### Theorem 2.1

For every `c`,

```text
C_1u_c={rho^2 over s} u_c tensor u_c,
C_1h=0.                                               (2.3)
```

Consequently the complete top kernel of `eta_2` relative to
`eta_1^3` is

```text
k=rho sum_c e_c^(tensor3)
   +{rho^2 over s}sum_c u_c^(tensor3).                (2.4)
```

#### Proof

Let columns one and two be the remote columns, put their parities equal to
`C_1,C_2`, and abbreviate

```text
M=(1+rho C_1)(1+rho C_2).                             (2.5)
```

The target-pair numerator for `x_ax_b`, obtained by retaining exactly the
Walsh terms with target-column support `{a,b}`, is

```text
rho^2 x_(c,1)x_(c,2)[1+rho(C_1+C_2)+C_1C_2].         (2.6)
```

The first three summands come from the R-180 part of (1.1); the last comes
from the added character `rho^2R_aR_b`.  Subtract `rho` times the cell
conditional expectation (2.2).  The numerator left for `u_c` is

```text
rho^2 s x_(c,1)x_(c,2)C_1C_2.                        (2.7)
```

If `p=x_ax_b`, then `C=px_c` and

```text
{p over 1+rho C}={p-rho x_c over 1-rho^2}={u_c over s}.  (2.8)
```

Dividing (2.7) by (2.5) and using (2.8) in each remote
column proves the first formula in (2.3).

For the full target parity, the additional term
`rho^3R_0R_1R_2=rho^3C_0C_1C_2` changes the R-180 numerator into

```text
rho+rho^2(C_1+C_2)+rho^3C_1C_2=rho M.                (2.9)
```

Hence its conditional mean is the constant `rho`, which proves `C_1h=0`.
Equations (2.2)--(2.3), applied to the orthonormal basis (1.4), give the
kernel expansion (2.4).  QED.

---

## 3. The simple positive next level

Let `z_0,z_1,z_2` be three innermost slabs, each with law `eta_2`, under
the reference product `eta_2^3`.  If `J_a:H_1->L^2_0(eta_2)` is the
complete outer-face embedding, R-181 defines

```text
k_a(z_0,z_1,z_2)=k(J_a z_0,J_a z_1,J_a z_2),
{d zeta_3 over d eta_2^3}=1+k_0+k_1+k_2.              (3.1)
```

For small `rho`, this density is positive and satisfies, on all of `H_1`,

```text
C_2J_a=J_a^(tensor2)C_1,
C_2^*J_a^(tensor2)=J_aC_1^*.                         (3.2)
```

We now test the additional R-179 interlevel equation.

---

## 4. Exact nested-parity defect

Fix distinct newest outer faces `A,B`, let `D` be the third face, and fix
one lower outer label `c`.  Write the cell at address `(A,c,t)` as
`X_(A,c,t)`, where `t` is the innermost-slab role.  Put

```text
P_A=product_(t=0)^2 X_(A,c,t),
P_B=product_(t=0)^2 X_(B,c,t).                        (4.1)
```

Each complete outer face has law `eta_2`, so

```text
E_zeta P_A=E_zeta P_B=rho.                            (4.2)
```

### Proposition 4.1

Under the simple density (3.1),

```text
E_zeta(P_AP_B)=rho^4,
E_zeta[{P_A-rho over s}{P_B-rho over s}]=-rho^2.      (4.3)
```

#### Proof

Under the reference product, complete rows `A` and `B` inside every slab
are independent by R-181.  Hence the reference term and the terms `k_A`
and `k_B` give zero after multiplication by `P_AP_B`.

Expand `k_D` by (2.4).  For its `e_l^(tensor3)` term the integral factors
over the three slabs as

```text
product_t E_eta2[X_(A,c)X_(B,c)e_l(row D)].           (4.4)
```

The factor equals `rho` when `l=c`, since the three cells form one column
line, and equals zero when `l!=c`, by the axis-only cell tensor.  Thus the
unique surviving `e` term contributes `rho*rho^3=rho^4`.

Every `u_l` term vanishes.  This can be checked directly from (1.1):
for `l=c`, the two raw moments in
`u_c=(x_ax_b-rho x_c)/s` are both `rho^2` after the factor
`X_(A,c)X_(B,c)` is inserted, and cancel; for `l!=c`, both Walsh supports
have zero coefficient.  This proves the first formula in (4.3).  The
second follows from (4.2):

```text
{rho^4-rho^2 over 1-rho^2}=-rho^2.                   (4.5)
```

QED.

At level one, the modified square has independent complete faces, so its
cross operator satisfies

```text
R_(AB)^[1]=J_A^*J_B=0.                                (4.6)
```

The actual same-source tree identity of R-179 would require at the next
level

```text
R_(AB)^[2]J_c=J_cR_(AB)^[1]=0.                        (4.7)
```

Testing (4.7) on the centered parity `h` from (1.3) gives zero, whereas
(4.3) gives `-rho^2`.  Therefore the simple positive extension (3.1),
although it satisfies both complete face-channel identities (3.2), is not
yet an interlevel same-source model.

---

## 5. Why this scalar defect is repairable

A raw `P_AP_B` correction would be insufficient: although rows `A,B` are
independent, their product may be visible from the third row `D`.  The
correct invisible direction is obtained by removing precisely that
projection.

Inside one `eta_2` slab put

```text
v=X_(A,c)X_(B,c),
g=v-E_eta2[v | complete row D].                       (5.1)
```

Then `g` is centered and orthogonal to the complete `D`-face by
definition.  It is also orthogonal to the complete `A`- and `B`-faces.
Indeed `v` has zero conditional expectation to either of those faces
because the complete rows `A,B` are independent, while the subtracted
term is a centered function of row `D`, which is pairwise independent of
each of rows `A,B`.  Thus

```text
J_E^*g=0                 for E=A,B,D.                 (5.2)
```

At `rho=0`, `g=v` and `||g||_2=1`; hence `||g||_2>0` for all sufficiently
small `rho` by finite-dimensional continuity.  On the three reference
slabs define

```text
G(z_0,z_1,z_2)=product_(t=0)^2 g(z_t).                (5.3)
```

Equation (5.2) proves simultaneously that `G` has zero every proper
innermost-slab marginal, disappears from every individual outer-face law,
and contributes zero to every target or remote contraction in (3.2).
On the other hand,

```text
<P_AP_B,G>_(eta_2^3)
 =<v,g>_(eta_2)^3=||g||_2^6,                          (5.4)
```

because `g` is the orthogonal residual of `v`.

Consequently adding

```text
gamma G,
gamma={rho^2-rho^4 over ||g||_2^6}                   (5.5)
```

to the density (3.1) preserves normalization, all proper innermost-slab
marginals, every individual outer-face law, and both channel identities
(3.2), while changing the first moment in (4.3) from `rho^4` to `rho^2`.
Since `gamma=O(rho^2)` and `G` stays bounded on the fixed finite space,
positivity is preserved for sufficiently small `rho`.

This repairs one certified nested-parity matrix coefficient.  Simultaneous
repair of the entire interlevel cross operator, and consistency at
unbounded depth for one fixed nonzero `rho`, are not claimed.  The exact
frontier is therefore:

* the R-179 tree identity is genuinely stronger than two consecutive
  R-151 face reductions;
* its first scalar failure in the R-181 extension is explicit;
* that scalar alone supplies no positivity contradiction, because it lies
  in an available pure-top correction direction.
