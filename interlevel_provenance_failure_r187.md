# R-184A (superseded diagnostic): the R-181 extension violates the first interlevel graph identity

This independent calculation duplicates the obstruction recorded in
R-184.  R-186 subsequently repairs it, so this file is retained only as an
audit and does not use the R-187 registry identifier.

## 0. Outcome

The positive `3 by 3 by 3` law of R-181 satisfies every second-level
R-151 forward and reverse face-channel identity.  It nevertheless cannot
be the next off-diagonal graph cluster of its `3 by 3` marginal along the
same marked row.

The obstruction is the exact R-179 interlevel restriction.  In the
modified `3 by 3` law `eta_2`, distinct complete outer rows are
independent, so the level-one cross-face operator is zero.  R-179 would
then force every old-face pullback to remain in the kernel of the
level-two cross operator.  In the explicit R-181 law `eta_3`, two such
old-face parity functions instead have correlation

```text
-rho^2.                                               (0.1)
```

This is nonzero for every nonzero `rho` in the positive range.  Thus the
first genuinely unmodeled clause after R-181 is not another R-151
conditional channel: it is reduction of the new cross-face WOT limits on
all older faces,

```text
R_(ab)^[2] J_c=J_c R_(ab)^[1].                        (0.2)
```

The calculation below is finite, exact, and audits all three coordinate
directions.

---

## 1. Three-level orientation

Let `eta_1=P_rho` on `Omega_1={-1,1}^3`.  Let `eta_2` be the modified
R-181 square, written as a law of a matrix

```text
W=(W_(a,c))_(a,c in [3]).                             (1.1)
```

Here `a` is the newest outer label and `c` is the old/innermost label.
Every row

```text
Y_a(W)=(W_(a,0),W_(a,1),W_(a,2))                     (1.2)
```

has law `eta_1`, and every pair `Y_a,Y_b`, `a!=b`, is independent.
Let

```text
J_c:H_1=L^2_0(eta_1)->H_2=L^2_0(eta_2)               (1.3)
```

denote pullback from an old outer face.  (The labels all range over the
same three roles; `c` emphasizes that this face becomes an older
coordinate after the next outer level is adjoined.)

R-181 forms `eta_3` from three independent innermost slabs

```text
W_0,W_1,W_2 with law eta_2                             (1.4)
```

by the density

```text
d eta_3/d eta_2^3=1+k_0+k_1+k_2,
k_a=k(Y_a(W_0),Y_a(W_1),Y_a(W_2)),                    (1.5)
```

where

```text
d eta_2/d eta_1^3=1+k                                (1.6)
```

when `eta_2` is viewed as a joining of its three columns.  The new
outer face `a` is the `3 by 3` array

```text
F_a=(Y_a(W_0),Y_a(W_1),Y_a(W_2))                     (1.7)
```

and has law `eta_2`.

Let

```text
K_a:H_2->H_3=L^2_0(eta_3)                            (1.8)
```

be pullback from new outer face `F_a`.  The two cross levels are

```text
R_(ab)^[1]=J_a^*J_b:H_1->H_1,
R_(ab)^[2]=K_a^*K_b:H_2->H_2.                        (1.9)
```

Pair independence in R-181 gives

```text
R_(ab)^[1]=0                         (a!=b).           (1.10)
```

For a genuine common-row graph hierarchy, R-179 Proposition 2.1 gives,
for every older face label `c`,

```text
R_(ab)^[2]J_c=J_cR_(ab)^[1].                         (1.11)
```

Therefore (1.10) would imply

```text
R_(ab)^[2]J_c=0                   (a!=b).             (1.12)
```

We now calculate a nonzero matrix coefficient of the left side for the
law (1.5).

---

## 2. One-slab conditional identity

For one `eta_2` slab, name its three outer rows `A,B,D`, and fix an old
coordinate `c`.  Write the selected cells as `A_c,B_c,D_c`, and write

```text
R_D=D_0D_1D_2.                                        (2.1)
```

### Lemma 2.1

Under the modified R-181 square,

```text
E[A_cB_c|D]=rho D_c.                                  (2.2)
```

Moreover, `A` and `D`, and also `B` and `D`, are independent complete
rows, so

```text
E[A_c|D]=E[B_c|D]=0.                                  (2.3)
```

#### Proof

Use the Walsh density

```text
Dtilde=Q(C)[1+rho(R_A+R_B+R_D)]
       +rho^2(R_AR_B+R_AR_D+R_BR_D)+rho^3R_AR_BR_D.   (2.4)
```

Integrate rows `A,B` after multiplying by `A_cB_c`.  In the first term,
only the column character `rho C_c=rho A_cB_cD_c`
survives; multiplying it by `rho R_D` also survives.  Their total is

```text
rho D_c(1+rho R_D).                                   (2.5)
```

Every degree-two column character leaves uncancelled cells in both
integrated rows.  Every added pair-row or all-row character also leaves
an uncancelled cell.  The marginal density of row `D` is
`1+rho R_D`.  Dividing (2.5) by that strictly positive density proves
(2.2).  Equation (2.3) follows from the complete-row pair independence
already proved in R-181.  QED.

---

## 3. Exact cross correlation in `eta_3`

In the three independent slabs `W_j`, `j=0,1,2`, fix two distinct new
outer faces `a,b` and call the third face `d`.  At the fixed old coordinate
`c`, put

```text
P_a=product_(j=0)^2 (W_j)_(a,c),
P_b=product_(j=0)^2 (W_j)_(b,c),
r_c=product_(j=0)^2 (W_j)_(d,c).                      (3.1)
```

The normalized top-parity function on `eta_1` is

```text
h(y)={y_0y_1y_2-rho}/sqrt(1-rho^2).                  (3.2)
```

Inside new face `a`, the old face `c` has parity `P_a`; hence the
corresponding pullback is `K_aJ_ch=h(P_a)`, and similarly for face `b`.

We first compute the raw moment.  Under the reference law `eta_2^3`, the
complete row vectors forming faces `a` and `b` are independent, so

```text
E_0[P_aP_b]=0.                                        (3.3)
```

The `k_a` term in (1.5) contributes zero because `P_b` has reference mean
zero and is independent of the complete face `a`; the `k_b` term vanishes
symmetrically.  For the remaining `k_d` term, Lemma 2.1 and independence
of the three slabs give

```text
E_0[P_aP_b|Y_d(W_0),Y_d(W_1),Y_d(W_2)]
 =product_(j=0)^2 rho(W_j)_(d,c)
 =rho^3 r_c.                                          (3.4)
```

By the definition of `k`,

```text
int r_c(1+k)d eta_1^3
   =int R_c d eta_2=rho.                              (3.5)
```

On the other hand `int r_c d eta_1^3=0`, because the three selected
one-cell variables lie in independent `eta_1` factors and each is fair.
Thus

```text
int r_c k d eta_1^3=rho.                              (3.6)
```

Combining (3.3)--(3.6) with (1.5) yields

```text
E_(eta_3)[P_aP_b]=rho^4.                              (3.7)
```

Each new outer face has law `eta_2`, so

```text
E_(eta_3)P_a=E_(eta_3)P_b=rho.                        (3.8)
```

Centering and normalizing (3.7) therefore gives

```text
E_(eta_3)[h(P_a)h(P_b)]
 ={rho^4-rho^2 over 1-rho^2}
 =-rho^2.                                             (3.9)
```

Equivalently, using the orientation (1.9),

```text
<J_ch,R_(ab)^[2]J_ch>_(H_2)=-rho^2.                  (3.10)
```

This contradicts (1.12) whenever `rho!=0`.

---

## 4. What has and has not been ruled out

1. The R-181 finite law is a valid positive proper-product extension and
   satisfies the full second-level identities

   ```text
   C_2J_a=J_a^(tensor 2)C_1,
   C_2^*J_a^(tensor 2)=J_aC_1^*.
   ```

   None of those equations is contradicted here.

2. It fails the additional same-row provenance equation (1.11).  That
   equation comes from using the same marked power sequence on the next
   source system and pushing its WOT limit through every older face.  It
   is stronger than static projectivity, positivity, proper products, and
   both R-151 channel orientations.

3. The failure is on a fixed normalized parity vector and has the exact
   size `|rho|^2`; no asymptotic or moving test is involved.

4. The result does not prove that every positive second-level face model
   must fail (1.11).  It proves that the particular explicit extension in
   R-181 is not graph-realizable.  A subsequent stress model must enforce
   simultaneously the R-151 channel identities and the R-179 interlevel
   reductions.  The next exact operator system to test is therefore

   ```text
   C_2J_a=J_a^2C_1,
   C_2^*J_a^2=J_aC_1^*,
   R_(ab)^[2]J_c=J_cR_(ab)^[1],
   C_2R_(ab)^[2]=(R_(ab)^[2])^2C_2,                  (4.1)
   ```

   for all face labels, together with the common positive Gram block of
   the `R_(ab)^[2]`.  In the R-181 square the right side of the third
   equation is zero, while (3.10) certifies its failure.

## 5. Registry verdict

The R-180 soft square itself fails the second-level transport equation on
its parity synergy.  R-181 repairs that defect by making its complete face
spaces orthogonal and then builds a positive second-level channel
extension.  R-182 shows exactly where that repair stops: the new extension
recreates a nonzero cross-face parity correlation one level later, whereas
one fixed graph source would preserve zero on every older face.

Thus the frontier has moved from “non-cell R-151 channels” to the joint
R-151/R-179 compatibility system.  Any future positive stress must solve
that combined system; any contradiction route must show that a persistent
soft defect cannot solve it through arbitrarily many ordered levels.
