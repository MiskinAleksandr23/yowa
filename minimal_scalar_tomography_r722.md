# R-722: minimal real scalar tomography for the `D_8` matrix block

## 0. Verdict

Let `M,N` be `2 by 2` signed permutation matrices and let

```text
Q_11(M)=sqrt(2)M_11,
Q_12(M)=sqrt(2)M_12,
chi(M)=det M.                                        (0.1)
```

The first row together with the determinant quantitatively controls the
whole matrix:

```text
||M-N||_F^2
 <=2||row_1(M)-row_1(N)||_2^2
   +(det M-det N)^2.                                 (0.2)
```

Both coefficients in (0.2) are optimal among inequalities of this
separated form.

Suppose now that a coherent `D_8`-valued line has Haar target `M` and an
ordered Haar remote product `N`.  Define

```text
epsilon=1-(1/2)E Tr(M^T N),
d_11=1-E Q_11(M)Q_11(N),
d_12=1-E Q_12(M)Q_12(N),
d_det=1-E chi(M)chi(N).                              (0.3)
```

Then exactly

```text
epsilon <=(d_11+d_12+d_det)/2.                       (0.4)
```

Thus three real scalar correlations are enough to dominate the full-block
defect required by R-717.

For an exact iid-Haar `3 by 3` coherent `D_8` common square, the discrete
R-713 event obstruction is stronger than the generic R-717 telescoping
bound.  Across the six rows and columns,

```text
sum_(six lines)(d_11+d_12+d_det)>=3/4.               (0.5)
```

Consequently among the `18` scalar correlations in (0.5),

```text
some scalar deficit >=1/24,
some scalar correlation <=23/24.                    (0.6)
```

If one deliberately uses only the generic R-717 Frobenius terminal bound,
one still gets the valid softer ledger

```text
total 18-scalar deficit >=1/4,
some scalar deficit >=1/72,
some scalar correlation <=71/72.                    (0.7)
```

The dictionary in (0.1) is inclusion-minimal among these natural real
Peter--Weyl observables.  Removing the determinant leaves a reflection
which fixes the first row.  Removing either row coefficient leaves a
measure-preserving involution which fixes the other coefficient and the
determinant but changes the full block.  “Minimal” is meant in this typed
sense; an arbitrary injective real coding of eight symbols is not being
forbidden.

The physical firewall is substantial.  In the fair four-sign encoding,

```text
chi=det M=x_2x_4.                                    (0.8)
```

This character lies entirely in the `R=(x_2,x_4)` occurrence half, unlike
the bipartite quadratics `Q_11,Q_12`.  The raw all-odd R-701/R-708 response
does not automatically expose (0.8), nor does one moving scalar response
automatically expose both first-row coefficients on one synchronized
square.  R-722 is conditional on coherent hidden `D_8` variables and the
literal physical typing of all three observables.  It does not create that
lift or one-transformation off-diagonal provenance.

---

## 1. The exact two-dimensional identity

Let

```text
u=row_1(M),       v=row_1(N),
a=<u,v> in {-1,0,1},
d=(det M)(det N) in {-1,1}.                          (1.1)
```

For a `2 by 2` orthogonal matrix, its second row is determined by its first
row and determinant.  Therefore the scalar product of the second rows of
`M,N` is `da`, and

```text
(1/2)Tr(M^T N)=(1/2)(1+d)a.                         (1.2)
```

Put

```text
e_full(M,N)=1-(1/2)Tr(M^T N).                        (1.3)
```

The pointwise sum associated with the three normalized scalar deficits is

```text
S(M,N)
 =[1-Q_11(M)Q_11(N)]
  +[1-Q_12(M)Q_12(N)]
  +[1-chi(M)chi(N)]
 =3-2a-d.                                            (1.4)
```

Equations (1.2)--(1.4) give the sharper exact remainder identity

```text
S(M,N)-2e_full(M,N)=(1-d)(1-a)>=0.                  (1.5)
```

Equality holds exactly when `d=1` or `a=1`.  Averaging (1.5) proves (0.4)
whenever the quantities in (0.3) have their Haar unit normalization.

The Frobenius form follows from

```text
||M-N||_F^2=4e_full(M,N),
||u-v||_2^2=2-2a,
(det M-det N)^2=2-2d.                               (1.6)
```

Substitution of (1.5) into (1.6) gives (0.2), with exact slack

```text
2||u-v||^2+(det M-det N)^2-||M-N||_F^2
 =2(1-d)(1-a).                                       (1.7)
```

The coefficient `2` on the row error is necessary: take `M=I,N=-I`, so
the determinants agree and `||M-N||_F^2=2||u-v||^2=8`.  The coefficient
`1` on the determinant error is necessary: take

```text
M=I,       N=diag(1,-1),                             (1.8)
```

so the first rows agree and both sides of (0.2) equal `4`.

---

## 2. Haar normalization and line deficits

Under Haar measure on `D_8`, the four normalized matrix coefficients
`sqrt(2)M_pq` are centered orthonormal functions.  The determinant is a
centered unit one-dimensional character.  If the two remote variables on
a line are Haar product, their ordered product `N` is Haar; if the target
is Haar, every term in (0.3) is therefore a genuine correlation deficit.

Equivalently,

```text
d_11=E(M_11-N_11)^2,
d_12=E(M_12-N_12)^2,
d_det=(1/2)E(det M-det N)^2,
epsilon=(1/4)E||M-N||_F^2.                           (2.1)
```

Taking expectations in (0.2) gives (0.4) again.

Only a Haar target and a Haar ordered remote product are needed for this
normalization.  Pair-product line marginals are a sufficient physical
hypothesis.

---

## 3. The stronger exact `D_8` common-square bound

Consider one coherent `3 by 3` array of `D_8` matrices, with target index
zero and increasing remote order on every row and column.  Let the
`2 by 2` interior be iid Haar.  For each of the six lines let

```text
F_l={target matrix != ordered remote product}.       (3.1)
```

If no event `F_l` occurs, completing the common corner first through the
interior rows and then through the target column gives the row-major
interior product.  Completing first through the interior columns and then
through the target row gives the column-major product.  Hence

```text
{row-major != column-major} subset union_l F_l.      (3.2)
```

For an iid `D_8` four-cell interior, row-major and column-major products
differ with exact probability `3/8`: after cancelling the outside cells,
this is the probability that two independent uniform `D_8` elements do
not commute.  Therefore

```text
sum_l P(F_l)>=3/8.                                   (3.3)
```

For distinct signed permutation matrices `M!=N`, the normalized full score

```text
(1/2)Tr(M^T N)
```

is either `0` or `-1`.  Thus its pointwise defect is at least one and

```text
epsilon_l>=P(F_l).                                   (3.4)
```

Combining (0.4), (3.3), and (3.4),

```text
sum_l(d_11,l+d_12,l+d_det,l)
 >=2 sum_l epsilon_l
 >=2 sum_l P(F_l)
 >=3/4,                                              (3.5)
```

which proves (0.5)--(0.6).

This argument is the exact discrete strengthening of the R-717 fallback.
It uses faithful `D_8` matrix equality, not merely a Frobenius expectation.

### 3.1 A TV-robust discrete version

If the actual interior is within total variation `delta` of iid Haar, the
interior event in (3.2) has probability at least

```text
max(0,3/8-delta).                                    (3.6)
```

The same proof gives

```text
total 18-scalar deficit
 >=2 max(0,3/8-delta)
 =max(0,3/4-2delta).                                 (3.7)
```

For `delta<=3/8`, some scalar correlation is at most

```text
1-(3/4-2delta)/18=23/24+delta/9.                     (3.8)
```

No independence of the six failure events is assumed.

---

## 4. The generic R-717 Frobenius fallback

R-717 applies to a synchronized orthogonal block without using the
discrete failure indicator.  For the standard `D_8` block at `r=3`,

```text
d=2,       Delta_F=3.                                (4.1)
```

With iid interior, its full-block conclusion is

```text
sum_(six lines) epsilon_l>=1/8.                      (4.2)
```

Equation (0.4) then yields

```text
total 18-scalar deficit>=2*(1/8)=1/4.               (4.3)
```

Dividing by `18` gives the `1/72` deficit and `71/72` correlation in
(0.7).  The constants proposed for the R-717-only route are therefore
correct, but the exact discrete route in Section 3 is three times stronger.

For an interior at TV distance `delta`, R-717 puts

```text
L=max(0,3-8delta),
sum_l epsilon_l>=L/24.                               (4.4)
```

Tomography gives the fallback

```text
total 18-scalar deficit>=L/12,
some scalar deficit>=L/216.                         (4.5)
```

The discrete bound (3.7) is stronger whenever the faithful finite `D_8`
hidden-variable interpretation is available.  Equations (4.4)--(4.5)
record the generic Frobenius route and its exact constants.

---

## 5. Inclusion-minimality of the typed dictionary

The triple in (0.1) is not redundant.

### 5.1 The determinant cannot be removed

Let

```text
D=diag(1,-1),       N=DM.                            (5.1)
```

For Haar `M`, the variable `N` is also Haar.  Left multiplication by `D`
fixes the entire first row, so both `Q_11,Q_12` correlations equal one.
But

```text
(1/2)Tr(M^T N)=(1/2)Tr D=0,                         (5.2)
```

so the full-block defect is one.  The determinant flips and is exactly the
missing datum.

### 5.2 Neither first-row coordinate can be removed

To keep `Q_11` and `chi` while hiding the block, define a permutation of
`D_8` which fixes every diagonal matrix and sends every off-diagonal matrix
`M` to `-M`.  It preserves Haar measure, `Q_11`, and determinant pointwise.
On half the group the full score is `1`, and on the other half it is `-1`,
so its average is zero.

Similarly, fixing every off-diagonal matrix and sending every diagonal
matrix to `-M` preserves Haar measure, `Q_12`, and determinant pointwise,
while again making the average full score zero.

Thus each two-element subset of

```text
{Q_11,Q_12,det}                                      (5.3)
```

can be perfectly calibrated under a Haar coupling while the full block has
defect one.  Any one-element subset is a fortiori insufficient.

R-718 proves that one coherent `Q_11` coefficient can nevertheless detect
a weaker scalar common-square obstruction (`95/96`).  That does not
contradict the present firewall: a scalar cyclic gap is not a pointwise
tomography bound for the full matrix block.  The reflected coupling (5.1)
is exactly the row-fixing blindness already visible in the R-717 audit.

This minimality statement is relative to the natural real coordinate and
character dictionary (5.3).  Combining two real coordinates into one
complex-valued observable, or assigning an arbitrary injective real label
to each group element, changes the allowed observable class and is outside
the claim.

---

## 6. Physical typing and provenance firewalls

For the fair cube `(x_1,x_2,x_3,x_4)` used in the `D_8 x C_2` stress,

```text
Q_11=(x_1x_2+x_2x_3)/sqrt(2),
Q_12=(-x_1x_4+x_3x_4)/sqrt(2),
det M=x_2x_4.                                        (6.1)
```

The two matrix coefficients are bipartite between

```text
L=(x_1,x_3),       R=(x_2,x_4).                     (6.2)
```

The determinant character is supported entirely in `R`.  It is an even
occurrence sector, not another all-odd bipartite quadratic.  Consequently:

```text
one raw Q_ab response
 != synchronized responses for Q_11,Q_12,det;
all-odd occurrence exposure
 != licensed determinant-character exposure.        (6.3)
```

Rerooting a scalar line or changing its target does not by itself prove
the missing typings in (6.3).

Every theorem above also assumes that the target matrix and ordered remote
product are readings of one common hidden `D_8` array, with the same
increasing orientation on all six lines.  Separate abstract line
correlations cannot be pasted into the common-square event (3.2).

The central `C_2` coordinate is irrelevant after projection to the
standard `D_8` block, so the numerical inequalities survive a coherent
`D_8 x C_2` lift.  They do not construct that lift from physical quadratic
responses.  Finally, no static array calculation here realizes the law as
a separated off-diagonal cluster of powers of one mixing transformation.

---

## 7. Exact frontier

The certified implication is

```text
coherent D8-valued common square
+ Haar-normalized Q_11,Q_12,det line correlations
=> full-block control by (0.4)
=> exact total scalar gap 3/4 by (0.5).               (7.1)
```

The R-717-only fallback gives total gap `1/4` without using the sharper
finite failure count.

What remains unproved is the exposure arrow

```text
one raw moving physical quadratic response
 -> one synchronized, correctly typed tomography dictionary
    {Q_11,Q_12,det} on every cyclic line.             (7.2)
```

In particular R-722 does not close R-708's raw-response problem and does
not prove the original arbitrary signed multiple-mixing implication.

---

## 8. Reproducibility

The companion checker is

```text
verify_r722_minimal_scalar_tomography.py
```

It independently:

* enumerates all `64` ordered pairs of signed permutation matrices;
* verifies (1.2), (1.5), (0.2), every equality case, and sharpness of both
  coefficients;
* verifies the normalized scalar/full-defect conversion (0.4);
* enumerates the iid four-cell noncommuting mass `3/8` and all exact/TV and
  R-717 fallback constants;
* constructs all three two-observable blindness couplings in Section 5;
* checks the fair-cube formulas (6.1); and
* enforces the coherent-group, determinant-typing, and one-`T` scope
  statements.

Only exact integer and rational arithmetic is used.
