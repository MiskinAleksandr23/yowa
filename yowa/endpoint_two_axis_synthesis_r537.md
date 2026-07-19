# R-537: the `2r-2` two-axis endpoint and polynomial `K_(r-1)` synthesis

## 0. Scope and statement

Fix an arity-`r` marked proper-product physical hierarchy, `r>=4`, and
write

```text
W_d=[r]^d.                                             (0.1)
```

A coordinate-axis line in `W_d` is obtained by fixing all but one word
coordinate and varying the remaining coordinate through `[r]`.  Two
distinct coordinate-axis lines which meet have different directions and
meet in exactly one word.

R-528 proves that centered correlations on `k` distinct persistent cells
vanish for

```text
r<k<=2r-3.                                             (0.2)
```

This note identifies the first possible support immediately beyond that
gap and derives the synthesis estimate needed by the next arity-six
moment layer.

### Theorem 0.1 (two-axis endpoint)

Let `U subset W_d` have `2r-2` distinct cells, carrying arbitrary bounded
centered payloads.  If their joint correlation is nonzero, then there are
two distinct intersecting coordinate-axis lines `L,L'` such that

```text
U=L triangle L'.                                       (0.3)
```

Consequently the polarized `(r-1)`-cell synthesis satisfies, for `d>=2`,

```text
||K_(r-1,d)||^2<=d+D_r,                                (0.4)

D_r=sum_(j=0)^(r-2)
       1_(0<=2-r+2j<=j)
       binom(r-1,j+1)binom(j+1,2-r+2j)
 <=3^(r-1).                                           (0.5)
```

In particular, at the first arity,

```text
||K_(5,d)||^2<=1+max(d+4,7)            (r=6,d>=2),
||K_(5,1)||^2<=6.                                      (0.6)
```

The hard tensor-parity hierarchy has `||K_(r-1,d)||^2>=d`.  Thus the
endpoint synthesis norm has the optimal order `Theta(sqrt(d))`.  In
particular the five-cell physical typing cost cannot destroy any
independently established strict exponential address contraction.

The result is a theorem about the certified physical hierarchy.  It does
not assert that the degree-fifteen address automaton is contractive.

---

## 1. Common-word projections at the endpoint

Let

```text
J_u:H_0->L2_0(eta_d),                 u in W_d,        (1.1)
```

denote the persistent-cell embeddings.  We use the subcritical product
law, the exact `r`-cell axis-line theorem R-478, and the forward common-word
cochannel identity

```text
C_(a,d)J_v=J_v^(tensor(r-1))C_(a,0).                  (1.2)
```

The following classification refines R-528 Lemma 1.1 at its first omitted
cardinality.

### Lemma 1.1 (projection alternatives)

Let `V subset W_d` contain `s<=r-1` distinct cells with bounded centered
payloads `(f_u)`, and fix `v in W_d`.  If

```text
J_v^* product_(u in V)J_uf_u !=0,                     (1.3)
```

then exactly one of the following necessary alternatives holds:

```text
s=1 and V={v};                                        (1.4)

s=r-1, v notin V, and V union {v} is one axis line.  (1.5)
```

#### Proof

Test (1.3) against an arbitrary bounded centered `g in H_0`.

If `s=1`, two distinct cells have product law, so the projection is zero
unless the unique cell equals `v`.

If `2<=s<=r-2`, R-528 Lemma 1.1 makes the projection zero.

Let `s=r-1`.  If `v in V`, the test uses `r-1` distinct cells.  Every cell
other than `v` still carries a centered payload, so subcritical
productness makes the integral zero.  If `v notin V`, the test uses `r`
distinct centered cells.  R-478 makes it zero for every `g` unless
`V union {v}` is one complete coordinate-axis line.  Density of bounded
centered tests proves the asserted necessary alternatives.  QED.

---

## 2. Proof of the two-axis classification

We prove Theorem 0.1 by induction on `d`.  At depth zero there is no such
set.  At positive depth, group the `2r-2` cells by their innermost digit
and let `q` be the number of occupied slabs.

If `q<r`, the occupied slabs have product law.  When `q=1`, delete the
common innermost digit and apply the induction hypothesis.  The two
intersecting lines supplied at depth `d-1` remain two intersecting lines
after the common digit is appended.  When `q>=2`, some occupied slab has
fewer than `r` cells, because two loads of at least `r` would already use
at least `2r` cells.  That slab correlation is zero, and factorization
over the occupied slabs kills the full correlation.

It remains to take `q=r`.  The positive load profile of total `2r-2` has
a singleton.  Choose a singleton slab `a` as target and write its cell as
`J_vf`.  At this induction step the legal cochannel is `C_(a,d-1)` in the
distinguished innermost direction.  By (1.2), its response belongs to

```text
tensor_(b!=a) J_vH_0.                                 (2.1)
```

The remote slab product is a pure tensor over the other `r-1` slabs.  If
the full pairing is nonzero, the factor in every remote slab must have
nonzero projection onto `J_vH_0`.  Every slab load is at most

```text
(2r-2)-(r-1)=r-1.                                    (2.2)
```

Lemma 1.1 therefore says that each remote load is either one or `r-1`.
A load-one slab must contain the common suffix word `v`; a load-`r-1`
slab consists of all points of an inner axis line except `v`.  If `h` is
the number of heavy remote slabs, their total load is

```text
(r-1-h)+h(r-1)=(r-1)+h(r-2).                         (2.3)
```

It must equal `2r-3`, so `h=1`.

Let `b` be this unique heavy slab.  The singleton cells in the other
slabs, together with the missing word `(b,v)`, form the outer axis line

```text
L_out={(c,v):c in [r]}.                              (2.4)
```

The heavy cells, together with `(b,v)`, form an axis line `L_in` inside
slab `b`.  These lines have different directions and meet only at
`(b,v)`.  The original support contains every point of the two lines
except their common point, hence

```text
U=L_out triangle L_in.                               (2.5)
```

This closes the induction and proves (0.3).  QED.

---

## 3. The `(r-1)`-cell Gram graph

Put `ell=r-1`.  For every `F in binom(W_d,ell)`, let `V_F` be the
polarized product isometry from the ordered tensor product of `ell`
one-cell copies of `H_0` into `L2(eta_d)`.  Consider two different
supports `F,G` and write

```text
j=|F intersect G|.                                   (3.1)
```

At every common cell, split the product of the two payloads into its
scalar mean and centered part.  A term which chooses `e` centered common
cells has centered support size

```text
k=2(ell-j)+e=2r-2-2j+e,       0<=e<=j.               (3.2)
```

By subcritical productness, R-478, R-528, and Theorem 0.1, it can be
nonzero only in one of the following cases.

1. `k=r`, and its support is one axis line.
2. `k=2r-2`, and its support is the symmetric difference of two
   intersecting axis lines.

The second equality in (3.2) forces `j=e=0`.  Thus the two-axis case
occurs only for disjoint `F,G`.

### 3.1 One-axis neighbors

When `j>=1`, the only surviving equality is

```text
e=2-r+2j,                    a=|F intersect L|=j+1.  (3.3)
```

The set `A=F intersect L` has at least two points and therefore determines
at most one coordinate-axis line.  Once `A` and the `e` centered common
points on it are chosen, `G` is forced exactly as in R-535:

```text
G=(F setminus L) union E union (L setminus F).        (3.4)
```

Hence the total number of one-axis neighbors of a fixed `F` is at most
the constant `D_r` in (0.5).  The coarser encoding `E subset A subset F`
gives `D_r<=3^(r-1)`.

### 3.2 Two-axis neighbors

Suppose

```text
F union G=L triangle L',       F intersect G=empty,  (3.5)
```

Write the cross as the disjoint union of its two punctured arms.  If `F`
is not one whole arm, it meets both arms.  Because `|F|=r-1>=3`, one arm
contains at least two points, and those points determine its axis line
`L`.  Choose `y in F setminus L`.  For an axis line through `y` to meet
`L`, the word `y` must differ from the fixed coordinate pattern of `L` in
exactly one coordinate other than the direction of `L`.  That coordinate
is the second direction, and the unique point of `L` matching all other
coordinates is the center of the cross.  Hence the whole cross is unique.

If `F` is a whole punctured arm, then its line `L` and missing center are
unique, while the second line may have any of the `d-1` other directions.
Consequently a fixed `F` belongs to at most

```text
d-1                                                   (3.6)
```

two-axis crosses; the upper value is attained precisely by a punctured
axis line when `d>=3` (for `d=2` every existing cross gives the same
one-neighbor bound).  Once the cross is fixed, `G` is its complement of
`F`.

Every surviving off-diagonal block `V_F^*V_G` is a contraction.  The
operator-valued Gram matrix consequently has diagonal norm one and row
and column support degree at most

```text
D_r+d-1.                                             (3.7)
```

The block Schur test proves (0.4), with no scalar-sign or equal-payload
assumption.

At `r=6`, the admissible one-axis triples `(j,e,a)` are

```text
(2,0,3), (3,2,4), (4,4,5),                           (3.8)
```

and the coarse counts are respectively `10,30,5`.  A sharper simultaneous
incidence count gives (0.6).  Let `t_a(F)` be the number of axis lines
containing exactly `a` of the five points of `F`.  The three one-axis
degrees are

```text
t_3(F),                    6t_4(F),
5t_5(F),                                             (3.9)
```

respectively.  Since distinct axis lines meet in at most one point,
`t_5<=1` and excludes `t_3,t_4`; `t_4<=1` and excludes `t_3`; and
`t_3<=2`.

If `t_5=1`, then `F` is a punctured line, so it has `d-1` cross neighbors
and total degree `d+4`.  If `t_4=1`, at most one cross contains `F`, so
the total degree is at most seven.  If `t_3>0`, `F` is not a punctured
line, hence it lies in at most one cross and its total degree is at most
three.  With no rich line there is at most one cross neighbor.  Thus the
maximum off-diagonal degree is `max(d+4,7)` for `d>=2`; punctured lines
attain the first value, while a four-plus-one subset of a cross attains
the second.  At `d=1` the maximum is five.  The block Schur test gives
(0.6).

Finally, the growth order cannot be improved from the stated structural
inputs.  In the hard tensor-parity hierarchy, let `X_u` be its centered
unit signs and fix a cell `x`.  For the `d` axis lines `L_p(x)` through
`x`, put `F_p=L_p(x) setminus {x}`.  The line constraints give

```text
K_(r-1,d)delta_(F_p)=product_(u in F_p)X_u=X_x.       (3.10)
```

The `F_p` are distinct orthonormal domain vectors.  Their normalized sum
is sent to `sqrt(d)X_x`, proving

```text
||K_(r-1,d)||^2>=d.                                  (3.11)
```

---

## 4. Exact scope

The theorem supplies a polynomial, rather than uniform, physical
synthesis loss at the first endpoint omitted from R-535.  In particular,
for the arity-six degree-fifteen profiles

```text
(5,2,2,2,2,2),
(4,3,2,2,2,2),
(3,3,3,2,2,2),                                      (4.1)
```

the only new five-cell factor costs at most
`sqrt(1+max(d+4,7))`.  Such a factor is harmless after a strict exponential
early-address gap has been proved, and it is harmless in the late exact-
kernel estimate.  R-537 does not itself prove that early gap, handle the
complete repeated-incidence ledger, or execute the degree-fifteen cumulant
recursion.

Status: completed and independently accepted in R-538.
