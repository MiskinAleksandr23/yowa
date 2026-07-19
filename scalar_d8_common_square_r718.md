# R-718: an exact scalar `D_8` common-square gap

## 0. Verdict

Let `G=D_8` be the eight signed `2 by 2` permutation matrices, let `rho` be
their defining real representation, and put

```text
z(g)=rho(g)_11 in {-1,0,1},       Q(g)=sqrt(2)z(g).  (0.1)
```

Consider one positive law on a `3 by 3` array `(X_ai)_(a,i=0)^2` of
`G`-valued variables.  Assume:

1. the interior

   ```text
   A=X_11, B=X_12, C=X_21, D=X_22                  (0.2)
   ```

   is exactly iid Haar on `G^4`;
2. on every row and column, every pair marginal is Haar product.

Orient every line with index `0` as target and the other two indices in
increasing order.  Define the six scalar line correlations

```text
c_row,a=E Q(X_a0) Q(X_a1 X_a2),       a=0,1,2,
c_col,i=E Q(X_0i) Q(X_1i X_2i),       i=0,1,2.      (0.3)
```

Then

```text
sum_lines (1-c_line) >=1/16.                         (0.4)
```

Consequently both objectives requested for the scalar common square obey

```text
(1/6)sum_lines c_line <=95/96,
min_lines c_line       <=95/96.                      (0.5)
```

This is a strict rational gap for one fixed coefficient `Q_11`; no upgrade
to the full `2 by 2` representation block is assumed.

The certificate is pointwise.  Exactly

```text
128/8^4=1/32                                         (0.6)
```

of the iid interior atoms have incompatible row/column scalar-product
fibres.  On each such atom, the sum of the six squared `z`-errors is at
least `2`, equivalently the sum of the six squared `Q`-errors is at least
`4`.  Thus the unconditional total `Q`-error is at least `1/8`, which is
equivalent to (0.4).

No boundary marginal constraint is used in the pointwise minimization.
The pair-product hypotheses are used only to normalize both factors in
each correlation to unit `L2` norm.  Stronger proper-slab constraints can
only shrink the feasible class.

The scope is narrow and essential.  The theorem requires common
`D_8`-valued hidden variables on the whole square and the coherent ordered
group products appearing literally in (0.3).  It does not apply to an
arbitrary scalar channel, an abstract ternary response with no group lift,
or the raw moving quadratic response of R-708 before such a coherent lift
has been proved.  It also supplies no one-transformation off-diagonal
origin.  Approximate interior laws require a separate TV/error ledger.

The same bound applies to a `D_8 x C_2` fair-cube lift after projection to
`D_8`; the coefficient (0.1) ignores the central factor.  This does not
turn the static square into a cyclic one-`T` hierarchy.

---

## 1. Line normalization

For Haar `g in D_8`, four matrices are diagonal and four are off-diagonal.
Among the diagonal matrices, two have `z=1` and two have `z=-1`.  Hence

```text
P(z=0)=1/2,       P(z=1)=P(z=-1)=1/4,
E Q=0,            E Q^2=1.                          (1.1)
```

By the pair-product hypotheses, on every line the target is Haar and the
ordered product of the two remote variables is Haar.  Therefore, for each
line,

```text
1-c_line
 =(1/2)E[Q(target)-Q(remote_1 remote_2)]^2.           (1.2)
```

The proof of (0.4) is consequently an exact lower bound for the sum of the
six squared errors.

The full assumption that every pair in every line is product is stronger
than necessary.  Formula (1.2) only needs a Haar target and a Haar-product
ordered remote pair for each line.

---

## 2. Signed-permutation fibres

Write a signed permutation as

```text
rho(g)=diag(a,b)                 if p(g)=0,
rho(g)=[[0,b],[a,0]]            if p(g)=1,            (2.1)
```

where `a,b in {-1,1}`.  Thus

```text
z(g)=a if p(g)=0,       z(g)=0 if p(g)=1.            (2.2)
```

For scalar values `x,y in {-1,0,1}`, let

```text
F(x,y)={z(gh):z(g)=x,z(h)=y}.                        (2.3)
```

Direct multiplication in (2.1) gives the complete fibre table

```text
F(x,y)={xy}          if x,y are both nonzero,
F(x,y)={0}           if exactly one of x,y is zero,
F(0,0)={-1,1}.                                      (2.4)
```

This two-valued last fibre is precisely the scalar blindness which prevents
one `Q_11` coefficient from identifying a group element or a full matrix
block.

---

## 3. The six-error boundary problem

For one fixed interior `(A,B,C,D)`, write the four inner-line target values

```text
r_1=z(AB),       r_2=z(CD),
t_1=z(AC),       t_2=z(BD).                          (3.1)
```

Write the four boundary targets and common corner as

```text
L_1=X_10, L_2=X_20, T_1=X_01, T_2=X_02, Z=X_00.     (3.2)
```

The pointwise scalar error is

```text
E_z=
 (z(L_1)-r_1)^2+(z(L_2)-r_2)^2
+(z(T_1)-t_1)^2+(z(T_2)-t_2)^2
+(z(Z)-z(L_1L_2))^2
+(z(Z)-z(T_1T_2))^2.                                (3.3)
```

If the first four errors vanish, the two possible corner values lie in

```text
F(r_1,r_2)       and       F(t_1,t_2).               (3.4)
```

The two sets in (3.4) are disjoint exactly on the exceptional interiors
identified next.

---

## 4. The exact `1/32` exceptional set

The four zero/nonzero indicators in (3.1) record whether the permutation
types agree across the four edges of a cycle.  Their number of zeros is
therefore even.  With two zeros, either both axis pairs in (3.4) have one
zero and hence both fibres are `{0}`, or one pair has two zeros and fibre
`{-1,1}` while the other is a unit singleton contained in it.  With four
zeros, both fibres are `{-1,1}`.  Hence disjointness can occur only when all
four values in (3.1) are nonzero and both fibres are unit singletons.

In the all-nonzero case the four permutation types are equal.  If any of
`A,B,C,D` is diagonal, then all four are diagonal.  Their signs commute, so
the row and column singleton values agree.

Thus disjointness requires all four interior matrices to be swap-type.
Write their column signs as in (2.1).  Then all four values in (3.1) are
nonzero.  Their two forced outer signs are opposite precisely when the
determinant signs of the crossing matrices `B` and `C` are opposite.

The permutation type of each Haar matrix is fair.  Conditional on swap
type, its determinant sign is also fair.  Therefore

```text
P(all four swap and det(B)!=det(C))
 =(1/2)^4*(1/2)=1/32.                                (4.1)
```

There are exactly `8^4/32=128` such interior atoms.  Half have fibre pair

```text
({-1},{1}),
```

and half have `({1},{-1})`.

---

## 5. Pointwise cost two on every exceptional atom

Fix an exceptional interior.  Then all four targets in (3.1) belong to
`{-1,1}` and

```text
r_1r_2=-t_1t_2.                                     (5.1)
```

If the four inner scalar values are left unchanged, the two outer products
are opposite signs.  The best common `z(Z)` is zero, and the two corner
errors contribute

```text
(0-1)^2+(0+1)^2=2.                                  (5.2)
```

Suppose instead that an inner value is changed.  The cheapest change is
from a unit sign to zero and costs `1`; a sign flip costs `4`.  With exactly
one unit-to-zero change, one outer fibre becomes `{0}` while the other is a
unit singleton.  Their best common corner has further cost `1`.  With two
or more inner changes, the inner cost alone is at least `2`.  In every case

```text
E_z>=2.                                              (5.3)
```

The bound is sharp pointwise: (5.2) attains it.  After optimizing the corner
scalar, exhaustive enumeration finds `464` minimizing quadruples of actual
boundary group elements for each exceptional interior.  If the two tied
corner-scalar choices are counted separately, there are `592` full
boundary/corner minimizers.

Because `Q=sqrt(2)z`, (5.3) gives pointwise total `Q`-squared error at
least `4`.  Averaging over (4.1),

```text
E sum_lines [Q(target)-Q(remote product)]^2
 >=4/32=1/8.                                        (5.4)
```

Combining (5.4) with (1.2) proves

```text
sum_lines(1-c_line)>=1/16,                           (5.5)
```

and hence (0.5).

The constant `2` is the exact pointwise optimum on the bad atoms.  This
report does not claim that `95/96` is globally attained subject to all
pair-marginal constraints; those constraints may strengthen the gap.  The
certified conclusion is the universal upper bound (0.5).

---

## 6. Relation to the physical hierarchy

The theorem uses less than the full proper-slab package.  If a physically
licensed depth-two hierarchy really supplies:

```text
* one common D8-valued array;
* iid Haar interior from the remote proper slabs;
* Haar-product line pairs; and
* the same ordered D8 multiplication comparator on all six lines,       (6.1)
```

then its scalar `Q_11` line correlations cannot all tend to one.  Extra
independence of the two remote columns or rows does not weaken (5.5).

The unresolved step is before (6.1).  A raw R-708 quadratic response is a
scalar Hilbert-space correlation.  It does not by itself produce a common
finite-group hidden variable, identify the comparator with multiplication,
or align the same coefficient on all rerooted faces.  R-718 therefore does
not prove scalar-to-full-block exposure.  It proves that, **if** the scalar
responses already possess the coherent D8 lift, the common square alone
detects them with a strict gap.

The distinction from the full-block obstruction is quantitative and
logical:

```text
full hard D8 equality: noncommuting-square mass 3/8 (R-713);
one coherent Q_11 coefficient: scalar fibre mass 1/32 (R-718).         (6.2)
```

The central `C_2` bit in the fair four-sign encoding is invisible to `Q`.
Projecting a coherent `D_8 x C_2` square to `D_8` preserves every hypothesis
used above, so (5.5) remains valid.  On the other hand, a coordinatewise
local fair-cube construction whose external role axis is not recycled does
not supply the common cyclic square in (6.1).

Finally, (6.1) is a static joining statement.  Nothing here realizes that
joining as a separated off-diagonal cluster of powers of one mixing
transformation.

---

## 7. Reproducibility

The exact checker is

```text
verify_r718_scalar_d8_common_square.py
```

It independently:

* constructs the eight signed permutation matrices and the scalar fibre
  table (2.4);
* verifies the Haar normalization of `Q`;
* exhausts all `8^4=4096` interiors and finds exactly `128` disjoint-fibre
  atoms, split `64/64` by orientation;
* verifies the all-swap/opposite-determinant characterization;
* minimizes (3.3) over all actual boundary group elements on every bad
  atom, obtaining cost `2`, `464` optimized-corner boundary quadruples, and
  `592` full minimizers each; and
* checks the rational conversion `1/32 -> 1/8 -> 1/16 -> 95/96` and the
  mandatory scope statements.

Only exact integer and rational arithmetic is used.
