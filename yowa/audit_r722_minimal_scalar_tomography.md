# Independent hostile audit of R-722

Frozen primary artifacts:

```text
minimal_scalar_tomography_r722.md
SHA-256 98c08c978c8a545921a9df60310b3ec6e8d11c287f59860bb0809d478bb6a7c0

verify_r722_minimal_scalar_tomography.py
SHA-256 1891fa97ce6799eca065db92a5a37ae5536f91bf7b1c8cc806d68b734bb1d4f2
```

The primary manifest and checker passed before this independent audit was
frozen.

## Verdict: ACCEPT in the typed coherent-`D8` scope

The three-observable dictionary

```text
{Q_11,Q_12,det}                                      (0.1)
```

does control the full standard `D8` block with the claimed sharp separated
constants.  For an iid-Haar coherent `3 by 3` common square, the exact
noncommuting-event argument gives

```text
total deficit of the 18 scalar line correlations >=3/4,
some scalar correlation <=23/24.                    (0.2)
```

The generic R-717-only fallback is also normalized correctly:

```text
total scalar deficit >=1/4,
some scalar correlation <=71/72.                    (0.3)
```

The TV corrections, all three inclusion-minimality couplings, and the
fair-cube determinant typing are correct.  No hidden independence of line
failures or scalar-to-group exposure is used.

The qualification on “minimal” is essential and is stated in the frozen
primary: it is inclusion-minimal inside the natural typed real dictionary,
not among arbitrary real encodings of eight symbols.  The result remains
conditional on one synchronized hidden `D8` square and physical exposure of
all three observables.

---

## 1. Exact pointwise tomography identity

Let `u,v` be the first rows of signed permutation matrices `M,N`, and put

```text
a=<u,v> in {-1,0,1},
d=det(M)det(N) in {-1,1}.                            (1.1)
```

The determinant fixes which of the two signed perpendicular rows completes
the first row.  Hence the second-row inner product is `da`, and

```text
(1/2)Tr(M^T N)=(1/2)(1+d)a.                         (1.2)
```

The sum of the three pointwise scalar deficits is

```text
S=3-2a-d.                                            (1.3)
```

Writing `e=1-(1/2)Tr(M^T N)`, direct subtraction gives the exact identity

```text
S-2e=(1-d)(1-a)>=0.                                 (1.4)
```

Equality occurs exactly when `d=1` or `a=1`.  The independent checker uses
a separate signed-permutation parameterization and verifies (1.2)--(1.4)
on all `64` ordered pairs, including the complete six-type ledger and all
`40` equality pairs.

For Frobenius distance,

```text
||M-N||_F^2=4e,
||u-v||^2=2-2a,
(det M-det N)^2=2-2d.                               (1.5)
```

Thus

```text
2||u-v||^2+(det M-det N)^2-||M-N||_F^2
 =2(1-d)(1-a)>=0.                                   (1.6)
```

This proves the advertised inequality.  Its two coefficients are
coordinatewise optimal among separated inequalities of this form:

* `M=I,N=-I` has zero determinant error and forces the row coefficient to
  be at least `2`;
* `M=I,N=diag(1,-1)` has zero row error and forces the determinant
  coefficient to be at least `1`.

The triple `(M_11,M_12,det M)` also takes eight distinct values on `D8`, so
the qualitative reconstruction asserted by the tomography language is
literal.

---

## 2. Haar normalization and the 18-scalar conversion

Under Haar measure, the normalized matrix entries `sqrt(2)M_pq` are
orthonormal, and the determinant is a centered unit character.  The audit
checker independently verifies the relevant Gram matrix.  The ordered
product of two independent Haar group elements is Haar, exactly eight times
at each output in the `64`-pair table.

Therefore on a Haar-normalized line,

```text
d_11=E(M_11-N_11)^2,
d_12=E(M_12-N_12)^2,
d_det=(1/2)E(det M-det N)^2,
epsilon=(1/4)E||M-N||_F^2.                          (2.1)
```

Averaging (1.4) gives, with no reversed inequality,

```text
epsilon<=(d_11+d_12+d_det)/2.                       (2.2)
```

Equivalently, every line's three-scalar deficit is at least twice its
full-block score defect.

---

## 3. Exact discrete strengthening of R-713/R-717

Let the iid interior be `A,B,C,D`.  Its two ordered completions are

```text
R=ABCD,                 C'=ACBD.                    (3.1)
```

Cancelling `A` on the left and `D` on the right shows

```text
R!=C' iff BC!=CB.                                    (3.2)
```

There are exactly `24` noncommuting ordered pairs among the `64` pairs of
`D8`: equivalently, the commuting probability is `5/8` and the
noncommuting probability is `3/8`.  Direct four-cell enumeration gives the
same mass.

If all six line equalities in the common square hold, the common corner is
both (3.1) products.  Pointwise,

```text
1_{R!=C'} <=sum_(six lines)1_{line target!=remote product}.          (3.3)
```

No independence of the six events is used.  Distinct signed permutation
matrices have normalized full score `0` or `-1`, so their score defect is
at least one.  Combining (3.3) with (2.2) yields

```text
sum_lines(d_11+d_12+d_det)
 >=2 sum_lines epsilon_l
 >=2*(3/8)=3/4.                                     (3.4)
```

There are eighteen scalar deficits, hence (0.2).  This is genuinely three
times stronger than the generic Frobenius fallback; it uses faithful finite
group equality, not merely the expected Frobenius gap.

For R-717 alone,

```text
Delta_F=3,
sum_lines epsilon_l>=Delta_F/(4dr)=3/24=1/8.         (3.5)
```

Equation (2.2) converts (3.5) into total scalar deficit `1/4`, and division
by eighteen gives (0.3).  All factors `2`, `6`, and `18` are therefore
accounted for.

---

## 4. TV correction

With `d_TV=sup_A|nu(A)-mu(A)|`, an event probability changes by at most
`delta`.  Thus (3.2) has actual mass at least

```text
max(0,3/8-delta).                                    (4.1)
```

The discrete route gives

```text
total scalar deficit >=max(0,3/4-2delta),
some correlation <=23/24+delta/9                    (4.2)
```

for `delta<=3/8` in the second formula.

The generic route has

```text
L=max(0,3-8delta),
total scalar deficit>=L/12,
some scalar deficit>=L/216.                         (4.3)
```

The independent checker verifies (4.2)--(4.3) at exact rational probe
values from zero through `3/8` and confirms that the discrete bound is
never weaker on that interval.

---

## 5. Inclusion-minimality couplings

Every countercoupling below is a permutation of Haar `D8`, so both sides
remain Haar.

1. Remove `det`.  With `D=diag(1,-1)`, set `N=DM`.  Both first-row
   coefficients are fixed, the determinant flips, and the average full
   score is `(1/2)Tr D=0`.
2. Remove `Q_12`.  Fix diagonal matrices and send each off-diagonal `M` to
   `-M`.  This preserves `Q_11` and determinant pointwise; their
   correlations are one, while the average full score is zero.
3. Remove `Q_11`.  Fix off-diagonal matrices and negate each diagonal
   matrix.  This preserves `Q_12` and determinant pointwise, again with
   average full score zero.

The exact score quadruples are respectively

```text
(c_11,c_12,c_det,c_block)
 =(1,1,-1,0), (1,-1,1,0), (-1,1,1,0).               (5.1)
```

Thus no two-element subset of the typed dictionary controls the full
block.  This proves inclusion-minimality exactly in the stated observable
class.  It does not address a complex combination of coordinates or an
arbitrary injective scalar label, both explicitly excluded by the primary.

---

## 6. Determinant typing and provenance firewall

In the fair four-sign lift,

```text
Q_11=(x_1x_2+x_2x_3)/sqrt(2),
Q_12=(-x_1x_4+x_3x_4)/sqrt(2),
det M=x_2x_4.                                        (6.1)
```

Enumeration of all sixteen sign inputs produces every `D8` matrix exactly
twice and verifies (6.1).  The two matrix coefficients are sums of
bipartite `L-R` quadratics for

```text
L=(x_1,x_3),             R=(x_2,x_4),               (6.2)
```

whereas `det M` is entirely inside `R`.  It is therefore not another
all-odd bipartite occurrence mode.

Consequently, exposing one raw moving quadratic response does not expose
the synchronized triple (0.1), and all-odd support does not license the
determinant character.  The event inclusion (3.3) additionally needs the
six lines to be readings of one common hidden array with the same ordered
multiplication.  Separate scalar line laws cannot be pasted into it.

R-722 correctly leaves all these exposure and provenance arrows open.  It
does not construct the coherent `D8` lift, inherit determinant typing, or
produce a separated cluster of powers of one mixing transformation.

The independent checker freezes the primary hashes and verifies every
pointwise identity, optimal constant, Haar normalization, event count,
18-scalar ledger, TV formula, minimality coupling, fair-cube formula, and
scope marker using exact integer or rational arithmetic.
