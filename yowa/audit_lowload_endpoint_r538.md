# R-538: independent audit of low-load synthesis and the first endpoint

## 0. Verdict

This note audits R-535 and R-537 independently.

1. R-535 is correct as stated.  For every `2<=ell<=r-2`, the arbitrary-
   payload Gram expansion has no support beyond the one-axis cases counted
   there.  Its formula

   ```text
   D_(r,ell)
    =sum_j binom(ell,a_j)binom(a_j,e_j),
   e_j=r-2ell+2j,
   a_j=r-ell+j                                      (0.1)
   ```

   is a valid row-degree upper bound, and the encoding
   `E subset A subset F` proves `D_(r,ell)<=3^ell`.  The same zero pattern
   holds for the full polarized operator blocks, not merely for one scalar
   sign payload.

2. R-537's endpoint classification is also correct: every nonzero centered
   correlation on exactly `2r-2` distinct cells is supported on the
   symmetric difference of two intersecting coordinate-axis lines.

3. R-537's displayed `O(d^2)` synthesis estimate is safe but not sharp.
   A fixed `(r-1)`-set belongs to at most `d-1` such two-line crosses.  Thus

   ```text
   ||K_(r-1,d)||^2<=d+D_r,                          (0.2)
   ```

   with `D_r` the fixed one-axis constant in R-537.  At `r=6`, a complete
   overlap audit sharpens the candidate Gram degree to

   ```text
   deg_off<=5,                         d=1,
   deg_off<=max(d+4,7),                d>=2,         (0.3)

   ||K_(5,1)||^2<=6,
   ||K_(5,d)||^2<=1+max(d+4,7),        d>=2.         (0.4)
   ```

   Both alternatives in (0.3) occur geometrically.  In the hard parity
   hierarchy,

   ```text
   ||K_(r-1,d)||^2>=d.                               (0.5)
   ```

   Therefore the optimal depth order is `||K_(r-1,d)||=Theta_r(sqrt(d))`.

The audited theorem and the sharpening concern only the physical synthesis
factor.  They do not assert the separate degree-fifteen address-history
contraction.

---

## 1. Audit of the R-535 centered-support reduction

Fix different `ell`-sets `F,G`, put `j=|F intersect G|`, and allow every
cell payload to depend on its support and orientation.  In the matrix
coefficient

```text
<product_(u in F)J_uh_(F,u),
 product_(u in G)J_uh_(G,u)>,                       (1.1)
```

write at every shared cell

```text
conjugate(h_(F,u))h_(G,u)=c_u+k_u,
int k_u=0.                                          (1.2)
```

If `E subset F intersect G` is the set of shared cells at which the
centered part is chosen, the distinct cells carrying centered factors are

```text
S_E=(F triangle G) union E,
|S_E|=2(ell-j)+e,                 e=|E|.             (1.3)
```

Because `F!=G`, this support is nonempty.  Under `ell<=r-2`,

```text
2<=|S_E|<=2ell<=2r-4.                               (1.4)
```

There are now exactly three certified ranges:

* below `r`, subcritical productness kills the centered correlation;
* at `r`, R-478 kills it unless `S_E` is one complete axis line;
* from `r+1` through `2r-4`, R-528 kills it exactly.

Thus R-535 loses no support when it imposes

```text
2(ell-j)+e=r,
S_E=L                                                (1.5)
```

for one axis line `L`.  This argument uses arbitrary bounded centered
functions at every cell.  It is not a polarization of a preferred sign.

---

## 2. Audit of the neighbor reconstruction and count

Solving (1.5) gives

```text
e=e_j=r-2ell+2j.                                    (2.1)
```

Moreover

```text
A:=F intersect L=(F setminus G) disjoint_union E,
a:=|A|=ell-j+e=r-ell+j.                             (2.2)
```

Since `ell<=r-2`, one has `a>=r-ell>=2`.  Therefore a proposed `A subset F`
determines at most one axis line: two distinct words lie on at most one
coordinate-axis line.  Once `A`, its line `L`, and `E subset A` are fixed,
the other support is forced to be

```text
G=(F setminus L) union E union (L setminus F).       (2.3)
```

Indeed,

```text
|L setminus F|=r-a=ell-j,
|F intersect G|=|F setminus L|+|E|=j,
|G|=ell.                                            (2.4)
```

Conversely every nonzero term yields precisely this data.  Hence, after
discarding inadmissible values of `j`,

```text
deg(F)
 <=sum_j binom(ell,a_j)binom(a_j,e_j)=D_(r,ell).     (2.5)
```

The count may overestimate because an arbitrary subset `A` need not be
collinear, and component types for different `j` need not coexist at one
vertex.  Overcounting is harmless for the asserted upper bound.

### 2.1 The `3^ell` certificate

Every summand in (2.5) counts a nested pair

```text
E subset A subset F.                                (2.6)
```

The value `a_j=r-ell+j` determines `j`, so the same nested pair cannot
occur in two different summands.  Give each point of `F` one of the three
states

```text
outside A,       in A setminus E,       in E.        (2.7)
```

There are exactly `3^ell` such state assignments.  Therefore

```text
D_(r,ell)<=3^ell.                                   (2.8)
```

No independence or disjointness between the candidate lines is needed for
this coarse inequality.

---

## 3. Arbitrary-payload block Gram audit

For an ordered four-set, or in general an ordered `ell`-set, let

```text
V_F:tensor_(u in F)H_0 -> L2(eta_d),
V_F(tensor_u h_u)=product_(u in F)J_uh_u.            (3.1)
```

Subcritical productness makes `V_F` an isometry.  For bounded pure tensors,
every matrix coefficient of `V_F^*V_G` is exactly (1.1), so Sections 1--2
show

```text
V_F^*V_G=0
```

outside the support counted by `D_(r,ell)`.  Bounded centered functions are
dense in `H_0`; hence the pure-tensor zero identities extend to the entire
Hilbert tensor fibers.  Every surviving block is a contraction because

```text
||V_F^*V_G||<=||V_F|| ||V_G||=1.                    (3.2)
```

The block Gram matrix has identity diagonal and at most `D_(r,ell)`
off-diagonal contraction blocks in every row and column.  The
operator-valued Schur test gives

```text
||[V_F^*V_G]||<=1+D_(r,ell).                        (3.3)
```

A scalar synthesis with support-dependent payloads is the compression
obtained by selecting one unit vector in each fiber.  Finite polarized and
coefficient-valued variants are the same kind of compression.  Thus R-535
does not hide an equal-payload, scalar-sign, or fixed-orientation assumption.

One minor analytic point is benign: products in (1.2) are first formed for
bounded payloads, as R-535 states; the full `H_0` block identity is obtained
afterward by density, rather than by multiplying two arbitrary `L2`
functions pointwise.

---

## 4. Finite incidence stresses for R-535

I enumerated the candidate support graph in `[r]^d` at depths one and two.
For every `F,G`, the test retained an edge precisely when some
`E subset F intersect G` made `(F triangle G) union E` an `r`-point axis
line.  The following depth-two maxima resulted:

```text
(r,ell)       formula D_(r,ell)       actual maximum degree

(4,2)                 1                         1
(5,3)                 3                         3
(6,3)                 1                         1
(6,4)                10                         6
(7,4)                 4                         4.   (4.1)
```

The `r=6,ell=4` discrepancy is the expected safe overcount: its degree-six
axis component and degree-one external matching component cannot occur at
the same vertex.  No uncounted neighbor, duplicate reconstruction problem,
or violation of (2.8) appears.  The values at depth one agree as well.

Verdict on R-535: accepted without correction.

---

## 5. Audit of the `2r-2` support classification

R-537 proves the next endpoint by induction on depth.  The proof can be
compressed into the following exact projection alternatives.  If `V` has
`s<=r-1` distinct centered cells, then

```text
J_v^* product_(u in V)J_uf_u !=0                    (5.1)
```

can occur only when

```text
s=1 and V={v},                                      (5.2)
```

or

```text
s=r-1, v notin V,
V union {v}=one r-point axis line.                  (5.3)
```

For `2<=s<=r-2`, this is R-528's short-product orthogonality.  For
`s=r-1`, testing by `J_vg` either uses `r-1` product cells with another
centered factor, or uses `r` distinct centered cells and invokes R-478.
Thus (5.2)--(5.3) hold for arbitrary payloads.

Now let `U` have size `2r-2` and group it by innermost physical slab.

* If fewer than `r` slabs are occupied, proper-slab productness applies.
  One occupied slab recurses.  With at least two occupied slabs, some
  load is below `r` and its centered slab correlation is zero.
* If all `r` slabs are occupied, choose a singleton target; one exists
  because the total is below `2r`.  Every slab load is at most `r-1`, and
  every slab product is centered.  The forward cochannel identity puts the
  singleton word `v` into the common-word range

  ```text
  tensor_(b!=a)J_vH_0.                              (5.4)
  ```

  A nonzero tensor pairing forces (5.2) or (5.3) in every remote slab.
  If `h` remote slabs are heavy, their total load is

  ```text
  (r-1-h)+h(r-1)=2r-3,                              (5.5)
  ```

  so `h=1`.  All remote singletons have word `v`; the heavy slab is an
  inner axis line with `v` omitted.  Adding the missing cell produces two
  axis lines in different directions meeting at that cell, and `U` is
  their symmetric difference.

The `q=1` induction lifts such a pair of lines through common fixed digits.
The orientation is correct throughout: independence is used only for the
innermost proper-product slabs, while the common-word identity propagates
through the outer persistent word.

Verdict on R-537 Theorem 0.1: accepted.

---

## 6. Endpoint Gram support

Set `ell=r-1`.  For `F!=G`, `j=|F intersect G|`, and `e` centered shared
products, the centered support size is

```text
k=2r-2-2j+e,                   0<=e<=j.             (6.1)
```

The complete cell-correlation ledger through `2r-2` now says that a term
can survive only at:

```text
k=r:       one axis line;
k=2r-2:    two intersecting lines with their center removed.  (6.2)
```

At the upper endpoint, (6.1) forces `e=2j`; since `e<=j`, this means

```text
j=e=0.                                             (6.3)
```

Thus the new two-line Gram edges join only disjoint supports, and
`F union G` is the cross

```text
X(x;p,q)
 =(L_p(x) setminus {x})
   disjoint_union (L_q(x) setminus {x}).             (6.4)
```

The remaining one-line neighbors have

```text
e=2-r+2j,
a=|F intersect L|=j+1,                             (6.5)
```

and are bounded by the fixed constant

```text
D_r
 =sum_(j=0)^(r-2) 1_(0<=2-r+2j<=j)
   binom(r-1,j+1)binom(j+1,2-r+2j)
 <=3^(r-1).                                         (6.6)
```

R-537's count `(r-1)d(d-1)` for two-line neighbors is valid, but the next
geometric lemma gives the exact depth order.

---

## 7. Sharp cross-incidence lemma

### Lemma 7.1

Let `F subset [r]^d` have `r-1` points, with `r>=4`.  The number of crosses
`X(x;p,q)` containing `F` is at most `d-1`.  More precisely:

```text
#crosses containing F
 =d-1,  if F=L_p(x) setminus {x} is one full punctured arm;
 <=1,   otherwise.                                  (7.1)
```

#### Proof

Fix one cross containing `F` and write its two disjoint arms as

```text
A=L_p(x) setminus {x},
B=L_q(x) setminus {x}.                              (7.2)
```

Each arm has `r-1` points.  If `F` lies in one arm, its equal cardinality
forces `F=A` or `F=B`.  At least two points of `F` determine the unique
axis line `L`; the unique missing point of that line is the center `x`.
The other arm may have any of the `d-1` directions different from the
direction of `L`, and every such direction gives a distinct cross.  This
proves the first line of (7.1).

Otherwise `F` meets both arms.  Since `|F|=r-1>=3`, one arm contains at
least two points.  Those two points determine its unique axis line `L`,
say of direction `p`.  Choose `y in F setminus L`.

Write the fixed coordinates of `L` as `(b_i)_(i!=p)`.  For `y` and a point
`z in L` to lie on another axis line, there must be exactly one coordinate
`q!=p` at which `y_q!=b_q`; all other fixed coordinates must agree, and
then `z` is forced by

```text
z_p=y_p,
z_i=b_i                  (i!=p).                    (7.3)
```

Thus the second direction `q`, the center `z`, and the second arm are all
unique.

It remains only to exclude a different cross which assigns the two chosen
points to different arms.  Two noncentral points on different arms of a
coordinate cross differ in both arm coordinates, whereas the chosen pair
on `L` differs in exactly one coordinate.  Hence they must lie on the same
arm in every cross containing `F`.  The preceding uniqueness argument
applies to any candidate cross.  This proves the second line of (7.1).
QED.

Since a cross containing `F` determines its disjoint complement `G`
uniquely, Lemma 7.1 is also the exact bound on the number of two-line Gram
neighbors.  Combining it with (6.6) gives, for `d>=2`,

```text
deg_off(F)<=D_r+d-1,
||K_(r-1,d)||^2<=1+D_r+d-1=d+D_r.                  (7.4)
```

The same bound is trivially valid at `d=1` after interpreting the cross
degree as zero.  This improves R-537's safe `O(d^2)` estimate to `O(d)` in
the squared synthesis norm.

---

## 8. Exact arity-six K5 degree

At `r=6`, `ell=5`, the one-axis triples `(j,e,a)` are

```text
(2,0,3),       (3,2,4),       (4,4,5).              (8.1)
```

For a fixed five-set `F`, let `t_a(F)` be the number of axis lines meeting
`F` in exactly `a` points.  The three one-line contributions have degrees

```text
t_3(F),              6t_4(F),              5t_5(F). (8.2)
```

There is no duplicate neighbor across two lines: the symmetric difference
already contains at least two points and determines the candidate line.
Since two distinct axis lines meet in at most one point,

```text
t_5<=1, and t_5=1 excludes t_3,t_4;
t_4<=1, and t_4=1 excludes t_3;
t_3<=2.                                             (8.3)
```

The last inequality follows because three distinct three-point subsets on
axis lines have union of size at least six, even after all possible
pairwise line intersections, while `F` has only five points.  Consequently
the maximum one-line degrees in the respective geometries are five, six,
and two.

We now include all overlaps with the two-line endpoint.

1. If `t_5=1`, then `F=L setminus {x}` is a full punctured arm.  Its
   one-line degree is five and Lemma 7.1 gives endpoint degree `d-1`.
   Its total candidate degree is

   ```text
   d+4.                                             (8.4)
   ```

2. If `t_4=1`, the one-line degree is six.  The set is not a punctured
   arm, so it belongs to at most one cross.  If it does, its distribution
   across the arms is `4+1`, and its total degree is seven.  Such sets
   exist in every depth `d>=2`.

3. If `t_3=1` and `F` belongs to a cross, its arm distribution is `3+2`;
   it has one one-line neighbor and one endpoint neighbor, for total two.
   If `t_3=2`, the two three-point lines meet in a point of `F`.  Such an
   `F` cannot lie in a cross whose two arm lines meet at the excluded
   center, so its total is again two.

4. A five-set contained in a cross has an arm with at least three points.
   Therefore a set with `t_3=t_4=t_5=0` has no endpoint neighbor either.

The one-line and endpoint neighbors are disjoint because the latter have
`F intersect G=emptyset`.  The cases above are exhaustive.  Hence the
maximum off-diagonal candidate degree is

```text
5,                         d=1,
max(d+4,7),                d>=2.                    (8.5)
```

Both branches at `d>=2` are attained: punctured arms give `d+4`, while a
`4+1` subset of one cross gives seven.  The polarized block Schur test now
proves (0.4).  This replaces the coarse `D_6=45` and the quadratic-depth
cross count simultaneously.

---

## 9. Hard-parity lower bound and optimality

The tensor-parity physical hierarchy has centered Rademacher cell signs
`X_u` satisfying

```text
product_(u in L)X_u=1                               (9.1)
```

for every coordinate-axis line `L`.  Fix a cell `x` and, for each word
direction `p=1,...,d`, put

```text
F_p=L_p(x) setminus {x}.                            (9.2)
```

These are `d` distinct `(r-1)`-sets and

```text
K_(r-1,d)delta_(F_p)
 =product_(u in L_p(x) setminus {x})X_u
 =X_x.                                              (9.3)
```

Therefore the unit domain vector

```text
d^(-1/2)sum_(p=1)^d delta_(F_p)                     (9.4)
```

is sent to `sqrt(d)X_x`, proving

```text
||K_(r-1,d)||^2>=d.                                 (9.5)
```

Together with (7.4), this certifies

```text
sqrt(d)<=sup_(physical hierarchies)||K_(r-1,d)||
       <=sqrt(d+D_r).                               (9.6)
```

The `sqrt(d)` growth is therefore unavoidable and optimal in depth order.
It is nevertheless only polynomial, so it is harmless when multiplied by
an independently certified strict exponential address contraction.

---

## 10. Registered conclusion

R-535's uniform low-load synthesis theorem is accepted in full scalar,
polarized, and operator-block form.  Its support count and `3^ell` bound
are exact upper-bound arguments; finite incidence enumeration finds no
missing support.  R-537's two-axis endpoint theorem is also accepted.  Its
safe quadratic-depth synthesis cost can be sharpened to a linear squared-
norm cost by the exact cross-incidence lemma.  At arity six the complete
component-overlap ledger gives (0.3)--(0.4), while the hard parity hierarchy
gives the matching `sqrt(d)` lower order.  No higher-excess moment theorem
is inferred from this local synthesis audit alone.
