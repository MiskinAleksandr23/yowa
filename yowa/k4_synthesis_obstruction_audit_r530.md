# R-530: independent audit of the four-cell synthesis obstruction

## 0. Verdict

Fix arity `r=6` or `r=7`, write `W_d=[r]^d`, `N=|W_d|`, and let

```text
K_(4,d) delta_F=product_(u in F)J_u h,
F in binom(W_d,4),                                  (0.1)
```

with the usual polarized interpretation when the four cell payloads are
allowed to differ.

There are three distinct conclusions.

1. The degree-`(2r+1)` moment and canonical-injection estimates do **not**
   by themselves imply a depth-uniform bound for `K_(4,d)`.  Section 2
   gives a finite probability countermodel with all canonical injections
   through degree fifteen uniformly bounded, Gaussian moments through
   degree fifteen, and even isometric pair and triple syntheses, but

   ```text
   ||K_(4,N)||^2>=floor(N/4).                        (0.2)
   ```

2. A pair-of-pairs factorization is algebraically exact but supplies no
   physical bound.  Its last arrow is same-role diagonal multiplication,
   not an `L2` contraction.  The countermodel makes this obstruction
   quantitative.

3. The literal physical hierarchy has additional recursive information.
   A direct innermost-slab decomposition already gives the independent
   fallback estimates

   ```text
   sup_d||K_(4,d)||^2<=150       at r=6,
   sup_d||K_(4,d)||^2<=203       at r=7.             (0.3)
   ```

   The sharper low-cardinality theorem in R-528 is valid.  Its exact Gram
   classification improves (0.3) to

   ```text
   ||K_(4,d)||^2<=7             at r=6,
   ||K_(4,d)||^2<=5             at r=7.              (0.4)
   ```

Thus the K4 obstruction is closed at both arities, but it is closed by
physical slab/cochannel structure, not by Banach--Steinhaus applied to the
flat degree window.

---

## 1. What the canonical-injection estimate does and does not test

The canonical statistic of order `k` has the form

```text
N^(-k/2) sum_(phi:[k] hookrightarrow W_d)
  int product_(a=1)^k J_(phi(a))f_a.                (1.1)
```

The functions `f_a` may be polarized and the estimate is uniform on their
fixed `L_infinity` balls.  This tests a flat address coefficient: after
polarization its coefficient on an injective tuple still factors through
the fixed payload slots.  By contrast, the operator norm of (0.1) asks
for

```text
sup_(sum_F|c_F|^2=1)
 ||sum_F c_F product_(u in F)J_uh||_2,              (1.2)
```

where `c_F` is an arbitrary vector in a space whose dimension grows like
`N^4`.  Multilinear uniform boundedness in the payload variables does not
create uniform boundedness in this new address-coefficient variable.

Equivalently, (1.1) controls a flat matrix coefficient of the K4 Gram
operator, while (1.2) controls its largest eigenvalue.  A sparse coherent
Gram component may have diverging eigenvalue and vanishing density in the
flat statistic.  The next construction realizes exactly that separation.

---

## 2. A certified finite countermodel for every flat estimate through fifteen

Let `N` tend to infinity through any sequence, in particular through
`N=r^d`, and put `m=floor(N/4)`.  Partition `4m` labels into four-sets

```text
B_j={j1,j2,j3,j4},             1<=j<=m,             (2.1)
```

leaving at most three singleton labels.  Over `F_2`, let `V_N` have basis

```text
z, e_(j,1),e_(j,2),e_(j,3)  (1<=j<=m),
```

together with one independent basis vector for every leftover label.  Give
the four labels in `B_j` the columns

```text
c_(j,1)=e_(j,1),
c_(j,2)=e_(j,2),
c_(j,3)=e_(j,3),
c_(j,4)=z+e_(j,1)+e_(j,2)+e_(j,3).                 (2.2)
```

A leftover label receives its own basis column.  For uniform `G in V_N`,
put

```text
X_u=(-1)^(<G,c_u>),             Z=(-1)^(<G,z>).     (2.3)
```

### Lemma 2.1 (complete relation classification)

For a set `A` of distinct labels,

```text
sum_(u in A)c_u=0
```

if and only if `A` is the union of an even number of complete blocks
`B_j`, with no leftover label.

#### Proof

In block `j`, cancellation of the three private `e_(j,i)` coordinates
forces either none of its four columns or all four.  Every selected full
block then contributes one copy of `z`, so an even number of blocks is
necessary and sufficient.  A leftover private coordinate cannot cancel.
QED.

In particular the variables are seven-wise independent.  They therefore
satisfy every proper-cell product law needed at arity six or seven, and
every six- or seven-cell centered correlation is zero.  The model is a
certified depth-indexed cell array; it is deliberately not asserted to
satisfy the literal physical face recursion.

### 2.1 Exact canonical injections

For the Rademacher base, every bounded centered payload is a scalar
multiple of the sign.  Lemma 2.1 therefore gives, for `1<=k<=15`,

```text
U_(N,k):=N^(-k/2)sum_(phi:[k] hookrightarrow [N])
 E product_a X_(phi(a))

 =8! binom(m,2)N^-4,                 k=8,
 =0,                                 k!=8.          (2.4)
```

Consequently

```text
|U_(N,k)|<=8!/32                     (k<=15),
U_(N,8)=O(N^-2).                                    (2.5)
```

The same statement, multiplied by the payload scalars, is the fully
polarized bounded-payload estimate.  Thus the countermodel passes more
than the degree-thirteen window needed at `r=6` and exactly the
degree-fifteen window needed at `r=7`.

### 2.2 Gaussian complete-average moments

Let `S_N=N^(-1/2)sum_uX_u`.  For a map `phi:[k]->[N]`, let `O(phi)` be the
set of labels occurring an odd number of times.  Its contribution is
nonzero precisely when `O(phi)` is empty or is a union of an even number
of blocks.  For `k<=15`, the only nonempty possibility is the union of two
blocks and hence has eight labels.

The maps with `O(phi)=emptyset` are exactly the maps contributing to the
`k`-th moment of a normalized sum of independent Rademacher variables.
After choosing the two exceptional blocks, every extra occurrence beyond
their eight mandatory odd occurrences can be paired.  Hence, for a
constant `C_k` depending only on `k`,

```text
|E S_N^k-E S_(N,iid)^k|
 <=N^(-k/2) C_k binom(m,2)N^((k-8)/2)
 <=C'_kN^-2,                         k<=15.          (2.6)
```

Thus the complete averages have their Gaussian limiting moments through
degree fifteen.  This also proves the joint polarized version because the
centered base space is one-dimensional.

### 2.3 Pair and triple Bessel estimates do not help

For `q=2,3`, two distinct `q`-sets have a nonempty symmetric difference
of size at most six.  Lemma 2.1 shows that the corresponding characters
are orthogonal.  Therefore

```text
||K_(2,N)||=||K_(3,N)||=1.                          (2.7)
```

On the other hand,

```text
product_(u in B_j)X_u=Z                 for every j. (2.8)
```

The unit domain vector `m^(-1/2)sum_j delta_(B_j)` is consequently sent by
`K_(4,N)` to `sqrt(m)Z`.  This proves (0.2).  The coherent component has
only `m=O(N)` vertices inside a domain of order `N^4`; its contribution to
the flat normalized degree-eight statistic is the `O(N^-2)` quantity in
(2.5), while its eigenvalue is `m`.

This is the promised logical countermodel: no combination of the stated
flat canonical-injection estimates, Gaussian moments through `2r+1`, and
pair/triple Bessel bounds can by itself prove a uniform K4 operator norm.

---

## 3. The pair-of-pairs factorization and its type failure

Let

```text
E=binom(W_d,2),
D={{e,f}:e,f in E, e intersect f=emptyset},
F=binom(W_d,4).                                     (3.1)
```

Every `F in F` has three perfect matchings.  The map

```text
P:ell2(F)->ell2(D),
P delta_F=3^(-1/2)sum_(matching {e,f} of F)delta_({e,f})       (3.2)
```

is an isometry, because a disjoint edge pair determines its union.  Define
the same-role multiplication synthesis

```text
M_d delta_({e,f})=Y_eY_f,
Y_e=product_(u in e)J_uh.                           (3.3)
```

All three matchings of `F` have the same physical product, so

```text
M_dP=sqrt(3)K_(4,d),
K_(4,d)=3^(-1/2)M_dP.                               (3.4)
```

This identity does not bound `M_d`.  Formally one can write its last step
as

```text
ell2(E) tensor ell2(E)
  --K_2 tensor K_2--> L2(eta_d) tensor L2(eta_d)
  --same-role multiplication--> L2(eta_d).          (3.5)
```

The first codomain is the `L2` space of two independent copies.  The last
arrow restricts to the diagonal and multiplies in one copy.  Multiplication
is not a bounded map `L2 tensor L2 -> L2`.  Declaring the two factors to be
separate physical roles changes the target type: K4 lives inside one
physical role, and no proper-role marginal licenses their diagonal
identification.

The countermodel certifies the size of this missing arrow.  The three
matchings of each `B_j`, over all `j`, are distinct domain basis vectors
and every one is sent by `M_N` to `Z`.  Therefore

```text
||M_N||^2>=3m,
||K_(2,N)||=1,
||K_(4,N)||^2>=m.                                  (3.6)
```

Thus no lossless pair-of-pairs Bessel factorization is available.  The
only safe factorization is across genuine independent innermost slabs,
which is the subject of the next section.

---

## 4. Independent physical fallback: recursive innermost-slab factorization

This argument does not use R-528's new seven/eight-cell vanishing theorem.
It uses only the literal hierarchy orientation and the already certified
`K_3` bounds.

Group a four-set of persistent words by its **innermost** digit.  These are
the physical proper-product slabs; using newest outer faces here would be
an orientation error.  A sector is described by an occupied slab set
`A subset [r]` and positive loads `(k_a)_(a in A)` with

```text
sum_(a in A)k_a=4.                                  (4.1)
```

Because `|A|<=4<r`, the occupied slabs have product law.  For fixed
`(A,(k_a))`, multiplication across those genuine slabs is a tensor
isometry, and the sector norm is at most

```text
product_(a in A)||K_(k_a,d-1)||.                    (4.2)
```

The `|A|=1` sectors are orthogonal copies of `K_(4,d-1)`.  They are also
orthogonal to every `|A|>=2` sector: the union uses at most five slabs,
which is a proper family at `r=6,7`, and either the singleton slab or a
second occupied slab supplies a centered factor.  This is a physical
factorization; no pseudo-role or diagonal multiplication has been added.

Put

```text
T_(r,d)=||K_(4,d)||,
g_(3,6)^2=2,
g_(3,7)^2=1,
g_(1,r)=g_(2,r)=1.                                  (4.3)
```

For the remaining sectors, Cauchy--Schwarz on their orthogonal domain
sum gives

```text
T_(r,d)<=max(T_(r,d-1),C_r),                        (4.4)

C_r^2
 =binom(r,2)(2g_(3,r)^2+1)
   +3binom(r,3)+binom(r,4).                         (4.5)
```

Indeed, the two-slab compositions are `(3,1),(2,2),(1,3)`, the three-slab
compositions are the three permutations of `(2,1,1)`, and the four-slab
composition is `(1,1,1,1)`.  Therefore

```text
C_6^2=15(5)+3(20)+15=150,
C_7^2=21(3)+3(35)+35=203.                           (4.6)
```

The depth-zero domain is empty and the first nonempty diagonal maps are
isometries, so (4.4) proves (0.3).  This supplies a completely independent
uniform fallback at both endpoints.

---

## 5. Audit of the sharper R-528 argument

### 5.1 Low-cardinality rerooting

For `r>=4`, R-528 claims that a centered correlation on `k` distinct
persistent cells vanishes when

```text
r<k<=2r-3.                                          (5.1)
```

The induction is sound.  Group the cells by innermost digit and let `q`
be the number of occupied physical slabs.

* If `q<r`, proper-slab productness applies.  For `q=1`, delete the common
  digit and recurse.  For `q>=2`, some occupied slab has load in
  `[1,r-1]`; its internal centered correlation vanishes by the subcritical
  product law.
* If `q=r`, the load profile has a singleton target slab because `k<2r`.
  It also has a remote slab of load `s>=2`, and

  ```text
  2<=s<=k-(r-1)<=r-2.                              (5.2)
  ```

  One useful implicit point in R-528 is that **every** slab load is at
  most `r-2` by the same inequality.  Hence every slab product is centered,
  so the complete-slab correlation is legitimately paired through the
  pure-top target cochannel.  If the singleton target is `J_vf`, the exact
  forward identity puts its response in

  ```text
  tensor_(b!=a)J_vH_0.                              (5.3)
  ```

  The heavy remote slab product is orthogonal to `J_vH_0`: testing it by
  `J_vg` uses at most `s+1<=r-1` cells when `v` is new, and at most `s<r`
  cells with another centered factor when `v` is already present.  Thus
  its tensor pairing with (5.3) is zero.

No outer-face independence, moving target, or interchange of row limits is
used.  At the first endpoint `k=2r-2`, the heavy load can be `r-1`, so the
last orthogonality test can contain exactly one axis line; the proof stops
at the correct place.

In particular,

```text
r=6: all centered seven- and eight-cell correlations vanish;
r=7: all centered eight-cell correlations vanish.  (5.4)
```

### 5.2 Exact Gram support at r=6

For two distinct four-sets `F,G`, put `s=|F intersect G|` and expand the
product of the two payloads at every shared cell into scalar plus centered
parts.

* `s=3`: the five-cell union has a centered symmetric-difference factor,
  so the entry is zero.
* `s=2`: only the term with both shared products centered can survive.  It
  has six centered cells and is zero unless `F union G` is one six-point
  axis line.
* `s=1`: the scalar shared part can survive only when the six cells in
  `F triangle G` are one axis line; the centered shared part has seven
  cells and vanishes by (5.4).
* `s=0`: the eight-cell correlation vanishes by (5.4).

On one six-point line, the first case has fifteen four-set vertices and
degree

```text
binom(4,2)=6.                                       (5.5)
```

In the second case, `F={z} union A` with `A` a three-subset of a unique
six-line and `z` outside the line; its only neighbour is
`{z} union (L\A)`.  These are matching components.  A four-set cannot lie
on two axis lines, cannot contain triples from two distinct axis lines,
and cannot be in both component types.  Hence the maximum off-diagonal
Gram degree is exactly six.

### 5.3 Exact Gram support at r=7

The `s=3,2` entries vanish subcritically.  For `s=1`, the scalar shared
part leaves six cells and vanishes, while the seven-cell centered term can
survive only when `F union G` is one axis line.  The disjoint eight-cell
entry vanishes by (5.4).  On a fixed seven-line, a four-set chooses its
unique shared point in four ways and the other set is then forced to use
the complementary three points.  The off-diagonal degree is four.

### 5.4 Polarized block Schur bound

For each four-set, the polarized cell-product map is an isometry because
four cells are subcritical.  Every allowed off-diagonal operator block is
therefore a contraction `K_F^*K_G`; every forbidden block is exactly zero
by the arbitrary-payload arguments above.  The block Schur test gives

```text
||K_(4,d)^*K_(4,d)||<=1+6=7       at r=6,
||K_(4,d)^*K_(4,d)||<=1+4=5       at r=7.            (5.6)
```

The incidence script independently returns `(15,6)`, matching degree one
for the external-point components, and `(35,4)` at `r=7`.  Thus (0.4) is
valid in both scalar and polarized form.  It uses no degree-fourteen or
degree-sixteen moment statement, so there is no circular use of the
endpoint being proved.

---

## 6. Registered conclusion

The degree-`(2r+1)` canonical-injection/Bessel window alone is logically
insufficient for K4 synthesis: the explicit common-block character array
passes all such flat tests through degree fifteen while its K4 norm grows
like `sqrt(N)`.  The exact pair-of-pairs identity exposes the missing map
as unbounded same-role multiplication.  In the literal physical hierarchy,
innermost-slab recursion supplies the independent coarse bounds (0.3), and
the audited low-cardinality rerooting/Gram argument supplies the sharp
uniform bounds (0.4).  The K4 input required at `r=7` and `r=6` is therefore
certified, with physical typing preserved.
