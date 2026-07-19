# R-541: the exact low-weight support boundary, line-current stresses, and the failure of all-load polynomial synthesis

## 0. Scope and outcome

Fix an arity-`r` marked proper-product hierarchy, `r>=4`, and put

```text
W_d=[r]^d.
```

All cell payloads below are bounded and centered, and different cells may
carry different payloads.  This note continues R-528 and R-537.  It has
four conclusions.

1. The centered-support classification extends one weight farther.  If
   `|U|=2r-1` and the correlation on `U` is nonzero, then `U` is the union
   of two coordinate-axis lines meeting in one cell.  In contrast to the
   `2r-2` theorem, the intersection cell is retained.
2. At weight `2r` there is an exact new boundary.  Away from an all-slab
   load `(2,...,2)`, the same recursion gives two disjoint axis lines.  The
   load `(2,...,2)` is a full residual `r`-linear coefficient and is not
   controlled by the singleton common-word identity.
3. The residual boundary is genuine for the certified static identities.
   An all-depth strictly positive pair-bundle hierarchy, and independently
   a finite one-time-pad model, have nonzero `(2,...,2)` correlations on
   supports which need not belong to the span of axis lines.  Both preserve
   proper slab marginals, subcritical cell productness, the exact `r`-cell
   axis dichotomy, and the singleton common-word cochannel.  The all-depth
   model also exhibits an exponentially supported but uniformly bounded
   polarized Gram block.
4. A polynomial synthesis theorem for every fixed load is false at the
   static-hierarchy level.  R-535 and R-537 cover the maximal possible
   range: loads `ell<=r-2` cost `O_r(1)`, load `r-1` costs
   `Theta_r(sqrt(d))`, while hard tensor parity gives, for every fixed
   `ell>=r`,

   ```text
   ||K_(ell,d)||^2 >= d r^(d-1)-(ell-r)d.             (0.1)
   ```

The pair-bundle and parity models are exact abstract hierarchy stresses;
they are not asserted to be off-diagonal limits of one mixing
`Z`-automorphism.  Thus (0.1) identifies the point at which an
origin-specific input becomes indispensable.

---

## 1. Correlation and common-word support classes

Let `J_u:H_0->L2_0(eta_d)` be the persistent-cell embeddings.  Define
`C_d` to be the collection of finite nonempty sets `U subset W_d` for
which some bounded centered payloads `(f_u)` have

```text
int product_(u in U) J_u f_u !=0.                    (1.1)
```

We also put the empty set in `C_d`, representing the nonzero scalar one.
For `v in W_d`, let `P_d(v)` be the collection of finite sets `V subset
W_d` for which some bounded centered payloads satisfy

```text
J_v^* product_(u in V)J_u f_u !=0 in H_0.            (1.2)
```

The following implication will be used repeatedly:

```text
V in P_d(v), v notin V  => V union {v} in C_d;

V in P_d(v), v in V
 => V in C_d or V setminus {v} in C_d.              (1.3)
```

Indeed, choose a bounded centered test `g` having nonzero pairing with
(1.2).  If `v notin V`, that pairing is a centered correlation on
`V union {v}`.  If `v in V`, decompose
`conjugate(g)f_v` into its scalar mean and centered part.  If their sum is
nonzero, at least one of the two resulting correlations is nonzero.

The already certified support ledger is

```text
C_d(k)=empty,                    1<=k<r;
C_d(r)=coordinate-axis lines;
C_d(k)=empty,                    r<k<=2r-3;
C_d(2r-2)=two-line crosses L triangle L'.           (1.4)
```

Here and below an equality for `C_d(k)` is a necessary support
classification, not a claim that every listed arbitrary-payload
correlation is nonzero.

---

## 2. The exact innermost-slab grammar

Write a positive-depth word as `(a,v)`, where `a in [r]` is its
innermost slab digit and `v in W_(d-1)`.  For `U subset W_d`, write `U_a`
for its suffix support in slab `a`, and let

```text
q=|{a:U_a is nonempty}|.                             (2.1)
```

### Theorem 2.1 (universal recursive grammar)

For every fixed bounded centered payload assignment with nonzero
correlation, exactly the following rules are licensed.

1. If `q=1`, deleting the common slab digit leaves a nonzero correlation
   at depth `d-1`.
2. If `2<=q<r`, proper-product slab marginals factor the correlation, and
   every occupied suffix support `U_a` has a nonzero centered correlation
   at depth `d-1`.
3. If `q=r` and a target slab `a` is a singleton `U_a={v}`, then for every
   remote slab `b!=a`,

   ```text
   U_b in P_(d-1)(v).                                (2.2)
   ```

4. If `q=r` and no slab is a singleton, the certified singleton
   cochannel gives no support reduction.  This is a full residual node.

Rules 1--4 are a necessary recursive grammar.  Rule 2 is also an exact
support-class equivalence after allowing the payloads in different slabs
to be chosen separately.  Rule 3 is necessary, not sufficient: the
nonzero projections in (2.2) must still have a compatible pairing with
the base top cochannel.

#### Proof

For `q<r`, the occupied slabs have product law.  Their correlation is the
product of the within-slab correlations.  This gives Rules 1--2, including
the stated converse for support classes.

For `q=r`, reroot at a singleton target `J_vf`.  The forward identity is

```text
C_(a,d-1)J_vf
 =J_v^(tensor(r-1)) C_(a,0)f
 in tensor_(b!=a)J_vH_0.                            (2.3)
```

The remote product is a pure tensor over the other slabs.  A nonzero
pairing with (2.3) is impossible if any one remote factor has zero
projection onto `J_vH_0`; hence (2.2).  With no singleton there is no
legal use of (2.3) on a product target.  QED.

The last clause is not merely a matter of terminology.  A general
proper-product `r`-joining may have a top multilinear coefficient on the
orthogonal residual space generated by two-cell products.  Positivity and
proper marginals alone do not identify that coefficient with a
common-word diagonal.

---

## 3. Projection ledger and the weight `2r-1` theorem

Combining (1.3) with (1.4) gives a complete short projection ledger.

### Lemma 3.1 (short common-word projections)

Let `V` have `s` distinct cells.  A nonzero projection in (1.2) is
possible only in the following cases:

```text
s=1:       V={v};

s=r-1:     v notin V and V union {v} is an axis line;

s=r:       v in V and V is an axis line.            (3.1)
```

For `2<=s<=r-2` the projection is zero.  If `r>=5`, the next case is

```text
s=r+1:     v in V and V setminus {v} is an axis line. (3.2)
```

These are necessary alternatives.

#### Proof

For `s=1` and `2<=s<=r-2`, this is R-528 Lemma 1.1.  Alternatively it
follows directly from (1.3) and subcritical productness.  At `s=r-1`,
(1.3) leaves only the augmented `r`-cell support, which by (1.4) must be
an axis line.  At `s=r`, the augmented support has forbidden size `r+1`,
so `v` must belong to `V`; removing it is subcritical, and the remaining
alternative says that `V` is an axis line.  For `s=r+1` and `r>=5`, an
augmentation has size `r+2<=2r-3` and is zero; the support of size `r+1`
is also zero, leaving only an `r`-cell axis after removal of `v`.  QED.

### Theorem 3.2 (the retained-center two-line endpoint)

Let `r>=4` and let `U subset W_d` have `2r-1` distinct cells.  If a
bounded centered correlation on `U` is nonzero, there are two coordinate-
axis lines `L,L'` in distinct directions with one common cell such that

```text
U=L union L'.                                        (3.3)
```

#### Proof

Induct on `d`.  If `q<r`, Rule 1 recurses when `q=1`.  If `q>=2`, Rule 2
would require at least two nonzero centered suffix supports.  Every such
support has at least `r` cells by (1.4), contradicting `|U|=2r-1`.

Let `q=r`.  Since `2r-1<2r`, there is a singleton slab; reroot there and
write its suffix as `v`.  Every remote load is at most `r`.  By Lemma 3.1
each remote load is `1`, `r-1`, or `r`.  Let `h` and `t` be the numbers of
loads `r-1` and `r`.  Starting from `r-1` remote singletons, the total
remote load identity is

```text
(r-1)+h(r-2)+t(r-1)=2r-2,
h(r-2)+t(r-1)=r-1.                                  (3.4)
```

For `r>=4`, the unique nonnegative solution is `(h,t)=(0,1)`.  All remote
singletons have suffix `v`; the unique heavy slab is an inner axis line
which contains `v`.  The singleton cells and the shared heavy cell form
the outer axis line, while the heavy support forms the inner line.  Their
directions differ and their only intersection is the heavy cell with
suffix `v`.  This proves (3.3) and closes the induction.  QED.

The retained center is genuinely possible.  In the hard tensor parity
hierarchy over `F_p`, `p>2`, add two intersecting line characters with the
same nonzero label `alpha` and choose `2alpha!=0`.  The intersection label
is `2alpha`, not zero, so all `2r-1` cells carry nontrivial centered
characters and their product has expectation one.

---

## 4. What can and cannot be said at weight `2r`

Assume `r>=5` and `|U|=2r`.  The same induction gives the following exact
dichotomy.

### Proposition 4.1 (first residual boundary)

If no recursive level of `U` has all `r` slab loads equal to two, then a
nonzero correlation forces

```text
U=L disjoint_union L'                               (4.1)
```

for two disjoint coordinate-axis lines.  Otherwise the recursion stops at
a full residual node with load profile

```text
(2,2,...,2).                                        (4.2)
```

#### Proof

When `q<r`, Rule 2 and the minimum nonzero weight `r` show that either
`q=1` and one recurses, or exactly two occupied slabs have weight `r`.
Each is an axis line, giving two disjoint lifted lines.

Suppose `q=r` and there is a singleton target.  Every remote load is at
most `r+1`, so Lemma 3.1 applies.  If `h,t,u` count remote loads
`r-1,r,r+1`, respectively, then

```text
h(r-2)+t(r-1)+ur=r.                                 (4.3)
```

For `r>=5` its only nonnegative solution is `(h,t,u)=(0,0,1)`.  The
unique heavy suffix contains `v` and, after removing `v`, is an axis line
which does not contain `v`.  Thus the common-`v` outer line and this inner
line are disjoint.  If there is no singleton, positivity and total weight
force every load to be two, which is precisely (4.2).  QED.

At `r=4`, Lemma 3.1 has an additional `s=r+1` alternative coming from the
`2r-2` cross, so Proposition 4.1 is deliberately stated only for `r>=5`.

The proposition explains why a universal ``finite axis-line tree'' claim
does not follow by continuing the R-537 induction.  The obstruction is the
concrete multilinear form

```text
Delta_top(P_0,...,P_(r-1)),                          (4.4)
```

where every `P_a` is a centered two-cell product orthogonal to every
one-cell common-word subspace.  Equation (2.3) says nothing about (4.4).

---

## 5. An all-depth strictly positive pair-bundle hierarchy

This section realizes the residual node simultaneously at every depth
without changing the one-cell identities.  The construction preallocates
all randomness on one standard cell space.

Let

```text
Omega_cell=F_2 times {+1,-1}^N.                      (5.1)
```

The first coordinate will carry hard tensor parity.  The countably many
sign coordinates are fresh channels.  At level `d`, only channels with
indices below `d` have been used in tilts; all later channels remain iid
fair signs across all cells and independent of the used sigma-field.

Let `H_d` be Haar measure on the binary hard tensor-parity array on
`W_d`.  We construct measures `Q_d` on the sign-channel arrays and put

```text
eta_d=H_d tensor Q_d.                                (5.2)
```

Start with product signs at depth zero.  The step from `Q_d` to
`Q_(d+1)` is trivial when `d=0`.  For `d>=1`, enumerate
`W_d={w_1,...,w_N}`, `N=r^d`, and on the fresh channel `d` write its iid
signs in slab `a` as

```text
Y_a=(Y_(a,w))_(w in W_d).                            (5.3)
```

Choose real coefficients, all nonzero, with

```text
c_(ij)=2^(-i-j-2),               1<=i<j<=N,
sum_(i<j)|c_(ij)|<1/2,                              (5.4)

psi_d(Y)=sum_(i<j)c_(ij)Y_(w_i)Y_(w_j).              (5.5)
```

Under `Q_d`, this fresh channel is iid, and therefore

```text
E psi_d=0,
E(psi_d | complete cell at w)=0       for every w,
||psi_d||_infinity<1/2.                              (5.6)
```

Fix `0<delta<=1` and define `Q_(d+1)` relative to `Q_d^(tensor r)` by

```text
dQ_(d+1)/d(Q_d^(tensor r))
 =1+delta product_(a=0)^(r-1)psi_d(Y_a).             (5.7)
```

The density lies between `1-2^(-r)` and `1+2^(-r)`, and its integral is
one.  Future preallocated channels are not present in (5.7), so they remain
iid and can be used at later steps.  Hence (5.2)--(5.7) define one
projectively recursive hierarchy on the fixed standard alphabet
`Omega_cell`; no growing alphabet or post-hoc enlargement is hidden.

### Theorem 5.1 (all-depth residual stress)

For every depth, the hierarchy `(eta_d)` has the following properties.

1. Every proper family of newest slabs has product law with marginal
   `eta_d`.
2. Every family of fewer than `r` persistent cells has product law.
3. Every non-axis family of exactly `r` persistent cells has product law.
4. The one-cell forward common-word cochannel identity, in every target
   orientation, and its Hilbert-space adjoint are exactly those of the
   hard tensor-parity hierarchy tensored with the iid base sign channel.
5. For every choice of distinct pairs

   ```text
   e_a={u_a,v_a} subset W_d,             a in [r],  (5.8)
   ```

   the `2r` fresh centered signs have correlation

   ```text
   E_(Q_(d+1)) product_a
      Y_(a,u_a)Y_(a,v_a)
    =delta product_a c_(u_a v_a) !=0.               (5.9)
   ```

   This support is inclusion-minimal within the fresh channel.

#### Proof

If any slab is integrated out of (5.7), its factor has mean zero and the
tilt disappears.  This proves proper slab marginals and also shows that
each slab still has law `Q_d`.

For fewer than `r` selected cells, some newest slab is empty.  The tilt
again integrates to zero, while the reference product has the desired
cell law by induction.  For exactly `r` cells, the cases with fewer than
`r` occupied slabs reduce by proper-slab factorization and induction.  If
all `r` slabs are occupied, there is exactly one selected cell in each
slab.  In the tilt term, (5.6) annihilates the factor in every slab, even
when the cell payload depends on all of its preallocated channels.  Thus
the `Q` component creates no `r`-cell defect.  The independent `H`
component has precisely the hard-parity axis-line dichotomy, proving
items 1--3 for `eta`.  Expanding arbitrary cell tests into scalar plus
centered parts upgrades the full-centered statement to product law because
all proper cell subsets are already product.

For the cochannel assertion, first take bounded tensor-product tests in
the target and remote slabs.  Every term which uses the `Q` tilt contains,
on a target or remote role occupied by a single persistent cell, a factor

```text
E(psi_d | complete cell at w)=0.                    (5.10)
```

It vanishes.  What remains is the product `Q` law, so the target sign
coordinate is averaged out and the hard-parity common-word cochannel acts
on the first cell coordinate.  This is exactly the base cell cochannel
embedded at the common word.  Density of bounded tensor tests proves the
operator identity.  The construction and (5.10) are symmetric in the
target role; applying the same identity in every orientation and then
Hilbert-space duality gives the adjoint identity as well.

For (5.9), the product-reference term is zero.  In slab `a`, Walsh
orthogonality gives

```text
E[Y_(u_a)Y_(v_a)psi_d(Y)]=c_(u_a v_a).              (5.11)
```

The tilt factors over the slabs, proving (5.9).  More generally, a fresh-
channel Walsh coefficient of the tilt is nonzero only when every slab
contributes exactly one of the two-element supports occurring in (5.5).
Deleting any one cell therefore kills the coefficient.  QED.

### 5.1 A noncollinear minimal bundle

For `d>=3`, the code

```text
{(p,s,p+s mod r):p,s in [r]} subset W_3             (5.12)
```

has Hamming distance at least two and contains `r^2>=2r` words.  Choose
`2r` of them as the suffixes in (5.8), and append fixed digits if `d>3`.
No two resulting full cells lie on one coordinate-axis line.  Nevertheless
(5.9) is nonzero.  Thus even inclusion-minimal residual supports need not
be assembled from visible adjacent axis-line arms.

### 5.2 Exponential Gram support with bounded operator norm

Let `E_d=span{Y_w:w in W_d}` in one fresh slab and let

```text
A_(u,v)=E[Y_u psi_d(Y)Y_v].                          (5.13)
```

Then `A_(u,u)=0`, `A_(u,v)=c_(uv)` for `u!=v`, and, if
`U:ell_2(W_d)->L2` sends `delta_u` to `Y_u`,

```text
A=U^*M_(psi_d)U,
||A||<=||psi_d||_infinity<1/2.                      (5.14)
```

Consider the polarized `r`-role block indexed by
`mathbf u=(u_0,...,u_(r-1))`, whose image is
`product_aY_(a,u_a)`.  Its exact Gram matrix under `Q_(d+1)` is

```text
G=I+delta A^(tensor r).                              (5.15)
```

Indeed, the product part gives the identity and the tilt gives the tensor
product of (5.13).  Since every off-diagonal `c_(uv)` is nonzero, each row
has exactly `(r^d-1)^r` off-diagonal candidates.  Yet

```text
||G||<=1+delta||A||^r<1+delta 2^(-r),               (5.16)
```

uniformly in depth.  Hence absolute Gram-support degree becomes
exponential at the residual boundary even when the true polarized
operator norm remains bounded.  This is a second reason, independent of
the hard-parity clique in Section 8, that an untyped Schur support count is
not the correct continuation mechanism.

---

## 6. A finite one-time-pad realization of the same residual node

The loss in Proposition 4.1 is realizable without disturbing any of the
support facts used before it.  Work over a finite abelian group `G` and
fix a nontrivial character `chi`.  At depth two index cells by `(a,v) in
[r]^2`.  Choose an arbitrary pair

```text
P_a={v_a,w_a} subset [r]                            (6.1)
```

in every outer slab.

Take `(Z_0,...,Z_(r-1))` uniformly on

```text
Z_0+...+Z_(r-1)=0.                                  (6.2)
```

Independently choose uniform pads `R_a`.  Define the share coordinate in
slab `a` by

```text
S_(a,v_a)=R_a,
S_(a,w_a)=R_a+Z_a,                                  (6.3)
```

and fill all other `S_(a,v)` with independent uniform group elements.
Independently, let `Y_(a,v)` be the ordinary hard tensor-parity array: its
sum on every row and column is zero.  The persistent cell is

```text
X_(a,v)=(Y_(a,v),S_(a,v)).                          (6.4)
```

### Proposition 6.1 (finite pair-bundle stress)

The array (6.4) has all of the following properties.

1. Every family of fewer than `r` cells has product law.
2. Its `r` outer slabs have proper-product marginal law, and every slab has
   the same law: one parity line in `Y` times `r` iid `S`-coordinates.
3. A centered correlation on exactly `r` cells vanishes unless the cells
   form a row or a column.
4. The singleton target cochannel is exactly the common-word cochannel of
   the base parity joining (tensored with the iid `S` coordinate).
5. The `2r` centered payloads

   ```text
   chi^(-1)(S_(a,v_a)), chi(S_(a,w_a)),   a in [r], (6.5)
   ```

   have joint product one.

Consequently the full residual profile `(2,...,2)` can be nonzero for
arbitrary pair locations `P_a`.

#### Proof

Any proper subset of the `Z_a` is iid uniform.  Conditional on one `Z_a`,
the pair in (6.3) is a one-time-pad encoding; unconditionally its two
entries are iid uniform.  Thus any collection involving fewer than all
`r` bundles has product law after integrating the independent pads.  This
proves items 1--2 for `S`; the independent hard-parity `Y` array has the
same proper-marginal properties.

To detect the `Z`-relation one needs both designated cells in every one of
the `r` slabs, hence at least `2r` cells.  Therefore at exactly `r` cells
the share coordinate creates no new correlation.  The `Y` coordinate has
the standard exact axis-line dichotomy, proving item 3.

For item 4, a single share cell is jointly independent of all remote slab
arrays.  This is immediate for an unused filler; for `R_a` or `R_a+Z_a`
it follows because the uniform pad remains independent even after the
remote arrays reveal `Z_a` through (6.2).  Hence conditioning on one target
cell removes the `S` argument by averaging.  The independent `Y`
coordinate then gives precisely the standard common-word response, for
every bounded target function, not only for characters.

Finally (6.3) and (6.2) give

```text
product_a chi(S_(a,w_a)-S_(a,v_a))
 =chi(sum_a Z_a)=1,                                 (6.6)
```

which is item 5.  All factors in (6.5) are centered.  QED.

For a concrete non-line support take `r=6` and

```text
P_a={a,a+1 mod 6}.                                  (6.7)
```

This set has two cells in every row and every column.  It is not a union
of two axis lines.  More strongly, it is not in the binary span of rows
and columns: the rectangle on rows `0,1` and columns `0,1` contains three
selected cells, whereas every row/column sum has even parity on every
`2 x 2` rectangle.

This construction is finite and purely measure theoretic.  No one-`T`
off-diagonal provenance is claimed.

---

## 7. Labelled line currents and tree/cycle weights

The hard parity hierarchy supplies the exact line-tree and line-cycle
stress requested in this route.  Over `F_p`, let

```text
D_(r,d)^(p)=span{1_L:L is a coordinate-axis line in [r]^d}. (7.1)
```

Haar measure on the tensor zero-line-sum code has character expectation
one exactly on `D_(r,d)^(p)`.  Its dimension is

```text
dim D_(r,d)^(p)=r^d-(r-1)^d,                         (7.2)
```

because its orthogonal complement is the `d`-fold tensor power of the
`(r-1)`-dimensional zero-sum subspace.  Its minimum nonzero support weight
is `r`.

Choose distinct lines with nonzero labels `alpha_L`.  At a cell `x`, put

```text
s_x=sum_(L contains x)alpha_L.                       (7.3)
```

The corresponding character support is exactly `{x:s_x!=0}`.  If `t`
lines are used and `I` is the set of cells lying on at least two selected
lines, then

```text
|supp s|
 =tr-sum_(x in I)# {L:x in L}
    +# {x in I:s_x!=0}.                              (7.4)
```

Thus, for a simple line-intersection forest with `t` vertices and `c`
components, cancellation at every one of its `t-c` intersections gives

```text
t(r-2)+2c,                                          (7.5)
```

while retaining every intersection gives `t(r-1)+c`.  A simple cycle of
`t` lines with cancellation at all `t` intersections has weight
`t(r-2)`; the first coordinate example is the four-line rectangle of
weight `4(r-2)`.  Triple concurrency and higher intersections are governed
by the exact formula (7.4), rather than by an unlabelled graph.

This labelled-current description is exact for parity characters.  It is
not a universal support classification: Theorem 5.1 and Proposition 6.1
produce supports outside (7.1).  In particular, replacing labels by unlabelled
symmetric differences loses the real `2r-1` possibility over odd
characteristic.

The exact script `verify_r541_dual_supports.py` row-reduces (7.1),
enumerates every codeword in the listed small cases, and verifies the
two-line and pair-bundle witnesses.  Its first nonzero weight spectra are:

```text
field   (r,d)    rank     first nonzero weights

F_2     (4,2)      7      4,6,8,10,12,16
F_2     (6,2)     11      6,10,12,14,16,18,...
F_2     (3,3)     19      3,4,5,6,7,8,...
F_3     (4,2)      7      4,6,7,8,9,10,...
F_3     (6,2)     11      6,10,11,12,14,15,...       (7.6)
```

For two intersecting lines the checked weights are `2r-2` with opposite
labels and `2r-1` with equal noncancelling labels; two disjoint parallel
lines have weight `2r`.

---

## 8. The sharp synthesis threshold

For an `ell`-set `F`, let

```text
K_(ell,d)delta_F=product_(u in F)X_u                 (8.1)
```

in the binary hard-parity hierarchy, where the cell signs `X_u` are
centered and have unit modulus.  Every coordinate-axis line satisfies

```text
product_(u in L)X_u=1.                              (8.2)
```

Fix `ell>=r` and a set `A` of `ell-r` cells.  Let `L` range over all axis
lines disjoint from `A`.  There are at least

```text
M=d r^(d-1)-|A|d                                    (8.3)
```

such lines, because exactly `d` axis lines pass through each cell.  The
supports `A union L` are distinct and

```text
K_(ell,d)delta_(A union L)=product_(u in A)X_u       (8.4)
```

for every one of them.  Hence their Gram block is the `M x M` all-ones
matrix.  Applying `K_(ell,d)` to their normalized sum proves (0.1).

Combining this with R-535, R-537, and R-538 gives the exact static
depth-growth trichotomy

```text
ell<=r-2:       ||K_(ell,d)||=O_(r,ell)(1);
ell=r-1:        ||K_(ell,d)||=Theta_r(sqrt(d));
ell>=r:         ||K_(ell,d)|| is at least exponential in d
                in the hard parity hierarchy.       (8.5)
```

Thus no recursive axis-tree count can prove a polynomial bound for every
fixed load under the currently certified identities.  For `ell>=r`, even
one axis-line component can have nonzero scalar product and can be placed
in exponentially many translated positions; the resulting Gram clique,
not merely a loose incidence count, is exponential.

---

## 9. Quantifier and endpoint audit

1. Theorems 2.1 and 3.2 use the actual bounded payloads of the alleged
   nonzero correlation.  No equal-sign polarization is used.
2. Rule 2 factors only `q<r` proper slab marginals.  It never factors all
   `r` slabs.
3. The common word `v` is forced by the singleton target before any remote
   projection is taken.  No target-dependent suffix is substituted.
4. In Theorem 3.2 every remote load is at most `r`, and equation (3.4) has
   the unique solution stated.  Negative times and hierarchy chronology
   do not enter this finite physical support lemma.
5. Proposition 4.1 is restricted to `r>=5`; the `r=4` projection exception
   is not suppressed.
6. Theorem 5.1 and Proposition 6.1 distinguish necessary physical support
   identities from parity-code values.  Neither stress is promoted to a
   one-generator off-diagonal joining.
7. In Theorem 5.1 every tilt uses a previously unused channel.  Thus (5.6)
   is evaluated under an actual iid field, and the same standard cell
   alphabet supports all depths.  Positivity follows from
   `|delta product_a psi_d|<2^(-r)`.
8. Formula (5.15) is an exact Gram identity, not a support majorant.  Its
   exponentially many nonzero entries coexist with `||A||<1/2`; no reverse
   Schur inference is made.
9. The lower bound (0.1) uses actual identical Gram images, so it cannot be
   repaired by a sharper Schur count or by cancellation.

Status: completed/registered and independently accepted in R-545.  No
unrestricted multiple-mixing or higher-moment conclusion is claimed.
