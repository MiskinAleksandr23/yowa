# R-545: independent audit of the `2r-1`, `2r`, and synthesis boundary in R-541

## 0. Verdict and exact scope

The low-weight support theorems in the current R-541 report are correct.
Under precisely the four static hierarchy inputs used in R-528/R-537, and
for arbitrary bounded centered payloads, the following necessary statements
hold:

```text
weight 2r-1, r>=4:  the support is L union L', where L,L' meet;

weight 2r, r>=5:    either the recursion terminates in two disjoint
                    axis lines, or at some active digit every one of
                    the r slabs has load two.
```

At the second endpoint the `(2,...,2)` node is a residual node, not an
axis-line classification.  R-541's one-time-pad model genuinely realizes
that node while retaining all of the listed static identities.  The raw
synthesis lower bound is also correct, in the stronger form

```text
||K_(ell,d)||^2 >= d r^(d-1)-(ell-r)d,       ell>=r,              (0.1)
```

for the hard-parity hierarchy and fixed `ell` (the right side is useful
once it is positive).  Thus polynomial depth growth fails at every raw
load `ell>=r`.

This audit also independently reconstructs the stronger centered
dense-Gram statement now recorded in R-541, the registry, and R-543.  The
statement is correct as a separate abstract-hierarchy stress: a mean-zero
compression has exact Gram matrix

```text
G=I+delta A^(tensor r),       ||A||<=1/2,                         (0.2)
```

with `(r^d-1)^r` nonzero off-diagonal entries in every row and nevertheless
`||G||<=1+delta 2^(-r)`.  The distinction is essential: the raw scalar
axis-line clique has exponentially large norm, whereas a scalar-free dense
support need not.

Nothing in this audit gives a new moment window or an unrestricted
multiple-mixing theorem.  Both residual stresses are static probability
hierarchies, not off-diagonal limits of one mixing automorphism.

---

## 1. Hypotheses and payload quantifiers

Write `W_d=[r]^d`, let `J_u:H_0->L2_0(eta_d)` be the persistent-cell
embedding, and assume only:

1. every family of fewer than `r` distinct cells has product law;
2. every proper family of newest slabs has product law;
3. the singleton top cochannel has the common-word range

   ```text
   C_(a,d)J_v=J_v^(tensor(r-1))C_(a,0);
   ```

4. a centered correlation on exactly `r` distinct cells vanishes unless
   the cells are one coordinate-axis line.

R-528 supplies vanishing for `r<k<=2r-3`, and R-537 supplies the necessary
support `L triangle L'` at `k=2r-2`.  Each input is in the arbitrary
bounded-payload form.  No step below replaces the payloads by a common
sign.

For a finite cell set `V` and `v in W_d`, define

```text
P_v(V)=J_v^* product_(u in V)J_u f_u.                           (1.1)
```

If `P_v(V)!=0`, choose a bounded centered test `g` with nonzero pairing.
When `v notin V`, the pairing is a centered correlation on
`V union {v}`.  When `v in V`, split `conjugate(g)f_v` into its scalar and
centered parts; at least one of the resulting correlations on `V\{v}` or
`V` is nonzero.  This gives, without a sign assumption,

```text
|V|=1:       V={v};
|V|=r-1:     v notin V and V union {v} is a line;
|V|=r:       v in V and V is a line;                            (1.2)
```

and zero projection for `2<=|V|<=r-2`.  If `r>=5`, it also gives

```text
|V|=r+1:     v in V and V\{v} is a line not containing v.       (1.3)
```

Indeed, an augmentation in (1.3) has forbidden size `r+2<=2r-3`, and
the unaugmented size `r+1` is forbidden as well.  At `r=4` the augmented
size is `2r-2`, so there is an extra cross possibility; this is exactly
why the weight-`2r` statement starts at `r=5`.

---

## 2. Independent reconstruction at weight `2r-1`

Let `U subset W_d`, `|U|=2r-1`, carry a nonzero centered correlation.
Induct on `d`, grouping by the newest digit, and let `q` be the number of
occupied slabs.

If `q=1`, delete the constant digit and recurse.  If `2<=q<r`, proper-slab
factorization forces every occupied section to have a nonzero centered
correlation.  Such a section has at least `r` cells, so two sections would
require at least `2r` cells.  Hence this case is impossible.

If `q=r`, some slab is a singleton.  Reroot there, write its suffix as
`v`, and use the common-word identity.  A nonzero pairing requires every
remote slab product to have nonzero projection onto `J_vH_0`.  Every
remote load is at most

```text
(2r-1)-1-(r-2)=r,                                     (2.1)
```

so (1.2) applies.  Relative to `r-1` remote singleton loads, let `h` count
loads `r-1` and `t` count loads `r`.  The excess equation is

```text
h(r-2)+t(r-1)=r-1.                                    (2.2)
```

For `r>=4`, its unique nonnegative solution is `(h,t)=(0,1)`: if `h>=1`,
then `h=1` leaves the impossible remainder one, while `h>=2` is already
too large; hence `h=0,t=1`.

All light remote slabs therefore contain the common suffix `v`, and the
unique heavy slab is a complete inner line containing `v`.  The target,
the light cells, and the retained `(heavy,v)` cell form the newest-direction
outer line.  The heavy section is the inner line.  They meet exactly at
`(heavy,v)`, which belongs to `U`.  Consequently

```text
U=L union L',                    |U|=2r-1.                         (2.3)
```

The intersection is retained.  It would be deleted only if one imposed a
single binary character label, which is not licensed for arbitrary
payloads.

### 2.1 Realization beyond a parity-sign convention

There are two independent realizations.

* With two independent binary hard-parity channels `A,B`, put `A_u` on
  `L\{x}`, `B_u` on `L'\{x}`, and `A_xB_x` at the intersection.  Each
  payload is centered and the full product is the product of the two line
  constraints, hence one.
* Over `F_3`, take the character model dual to the line-incidence code.
  Adding two intersecting line characters with the same label gives label
  `2` at the intersection, so all `2r-1` cells remain in the support.
  Opposite labels cancel there and give `2r-2`.  The exact enumeration at
  `r=5,6,d=2` confirms minimum nonzero support `r` and these two weights.

The second witness is genuinely non-binary.  Although it is naturally
written with complex characters, expansion into real and imaginary parts
shows by multilinearity that at least one assignment of real bounded
centered payloads has the same nonzero correlation.

---

## 3. Independent reconstruction at weight `2r`

Let `r>=5`, `|U|=2r`, and recursively delete every digit constant on the
support.

If at the first active digit `2<=q<r`, proper-slab factorization and the
minimum nonzero load `r` force exactly two occupied slabs, both of load
`r`.  The exact `r`-cell theorem makes both sections axis lines.  Their
lifts lie in different slabs and are disjoint.

If `q=r` and there is no singleton, all loads are at least two and sum to
`2r`; hence the profile is exactly

```text
(2,2,...,2).                                           (3.1)
```

There is no singleton on which the certified common-word identity can be
applied.

Finally suppose a singleton target exists.  A remote load is at most
`r+1`, so (1.2)--(1.3) leave only loads `1,r-1,r,r+1`.  If `h,t,u` count
the last three loads, the excess above all remote singletons is

```text
h(r-2)+t(r-1)+ur=r.                                   (3.2)
```

For `r>=5` the unique solution is `(h,t,u)=(0,0,1)`.  With `u=0`, one
copy of `r-1` leaves remainder one, two are too large, and
`h(r-2)=r` would require `r-2` to divide two.  The unique `r+1` block
contains the common word `v` and a full inner line not containing `v`.
The common-word outer line is therefore disjoint from that inner line.

Thus the exact necessary alternative is

```text
two disjoint axis lines, or a residual all-two-slab node.       (3.3)
```

The alternatives need not be exclusive: two parallel lines in the
appropriate orientation can themselves have an all-two profile.  The
statement is a recursive necessary dichotomy, not a unique normal form.
No classification at weights above `2r` follows from this calculation.

---

## 4. Audit of the finite pair-bundle stress

R-541's current construction works at depth two.  Let `G` be a finite
abelian group.  Choose `Z_0,...,Z_(r-1)` uniformly subject to
`sum_a Z_a=0`, independent uniform pads `R_a`, and a designated pair
`{v_a,w_a}` in each outer slab.  Put

```text
S_(a,v_a)=R_a,             S_(a,w_a)=R_a+Z_a,         (4.1)
```

with all unused entries independent uniform.  Independently take the
row/column zero-sum hard-parity array `Y`, and let a cell be `(Y,S)`.

The five asserted properties check as follows.

1. Every proper subfamily of the `Z_a` is iid uniform.  A designated pair
   is a one-time-pad encoding of `Z_a` and is itself two iid uniform
   coordinates.  Thus any collection which does not contain both
   designated cells in all `r` slabs has product `S`-law.
2. In particular, proper outer slab families are product and each slab
   has the same law: one zero-sum `Y` row times `r` iid `S` entries.
3. The `S` sector is invisible on every selection of only `r` cells.
   The `Y` sector has minimum dual support `r`, with its weight-`r`
   words exactly rows and columns.  Hence the arbitrary-payload
   `r`-cell axis dichotomy is retained.
4. The full remote `S` arrays may reveal `Z_a`, but a single target share
   is still uniform: `R_a` and `R_a+Z_a` are uniform conditional on
   `Z_a`.  Therefore one target `S` cell is independent of all remote
   slabs.  Averaging its `S` coordinate leaves exactly the hard-parity
   common-word cochannel on `Y`, tensored with iid `S`.  This argument is
   for every bounded target function; the adjoint statement follows from
   the same operator identity.
5. For a nontrivial character `chi`, the two centered payloads in slab
   `a` have product `chi(Z_a)`, so the `2r`-fold product is
   `chi(sum_a Z_a)=1`.

Thus there is no universal support prohibition inside (3.1).  The phrase
``unconstrained by the singleton identity'' must be read in this support
sense only: positivity can still impose numerical constraints on the full
residual multilinear form.

For `r=5` and `r=6`, the audit script also chooses `2r` suffixes from the
distance-two code

```text
{(p,q,p+q):p,q in Z/rZ}                               (4.2)
```

and verifies that the resulting pair bundle contains no collinear pair.
The cyclic depth-two bundle `{(a,a),(a,a+1)}` has an odd `2 x 2` rectangle,
so it is not in the binary row/column-line span.

---

## 5. Line-current and minimum-support audit

Let `D_(r,d)^(p)` be the `F_p` span of all axis-line indicators.  Its
orthogonal complement is the tensor power of the one-coordinate zero-sum
space, so

```text
dim D_(r,d)^(p)=r^d-(r-1)^d.                          (5.1)
```

For completeness, its minimum nonzero Hamming weight is at least `r`.
Suppose a nonzero current were supported on a set `S` with `|S|<r`.
For each `x in S`, assign every other `y in S\{x}` to one coordinate in
which `x` and `y` differ.  In each coordinate choose a zero-sum
one-variable function which equals one at `x` and vanishes at all symbols
assigned there; there are at most `r-2` such other symbols, so the linear
conditions are solvable.  Their tensor product belongs to the orthogonal
zero-line-sum code and restricts to the delta function at `x` on `S`.
Pairing successively against these tensors kills every coefficient of the
putative current.  This contradiction proves the lower bound.  A line
indicator has weight `r`, so the bound is exact.

The same separation argument classifies equality.  For a fixed
`x in S`, the construction can fail at `|S|=r` only if all other `r-1`
points differ from `x` solely in one common coordinate and exhaust its
other `r-1` symbols.  Otherwise assign at least one point to a second
differing coordinate; then no one-coordinate interpolation problem uses
all `r` symbols, and `x` can still be separated.  Thus a weight-`r`
current is supported on one full axis line.  Orthogonality to the
one-coordinate zero-sum space then forces its labels to be constant along
that line.  This supplies the exact arbitrary-character axis dichotomy
used in Section 4.

For labelled lines with incidence sum `s_x`, support is literally
`{x:s_x!=0}`.  Hence

```text
|supp s|=tr-sum_(x:m(x)>=2)m(x)
             +#{x:m(x)>=2 and s_x!=0}.               (5.2)
```

This verifies the distinctions in R-541:

* an XOR forest with `t` lines and `c` components has weight
  `t(r-2)+2c`;
* retaining all forest intersections has union weight `t(r-1)+c`;
* a rectangle with all four corners cancelled has weight `4(r-2)`;
* triple concurrence and repeated labels must be computed from (5.2),
  not from the unlabelled intersection graph.

These are character stresses, not a necessary classification of all
arbitrary-payload supports.

---

## 6. Raw synthesis lower bound for every `ell>=r`

Fix `A subset W_d` with `|A|=ell-r`.  Among the `d r^(d-1)` axis lines,
at most `|A|d` meet `A`, since every cell lies on exactly `d` lines.
Thus at least

```text
M=d r^(d-1)-(ell-r)d                                  (6.1)
```

lines avoid `A`.  If this number is positive, the supports `A union L`
are distinct orthonormal domain coordinates of `K_(ell,d)`, while in the
hard-parity hierarchy

```text
K_(ell,d)delta_(A union L)=product_(u in A)X_u         (6.2)
```

for every such line.  Their Gram compression is the `M x M` all-ones
matrix.  The normalized sum of these domain vectors proves (0.1).  When
the right side is nonpositive the inequality is vacuous; for every fixed
`ell` it is positive for all sufficiently large `d` and grows
exponentially.

This is a polarized lower bound as well: choose the same unit sign in
each occurrence tensor.  It is an actual Gram clique, not an artefact of
an absolute-value Schur estimate.

Combining with R-535/R-537/R-538 gives only the raw static trichotomy

```text
ell<=r-2: uniform in depth;
ell=r-1:  norm Theta_r(sqrt(d));
ell>=r:   an exponential lower bound is possible.                 (6.3)
```

It does not imply divergence of a Wick- or Hoeffding-projected physical
block.

---

## 7. Separate audit of the scalar-free dense Gram block

The dense-block assertion was reconstructed independently rather than
accepted from its support count.

Give every cell countably many independent fair signs `Y^(0),Y^(1),...`.
Recursively suppose `nu_d` has been constructed and the fresh channel
`Y^(d)` is iid over `W_d`, independent of all older channels.  Choose
positive coefficients with

```text
sum_(u<v)c_(uv)<=1/2,
psi_d=sum_(u<v)c_(uv)Y_u^(d)Y_v^(d).                 (7.1)
```

For `0<delta<1`, define

```text
dnu_(d+1)/d(nu_d^(tensor r))
  =1+delta product_(a<r)psi_d(z_a).                  (7.2)
```

The density is positive, every proper newest-slab marginal is exactly
product, and

```text
E(psi_d | the full sigma-field of any one cell)=0.    (7.3)
```

The last identity follows term by term from the fresh iid signs.  By
induction, a marginal on fewer than `2r` cells is product: a nonzero
perturbative marginal would need two selected cells in every slab.  If
`nu_d` is tensored with an independent hard-parity hierarchy, all four
static inputs of Section 1 hold.  Equation (7.3) annihilates the
perturbation whenever the target is a one-cell function, and also when an
adjoint test is a tensor of common-word one-cell functions.  Hence both
one-cell cochannel identities survive.  This establishes the all-depth
structural stress used by the earlier registry text.

At the newest step let `N=r^d`, and for
`i=(i_0,...,i_(r-1)) in W_d^r` take the transversal support

```text
F_i={(a,i_a):a<r},       Y_i=product_a Y_(a,i_a)^(d). (7.4)
```

Every `Y_i` has mean zero.  Put `A_(uv)=c_(uv)` for `u!=v` and `A_(uu)=0`.
Direct Walsh integration gives

```text
<Y_i,Y_j> = 1                         if i=j,
          = delta product_a c_(i_a j_a) if i_a!=j_a for every a,
          = 0                         otherwise,
```

which is exactly (0.2).  A row has `(N-1)^r=(r^d-1)^r` nonzero
off-diagonal entries.  On the other hand, `A` is the first-chaos
compression of multiplication by `psi_d`, so

```text
||A||<=||psi_d||_infinity<=1/2,
||G||<=1+delta||A||^r<=1+delta 2^(-r).               (7.5)
```

This compression already lies in `L2_0`; no scalar line mean is present.
The conclusion is not that the whole scalar-removed `K_r` is uniformly
bounded, only that exponential support density by itself cannot certify
large operator norm.

---

## 8. Exact computation and adversarial tests

The independent script `verify_r545_axis_boundary_audit.py` performs:

1. exact enumeration of the remote-load Diophantine systems at
   `r=5,6` (and the exceptional `r=4` profile);
2. exact row reduction and complete enumeration of the `F_3` line code at
   `r=5,6,d=2`, verifying dimension `2r-1`, minimum weight `r`, retained
   intersection weight `2r-1`, and cancelled intersection weight `2r-2`;
3. distance-two and odd-rectangle tests for non-line pair bundles;
4. the exact count `d r^(d-1)` of raw axis-line Gram witnesses;
5. a rational centered-Gram test with exponential row support and norm
   bounded by (7.5).

It reports:

```text
r=5: profiles, F_3 channel, pair bundle, K_r count, Gram bound pass;
r=6: profiles, F_3 channel, pair bundle, K_r count, Gram bound pass;
r=4: the extra endpoint branch is present.                         (8.1)
```

The original `verify_r541_dual_supports.py` was also rerun.  It passes all
listed binary/ternary spectra and the `r=6` cyclic-pair rectangle test.

---

## 9. Downstream implications, with no extrapolation

The exact consequences are limited to the following.

1. The necessary support catalogue is now certified only through weights
   `2r-1` and `2r`, with the residual alternative at the latter weight.
2. An XOR-only line-tree recursion is invalid for arbitrary payloads: the
   intersection at `2r-1` can be retained.
3. The singleton common-word identity cannot exclude the all-two residual
   node.  Any further theorem needs a genuinely multi-cell, origin-sensitive
   cochannel input.
4. Raw polynomial synthesis cannot continue to `ell=r`; in fact it fails
   for every fixed `ell>=r` in the hard-parity hierarchy.
5. One may not replace the missing operator estimate by absolute support
   counting.  The centered block (0.2) has exponential support and bounded
   norm.
6. Neither the one-time-pad model nor (7.2) has been shown to have the
   chronological off-diagonal origin of one mixing transformation.  They
   are not counterexamples to multiple mixing.
7. No conclusion is licensed for weight `2r+1`, for arbitrary higher line
   unions, for a complete centered `K_r` quotient, or for a new Gaussian
   moment degree.

Status: R-541 accepted with the scope above; its dense-block claim is
independently certified here and should cite R-545.  No
unrestricted multiple-mixing conclusion is claimed.
