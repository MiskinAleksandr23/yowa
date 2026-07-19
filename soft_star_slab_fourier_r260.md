# R-260: finite soft star/slab Fourier towers and the all-depth positivity boundary

## 0. Outcome

This note continues R-255 beyond the two-axis square.  Fix `r>=3` and a
real parameter `rho`.  For every prescribed finite depth `d` there is an
explicit Walsh moment table on the binary Hamming box `[r]^d` with all of
the following exact properties:

1. every axis line has the proper-product noisy-parity law

   ```text
   2^(-r)(1+rho product_i x_i);
   ```

2. every proper family of complete parallel slabs is a product family, in
   every direction;
3. at every cell the complete arms in all directions are conditionally iid
   with the rerooted noisy-parity kernel;
4. all coordinate faces have the preceding law;
5. the table is invariant under all axis permutations and all independent
   label permutations.

For every fixed `d` the Walsh density is strictly positive for all
sufficiently small nonzero `rho`.  Thus the exact soft square of R-255 is
not a two-dimensional accident: every bounded collection of the static
star, slab, face, and symmetry requirements has a purely binary,
full-support adversary.

The construction does not presently give one fixed nonzero `rho` at every
depth.  A tempting proof that its positivity radii tend to zero is false.
For an explicit infinite triangular family of line syndromes, its induced
marginal is the no-three-consecutive-occupancies polynomial.  That
polynomial is uniformly positive, for every length and every sign pattern,
whenever

```text
|rho| <= (sqrt(3)-1)/4.                              (0.1)
```

Thus neither the first two Walsh levels nor that natural moving-line test
forces radius collapse.  Conversely, finite-dimensional continuity gives
no uniform lower bound for the full density.  Compactness can produce an
all-depth law only after positivity at one fixed `rho` has already been
proved; it cannot turn a sequence of shrinking parameter intervals into
such a law.

There is also a universal binary consequence of the static axioms: any two
distinct line syndromes are independent.  Ramsey extraction followed by de
Finetti then makes every exchangeable subsequential line law iid with mean
`rho`; it does not create a nontrivial directing variable or a hard factor.
This rules out a proposed shortcut from positivity repair to deterministic
common data.

Finally, the complete ordered R-109 hierarchy is not known to be
axis-exchangeable.  Permuting finite sum-grid axes also permutes the order
of weak limits, and only the star projection is currently order
independent.  The present family is therefore a finite static stress model,
not a one-`Z` graph recursion and not a counterexample to multiple mixing.

## 1. Walsh notation and the recursive moment table

Let

```text
V_d=[r]^d,             Omega_d={+-1}^V_d,
chi_S(x)=product_(v in S)x_v.                         (1.1)
```

At depth zero take one fair sign, so

```text
m_0(emptyset)=1,       m_0({*})=0.                   (1.2)
```

For `S subset V_d`, a direction `q`, and a label `a`, write

```text
S_(q=a)={v with coordinate q deleted:
                         (v_1,...,a,...,v_d) in S}.  (1.3)
```

Call `q` missing for `S` when the projection of `S` on its `q`-th
coordinate is a proper subset of `[r]`.  If some direction is missing,
define recursively

```text
m_d(S)=product_(a in [r]) m_(d-1)(S_(q=a)),          (1.4)
```

using any missing `q`.  Empty slices contribute one.

If no direction is missing, let `L_q(v)` be the complete axis-`q` line
through `v` and put

```text
C_v=triangle_(q=1)^d L_q(v).                         (1.5)
```

Here `triangle` is symmetric difference.  On these primitive supports set

```text
m_d(S)=rho^d,  if S=C_v for some v;
m_d(S)=0,      otherwise.                            (1.6)
```

For `d=1`, all the sets `C_v` are the one complete line, so (1.6) is
unambiguous.

### Lemma 1.1 (confluence of slab peeling)

Formula (1.4) is independent of the chosen missing direction.

#### Proof

Induct on `d`.  If both `p` and `q` are missing, peel `p` first.  The
coordinate `q` is still missing in every nonempty `p`-slice, because its
set of labels is contained in the globally proper `q`-projection of `S`.
The two peel orders therefore both give

```text
product_(a,b in [r]) m_(d-2)(S_(p=a,q=b)).           (1.7)
```

The lower-dimensional factors are well-defined by induction.  Pairwise
commutation of all currently available peeling steps proves confluence.
New missing directions which appear inside a slice are handled by the same
induction and do not affect (1.7).  QED.

### Lemma 1.2 (primitive crosses do not collide)

For `d>=2`, the set `C_v` determines `v`.

#### Proof

The support of `C_v` consists of every Hamming-distance-one neighbor of
`v`, together with `v` itself exactly when `d` is odd.  For a fixed
coordinate `q`, the slice with label `a!=v_q` therefore has one point,
whereas the slice with label `v_q` has

```text
(d-1)(r-1)+1_(d odd) >=2                             (1.8)
```

points.  Hence `v_q` is the unique label of the large slice, for every
`q`.  QED.

Lemmas 1.1 and 1.2 make `(m_d)` a completely specified real moment table.
Every nonzero value is a nonnegative integral power of `rho`.

## 2. Exact finite compatibility

### Theorem 2.1 (arbitrary finite soft star/slab tower)

For every `d` there is `epsilon_(r,d)>0` such that, for
`0<|rho|<epsilon_(r,d)`, the density

```text
F_(d,rho)(x)=sum_(S subset V_d)m_d(S)chi_S(x)         (2.1)
```

relative to fair product measure is strictly positive and has properties
1--5 in Section 0.

#### Proof: normalization and positivity

The empty moment is one.  Every nonempty moment tends to zero as
`rho->0`: follow (1.4) until reaching a nonempty primitive component, whose
moment is either zero or a positive power of `rho`.  Since `V_d` is finite,

```text
F_(d,rho) ->1 uniformly on Omega_d.                  (2.2)
```

Consequently (2.1) is strictly positive in a two-sided neighborhood of
zero.  Walsh orthogonality gives integral one and recovers exactly the
moments `(m_d)`.

#### Proof: proper complete slabs and faces

If `S` is supported in a proper set `J` of complete `q`-slabs, then `q` is
missing and (1.4) says

```text
m_d(S)=product_(a in J)m_(d-1)(S_(q=a)).             (2.3)
```

These are precisely the Walsh moments of independent copies of the
depth-`d-1` law.  Hence every proper slab family is product.  For one
occupied slab (2.3) is the preceding law, proving face projectivity.

#### Proof: line law

A complete line becomes the one-dimensional primitive line after peeling
all transverse coordinates and hence has moment `rho`.  A nonempty proper
subset of a line eventually produces a singleton depth-zero slice and has
moment zero.  Fourier inversion gives the noisy-parity line density.

#### Proof: the star

Fix `v` and let `Star(v)` be the union of its incident lines.  For
`Q subset [d]`, put

```text
C_(v,Q)=triangle_(q in Q)L_q(v).                     (2.4)
```

We claim that for every `S subset Star(v)`,

```text
m_d(S)=rho^|Q|  if S=C_(v,Q) for some Q;
m_d(S)=0        otherwise.                           (2.5)
```

Indeed, if a direction `q` contains some but not all of its noncentral arm
cells, peeling a missing label produces a nonempty singleton slice, whose
moment is zero.  If it contains none of those cells, peel `q` and reduce to
the central slice.  Repeating leaves exactly the directions whose complete
arms occur.  If all remaining directions are present, the star support is
surjective in every remaining coordinate.  Its remote cells are forced;
the center is present in the unique nonzero case with the parity prescribed
by the symmetric difference in (2.4).  Formula (1.6) then gives one factor
`rho` per remaining arm.  This proves (2.5).

The star marginal density is therefore

```text
product_(q=1)^d (1+rho chi_(L_q(v))).                (2.6)
```

After the center sign is fixed, the noncentral arms are disjoint and each
factor is its rerooted line-kernel density.  Thus the arms are conditionally
iid over the full binary center.

#### Proof: symmetry

Missing-coordinate peeling is intrinsic, and the primitive family
`{C_v}` is preserved by every axis permutation and every independent label
permutation.  Hence the moments, and therefore the law, have the asserted
symmetry.  QED.

At `d=2`, (2.1) is exactly the R-255 density: the proper row and column
subsets have coefficients `rho^|A|`, and the primitive crosses `R_iC_j`
have coefficient `rho^2`.

## 3. Syndrome interpretation and the first universal constraint

For a binary field put

```text
Z_L=product_(v in L)X_v                              (3.1)
```

for every axis line.  The star theorem is equivalent to saying that the
incident syndromes at a cell are iid signs of mean `rho` and are independent
of the center sign.  The cell representation also gives every plane
circuit

```text
product_(rows L)Z_L=product_(columns L)Z_L.           (3.2)
```

The proper-slab property adds a useful but limited fact.

### Proposition 3.1 (all distinct line syndromes are pairwise independent)

In any binary all-direction star/slab field, not only in the construction
above, two distinct line syndromes are independent biased signs.

#### Proof

Intersecting lines are two arms at their common cell, so star independence
applies.  If parallel lines are distinct, some transverse coordinate puts
them in two distinct complete slabs.  If nonparallel lines are disjoint,
some coordinate transverse to both directions does the same.  Those two
slabs form a proper family because `r>=3`, and hence are independent.  In a
two-dimensional plane nonparallel lines always intersect, which is the
first case.  QED.

This does not make a circuit deletion jointly independent.  The six-line
plane circuit already supports a soft full-support law, as R-255 shows.
Pairwise independence is the beginning, not the endpoint, of the syndrome
problem.

## 4. A triangular infinite line test

The finite positivity argument in Theorem 2.1 has no uniform radius.  The
following exact marginal shows why the most direct attempt to prove radius
collapse fails.

In the countable Hamming cube with eventually-zero addresses, define the
axis-`q` line `ell_q` by fixing, for `p!=q`,

```text
v_p=1,  if p<q;
v_p=0,  if p>q.                                      (4.1)
```

Every line has a legitimate finite-support address.  For a finite
`Q subset N`, consider the cell character which is the product of the
syndromes of `(ell_q)_(q in Q)`.

### Proposition 4.1 (run normal form)

For the moment table of Section 1,

```text
E product_(q in Q)Z_(ell_q)
 =rho^|Q|,  if every consecutive run in Q has length at most two;
 =0,        if Q contains a consecutive run of length at least three.
                                                               (4.2)
```

#### Proof

Peeling a missing coordinate `p notin Q` separates the lines with `q<p`
from those with `q>p`, because (4.1) gives the two labels zero and one.
After all missing coordinates are peeled, the factors are exactly the
maximal consecutive runs of `Q`.

A run of one is a primitive line.  A run of two consists of two lines which
intersect after projection to their two directions, and its symmetric
difference is the corresponding primitive two-cross.  These factors have
moments `rho` and `rho^2`.

For a run of length `k>=3`, the projected `k` lines are surjective in every
coordinate.  Consecutive lines intersect, while nonconsecutive lines are
disjoint.  Their symmetric difference therefore has size

```text
kr-2(k-1)=k(r-2)+2.                                  (4.3)
```

A primitive incident `k`-cross has size

```text
k(r-1)+1_(k odd),                                    (4.4)
```

which is strictly larger for `k>=3`.  Hence the support is not any `C_v`
and (1.6) makes its factor zero.  Multiplying the run factors proves (4.2).
QED.

Consequently the joint density of the first `n` triangular syndromes is

```text
Z_n(z_1,...,z_n)
 =sum_(Q subset [n], Q has no 111 run)
       rho^|Q| product_(q in Q)z_q.                  (4.5)
```

Write `w_q=rho z_q`.  Splitting an allowed set according to its terminal
run gives

```text
Z_n=Z_(n-1)+w_n Z_(n-2)+w_(n-1)w_n Z_(n-3),         (4.6)
```

with `Z_0=1`, `Z_1=1+w_1`, and
`Z_2=(1+w_1)(1+w_2)`.

### Proposition 4.2 (uniform positivity of the triangular marginal)

If (0.1) holds, then for every sign pattern and every `n`,

```text
Z_n >=(1/2)Z_(n-1)>0.                                (4.7)
```

#### Proof

Put `t=|rho|`.  The two initial ratios are at least `1-t>=1/2`.  Assuming
the two preceding instances of (4.7), equation (4.6) gives

```text
Z_n >=Z_(n-1)-tZ_(n-2)-t^2Z_(n-3)
    >=(1-2t-4t^2)Z_(n-1).                           (4.8)
```

The bound in (0.1) is exactly `1-2t-4t^2>=1/2`.
Induction proves the claim.  QED.

Thus the line count grows without producing a small-parameter obstruction.
The higher moments omitted by a false quadratic truncation are essential.
The interval (0.1) is the exact interval certified by this particular
`1/2`-ratio invariant; it is not claimed to be the maximal positivity
interval of (4.5).

### 4.1 What the triangular marginals do extend to

Integrating (4.5) in its last sign deletes exactly the monomials which use
that sign.  Hence the laws `(Z_n)` are projectively consistent.  Under
(0.1), Kolmogorov extension gives a full-support law on the infinite
triangular syndrome sequence.

There is no hidden finite circuit obstruction inside this sequence.  The
incidence vectors of the lines `(ell_q)` are linearly independent over
`F_2`.  Indeed, on `ell_q` change its free `q`-coordinate to the third
label `2`.  Every other triangular line fixes coordinate `q` to zero or
one, so that cell belongs to `ell_q` and to no `ell_p`, `p!=q`.

In fact any probability law on the triangular syndromes extends to some
probability law on the whole countable cell set which satisfies every
deterministic cell/line circuit.  Let

```text
G=direct_sum_(v in [r]^((N))) F_2                    (4.9)
```

be the discrete Walsh-character group, let `H` be the span of the line
incidence vectors, and choose an algebraic complement `G=H direct_sum K`.
Put the triangular law on the compact dual of `H`, Haar measure on the dual
of `K`, and take their product.  Under
`widehat G={+-1}^([r]^((N)))`, this is a cell law with the prescribed
triangular syndromes.  Since it is a genuine cell law, every plane circuit
holds pointwise.

This extension deliberately says nothing about the other line means,
stars, or product slabs.  Imposing those conditions starts with the five
other line syndromes in every plane circuit through an `ell_q`.  R-255
shows that each one-plane completion is possible softly.  The unresolved
issue is their simultaneous positive completion through unboundedly many
overlapping planes, not an internal relation among the triangular lines.

## 5. Ramsey/de Finetti does not manufacture a hard factor

Suppose an arbitrary all-depth static completion exists.  From any
sequence of distinct line syndromes, finite-color Ramsey diagonalization
extracts a subsequence whose fixed-length joint laws converge to an
exchangeable law.  Proposition 3.1 passes to the limit.  If `Theta` is the
de Finetti conditional sign mean, then

```text
E Theta=rho,
E Theta^2=E(Z_1Z_2)=rho^2.                           (5.1)
```

Therefore `Theta=rho` almost surely, and the exchangeable limit is the iid
biased-sign law.  In particular, free primitive moments may repair finite
positivity by tending to product moments along generic moving line
families.  They are not forced to create a nonconstant directing variable.

This statement is specifically about an exchangeable `{+-1}` sequence (or
an exchangeable subsequential limit).  A finite or nonexchangeable
pairwise-independent family may retain arbitrary higher-order dependence;
XOR is the elementary warning.  No de Finetti conclusion is asserted for
the original ordered family before the Ramsey limit.

This conclusion is only subsequential and fixed-dimensional.  It neither
controls the structured all-but-one-line family in a plane circuit nor
turns a moving syndrome into a fixed observable of the original system.
It is an almost-independence statement, not multiple mixing.

## 6. Why this does not yet reach R-099/R-128

R-099 and R-128 close a deterministic full-Latin/medial endpoint.  To use
them here one would need to prove that the full-cell line kernel has a
nontrivial norm-one multiplicative-domain factor, transport that factor to
one fixed product-space operation, and retain the same-sequence sum-grid
identity.  None of those steps follows from Theorem 2.1.

There are two independent boundaries.

1. **Soft and singular standard kernels.**  Projecting a general full-state
   star to one binary observable need not preserve conditional independence;
   the full central state can carry extra response information.  Maximal
   correlation can equal one without being attained (R-096), and an
   infinite replica decoder can live on a carrier singular to the
   independent-role product law (R-133).  Neither gives a one-row Latin
   operation.
2. **Ordered dynamic origin.**  In R-109, a finite sum array is unchanged
   when axes and their scale variables are permuted together, but its
   nested weak limit may change when the limit order is permuted.  The
   conditional-iid star is order independent; the complete field is not
   known to be.  Proper slabs are certified in the distinguished recursive
   direction, not simultaneously by an arbitrary rotation of all nested
   orders.  Assuming the full axis symmetry used in Proposition 3.1 would
   therefore add an unproved limit-exchange theorem.

Moreover, (2.1) is only a probability table.  It supplies no automorphism
`S_d`, marked row `p(m)`, or identity

```text
eta_(d+1)=lim_m
 (Id,S_d^p_1(m),...,S_d^p_(r-1)(m))_*eta_d.          (6.1)
```

The natural iid temporal lift makes the right side product and fails (6.1)
on the fixed line coefficient.

## 7. Exact frontier

The finite strict-soft obstruction now survives every prescribed Hamming
dimension, not only one square.  What is not decided is whether the full
moment table (or any other strictly soft table satisfying the same static
axioms) is positive at one fixed nonzero parameter through all depths.
Finite compactness is silent unless that common parameter is first
established.

Even a static all-depth endpoint theorem would not by itself resolve the
ordered dynamical case, because the latter lacks complete axis
exchangeability.  A usable continuation must do one of the following:

* prove fixed-parameter positivity for a genuinely no-hard-factor
  all-depth table and then isolate the exact same-sequence identity it
  fails; or
* derive from the literal recursion (6.1), without exchanging nested
  limits, a norm-one finite-level factor rather than an unattained or
  singular replica-tail decoder.

The finite construction, pairwise syndrome theorem, triangular transfer
calculation, and de Finetti audit do not supply that final bridge.
