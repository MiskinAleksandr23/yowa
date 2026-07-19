# R-255: strict-soft Hamming stars, finite compatibility, and the all-depth boundary

## 0. Scope

This branch tests the possible implication

```text
proper complete slabs at every depth
+ conditional-iid stars at every depth
+ projective/axis symmetry
=> product line law or a deterministic norm-one line factor.       (0.1)
```

Such an implication, combined with R-099/R-128, would eliminate the
homogeneous least-order obstruction.  The first task is to determine which
part of (0.1) is genuinely infinite-dimensional.  The answer is sharp:
already on one `r by r` square there are strictly positive, purely binary,
soft laws satisfying every proper-row, proper-column, and star condition.
Thus no proof can stop at the two-axis marginal or infer a hard factor from
one square.

The construction and its exact Fourier audit are below.  Subsequent
sections record the all-depth syndrome formulation and the additional
same-sequence datum that remains available in the dynamical hierarchy.

## 1. The homogeneous binary line

Fix `r>=3`, let a cell take values in `{+-1}` with fair marginal, and put

```text
lambda_rho(x_0,...,x_(r-1))
 =2^(-r)(1+rho product_i x_i),       |rho|<1.          (1.1)
```

Every proper marginal of `lambda_rho` is fair product and its top moment is
`rho`.  This is the sign projection of every homogeneous least-order cluster
with coefficient `rho`.

For a matrix `x=(x_(ij)) in {+-1}^([r] times [r])`, write

```text
R_i=product_j x_(ij),       C_j=product_i x_(ij).      (1.2)
```

The only universal relation among these characters is

```text
product_i R_i=product_j C_j=product_(i,j)x_(ij).       (1.3)
```

## 2. A full-support soft two-axis completion

Let `u` be uniform measure on the `r^2` matrix signs.  Define

```text
F_rho(x)=1
 + sum_(empty != A proper [r]) rho^|A| product_(i in A)R_i
 + sum_(empty != B proper [r]) rho^|B| product_(j in B)C_j
 + rho^2 sum_(i,j) R_i C_j.                            (2.1)
```

All characters displayed in (2.1) are distinct.  A row-subset character
cannot equal a column-subset character unless both are the empty or both
are the full character, which were excluded.  A cross `R_iC_j` has support
equal to the row-`i`/column-`j` cross with the intersection deleted and is
different from every other displayed support.

Every nonconstant character has zero `u`-mean, hence `int F_rho du=1`.
Moreover

```text
|F_rho-1|
 <=2[(1+|rho|)^r-1-|rho|^r]+r^2|rho|^2.               (2.2)
```

Consequently there is an explicit `epsilon_r>0` such that `F_rho>0`
whenever `0<|rho|<epsilon_r`.  For example, when `r=3`,

```text
|F_rho-1|<=6|rho|+15rho^2,
epsilon_3=(-6+sqrt(96))/30.                            (2.3)
```

Put `eta_2=F_rho u`.

### Theorem 2.1 (exact finite soft compatibility)

For `0<|rho|<epsilon_r`, `eta_2` is a full-support binary law with:

1. every proper family of rows distributed as independent copies of
   `lambda_rho`;
2. every proper family of columns distributed as independent copies of
   `lambda_rho`;
3. for every cell `(i,j)`, conditional on `x_(ij)`, the other `r-1` signs
   in row `i` and the other `r-1` signs in column `j` are independent and
   have the same rerooted `lambda_rho` arm law.

#### Proof

Marginalizing a sign law deletes every Fourier character whose support is
not contained in the retained coordinates.

For a proper row set `A`, the only characters in (2.1) supported in those
rows are `product_(i in I)R_i`, `I subset A`, with coefficient `rho^|I|`.
The marginal density is therefore

```text
product_(i in A)(1+rho R_i),                           (2.4)
```

which is the asserted product of row laws.  The column proof is identical.

The row/column star at `(i,j)` retains exactly the three nonconstant
characters

```text
R_i,       C_j,       R_iC_j                          (2.5)
```

with coefficients `rho,rho,rho^2`.  Its density is

```text
(1+rho R_i)(1+rho C_j).                               (2.6)
```

After the center sign is fixed, the noncentral row and column coordinates
are disjoint, and the two factors in (2.6) are precisely their rerooted
line-kernel densities.  This proves conditional independence and equality
of the arm laws.  Strict positivity follows from (2.2).  QED.

### Consequence 2.2

`2D proper slabs + every 2D star` does not imply product, a deterministic
line factor, a Latin endpoint, or even a zero in the matrix density.  Any
all-depth rigidity proof must use at least one compatibility not visible in
`eta_2`.

## 2A. Every fixed finite depth also has a strict-soft completion

The preceding obstruction is not confined to two axes.  Fix a maximum
depth `D`.  There is a number `epsilon_(r,D)>0` such that one fixed
`0<|rho|<epsilon_(r,D)` admits a projectively consistent family

```text
eta_d on {+-1}^([r]^d),             0<=d<=D,           (2A.1)
```

with all proper slabs and all conditional-iid stars.  The construction is
most transparent at the level of Fourier moments.

Put `V_d=[r]^d`.  For `S subset V_d` and an axis `q`, let `S_(q=i)` be the
slice in slab `i`, identified with a subset of `V_(d-1)`, and let

```text
J_q(S)={i:S_(q=i) is nonempty}.                        (2A.2)
```

Start with the fair one-cell law

```text
a_0(empty)=1,                 a_0(V_0)=0.              (2A.3)
```

For `d>=1`, define `a_d(S)` recursively as follows.

* If `J_q(S)` is proper for some axis `q`, put

  ```text
  a_d(S)=product_(i in J_q(S)) a_(d-1)(S_(q=i)).       (2A.4)
  ```

  Empty slices may equivalently be included, with moment one.
* If `S` projects onto all `r` labels in every axis, call it fully
  spanning.  For `v in V_d`, let `Z_d(v)` be the symmetric difference of
  the `d` complete axis lines through `v`.  On fully spanning sets put

  ```text
  a_d(S)=rho^d       if S=Z_d(v) for at least one v,
          0           otherwise.                       (2A.5)
  ```

For `d=1`, all the sets `Z_1(v)` are the complete line, so (2A.5) gives
exactly the line coefficient `rho`.

### Lemma 2A.1 (the recursion is well defined)

Formula (2A.4) is independent of which nonfull axis is peeled first.

#### Proof

Suppose both `J_q(S)` and `J_k(S)` are proper.  Every `q`-slice still
misses every globally missing `k`-label.  Applying (2A.4) inside each slice
gives

```text
product_i product_j
 a_(d-2)(S_(q=i,k=j)).                                 (2A.6)
```

Peeling `k` first and then `q` gives the same finite product.  Any two
peeling orders are related by adjacent transpositions, so (2A.6) proves
the claim.  QED.

Define the Fourier polynomial

```text
F_(d,rho)(x)=sum_(S subset V_d) a_d(S) product_(v in S)x_v. (2A.7)
```

Every nonempty coefficient in (2A.7) is a monomial of positive degree in
`rho`.  Hence, for fixed `r,d`,

```text
F_(d,rho)->1 uniformly on {+-1}^V_d as rho->0.         (2A.8)
```

Choose `epsilon_(r,D)>0` so that all the finitely many polynomials
`F_(d,rho)`, `d<=D`, are strictly positive for
`0<|rho|<epsilon_(r,D)`.  Their nonconstant characters have uniform mean
zero, so each polynomial is already normalized.  Let `eta_d` have density
`F_(d,rho)` relative to the uniform sign law.

### Theorem 2A.2 (finite-depth strict-soft hierarchy)

The laws (2A.7) are invariant under all axis and label permutations,
project consistently, have independent `eta_(d-1)` laws on every proper
family of complete slabs, and have the exact conditional-iid star law at
every cell.

#### Proof

For a proper family `J` of slabs in axis `q`, every Fourier support in that
family is governed by (2A.4).  Its moment is the product of the moments of
its slab slices.  Fourier inversion therefore identifies the complete
slab marginal with `eta_(d-1)^tensor J`.  A single slab gives projective
consistency.  The definition is manifestly invariant under the stated
finite symmetry groups.

It remains to inspect a star centered at `v`.  If a Fourier support uses a
nonempty proper subset of the noncentral cells of some arm `q`, then its
`q`-projection is proper and one noncentral slice in (2A.4) is a singleton.
Every singleton has moment zero, so this star coefficient vanishes.
Thus a possibly nonzero support uses, in each direction, either the whole
arm or none of it.

Let `Q` be the set of directions whose whole arms are used.  Peel all axes
outside `Q`.  The remaining support is fully spanning in dimension `|Q|`.
It is the symmetric difference of the `|Q|` incident complete lines
exactly when the center is present with parity `|Q| mod 2`; in that case
its coefficient is `rho^|Q|` by (2A.5), and otherwise it is zero.  These
are precisely the Fourier coefficients of

```text
product_(q=1)^d (1+rho L_q),                           (2A.9)
```

where `L_q` is the sign product on the incident line in direction `q`.
After conditioning on the center, the factors in (2A.9) live on disjoint
arms and are the rerooted densities from (1.1).  Hence the arms are iid
conditional on the center.  QED.

### Consequence 2A.3 (finite-axiom compactness boundary)

No fixed finite list of depths, Fourier identities, complete-slab
marginals, star identities, axis/label symmetries, or strict-positivity
conditions forces `rho=0` or a hard line factor.  For every prescribed
finite list, choose `D` beyond its depths and then a nonzero
`|rho|<epsilon_(r,D)`.

This theorem does **not** give one nonzero `rho` valid at all depths.  The
present positivity proof supplies no lower bound on
`inf_D epsilon_(r,D)`.  Nor do the laws (2A.7) satisfy the dynamical
same-sequence recursion (5.1).  Those are the two genuinely infinitary
questions left by the construction.

## 3. Syndrome formulation at arbitrary depth

For a binary field on `[r]^d`, attach to every axis-parallel line `ell` its
syndrome

```text
L_ell=product_(v in ell)X_v.                           (3.1)
```

The base line law (1.1) says `E L_ell=rho`.  At a fixed cell, the
conditional-iid star law says that the syndromes of all incident lines are
iid signs of mean `rho` and are independent of the center sign.  Indeed, if
`A_q` is the product of the `r-1` noncentral signs in arm `q`, then

```text
E(A_q|X)=rho X,
L_q=XA_q,
Law((L_q)_q|X)=nu_rho^tensor d.                        (3.2)
```

Every two-dimensional coordinate plane has the pointwise circuit

```text
product_(rows ell)L_ell=product_(columns ell)L_ell,    (3.3)
```

since both sides are the product of all cells in the plane.  Deleting one
line from (3.3) gives an exact decoder for its syndrome using the other
`2r-1` lines.  The decoder occupies all slabs in both directions, so neither
proper-slab product law applies to its complete support.  This is the
syndrome-circuit boundary identified abstractly in R-240.

Proper slabs add a different exact condition: for an old direction `q`,
the old-line fields in any proper collection of slabs of a fresh direction
are independent copies.  R-239's direction-selector soft field violates
this condition, whereas R-249's exposed hard tensor field satisfies it.
Theorem 2.1 shows that the two requirements are nevertheless compatible at
one finite square without exposing a hard coordinate.

## 4. Entropy ledger and why one depth is insufficient

Let a finite cell partition have entropy `h` and let the base line deficit
be

```text
delta=rh-H(lambda)>0.                                  (4.1)
```

The exact star entropy at depth `d` is

```text
H(star_d)=h+d[H(lambda)-h]
         =[1+d(r-1)]h-d delta.                         (4.2)
```

There are `r^d` cell-centered stars, and every cell belongs to exactly
`1+d(r-1)` of them.  Shearer's inequality therefore gives

```text
H(eta_d)
 <=r^d h-r^d d delta/[1+d(r-1)].                       (4.3)
```

This is only a fixed per-cell deficit tending to `delta/(r-1)`.  Proper
slabs give the lower recursion

```text
H(eta_d)>=(r-1)H(eta_(d-1)),                           (4.4)
```

whose per-cell lower bound decays as `((r-1)/r)^d`.  Thus (4.3) and (4.4)
are compatible.  Treating the `r^(d-1)` parallel line deficits as additive
would give a contradiction, but the hard tensor code reuses one high-order
secret across many lines and disproves that additivity.  A valid strict-soft
argument needs a quantitative no-reuse theorem whose hypothesis excludes
the hard/private tail without assuming a uniform maximal-correlation gap.

## 5. The dynamic datum not captured above

For an actual least-order row, the fields are not arbitrary projective
completions.  With `S_d=T^(times [r]^d)`, the same marked row satisfies

```text
eta_(d+1)
 =lim_m Law_(eta_d)((S_d^(p_i(m))Y)_(i in [r])).       (5.1)
```

The limit is ordinary after the previous depths/tests have been fixed; no
uniform rate or diagonal interchange is licensed.  R-249's hard field and
Theorem 2.1's finite soft square do not construct (5.1).  Conversely, the
currently proved star/slab identities do not turn (5.1) into independence
of an all-but-one-line circuit: that circuit uses every slab.

The active classification question is therefore:

> Does a countable-axis projective family satisfying (3.2), proper slabs at
> every face scale, and the literal same-sequence recursion (5.1) either
> have `rho=0` or produce a fixed deterministic norm-one line factor?

Without (5.1) this question is false at depth two by Theorem 2.1 and is not
settled by exchangeability alone.  A positive answer must also handle
standard kernels whose maximal correlation is one but unattained and the
high-rank private-secret examples of R-133.

## 6. Quantifier audit

1. The construction is a finite probability law and is not claimed to be
   an off-diagonal cluster or a counterexample to multiple mixing.
2. Its parameter `rho` is fixed and nonzero at depth two; no limit
   `rho->0` is substituted for the required ordinary time limit.
3. Star conditioning is on the full binary center, not a hidden refinement.
4. Proper slabs mean complete row/column arrays, not merely their parity
   variables.
5. Equation (5.1), if used later, must be proved for every chosen finite
   test in the correct nested order; axis exchangeability cannot be assumed
   for the complete ordered fields merely from commutativity of finite sums.
6. Any endpoint supplied by an infinite replica tail must be standardized
   to one fixed finite-role observable before R-099 can be invoked.

Status: active.  The finite strict-soft theorem is complete.  The all-depth
classification and the same-sequence standardization question remain under
audit.
