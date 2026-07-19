# Hostile audit of R-734: full Schur-weighted address complexity

## 0. Verdict

**ACCEPT.**  The frozen R-734 full-depth theorem is correctly typed and is
strictly stronger than the flat-mask result R-733.  Its key inequality is a
direct consequence of two different uses of the same full-depth multiplier
bound:

```text
late chamber:
  ||w Schur W_exact||_1
       <=||S_w:S_1->S_1|| ||W_exact||_1;

early chamber:
  sup |w|<=||S_w:S_1->S_1||,
  followed by one weighted Cauchy--Schwarz/HS budget.          (0.1)
```

The exact-kernel filter is already part of `W_exact` before the first line
is applied.  Thus no false monotonicity of nuclear norm under a support
restriction and no digitwise tensorization are used in the main theorem.

The result has four binding scope conditions.

1. A weight specified only on complete-injective entries needs one common
   full matrix extension with controlled norm.
2. The norm is controlled in every physical target cut that R-516 may choose.
3. The theorem concerns the complete-injective endpoint only; weighted
   collision sectors are outside R-478's canonical regrouping.
4. A direct unit Hilbert response has physical weight
   `N_d^r conjugate(g_d)q_d`, not the unscaled rank-one tensor.  Whole-
   rectangle CI support and physical flatness remain separate hypotheses.

With those conditions, the exponential escape conclusion and its exact
`epsilon (d+1)^(-1/2) exp(kappa_r d)` ledger are correct.  R-734 supplies an
upper endpoint/complexity obstruction, not an origin-to-response lower frame
and not Route B.

---

## 1. Frozen integrity and dependencies

The audited frozen files are

```text
2edf01cd513e3caabec8d6b617e32ff9a6293f16c3b8e94c0c55584e5cbe7399
  weighted_address_complexity_r734.md

af7f30829c9d32c4d83daf97b323591778c8a6d94a0f17f97aa555e0252588a0
  verify_r734_weighted_address_complexity.py

a87c4e3186c0a08bc17b00b12d1ee15a5f66e561944af0f9705217fd8a54f9db
  weighted_address_complexity_r734.sha256
```

The manifest and upstream checker pass.  The R-733 payload-uniformity
manifest/checker also pass.  This audit leaves every frozen primary file
untouched.

---

## 2. Full-depth multiplier typing

Fix target role `a`.  The same occurrence tensor is matricized as

```text
row    =the two complete words in role a,
column =the complete words in all remote occurrences.          (2.1)
```

For a displayed extension of `w_d`, let `S_(w,a)` be entrywise
multiplication on this rectangular trace class.  R-734 defines

```text
Lambda_S(w_d)=max_a ||S_(w,a):S_1->S_1||.           (2.2)
```

Testing on a matrix unit proves

```text
sup_phi |w_d(phi)|<=Lambda_S(w_d).                  (2.3)
```

This is exact for rectangular matrices as well as square ones.  It is the
only input about the weight needed by the early chamber.

The maximum over `a` is essential.  R-516 selects `a=a(pi)` from the suffix
partition, and a tensor which is rank one in one convenient cut need not be
rank one, or have a comparable Schur norm, after rerooting.  R-734 Sections
3, 4.1, and Firewall 3 retain this condition.  The headline reference to
rank-one target/remote weights must therefore be read together with the
all-relevant-cuts condition in Section 4.1; one-cut rank one alone is not a
hypothesis of the endpoint theorem.

---

## 3. Exact-kernel extension audit

For fixed first-separation data `(d,ell,pi)`, R-516 first constructs the
unweighted exact chamber mask

```text
W_exact=W_(d,ell,pi),
||W_exact||_1<=r |pi|! r^(-(ell-1)/2).              (3.1)
```

The factor `|pi|!` in (3.1) already pays for the quotient-Moebius
exact-kernel Schur filter.  R-734 then forms

```text
W_exact[w]=S_(w,a(pi))(W_exact).                    (3.2)
```

By the definition of the operator norm,

```text
||W_exact[w]||_1
 <=Lambda_S(w_d) r |pi|! r^(-(ell-1)/2).            (3.3)
```

This order is decisive.  The proof does not restrict an arbitrary weighted
matrix and then assume that its trace norm decreases.  It applies one
bounded Schur map to a matrix whose exact-support nuclear norm has already
been certified.

If `w_d` is initially given only on injective occurrence maps, its values on
noninjective maps are irrelevant to (3.2), but they are relevant to the norm
in (2.2).  A common extension is therefore a genuine cost, not notation.
For every common extension the endpoint is unchanged and (3.3) holds.
Taking the infimum of the maximum in (2.2) over all common extensions is
licensed without assuming attainment: an inequality valid for every
extension remains valid after taking the infimum of its right side.

Separate cutwise extensions would give a different gauge.  The frozen report
uses one displayed occurrence function and its simultaneous matricizations,
which is the safe, stronger convention.

Entrywise boundedness is insufficient.  For a Sylvester Hadamard matrix
`H_n`, the multiplier with symbol `H_n` sends `J_n/n`, of nuclear norm one,
to `H_n/n`, of nuclear norm `sqrt(n)`.  Tensor powers make this loss
exponential.  The audit checker verifies this exact stress and thereby tests
the necessity of the full `S_1->S_1` norm.

---

## 4. Late physical pairing

After (3.3), R-734 pairs the mask once against the already completed
target-versus-remote physical cochannel.  Its operator norm is at most one;
the role-dependent moving local payloads contribute the uniform R-733 scale.
Therefore

```text
|D_(d,ell,pi)[w;h]|
 <=C_(r,B)Lambda_S(w_d)|pi|!r^(-(ell-1)/2).         (4.1)
```

All row limits have been completed before `w_d` acts.  The target depends on
the finite partition `pi`, not on a digit map or active row.  There is one
cochannel pairing, not one contraction budget per history.

The fixed ordered/unordered factor `2^(r/2)` and fixed payload normalization
from R-516 are absorbed in `C_(r,B)`.  They do not change either the
`N_d^r` response scaling or the exponential depth ledger.

---

## 5. Early weighted Hilbert--Schmidt audit

R-506 supplies an exact surviving support `S` and one coefficient field
whose squared entries obey a single Hilbert--Schmidt budget.  Coefficients
outside `S` are literally zero.  On `S`, (2.3) gives

```text
sum_(alpha in S)|w_alpha c_alpha|
 <=(sum_S |w_alpha|^2)^(1/2)
   (sum_S |c_alpha|^2)^(1/2)
 <=Lambda_S(w_d) sqrt(|S|) ||c||_2.                (5.1)
```

Thus the support automaton and its exponential entropy gap are unchanged;
the complete early bound is multiplied once by `Lambda_S(w_d)`.  Arbitrary
phases or dependence of `w_d` on the whole address history do not invalidate
(5.1).  No factorization of the weight is used.

This argument would not extend the collision theorem: R-478 needs its
canonical source-address sum, not merely an HS support budget.  R-734
Firewall 1 correctly restricts the new theorem to the complete-injective
endpoint.

---

## 6. Balancing and the pointwise epsilon ledger

Both early and late estimates carry the same multiplier
`Lambda_S(w_d)`.  Balancing at the R-516 value

```text
theta_r=delta_r/(delta_r+2log r),
kappa_r=delta_r log r/[2(delta_r+2log r)]>0         (6.1)
```

and summing finitely many partitions gives

```text
|D_d^inj[w_d]|
 <=C sqrt(d+1) exp(-kappa_r d)Lambda_S(w_d).        (6.2)
```

R-734 assumes the pointwise lower bound `|D_d|>=epsilon` on an infinite set
`J`, rather than only a borderline limsup statement.  Rearranging (6.2) for
every `d in J` gives exactly

```text
Lambda_S(w_d)
 >=(epsilon/C)(d+1)^(-1/2)exp(kappa_r d).           (6.3)
```

There is no missing factor of `d+1`: the polynomial loss is its square root.
Replacing it by `(d+1)^(-1)` would be a weaker but unnecessary corollary.
The audit checker independently recomputes the early/late exponent equality
and (6.3) over several arities and depths.

---

## 7. Concrete subclasses

### 7.1 Role-product full-depth weights

For a role product

```text
w(phi)=product_(i<r)u_i(phi(i,0),phi(i,1)),         (7.1)
```

every target cut is rank one.  Its Schur map is left/right diagonal
multiplication and

```text
Lambda_S(w)<=product_i||u_i||_infinity.             (7.2)
```

The audit checker reshapes one common role tensor through every target cut
and verifies rank one and the product norm.  An arbitrary target/remote rank
one tensor has the same formula only in its displayed cut; it still has to
meet (2.2) after all rerootings.

### 7.2 Digitwise completely contractive factors

For the digitwise representation in frozen R-734 (4.5), each one-digit
Schur multiplier is assumed **completely** trace-class contractive in every
physical cut.  Tensor amplification and composition then preserve norm at
most one, and finite linear combination gives

```text
Lambda_S(w_d)<=sum_k |c_(k,d)|.                    (7.3)
```

This is a sufficient subclass, not an ingredient in the proof of the
full-depth theorem.  The word ``completely'' is necessary: a level-one norm
bound on an arbitrary finite trace-class map is not silently tensorized.
Rank-one digit symbols are elementary completely contractive examples.

---

## 8. Response normalization and CI support

Let the target index have size `N_d^2` and the remote index size
`N_d^(2r-2)`.  In one fixed ordered coefficient convention,

```text
<B_d q_d,g_d>
 =sum_(row,column) B_d(column,row)
       q_d(row) conjugate(g_d(column)).             (8.1)
```

Since the physical endpoint carries `N_d^(-r)`, equality with (8.1) on the
complete-injective selector requires

```text
w_d(row,column)
 =N_d^r q_d(row)conjugate(g_d(column)).             (8.2)
```

The audit checker verifies (8.1)--(8.2) exactly on finite complex arrays.
For flat Hilbert unit vectors,

```text
|q(row)|=N_d^(-1),
|g(column)|=N_d^(-(r-1)),
```

so (8.2) is the unit flat mask.  For concentrated unit vectors it contains
an entry of size `N_d^r`.  In other target cuts its Schur norm may be still
larger unless additional role-product structure is available.  Therefore
rank one and Hilbert normalization alone do not imply a useful
`Lambda_S` bound.

Equation (8.1) equals the R-734 endpoint only if the whole nonzero Cartesian
coefficient rectangle lies in the complete-injective selector, or after an
explicit selector is inserted.  This is exactly R-731's CI-atom condition.
R-734 neither creates that support property nor compares `Lambda_S` with
`pi_CI` or R-720's representation coefficient mass.

---

## 9. Reproducibility and final scope

The companion hostile checker verifies:

1. frozen hashes, both manifests, and both upstream R-733/R-734 checkers;
2. exact Hadamard growth showing `sup|w|` is insufficient late;
3. weighting after an exact injective selector by rank-one contractions;
4. the weighted early Cauchy--Schwarz/HS inequality;
5. common-tensor rank-one structure through every physical role cut;
6. the physical `N_d^r conjugate(g)q` normalization, including flat and
   concentrated extremes;
7. digitwise rank-one complete-contraction tensorization and finite-mixture
   variation;
8. the exact R-516 rate and pointwise epsilon rearrangement;
9. every extension, cut, collision, chronology, and lower-frame firewall
   used in this verdict.

Status: hostile audit completed; frozen R-734 accepted.  It proves that a
nondecaying weighted complete-injective endpoint must have exponentially
large full-depth occurrence-mask Schur complexity.  It does not prove that a
raw one-`T` defect supplies any such endpoint or a subexponential weight.
