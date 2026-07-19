# R-709 — robust rounding of a physically exposed quadratic hard line

## 0. Verdict

Once the missing exposure theorem supplies genuinely honest quadratic
payloads, the terminal hard branch is quantitatively closed.

Fix `r>=5`.  Let `lambda` be an `r`-role law whose every proper role family
has its product marginal, and whose one-role marginals are the fair product
cubes on the displayed physical address signs.  In each role let

```text
Q_i=sum_e c_(i,e) chi_e,       ||Q_i||_(L2(beta_i))=1        (0.1)
```

be a homogeneous quadratic.  Assume the product relation is physically
typed in the actual oldest-role cochannel and has defect

```text
||product_(i<r)Q_i-sigma||_(L2(lambda))<=epsilon.            (0.2)
```

**Physical-hierarchy premise (normative).**  The law `lambda` is not an
arbitrary proper-product role law.  It is the joint law of the displayed
finite sign coordinates extracted from the actual oldest slabs of one
literal `eta_(d+1)` in a recursively proper ordered hierarchy.  The
original and rounded product relations are functions on that same
`eta_(d+1)`; arbitrary-face projectivity realizes their four pulls in
`eta_(2d+1)`, and every proper family of oldest slabs there has product
marginal `eta_(2d)^(tensor |J|)`.  In each role, every displayed address
variable is the copy at a complete word of one fixed centered one-cell
Walsh sign (fixed across the address words used by that role).  The fair
product cube `beta_i` refers only to this exposed finite address vector; it
neither asserts that the whole `eta_d` slab is iid nor replaces the ordered
face hierarchy.  Without this premise, the static density
`1+product_i H_i` is an exact counterexample to (0.4).

Put

```text
eta=max_i |||Q_i|-1||_(L2(beta_i))^2.                        (0.3)
```

For `eta` below R-703's universal threshold, suppose additionally that:

1. if the R-703 rounding gives a C4 in some role, the hard relation may be
   rerooted to that role in the literal face hierarchy required by R-707;
2. if every rounded payload is a pair monomial, their complete pair
   addresses are globally injective as required by R-700.

Then

```text
epsilon + r (2r-1)^r sqrt(2 eta) >= 1/256.                   (0.4)
```

Thus no fixed-`r` sequence can have both `epsilon->0` and `eta->0`.

The theorem is deliberately conditional on the **fair product one-role
marginal** of the exposed finite address cubes.  An arbitrary literal
`eta_d` slab need not be a product cube and does not automatically satisfy
the hypercontractive estimate used below.  Producing the honest marginal,
physical typing, and fixed payload is part of the missing R-708 exposure
bridge, not a conclusion of this note.

Choosing a C4 role as target means only selecting or reindexing an oldest
slab inside this same literal relation.  It is not occurrence
rematricization and it does not permute chronological axes.

---

## 1. Rounding every role

R-703 gives, for each role, an exact Boolean homogeneous quadratic `H_i`
which is either a signed pair monomial or a frustrated signed C4 and obeys

```text
||Q_i-H_i||_2^2<=2 eta.                                 (1.1)
```

Every `H_i` is a sign.  The rounding is role-local and uses the honest fair
cube marginal `beta_i`; it does not yet assert a relation among the `H_i`.

For a degree-at-most-two polynomial `F` on the fair cube, the standard
Bonami hypercontractive inequality gives, for `p>=2`,

```text
||F||_p<=(p-1)||F||_2.                                 (1.2)
```

At `p=2r`,

```text
||Q_i||_(2r)<=2r-1,
||Q_i-H_i||_(2r)<=(2r-1)sqrt(2 eta),
||H_i||_(2r)=1.                                      (1.3)
```

These are marginal estimates only.

---

## 2. Hölder works under an arbitrarily dependent role law

For arbitrary role-local functions `f_i`, generalized Hölder under
`lambda` gives

```text
||product_i f_i||_(L2(lambda))
 <=product_i ||f_i||_(L(2r)(beta_i)).                 (2.1)
```

Indeed, apply Hölder with exponent `r` to the functions `|f_i|^2`; their
one-role expectations are computed in `beta_i`.  No independence of all
`r` roles is assumed.

Telescope in the fixed order

```text
product_i Q_i-product_i H_i
 =sum_(k=0)^(r-1)
   (product_(j<k)Q_j)(Q_k-H_k)(product_(j>k)H_j).     (2.2)
```

Equations (1.3) and (2.1) give

```text
||product_i Q_i-product_i H_i||_2
 <=sum_k (2r-1)^(k+1)sqrt(2 eta)
 <=r(2r-1)^r sqrt(2 eta).                            (2.3)
```

Combining with (0.2), the rounded sign relation has defect at most

```text
epsilon_H:=epsilon+r(2r-1)^r sqrt(2 eta).             (2.4)
```

---

## 3. The exact terminal alternatives

If at least one `H_i` is a signed C4, reroot to that role.  R-707 applies
to the physically inherited four-face relation and gives

```text
epsilon_H>=1/256.                                    (3.1)
```

Remote rounded payloads may be monomials or C4s and may overlap; R-707
uses only that they are signs.

If no `H_i` is a C4, every role is a pair monomial.  Under global complete-
address injectivity, R-700's quantitative sandwich with centered Walsh
payload gives

```text
epsilon_H>=1/4.                                      (3.2)
```

The smaller universal terminal floor is therefore `1/256`.  Inserting
(2.4) proves (0.4).

### Theorem 3.1 (robust exact-class endpoint)

At every fixed `r>=5`, honest fair-cube quadratic payloads whose Boolean
defects tend to zero cannot support a physically typed hard-relation defect
tending to zero, provided the C4 branch is physically rerootable and the
all-monomial branch retains global complete-address injectivity.

---

## 4. Exact frontier

R-709 removes a possible stability gap after quadratic exposure.  It does
not prove the exposure itself.  The first missing implication remains

```text
honest R-701 value approaching one
  -> fixed physical oldest-role quadratic payloads Q_i
     with fair product marginal, eta_i->0, relation defect->0,
     and the required rerooting/injective typing.                  (4.1)
```

The abstract R-703 stress shows that scalar value one without this
calibration need not make `eta` small.  R-699/R-704 show that even a valid
payload family may escape every fixed finite addressed algebra.  Those are
the two earlier global gaps.

No positive-time ordering, Cesaro replacement, or weakening of the
arbitrary signed pairwise-separated row quantifier appears in this
terminal estimate.

**Status.**  Conditional robust terminal inequality proved; independent
audit pending.
