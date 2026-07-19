# Second independent hostile audit of R-700

Primary audited:

```text
same_source_face_sandwich_r700.md
SHA-256 643dc84f69cf794cdbcb2dde25cfbdbb7514caf63688ab67807c541f2f4e82a4
```

Primary checker:

```text
verify_r700_same_source_face_sandwich.py
SHA-256 5346e6b742cbe86e064a9beb5eb2d6c81b7a768e7580dfdd6130f8b205f7668a
```

## Verdict: ACCEPT in the explicitly stated conditional scope

The face-sandwich theorem is valid for a bounded Walsh pair relation which
already lives in the actual oldest-innermost role grouping of one literal
ordered hierarchy.  It does not exchange nested limits, infer productness
of newest faces, or identify a synchronized square with an independently
resampled Markov square.  The weight, width, recursive moment, and `L2`
constant ledgers are correct.

The scope clauses are essential.  This audit does **not** promote an
arbitrarily rematricized norm-one vector to the required oldest-role Walsh
relation, does not expose a hard line from a soft crossed value, and does
not give a uniform moving-depth obstruction if the payload sign itself can
approach a constant.  The primary report states all three restrictions.

---

## 1. Internal face deletion

Write the axes of `eta_D` from newest to oldest.  The claimed identity

```text
(pi_(q,a))_* eta_D=eta_(D-1)                         (1.1)
```

is correctly proved in both cases.

* On the newest axis, a finite graph face is one common diagonal translate
  of the source array.  Invariance removes it before any limit.
* On an older axis, restriction commutes with the diagonal action and graph
  map.  Applying the induction hypothesis before the one ordinary outer
  weak limit gives the inherited `eta_(D-1)` law.

Composing (1.1) fixes a whole axis block at a word and leaves the remaining
axes in inherited order.  Coordinate restrictions commute pointwise.  This
is projectivity of one marginal at a time; it asserts no independence among
two or more complete newest faces.  Therefore it does not invoke the false
outer-product step isolated by R-435.

If a relation holds almost surely under the face marginal, composing it
with the face map gives an almost-sure relation under the ambient law.  A
finite collection of such pullbacks coexists by intersecting their
full-measure preimages.  No common conditional kernel or joint face-product
law is required for this operation.

---

## 2. Oldest-role typing and the two exponents

In `eta_(2d+1)`, write a cell as

```text
(u,v,i),       u,v in [r]^d, i in [r],              (2.1)
```

where `i` is the actual oldest role axis.  Both sandwich constructions
retain this same axis.

1. Fix the newest `u` block at each of the two words in `supp(a_0)`.
   The remaining `(v,i)` face has the inherited ordered law
   `eta_(d+1)`.  Multiplication gives, in role `i`,

   ```text
   supp(a_0) times supp(a_i).                        (2.2)
   ```

2. Fix the middle `v` block at the same two words.  The remaining `(u,i)`
   axes are still in the inherited newest-to-oldest order and again have
   law `eta_(d+1)`.  Multiplication gives

   ```text
   supp(a_i) times supp(a_0).                        (2.3)
   ```

Thus the exponents are literally `a_0 tensor a_i` and
`a_i tensor a_0`; the second is not obtained by permuting two limit axes.
The distinction matters: an abstract occurrence rematricization need not
leave `i` as the physical oldest role.  Theorem 3.1 correctly excludes that
case unless a separate typing step first realizes the vector as a bounded
Walsh phase in this cochannel cut.

---

## 3. Coexistence, cancellation, and the proper marginal

Only four pulled-back identities are used.  Their constants are both
squared, so either original sign `sigma=+1` or `sigma=-1` becomes `+1` in
each sandwich direction.

For target role zero the two supports are both

```text
supp(a_0) times supp(a_0),                           (3.1)
```

and cancel in `F_2` when the sandwich relations are multiplied.  For a
remote role `i`, the residual is exactly

```text
b_i=a_0 tensor a_i+a_i tensor a_0.                  (3.2)
```

The remote roles `1,...,r-1` are a proper family of the actual oldest
slabs.  Their law is therefore

```text
eta_(2d)^(tensor(r-1)),                              (3.3)
```

not a relative product inserted after disintegration.  Independence and
the unit-modulus product relation imply

```text
1=product_(i>0)|E chi_(b_i)|,                       (3.4)
```

so each residual character is deterministic.  This is the only point at
which a joint product law is used, and it is used in the certified oldest
direction.

The inheritance proof for (3.3) is also sound.  At a finite graph stage a
single deterministic graph map acts separately on independent oldest
slabs; functions of independent inputs remain independent.  Each marginal
graph image has the common weak limit `eta_D`, so the finite product has
limit `eta_D` to the corresponding finite tensor power.  No uniformity in
moving test functions and no reversal of limits is hidden here.

---

## 4. Thin support and exact moments

If all `a_i` are pair incidences and the `2r` complete occurrence addresses
are globally injective, the role supports are pairwise disjoint.  Therefore
the rectangles in (3.2) are disjoint and

```text
b_i !=0,        wt(b_i)=8.                           (4.1)
```

In every one of the `2d` chronological axes, its labels come from the four
words in `supp(a_0) union supp(a_i)`, hence

```text
width_q(b_i)<=4.                                    (4.2)
```

For `r>=5`, this is strictly less than `r` in every axis, exactly the
hypothesis of R-697's recursively oldest-slab theorem.

The stronger moment formula

```text
E_(eta_D) chi_beta=(E_mu z)^wt(beta)                 (4.3)
```

is correct.  Cutting the currently oldest axis sees a proper set of labels;
proper-slab productness factors the moment.  Every nonempty slice remains
thin in all inherited axes, and iterating reaches one-cell moments.  The
slices partition the support, so their weights add without multiplicity.
For (4.1), (4.3) gives `m_z^8`, uniformly in `d`.

This proves the exact contradiction without a full-support or
`constant => zero exponent` inference.  It is precisely the conditional
kernel repair permitted by R-697.

---

## 5. Approximate relations and constants

Let the original `L2` defect be at most `epsilon`.  Each pulled-back copy
has the same norm.  Multiplying the two copies in one sandwich direction
costs at most `2 epsilon`; multiplying the two sandwich outputs costs at
most

```text
||R-1||_2<=4 epsilon.                               (5.1)
```

This follows from the pointwise unit-phase telescope and the `L2` triangle
inequality; no independence is used to estimate the error.

Using (3.3) and (4.3),

```text
E R=m_z^(8(r-1)).                                   (5.2)
```

The exponent is even, so (5.1) implies exactly

```text
1-|m_z|^(8(r-1))<=4 epsilon.                        (5.3)
```

The bound is independent of the depth and address words.  It therefore
handles moving depths with one fixed nondegenerate payload.  For a fixed
finite role-specific family, the same proof gives the displayed product
of eighth powers.

This uniformity does not extend to a payload sequence with
`|E z_d|->1`; then the left side of (5.3) can vanish.  Nor does the report
claim uniformity over arbitrary endpoint-dependent Walsh alphabets without
first freezing their finite payload characters.  These are genuine
requirements of the earlier extraction step, not defects in (5.3).

---

## 6. R-435 and R-500 conflict audit

### R-435

R-435 distinguishes newest outer faces, which carry recursive embeddings
but are not jointly product, from oldest innermost slabs, whose proper
families are product.  R-700 respects this split:

```text
newest/middle faces: used only through individual marginal projectivity;
oldest slabs:        used only for the proper-family factorization.   (6.1)
```

No claim combines both properties in one axis family.  Deleting a middle
axis is a coordinate projection, not a permutation past a weak-limit axis.

### R-500

R-500's obstruction concerns replacing a synchronized same-source
completion coupling by an independent conditional-kernel product, and it
persists for a general hard factor decoder.  R-700 performs neither
operation.  A literal abelian Walsh product relation is already an
almost-sure scalar identity on every pulled-back face; multiplication and
`F_2` cancellation are performed before any disintegration.  Only after
the target cancels is the already certified oldest-slab marginal factored.

This does not refute R-500's nonmedial/typed stresses.  General Latin or
nonabelian hard decoders do not admit the Walsh rectangle cancellation, and
an abstract resampled Markov hard vector is outside R-700 until literal
oldest-role provenance has independently been established.

---

## 7. Auxiliary diagonal lemma and checker

Lemma 4.1 is auxiliary and is not used in Theorems 3.1 or 5.1.  Its finite
diagonal selection is nevertheless consistent: choose nested indices in
the order required to approximate the iterated moment, imposing at each
later choice a row-gap larger than the bounded contribution of already
fixed indices.  For two distinct words, the last selected differing
coordinate dominates; all still later selected coordinates have equal
labels and cancel.  This proves pairwise separation of the scalar times
without identifying complete face algebras or changing the ordered limit.

The frozen manifest passes.  Running the primary checker gives

```text
R-700 same-source face-sandwich ledgers: PASS
generic disjoint pairs: target cancellation, wt=8, width<=4 for r=3..8
r=5 P/Q complete addresses: literal residual ledger PASS
recursive thin factorization: eight leaves and a uniform L2 floor PASS
eight-cell threshold: 7-wise-product even-parity sharpness PASS
```

The checker correctly limits itself to finite Walsh bookkeeping; the
analytic projectivity and provenance steps are proved in the report and
were audited above rather than inferred from code.

---

## 8. Final classification

**ACCEPT** the following implication for every `r>=5`:

```text
literal finite-level hard sign-Walsh pair relation in the actual
oldest-role eta_(d+1) cut
+ globally injective complete pair addresses
+ fixed nondegenerate payload
=> exact contradiction, and a depth-uniform positive L2 error floor.  (8.1)
```

Do **not** register any of the stronger statements:

```text
an arbitrary rematricized norm-one pair vector has the required typing;
a soft crossed response exposes a hard Walsh line;
the conclusion is uniform over payloads tending to constants;
general hard factor/Latin decoders obey the same cancellation;
R-700 by itself proves multiple mixing.                              (8.2)
```

The primary report expressly disclaims (8.2).  Subject to that exact
frontier, no theorem-level defect was found.
