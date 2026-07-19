# R-700 — the same-source face sandwich and quantitative thin Walsh endpoint

## 0. Verdict

Fix an invertible p.m.p. transformation `T`, an arbitrary signed marked row

```text
p(m)=(p_0(m),...,p_(r-1)(m)),
min_(i!=j)|p_i(m)-p_j(m)| -> infinity,                 (0.1)
```

and the literal ordered one-`T` hierarchy `(eta_d)` made by reusing this
same row.  This note resolves the common-square question at the exact scope
in which a **literal finite-level Walsh pair line** has already been
obtained.

The central point is a face sandwich which does not exchange two limits.
Suppose, at some finite depth `d`, that the oldest-role joining
`eta_(d+1)` contains the hard sign relation

```text
product_(i<r) chi_(a_i)(X_i)=1,                       (0.2)
```

where `a_i` is a two-cell incidence vector on `[r]^d`.  In
`eta_(2d+1)`, with coordinates written

```text
(u,v,i) in [r]^d times [r]^d times [r],               (0.3)
```

multiply pullbacks of (0.2) first over the two new-block faces indexed by
`supp(a_0)`, and then over the two middle-block faces indexed by
`supp(a_0)`.  The two resulting relations coexist in the **same literal
ordered law** and have role-`i` exponents

```text
a_0 tensor a_i,                a_i tensor a_0.         (0.4)
```

This uses only arbitrary-face projectivity and commutation of coordinate
deletions.  It uses neither axis permutation, reversal of nested limits,
nor independent Markov resampling.  The oldest remote-role slabs in this
same `eta_(2d+1)` law are product, and their one-role marginal is the
literal recursively proper `eta_(2d)` law.  Consequently R-697 applies:
for `r>=5`, globally disjoint pair addresses make

```text
b_i=a_0 tensor a_i+a_i tensor a_0                     (0.5)
```

nonzero and thin in every chronological coordinate, while the face
cancellation makes its character deterministic.  This is impossible.

Thus the conditional arrow

```text
literal finite-level hard Walsh pair line
 + globally injective complete addresses
 -> contradiction,                                      (0.6)
```

is proved for every `r>=5`.  In particular, a separate equality between an
independently resampled Markov square and a synchronized finite graph
square is not needed for a literal relation already living in an ordered
`eta_(d+1)`.

The recursive thin-sector argument is in fact quantitative.  If
`m_z=E_mu z`, then every character whose support uses fewer than `r` labels
in every chronological axis has the exact moment

```text
E_(eta_D)chi_beta=m_z^wt(beta).                       (0.7)
```

Consequently an approximate hard line, even at a depth which moves, obeys

```text
1-|m_z|^(8(r-1)) <= 4 epsilon,                         (0.8)
```

for one fixed nondegenerate base sign `z`, where `epsilon` is the `L2`
norm of the original hard-line defect.  Hence errors cannot tend to zero
for any `r>=5`.  No additional eightfold-mixing hypothesis is needed.

The remaining firewall is exact.  This note does not extract a fixed hard
pair line from the original bad row, does not turn a soft normalized value
one into such a line, and does not prevent the payload itself from moving
toward a deterministic sign.  It therefore does not by itself prove
multiple mixing.

---

## 1. The ordered hierarchy and arbitrary-face projectivity

Put `I_d=[r]^d`, with `I_0` a singleton, and let `S_d` be the diagonal
action of `T` on `X^(I_d)`.  The graph recursion is

```text
Gamma_(d,m)z=(S_d^(p_i(m))z)_(i<r),
eta_(d+1)=lim_m (Gamma_(d,m))_*eta_d.                 (1.1)
```

All limits are ordinary weak limits along one already selected
subsequence.  The coordinate order is newest to oldest.  For an axis `q`
and a label `a`, let

```text
pi_(q,a):X^(I_D)->X^(I_(D-1))                         (1.2)
```

delete axis `q` after fixing its label to `a`.

### Lemma 1.1 (all face deletions are literal)

For every `D>=1`, every chronological axis `q`, and every `a in [r]`,

```text
(pi_(q,a))_*eta_D=eta_(D-1).                          (1.3)
```

Repeated face restrictions commute as coordinate maps.  In particular,
deleting any prescribed block of `h` axes from `eta_D` leaves the ordered
law `eta_(D-h)` on the axes which remain, in their inherited order.

#### Proof

For the newest axis, a face of the finite graph in (1.1) is
`S_(D-1)^(p_a(m))z`.  Since `eta_(D-1)` is invariant under `S_(D-1)`, its
law is exactly `eta_(D-1)` before taking a limit.

For an older axis, restriction commutes literally with both the diagonal
action and the graph map:

```text
pi_(q,a) Gamma_(D-1,m)
 =Gamma_(D-2,m) pi_(q-1,a),                           (1.4)
```

after the evident coordinate identification.  Induction and weak
convergence give (1.3).  Two restrictions merely fix two different tuple
coordinates, so they commute pointwise.  No two weak limits have been
interchanged.  QED.

At a finite physical multi-index stage the same fact is even more
transparent.  A cell word `w=(w_1,...,w_D)` sits at time

```text
tau_w=sum_(q=1)^D p_(w_q)(m_q).                       (1.5)
```

Fixing `w_q=a` adds the same integer `p_a(m_q)` to every retained cell.
`T`-invariance removes that common translation.  This observation is
valid for negative, positive, and interlaced marked times alike.

### Oldest-slab properness

The additional physical property used below is the registered one:
viewing `eta_(D+1)` as an `r`-joining of its oldest innermost slabs,

```text
every proper family of oldest slabs has law
             tensor eta_D.                           (1.6)
```

Only this certified oldest direction is used.  No product assertion is
made for a proper family of newest complete faces.

For completeness, (1.6) is inherited without a limit exchange.  At the
base it is the proper-role marginal of the least-failed joining.  At a
finite next graph stage, `Gamma_(D,m)` acts separately on every oldest
slab.  A proper family which was a product therefore remains the product
of its graph images, and the ordinary weak limit is the product of their
common limiting marginal.  Induction gives (1.6) at every depth.

---

## 2. The face-sandwich theorem

Let `z:X->{-1,+1}` be the fixed one-cell Walsh sign.  For
`a in F_2^(I_d)`, write

```text
chi_a(x)=product_(u:a(u)=1) z(x_u).                   (2.1)
```

Regard `eta_(d+1)` as an oldest-role joining of arrays
`X_0,...,X_(r-1)`, each with law `eta_d`.

### Theorem 2.1 (literal same-source face sandwich)

Assume that, for fixed vectors `a_0,...,a_(r-1)` in `F_2^(I_d)` and a
constant `sigma in {+-1}`,

```text
product_(i<r) chi_(a_i)(X_i)=sigma
                                      eta_(d+1)-a.s.  (2.2)
```

Let `a_0` have weight two.  Then the single ordered law `eta_(2d+1)`
contains both almost-sure relations

```text
product_(i<r) chi_(a_0 tensor a_i)(Y_i)=1,            (2.3)

product_(i<r) chi_(a_i tensor a_0)(Y_i)=1,            (2.4)
```

where `Y_i` is the oldest role-`i` slab, with law `eta_(2d)`.  All face
maps used in (2.3)--(2.4) are restrictions of this one common source.

#### Proof

Write a cell of `eta_(2d+1)` as `(u,v,i)`, with `u,v in I_d` and the
oldest role `i in [r]`.

Fix `u` and delete the whole newest `d`-axis block at the word `u`.
Lemma 1.1 says that the remaining `(v,i)` face has law `eta_(d+1)`.
Pull (2.2) back to this face.  Do this for the two words in
`supp(a_0)` and multiply the two identities.  The scalar constant becomes
`sigma^2=1`.  In role `i`, the resulting exponent is

```text
supp(a_0) times supp(a_i),                            (2.5)
```

which is `a_0 tensor a_i`.  This proves (2.3).

Now fix `v` and delete the whole middle `d`-axis block at the word `v`.
The inherited coordinate order on the remaining axes is `(u,i)`, and
Lemma 1.1 again gives the law `eta_(d+1)`.  Pull back (2.2) over the two
words in `supp(a_0)` and multiply.  Again the scalar constant is
`sigma^2=1`, and the role-`i` support is now

```text
supp(a_i) times supp(a_0),                            (2.6)
```

which proves (2.4).

There are only four pulled-back identities, so one may intersect their
full-measure sets.  The face restrictions commute literally.  At no point
was an axis permuted or a limit reversed.  QED.

### Corollary 2.2 (the residual lives over a literal recursively proper law)

Multiplying (2.3) and (2.4) cancels the target role, because its exponent
appears twice as `a_0 tensor a_0`.  Hence

```text
product_(i=1)^(r-1) chi_(b_i)(Y_i)=1,
b_i=a_0 tensor a_i+a_i tensor a_0.                   (2.7)
```

By (1.6), `(Y_i)_(i=1)^(r-1)` has law
`eta_(2d)^(tensor(r-1))`.  Therefore every `chi_(b_i)(Y_i)` is almost
surely constant.  Indeed

```text
1=product_(i=1)^(r-1)|E_(eta_(2d)) chi_(b_i)|.        (2.8)
```

Every one-role marginal in (2.8) is the literal ordered `eta_(2d)`, not a
relative product of independently sampled conditional kernels.

---

## 3. Exact finite-level hard endpoint for `r>=5`

Assume now that every `a_i` is a pair incidence and that the complete
occurrence addresses are globally injective.  Thus the two-point supports
of distinct roles are disjoint.  For `i!=0`,

```text
supp(a_0 tensor a_i)=supp(a_0) times supp(a_i),
supp(a_i tensor a_0)=supp(a_i) times supp(a_0).       (3.1)
```

The rectangles are disjoint, so

```text
b_i!=0,                         wt(b_i)=8.             (3.2)
```

In every one of the `2d` chronological coordinates, the support uses at
most the labels carried by the four words in
`supp(a_0) union supp(a_i)`.  Hence

```text
width_q(b_i)<=4                 for every q.           (3.3)
```

The family `(eta_0,...,eta_(2d))` has the recursively inherited oldest-
slab properness required by R-697, and the base sign is nondegenerate.
For `r>=5`, (3.3) is strict in every axis.  R-697 Theorem 2.1 therefore
gives

```text
b_i notin K(eta_(2d)).                                (3.4)
```

This contradicts Corollary 2.2.

### Theorem 3.1 (finite-level hard Walsh exclusion)

For every `r>=5`, no literal ordered one-`T` hierarchy can contain (2.2)
at a finite depth with globally injective pair addresses.

This theorem consumes exactly the hard-line hypothesis used in the
R-693/R-697 branch.  It does not assert that a soft crossed aggregate
exposes such a finite-level line.

There is a typing requirement here.  The arrays `X_i` in (2.2) must be the
actual distinguished **oldest innermost role slabs** of `eta_(d+1)`, so
that (1.6) is their physical proper-product marginal.  A norm-one vector
obtained only after an arbitrary occurrence rematricization, with no
honest oldest-role probability grouping, is outside Theorem 3.1.  Thus the
R-693/R-502 bridge still has to expose its pair line in this physical
cochannel cut; once it does, no further common-square provenance theorem is
needed.

### Lemma 3.2 (exact quantitative thin-sector factorization)

Put

```text
m_z=E_mu z,                         |m_z|<1.           (3.5)
```

Under the recursively proper oldest-slab laws (1.6), every
`beta in F_2^(I_D)` satisfying

```text
width_q(beta)<r                  for every axis q      (3.6)
```

obeys the exact formula

```text
E_(eta_D)chi_beta=m_z^wt(beta).                       (3.7)
```

#### Proof

Induct on `D`.  At `D=0`, the assertion is the definition of `m_z`, with
the empty character interpreted as one.  At positive depth, let `J` be the
set of nonempty oldest-axis slices `beta_j`.  Condition (3.6) makes `J` a
proper subset of `[r]`.  By (1.6),

```text
E chi_beta=product_(j in J) E chi_(beta_j).           (3.8)
```

Every slice remains thin in every inherited coordinate.  Induction turns
the right side into

```text
product_(j in J)m_z^wt(beta_j)=m_z^wt(beta).          (3.9)
```

QED.

R-697's qualitative kernel theorem is the modulus-one consequence of this
formula: if `beta!=0`, then `|m_z|^wt(beta)<1`, so its character cannot be
constant.  For every residual (3.2), (3.7) gives the depth-independent
identity

```text
E_(eta_(2d))chi_(b_i)=m_z^8.                          (3.10)
```

The same proof permits a fixed role-specific Walsh payload `z_i`.  With
`m_i=E_mu z_i`, the role-`i` version of (3.10) is `m_i^8`.  Thus the
single-sign notation loses no generality for the fixed finite payload
family used in the hard branch; one merely replaces
`|m_z|^(8(r-1))` below by `product_(i>0)|m_i|^8`.

---

## 4. A signed diagonal lemma for finitely many literal cells

The next result is independent of the recursive Walsh-kernel induction and
provides an origin-side cross-check of (3.10) when eightfold mixing is
available.  It is no longer needed for the main `r>=5` estimate.

Say that `T` is mixing through order `k` if every `ell<=k` tuple of fixed
bounded readers factors along every arbitrary signed pairwise-separated
`ell`-tuple of times.

### Lemma 4.1 (ordered cell-product inheritance)

If `T` is mixing through order `k`, then for every depth `D`, every
`1<=ell<=k`, and every `ell` distinct complete words
`w^1,...,w^ell in [r]^D`, the corresponding cell marginal of `eta_D` is
`mu^(tensor ell)`.

#### Proof

It suffices to test fixed bounded readers `f_1,...,f_ell`.  Unfold their
`eta_D` moment into the ordered iterated limit of

```text
I(m_1,...,m_D)
 =int product_(j=1)^ell
      f_j(T^(sum_q p_(w^j_q)(m_q))x)dmu(x).           (4.1)
```

For each integer `N`, choose a finite multi-index approximating this
iterated limit within `1/N`.  Choose the indices in the order licensed by
the nesting: first an outer index, then the next inner index, and so on.
When choosing a new `m_q`, impose in addition

```text
min_(a!=b)|p_a(m_q)-p_b(m_q)|
   >2 B_q+N,                                          (4.2)
```

where `B_q` bounds the total differences contributed by the already fixed
indices.  Condition (0.1) permits this extra tail requirement without
affecting the iterated-limit approximation.

For two distinct words, inspect the first coordinate at which they differ
in the reverse order in which the indices were selected.  All later-
selected coordinates before it have equal labels and cancel; (4.2) makes
the differing contribution dominate the sum of all already fixed ones.
Consequently the `ell` scalar times in (4.1) are pairwise at distance at
least `N`.

Mixing through order `ell` makes (4.1) tend to
`product_j int f_j dmu` along this diagonal.  The same diagonal converges
to the prescribed ordered iterated moment by construction.  Therefore the
ordered moment has that product value.  Negative times never enter except
through absolute differences.  QED.

This is a finite-cell statement.  It does not say that a proper family of
complete newest face algebras is product; those faces contain arbitrarily
many cells and moving block functions, exactly the R-435 boundary.

### Corollary 4.2 (the eight-cell residual)

Let `z` be a nondegenerate sign and put

```text
m_z=int z dmu,                    |m_z|<1.             (4.3)
```

If `T` is mixing through order eight, then every globally injective
residual (3.2) satisfies, at every depth,

```text
E_(eta_(2d)) chi_(b_i)=m_z^8.                         (4.4)
```

In particular it is not deterministic.  If the sign is centered, the
left side is exactly zero.

The number eight cannot be lowered by support counting: the two rectangles
in (3.1) are disjoint and have four cells each.  The uniform even-parity
law on eight fair signs has every seven-coordinate marginal product while
its eightfold product is identically one.  Thus mixing only through order
seven does not determine an arbitrary eight-cell top character.

---

## 5. Moving-depth approximate hardening

The face sandwich has a quantitative version.  Suppose at depth `d`, for
some `sigma in {+-1}`, that

```text
|| product_(i<r)chi_(a_i)(X_i)-sigma ||_(L2(eta_(d+1)))
 <=epsilon.                                             (5.1)
```

Each pulled-back face relation has the same error.  The elementary unit-
phase inequality (after multiplying each face phase by `sigma`)

```text
|product_j u_j-1|<=sum_j|u_j-1|                       (5.2)
```

shows that the residual product `R=product_(i>0)chi_(b_i)(Y_i)` in the
single law `eta_(2d+1)` obeys

```text
||R-1||_2<=4 epsilon.                                 (5.3)
```

Oldest-role productness gives

```text
E R=product_(i=1)^(r-1)E_(eta_(2d))chi_(b_i).         (5.4)
```

For `r>=5`, every `b_i` is thin in all axes.  The recursive formula
(3.10), not an additional mixing assumption, turns (5.4) into

```text
E R=m_z^(8(r-1)).                                     (5.5)
```

Since the exponent is even, (5.3) gives the explicit lower bound

```text
1-|m_z|^(8(r-1)) <=4 epsilon.                         (5.6)
```

For fixed role-specific signs the exact bound is

```text
1-product_(i=1)^(r-1)|m_i|^8 <=4 epsilon.             (5.7)
```

The left side is a fixed positive number for a fixed nondegenerate
payload.  Notice that `epsilon` in (5.1) is the `L2` norm itself, not its
square and not merely `1-Re` of the correlation.

### Theorem 5.1 (moving-depth hard Walsh exclusion)

For every `r>=5`, a fixed nondegenerate Walsh payload and globally injective pair
addresses cannot support hard-relation errors tending to zero, even if the
depths and address words move.

If the payload sign itself changes with depth and becomes asymptotically
constant, even (5.6) loses its uniform left-hand obstruction.  This is why
the fixed-payload clause in the missing R-693 extraction theorem remains
substantive.

---

## 6. Relation to the registered provenance warnings

### R-435

R-435 forbids declaring complete newest outer face algebras jointly
product, and forbids permuting chronological limit axes.  Theorem 2.1 does
neither.  It uses one face marginal at a time, whose law is fixed by
Lemma 1.1, and uses productness only for the certified oldest role slabs.
Deleting a middle axis is not permuting it past another axis.

### R-500

R-500 distinguishes a synchronized completion kernel from its independent
relative product.  The face sandwich never composes conditional kernels.
Both hard identities are ordinary functions on `eta_(2d+1)`, and the
remote-role product law is a marginal of that same measure.  No statement
that the synchronized row-completion coupling equals a product kernel is
made.

The extra finite address block is essential to the typing.  The second
identity is obtained by fixing the middle address block and retaining the
new address block together with the same oldest role axis.  It is not the
unlicensed operation which swaps a role axis with an address axis in the
depth-zero typed mediality problem.

### R-667

R-667 proves that finitely many bad-row branches can be packed at one
scalar root, but does not turn them into conditionally independent
branches.  Theorem 2.1 needs no such replacement.  Lemma 4.1 uses a
triangular finite diagonal only for one fixed scalar moment and proves
pairwise separation by dominance; it never identifies the whole diagonal
law with an iterated law.

### Markov-square scope

If a proposed hard vector exists only in an abstract independently
resampled Markov square and is not a literal relation under any physical
`eta_(d+1)`, Theorem 2.1 cannot import it.  The theorem closes the common-
square provenance of a relation already present in the ordered hierarchy;
it does not prove that every norm-one vector in an unrelated completion has
that provenance.

Likewise, a pair coefficient which is norm one only in a rematricized
occurrence Hilbert space must first be identified with a bounded Walsh
phase in the physical oldest-role cochannel.  This is precisely the typing
part of the hard-line exposure step, not part of the face sandwich.

---

## 7. Quantifier and status audit

1. `T`, `r`, the signed row, and the selected ordinary joining subsequence
   are fixed throughout.
2. Theorem 2.1 fixes one finite depth before using face projectivity.  Its
   common law is the existing ordered `eta_(2d+1)`.
3. No positive-time chamber, Cesaro limit, density-one selection,
   ultrafilter, or exchange of two nested limits is used.
4. Global injectivity is used exactly to make every target/remote pair of
   address edges disjoint, hence to make (3.2) an eight-cell nonzero word.
5. Both the exact and quantitative recursive conclusions start at `r=5`,
   because the residual width four is then strictly smaller than `r`.
   Eightfold mixing supplies an independent check at `r>=9` in a
   least-failed-order setup, but is not a premise of Theorem 5.1.
6. The result is conditional on a fixed hard Walsh payload.  Bad-row to
   fixed-response extraction and soft value-one to hard-line exposure are
   untouched.
7. The hard Walsh constant may be `-1`: each sandwich direction uses two
   copies, so the constant squares to `+1`.  No positive-sign convention
   has been imposed.

**R-700 status.**  Completed same-source face-sandwich theorem; the literal
finite-level common-square provenance arrow is closed for hard Walsh pair
lines, and exact recursive moment factorization closes fixed-payload
asymptotic moving-depth hardening for every `r>=5`.  This is a conditional
hard-branch advance, not a complete proof of multiple mixing.
