# R-213: Ramsey `R`-limits and the matched-block boundary

## 0. Verdict

The Ramsey `R`-limit theorem for strongly mixing abelian actions gives an
exact all-orders product limit on fully nondegenerate arrays of sums.  It
does not evaluate the arrays forced by a hypothetical bad off-diagonal row:
all roles belonging to one replica carry the same row index.  That equality
of indices is precisely one of the degenerate strata excluded from the
`\widetilde\Sigma_m` largeness statement.

This is not only a notational mismatch.  Conditional-iid graph replicas and
every Hilbert-space squaring operation preserve a partition of the roles
into matched index blocks.  They duplicate blocks or join blocks, but do not
split one matched row into independently indexed roles.  A fully explicit
noisy-parity array has a fixed nonzero response on every matched diagonal
and zero response on every rolewise-rematched tuple.  Thus the proved
Ramsey theorem and the whole matched-replica package are simultaneously
satisfied.

The route would close only with an origin-sensitive **de-matching lemma**:
a fixed portion of a matched off-diagonal response of powers of one
generator must survive after the roles are assigned independent Ramsey
indices.  No such lemma is supplied by `R`-limits, positivity, ordinary
mixing, or the replica construction.  Stated without an additional cyclic
identity it is false by the model below.

## 1. Least-order row and the matched multi-index array

Let `r=s+1` be a least failed order.  After a common translation and a
subsequence, take bounded centered tests `f_0,...,f_s`, integer rows

```text
p_0(k)=0,
min_(i!=j)|p_i(k)-p_j(k)| -> infinity,
c_k=int f_0 product_(i=1)^s T^(p_i(k))f_i dmu -> rho!=0.   (1.1)
```

For independently chosen indices `k_1,...,k_s`, define the rolewise-rematched
array

```text
A(k_1,...,k_s)
 =int f_0 product_(i=1)^s T^(p_i(k_i))f_i dmu.             (1.2)
```

The hypothesis controls only the diagonal

```text
A(k,...,k)->rho.                                           (1.3)
```

Ordinary twofold mixing gives every one-variable tail of (1.2) after all
other indices have been frozen, but it does not compare (1.3) with the
fully distinct-index region.

For `q` graph replicas the physical functions are indexed by pairs `(a,i)`,
where `a in [q]` is the replica and `i in [s]` is the role.  Their times are

```text
t_(a,i)=p_i(k_a).                                         (1.4)
```

Thus the `qs` roles use only `q` independent indices.  In the ambient
multi-index space they lie on the equality stratum

```text
D_q={k_(a,i)=k_(a,j) for every a and every i,j}.          (1.5)
```

This ledger is unchanged by negative row entries; only differences occur.

## 2. Exact scope of the Ramsey theorem

The Bergelson--Zelada `R`-limit theorem may be stated in the following form
needed here.  Given `ell` sequences of `ell`-tuples
`g_k^(j)=(g_(k,1)^(j),...,g_(k,ell)^(j))` in a countable abelian group,
assume every coordinate sequence and every coordinatewise difference of
two of the `ell` sequences has the mixing property.  After thinning to one
infinite set `S`, the `R`-limit over

```text
alpha={k_1<...<k_ell} subset S,
g_alpha^(t)=sum_(j=1)^ell g_(k_j,t)^(j)                 (2.1)
```

of every `ell+1` point correlation is the product.

Equivalently, the good set is `\widetilde\Sigma_ell^*`; the definition
requires the component sequences in (2.1) to be nondegenerate and
essentially distinct.  Equality strata such as `(g,g,h)` are explicitly
excluded.  To apply (2.1) to the `qs` moving roles in (1.4), one would need
`qs` independently chosen Ramsey indices.  Formula (1.4) supplies only
`q`, and imposes `s-1` equality constraints per replica.  Therefore the
theorem gives no value for the matched array `D_q`.

This also explains why the theorem's conclusion is consistent with the
known fact that strong mixing is only *almost* strong mixing of all orders:
the possible bad set can be concentrated on these diagonal matching
strata.

## 3. The index-partition invariant

Attach to a finite replica expression the partition `pi` of its role
occurrences whose blocks record which roles use the same row-stage index.
For one bad row, `pi` has the single block `[s]`.

The standard operations used after extracting (1.1) have the following
effect.

1. Taking another ordered graph-stage limit creates a new disjoint matched
   block `[s]`; it does not split an old block.
2. Multiplying an expression by its conjugate duplicates its blocks.  A
   literal collision may join two blocks, while cancellation deletes equal
   role occurrences.  Neither operation assigns independent indices to
   two roles formerly in one block.
3. Cauchy--Schwarz, Gram matrices, convex blocks, and conditional-iid
   replicas are combinations of the preceding duplication, joining, and
   deletion operations.
4. Passing to a subsequence thins the allowed values of a block index but
   leaves the equivalence relation itself unchanged.

Consequently every configuration obtained from finitely many matched rows
by this calculus is confined to a union of strata whose index partitions
have a block of size at least `s`, unless a new operation actually rematches
roles.  Proposition 2.9 cannot be invoked merely by renaming the role
occurrences as separate sequences: they still share the same `k_a` in the
physical correlation.

## 4. Exact noisy-parity stress

Let `X` be a fair sign.  For every `k in N`, let

```text
E_k, Z_(1,k),...,Z_(s-1,k)
```

be mutually independent signs, independent of `X`, with the `Z` signs fair
and `E E_k=rho`, where `0<|rho|<1`.  Put

```text
Z_(s,k)=X E_k product_(i=1)^(s-1) Z_(i,k).              (4.1)
```

For each fixed `k`, every proper subfamily of
`(X,Z_(1,k),...,Z_(s,k))` is product and

```text
E[X product_(i=1)^s Z_(i,k)]=rho.                       (4.2)
```

More generally, for indices `k_1,...,k_s`, independence and Walsh
orthogonality give

```text
E[X product_(i=1)^s Z_(i,k_i)]
 ={rho, k_1=...=k_s;
   0,   otherwise.}                                    (4.3)
```

Indeed, if the indices are not all equal, choose one index class which
does not contain every role.  At that class at least one independent fair
`Z_(i,k)` occurs with odd exponent, so the expectation is zero.  If all
indices agree, (4.1) reduces the product to `E_k`.

Conditional on `X`, the complete remote rows are iid.  Hence (4.1) also
passes exactly the finite relative-replica and de Finetti ledgers forced by
ordered graph limits.  At the same time its fully rematched arrays vanish,
which is exactly the conclusion licensed by the Ramsey theorem.  The model
is an abstract stationary-in-the-replica-index coupling, not an asserted
off-diagonal limit of one mixing automorphism; its purpose is to prove that
the missing input must use that narrower provenance.

## 5. Quantifier and route audit

The original bad limit (1.1) is ordinary along one subsequence and retains
arbitrary signed, interlaced times after normalization.  Ramsey thinning
would still give an ordinary `R`-limit uniform over all sufficiently late
finite index sets, but only on the nondegenerate arrays (2.1).  It does not
upgrade (1.3), does not return to the original full sequence, and does not
give cofinite convergence.

The exact missing assertion is:

```text
For some epsilon=e(r,rho)>0 and arbitrarily late distinct
k_1,...,k_s, |A(k_1,...,k_s)|>=epsilon.                 (5.1)
```

Together with the Ramsey product limit, (5.1) would contradict mixing.
For general PI couplings (5.1) is false by (4.3).  For cyclic off-diagonal
limits, proving (5.1) would transfer a matched top response to a fully
role-rematched response and is an order-lowering statement of the same
strength as the unresolved compatibility step.  The `R`-limit theorem does
not supply it.

