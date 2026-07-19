# Independent hostile audit of R-691

## 1. Verdict

I rebuilt the configuration-space and coarse-operator argument in
`configuration_ghost_operator_r691.md` without using its checker as a proof.
The substantive conclusions are correct.

R-691 does **not** prove that twofold mixing implies mixing of every finite
order.  It proves a sharp diagnosis of why the proposed ghost-operator route
does not yet do so:

```text
bad least-order cumulant diagonal
    = finite propagation (indeed propagation zero)
    + noncompact
    + non-ghost;

growing-block dilution of that diagonal
    = ghost
    + noncompact
    + non-quasi-local
    + outside the uniform Roe algebra.
```

The property-A theorem applies only to the nonexistent fourth combination,
a noncompact ghost **inside** the uniform Roe algebra.  Producing that
combination while retaining the fixed dynamical origin would already be the
missing theorem-strength step.

I found no hidden order descent, no loss of signed or interlaced rows, no
replacement of full pairwise separation by an arithmetic shape, and no
valid affirmative proof concealed in the operator notation.  The repeated
display of the identical line defining `w` in (6.9) is a single editorial
duplication.  It does not duplicate a summand, alter a coefficient, or enter
any subsequent calculation; it is the only defect found and is not
mathematical.

## 2. Signed chambers and the full separation quantifier

Fix a finite order `r` and a tuple of distinct signed times.  Sorting the
times produces one unique role permutation `sigma` and positive adjacent
gaps

```text
n_(sigma(0)) < ... < n_(sigma(r-1)),
g_j=n_(sigma(j))-n_(sigma(j-1)).
```

For any two ordered sites, their distance is a sum of consecutive positive
gaps.  Therefore

```text
min_(i<j)|n_i-n_j|=min_j g_j.                 (2.1)
```

This is an equality, not a one-way estimate.  Hence a row satisfies the
original full pairwise-separation quantifier precisely when every adjacent
gap in its chamber tends to infinity.  Simultaneous translation by the
negative first ordered time preserves the joint integral and never changes
which fixed observable occupies which role.  There are only `r!` chambers,
so passage to one chamber costs only a subsequence and loses neither negative
times nor interlacing.

The independent checker exhausts all role permutations for signed shapes
through `r=7` and verifies simultaneous-translation invariance literally on
a finite cyclic probability system.  The argument above is uniform in `r`,
so these finite tests are regression witnesses rather than a cutoff in the
proof.

## 3. Least-order cumulants and proper faces

Assume `r>=3` is the least failed order.  Center the fixed indicator
observables.  In the expansion of an order-`r` set correlation, every proper
nonempty subset is an order below `r` and tends to the product of its means;
that product is zero because all individual observables are centered.  Thus
a failure is witnessed by the full centered moment with fixed bounded
observables.

For one chamber let `k_sigma(g)` be their joint cumulant.  The one-block term
in the partition formula is the top moment.  Every other partition contains
only blocks of cardinality below `r`; along the deep cone each nonsingleton
block is pairwise separated and mixes, while singleton moments vanish
exactly.  Hence

```text
k_sigma(g)-top_moment_sigma(g) -> 0
when min_j g_j -> infinity.                   (3.1)
```

Now hold some gaps fixed and send a nonempty proper subset of the gaps to
infinity.  The large gaps divide the roles into `q` consecutive clusters,
where `2<=q<=r-1`.  Each cluster has a fixed internal pattern.  Every subset
moment converges, by mixing of at most `q` fixed cluster-products, to its
moment under the product coupling of the cluster vectors.  A joint cumulant
vanishes when its arguments split into two nonempty independent families.
It follows that

```text
k_sigma(g) -> 0 on every fixed proper collision face.    (3.2)
```

The word `fixed` is indispensable.  Uniformity is available when the
internal gaps range over a fixed finite set because only finitely many
cluster products occur.  It is not available when the internal pattern or
reader is selected after the remote gaps.

The cumulant claim was also checked directly for internally dependent but
mutually independent Rademacher clusters up to seven total variables.  As a
hostile finite countermodel to improper order descent, the parity law on
`r` signs has every proper marginal equal to product while its top moment
and top cumulant equal one, for every tested `3<=r<=7`.  This does not model
one fixed mixing transformation along a row; it correctly refutes any
purely finite-marginal inference from proper orders to the top order.

## 4. Why the exact endpoint is joint `c_0`, not face decay

For a sequence in `N^(r-1)` escaping every finite set, repeated subsequence
selection makes each coordinate either constant or divergent.  All
coordinates constant is impossible for an escaping subsequence.  If all
diverge, (3.1) and order-`r` mixing apply; if only some diverge, (3.2)
applies.  Conversely, a fully separated row has all its chamber gaps
divergent, so joint `c_0` for every chamber and (3.1) give its top centered
moment limit.  Thus, under least-order minimality,

```text
order-r mixing
  <=> k_sigma in c_0(N^(r-1)) for every sigma.            (4.1)
```

This equivalence includes every escaping direction, not only the deep cone.
It uses the established lower-order face limits to fill in the boundary.

Proper-face decay alone does not imply (4.1).  The infinite scalar function

```text
h(g_1,...,g_(r-1))
 =1 if (g_1,...,g_(r-1))=(2^j,...,2^j) for some j,
 =0 otherwise                                             (4.2)
```

vanishes along every fixed proper face and has at most one hit in every
fixed coordinate slice, but equals one on an escaping deep-cone sequence.
This is an abstract configuration kernel, not a dynamical counterexample.
It proves that any step upgrading fixed-face limits to joint `c_0` needs
additional fixed-origin information.

## 5. Ghost conventions, diagonal compactness, and property A

On the finite union of chamber lattices, diagonal multiplication by `k` has
propagation zero.  For a diagonal operator on a proper discrete countable
space,

```text
compact <=> diagonal coefficients are c_0 <=> ghost.      (5.1)
```

The last equivalence follows merely by testing ghostness at `x=y`.  Thus a
bad row supplies coefficients bounded away from zero at escaping diagonal
sites and makes the natural operator noncompact and non-ghost.  Sparsity of
those sites is irrelevant.

I separately checked the two standard ghost conventions.  Suppose first
that, outside a finite `F`, entries are small whenever **both** indices lie
outside `F`.  Every fixed row and column of a bounded operator belongs to
`ell^2`, hence is `c_0`.  Enlarge `F` finitely so that all rows and columns
originally indexed by `F` are small outside the enlargement.  If either
index is then outside the enlarged set, either the other index was in the
old `F` and the row/column estimate applies, or both were outside the old
`F` and the original estimate applies.  This proves equivalence with the
apparently stronger **either**-index convention.

The finite-propagation ghost compactness step also survives close audit.
Let `A` have propagation `R`, use the either-index convention with entry
bound `epsilon`, and retain a finite `R`-neighborhood of the exceptional
set.  Every row and column of the discarded matrix has at most

```text
N_R=sup_x |B(x,R)|
```

nonzero entries, each of magnitude at most `epsilon`; the entries joining
the old exceptional set to the complement of its `R`-neighborhood vanish by
propagation.  The Schur test bounds the discarded norm by `N_R epsilon`.
Therefore `A` is a norm limit of finite matrices.

For property A, a normalized positive definite finite-support kernel `p_n`
defines a contractive completely positive Schur map.  If `S` has propagation
`R`, each row and column of `(M_(p_n)-I)S` has at most `N_R` entries and

```text
||(M_(p_n)-I)S||
 <= N_R sup_(d(x,y)<=R)|1-p_n(x,y)| ||S|| ->0.            (5.2)
```

Density extends (5.2) from finite-propagation `S` to every element of the
uniform Roe algebra.  Each `M_(p_n)T` is then a finite-propagation ghost and
is compact by the preceding paragraph; norm convergence makes `T` compact.
This proof uses uniform-Roe membership exactly once, in the density step,
and cannot be run for an arbitrary bounded ghost.

The explicit interval kernels on `Z` are Gram kernels of normalized
translated interval indicators.  Their support radius is `2L`, positivity
is literal Gram positivity, and their overlap fraction gives the required
near-diagonal convergence.  The audit checker reconstructs the Gram
quadratic form as a sum of squares and checks the exact support and overlap
bounds.

## 6. Schur symbols are not scalar operators

For a triple at `0,a,a+b`, translating by `-a` gives

```text
C(a,b)=<conjugate((U^(-a)f_0)f_1), U^b f_2>.             (6.1)
```

Both Hilbert-vector families are uniformly bounded.  The diagonal Stinespring
factorization therefore makes `C` a completely bounded Schur-multiplier
symbol.  The endpoint array

```text
J_(a,c)=int f_0 (U^a f_1)(U^c f_2) dmu
```

has the same kind of factorization on all of `Z x Z`.  No triangular
projection is needed or justified.

The distinction from scalar operator boundedness is absolute.  On an
`N`-point set, the symbol `m_(ij)=1` has a one-dimensional Hilbert
factorization and its Schur map is the identity, of cb norm one.  The very
same entries, read as a scalar matrix, form the all-ones operator of norm
`N`.  Letting `N` grow is a finite-section counterexample to every claimed
dimension-free scalar-operator bound from a Schur factorization.

If `J` happened to be a bounded quasi-local scalar operator, singleton sets
would give

```text
|J_(a,c)| -> 0 uniformly as |c-a| -> infinity,            (6.2)
```

which already kills every separated triple because `c-a=b->infinity`.
Thus quasi-locality is theorem-strength, not a corollary of (6.1).
Moreover, Schur multiplication preserves the support of its input.  A
propagation-`R` input queries only `|c-a|<=R`; a partial isometry that queries
entries with `c-a->infinity` itself has unbounded propagation and violates
quasi-locality on singleton corners.  The same Hilbert factorization exists
for every two-block flattening at every finite `r`, but none contains a
propagation estimate between the two configuration index sets.

## 7. Crossed-product scope

Using `u f u^*=U(f)`, direct multiplication gives

```text
f_0 u^a f_1 u^b f_2 u^(-(a+b))
 =f_0 (U^a f_1)(U^(a+b)f_2) u^0.                         (7.1)
```

The audit checker verifies (7.1) in finite cyclic coefficient algebras for
small and very large signed exponents.  Two facts coexist:

* the closed word has net group exponent zero and is a multiplication
  coefficient;
* its intermediate exponent path visits `0,a,a+b,0`, with diameter `a+b`.

Reading only the endpoint cancellation produces a different moving
multiplication coefficient for every configuration.  Packaging those
coefficients has infinite-dimensional, generally noncompact fibers; tracing
the fibers returns the scalar correlation diagonal whose ghostness is the
desired conclusion.  Retaining the intermediate path instead has
unbounded localization length along a separated row.  An absolutely
summable weighting permits norm truncation only because its weights tend to
zero and thereby erase any persistent escaping defect.  No scalar
uniform-Roe element with the required unsuppressed coefficients follows
from the crossed-product identity.

## 8. Spectral counterexamples to scalar boundedness and decay rates

For a positive circle measure `nu`, the Toeplitz form with entries
`hat(nu)(j-k)` is bounded on `ell^2(Z)` exactly when `nu=w dm` with
`w in L^infinity`.  Indeed its quadratic form is `int |q|^2 dnu`; domination
by the Lebesgue `L2` norm is equivalent, by approximation of nonnegative
continuous functions, to `nu<=M m`.  The converse and equality of norms are
immediate from multiplication by `w`.

This validates both infinite stresses in R-691.

1. In a Bernoulli Gaussian shift, choose an `ell^2` linear observable with
   unbounded spectral density and then take its bounded sign.  The first
   Hermite chaos has positive coefficient `2/pi`, so the sign's spectral
   measure dominates that unbounded-density component.  Its orbit Toeplitz
   matrix is unbounded even though the transformation is Bernoulli and all
   individual centered correlations decay.
2. For a real symmetric singular Rajchman measure, the stationary Gaussian
   shift is mixing and the coordinate sign's spectral measure dominates a
   positive multiple of that singular measure.  The Toeplitz form is again
   unbounded.  This invokes no assertion about solving multiple mixing.

The Fejer densities give fully explicit finite sections: their Toeplitz
Rayleigh quotient on the constant vector is

```text
(2N^2+1)/(3N) > N/2,                                    (8.1)
```

which the audit checker verifies exactly.  Separately, a uniformly
convergent positive density

```text
w=1+sum_j 2^(-j) cos(N_j theta)
```

can have `hat(w)(N_j)=2^(-j-1)` above any proposed null rate after the
frequencies are chosen sufficiently far out.  Hence qualitative mixing
contains no uniform Fourier rate suitable for a propagation truncation.

The duplicated (6.9) line in the source repeats this definition verbatim.
The coefficient computation uses one series and is correct; treating the
typographical repetition as a second summand would contradict the displayed
upper bound and the checker, but neither the prose nor any formula does so.

## 9. Block dilution, exact integer constants, and nonlocality

Let `I_m` be disjoint intervals of lengths `L_m->infinity`, let `v_m` be the
normalized constant vector on `I_m`, and set

```text
G=direct_sum_m lambda_m |v_m><v_m|,
inf_m |lambda_m|=delta>0.                                (9.1)
```

Every entry in block `m` has magnitude `|lambda_m|/L_m`, so (9.1) is a
ghost.  The vectors `v_m` are orthonormal and
`||Gv_m||=|lambda_m|>=delta`, so it is noncompact.

The integer rounding in the finite-propagation obstruction is exact.  Put
`q=floor(L/3)` and take the first and last `q` points of an interval of
length `L`.  Their distance is

```text
L-2q+1 > L/3.                                            (9.2)
```

For every operator `B` of propagation `R<L/3`, the corresponding corner of
`B` is zero, while the corner of one block of `G` has rank one and norm

```text
|lambda| sqrt(q q)/L = |lambda| q/L.                     (9.3)
```

As `L->infinity`, `q/L->1/3`; already `q/L>=1/4` for every `L>=6`
(and also for `L=4`; the irrelevant exceptional length `L=5` gives `1/5`).
Consequently fixed finite propagation stays at distance at least
`delta/3` in the limit, and the same separated corners violate
quasi-locality.  The independent checker exhausts every `4<=L<=300` and
all relevant integer propagation radii.

Bounded geometry prevents a uniformly local repair.  A unit vector
supported in a radius-`R` ball of cardinality at most `N_R` has

```text
max_x |v(x)|^2 >= 1/N_R.                                 (9.4)
```

Thus an escaping family of fixed-radius norm-one blocks with weights
bounded below retains an escaping diagonal coefficient and cannot be a
ghost.  Making all entries small forces support capacity, hence radius, to
grow.  Equations (9.1)--(9.4) show that dilution can create ghostness only
by paying exactly the unbounded-propagation price that removes uniform-Roe
membership.

## 10. Counterexample and circularity ledger

The following hostile examples cover every tempting shortcut in the
report.

| Proposed inference | Counterexample or exact obstruction |
| --- | --- |
| proper fixed faces imply joint `c_0` | sparse escaping diagonal (4.2) |
| every proper marginal determines the top interaction | finite parity law |
| sparse local diagonal is a ghost | its escaping diagonal entries remain one |
| Hilbert/Schur factorization gives a bounded scalar matrix | all-ones `N x N` symbols have cb Schur norm one and scalar norm `N` |
| every bounded ghost on property A is compact | growing rank-one block ghost; it lies outside the uniform Roe algebra |
| crossed-product exponent cancellation gives bounded localization | intermediate path `0,a,a+b,0` has growing diameter |
| qualitative mixing gives a norm truncation rate | arbitrarily slow bounded-density Fourier examples |
| a local spreading compiler can dilute persistent mass | capacity lower bound (9.4) |
| row-dependent readers model fixed observables | the exact Rademacher moving-reader construction changes its readers with the row |

None of the abstract or row-dependent examples is advertised as a
twofold-mixing but not multiply-mixing transformation.  That restraint is
essential.  They refute generic operator lemmas while leaving the original
fixed-transformation problem exactly where it belongs.

There are only two ways the route could close:

```text
(A) prove the natural cumulant diagonal is a ghost;
(B) compile a bad diagonal into a noncompact ghost while preserving
    uniform-Roe membership and fixed dynamical origin.                  (10.1)
```

By (5.1) and (4.1), (A) is just the desired order-`r` conclusion.  By the
property-A theorem, (B) would immediately contradict a bad row and is
therefore equally theorem-strength.  Schur factorization, fixed-face decay,
the crossed-product word, spectral decay without a rate, and growing-block
dilution prove neither.  Using any of them as if it established (A) or (B)
would be circular.

All arguments above are uniform at each arbitrary finite `r`.  Assuming a
least failed finite order is legitimate for refuting a proposed failure of
mixing of all finite orders, and lower-order minimality supplies every
proper fixed face at that `r`.  What remains is the full all-gap interior
for that same `r`; it is not removed by an induction hypothesis.

## 11. Audit of the supplied checker and reproducibility

`verify_r691_configuration_ghost.py` passes and its exact calculations are
correct: chamber distances, cumulant splits, Bernoulli monomial identities,
interval kernels, sparse spikes, block dilution, moving readers, slow
Fourier coefficients, and Fejer growth.  As it should, a finite checker does
not prove the infinite property-A theorem, the Toeplitz measure criterion,
the existence of singular Rajchman measures, or the universal dynamical
implication.  Its success must be read as regression evidence for the
displayed identities, not as a proof certificate for the original open
step.

`verify_audit_r691_configuration_ghost.py` independently adds:

1. every role permutation of several negative/interlaced signed shapes
   through `r=7` and a literal common-shift moment identity;
2. Bell-partition cumulants, independent-cluster proper faces, and parity
   top defects for all tested orders;
3. sparse joint-`c_0`, ghost-convention, and finite-propagation row-count
   stresses;
4. the all-ones Schur-symbol/scalar-operator separation;
5. exact crossed-product coefficient multiplication and intermediate paths;
6. Fejer Rayleigh quotients and slow Fourier dictionaries;
7. every thirds-rounding case through length 300 and exact ball-capacity
   constants.

The frozen SHA-256 manifest is
`audit_r691_configuration_ghost.sha256`.  It covers the primary report, its
checker, this audit, and the independent checker.  The independent checker
recomputes and enforces every manifest digest, so later source drift cannot
silently inherit this verdict.
