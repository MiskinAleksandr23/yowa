# R-795: literal spatialization leaves double-Cesaro and crossed-partition full tops

## 0. Verdict

The invariant obstruction `E_d^inv` from R-794 can be spatialized without
losing the original graph provenance.  For every fixed finite spacer block,
the `eta` term is a nested limit of four late rows of the **same** original
graph sequence over one common anchor.  The `m` term is the disconnected
product of the corresponding two-row limits.  A triangular diagonal choice
retains all finite endpoint offsets and all required cross-track physical
separation; bounded same-track offsets remain explicitly grouped.

This does not make the two invariant pairings equal.  After expanding one
elementary full-top term, the common-anchor integrand has eight physical
endpoint groups and every group contains all `r-1` original remote roles.
Generic cross-track terms are fully separated; same-track endpoint offsets
remain in one fixed finite catalogue and must be grouped as bounded colors.
Literal collisions, diagonal/complement address pairs, and terms omitting
an original role are either grouped or released to already registered
faces.  The surviving term is the same
genuine `8(r-1)`-occurrence full top isolated by R-789, now averaged in one
additional common translation.

Before taking graph limits there is an attractive exact identity.  If
`mathbf j` is a fixed finite tuple of graph rows, the `eta` integrand has the
form

```text
int K_(mathbf j)(z) H_(mathbf j)(T^a z)dmu(z).       (0.1)
```

For fixed `mathbf j`, the Cesaro average in `a` factors by the ordinary mean
ergodic theorem.  But the legal R-794 order is

```text
lim_M 1/M sum_(a<=M) [nested graph-row limit at fixed a],       (0.2)
```

whereas applying (0.1) first requires

```text
nested graph-row limit [lim_M 1/M sum_(a<=M) ...].              (0.3)
```

No uniformity licenses `(0.2)=(0.3)`.  For each finite `a`-catalogue the
rows may be chosen later, but enlarging the Cesaro block changes the moving
row functions and can reset their ergodic averaging scale.  The elementary
array `c_(j,a)=1_(a<=j)`, and bounded moving-window correlations in a
Bernoulli shift, have

```text
lim_M avg_a lim_j c_(j,a)=1,
lim_j lim_M avg_a c_(j,a)=0.                         (0.4)
```

Thus pointwise graph WOT convergence plus fixed-row mean ergodicity is
exactly insufficient.

There is a second, logically independent obstruction.  Even if a uniform
estimate licensed `(0.2)=(0.3)`, the right side of the fixed-row ergodic
factorization splits the eight endpoint groups by the translated halves
`D|E`.  The comparison measure `m` splits them by the two independent
replica-anchor pairs `A|A'`.  These are crossed `4+4` partitions.  Proper
faces do not identify their complete full-top sum-products.  In the exact
`Z/3Z` stress of Section 5, the post-interchange values are `36` and `16`,
so a residual `20` survives.  Uniform double-limit interchange alone is
therefore not sufficient for `E_d^inv=0`.

Common-row translation and same-row transpose do not repair the exchange.
Translation proves (0.1); it does not make its convergence uniform over the
late graph tuple.  Transposition changes `a` to `-a` and exchanges the two
halves, giving the expected Hermitian symmetry.  It preserves the common
anchor and all original-role incidences, so it cannot turn `eta` into the
independent-anchor product `m`.

The remaining gate is
`G_same-row-double-Cesaro-invariant-release`.  One route must prove **both**
a uniform mean-ergodic/double-limit interchange for the literal bounded
full-top row catalogue and a complete crossed-partition identity equating
the resulting `D|E` sum-product with the `A|A'` sum-product.  Alternatively,
one may directly release their complete difference before the WOT split to
a proper face/collision/registered endpoint.  This composite gate is open.
No pair product is assumed, no universal multiple-mixing theorem is proved,
and no graph-origin counterexample is claimed.

---

## 1. Four-row origin of `eta` and disconnected origin of `m`

Fix the original separated graph sequence

```text
Gamma_j(z)=(T^(n_(1,j))z,...,T^(n_(r-1,j))z),
(id,Gamma_j)_*mu ->kappa,                            (1.1)
```

and its conditional operator `Q`.  All proper coordinate marginals of the
least-bad cluster `kappa` are product.  R-788/R-789 retain the same-sequence
relative-power certificate: for every fixed finite test catalogue, four
nested late rows `j_1,...,j_4` of this one sequence realize four
conditionally independent remote replicas over one anchor.

The R-787 endpoint variable `A=(x,x')` already uses two such replicas.  The
source-relative square `eta` in R-794 therefore uses four:

```text
eta:  (z;x_1,x_2,x_3,x_4),
      x_1,x_2,x_3,x_4 conditionally iid under kappa_z.          (1.2)
```

For every bounded finite-projective `Phi`, its `eta` integral is the legal
nested limit of

```text
int Phi(Gamma_(j_1)(z),...,Gamma_(j_4)(z))dmu(z).    (1.3)
```

All four rows share the physical anchor `z`.  This is not permission to
replace them by four unrelated copies before evaluating products.

The product measure

```text
m=rho_A tensor rho_A                               (1.4)
```

has a different origin ledger.  Its integral is the product of two
two-row limits, one for `(x_1,x_2)` and one for `(x_3,x_4)`.  Equivalently,
one may introduce a second anchor and send its common displacement to
infinity by source mixing, but that adds an outer limit.  It does not turn
the common-anchor limit (1.3) into (1.4).

For a finite block `1<=a<=M`, first freeze all R-794 tests and endpoint
offsets.  Then choose the four nested rows so late that the whole finite
catalogue is approximated and every pair of distinct row-role tracks is
separated by more than the largest frozen endpoint offset.  Endpoint times
on the same track can retain bounded differences and are grouped into one
color rather than declared separated.  Finally diagonalize in `M`.  This
proves that the R-794 invariant pairing retains a single-sequence origin.
It gives pointwise/finite-catalogue approximation, not a uniform Cesaro
modulus.

---

## 2. Physical expansion and exact type classification

Use the R-794 notation

```text
A_x=W^xF,                 B_x=W^(C_d-x)G.            (2.1)
```

One squared-norm summand under `eta` is

```text
int D_(i,j)(A,A') widehat W^aE_(i,j)(A,A')deta.     (2.2)
```

Each of `A,A'` consists of two conditional graph replicas.  Each of
`D_(i,j)` and `E_(i,j)` contributes one endpoint factor on each paired
replica.  After expanding `F=f tensor conjugate(f)` and
`G=g tensor conjugate(g)`, (2.2) therefore has eight physical endpoint
groups.  For a rectangular full-top `f` or `g`, every group contains all
`r-1` remote roles, giving `8(r-1)` single-role occurrences before identical
labels are collected.

At a finite graph approximation, every occurrence time has the form

```text
n_(p,j_v)+e,
1<=p<r,  1<=v<=4,                                  (2.3)
```

where `e` is one of the finitely many leaf, complement, and common-Cesaro
offsets.  The triangular selection after this finite catalogue makes all
values belonging to distinct row-role tracks pairwise separated.  Values
on one fixed `(p,v)` track may differ by a bounded endpoint offset; exact
coincidences are multiplied and bounded-offset pairs are treated as a
single track color.

There are three classes.

1. **Literal collisions.**  Identical physical labels are multiplied and
   treated as one bounded color.  For superincreasing binary packets, exact
   diagonal and complementary address pairs have mass `O(2^(-d))`; for a
   fixed finite depth, each nonidentical affine equality in `a` has at most
   one solution.  Since the endpoint/form catalogue is fixed, the union has
   cardinality at most the number of unordered form pairs, uniformly in the
   Cesaro length and in every sufficiently separated row tuple.  Its density
   is therefore `O(1/M)`, not merely pointwise zero.  Identical affine forms
   are permanent same-track groupings and are removed before this count.
2. **Proper original faces.**  After the Hoeffding expansion, if an original
   remote role is absent from the complete monomial, the corresponding
   common-anchor and disconnected moments agree by the proper-product
   marginal.  These terms cancel in `eta-m` or are already zero.
3. **Complete full top.**  Every original role remains in every one of the
   eight endpoint groups.  Rerooting, common translation, conjugation, or
   replica permutation changes offsets and colors but deletes no occurrence.
   Lower-order mixing has no registered action on this term.

The third class is nonempty algebraically.  Calling it a proper face because
the physical times in (2.3) are separated would assume the desired
multiple-mixing conclusion.

---

## 3. Common-row translation and the double-limit wall

For a fixed graph tuple `mathbf j=(j_1,...,j_4)`, collect all unshifted
factors in (2.2) into `K_(mathbf j)` and all commonly shifted factors into
`H_(mathbf j)`.  The literal Koopman identity

```text
Gamma_j(T^az)=U_R^aGamma_j(z)                     (3.1)
```

turns (2.2) into (0.1).  Hence, for fixed `mathbf j`,

```text
lim_M 1/M sum_(a=1)^M
 int K_(mathbf j)(z)H_(mathbf j)(T^az)dmu
 =int K_(mathbf j)dmu int H_(mathbf j)dmu.          (3.2)
```

Ergodicity suffices for (3.2); mixing gives the same conclusion.  The
problem is uniformity.  The functions in (3.2) are bounded but move through
an unbounded full-top graph catalogue as `mathbf j` is sent later.  On the
centered subspace of a general mixing Koopman operator, Cesaro operators
converge strongly but not in operator norm.  Thus no estimate uniform over
the unit ball, and a fortiori none over this catalogue, follows from
qualitative mixing.

The two legal iterated expressions are

```text
L_left =lim_M avg_(a<=M) lim_(mathbf j nested) C_(mathbf j,a),
L_right=lim_(mathbf j nested) lim_M avg_(a<=M) C_(mathbf j,a). (3.3)
```

R-794 contains `L_left`; (3.2) evaluates `L_right`.  Pointwise WOT
convergence in every fixed `a` gives no Moore--Osgood interchange.  The
bounded scalar array

```text
c_(j,a)=1_(a<=j)                                    (3.4)
```

has the opposing values in (0.4).  A dynamical version uses bounded
Bernoulli majority windows: for each fixed displacement their overlap
correlation tends to one as the window grows, while for each fixed window
all sufficiently large displacements are independent.  This is not a
graph counterexample; it is the exact strong-versus-uniform firewall.

A second Cesaro average over graph-row indices is not licensed.  The graph
sequence is not a Folner sequence in its index, and only its selected WOT
cluster is fixed.  Averaging arbitrary row labels can change or destroy
that cluster.  A triangular diagonal can approximate every finite rectangle
`(a,tests)` but cannot turn pointwise convergence into the uniform estimate
needed for (3.3).

Crucially, the product on the right of (3.2) is the factorization attached
to the translated-half partition `D|E`.  It is **not**, by formal
associativity or replica symmetry, the product attached to the independent
anchor partition `A|A'` defining `m`.  Hence an interchange proof would
evaluate `L_left`, but one further complete full-top identity would still
be needed to show that this value cancels the `m` term.

---

## 4. Same-row transpose is symmetry, not factorization

Changing variables `w=T^az` (equivalently `z=T^(-a)w`) in (0.1) gives

```text
int K_(mathbf j)(z)H_(mathbf j)(T^az)dmu(z)
 =int K_(mathbf j)(T^(-a)w)H_(mathbf j)(w)dmu(w).   (4.1)
```

Thus transposing the fixed and moving halves sends `a` to `-a` and complex
conjugates the corresponding Gram entry.  A two-sided Cesaro average is
Hermitian, exactly as required by the nonnegative norm in R-794.

Equation (4.1) retains the same four rows and the same anchor.  Replica
permutations are also symmetries of the conditional-iid star, but they do
not split one anchor into two independent anchors.  Therefore neither
transpose nor averaging the two orientations identifies `eta` with `m`.
At most they pair a full-top term with its adjoint.

---

## 5. Static full-top algebra stress

The following finite law proves that proper faces, positivity, replica
symmetry, and the subtraction `eta-m` do not algebraically cancel the
surviving class.

Let `A,B` be independent uniform variables in `Z/3Z`, put

```text
Z=A+B mod 3,             h=(2,-1,-1),
p(A,B)=h(Z).                                          (5.1)
```

Every pair among `Z,A,B` is independent.  The table `p` is pure full top:
its mean and every row and column mean are zero.  Given `Z`, every
conditional replica has the same value `h(Z)`.  For eight endpoint groups,
the raw common-anchor moment and the disconnected anchor-pair moment are

```text
E h(Z)^8=86,
(E h(Z)^4)^2=6^2=36,                                (5.2)
```

so their difference is `50`.  All replica transposes leave it unchanged.

More importantly, this same table audits the **post-interchange** constant
term.  Write

```text
q_2=E h(Z)^2=2,              q_4=E h(Z)^4=6.        (5.3)
```

The fixed-row Cesaro factorization under `eta` cuts the endpoints by `D|E`;
each half contains four copies of `h(Z)`, and hence gives

```text
eta after D|E factorization:             q_4^2=36.  (5.4)
```

Under `m`, each `D` or `E` half crosses the independent anchor blocks
`A|A'`: it contains two copies from each anchor.  It therefore gives
`q_2^2=4` per half, and the complete factored value is

```text
m after the crossed A|A' factorization:  q_2^4=16.  (5.5)
```

The residual is `36-16=20`.  Thus even granting the double-limit
interchange leaves a nonzero complete full-top crossed-partition term.
Proper-face identities and replica transposes do not remove it.

This law is not asserted to be a separated graph cluster of a mixing
transformation.  It certifies only the type statement: finite proper-face
algebra and same-row symmetry do not kill the full top.  Literal graph
origin must supply both the missing uniform/dynamical input and a separate
complete cross-partition identity, or directly release their difference.

---

## 6. Final ledger and surviving gate

```text
eta invariant pairing
 -> four nested late rows of one fixed graph sequence;          PROVED

m invariant pairing
 -> disconnected product of two corresponding two-row limits; PROVED

finite Cesaro block
 -> legal later-row triangular spatialization;                  PROVED

collision/proper-face terms
 -> grouping or registered lower face;                          PROVED

generic expanded term
 -> eight endpoint groups and 8(r-1) full-top occurrences;     PROVED

fixed graph tuple + common translation
 -> Cesaro factorization (3.2);                                 PROVED

pointwise graph WOT + qualitative mixing
 -> interchange of the two limits in (3.3);                    FALSE

uniform double-limit interchange
 -> eta D|E factorization equals m A|A' factorization;          FALSE
                                      post-factor stress 36-16=20

same-row transpose
 -> Hermitian symmetry of the invariant pairing;               PROVED

same-row transpose
 -> eta equals m;                                               FALSE

literal fixed-sequence provenance
 -> uniform full-top double-Cesaro interchange;                 OPEN

proper-face productness
 -> complete crossed-partition sum-product identity;            FALSE

literal fixed-sequence provenance
 -> complete crossed-partition identity or direct release;      OPEN

composite theorem
 -> G_same-row-double-Cesaro-invariant-release;                  OPEN.
```

### `G_same-row-double-Cesaro-invariant-release`

For the literal bounded eight-group row catalogue in Section 2, prove one
of the following routes before taking separate graph WOT limits.

1. **Interchange plus cross-partition identity.**  Prove the uniform
   mean-ergodic/double-limit interchange `(0.2)=(0.3)` **and**, for every
   complete polarized catalogue, prove the residual sum-product equality

   ```text
   sum_(i,j) (int D_(i,j) deta)(int E_(i,j) deta)
   =sum_(i,j) (int D_(i,j) dm)(int E_(i,j) dm),       (6.1)
   ```

   with the actual coefficients/conjugations inherited from R-794.  The
   first conjunct alone is explicitly ruled insufficient by (5.4)--(5.5).
2. **Direct release.**  Before the WOT split, use an exact same-row
   multiplication identity or another registered mechanism to release the
   complete difference of the two crossed partitions to a proper face,
   collision, common-root, reader-last/Bessel, compact-secret, or typed
   mirror endpoint.

Without one complete route, R-794 Proposition 2.1 cannot be invoked.

## Frozen inputs

```text
r794_direct_adaptive_physical_diagonal_attack.md
r789_same_sequence_full_top_equivalence_audit.md
r788_strict_cofinal_two_leaf_product_gate.md
```
