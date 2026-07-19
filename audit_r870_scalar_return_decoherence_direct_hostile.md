# R-874: hostile audit of R-870 scalar-return decoherence direct attack

## 0. Verdict

**REPAIR / CORE ANALYTIC REDUCTION ACCEPTED / ONE FALSE COEFFICIENT
QUANTIFIER AND TWO SCOPE-PROVENANCE WORDING REPAIRS.**

R-870 correctly isolates the strict R-865 obstruction as the positive
three-row scalar Schur return

```text
theta(1-theta)>0.                                         (0.1)
```

Its centered zero-entropy scope, common-plus-wanderer decomposition,
van der Corput ledger, spectral domination through the cluster channel,
Pinsker/sparse-entropy firewall, and static Rademacher model are all
mathematically sound.  It also correctly labels the proposed three-row
release as a **sufficient open theorem**, not as a proved or equivalent
consequence of ordinary mixing.

The frozen report nevertheless needs three precise repairs.

1. Section 4's superlacunary claim is too weakly quantified.  Bounding only
   the coefficient of the newest gap does not exclude a relation with huge
   older coefficients.  For example the primary checker's own gaps satisfy

   ```text
   100*10-1*1000=0,                                      (0.2)
   ```

   although the newest coefficient has modulus `1<=2`.  The valid statement
   must bound **all** coefficients by the stage, or fix a coefficient bound
   first and delete a finite prefix.
2. The static Rademacher firewall realizes zero entropy, centered bounded
   equicorrelation, common-plus-wanderer geometry, Cesaro behavior, and
   Rajchman decay.  It does not separately realize the cluster-channel
   domination in Section 5.  Hence “omits exactly (0.1)” is safe only when
   `(0.1)` means the whole literal graph-origin package, including the
   associated cluster channel.  It must not be advertised as showing that
   bare two-factor syntax is the sole missing analytic property.
3. Lemma 7.1 inherits nonzero readers, invertibility, normalization, and the
   literal row definition from the opening context, but its theorem box does
   not repeat them.  A self-contained release should do so.  Its provenance
   should also pin the repaired/audited R-865 chain rather than only the old
   pre-R-869 manifest.

These are mandatory release repairs, but they do not produce a contradiction
to the strict Gram family and do not change the honest open status.  The
three-row graph-specific Schur release, threefold mixing, and universal
multiple mixing remain open.

---

## 1. Frozen provenance and audit boundary

The R-870 primary manifest
`scalar_return_decoherence_direct_attack_r870.sha256` has SHA-256

```text
6de98cdb19b6b2fe4ab8fa961e1717c13b2c3c7782abeb03a36289bc55cb6ecc.
```

It freezes

```text
176124edc30e534e732e5e7653aedf5ae8805a379553dbf372a1e8327dd900ed
  r870_scalar_return_decoherence_direct_attack.md

560213ff5e8c5aa5784c5dfcbf6dc7993e094aca40d0947705e2bb8b60860412
  verify_r870_scalar_return_decoherence_direct_attack.py
```

and pins the old R-865 manifest plus audited R-860, R-851, and R-855
dependencies.  Its integrity check and primary checker pass.  Its
superlacunary finite shadow searches only coefficients in `[-3,3]`, so it
does not test (0.2).

The subsequently repaired R-865 manifest has SHA-256

```text
4330ebc892ba032dbbcfc89e293383c8cce4a0bcfd134cca21a2c1dd6a2233f1,
```

and its R-872 hostile-audit manifest has SHA-256

```text
09c66216cea8ae8e2ac5fecac4b13a1067daec265f10fbc036f86a1861c176a2.
```

R-874 pins both, so the audit-level dependency chain uses the centered,
nonzero, zero-entropy formulation actually assumed by R-870.  A revised R-870
primary manifest should replace its pre-repair R-865 pin with this audited
chain.

---

## 2. The exact scope and three-row Schur calculation pass

R-870 begins on the Pinsker-localized base produced before the channel
readers are selected:

```text
T invertible and mixing,                  h_mu(T)=0,
0!=phi,psi in L_infinity intersect L2_0,
xi_j=(U^(a_j)phi)(U^(b_j)psi)
       /(||phi||_2||psi||_2).                           (2.1)
```

The selected physical times are fully escaping, the packet norms tend to
one, and the late crossed Grams tend tail-uniformly to a real
`theta in (0,1)`.  Thus `G_j=||xi_j||_2^2` is nonzero on a late tail and the
rank-one projection `P_j` is well typed.

For `i<j<k`, exact projection algebra gives

```text
<xi_i,(I-P_j)xi_k>
 =C_(i,k)-C_(i,j)G_j^(-1)C_(j,k).                       (2.2)
```

All three crossed Grams in (2.2) tend to `theta` and `G_j->1`; hence

```text
(2.2) ->theta-theta^2=theta(1-theta)>0.                  (2.3)
```

This uses one fixed late triple after its tolerance is chosen.  It requires
no growing-block interchange, mixing rate, or multiplication of WOT limits.
The scalar formula is also independent of which standard complex-inner-
product convention is used, since its limiting coefficient is the real
number `theta=||eta||_2^2`.

The open statement forcing (2.2) to zero is deliberately written in scalar
correlation form.  R-870 explicitly warns that `P_j` is a global Hilbert
projection, not a physical event or conditional expectation.  Ordinary
twofold mixing therefore supplies no hidden proof of the release.

### 2.1 Self-contained theorem-box repair

The opening and Section 5.1 context make all types clear, but Lemma 7.1 by
itself says only “`T` mixing with zero entropy” and “fixed bounded centered
functions.”  For a reusable frozen lemma it should say:

> Let `T` be an invertible mixing automorphism of a standard probability
> space with `h_mu(T)=0`; let fixed
> `0!=phi,psi in L_infinity intersect L2_0`; define every literal row by
> (2.1); and let its six physical packet times be mutually escaping.

The correlations and conclusion in (7.1)--(7.2) may then remain unchanged.
This is a typing repair, not a new mathematical assumption: every item is
already present in the route that invokes the lemma.

---

## 3. Equicorrelation PSD and the printed spectrum both pass

For

```text
G_N=(1-theta)I_N+theta 11^*,       0<theta<1,             (3.1)
```

the all-ones direction has eigenvalue `1+(N-1)theta`, while its
`(N-1)`-dimensional orthogonal complement has eigenvalue `1-theta`.
Therefore

```text
det G_N=(1-theta)^(N-1)[1+(N-1)theta]>0.                 (3.2)
```

Every principal submatrix is another matrix of the form (3.1), so all
principal minors are positive.  The realization

```text
e_j=sqrt(theta)e_0+sqrt(1-theta)e_j                      (3.3)
```

is exact.  Its middle-row complement is

```text
<e_i,(I-P_j)e_k>=theta(1-theta)>0,                       (3.4)
```

and the `N`-old-row projection and residual formulas in R-870 are correct.
Thus PSD does not contradict the strict branch.

The frozen display lists these two eigenvalues exactly once each, with the
correct multiplicities.  Its determinant and realization agree.  There is no
PSD or spectrum wording repair.

---

## 4. Common-plus-wanderer and van der Corput are correct

With `eta=weak-lim xi_j` and `||eta||_2^2=theta`, define

```text
w_j=xi_j-eta.                                             (4.1)
```

Weak convergence and the tail-uniform Gram law give

```text
w_j ->0 weakly,
||w_j||_2^2 ->1-theta,
<w_i,w_j> ->0 uniformly for late i<j.                    (4.2)
```

The uniform assertion is legal: besides the uniform crossed Gram, the two
one-index scalar sequences `<xi_i,eta>` and `<eta,xi_j>` converge to
`theta`, and ordinary convergence is uniform on a tail.

For a late block of `N` rows,

```text
A_N=N^(-1)sum_j xi_j,
||A_N||_2^2 ->theta+(1-theta)/N,
||A_N-eta||_2^2 ->(1-theta)/N.                           (4.3)
```

Hence the block averages recover the common component strongly.  Van der
Corput merely repackages the positive average cross correlations; it cannot
make `eta` vanish.  Translating a frozen block and applying mean ergodicity
also creates no invariant nonzero vector because `eta` is centered.

The proposed moving-packet Blum--Hanson estimate would force the left side
of (4.3) to zero and is therefore a theorem-strength alternative, not an
available consequence of ordinary Blum--Hanson.  R-870 scopes this correctly.

---

## 5. Superlacunary thinning: the circuit conclusion needs a coefficient bound

The two-site overlap statement passes.  Two translates of
`{0,d_i}` and `{0,d_j}` share both sites exactly when `d_i=+d_j` or
`d_i=-d_j`.

The recursive thinning

```text
|d_(n+1)|>n[1+sum_(t<=n)|d_t|]                           (5.1)
```

is also legal because `|d_j|->infinity`, and a subsequence preserves the
tail Gram law.

What (5.1) proves is the following quantified statement.  If a relation has
newest stage `m`, `c_m!=0`, and

```text
max_(t<=m)|c_t|<=m-1,                                    (5.2)
```

then

```text
|c_m d_m|>=|d_m|
 >(m-1)sum_(t<m)|d_t|
 >=|sum_(t<m)c_t d_t|,                                   (5.3)
```

so the relation cannot vanish.  Equivalently, for every fixed coefficient
bound `B`, delete the first `B+1` retained stages; no later relation with all
coefficients bounded by `B` is possible.

Bounding only `|c_m|` above supplies no control on the old sum.  The gaps
`10,1000` already satisfy the first superlacunary inequality, but
`100*10-1*1000=0`; the newest coefficient is one.  Thus the frozen phrase
“whose newest coefficient is bounded by its stage” must be replaced by
(5.2).

Repeated/opposite gaps, two-level diamonds, and any **fixed prescribed**
finite overlap circuit use a fixed coefficient catalogue, so the intended
conclusion survives after deleting a prefix.  No forced recurrence is
obtained from arbitrary row chronology.  Only the general quantifier needs
repair.

---

## 6. Spectral domination is correctly routed through the cluster channel

This is the most delicate successful part of R-870.  It does not evaluate an
arbitrary product-`L2` vector on a singular graph and does not identify the
spectral measure of a pointwise product with a convolution.

Let `lambda` be the R-865 graph-cluster joining and

```text
K v=E_lambda[v(y,z)|x],
v=phi tensor psi,
eta=Kv/||v||_2.                                          (6.1)
```

Diagonal invariance of `lambda` makes `K` intertwine `U tensor U` with `U`.
Conditional expectation makes `K` a contraction.  Therefore for every
trigonometric polynomial `p`,

```text
||p(U)eta||_2^2
 <=||p(U tensor U)v||_2^2/||v||_2^2.                    (6.2)
```

Fejer--Riesz factorization and uniform approximation of nonnegative
continuous functions turn (6.2) into the measure inequality

```text
sigma_eta <=sigma_v/||v||_2^2
           =(sigma_phi*sigma_psi)
             /(||phi||_2^2||psi||_2^2).                 (6.3)
```

The normalization is essential: the right side of (6.3) has total mass one,
while `sigma_eta` has mass `theta`.  The convolution identity belongs to
`v` under `U tensor U` on the product space.  R-870 explicitly disclaims the
corresponding identity for the pointwise product `phi psi` in one copy.

Mixing makes the centered measures Rajchman, but convolution overlap may be
large; hence Rajchman decay does not kill `eta`.  The maximal-spectral-type
disjointness subcase does kill it by (6.3), but zero entropy supplies no such
disjointness.  All these claims pass.

---

## 7. Pinsker and sparse entropy supply no missing independence

On a zero-entropy system the completed Pinsker algebra is the whole
probability algebra.  Conditional expectation onto it is the identity, so
relative-K localization cannot be run a second time to decorrelate the
moving packets.  R-870 uses Pinsker only in the valid earlier order: to
localize the original defect and close the `theta=1` edge.

The sparse-entropy firewall is also correct.  Given one finite partition and
a frozen finite join of previously selected times, ordinary mixing makes one
sufficiently remote new translate arbitrarily independent of that finite
join.  Recursive choice with summable errors and rapidly growing gaps gives
a density-zero sample whose finite-prefix entropy is arbitrarily close to
the sum of one-site entropies.  This does not contradict zero KS entropy,
which is a Følner-interval rate.

Thus neither zero entropy nor the full Pinsker algebra implies a uniform
moving-packet Blum--Hanson bound or the three-row release.

---

## 8. The static Rademacher firewall is valid but has a precise boundary

Every nontrivial mixing standard probability automorphism is atomless; R-870
prudently states the firewall for an atomless mixing zero-entropy base.  Its
underlying probability space supports statically independent fair signs
`R_0,R_1,...`.  For

```text
zeta_j=sqrt(theta)R_0+sqrt(1-theta)R_j                    (8.1)
```

one has exactly

```text
E zeta_j=0,
||zeta_j||_2=1,
<zeta_i,zeta_j>=theta        (i!=j),
zeta_j ->sqrt(theta)R_0 weakly.                           (8.2)
```

The functions are uniformly bounded.  Static independence across the
catalogue index does not create a positive-entropy dynamical factor: the
given action of `T` is unchanged.  Mixing makes every fixed centered orbit
correlation Rajchman.  Thus the model genuinely realizes the PSD,
common-wanderer, Cesaro, fixed-orbit mixing, and zero-entropy soft data while
violating the proposed Schur release.

It is not a graph counterexample because the catalogue index is not generated
by two remote powers of fixed centered readers.  But its exact scope must be
stated carefully.  The model has not supplied fixed `phi,psi`, a graph
cluster `lambda`, or a conditional channel `K` satisfying (6.1)--(6.3).
Those are consequences of the full literal graph-origin package, not generic
soft Hilbert properties.

Accordingly the valid conclusion is:

> PSD, common-plus-wanderer geometry, Cesaro/van der Corput behavior, fixed
> Rajchman orbit decay, and zero entropy do not imply the Schur release
> without the full literal graph-origin package.

The stronger slogan “two-packet syntax is precisely the sole missing
property” is not established if it is meant to include spectral domination
or cluster consistency among the already realized soft properties.  Repair
“omits exactly (0.1)” to “omits the full graph-origin package (0.1), and is
not claimed to realize its channel/spectral consequences.”

---

## 9. Sufficient is correct; equivalent would be too strong

Lemma 7.1 assumes only one sequence of late triples whose three cross
correlations tend to the same strict `theta` and whose middle norm tends to
one.  If its asserted Schur release held, elementary algebra would contradict
those limits.  Thus it rules out every such local triple sequence.

This is sufficient for the R-865 strict branch, because a tail-uniform Gram
family supplies such triples.  The converse has not been proved: the direct
R-865 gate excludes a full weak-limit/tail-Gram configuration, whereas Lemma
7.1 is a stronger local assertion about every qualifying triple sequence.
R-870 consistently calls the lemma “sufficient” and “theorem-strength”; it
does not call it equivalent.  That wording passes and must be preserved.

The claim that a nonzero weak limit of centered literal two-packet rows is a
scalar witness to failure of threefold mixing is correct.  Pairing the weak
limit with a fixed bounded approximation supplies a nonvanishing centered
triple coefficient; conversely R-865 extracts such a simple tensor from every
bad triple cluster after Pinsker localization.

---

## 10. Final audited ledger

```text
centered nonzero mixing zero-entropy scope;                    PASS
three-row Schur residual ->theta(1-theta);                     PASS
equicorrelation PSD, determinant, realization;                PASS
printed eigenvalue multiplicity list;                         PASS
common-plus-wanderer decomposition;                            PASS
van der Corput/Cesaro recovers eta;                            PASS
superlacunary thinning and fixed circuit avoidance;            PASS
all-coefficient quantifier in the thinning claim;             REPAIR
cluster-K spectral domination with normalization;             PASS
Pinsker and sparse-entropy firewalls;                          PASS
static independent Rademacher soft firewall;                  PASS
“omits exactly / sole missing property” slogan;               REPAIR
Lemma 7.1 self-contained nonzero/invertible typing and pin;    REPAIR
Lemma 7.1 sufficient, not equivalent;                         PASS

literal centered two-packet graph origin
 ->three-row Schur release;                                   OPEN
threefold mixing from current inputs;                         OPEN
arbitrary-arity bridge and universal multiple mixing;         OPEN
same-one-T graph counterexample;                               NONE.
```

After the three release repairs, R-870 is a valid and useful negative result:
all presently tested soft mechanisms accept the strict common component, and
the remaining order-three task is a genuinely graph-specific sufficient
three-row theorem.  No current argument proves it.
