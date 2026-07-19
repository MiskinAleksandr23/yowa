# R-877: re-audit of repaired R-870 scalar-return decoherence direct attack

## 0. Verdict

**PASS / ALL R-874 REPAIRS COMPLETE / THREE-ROW SCHUR GATE STILL OPEN.**

The repaired R-870 closes all three release defects identified by R-874.

1. Superlacunary relation avoidance now bounds **all** coefficients at the
   newest stage and gives the equivalent fixed-bound-after-a-tail statement.
2. The primary checker explicitly retains the regression firewall
   `100*10-1000=0`, so a future edit cannot silently revert to bounding only
   the newest coefficient.
3. The static Rademacher model is now said to omit the **full literal
   graph-origin package**, including its associated cluster channel `K` and
   normalized spectral domination.  It no longer claims that bare two-factor
   syntax is the sole missing analytic property.
4. Lemma 7.1 is self-contained: invertibility, standard probability-space
   type, zero entropy, nonzero bounded centered readers, literal normalized
   packet rows, and full six-time escape are all explicit.
5. The repaired manifest and checker pin the audited R-865 chain.

Equation numbering is consistent after insertion of the new coefficient
bound as `(4.4)` and renumbering of the signature display to `(4.5)`.  The
three-row Schur calculation, PSD/common-wanderer and van der Corput ledgers,
cluster-channel spectral domination, Pinsker/sparse-entropy firewall, and
honest open-scope ledger are unchanged and pass.

R-870 remains a negative/direct-attack report.  It proves no graph-specific
Schur release, no threefold mixing theorem, no arbitrary-arity bridge, and no
same-one-`T` counterexample.

---

## 1. Frozen repaired provenance

The repaired manifest
`scalar_return_decoherence_direct_attack_repaired_r870.sha256` has SHA-256

```text
8cebf53255ca105d005c3baaf9f6c5bd79468a855160864ec9717d0022d50efe.
```

It freezes

```text
414acb7490684d886955f6c4e9cc52f6c8a0a919dc3bc7f08c1832639a7fd261
  r870_scalar_return_decoherence_direct_attack.md

26d30ccac091e93d09a66a330237e3090bd90fa0c23d723bde7dd27614d5e243
  verify_r870_scalar_return_decoherence_direct_attack.py

e697b7447b6417c102cc1ae098eb567b251e22b90d7da350c4f382adaceb9c9e
  audit_scalar_return_decoherence_direct_r874.sha256

ae282cd639befa69d8a326bb13204e8d7da78861939f4ac66e64ad3a085aee7a
  direct_triple_scalar_return_reduction_audited_r865.sha256
```

and retains the audited R-860, R-851, and R-855 dependencies.  The audited
R-865 manifest itself pins the repaired R-865 primary and the passing R-872
re-audit.  Hence the old pre-R-869 R-865 wording is no longer the operative
dependency.

The repaired manifest, its primary checker, the R-874 manifest, the audited
R-865 manifest, and the independent R-877 checker all pass.  R-877 does not
edit the repaired primary artifacts.

---

## 2. The all-coefficient superlacunary quantifier is now exact

After thinning the packet gaps, R-870 has

```text
|d_(j_(n+1))|>n[1+sum_(t<=n)|d_(j_t)|].                 (2.1)
```

For an integer relation whose newest retained stage is `n+1`, the repaired
hypothesis is

```text
c_(n+1)!=0,                 max_t |c_t|<=n.              (2.2)
```

The newest term has modulus at least `|d_(j_(n+1))|`, whereas all old terms
together have modulus at most

```text
n sum_(t<=n)|d_(j_t)|.                                   (2.3)
```

Equations (2.1)--(2.3) strictly separate the two quantities, so the relation
cannot vanish.  This proof now controls every older coefficient; it no longer
uses the invalid “newest coefficient only” quantifier.

The equivalent fixed-catalogue version is also correct.  Given a fixed bound
`B`, delete enough retained stages that their global stage is greater than
`B`; then every later relation with all coefficients bounded by `B` falls
under (2.2).  Repeated/opposite gaps, two-level diamonds, and any prescribed
finite overlap circuit use such a frozen finite coefficient catalogue.

### 2.1 The regression firewall is explicit

The repaired primary checker contains

```text
gaps=(10,1000,1000000,10^10),
assert 100*gaps[0]-gaps[1]==0.                            (2.4)
```

The first two gaps satisfy the relevant superlacunary inequality, and the
newest coefficient in (2.4) has modulus one.  Thus (2.4) directly demonstrates
why an older coefficient cannot be left uncontrolled.  The checker's existing
`[-3,3]` exhaustive test verifies a finite valid bounded catalogue, while
(2.4) guards the exact R-874 failure mode.

The independent R-877 checker additionally enumerates the corrected
stage-dependent bounds, so the proof and executable shadows agree.

---

## 3. The firewall now distinguishes soft data from the full graph package

On an atomless mixing zero-entropy base, the static family

```text
zeta_j=sqrt(theta)R_0+sqrt(1-theta)R_j                   (3.1)
```

still gives an exact and useful firewall:

```text
E zeta_j=0,
||zeta_j||_2=1,
<zeta_i,zeta_j>=theta       for i!=j,
zeta_j ->sqrt(theta)R_0 weakly.                           (3.2)
```

It realizes centered uniform boundedness, PSD, common-plus-wanderer geometry,
Cesaro/van der Corput behavior, fixed-orbit Rajchman decay, and zero dynamical
entropy.  Static independence of the catalogue does not alter the action of
`T` or create a Bernoulli time factor.

The repaired text now says exactly what is absent:

```text
the index j is not a pair of remote powers of two fixed centered functions,
and no associated graph-cluster channel K supplies normalized spectral
domination.                                                (3.3)
```

Therefore the firewall proves only that the enumerated soft properties do
not imply the Schur release without the full package.  It is not a graph
counterexample, does not claim to satisfy the cluster-channel inequality, and
does not reduce the missing package to the visual syntax of a two-factor
product alone.

This is the exact scope correction requested by R-874.

---

## 4. Lemma 7.1 is now self-contained and correctly only sufficient

The repaired lemma states all of the following inside its own theorem box:

```text
T is an invertible mixing automorphism of a standard probability space;
h_mu(T)=0;
0!=phi,psi in L_infinity(mu) intersect L2_0(mu);
xi_l=(U^(a_l)phi)(U^(b_l)psi)/||phi tensor psi||_2;
i_n<j_n<k_n and all six physical times mutually escape.  (4.1)
```

The denominator in (4.1) is nonzero because both readers are nonzero, and
ordinary mixing supplies the packet norm limits used in the R-865 route.
The correlation hypotheses and proposed release are then

```text
G_(j_n)->1,
C_(i_n,j_n),C_(j_n,k_n),C_(i_n,k_n)->theta in (0,1),

C_(i_n,k_n)
 -C_(i_n,j_n)G_(j_n)^(-1)C_(j_n,k_n)->0.                (4.2)
```

The lemma remains explicitly labelled “sufficient, open.”  It is sufficient
because every R-865 tail-uniform strict Gram selector supplies qualifying
triples.  It is not advertised as equivalent: (4.2) is a local assertion for
every triple sequence and is potentially stronger than excluding the full
weak-limit/tail-Gram configuration.

No equality secret, process privacy, or physical interpretation of the
rank-one Hilbert projection is imported.

---

## 5. Equation-number audit

The repaired Section 4 declarations occur in the correct order:

```text
(4.1) packet shape and directed gap;
(4.2) equal/opposite gap double-overlap condition;
(4.3) superlacunary selector;
(4.4) all-coefficient bound;
(4.5) full three-point row signatures.
```

The later sparse-entropy paragraph correctly refers to the superlacunary set
as `(4.3)`.  No prose still uses `(4.4)` for the signature display.

Sections 5--7 retain their consistent labels:

```text
(5.1)--(5.3) cluster-channel spectral domination and disjointness;
(6.1)--(6.4) static Rademacher firewall;
(7.1)--(7.2) Schur-release hypotheses and conclusion.
```

All prose references point to the intended formulas.  No stale numbering was
found.

---

## 6. The Schur, PSD, common-wanderer, and van der Corput core is unchanged

For one late triple `i<j<k`, exact rank-one algebra still gives

```text
R_(i,j,k)
 =C_(i,k)-C_(i,j)G_j^(-1)C_(j,k)
 =<xi_i,(I-P_j)xi_k>.                                    (6.1)
```

The tail-uniform strict Gram law implies

```text
R_(i,j,k)->theta(1-theta)>0.                              (6.2)
```

The ideal Gram

```text
(1-theta)I_N+theta 11^*                                  (6.3)
```

has eigenvalues `1-theta` with multiplicity `N-1` and
`1+(N-1)theta` with multiplicity one.  Its determinant is positive and its
three-row Schur complement is precisely (6.2).  PSD therefore accepts rather
than excludes every strict parameter.

Writing `xi_j=eta+w_j` still yields weakly escaping asymptotically orthogonal
wanderers of norm squared `1-theta`.  Late Cesaro averages converge strongly
to `eta`; van der Corput recovers the common component and supplies no
contradiction.  These calculations were not changed by the repair.

---

## 7. Spectral domination remains correctly normalized and cluster-only

Let `lambda` be the R-865 cluster, let

```text
K v=E_lambda[v(y,z)|x],
v=phi tensor psi,
eta=Kv/||v||_2.                                          (7.1)
```

Diagonal invariance makes `K` intertwine `U tensor U` with `U`, and
conditional expectation makes it a contraction.  Therefore

```text
||p(U)eta||_2^2
 <=||p(U tensor U)v||_2^2/||v||_2^2                     (7.2)
```

for every trigonometric polynomial `p`, and hence

```text
sigma_eta
 <=(sigma_phi*sigma_psi)/(||phi||_2^2||psi||_2^2).       (7.3)
```

The convolution belongs to the tensor-product vector on `L2(mu^2)`.  The
report continues to disclaim the false pointwise-product spectral identity
inside a single arbitrary system.  The normalization in (7.3) gives a
probability measure on the right and mass `theta` on the left.

Rajchman decay is compatible with domination and does not kill `eta`.
Spectral disjointness gives a valid special case, but neither mixing nor zero
entropy supplies it generally.  The repaired firewall language now respects
this cluster-only boundary.

---

## 8. Pinsker, entropy, and final open scope are unchanged

On the localized zero-entropy base the completed Pinsker algebra is the full
probability algebra, so conditional expectation onto it is the identity and
provides no second relative-K independence theorem.  Recursive ordinary
mixing can make a density-zero sample of a finite partition nearly independent
at each newly frozen stage; zero KS entropy on Følner intervals therefore
does not control arbitrary superlacunary samples.

The final repaired ledger remains honest:

```text
all-coefficient superlacunary relation exclusion;             PROVED
fixed finite packet circuit forced by arbitrary chronology;   FALSE
three-row Schur return ->theta(1-theta);                       PROVED
PSD/common-wanderer/van der Corput firewalls;                  PROVED
cluster-K normalized spectral domination;                     PROVED
spectral disjointness subcase ->eta=0;                         PROVED
zero entropy ->uniform sparse packet decorrelation;            NOT PROVED

literal centered two-packet full graph-origin package
 ->three-row Schur release;                                   OPEN
G_graph-origin-scalar-return-decoherence;                      OPEN
threefold mixing from current inputs;                         OPEN
arbitrary-arity bridge and universal multiple mixing;         OPEN
same-one-T graph counterexample;                               NONE.
```

The R-877 verdict is **PASS**.  The repaired R-870 is a correctly scoped
normal form and firewall analysis, not a proof of the theorem it isolates.
