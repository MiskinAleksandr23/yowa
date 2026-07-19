# R-881: theorem-wide audit of the current direct scalar route

## 0. Verdict

**PASS / DIRECT CHANNEL ROUTE CORRECTLY REPLACES THE COMPILER ROUTE /
THE NORM-ONE EDGE IS CLOSED AT EVERY FINITE ARITY / ONE STRICT
GRAPH-ORIGIN GATE REMAINS FOR EACH PACKET ARITY / NO MULTIPLE-MIXING
THEOREM IS CLAIMED.**

The repaired and audited R-865, R-870, R-871 and R-875 chain is consistent
with the older theorem-wide dependency audit R-850.  It gives a genuinely
shorter *conditional reduction*, not a proof of the open theorem.

For a least failed order `r>=3`, put `s=r-1`.  Pinsker-first localization and
least-order minimality give a mixing zero-entropy factor which is mixing
through order `s`, together with a nonproduct `(s+1)`-fold graph cluster all
of whose proper marginals are product.  Its full-top conditional channel
directly exposes fixed nonzero bounded centered readers

```text
phi_1,...,phi_s
```

and normalized literal packets

```text
xi_j=product_(a=1)^s U^(n_(a,j))phi_a / product_a||phi_a||_2.  (0.1)
```

After one tail-fully-separated selector,

```text
xi_j ->eta weakly,
||xi_j||_2^2 ->1,
<xi_i,xi_k> ->theta=||eta||_2^2
  uniformly on late i<k,                         0<theta<=1. (0.2)
```

The edge `theta=1` is impossible for every finite `s>=2`.  The only
unclosed branch is `0<theta<1`.  Its exact minimal statement is the family

### `G_s`: no strict centered same-`T` `s`-packet Gram, `s>=2`

on one mixing zero-entropy transformation which is mixing through order
`s`.  Equivalently *within the selected normal form*, (0.1)--(0.2) may not
have `0<theta<1`.  A three-row Schur-release theorem is a useful sufficient
way to prove `G_s`, but it is potentially stronger and is not silently
identified with the minimal no-strict-Gram assertion.

`G_2` is the R-865/R-870 triple gate.  For `s>=3`, R-871/R-875 leave new
literal multi-packet gates.  Proving only `G_2` would prove at most the
threefold step.  It would not prove `G_s` for any `s>=3` and would not prove
mixing of all finite orders.

---

## 1. Frozen provenance

This audit uses the following audited manifests:

```text
1f1b2c109952cec2b104fd6b84cf5fe375518986f59764e2613acf455423f4ba
  theorem_wide_dependency_audit_r850.sha256

ae282cd639befa69d8a326bb13204e8d7da78861939f4ac66e64ad3a085aee7a
  direct_triple_scalar_return_reduction_audited_r865.sha256

fffab4ae5100785ba65bcac7bd82e142e738ee408305fcd2f6d1033c9d79c49b
  scalar_return_decoherence_direct_attack_audited_r870.sha256

eea891b338b235b443504835fb42daca4b5bf500c1f2f611e7088e1b74bfaa94
  arbitrary_arity_direct_scalar_return_reduction_audited_r871.sha256

6fdf0d30459ba2edd7297eff5f1c9c5cdc3dabfa417dbce1c78049aaa74c8126
  arbitrary_arity_strict_gate_direct_attack_audited_r875.sha256.
```

Their primary reports have hashes

```text
171c3373c9ffde7962d5b5de85cd0979b08bc8afa335f086062427bb4fd34a52
  r850_theorem_wide_dependency_audit.md

25d6bea0a6f6cea79727ae97401b1f135c66033c03c93315275fde84fb08bfac
  r865_direct_triple_scalar_return_reduction.md

414acb7490684d886955f6c4e9cc52f6c8a0a919dc3bc7f08c1832639a7fd261
  r870_scalar_return_decoherence_direct_attack.md

bb604bcb749e3786cef81bb54552dd29d85e6d5921a156388d1029136a740d5d
  r871_arbitrary_arity_direct_scalar_return_reduction.md

834a3d457572f0cfe6dcd17942bd082b7185d62423cc89cdbade793e1733a47b
  r875_arbitrary_arity_strict_gate_direct_attack.md.
```

All five audited manifests and all manifests nested by them pass.  The
independent R-881 checker does not import any primary checker.  Its finite
models audit the dependency wording, the scalar Schur algebra, the
proper-face/full-top arity wall, the pure-`2s` cumulant identity and the
common Haar-stabilizer algebra.  They do not prove the open graph-origin
gates or the imported compact-group entropy theorem.

---

## 2. Exact map from R-850's C1--C5 to the direct route

R-850 described the old compiler--attainment route.  The direct route starts
from the same legal theorem entrance but does not enter that compiler.  The
correct map is:

| R-850 bridge | Status on the direct scalar route | Exact reason |
|---|---|---|
| `C1` compiler/exhaustiveness | **BYPASSED** | The conditional channel `K` is formed directly from the least-order graph cluster; no leaf compiler or reader catalogue is used. |
| `C2` one response-minimal fixed payload | **BYPASSED** | Density of bounded centered algebraic simple tensors gives one fixed literal `v=phi_1 tensor ... tensor phi_s` with `Kv!=0`. |
| `C3` response-minimal saturation / strict-channel elimination | **REPLACED, OPEN** | The direct route splits `theta=1` from `0<theta<1`.  The first edge is closed; the second is precisely `G_s`.  Original Gamma saturation is unnecessary, but its hard strict-channel role has not disappeared. |
| `C4` abstract attainment to one finite graph decoder | **BYPASSED** | No abstract R-817 limit vector is exposed.  The tensor `v` is fixed, bounded and simple before the norm split; at `theta=1` it itself is the exact decoder. |
| `C5` arbitrary-arity terminal and induction closure | **REPLACED, OPEN** | R-871 supplies the direct normal form and closes `theta=1` for all finite `s`, but the entire family `G_s`, `s>=2`, remains.  There is no descent from all `s` to `s=2`. |

Thus it is safe to say that C1--C4 are *conditionally bypassed* at every
fixed least failed order, provided one remembers that `G_s` replaces the
substantive strict-sector work formerly assigned to C3.  It is unsafe to say
that C3 has been proved.  Likewise the all-arity construction replaces the
old formulation of C5 but does not solve its terminal content.

R-813's preliminary cluster weak-mixing gate is also bypassed.  The
implication

```text
nonproduct cluster ->K_top!=0 ->one fixed simple top tensor             (2.1)
```

uses only proper-product marginals and conditional expectation, not
ergodicity or weak mixing of the cluster.

The theorem entrance itself is not bypassed: Pinsker localization must be
performed before `K` and the `phi_a` are selected, and least-order
minimality is what supplies productness of every proper face and the known
`s`-fold mixing used in the same-row norm.

---

## 3. Independent audit of the norm-one edge for all finite arities

Assume `theta=1`.  Conditional Pythagoras gives

```text
product_(a=1)^s phi_a(x_a)=f(x_0)              lambda-a.s.,   (3.1)
f=Kv!=0,
```

and weak convergence plus convergence of norms gives strong convergence of
the literal graph pullbacks.  The important new point in R-871 is that
(3.1) is impossible for every finite `s>=2`, not only for two remote roles.

### 3.1 Constant moduli

Fix a remote role `i`.  Test the squared modulus of (3.1) against an
arbitrary bounded function of the other `s-1` remote variables.  The
`(x_0,x_(-i))` marginal is product, while the full remote marginal is
`mu^s`.  Therefore

```text
||f||_2^2
 =||phi_i||_2^2 product_(a!=i)|phi_a(x_a)|^2       a.e.      (3.2)
```

The constant is positive.  Applying (3.2) for every `i`, with `s>=2`,
forces every `|phi_a|` to be a positive constant and also makes `|f|`
constant.  This argument uses both proper marginal tables in their correct
places; it does not assume a false conditional independence of `x_i` given
`(x_0,x_(-i))`.

### 3.2 Phase processes and one common stabilizer

Normalize the complete orbit processes to unit phases and write

```text
A_1,...,A_s independent under the full remote product law,
C=product_a A_a,
law(C)=law(F).                                                (3.3)
```

For each `i`, let `B_i=product_(a!=i)A_a`.  Proper product marginals and
(3.1) give

```text
A_i independent B_i,
C independent A_i,
C independent B_i,
C=A_i B_i.                                                   (3.4)
```

R-823's audited pairwise-independent product lemma makes the three laws in
(3.4) Haar measures on cosets of one closed subgroup `L_i` of the compact
phase-process group.  Crucially,

```text
L_i=Stab(law(C)),                                             (3.5)
```

so the common law of `C` makes all `L_i` equal.  Stationarity makes the
common subgroup shift invariant.  A two-copy difference map removes the
affine coset and produces a mixing zero-entropy compact linear factor.
The compact-abelian entropy theorem already audited in R-823 forces this
subgroup to be trivial.  Then every `A_i` is deterministic and shift fixed,
contradicting the nonzero centering of `phi_i`.

This proof is genuinely `s`-ary; it applies separately to every finite
`s>=2`.  It does not group the original row into a triple, and it does not
say anything about the strict branch.

---

## 4. The exact remaining strict gates

For each fixed integer `s>=2`, define `G_s` as follows.

> Let `T` be an invertible transformation of a standard probability space,
> with `h_mu(T)=0`, which is mixing of every order at most `s`.  Fix
> nonzero `phi_1,...,phi_s in L_infinity(mu) intersect L2_0(mu)`.  Let the
> signed physical times in (0.1) be tail-fully separated across rows as
> well as within each row.  If `xi_j ->eta` weakly and
> `||xi_j||_2^2 ->1`, then `||eta||_2^2` cannot lie in `(0,1)`.

This is the minimal gate exactly matched to the output of R-871.  On its
legal selector it is equivalent to excluding a tail-uniform scalar Gram

```text
G_j->1,                 C_(i,k)->theta in (0,1).             (4.1)
```

No global Hilbert-space statement without literal packet origin can prove
it: the common-plus-private Gram `(1-theta)I+theta 11^*` is positive for
every `0<theta<1` and occurs in static zero-entropy firewalls.

### 4.1 A finite sufficient Schur gate

For three late rows put

```text
R_(i,j,k)
 =C_(i,k)-C_(i,j)C_(j,k)/G_j
 =<xi_i,(I-P_j)xi_k>.                                      (4.2)
```

The scalar tail law alone forces

```text
R_(i,j,k)->theta(1-theta)>0.                               (4.3)
```

Therefore a same-one-`T` theorem forcing (4.2) to zero for the legal
three-row packet configurations would prove `G_s`.  This is the
R-870/R-875 Schur-release formulation.  It is a **sufficient local lemma**,
not an already available consequence of positivity, ordinary mixing,
zero entropy, proper-face conditioning, or the abstract projection `P_j`.
Nor must the minimal no-strict-Gram gate be advertised as proving every
stand-alone Schur-release statement.

### 4.2 The first uncontrolled correlation has order `2s`

For two different packet rows,

```text
C_(i,k)=d^(-2) E product_a
              conjugate(U^(n_(a,i))phi_a)
                        U^(n_(a,k))phi_a,
d=product_a||phi_a||_2.                                    (4.4)
```

All `2s` physical times are separated.  Known mixing through order `s`
makes every marginal of at most `s` centered readers product.  In every
nontrivial partition of `2s` indices some block has size at most `s`, so
that block's cumulant vanishes.  Hence the cluster limit of (4.4) is exactly
the normalized pure joint cumulant of order `2s`.

This is only a typing theorem.  Lower-order mixing removes decomposable
partition terms but does not kill the remaining top cumulant.  The Schur
quantity is one such `2s`-cumulant minus a product of two separately typed
`2s`-cumulants, divided by the independently controlled same-row norm.

---

## 5. Why the two-packet/triple gate does not imply all arities

The arity wall is structural.

1. For `s>2`, every proper-face conditional channel is expectation onto
   constants:

   ```text
   K_A g=(int g dmu^A)1,                    A proper.          (5.1)
   ```

   Constants survive, but every centered response missing one role is
   zero.  Deleting roles destroys rather than exposes the nonzero full-top
   response.
2. Currying with nonconstant readers retains their shifted factors in every
   graph row.  It gives an algebraic bilinear form with all `s` physical
   packets still present, not two fixed observables of the R-870 type.
3. Translating by an anchor makes the remaining bracket depend on the row.
   Grouping roles changes the carrier to a Cartesian power with moving
   internal offsets.  Neither operation gives a scalar-power triple on the
   original system.
4. R-875's noisy-parity firewall has all global marginals of at most `s`
   physical variables product, every proper role face product, and yet a
   strict full-top response with a nonzero pure `2s`-cumulant and positive
   Schur residual.  Thus the proper-face table alone contains no descent.
5. There is no frozen theorem saying that threefold mixing implies mixing
   of all finite orders.  That implication is part of the unresolved
   problem, not a permissible induction hypothesis.

Consequently `G_2` plus the norm-one exclusion closes a least failed
`r=3` witness only.  A least failed order `r=s+1>3` produces its own fixed
`s`-packet gate `G_s`.  Solving all of them is sufficient; solving only the
first is not.

---

## 6. Exact conditional theorem and current status

The strongest theorem licensed by the chain is conditional:

```text
[theta=1 exclusion for every finite s]                 PROVED
+[G_s for every finite s>=2]                            OPEN
 ->no least failed finite mixing order
 ->mixing of all finite orders.                           (6.1)
```

For a fixed `s`, `G_s` is required only with fixed-arity quantifiers; no
uniform rate in `s`, no uniform mixing rate and no common selector across
different arities is needed.

The audited ledger is:

```text
Pinsker-first least-order graph cluster;                         PASS
full-top nonzero channel and bounded simple tensor;             PASS
one signed tail-fully-separated Gram selector;                  PASS

R-813 cluster weak-mixing gate;                                 BYPASSED
C1 compiler/exhaustiveness;                                     BYPASSED
C2 fixed response-minimal payload;                              BYPASSED
C3 Gamma saturation;                                            REPLACED BY G_s
C4 abstract-attainment exposure;                                BYPASSED
C5 arbitrary-arity terminal;                                    REPLACED, STILL OPEN

theta=1 at every finite arity;                                  CLOSED
strict two-packet gate G_2 / triple mixing;                      OPEN
strict s-packet gates G_s for every s>=3;                        OPEN
all strict gates supplied ->universal finite mixing;            CONDITIONAL

threefold mixing from current proved inputs;                    OPEN
universal multiple mixing from current proved inputs;           OPEN
same-one-T zero-entropy graph counterexample;                    NONE.
```

The R-881 verdict is **PASS**.  The direct route has correctly exposed the
current frontier: not one universal R-747-style lemma and not merely the
triple gate, but a fixed-arity family of centered zero-entropy same-`T`
strict packet-cumulant exclusions.
