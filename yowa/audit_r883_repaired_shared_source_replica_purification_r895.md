# R-895: independent re-audit of repaired R-883/R-890

## 0. Verdict

**PASS / EVERY R-886 REPAIR IS PRESENT / THE FINITE-DECODER WORDING IS
METHOD-QUALIFIED / PROPER-FACE DISINTEGRATION LICENSES THE EXACT AMBIENT
RANK `m` / THE OPEN OUTPUT GATE IS FULLY HAAR-LICENSED / THE TRIANGULAR
COMPILER, REPLICA LLN, AND EXCHANGEABLE-MEAN CORE ARE UNCHANGED / ALL
FINITE-PURE, SCHUR, INDUCTION, AND MULTIPLE-MIXING CONCLUSIONS REMAIN OPEN.**

R-890 repairs all three defects isolated by the hostile R-886 audit.  The
title and verdict now say only that the displayed replica procedures have
not **produced** a fixed finite pure decoder, while finite-pure attainment is
explicitly open.  Section 4 now derives the two product carriers needed for
the rank calculation by disintegrating the proper root/remote faces.  The
displayed extraction gate now asks for a complete finite one-`T` graph
channel satisfying the full product-face package used by the audited Haar
edge, rather than merely for a pure reader on the heterogeneous relative
product.

The accepted substantive theorem remains exactly the finite shared-root
replica compiler and its conditional LLN.  For each fixed `m`, suitably
ordered fully separated literal graph rows converge to the relative product

```text
mu(dx) product_(ell=1)^m P_x(dy_ell),                    (0.1)
```

and their packet average satisfies

```text
E[A_m|X]=eta,
||A_m||_2^2=theta+(1-theta)/m,
||A_m-eta||_2^2=(1-theta)/m.                            (0.2)
```

No finite `m` attains conditional response ratio one when
`0<theta<1`.  Passing to the infinite empirical tail changes both arity and
reader, so it is not the fixed finite graph observable required by the
multiple-mixing problem.

---

## 1. Provenance and the historical R-886 boundary

The repaired primary manifest
`shared_source_replica_purification_attack_repaired_r890.sha256` has
SHA-256

```text
bebe2aa6f0f29928cf09d21f8a5f7f52f79683813b533ee8148f546c28e5d91f.
```

It freezes the current primary bytes

```text
cd24e52b68afd31cda4d9740da68cefa351e5b0ef07a15abe358cc4bad0d724a
  r883_shared_source_replica_purification_attack.md

f5c428e1633cc7a7f04ebba3ebabdf29afb67afc6e7689cba0e06810950c13e2
  verify_r883_shared_source_replica_purification_attack.py
```

and pins the R-886 audit manifest, audited R-882, audited R-812, repaired
R-871, R-878, and R-881 dependency map.  The repaired manifest and every
current dependency manifest pass.  The repaired primary checker compiles
and passes.

The older manifest `shared_source_replica_purification_attack_r883.sha256`
is the historical pre-repair freeze.  It records former hashes
`c9d438...` and `b27f78...` for the same report and checker filenames.
Likewise, the R-886 checker deliberately pins those pre-repair bytes because
its task was to audit and reject that frozen version.  Running the historical
checker directly against the repaired in-place files therefore fails at the
two expected provenance comparisons; this is not a mathematical or current
manifest failure.  R-895 pins the R-886 audit bytes and old manifest, verifies
that the old and repaired hashes differ exactly at this boundary, and then
independently checks the repaired current state.  No R-886 artifact is
rewritten.

---

## 2. The header and finite-decoder scope are repaired

The repaired title is

```text
replica averages purify; no finite pure decoder produced, attainment open.
```

The verdict similarly says

```text
NO FIXED FINITE PURE DECODER PRODUCED / FINITE-PURE ATTAINMENT OPEN.
```

These are method-qualified conclusions.  R-883 proves that its finite packet
averages have rank `m`, that finite noisy majorities retain positive error in
the sign model, and that the countable empirical tail is generally
infinite-rank.  It does not prove that some different graph-specific finite
pure reader cannot exist.  That possibility is precisely the open gate in
Sections 0 and 8.  The old unqualified verdict and the phrase claiming
purification “only at infinite rank” have been removed and are now forbidden
by the primary checker.

---

## 3. Proper-face disintegration and exact rank `m`

Let `B` be any proper subset of the `s` remote roles.  The least-failed-order
channel has

```text
lambda_(X,Y_B)=mu tensor mu^B.                            (3.1)
```

Since `lambda(dx,dy)=mu(dx)P_x(dy)`, uniqueness of disintegration in (3.1)
gives, after choosing one common conull set for the finitely many faces,

```text
(P_x)^B=mu^B.                                             (3.2)
```

In particular, for `s>=2`, both `{1}` and `{2,...,s}` are proper, hence

```text
(P_x)^{\{1\}}=mu,
(P_x)^{\{2,...,s\}}=mu^(s-1)                 for a.e. x. (3.3)
```

In the `m`-fold relative product over `X`, conditional laws multiply across
replica labels.  Therefore the role-1 supercoordinate has carrier `mu^m`,
and the complementary roles-`2,...,s` supercoordinate has carrier
`mu^(m(s-1))`.  This is exactly the missing R-886 justification; it does not
assert that the full `s`-superrole remote marginal is a product.

Write

```text
e_ell=phi_1(Y_(ell,1)),
h_ell=product_(a=2)^s phi_a(Y_(ell,a)).                  (3.4)
```

On their respective product carriers, the nonzero `e_ell` form an
orthogonal catalogue and the nonzero `h_ell` form another orthogonal
catalogue.  For distinct replica labels, a centered factor remains in each
inner product; nonzeroness follows from the nonzero centered factors
supplied by R-871.  The flattening

```text
A_m=m^(-1)sum_(ell=1)^m e_ell tensor h_ell               (3.5)
```

thus has a diagonal coefficient matrix with `m` nonzero entries.  Its
Schmidt flattening rank is `m`.  Every CP decomposition across all `s`
roles induces a decomposition of this flattening, so CP rank is at least
`m`; (3.5) supplies `m` CP summands, giving equality.

The repaired report carefully types this as the **ambient product-role
reader rank**.  This distinction is essential: the full relative joining
need not be product, but the algebraic reader (3.5) lives in the two licensed
product carriers derived from its proper faces.

---

## 4. The extraction gate now has the full Haar input type

The repaired gate
`G_zero-entropy-shared-root-replica-finite-pure-attainment(s)` asks the
same-one-`T` chronology to output all of the following at once:

1. one fixed finite-arity channel obtained as a fully separated graph
   cluster of powers of one common mixing zero-entropy transformation;
2. product remote marginal and every proper root/remote marginal product;
3. one fixed nonzero bounded centered rank-one tensor across all remote
   graph roles whose conditional response has the same `L2` norm as the
   input tensor.

That is the complete graph/product-face/equality package needed to enter the
audited finite Haar endpoint.  A pure tensor merely on
`lambda^(tensor_X m)` does not suffice: a proper face of that multirow
joining can contain an entire old nonproduct row, and grouped superroles do
not have the common carrier of a literal graph joining.

The repaired report also no longer calls this compilation logically
equivalent to the infinite-tail decoder.  It says only that producing the
full finite graph package is the proposed target of the open gate.  The
gate is a sufficient new extraction statement, not an inference already
available from relative iid, exchangeability, or zero entropy.

---

## 5. The accepted triangular compiler and LLN are unchanged

For fixed bounded readers, put

```text
K_jF(x)=F(R_j(x)),              KF(x)=int F(y)P_x(dy).    (5.1)
```

One-row graph convergence says `K_jF -> KF` weakly against every fixed
bounded root test.  With `j_1,...,j_(m-1)` frozen, the product of their
literal readers and the root test is one fixed bounded function, so the
innermost limit `j_m->infinity` is legal.  Its limit replaces only the last
factor by `KF_m`.  Repeating backward gives

```text
int f product_(ell=1)^m KF_ell dmu,                       (5.2)
```

the cylinder moment of the relative product (0.1).  Only after fixing `m`,
a finite reader catalogue, and a tolerance is the iterated limit
diagonalized into one triangular array.  No same-index multiplication of
two weak limits and no `K_j^*K_j -> K^*K` assertion occurs.

Increasing row indices and full signed physical separation are compatible
with the construction.  At every finite choice stage there is a cofinal
tail, and only finitely many distances from the root and older remote times
must be made large.  The tail-fully-separated R-871 selection supplies that
cofinality.  A second diagonal over `m` controls every fixed finite marginal;
it does not legalize a moving unbounded-arity observable in one graph limit.

Under (0.1), the packet variables are iid conditional on `X`, with mean
`eta(X)` and second moment one.  Expanding diagonal and crossed terms gives
all of (0.2), and the squared response ratio is

```text
theta/[theta+(1-theta)/m] < 1                            (5.3)
```

for every finite `m`.  It approaches one but never attains it in the strict
branch.

---

## 6. Exchangeability and the firewall remain correctly scoped

Ramsey thinning on a countable determining algebra produces consistent
spreadable row laws, hence an exchangeable row sequence with relative de
Finetti representation

```text
mu(dx) int Gamma_x(dpi) pi^(tensor infinity).             (6.1)
```

For `M(pi)=int v dpi`, the one-row channel gives `E[M|X]=eta(X)`.  The
tail-uniform strict Gram gives

```text
E|M|^2=theta=E|eta|^2.                                   (6.2)
```

Conditional Pythagoras therefore yields `M=eta(X)` almost surely.  This
collapses only the selected scalar directing mean.  It does not identify
the full directing measure `Pi` or make `Gamma_x` a point mass.

The common/private parity construction remains an exact firewall to that
stronger inference.  All controlled sets of at most `s` physical cells are
product, the selected packet mean is root-measurable and has the strict Gram,
while another full-top parity retains a hidden common bit.  Its iid-time lift
is explicitly positive entropy and non-graph, so it is neither a
zero-entropy one-`T` counterexample nor a counterexample to the requested
multiple-mixing implication.

---

## 7. Final ledger

```text
repaired R-890 manifest and current direct entries                    PASS
R-886 audit bytes and historical in-place-repair boundary             PASS
audited R-882/R-812 and repaired R-871/R-878/R-881 pins                PASS
primary and independent checker compilation/execution                  PASS

method-qualified finite-decoder wording                               PASS
proper-face disintegration P_x^1 and P_x^(2:s)                         PASS
left/right relative-replica product carriers                          PASS
ambient Schmidt and CP rank m                                         PASS
fully Haar-licensed one-T graph output type in the open gate           PASS
no false equivalence with a pure tensor on the relative product        PASS

triangular one-row-at-a-time WOT compiler                              PASS
arbitrary signed physical separation                                  PASS
conditional-iid LLN and response ratio                                PASS
exchangeable selected-mean collapse                                   PASS
common/private full-top firewall and non-graph scope                   PASS

fixed finite pure attainment                                          OPEN
same-one-T strict packet Schur release                                 OPEN
least-order induction / universal multiple mixing                      OPEN
Rokhlin's theorem                                                      OPEN.
```

R-883/R-890 is therefore suitable to register as an audited positive
replica-purification input.  Its exact contribution is the finite
relative-iid graph compiler and statistical purification; it does not close
the theorem-strength strict gate.
