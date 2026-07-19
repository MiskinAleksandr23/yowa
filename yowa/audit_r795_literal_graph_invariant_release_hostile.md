# Hostile audit of R-795: literal graph spatialization and crossed partitions

## 0. Verdict

**PASS after one material gate repair and three precision repairs in the
frozen primary.**

The following parts of R-795 are correct:

* the `eta` pairing has a legal four-row, one-sequence, common-anchor
  spatialization for every fixed finite catalogue;
* the `m` pairing is the disconnected product of the corresponding two-row
  limits;
* an elementary top term has eight endpoint groups and `8(r-1)` original
  remote-role occurrences before collisions are collected;
* fixed-row common translation gives an ordinary mean-ergodic
  factorization;
* pointwise graph WOT convergence does not license exchanging that average
  with the nested row limits;
* transpose supplies Hermitian symmetry, not anchor independence;
* the `Z/3Z` law is a valid positive pure-top algebraic stress.

However, uniform exchange of the two limits would **not by itself** identify
the R-794 `eta` and `m` invariant pairings.  The fixed-row mean-ergodic
factorization cuts the eight groups into the unshifted and shifted endpoint
halves `D|E`.  The product measure `m` cuts them into the two independent
relative-square replica-anchor blocks `A|A'`.  These are crossed `4+4`
partitions.  After a hypothetical exchange one obtains

```text
(int D deta)(int E deta)
 - (int D dm)(int E dm),                            (0.1)
```

not zero.  The same `Z/3Z` stress gives the exact residual value `20` in
(0.1).  Thus uniform mean-ergodic interchange alone is insufficient.  The
repaired primary now requires **both** that interchange and a
cross-partition/full-top identity equating the two products, or a direct
cancellation of their complete finite difference.

The audit also required two ledger precisions, both now present in the
frozen primary.

1. Late graph rows separate different base tracks `(p,j_v)`.  They cannot
   enlarge two offsets on the same track.  Same-track bounded gaps are
   fixed internal clusters or arithmetic exceptional terms; they are not
   made pairwise separated merely by choosing `j_v` later.
2. Because the row tuple used for a finite Cesaro block may depend on its
   length `M`, “a finite exceptional set of `a`” is not alone a zero-density
   proof.  What saves the statement is a uniform cardinality bound: at
   fixed depth and fixed finite catalogue each nonstructural collision is
   one affine equation in `a`, hence contributes at most one value,
   independently of the chosen row bases.  Structural all-`a` coincidences
   must instead be grouped as one color.

The harmless change-of-variable typo in Section 4 is also repaired: identity
(4.1) follows from `w=T^a z`, equivalently `z=T^(-a)w`.

The repaired R-795 therefore correctly exposes both the double-limit and
crossed-partition firewalls.  Its composite gate remains open, and no
theorem or graph-origin counterexample follows.

---

## 1. Same-row spatialization and the legal limit order

For a fixed finite tensor catalogue, the same-sequence relative-power lemma
gives nested indices `j_1,...,j_4` such that

```text
(z,Gamma_(j_1)(z),...,Gamma_(j_4)(z))
 -> kappa^[4].                                      (1.1)
```

This is exactly the endpoint marginal `eta`: all four conditional remote
replicas share one source anchor.  The product `m=rho_A tensor rho_A`
instead uses two independent anchors, each carrying two conditional
replicas.  Hence the claimed origin ledgers are correct and inequivalent.

For each finite `M`, all tests with `1<=a<=M`, all leaf offsets and all
polarized terms form one finite catalogue.  The four rows can therefore be
chosen jointly after that catalogue.  Finite averaging commutes with the
nested row limit, and a triangular choice in `M` retains every finite
rectangle.  This proves

```text
lim_M avg_(a<=M) lim_(j_1)...lim_(j_4) C_(j,a).     (1.2)
```

It supplies neither a modulus uniform in `a` nor permission to move the
Cesaro limit inside the four row limits.

The disconnected `m` term is the product of two corresponding two-row
limits.  It may also be spatialized with a second anchor displaced to
infinity, but source mixing then introduces another outer limit.  That
construction does not silently split the common anchor in (1.1).

---

## 2. Eight groups, collisions and proper faces

For one elementary rectangular top term, each of the four conditional graph
replicas contributes two endpoint groups.  Every group contains every one
of the `r-1` protected remote roles.  Thus the uncollected ledger is

```text
8 endpoint groups,       8(r-1) role occurrences.   (2.1)
```

At a finite spatialization an occurrence has the more precise affine form

```text
n_(p,j_v)+e_0+c a,       c in {-1,0,1},             (2.2)
```

after choosing an orientation.  The late-row construction controls the
base tracks `(p,j_v)`:

* different roles or different selected rows can be placed arbitrarily far
  apart after the finite offset catalogue is frozen;
* on the same track the graph base cancels, so the gap is purely the
  arithmetic expression `(e_0-e'_0)+(c-c')a`.

If `c!=c'`, one pair of occurrences has at most one collision value of `a`.
For a finite catalogue with `R` occurrence pairs, the union of all such
exceptional values has cardinality at most `R`, uniformly in the chosen
row tuple and in `M`.  Its bounded Cesaro contribution is therefore
`O(R/M)`.  If `c=c'`, the pair either never collides or is a structural
coincidence for every `a`; the latter must be multiplied and retained as a
single bounded color.  A bounded nonzero same-track gap is an internal
cluster, not a collision and not a proper face.

For `N_d` binary subset sums, exactly `N_d` of the `N_d^2` ordered address
pairs satisfy `x=y`, and exactly `N_d` satisfy `x+y=C_d`.  Thus each class
has mass `1/N_d=O(2^-d)` (up to the report's depth-index convention).  The
same uniqueness argument bounds every fixed finite family of signed address
relations by `O(1/N_d)`.

The proper-face statement must also be read at the original-role level.
If the complete monomial omits one original remote role, the relevant
conditional marginal of `kappa_z` is the fixed product marginal and the
common/disconnected anchor evaluations agree.  By contrast, collecting two
identical physical labels does not automatically delete an original role;
the grouped term may remain full top.  R-795's surviving eight-group class
correctly retains such complete terms rather than calling separation a
proper face.

---

## 3. The double-limit firewall is valid

For fixed rows collect the unshifted and commonly shifted factors as

```text
C_(j,a)=int K_j(z) H_j(T^a z)dmu(z).                (3.1)
```

The graph covariance `Gamma_j(T^a z)=U_R^aGamma_j(z)` proves (3.1).  For
fixed `j`, ordinary ergodicity gives

```text
lim_M avg_(a<=M) C_(j,a)
 =int K_j dmu int H_j dmu.                          (3.2)
```

The functions move through a bounded but nonprecompact full-top catalogue
as the rows go late.  Strong convergence of Cesaro operators supplies no
operator-norm convergence on the centered unit ball.  Therefore (3.2) is
not uniform in the row tuple.

The scalar array

```text
c_(j,a)=1_(a<=j)
```

has

```text
lim_M avg_a lim_j c_(j,a)=1,
lim_j lim_M avg_a c_(j,a)=0.                        (3.3)
```

The Bernoulli majority-window version is also valid: for a fixed
displacement, two increasingly long windows differ on a vanishing boundary
fraction and their signs agree with probability tending to one; for a fixed
window, displacements beyond its length make the centered signs independent.
It is a bounded dynamical nonuniformity example, not a graph-origin
counterexample.

A second average over the arbitrary graph-row index is not licensed.  The
selected graph sequence is not a Folner sequence in that index, and its WOT
cluster can be destroyed by such an averaging operation.

---

## 4. Why uniform row factorization still does not close R-794

The R-794 `eta` summand is

```text
int D_(i,j) widehat W^a E_(i,j)deta.                (4.1)
```

After four-row spatialization, both `D_(i,j)` and `E_(i,j)` involve all four
conditional rows.  If the forbidden interchange were granted and (3.2)
applied uniformly, the resulting `eta` contribution would be

```text
(int D_(i,j)deta)(int E_(i,j)deta).                 (4.2)
```

For `m`, the analogous expression is

```text
(int D_(i,j)dm)(int E_(i,j)dm).                     (4.3)
```

Equations (4.2) and (4.3) are not equal by mean ergodicity.  This is exactly
the warning already present in R-794: even constant invariant projections
may have different constants under `eta` and `m`.

The partition mismatch can be seen on the R-795 `Z/3Z` stress.  With
`h=(2,-1,-1)`,

```text
E h^2=2,       E h^4=6,       E h^8=86.             (4.4)
```

Before the extra translation average, the common eight-group moment minus
the disconnected replica-block moment is

```text
E h^8-(E h^4)^2=86-36=50.                           (4.5)
```

After hypothetical endpoint-half factorization, the common-anchor side is

```text
(E h^4)^2=36.                                      (4.6)
```

Under `m`, each four-group half already contains two independent
two-replica anchors, so its moment is `(E h^2)^2=4`; factorizing the two
endpoint halves gives

```text
[(E h^2)^2]^2=16.                                  (4.7)
```

The residual is `36-16=20`, not zero.  Positivity, all proper pair faces and
every replica transpose remain intact.  Thus the static stress refutes not
only an algebraic cancellation before averaging, but also the assertion
that endpoint-half row factorization alone matches the replica-anchor
product.

The sufficient gate must therefore demand, in addition to any uniform
interchange, the complete finite-sum identity

```text
sum_(i,j)(int D_(i,j)deta)(int E_(i,j)deta)
 =sum_(i,j)(int D_(i,j)dm)(int E_(i,j)dm),          (4.8)
```

or a stronger same-row mechanism which releases every term before these
crossed partitions are formed.

---

## 5. Transpose and final corrected ledger

The identity

```text
int K(z)H(T^a z)dmu(z)
 =int K(T^(-a)w)H(w)dmu(w)                         (5.1)
```

is correct.  Use `w=T^a z` (or `z=T^(-a)w`).  For a complex Gram catalogue,
interchanging the row labels and changing `a` to `-a` gives the adjoint
entry.  Positive and negative Cesaro averages have the same invariant
projection, so the complete invariant matrix is Hermitian.  None of these
operations changes a common source anchor into two independent anchors.

The corrected ledger is:

```text
eta -> four nested same-sequence rows, one anchor;             VERIFIED

m -> product of two two-row limits, two anchors;               VERIFIED

elementary rectangular top -> 8 groups, 8(r-1) occurrences;   VERIFIED

cross-track graph separation;                                 VERIFIED

same-track separation solely from taking graph rows late;     FALSE

nonstructural affine collision values
 -> uniformly bounded count at fixed catalogue;               VERIFIED

fixed row tuple -> endpoint-half Cesaro factorization;         VERIFIED

pointwise WOT -> exchange of Cesaro and row limits;            FALSE

uniform exchange alone -> eta invariant equals m invariant;   FALSE
                                                   crossed partitions

transpose -> Hermitian symmetry;                              VERIFIED

transpose -> anchor factorization;                            FALSE

literal graph origin -> cross-partition full-top identity;     OPEN

universal multiple-mixing theorem / graph counterexample;      NOT CLAIMED
```

Accordingly the frozen primary has strengthened
`G_same-row-double-Cesaro-invariant-release` to include (4.8).  The
double-limit interchange is correctly recorded as only one necessary
ingredient, not a sufficient release.

No primary file was modified by this audit.
