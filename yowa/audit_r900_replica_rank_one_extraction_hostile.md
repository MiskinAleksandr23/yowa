# R-902: hostile audit of the frozen R-900 finite no-distillation firewall

## 0. Verdict

**PASS / THE CONDITIONAL-EXPECTATION EQUALITY CASE IS EXACT FOR REAL AND
COMPLEX `L2` / FINITE EQUIVALENCE SURVIVES RELATIVE POWERS, INDEPENDENT
SEEDS, EVERY ROOT-BLIND MARKOV KERNEL, AND NONNULL ROOT-BLIND
POSTSELECTION / THE TOP-PARITY CHANNEL HAS THE CLAIMED PRODUCT FACES,
STRICT RESPONSE, FULL FINITE SUPPORT, AND INFINITE-TAIL DECODER / THE
DIAGONAL AMBIENT SCHMIDT AND CP RANKS ARE EXACT / CARTESIAN AND SHARED-ROOT
PRODUCTS ARE CORRECTLY DISTINGUISHED / NO UNIFORM FINITE-ARITY GAP OR
SAME-ONE-`T` CONCLUSION IS CLAIMED.**

R-900 proves the right abstract obstruction and gives it the right scope.
For a fixed finite number of shared-root replicas, mutually absolutely
continuous conditional laws remain equivalent after every operation in the
stated catalogue.  Equality in the conditional-expectation contraction
would make the output simultaneously a function of the root and of the
remote output.  Equivalence forces that function to take the same value at
the two root states.  Consequently every centered norm-preserving finite
reader is zero, regardless of its tensor rank.

The exact top-parity channel realizes all of the channel-level premises used
by the firewall.  It has a fair product remote marginal, every proper
root/remote face is fair product, its pure top packet has
`theta=rho^2 in (0,1)`, and both conditional laws have full support.  All
finite powers therefore remain unable to recover the root exactly.  In
contrast, the infinite empirical packet mean converges to `rho A`; hence the
infinite conditional product laws are singular and the root is tail
measurable.  This simultaneously verifies why exact finite attainment fails
and why there can be no gap uniform in the replica count.

The rank calculation is also correctly typed.  It is the algebraic rank of
the diagonal reader on the ambient product-role carriers, not a claim that
the full multirow relative joining is product.  Its Schmidt and CP ranks are
the number of nonzero diagonal coefficients.  The no-distillation theorem,
not this rank computation, covers nonlinear readers and readers of arbitrary
finite rank.

Finally, R-900 does not promote the parity channel to a graph joining of a
single mixing zero-entropy transformation.  A new graph-cluster selection
from additional powers of the same `T` need not be a Markov image of one
fixed finite relative product.  The fully Haar-licensed chronological
common-factor extraction gate is therefore left open, as are every strict
gate `G_s`, the least-order induction, and universal multiple mixing.

No repair to the frozen R-900 files is required.

---

## 1. Frozen provenance

The frozen primary manifest
`replica_rank_one_extraction_attack_r900.sha256` has SHA-256

```text
ab24fba0d530d5ec6a560bfe179a2613f5ae27c69a8ed2648dadcec0b7e10fee.
```

It freezes the current primary bytes

```text
883dab0cc3f7d0318867724c20703f32ea3f7fd5d13d8aeab06ce3aa77709e70
  r900_replica_rank_one_extraction_attack.md

832bd5fc81a8474c84782cf2e25f8d3b23b579f4370e27914d868b0ada6eea93
  verify_r900_replica_rank_one_extraction_attack.py
```

and pins the repaired R-883 and audited R-895 manifests:

```text
bebe2aa6f0f29928cf09d21f8a5f7f52f79683813b533ee8148f546c28e5d91f
  shared_source_replica_purification_attack_repaired_r890.sha256

fdc7f2265299246060e0d6217a068159e862dd3dc28a4c6efb8396d5aa84883b
  audit_repaired_shared_source_replica_purification_r895.sha256
```

The R-900 manifest and all of its pinned manifests validate.  The primary
checker compiles and passes.  The independent R-902 checker also validates
the two R-883/R-895 manifests directly rather than trusting only their
filenames or the primary checker.

---

## 2. Equality in conditional expectation, including complex `L2`

Let

```text
lambda(dx,dz)=mu(dx)Q_x(dz),
KF(x)=E[F(Z)|X=x].                                        (2.1)
```

Conditional expectation is the orthogonal projection of the real or complex
Hilbert space `L2(lambda)` onto `L2(sigma(X))`.  Thus

```text
F(Z)=KF(X)+(F(Z)-KF(X))                                   (2.2)
```

is an orthogonal decomposition.  With the usual conjugate-linear complex
inner product, exactly the same Pythagorean calculation gives

```text
||F||_2^2-||KF||_2^2=||F(Z)-KF(X)||_2^2.                 (2.3)
```

Therefore norm equality is equivalent to

```text
F(Z)=g(X)  lambda-a.s.,             g=KF.                 (2.4)
```

There is no real-valued restriction hidden here.  If `F` is complex, both
real and imaginary parts of (2.4) hold, and the constants obtained at two
root states are complex constants.  Centering then rules out a nonzero
constant exactly as in the real case.

The standard-Borel assumptions in R-900 are sufficient and slightly more
than the elementary preservation proof needs.  Once conditional kernels are
given, equivalence of their Markov images is a statement on arbitrary
measurable output events.  Standard Borel structure ensures that all the
usual random seeds, data-dependent selections, factors, and regular
conditional laws used in the report are legitimate.  Completion of the
probability spaces changes none of the almost-sure statements.

---

## 3. Finite equivalence survives the entire operation catalogue

Let `P_+~P_-` and fix `m<infinity`.  Finite products preserve mutual
absolute continuity:

```text
P_+^(tensor m) ~ P_-^(tensor m).                          (3.1)
```

For example, on a common dominating measure the two finite product
Radon--Nikodym densities are products of strictly positive finite densities
almost everywhere.  Tensoring both sides with the law `sigma` of an
independent standard random seed preserves (3.1).

Now let `M(w,dz)` be an arbitrary root-blind Markov kernel.  If `nu<<nu'`
and `(nu'M)(B)=0`, nonnegativity gives

```text
M(w,B)=0  for nu'-almost every w.                         (3.2)
```

Absolute continuity makes (3.2) true `nu`-almost everywhere, so
`(nu M)(B)=0`.  Applying the argument in both directions proves

```text
[P_+^(tensor m) tensor sigma]M
   ~[P_-^(tensor m) tensor sigma]M.                       (3.3)
```

This single calculation covers deterministic and randomized factors,
adaptive selection among the fixed finite input rows, retaining the selected
indices, hashes, thresholds, finite products and sums, polarization, and any
finite composition of these operations.  The output may itself be a standard
random object; only the number of input replicas is fixed.

Let the two output laws in (3.3) be `Q_+~Q_-`.  If equality in (2.3) holds,
then

```text
F=g(+)  Q_+-a.e.,             F=g(-)  Q_--a.e.            (3.4)
```

Equivalence turns both sets in (3.4) into common conull sets.  Their
intersection is conull and forces `g(+)=g(-)`.  Hence `F` is constant under
the output mixture and a centered `F` is zero.  Tensor rank never enters the
argument; every finite measurable `L2` reader is covered.

The postselection clause is also exact.  Let `E` be root-blind and have
positive probability under the output mixture.  Since the two root priors
are positive and `Q_+~Q_-`,

```text
Q_+(E)>0 iff Q_-(E)>0,                                    (3.5)
```

and mixture positivity implies both sides of (3.5).  The restricted laws

```text
Q_a^E(B)=Q_a(B intersect E)/Q_a(E)                        (3.6)
```

remain equivalent, while both updated root priors remain positive.  The same
proof therefore applies after postselection.  A root-dependent event is
correctly excluded because it would no longer be a remote decoder.

The word “finite” must retain the quantifier order used in R-900:

```text
first fix m, then permit any root-blind operation on those m replicas.    (3.7)
```

It does not cover a reader that requests an unbounded number of new replicas,
even if a stopping rule happens to terminate almost surely.  The primary
report consistently works with the fixed finite sample in (3.7).

---

## 4. Independent reconstruction of the top-parity firewall

Fix `s>=2`, a fair sign `A`, and `0<rho<1`.  Set

```text
P_a(y)=2^(-s)(1+rho a y_1...y_s),
lambda(a,y)=2^(-(s+1))(1+rho a y_1...y_s).                (4.1)
```

Because `1-rho>0`, every atom of each `P_a` is positive.  The conditional
laws are therefore equivalent and every fixed finite relative power has
common full support.

The only nonconstant Walsh monomial in (4.1) is
`rho A Y_1...Y_s`.  Marginalizing any one of the `s+1` variables kills that
monomial.  Consequently every proper subset of
`(A,Y_1,...,Y_s)` is the independent fair product.  Averaging over `A` also
kills the monomial, so the complete remote marginal is `mu^s`.  At fixed
root sign, marginalizing any remote coordinate proves

```text
(P_a)^B=mu^B  for every proper B subset {1,...,s}.         (4.2)
```

For the pure centered packet

```text
v(y)=y_1...y_s,                    ||v||_2=1,              (4.3)
```

direct summation gives

```text
E[v(Y)|A=a]=rho a,
theta=||E[v|A]||_2^2=rho^2 in (0,1).                     (4.4)
```

Thus the example has exactly the positivity, complete remote product,
proper-face product, pure-reader, and strict-response properties claimed in
R-900.  The full-support theorem excludes every nonzero centered
norm-preserving reader of any rank on every fixed finite relative power.

The full multirow remote marginal is not product, and R-900 does not say that
it is.  For two different rows,

```text
E[v(Y_1)v(Y_2)]=rho^2,                                   (4.5)
```

and the proper face containing the root plus a whole old row is nonproduct.
This is why treating all `ms` cells as new Haar roles is illegal.  The
primary report records both defects explicitly.

---

## 5. Finite nonattainment, infinite recovery, and absence of a uniform gap

For `H_ell=v(Y_ell)`, conditional relative independence gives

```text
P(H_ell=h|A=a)=(1+rho a h)/2,
E[H_ell|A]=rho A.                                        (5.1)
```

The empirical packet average `M_m=m^(-1)sum H_ell` has

```text
E[M_m|A]=rho A,
||M_m||_2^2=rho^2+(1-rho^2)/m,
||M_m-rho A||_2^2=(1-rho^2)/m.                           (5.2)
```

After normalizing the input, its squared response ratio is

```text
r_m^2=rho^2/[rho^2+(1-rho^2)/m] <1.                     (5.3)
```

The exact deficit is

```text
1-r_m^2=(1-rho^2)/(m rho^2+1-rho^2) ->0.                (5.4)
```

Thus no positive constant can bound all finite arities away from one.  This
does not weaken exact nonattainment at any already fixed `m`.

Conditionally on either root sign, the `H_ell` are iid, so the strong law
gives

```text
M_m ->rho A  almost surely.                              (5.5)
```

The limit is unchanged by altering finitely many rows and is therefore
measurable in the infinite remote tail.  The events “empirical mean tends to
`rho`” and “empirical mean tends to `-rho`” separate the two infinite product
laws.  Hence

```text
P_+^(tensor infinity) perpendicular P_-^(tensor infinity),              (5.6)
```

although every finite pair of powers is equivalent.

The maximal-correlation statement has the same boundary.  Since the
centered binary root space is spanned by `A`, the operator norm is

```text
q_m=||E[A|Y_1,...,Y_m]||_2.                              (5.7)
```

Both likelihoods are positive at every finite observation, so the posterior
lies strictly between `-1` and `1` pointwise and `q_m<1`.  Martingale
convergence plus (5.5) gives `q_m->1`.  R-900 correctly makes no general
claim that mutual absolute continuity alone supplies a quantitative gap on
an infinite alphabet; its proved general conclusion is exact
nonattainment, while the strict finite `q_m<1` values belong to this finite
parity model.

---

## 6. Diagonal Schmidt/CP rank and its exact scope

Regroup the finite rows by the original `s` roles and define, on the role
carrier `mu^m`,

```text
e_(b,ell)(y_(1,b),...,y_(m,b))=y_(ell,b).                 (6.1)
```

For each role `b`, the functions `e_(b,ell)` are orthonormal.  For

```text
L_c=sum_(ell=1)^m c_ell
       e_(1,ell) tensor ... tensor e_(s,ell),             (6.2)
```

flatten across `role 1 | roles 2,...,s`.  Both catalogues

```text
{e_(1,ell)},
{e_(2,ell) tensor ... tensor e_(s,ell)}                  (6.3)
```

are orthonormal.  The flattening of (6.2) is diagonal, with one nonzero
singular value for each `c_ell!=0`.  If that support size is `r`, its matrix
rank is `r`.  Every CP decomposition induces a flattening decomposition, so
CP rank is at least `r`; (6.2) supplies `r` CP terms.  Therefore, over either
the real or complex scalar field,

```text
Schmidt-rank(L_c)=CP-rank(L_c)=r.                         (6.4)
```

In particular, the displayed average has rank `m`.  Inside this diagonal
coefficient catalogue, a nonzero reader is pure exactly when one coefficient
survives.  That one packet retains squared response `theta`, not one.
R-900's phrase “linear restriction” is read in precisely this displayed
diagonal-span sense; Section 5 explicitly states that scope.

The rank is an ambient product-role reader rank.  It does not assert that the
whole relative joining is a product measure.  Nonlinear maps can leave the
diagonal span, and local linear maps can change the displayed tensor; neither
possibility is incorrectly excluded by (6.4).  They are instead covered, at
the exact norm-one edge, by the common-support theorem whenever they are
root-blind functions of the fixed finite replicas.

---

## 7. Relative shared-root replicas versus Cartesian powers

An independent Cartesian power repeats the entire pair `(A,Y)`, producing
independent roots `A_1,...,A_m`.  The nonconstant Hoeffding sectors have
singular values equal to products of one-copy singular values.  A sector
using one copy already has norm `q_1`, while every multi-copy product is at
most `q_1`.  Thus the centered maximal correlation of the Cartesian product
remains `q_1`; a synchronized pure tensor has response norm ratio `q_1^m`.

The relative product repeats observations of one and the same root `A`.
Those observations accumulate evidence, giving (5.3) and

```text
q_m<1 for every finite m,             q_m->1.              (7.1)
```

This is not a contradiction to Cartesian tensorization because the two
products have different root spaces and different conditional structures.
R-900 keeps the independent-root and common-root constructions separate in
both prose and checker.

---

## 8. Exact graph-chronology boundary

At each literal graph stage, remote coordinates are deterministic powers of
the same source point.  Weak graph-cluster limits can nevertheless be noisy
channels.  R-883/R-895 proves that, after fixing `m`, a triangular selection
of later graph rows realizes the finite relative product over the root.

The R-900 theorem controls root-blind Markov postprocessing of that already
fixed finite limiting channel.  It does not control a new weak graph cluster
built from additional powers of the original transformation.  Such a new
cluster is not known to be a Markov factor of `P_x^(tensor m)`, and its reader
cannot be replaced by a moving inverse graph time without violating the
fixed-observable quantifiers.

The remaining gate
`G_same-T-finite-pure-common-factor-singularization(s)` correctly asks for a
new output with all three requirements at once:

1. a fixed finite, fully separated, same-one-`T` graph-cluster channel with
   product complete remote marginal and every required proper face product;
2. fixed bounded centered nonzero one-role readers whose product is nonzero;
3. exact equality of remote and conditional-response norms, equivalently a
   nonconstant common root factor.

This is a sufficient graph-licensed target, not a consequence of the parity
firewall or the replica LLN.  R-900 says only that any universal extraction
must use information beyond the stated abstract channel algebra.  It neither
rules out chronology-specific extraction nor proves that zero entropy creates
it.

---

## 9. Final ledger

```text
frozen R-900 manifest SHA ab24fba0... and all entries                     PASS
repaired R-883 manifest and audited R-895 manifest pins                  PASS
primary and independent checker compilation/execution                    PASS

real/complex conditional-expectation equality criterion                  PASS
standard-Borel/measurable-kernel typing                                   PASS
finite tensor-power equivalence                                           PASS
independent seeds and arbitrary root-blind Markov kernels                 PASS
nonnull root-blind postselection with updated positive priors             PASS
nonzero centered finite readers of every rank excluded                    PASS

top-parity positivity and normalization                                   PASS
complete remote product and every proper root/remote product face         PASS
pure packet response theta=rho^2 in (0,1)                                PASS
finite full support and exact nonattainment                               PASS
infinite-tail LLN decoder and singular conditional products               PASS
absence of any arity-uniform gap                                          PASS

ambient diagonal Schmidt/CP support rank                                  PASS
relative-versus-Cartesian distinction                                     PASS
multirow nonproduct/Haar-role firewall                                    PASS

same-one-T chronological finite-pure extraction                           OPEN
strict Schur/cumulant gates G_s for every s>=2                            OPEN
least-order induction / universal multiple mixing                         OPEN
Rokhlin's theorem                                                         OPEN.
```

The frozen R-900 conclusion is accepted without repair.
