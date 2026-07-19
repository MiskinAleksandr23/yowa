# R-900: finite replica algebra cannot distill an exact pure decoder; chronology remains open

## 0. Verdict

**SHARP FINITE COMMON-SUPPORT NO-DISTILLATION THEOREM / ALL FINITE
ROOT-BLIND RESTRICTIONS, HASHES, POLARIZATIONS AND RANDOMIZATIONS BLOCKED
IN AN EXACT STRICT PRODUCT-FACE MODEL / INFINITE SHARED-ROOT REPLICAS DO
REACH THE EDGE / NO SAME-ONE-`T` OR ZERO-ENTROPY IMPOSSIBILITY PROVED.**

R-883/R-890/R-895 proves that one strict graph-cluster packet can be
replicated conditionally independently over its physical root.  For every
fixed `m`, the average of the `m` packet copies has response ratio strictly
below one, while the ratios tend to one as `m` tends to infinity.  R-900
asks whether a finite restriction, polarization, hash, diagonal choice or
tensor extremality argument can turn that average into one fixed finite
rank-one norm-one decoder.

The answer is **no from the limiting channel data alone**, in a form
stronger than a rank obstruction.  If the conditional laws corresponding
to two root states are mutually absolutely continuous, then every finite
relative power still has equivalent conditional laws.  Equivalence is
preserved by every root-blind finite Markov postprocessing, including an
independent random seed, adaptive finite selection, hashing and
postselection on a nonnull event.  Equality in the conditional-expectation
contraction would make the output a common measurable function of the root
and the finite remote sample.  Equivalent conditional laws force that
common function to be constant.  Thus no nonzero centered finite reader of
**any** tensor rank attains response norm one.

This obstruction occurs in the exact top-parity channel

```text
A in {-1,1} fair,
P_a(y_1,...,y_s)=2^(-s)(1+rho a product_b y_b),
0<rho<1.                                                   (0.1)
```

Every proper root/remote face is product, the complete remote marginal is
product, and for the centered pure packet `v(y)=product_b y_b`,

```text
Kv(a)=rho a,             ||v||_2=1,
theta=||Kv||_2^2=rho^2 in (0,1).                          (0.2)
```

For every finite `m`, both root states give positive probability to every
`m`-row observation.  Nevertheless the infinite empirical packet average
converges almost surely to `rho A`, so the two infinite product laws are
singular and the infinite tail recovers `A`.  Consequently the finite
response norms can approach one with no uniform gap while exact finite
attainment remains impossible.

There is also an exact algebraic rank ledger.  In the diagonal packet
catalogue

```text
L_c=sum_(ell=1)^m c_ell product_(b=1)^s y_(ell,b),         (0.3)
```

the Schmidt and CP ranks across the original roles equal the number of
nonzero coefficients.  Hence a linear restriction of the replica average
is pure only after all but one packet have been killed, in which case its
squared response ratio is again `theta`, not one.  Nonlinear operations
leave this diagonal span, but the common-support theorem already blocks
all of them at exact norm one.

This is strictly an abstract-channel firewall.  Model (0.1) is not asserted
to be a fully separated graph cluster of one mixing zero-entropy
transformation.  A same-one-`T` chronological construction can inspect new
remote times and need not be a Markov postprocessing of a fixed finite
relative product.  Therefore R-900 does not disprove the open extraction
gate.  It proves that any successful argument must use that extra
chronology to create a new finite common factor, while simultaneously
retaining the complete graph and product-face license and a fixed pure
reader.  No such chronological singularization is proved here.

---

## 1. The norm-one edge is exactly a common factor

Let `lambda(dx,dz)=mu(dx)Q_x(dz)` be any probability channel and let

```text
K_Q F(x)=int F(z)Q_x(dz)=E[F(Z)|X=x].                    (1.1)
```

All functions below may be real or complex.  Conditional expectation is
the orthogonal projection from `L2(lambda)` onto the root-measurable
subspace.  Hence

```text
||K_QF||_2 <= ||F||_2,                                   (1.2)
```

and Pythagoras gives the exact equality criterion

```text
||F||_2^2-||K_QF||_2^2
   =||F(Z)-K_QF(X)||_(L2(lambda))^2.                      (1.3)
```

Therefore

```text
||K_QF||_2=||F||_2
 iff F(Z)=g(X) lambda-a.s. for g=K_QF.                    (1.4)
```

The finite Haar endpoint used in R-871 is a specially typed instance of
(1.4): `F` must additionally be one fixed bounded centered nonzero pure
tensor across all remote roles and `Q` must come from a fully separated
one-`T` graph cluster with all required product faces.  Before any tensor
algebra is used, norm equality already demands a nonconstant common factor
of the root and remote sigma-fields.

---

## 2. Finite common-support no-distillation

### Theorem 2.1 (two-state finite no-distillation)

Let `A` take the values `+1,-1` with positive probabilities, and let
`P_+,P_-` be two mutually absolutely continuous laws on a standard
probability space `Y`.  Conditional on `A=a`, let

```text
(Y_1,...,Y_m) have law P_a^(tensor m),                    (2.1)
```

where `m<infinity` is fixed.  Let `R` be any independent finite or standard
random seed, and apply any root-blind Markov kernel to `(Y_1,...,Y_m,R)` to
produce an output `Z` from this fixed finite sample.  Then every
`F in L2(Z)` satisfying

```text
||E[F(Z)|A]||_2=||F(Z)||_2                               (2.2)
```

is constant.  In particular, a centered such `F` is zero.

### Proof

Mutual absolute continuity tensorizes at every fixed finite arity:

```text
P_+^(tensor m) ~ P_-^(tensor m).                          (2.3)
```

Taking a product with the common seed law preserves equivalence.  A
root-blind Markov kernel also preserves it: if `nu<<nu'` and `M` is a
Markov kernel, then `nu M<<nu' M`, since `(nu'M)(B)=0` implies
`M(y,B)=0` for `nu'`-almost every `y`, hence for `nu`-almost every `y`.
Applying this in both directions shows that the two conditional output
laws `Q_+,Q_-` of `Z` are equivalent.

By (1.4), (2.2) gives constants `g(+),g(-)` such that

```text
F(z)=g(+)  Q_+-a.e.,       F(z)=g(-)  Q_--a.e.            (2.4)
```

Equivalence supplies one common conull set, so `g(+)=g(-)` and `F` is
constant.  QED.

### Corollary 2.2 (finite operations covered)

The conclusion survives each of the following, separately or in any
finite composition:

* selecting a deterministic or data-dependent finite subcollection;
* adding finite independent coins, random restrictions or random hashes;
* applying finite sums, products, polarization identities, thresholds or
  arbitrary bounded Borel maps;
* retaining the selected index together with the selected data;
* passing to any root-blind finite factor or joining several such outputs;
* conditioning on a root-blind event having positive probability.

The last item follows because equivalence makes the event positive under
one root state if and only if it is positive under the other, and the two
restricted conditional laws remain equivalent.  Thus finite postselection
can make an error small but never zero.  An event allowed to inspect the
root would of course evade the statement and is not a remote decoder.

The theorem is intentionally stronger than a pure-rank statement: even an
arbitrary finite-rank or full-rank reader cannot attain the norm-one edge.
It has no uniform quantitative content as `m` varies.  Equivalence can
persist for every finite `m` while the two infinite product measures are
singular.

### Support-graph formulation

For finite alphabets, form the bipartite support graph between root states
and remote output atoms.  Equality in (1.2) makes the common value constant
on every connected component of this graph.  Full common support makes the
graph connected, leaving only constants.  A nonconstant exact decoder
requires the finite conditional laws to split into at least two disjoint
support components.  This is the finite singularization which the open
same-`T` route would have to create.

---

## 3. Exact strict product-face firewall

Fix `s>=2`, `0<rho<1`, and let every coordinate have the fair sign law
`mu` on `{-1,1}`.  Define the joining of the root `A` and one remote row
`Y=(Y_1,...,Y_s)` by

```text
lambda(a,y)=2^(-(s+1))(1+rho a product_b y_b).            (3.1)
```

Equivalently, its conditional kernel is (0.1).  Positivity follows from
`0<rho<1`, and summing (3.1) gives total mass one.

### Complete proper-face ledger

The only nonconstant Walsh coefficient in (3.1) is the full interaction

```text
rho A Y_1 ... Y_s.                                       (3.2)
```

Marginalizing any one of the `s+1` cells kills (3.2).  Hence every proper
subset of `(A,Y_1,...,Y_s)` is independent fair product.  In particular,

```text
lambda_Y=mu^s,
lambda_(A,Y_B)=mu tensor mu^B for every B proper in {1,...,s},
(P_a)^B=mu^B for every such B and each a.                 (3.3)
```

This is exactly the one-row remote-product and proper root/remote-face
package used before the strict gate.

Let

```text
v(y)=product_(b=1)^s y_b.                                (3.4)
```

Every coordinate factor is bounded, centered and nonzero, while `v` is a
pure tensor with mean zero and norm one under `mu^s`.  Direct summation
gives

```text
E[v(Y)|A=a]=rho a,
||Kv||_2^2=rho^2=theta in (0,1).                          (3.5)
```

For every finite `m`, the relative product over the same root has

```text
lambda_m(a,dy_1...dy_m)
 =mu(a) product_(ell=1)^m P_a(dy_ell).                   (3.6)
```

Every atom under either root sign has positive mass, so Theorem 2.1
applies.  There is no nonzero centered norm-preserving finite reader on
the entire `m`-row observation.  This includes every pure tensor under
every grouping of those finitely many cells.

The model is an implication firewall, not a dynamical counterexample.  It
realizes the channel algebra, product faces, strict packet and relative iid
replicas.  It is not claimed to arise from powers of one mixing
zero-entropy transformation.

---

## 4. The edge is approached and reached only in the infinite tail

For row `ell`, put

```text
H_ell=v(Y_ell).
```

Conditional on `A`, the signs `H_ell` are iid and

```text
P(H_ell=h|A=a)=(1+rho a h)/2,
E[H_ell|A]=rho A.                                        (4.1)
```

The replica average `M_m=m^(-1)sum_ell H_ell` satisfies

```text
E[M_m|A]=rho A,
||M_m||_2^2=rho^2+(1-rho^2)/m,
||M_m-rho A||_2^2=(1-rho^2)/m,                           (4.2)

||E[M_m|A]||_2^2/||M_m||_2^2
 =rho^2/[rho^2+(1-rho^2)/m] <1.                          (4.3)
```

The ratio tends to one, exactly as in R-883.  By the strong law,

```text
M_m ->rho A almost surely.                               (4.4)
```

Thus `A` belongs to the infinite remote tail sigma-field.  Equivalently,
`P_+^(tensor infinity)` and `P_-^(tensor infinity)` are mutually singular,
even though their finite powers are equivalent.

The same boundary is visible in the exact centered maximal correlation.
Because the centered root space is spanned by `A`,

```text
q_m=||F ->E[F|A]||_(L2_0 ->L2_0)
   =||E[A|Y_1,...,Y_m]||_2.                              (4.5)
```

Writing `h=(h_1,...,h_m)` and

```text
R_+(h)=product_ell(1+rho h_ell),
R_-(h)=product_ell(1-rho h_ell),
E[A|H=h]=(R_+(h)-R_-(h))/(R_+(h)+R_-(h)),                (4.6)
```

shows `q_m<1` for every finite `m`, since both terms in the denominator are
positive.  Martingale convergence together with (4.4) gives `q_m->1`.
Hence there can be no arity-uniform spectral gap behind the finite
no-distillation theorem.

---

## 5. Exact diagonal rank and what polarization can do

Regroup `m` rows by their original `s` roles.  On the product carrier
`mu^m` for role `b`, define

```text
e_(b,ell)(y_(1,b),...,y_(m,b))=y_(ell,b).                (5.1)
```

For each fixed role, the `e_(b,ell)` form an orthonormal catalogue.  For
coefficients `c_1,...,c_m`, consider

```text
L_c=sum_ell c_ell e_(1,ell) tensor ... tensor e_(s,ell). (5.2)
```

Across the flattening `role 1 | roles 2,...,s`, both catalogues

```text
{e_(1,ell)}_ell,
{e_(2,ell) tensor ... tensor e_(s,ell)}_ell              (5.3)
```

are orthonormal.  Equation (5.2) is therefore a diagonal singular-value
decomposition.  If `r=#{ell:c_ell!=0}`, then

```text
Schmidt-rank(L_c)=CP-rank(L_c)=r.                        (5.4)
```

The upper bound is the displayed `r`-term decomposition; the flattening
gives the matching lower bound.  In particular, the average has rank `m`.
A member of this diagonal linear span is pure only when exactly one
coefficient survives.  That surviving packet has squared response ratio
`rho^2=theta`, so a linear restriction cannot both become pure and amplify
to one.

Polarization may rewrite a finite-rank tensor as a finite linear
combination of pure tensors, but it cannot make its flattening rank drop
without changing the tensor.  If one chooses a different nonlinear pure
reader instead, it is simply another finite measurable function of the
replicas and Theorem 2.1 blocks exact norm preservation.  Thus rank explains
why the displayed average is not pure, while common support rules out the
more ambitious finite algebraic escape.

---

## 6. Audit of the proposed finite operations

### Finite random restriction or diagonal selection

A fixed subset of rows has law `P_A^(tensor r)` for some finite `r` and
still has common support.  A data-dependent selected subset, together with
its selected labels if desired, is a root-blind Markov image of the full
finite sample.  It also has equivalent conditional laws.  Selecting just
one diagonal packet returns to response ratio `theta`.

### Hashing, thresholds and majority

Every finite hash or Boolean decision is a finite factor.  Since every
input atom is possible under both root signs, every nonempty output atom is
possible under both signs.  The error probability may tend to zero as the
row count grows, but it is positive for every finite row count.  Equality
in `L2` is impossible for any nonconstant centered output.

### Random coins and postselection

An independent seed tensors both conditional laws by the same measure.
Postprocessing preserves equivalence.  Conditioning on a nonnull
root-blind event restricts two equivalent laws to two equivalent laws.
Thus neither randomized rounding nor finite rejection sampling creates an
exact decoder.

### Tensor-norm extremality

The equality case of the relevant tensor/operator norm is already (1.4).
In the firewall it would require a nonconstant common part of `A` and the
finite remote sample.  There is none.  Compactness at a fixed `m` produces
a maximizer with norm `q_m<1`; compactness cannot interchange the varying
spaces `m->infinity` to produce a finite maximizer at one.

### Grouping and full Haar syntax

Treating the `m` rows as `ms` literal roles does not inherit the Haar
package.  Its complete remote marginal is not `mu^(ms)`, since two complete
packet parities have correlation `rho^2`; moreover, when `m>1`, the proper
face consisting of the root and every cell of one old row is the original
strict nonproduct joining.  Grouping columns into `s` super-roles changes
the carriers and leaves the average at rank `m`.  Even if a root-blind
finite factor happened to restore all product faces, Theorem 2.1 would still
forbid a nonzero norm-one reader on that factor in the firewall.

---

## 7. Why Cartesian and relative products are different

R-880 takes independent copies of the entire root/channel pair.  The roots
`A_1,...,A_m` are independent.  Centered maximal correlation of the product
channel stays at the one-copy value: a Hoeffding sector using one copy
already has norm `q_1`, while sectors using several nonconstant copies have
product singular values.  A synchronized pure tensor has response ratio
`q_1^m`, and an orthogonal sum keeps the one-copy squared ratio.

R-883 takes conditionally independent observations of the **same** root
`A`.  Repetition accumulates evidence about that one bit.  Its finite
maximal correlations satisfy

```text
q_m<1 for every finite m,             q_m->1,             (7.1)
```

and the simple packet average already has the ratios (4.3).  Thus shared
root replication genuinely purifies, whereas Cartesian powering does not.
The common-support theorem identifies the exact remaining discontinuity:
finite shared-root evidence is not an exact common factor, while the
infinite shared-root tail is.

---

## 8. The graph-chronology boundary and the exact remaining gate

At a literal finite graph stage, a remote row is a deterministic function
of the source point.  After taking a weak graph-cluster limit it may become
the noisy kernel `P_x`.  R-883 legally compiles fixed finite relative
products of that limiting kernel by a triangular choice of increasingly
late rows.  A root-dependent inverse of a particular graph time, or a
reader whose definition changes with the row index or with `m`, is not one
fixed remote observable in the limiting channel.

Theorem 2.1 controls everything generated by a fixed finite relative
product through root-blind finite operations.  It does **not** control a
new graph cluster built from additional powers of the original
transformation.  Such a cluster need not be a Markov factor of
`P_x^(tensor m)`.  This is the only place among the proposed mechanisms
where genuinely new information can enter.

The remaining chronological output can be stated without the ambiguous
word “purification”.

### `G_same-T-finite-pure-common-factor-singularization(s)`

> From a strict same-one-`T`, mixing, zero-entropy `s`-packet cluster with
> `0<theta<1` and the triangular relative-iid replicas of R-883, construct
> one fixed finite fully separated graph-cluster channel
> `mu(dx)Q_x(dz_1,...,dz_r)` of powers of that same `T` such that:
>
> 1. its complete remote marginal is product and every proper
>    root/remote face has the product law required by the finite Haar edge;
> 2. there are fixed bounded centered nonzero one-role readers `psi_b` for
>    which `F(z)=product_(b=1)^r psi_b(z_b)` is nonzero; and
> 3. `F(Z)=g(X)` almost surely for a nonconstant root reader `g`,
>    equivalently `||E[F|X]||_2=||F||_2`.

This is a sufficient, graph-licensed finite common-factor extraction
statement.  In the parity firewall it is false for every channel obtained
by finite root-blind postprocessing, so it cannot follow from product faces,
relative iid, exchangeability, finite tensor algebra or tail recovery
alone.  Whether zero entropy and coherence of all powers of one `T` force
such a singularization is exactly the extra open content.  R-900 does not
prove it or its negation for graph clusters.

---

## 9. Quantifier and dependency ledger

The no-distillation quantifiers are

```text
fix s and 0<rho<1
 ->fix one finite replica count m
 ->allow any root-blind finite random seed and Markov postprocessing
 ->equivalent conditional laws remain equivalent
 ->every norm-preserving finite output is constant.                    PROVED
```

There is no uniform gap as `m` grows:

```text
for every finite m, q_m<1;                                               PROVED
lim_(m->infinity) q_m=1 and the infinite tail recovers A.                PROVED
```

The route status is therefore

```text
R-883 finite same-root relative-iid compiler and LLN;                    PROVED/AUDITED
replica average has exact CP/Schmidt rank m;                             PROVED/AUDITED
finite channel algebra distills it to an exact decoder;                 FALSE FROM STATED DATA
same-one-T chronology creates a new licensed finite pure common factor; G_same-T-... OPEN
strict Schur/cumulant release G_s for every s>=2;                        OPEN
least-order induction / universal multiple mixing;                      OPEN.
```

In particular, the finite common-support firewall is neither a
zero-entropy graph counterexample nor evidence that the universal
multiple-mixing implication is false.  It isolates why the successful
infinite statistical purification of R-883 cannot by itself finish the
finite graph theorem.
