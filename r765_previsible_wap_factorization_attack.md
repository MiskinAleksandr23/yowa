# R-765: previsible cylinder approximation and whole-table WAP

## 0. Verdict

Freezing one depth removes every need for a constant uniform in depth.  It
does **not** remove the uniformity required over the one infinite active
`(a_2,b_1)` table at that depth.

A clean conditional route exists.  If the fixed-depth response admits
previsible cylinder surrogates

```text
H_(d,L)(a,b) in WAP(N^2)                            (0.1)
```

which are fixed before `a,b` are selected and satisfy

```text
sup_(a>=A_(d,L), b>=B_(d,L))
 |H_d(a,b)-H_(d,L)(a,b)| ->0,                       (0.2)
```

where `A_(d,L),B_(d,L)` are finite.  Thus the tail is a rectangular product
tail, not merely an arbitrary cofinal subset.  Then `H_d` is WAP: the
finitely many omitted rows and columns can be patched by `H_d`, producing a
finite-rank correction before WAP norm closure is applied.  The reflexive
spaces, factor bounds, cylinder sizes and error thresholds in this statement
may all depend arbitrarily on `d` and `L`.  Thus (0.1)--(0.2) would prove
`G_first-stage-WAP(d)` without any cross-depth compactness.

The registered finite-stage approximation does not supply (0.2).  It gives
an approximation under the completed grouped law, or convergence for each
fixed test/vector.  Same-source graph pullback is singular, so neither
statement is a uniform approximation of the whole physical table.  Even an
exact finite pure-tensor cylinder surrogate leaves the fully split
`2r`-occurrence top forms of R-764W; finiteness of the catalogue does not
make those forms WAP.

There is a sharp previsibility stress on one Bernoulli shift.  If `P_L` is
conditional expectation onto the coordinates `[-L,L]` and `f=x_0`, then

```text
sup_n||(I-P_L)U^n f||_2=1                           (0.3)
```

for every `L`.  The same is true for a split quadratic character whose two
translated coordinates escape the window.  Hence finite-cylinder
martingale convergence is strong on every fixed vector but not uniform on
the moving orbit used by the table.

The positive parity joining makes the operator gap exact.  Its full-top
conditional operator `V_par` is the isometry from R-764W.  The finite-rank
cylinder compression

```text
C_L=P_L V_par (tensor_(i<r)P_L)                    (0.4)
```

satisfies

```text
||V_par-C_L||>=1                                   (0.5)
```

for every `L`.  This blocks the soft inference

```text
finite cylinder approximation + positivity + Markovness
 -> compact/reverse-HA top operator.
```

As before, the parity joining is an abstract positive pure joining, not a
separated off-diagonal graph cluster of its Bernoulli shift.  Equations
(0.3)--(0.5) refute an approximation principle, not `G_PG-HA` for literal
graph origin.

The exact ledger is

```text
uniform whole-table approximation by WAP cylinder tables
 -> fixed-depth whole-table WAP;                              PROVED

uniform approximation on a rectangular cofinal product tail
 -> fixed-depth whole-table WAP by finite-strip patch;         PROVED

pointwise/strong finite-cylinder approximation
 -> uniform whole-table approximation;                       FALSE

grouped-law continuity-set approximation
 -> uniform physical graph-table approximation;              NO ARROW

finite pure-tensor cylinder catalogue
 -> WAP of every fully split top term;                         NO ARROW

aligned all-two P=Q
 -> whole-coordinate R-046 table;                              PROVED

complete unmarked common-payload R-467 class aggregate
 -> same-sequence ordered limits agree;                        PROVED

actual marked/weighted transverse all-two response
 -> licensed complete R-467 class aggregate;                  NO ARROW

positive abstract joining + cylinder martingale
 -> compact full-top operator;                                FALSE

literal separated graph-cluster provenance
 -> the required cycle/reverse-HA cylinder tails;              OPEN.
```

Thus previsible approximation identifies a useful sufficient lemma but does
not close it.  The missing statement is uniform only over one rectangular
cofinal product tail at one frozen depth, not over different depths.  No
multiple-mixing theorem or graph counterexample is claimed.

---

## 1. Norm-closed WAP handoff at one frozen depth

Fix `d`, all earlier physical choices and a finite response catalogue.  A
bounded scalar table `H(a,b)` has the double-limit property if, whenever
both ordered iterated limits along two cofinal subsequences exist, they are
equal.  This is the scalar Grothendieck/WAP criterion used in R-764.

### Proposition 1.1 (uniform product-tail approximation closes WAP)

Suppose `H_L` is WAP for every `L`.  Suppose there are finite thresholds
`A_L,B_L` such that

```text
epsilon_L:=sup_(a>=A_L,b>=B_L)|H(a,b)-H_L(a,b)| ->0. (1.1)
```

Then `H` is WAP.

#### Proof

Patch the product-tail complement by defining

```text
K_L(a,b)=H_L(a,b),   a>=A_L and b>=B_L,
         H(a,b),     otherwise.                    (1.2)
```

The table `K_L-H_L` is supported on the union of `A_L` rows and `B_L`
columns.  Its row-supported part has rank at most `A_L`; after deleting
those rows, its column-supported part has rank at most `B_L`.  Hence the
correction is finite rank and WAP, so `K_L` is WAP.  Moreover

```text
||H-K_L||_infinity<=epsilon_L.                      (1.3)
```

WAP is norm closed in the bounded-table space.  Concretely, take cofinal
sequences on which both iterated limits of `H` exist.  For a fixed `L`, pass
to diagonal subsequences on which all scalar inner and outer limits needed
for `K_L` exist.  The original two limits of `H` are unchanged by this
passage.  The WAP property makes the two `K_L` limits equal, while (1.3)
puts each within `epsilon_L` of its corresponding `H` limit.  Their
difference is at most `2epsilon_L`.  Let `L->infinity`.  QED.

Each `H_L` may factor through a different finite-dimensional or reflexive
space with a different finite bound.  Proposition 1.1 does not compare
those spaces.  Its one nonnegotiable premise is uniform approximation on a
rectangular product tail.  An arbitrary cofinal subset is insufficient:
for `T(i,j)=1_(i<=j)`, the set `{(i,j):i>j}` is cofinal and `T` vanishes
there, although `T` is not WAP.

### 1.1 Pointwise finite-rank approximation is insufficient

Let

```text
T(i,j)=1_(i<=j),
T_L(i,j)=1_(i<=j)1_(i<=L)1_(j<=L).                 (1.4)
```

Every `T_L` has finite support and a finite-dimensional Hilbert
factorization.  For every fixed `(i,j)`, `T_L(i,j)->T(i,j)`.  Nevertheless

```text
sup_(i,j)|T(i,j)-T_L(i,j)|=1                       (1.5)
```

and

```text
lim_i lim_j T(i,j)=1,
lim_j lim_i T(i,j)=0.                              (1.6)
```

Thus even projectively exact approximation on every finite rectangle does
not transfer WAP without the product-tail norm/coherence in (1.1).  This is
an abstract scalar-table stress, not an R-749 graph chart.

---

## 2. What the R-749 cylinder approximation controls

At fixed depth the retained atom/mark is a bounded Borel function of a
finite window of the **completed** flat orbit.  Continuity-set replacement
and finite rectangle expansion give a simple surrogate under the completed
grouped law `lambda_d^grp`.  Schematically,

```text
||m_d-m_(d,L)||_(L2(lambda_d^grp))<epsilon.         (2.1)
```

This controls the declared grouped coefficient.  The physical table,
however, evaluates the functions on a family of same-source graph laws

```text
lambda_(d,a,b).                                    (2.2)
```

For a bounded payload `Phi_(d,a,b)`, the error on one graph law is bounded
by

```text
|int (m_d-m_(d,L))Phi_(d,a,b)d lambda_(d,a,b)|
 <=||Phi_(d,a,b)||_infinity
   ||m_d-m_(d,L)||_(L1(lambda_(d,a,b))).            (2.3)
```

Nothing in (2.1) bounds the last norm uniformly in `(a,b)`.  On a non-atomic
space the finite off-diagonal graph laws are singular with respect to the
product reference law, and they need not be uniformly absolutely continuous
with respect to the completed joining.  R-764G's exact restriction norms
quantify the same failure.

If one had a source-level `L-infinity` approximation, (2.3) would be
uniformly safe.  Hard atom indicators generally have no such continuous
uniform approximation across their boundaries.  Soft continuous marks can
be approximated uniformly by finite pure tensors on a compact finite
coordinate range, but replacing the hard mark by a soft one while retaining
both physical iterated response values is itself a table-level transfer
lemma.  R-764W Proposition 5.1 correctly states that transfer as a
hypothesis.

The distinction survives after `d` is frozen.  Finitely many word cells and
atom tests make every completed row finite; they do not make the family
(2.2) uniformly absolutely continuous or reduce its cofinal parameter set
to a finite set.

---

## 3. Exact cylinder expansion still leaves the reverse-HA form

Grant the strongest convenient approximation step: replace every retained
test by a fixed finite pure-tensor cylinder surrogate before the two active
parameters move.  Finite polarization then gives terms

```text
F_(A,theta,f)(a,b)
 =int product_(x in O)
   U^[c_x+p_(A(x))(a)+p_(theta(x))(b)]f_x dmu.      (3.1)
```

All functions and coefficients in (3.1) are now literally fixed.  This
removes moving-payload **selection**, but not moving occurrence arity.

In the **aligned** all-two subcase, `theta` is constant on each `A`-pair.
Equivalently `P=ker A<=Q=ker theta`; since both partitions have `r` pairs,
`P=Q`.  Only this aligned subcase reduces (3.1) to an `r`-coordinate
correlation covered by R-046.

All-two by itself says only that `Q` is a perfect matching.  It need not
equal `P`.  For example, modulo `r`,

```text
theta(i,0)=i,
theta(i,1)=i+1                                      (3.2)
```

has every fiber of size two, but `P meet Q=hat 0`; its incidence graph is
one alternating cycle and all `2r` coefficient pairs `(A(x),theta(x))` are
distinct.  R-467 proves same-sequence ordered-limit interchange for the
complete **unmarked common-payload conjugacy-class aggregate** of such cycle
patterns.  An individual labeled pattern is sent to its transpose, and the
actual retained mark, payload coefficient or response weight need not be
constant on the whole conjugacy class.  No current handoff proves that the
marked R-749 response is the licensed R-467 aggregate.

For either a transverse all-two pattern or a fully split non-all-two
pattern, clustering the `A` axis leaves

```text
J_n(kappa)=int product_(a<r)
 [product_(x in A^(-1){a})
   U^[p_(theta(x))(n)+c_x]f_x](z_a)d kappa.         (3.3)
```

The two cylinder factors inside a joining coordinate still translate by
different amounts.  Finiteness of the original cylinder algebra does not
turn (3.2) into a whole-coordinate translate of one fixed function.  The
infinite orbit of even one cylinder can be nonprecompact, as the next
section shows.

Thus a finite pure-tensor catalogue solves neither the R-046 type mismatch
nor the reverse-HA tail.  For a finite frozen list it leaves two precise
origin-sensitive tasks: compile every marked transverse all-two sum into
R-467's complete class aggregate (or prove `G_PG-cycle-swap(d)` directly),
and prove `G_PG-HA` for the fully split non-all-two terms.

---

## 4. Exact failure of orbit-uniform cylinder approximation

Let `T` be the two-sided fair Bernoulli shift with coordinate signs `x_k`,
let

```text
F_L=sigma(x_k:|k|<=L),
P_L=E(.|F_L),
f=x_0.                                              (4.1)
```

Then

```text
P_L U^n f=
 U^n f,       |n|<=L,
 0,           |n|>L.                               (4.2)
```

Consequently

```text
P_L f->f                         for every fixed f in L2,
sup_n||(I-P_L)U^n x_0||_2=1      for every L.       (4.3)
```

The first statement is the ordinary cylinder martingale theorem; the
second is its exact failure on a moving orbit.

The split quadratic version is equally sharp.  If `p(n)!=q(n)` and at least
one of the two coordinates lies outside `[-L,L]`, then independence and
centering give

```text
P_L[x_(p(n))x_(q(n))]=0                           (4.4)
```

unless both coordinates are visible.  Along a pairwise-separated escaping
row, every fixed `L` eventually misses the character and

```text
||(I-P_L)[x_(p(n))x_(q(n))]||_2=1.                 (4.5)
```

A window translated to follow `p(n)` still misses `q(n)` once the relative
gap escapes.  A window enlarged or moved to contain both coordinates
depends on the current `n`; in the two-parameter table it can depend jointly
on the two active histories.  Such a post-completion moving projection is
not one previsible cylinder space and does not give separated `a`- and
`b`-factor maps.

The Bernoulli shift mixes of all orders, so (4.2)--(4.5) are not a bad graph
hierarchy.  They isolate the quantifier failure in the proposed
approximation argument.

---

## 5. Positive parity: strong finite-rank convergence is not compactness

Use the positive parity joining of R-764W:

```text
z_r(k)=product_(i<r)z_i(k),                         (5.1)
```

with `z_1,...,z_(r-1)` independent Bernoulli shifts.  Let `V_par` be the
conditional full-top operator from the tensor product of the first `r-1`
coordinates to the last.  For

```text
v_k=tensor_(i<r) z_i(k),
```

one has

```text
V_par v_k=z_r(k).                                   (5.2)
```

Let `P_L` denote the coordinate-window expectation in every factor and put

```text
Pi_L=tensor_(i<r)P_L,
C_L=P_L V_par Pi_L.                                 (5.3)
```

The operator `C_L` has finite rank.  For every `|k|>L`,

```text
Pi_L v_k=0,
P_LV_par v_k=0,
||(V_par-C_L)v_k||_2=||z_r(k)||_2=1.                (5.4)
```

Hence (0.5) holds.  On every fixed finite Walsh polynomial the cylinder
compressions eventually agree, so they converge strongly on fixed vectors;
the convergence is not in operator norm and not uniform on the translated
top orbit.

This is exactly why finite-rank conditional expectations do not prove the
compactness premise of R-507 Proposition 3.1.  It also shows why allowing a
larger `L_d` at each frozen depth does not help automatically: after `L_d`
is fixed, the active row still ranges beyond it.

The scope firewall is mandatory.  `V_par` comes from an abstract positive
pure joining with product proper marginals, not from a separated graph
cluster of this Bernoulli shift.  Equation (5.4) blocks a soft martingale or
Markov argument; it does not refute graph-specific decay on the actual
moving family.

---

## 6. Why growing `p` at fixed depth does not add separation

At a frozen depth the number of local occurrences is finite.  One may choose
a finite exponent `p_d`, Orlicz function or finite-dimensional restriction
space large enough that the numerical graph-pullback norm is finite; no
uniformity in `d` is required.

This controls the magnitude of a jointly `(a,b)`-dependent restriction
operator.  A reflexive factorization of the scalar table requires maps

```text
a -> xi_a in E_d,
b -> eta_b in E_d^*,
H_d(a,b)=<xi_a,eta_b>,                              (6.1)
```

with literal separated dependence over the entire cofinal table.  A bounded
joint operator does not produce (6.1).  R-764G's fresh-block half-graph
factorizations demonstrate the same coherence gap.  Letting `p_d` be huge
is therefore compatible with, but does not prove, `G_first-stage-WAP(d)`.

---

## 7. Minimal previsible graph-origin target

The strongest clean approximation target is

### `G_previsible-WAP(d)`

After freezing depth `d`, the retained mark/payload catalogue and all prior
physical choices, construct a sequence of tables `H_(d,L)` such that

1. every cylinder reader and coefficient is fixed before `a_2,b_1` move;
2. every `H_(d,L)` has a literal whole-table reflexive/WAP factorization
   with the correct same-source graph provenance;
3. (0.2) holds, or an explicitly response-weighted two-order seminorm gives
   the same transfer of both iterated limits.

Proposition 1.1 then proves `G_first-stage-WAP(d)`.  All objects may be
chosen anew at the next depth.

A narrower operator version attacks R-764W directly.

### `G_PG-cylinder-tail`

For every actual separated graph cluster `kappa` and every fully split form
in the frozen catalogue, construct previsible finite-rank/cylinder
compressions `J_(n,L)(kappa)` such that

```text
for fixed L,       J_(n,L)(kappa)->0,
lim_(L->infinity) limsup_(n->infinity)
 |J_n(kappa)-J_(n,L)(kappa)|=0.                     (7.1)
```

Then `J_n(kappa)->0`.  For a fully split non-all-two term this is
`G_PG-HA`; for an uncompiled marked transverse all-two term it is the
stronger direct cycle-tail substitute for `G_PG-cycle-swap(d)`.  The order of
limits in (7.1) is essential: first one finite previsible compression must
control the entire remaining tail.  Pointwise martingale convergence
reverses those quantifiers and is insufficient by (4.3) and (5.4).

Neither target is currently proved.  Their value is to remove a false
requirement: no cylinder rank, factor bound or tail rate has to be uniform
across depths.  The still-missing uniformity is only within one active
cofinal table, exactly where literal graph origin may contain information
not present in the parity stress.

The next useful attack is therefore origin-specific: prove (7.1) from the
off-diagonal graph cluster construction, or find a weaker response-weighted
tail identity.  Repeating finite-cylinder approximation after the active
row has moved cannot establish it.
