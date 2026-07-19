# R-764W: stagewise WAP and the positive graph-state boundary

## 0. Verdict

The full-WAP theorem of R-046/R-427 does not presently commute the genuine
R-749 first swap.  It is exactly type-correct for an `r`-coordinate
correlation at a least possibly failed order `r`.  A polarized first-swap
top term has two occurrences in each of the `r` matching blocks.  In the
fully transverse sector the crossed axis moves the two occurrences inside
one block by different amounts.  It is therefore a `2r`-occurrence form,
not an `r`-coordinate correlation with whole-coordinate translates.

Clustering the matching axis first reduces the state to an `r`-fold pure
joining, but leaves a moving quadratic payload in every joining coordinate.
This is precisely the reverse-`HA` boundary of R-507.  R-046 cannot be
invoked on that payload without silently replacing two split translates by
one whole-coordinate translate.

Positivity does not repair the known proof.  The cluster joining is already
a positive probability state and its conditional operator is Markov.
Positive pure joinings can have a noncompact, even isometric, full-top
compression.  The Bernoulli parity joining below gives the exact matrix
`delta_(mn)` from translates of one fixed cylinder.  Thus positivity,
Markovness, one mixing generator, and fixed-window syntax do not imply the
compactness hypothesis in R-507 Proposition 3.1.

There is also an important limit to this negative audit.  R-507's infinite
half-graph operator is not positive and the parity matrix `delta_(mn)` is
WAP.  No positive graph-origin infinite half-graph is constructed here.
Positivity together with literal off-diagonal graph provenance may still
exclude the order property; that is a genuine open route.

The exact sufficient local lemma is:

```text
G_PG-HA:
every fully transverse split-quadratic top form over a pure joining which
is an actual separated one-T graph cluster has vanishing reverse-HA tail,
uniformly only over the fixed finite catalogue at the frozen depth.       (0.1)

G_PG-cycle-swap:
every fully transverse all-two pair of matching partitions in that same
frozen graph-origin catalogue has equal two iterated scale limits.         (0.2)
```

The second gate is necessary because an all-two map does **not** mean that
the two matching partitions agree.  It says only that `Q=ker theta` is a
second perfect matching.  R-046 covers the aligned case `P=Q`; after shared
edges are deleted by R-494, two edge-disjoint matchings remain, and their
union is a disjoint union of alternating cycles.  The connected subcase is
one alternating cycle through all `2r` occurrences.

R-467 proves transpose symmetry only for a whole cycle-type aggregate with
the common unmarked payload used there.  R-499 proves Hilbert--Schmidt decay
only for the physical signed aggregate over all all-two histories at a
depth.  Neither theorem supplies termwise WAP for an arbitrary frozen
colored/marked R-749 table.  Thus (0.2) is a separate open gate, not a
corollary of the registered all-two estimates.

Termwise `G_PG-HA` together with `G_PG-cycle-swap`, or corresponding
response-weighted finite-sum versions, implies `G_first-stage-WAP` and hence
commutes `b_1 <-> a_2`.  The reflexive space or bound may depend arbitrarily
on the depth; no uniform-in-depth constant is required.  Neither R-046,
positivity, abstract Markovness, nor the phrase “finite window” currently
proves these two gates.

No multiple-mixing theorem and no graph counterexample is claimed.

---

## 1. The fixed-stage R-749 response as a top form

Fix a completed depth `d`.  Freeze:

1. the R-749 quantizer and rare-atom threshold;
2. the continuity-set cylinder representatives of the retained atoms;
3. the finite R-733 payload/polarization catalogue;
4. every row parameter except the adjacent pair
   `a=a_2`, `b=b_1`; and
5. all already exposed cuts and fixed offsets.

The resulting scalar

```text
H_d(a,b)                                               (1.1)
```

is one concrete same-source finite-stage marked response, not a law chosen
after either limit.  Expanding the frozen finite cylinder readers into
their finite rectangle/pure-tensor catalogue and performing the declared
finite polarization writes it as a finite linear combination, up to the
already declared fixed cylinder error, of forms

```text
F_(A,theta,f)(a,b)
 =int_X product_(x in O)
    U^[c_x+p_(A(x))(a)+p_(theta(x))(b)] f_x dmu.       (1.2)
```

Here `O` is the occurrence set, the constants `c_x` absorb frozen cylinder
offsets, and the row `p=(p_0,...,p_(r-1))` is pairwise separated.  In the
first two-arm top sector one may take

```text
O=[r] times {0,1},
A(i,epsilon)=i,                                       (1.3)
```

so `P=ker A` is a perfect matching.  The map `theta:O->[r]` records which
crossed/future block moves each occurrence.  Coefficients, atom weights and
the off-word sum over `u!=w` are all part of the finite linear combination;
they do not alter the two partition types.

Equivalently, a retained response has the schematic exact ledger

```text
H_d(a,b)=Re sum_(gamma,u!=w,nu)
 c_(d,gamma,u,w,nu) F_(A_nu,theta_nu,f_nu)(a,b),      (1.4)
```

with a finite index set after `d` is frozen.  The size of this set and all
bounds may depend on `d`.  Proper-face/Hoeffding terms use fewer than all
`r` joining blocks and are governed by lower-order mixing.  The only new
sector is the full-top term in which every matching block is present.

Equation (1.4) is exact for the chosen finite simple-cylinder surrogate.
R-749 licenses its declared error in the completed grouped coefficient.
Controlling the same approximation over both whole cofinal `(a,b)` orders
is not silently assumed; Proposition 5.1 states that table-level transfer
as an explicit hypothesis.  This is the familiar singular graph-restriction
firewall, separate from the R-046 arity obstruction.

Formula (1.2) is the correct place to test R-046.  Merely observing that
the atom alphabet is finite does not reduce `|O|`: one atom reader can
depend on the completed flat over all word cells.  Likewise, “finite orbit
window” in R-749 means finitely many translates of the whole flat; it is
not a uniform bound on leaf/occurrence arity.

At this fixed depth the desired first-swap assertion is only

```text
lim_(a->infinity) lim_(b->infinity) H_d(a,b)
 =lim_(b->infinity) lim_(a->infinity) H_d(a,b),       (1.5)
```

whenever the displayed inner limits exist.  Equality (1.5), with the R-730
finite legality threshold, is the stagewise input used by R-764 Proposition
1.1.  No estimate in (1.5) is summed over different depths.

---

## 2. Exact R-046 applicability audit

R-046/R-427 proves the following.  If `T` is mixing of every order below
`r`, then for fixed bounded observables

```text
C(g)=int product_(i<r) U^[t_i(g)] h_i dmu            (2.1)
```

the full root-lattice function belongs to `WAP(Z^(r-1))`.  Pullback along
an additive parameter map preserves WAP.  Thus R-046 applies to (1.2) in
either of two licensed situations.

1. There are at most `r` genuine occurrence coordinates and the induction
   hypothesis supplies mixing below that arity.
2. `theta` is constant on every `A`-pair.  Then the two factors in that
   pair can be combined into one fixed observable, and the crossed axis
   translates the whole `A`-coordinate.  In partition notation this is

   ```text
   P<=Q; with r blocks on both sides, P=Q.             (2.2)
   ```

The phrase “all-two” is strictly weaker than (2.2).  It means that every
`Q`-block has size two, so `Q` is another perfect matching; it does not say
that `theta` is constant on the `P`-pairs.  If `P meet Q=hat 0`, the two
matchings are edge-disjoint and every `P`-pair is split by `theta`.

The fully split sector has

```text
P meet Q=hat 0.                                      (2.3)
```

For the R-507 residual chart all coefficient pairs
`(A(x),theta(x))` are distinct, so (1.2) contains `2r` different combined
occurrence lines.  Applying R-046 directly at that arity would require
mixing through order `2r-1`, while the least-order induction supplies only
orders below `r`.  Calling every `f_x` a fixed cylinder does not change this
budget.

There is a second tempting but ill-typed use of R-046.  Take the matching
axis first and let its graph rows cluster to a pure joining `kappa` on the
`P`-blocks.  The remaining scalar is

```text
J_n(kappa)
 =int_(X^[r]) product_(a<r) g_(a,n)(z_a) d kappa,

g_(a,n)
 =product_(x in A^(-1){a})
    U^[p_(theta(x))(n)+c_x] f_x.                    (2.4)
```

When (2.3) holds, the two factors in `g_(a,n)` move at distinct times.
R-046 moves one joining coordinate as a whole.  It does not turn the split
quadratic payload (2.4) into `U^[q_a(n)]g_a` with a fixed `g_a`.

This is not a missing sign convention or a lack of full root bookkeeping.
It is an arity/type failure.

---

## 3. The exact reverse-`HA` corners

Let `Q=ker theta`.  If `theta` is surjective and non-all-two, its incidence
graph with the perfect matching has a singleton `Q`-fiber.  R-507 Theorem
2.1 uses that literal singleton when the `theta` axis is clustered first.
The later matching axis then kills the centered top contribution using only
mixing below `r`.  This proves the `AH` Fubini order, with the singleton
axis innermost.

The proof does not reverse.  Once the matching axis has produced `kappa`,
the singleton occurrence is only one factor in one `g_(a,n)` in (2.4); it
is no longer a fixed singleton joining coordinate.  Weak convergence of
each quadratic payload does not control their synchronized pairing through
the conditional operator of `kappa`.

R-494 removes the looped sector `P meet Q!=hat 0`.  The residual physical
corner is therefore

```text
P meet Q=hat 0,
theta surjective and non-all-two.                    (3.1)
```

No connectedness is needed for that reduction.  The sharper connected
subcorner `P join Q=hat 1` is already present: R-507's explicit incidence
chart is connected, loopless and fully split.

R-507 Proposition 3.1 gives a sharp sufficient analytic condition.  If the
full-top compression of the conditional operator

```text
P_0 V_kappa P_top:
 tensor_(b!=a)L2_0(mu) -> L2_0(mu)                  (3.2)
```

is compact, then `J_n(kappa)->0`.  No registered graph theorem makes (3.2)
compact.

R-507 also constructs a one-unitary, diagonally invariant, proper-face top
form whose filtered table is `epsilon 1_(m<n)`.  That proves that unitary
commutativity, WOT mixing, partition data and formal proper-face
annihilation do not suffice.  Its form is deliberately not a positive
moment state and is not an off-diagonal graph limit.  It therefore does not
settle the positive graph-state question posed here.

### 3.1 The omitted all-two cycle corner

Suppose now that every `Q`-block has size two.  Both `P` and `Q` are perfect
matchings of `O`.  There are three distinct cases.

1. If `P=Q` as partitions, the crossed row moves each `P`-pair as a whole
   and R-046 applies exactly as in (2.2).
2. If `P!=Q` but the two matchings share an edge, `theta` is nonconstant
   and one `P`-pair is monochromatic.  R-494 Proposition 2.1 deletes the
   top term.
3. If `P meet Q=hat 0`, the matchings are edge-disjoint.  The bipartite
   incidence graph on the `P`- and `Q`-blocks is 2-regular, hence is a
   disjoint union of alternating even cycles of length at least four.  If
   `P join Q=hat 1`, it is one connected cycle.

The third case has no singleton fiber, so R-507 Theorem 2.1 does not apply
in either direction.  Clustering either matching row first leaves two
distinct moving factors in every coordinate of the resulting pure joining.
Disconnected cycle components do not automatically factor: the full-top
joining may couple all `r` coordinates, exactly as R-467's ordered transfer
formula records.

R-467 gives an exact Gram/class-trace formula and, after summing every
labeled graph of a fixed cycle type with its prescribed common payload,
gives a symmetric class aggregate.  For one labeled graph it relates the
table to the reverse-order table of the transposed graph, not to itself.
The arbitrary functions, marks, and coefficients in (1.4) need not be
constant on a transpose orbit.  R-499 instead applies Cauchy--Schwarz to
one complete physical cochannel and sums all all-two histories at a depth;
it explicitly makes no termwise claim.  Therefore neither result proves
the frozen table interchange required here.

---

## 4. What positivity and Markovness do -- and do not -- add

For a genuine cluster joining `kappa`, positivity and Markovness are already
present:

```text
V_kappa h=E_kappa(h(z_(-a)) | z_a)                  (4.1)
```

is a positive contraction, preserves constants, and has product proper
marginals.  These properties do not imply compactness of (3.2).

### Proposition 4.1 (positive parity joining has an isometric top corner)

Let `X={-1,1}^Z` with Bernoulli measure and let `T` be the shift.  Choose
`z_1,...,z_(r-1)` independently with law `mu` and set, coordinatewise,

```text
z_r(k)=product_(i<r) z_i(k).                         (4.2)
```

Let `kappa_par` be the resulting `r`-fold joining.  Then:

1. `kappa_par` is positive, diagonally `T`-invariant, and every proper
   marginal is `mu`-product;
2. its conditional operator maps

   ```text
   tensor_(i<r) chi_A(z_i) -> chi_A(z_r)             (4.3)
   ```

   for every nonempty finite coordinate set `A`; and
3. its full-top compression is noncompact and contains an isometry on an
   infinite orthonormal family.

#### Proof

If any one input coordinate is omitted, the missing independent fair sign
one-time-pads the product (4.2), giving the product marginal.  For Walsh
characters, conditioning on `z_r` kills
`tensor_i chi_(A_i)` unless all `A_i` coincide.  When they all equal `A`,
their product is exactly `chi_A(z_r)`, proving (4.3).  Taking the disjoint
singletons `A={k}` gives an infinite orthonormal family on which the map is
isometric.  QED.

The same example gives the exact moving-pairing matrix

```text
int z_r(m) product_(i<r)z_i(n) d kappa_par
 =1_(m=n).                                           (4.4)
```

Thus the obstruction already uses translates of one fixed one-coordinate
cylinder and one mixing generator.  It shows that positivity/Markovness and
fixed-cylinder syntax cannot justify the compact-operator proof.

It does **not** give the R-507 half-graph: `delta_(mn)` has equal iterated
limits and is WAP.  Moreover `kappa_par` is not a separated off-diagonal
graph cluster of this Bernoulli shift.  Bernoulli mixing of all orders makes
every such graph cluster product.  Literal graph provenance, not abstract
invariance of a positive joining, is therefore the remaining distinction.

For R-749 there is an additional terminology firewall.  Its label uses a
fixed finite orbit window of the completed flat, but the flat contains
`N_d=r^d` word cells.  This does not reduce (1.2) to a bounded-arity
correlation to which R-046 can be applied.

---

## 5. Minimal positive graph-state lemma

The termwise origin-sensitive statement can be isolated without asking for
Hilbert factorization or compactness.

### `G_PG-HA` (fully transverse positive graph tail)

Let `T` be mixing of every order below `r`.  Let `kappa` be any ordinary
cluster of a pairwise-separated one-`T` matching row, and assume every
proper marginal of `kappa` is product.  Let `A,theta` satisfy (3.1), with
arbitrary incidence connectivity, and let
all `f_x` be bounded centered members of the fixed frozen catalogue.  Then,
for every thinning needed to form the relevant inner limit,

```text
J_n(kappa)->0,                                       (5.1)
```

with `J_n` given by (2.4).

Only the finite collection of top forms occurring in the one frozen
R-749 response is needed.  A still weaker response-weighted version may
assert (5.1) only after their fixed coefficients in (1.4) are summed.

### `G_PG-cycle-swap` (transverse all-two cycle table)

Let `P=ker A` and `Q=ker theta` both be perfect matchings and assume

```text
P meet Q=hat 0.                                      (5.2)
```

For every such graph-origin term in the fixed frozen catalogue, require

```text
lim_(a->infinity) lim_(b->infinity) F_(A,theta,f)(a,b)
 =lim_(b->infinity) lim_(a->infinity) F_(A,theta,f)(a,b),       (5.3)
```

whenever the displayed inner limits exist, with the same thinning and
two-order cylinder-transfer convention as in (1.5).  It is enough to
assert (5.3) after summing any fixed response-weighted collection which is
actually closed under the required transpose operation.  No such closure
has been certified for the arbitrary marked catalogue in (1.4).

### Proposition 5.1 (conditional first-swap closure)

Assume `G_PG-HA` and `G_PG-cycle-swap` for the frozen finite catalogue at
depth `d`.  Assume the declared cylinder expansion represents the two
iterated response values to the chosen fixed error.  Then every top term in
(1.4) has equal first-swap iterated limits.  Consequently `H_d` satisfies
(1.5), up to that error; letting the fixed cylinder error tend to zero gives
`G_first-stage-WAP(d)`.

#### Proof

Expand into Hoeffding/proper-face components.  Lower-order components
factor by the induction hypothesis.  An aligned all-two component `P=Q`
reduces to the whole-coordinate R-046 theorem.  Any nonaligned component
with a shared `P,Q` edge is removed by the R-494 identity.  A fully split
all-two component is covered by (5.3).  For a surjective non-all-two fully
split component, the `AH` order is zero by R-507's singleton leaf theorem
and the reverse `HA` order is zero by (5.1).  The catalogue is finite after
`d` is frozen, so the conclusions sum with no uniform-in-depth estimate.
QED.

This proposition identifies exactly what a positivity argument must prove.
It is not enough to say that `V_kappa` is Markov, that the atom reader is a
finite cylinder, or that every fixed quadratic payload is weakly null.
The needed assertion controls their synchronized full-top pairing and must
use the fact that `kappa` is an actual off-diagonal graph cluster.

---

## 6. Handoff

```text
R046 full WAP for fixed r-coordinate correlations;             PROVED

R046 applied directly to a fully split 2r-occurrence top form; NOT TYPED

R507 singleton-leaf AH order;                                  PROVED

R507 reverse HA in the fully split positive graph corner;      OPEN

positivity + Markov + proper marginals
 -> compact top compression;                                   FALSE
                                               parity Prop. 4.1

positive abstract joining + fixed cylinder + one mixing T
 -> R507 half-graph/order property;                             NOT SHOWN

literal one-T graph-cluster provenance
 -> G_PG-HA or G_first-stage-WAP;                               OPEN

transverse all-two P,Q cycle table
 -> R467 class transpose or R499 aggregate HS decay;            NOT TYPED

literal one-T graph-cluster provenance
 -> G_PG-cycle-swap;                                            OPEN

G_PG-HA + G_PG-cycle-swap for the frozen R749 catalogue
 -> first b_1 <-> a_2 swap;                                    PROVED
                                                        conditionally

one first swap -> all swaps/fusion and normalized edge split;  NOT PROVED.
```

The narrow next task has two branches: derive (5.1) for the non-all-two
singleton sector, and prove (5.3) for the transverse all-two cycle sector.
For the latter it would suffice to prove that the exact frozen
response-weighted catalogue inherits the R-467 transpose closure; R-499's
unweighted all-history Hilbert--Schmidt estimate cannot be applied
termwise.  Abstract positive joining theory cannot supply the first branch
by itself, as Proposition 4.1 shows.
