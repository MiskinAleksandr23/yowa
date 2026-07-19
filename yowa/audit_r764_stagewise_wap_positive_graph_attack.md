# Independent hostile audit of R-764W stagewise positive graph-WAP

## 0. Verdict

**ACCEPT, WITH THE GRAPH-PROVENANCE FIREWALL ESSENTIAL.**

The R-046 typing audit is correct.  A fully transverse polarized top term
has `2r` occurrence functions.  After the matching axis is clustered, the
two functions in each of the `r` joining coordinates continue to move by
different amounts.  They are moving quadratic payloads, not fixed
observables translated with the joining coordinate as a whole.  Applying
the `r`-coordinate R-046 theorem to them would silently change the form; a
direct `2r`-occurrence application would require lower-order mixing not
available at a least possibly failed order `r`.

The revised all-two audit is also correct.  An all-two map says that
`Q=ker theta` is a second perfect matching; it does not say `P=Q`.  The
matching sector splits exhaustively into the aligned case `P=Q`, the
nonaligned shared-edge case, and the edge-disjoint transverse case.  R-046
is type-correct in the aligned case, R-494 deletes the shared-edge
nonaligned case, and the transverse case is a disjoint union of alternating
cycles.  Its connected subcase is one alternating `2r`-cycle.

The source scopes used to isolate that last case have not been enlarged.
R-467 gives transpose symmetry only after summing the complete unmarked
common-payload conjugacy-class aggregate.  R-499 gives decay only for the
complete physical signed depth aggregate over all all-two histories.  Neither
is a termwise theorem for an arbitrary marked frozen response table.  The
separate gate `G_PG-cycle-swap` is therefore genuinely still open.

The positive parity joining calculation is also exact.  It is a positive,
diagonally invariant pure joining with product proper marginals.  Its
full-top conditional operator maps an infinite orthonormal family
isometrically to another, and translates of one fixed coordinate cylinder
give the matrix `delta_(mn)`.  Positivity, Markovness, proper marginals and
abstract one-generator invariance therefore do not imply compactness of the
top compression.

This does **not** refute the proposed graph-origin lemma.  The parity joining
is not a cluster of separated off-diagonal graph rows of its Bernoulli
shift.  Since that shift mixes of all orders, such graph clusters are
product.  Moreover `delta_(mn)` is WAP and has equal iterated limits.  The
example blocks only the soft implication from an abstract positive joining
to compactness; it neither constructs a positive half-graph nor disproves
vanishing for the particular moving payloads carried by a literal graph
cluster.

The stagewise quantifier is correct.  `G_PG-HA` and `G_PG-cycle-swap` are
required only for the fixed finite catalogue after depth `d` is frozen, and
their bounds or reflexive spaces may depend arbitrarily on `d`.  Conditional
on table-level transfer of the chosen cylinder approximation, the two gates
together close the one first swap.  Nothing here closes all later swaps,
fusion, or release.

There are two non-material qualifications.

1. The finite simple-cylinder expansion is not automatically uniform under
   singular graph pullback in both orders.  The primary explicitly promotes
   this to a hypothesis of Proposition 5.1 rather than hiding it.
2. Noncompactness of the full operator is stronger than needed for the
   compactness proof to fail but weaker than a nonvanishing theorem for the
   specific graph-origin sequence.  The primary keeps `G_PG-HA` open for
   exactly this reason.

The independently verified ledger is

```text
R046 full WAP for r whole-coordinate observables;              PROVED

fully transverse polarized term
 -> r whole-coordinate observables;                            FALSE,
                                                   2r occurrences

matching-axis cluster
 -> fixed payload in every joining coordinate;                 FALSE,
                                                   split quadratic

positive Markov pure joining + proper marginals
 -> compact full-top conditional operator;                     FALSE,
                                                   parity joining

that abstract parity joining
 -> literal separated one-T graph-cluster counterexample;      FALSE

positive graph-origin joining
 -> reverse-HA vanishing G_PG-HA;                               OPEN

transverse all-two matching table
 -> termwise swap from R467 or R499;                            FALSE,
                                            aggregate scopes only

positive graph-origin all-two cycle table
 -> G_PG-cycle-swap;                                            OPEN

G_PG-HA + G_PG-cycle-swap + two-order cylinder transfer
 -> G_first-stage-WAP(d) and the first legal swap;              PROVED
                                                        conditionally.
```

No multiple-mixing theorem or graph counterexample is obtained.  In
particular, neither open gate is being assumed proved by the audit.

---

## 1. Occurrence arity and the R-046 type boundary

At a fixed depth, after the declared finite polarization, one top term has
the form

```text
F_(A,theta,f)(a,b)
 =int product_(x in O)
   U^[c_x+p_(A(x))(a)+p_(theta(x))(b)] f_x dmu,
O=[r] times {0,1}.                                  (1.1)
```

The partition `P=ker A` has `r` pairs.  If `theta` is constant on every
`A`-pair, the two factors in a pair share both moving translations; their
fixed offsets can be absorbed into one fixed product observable.  This
leaves an ordinary `r`-coordinate correlation, so R-046 is type-correct.

In the fully split sector,

```text
P meet Q=hat 0,       Q=ker theta,                  (1.2)
```

all `2r` pairs `(A(x),theta(x))` are distinct.  Thus (1.1) has `2r`
combined occurrence lines.  The least-order induction assumes mixing only
below `r`, not below `2r`.  Calling each `f_x` a fixed cylinder does not
reduce the number of independently translated occurrences.

Now cluster the `A` or matching axis.  Its `r` graph coordinates produce a
pure joining `kappa`, but the remaining integrand is

```text
J_n(kappa)=int product_(a<r) g_(a,n)(z_a) d kappa,
g_(a,n)=product_(x in A^(-1){a})
          U^[p_(theta(x))(n)+c_x]f_x.               (1.3)
```

Under (1.2), the two translations inside each `g_(a,n)` are distinct.  An
R-046 joining action translates `z_a` as one coordinate; it does not turn
(1.3) into `U^[q_a(n)]g_a` with fixed `g_a`.  The primary's arity/type
failure is therefore literal.

---

## 2. Partition reduction and the one proved Fubini order

For surjective `theta:O->[r]`, its `r` positive fiber sizes sum to `2r`.
If they are not all two, at least one is one and at least one is at least
three.  The singleton fiber supplies R-507's leaf in the order which
clusters the `theta` axis first.  Mixing below `r` then kills the subsequent
matching row.

This argument does not reverse.  After the matching axis is clustered, the
singleton is one factor inside one moving product in (1.3), not a singleton
joining coordinate.  In this non-all-two sector R-494 removes the looped
sector `P meet Q!=hat 0`; the remaining fully transverse corner is (1.2).

The explicit R-507 incidence chart used by the primary has all
`(A,theta)` pairs distinct, fiber degrees

```text
1, 2,...,2, 3,
```

and a connected incidence graph.  Hence the problem is present even in the
sharp subcorner `P join Q=hat 1`; disconnectedness is not its source.

R-507 Proposition 3.1 gives a sufficient compactness condition on

```text
P_0 V_kappa P_top:
 tensor_(b!=a)L2_0(mu) -> L2_0(mu).                 (2.1)
```

No current theorem derives this compactness from literal graph provenance.

---

## 2.1 The all-two matching split and the two aggregate firewalls

If every `Q`-fiber has size two, both `P` and `Q` are perfect matchings of
the `2r` occurrence vertices.  Exactly one of the following holds.

1. `P=Q`.  Each `P`-pair moves as a whole, so the ordinary `r`-coordinate
   R-046 theorem is type-correct.  This is enough for the swap; any stronger
   deletion available in the physical cochannel is not needed here.
2. `P!=Q` and the matchings share an edge.  The corresponding `P`-pair is
   monochromatic under the nonconstant `theta`, so R-494 Proposition 2.1
   makes the physical top term zero.
3. `P meet Q=hat 0`, equivalently the matchings share no edge.  Their union
   is 2-regular with alternating edge colors and hence is a disjoint union
   of alternating even cycles, each of length at least four.  Moreover
   `P join Q=hat 1` is equivalent to this union being connected, in which
   case it is one alternating cycle through all `2r` vertices.

This is exhaustive: equality, nonempty but non-total edge intersection,
and empty edge intersection partition all pairs of perfect matchings.  The
audit checker independently enumerates the fixed `r=5` matching: among the
945 possible `Q`, there are 1 aligned, 400 shared-edge nonaligned, and 544
transverse.  The transverse cycle types are exactly

```text
(5): 384,                 (2,3): 160.               (2.2)
```

No cycle component may be factored off merely because the matching union
is disconnected: the full-top joining still couples all `r` coordinates.
R-467 is consistent with this.  It fixes one common real bounded centered
payload and proves the transpose identity for an individual labeled graph
only by sending it to the transposed graph.  Equality under the scale swap
is obtained for the **complete unmarked common-payload conjugacy-class
aggregate**, not for an arbitrary labeled or marked summand.

R-499 has a different scope.  It inserts one normalized common quadratic
payload into one physical contractive pair cochannel and applies the global
Hilbert--Schmidt budget to the **complete physical signed depth aggregate
only**, summed over every all-two history at that depth.  It explicitly
does not give a termwise bound, and its depth-asymptotic decay is not the
fixed-depth two-parameter WAP assertion needed here.  Thus neither R-467 nor
R-499 proves `G_PG-cycle-swap` for the arbitrary marked catalogue.

---

## 3. Exact positive parity joining calculation

Let `z_1,...,z_(r-1)` be independent Bernoulli sign sequences and define

```text
z_r(k)=product_(i<r)z_i(k).                         (3.1)
```

This defines a positive probability joining.  It is invariant under the
diagonal Bernoulli shift.  If any one coordinate is omitted, a missing
independent sign one-time-pads (3.1), so every proper marginal is product.

For a finite coordinate set `A`, write

```text
chi_A(z)=product_(k in A)z(k).
```

Conditional on `z_r`, independence across input signs gives

```text
E[product_(i<r)chi_(A_i)(z_i) | z_r]
 =chi_A(z_r),       if A_1=...=A_(r-1)=A,
 =0,                otherwise.                     (3.2)
```

At each time coordinate, a conditional input monomial survives only if it
uses either none or all of the `r-1` input signs.  This proves (3.2).

Take `A={k}`.  The input tensors

```text
v_k=tensor_(i<r)chi_{ {k} }
```

are orthonormal, their images `chi_{ {k} }(z_r)` are orthonormal, and the
conditional operator is isometric on their closed span.  Its full-top
compression is therefore noncompact.

The moving scalar is equally exact:

```text
E[z_r(m) product_(i<r)z_i(n)]
 =product_(i<r)E[z_i(m)z_i(n)]
 =1_(m=n).                                          (3.3)
```

For fixed `m`, (3.3) tends to zero as `n` escapes, and conversely.  Thus its
two iterated limits agree.  The matrix is a coefficient of the regular
representation and is WAP.  It proves noncompactness, not the reverse-HA
failure sought in `G_PG-HA`.

---

## 4. Abstract positive joining versus literal graph origin

Every joining defines a positive unital Markov conditional operator, so
the parity construction has all of the abstract positivity used in the
tempting compactness argument.  It also uses one fixed mixing marginal
system and translates of one fixed coordinate cylinder.

What it lacks is the decisive origin tag.  It is not an ordinary cluster
of measures

```text
(Id,T^(p_1(n)),...,T^(p_(r-1)(n)))_*mu             (4.1)
```

with pairwise-separated powers of its Bernoulli shift.  Bernoulli mixing of
all orders sends every such row to the product joining, whereas (3.1) is
nonproduct.  Diagonal invariance of an abstract joining does not reconstruct
(4.1).

Accordingly Proposition 3 does not show any of the following:

```text
a positive graph-origin half-graph;
failure of G_PG-HA;
failure of G_first-stage-WAP;
or a multiple-mixing counterexample.                (4.2)
```

It precisely blocks replacing "literal separated graph cluster" by
"positive invariant joining" in a proof.

---

## 5. Cylinder expansion and its declared firewall

At frozen depth `d`, finite cylinder/rectangle approximation and finite
polarization give a finite catalogue of forms (1.1) for the selected simple
surrogate.  This does not automatically say that the approximation error
is small after singular same-source graph restriction uniformly over both
cofinal orders.

The primary states this correctly.  Equation (1.4) is exact for the chosen
surrogate, and Proposition 5.1 separately assumes that its declared error
represents both iterated response values.  Thus the conditional handoff does
not use product-space `L2` approximation as if graph pullback were bounded.

Likewise, a finite orbit window of the completed flat is not a fixed bound
on occurrence arity: the flat itself contains the growing finite word-cell
catalogue.  Neither "finite alphabet" nor "fixed cylinder" licenses the
R-046 arity reduction.

---

## 6. Conditional stagewise closure

`G_PG-HA` asks for (1.3) to vanish only when `kappa` has the literal cluster
origin (4.1), only for the fully split surjective non-all-two charts, and
only for the finite catalogue frozen at one depth.  `G_PG-cycle-swap`
separately asks for equality of the two iterated limits in the transverse
all-two matching sector.  These are narrower than compactness of every
positive pure joining.

Assume `G_PG-HA`, `G_PG-cycle-swap`, and the two-order cylinder transfer.
Hoeffding proper faces are lower-order terms.  In the all-two sector R-046
covers `P=Q`, R-494 deletes a shared edge when `P!=Q`, and
`G_PG-cycle-swap` covers the edge-disjoint alternating-cycle sector.  In the
non-all-two sector R-494 removes loops, R-507 kills the `AH`
singleton-leaf order, and `G_PG-HA` kills the reverse `HA` order.  The finite
coefficients can then be summed.  No constant is required uniformly over
later depths.

This proves the first-swap equality at the frozen depth conditionally.  It
does not construct the graph-specific tail theorem, and one successful
swap does not provide the growing collection of later swaps or the release
lemma.  The exact remaining local questions are whether literal provenance
(4.1) forces reverse-HA decay in the non-all-two sector, and whether it
forces the transverse all-two cycle swap.  Abstract positivity alone does
not answer either question.
