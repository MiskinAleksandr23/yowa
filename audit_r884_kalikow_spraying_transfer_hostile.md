# R-887: hostile audit of the R-884 Kalikow spraying transfer attack

## 0. Verdict

**REPAIR REQUIRED / THE LOCAL DOUBLE-BAD UNION BOUND IS CORRECT / THE
CLAIMED SUFFICIENT TRANSFER GATE IS INCOMPLETE / THE OPEN VERDICT SURVIVES.**

R-884 reaches the right theorem-level conclusion: it proves neither `G_2` nor
the universal multiple-mixing implication, and its additive-parity example is
explicitly only a finite information firewall.  The original Kalikow proof
also confirms the report's main diagnosis that rank one supplies much more
than zero entropy.

Two mandatory defects prevent a `PASS`.

1. The quantity `B_h Delta_h` controls exactly one local union bound after one
   scale and one orientation have already been prepared.  It is **not by
   itself the exact sufficient replacement for the rank-one proof**.  Kalikow
   separately proves successor and predecessor estimates and then uses a
   finite compatible nested chain of towers, height separation, generation
   containment, boundary estimates, short-gap control, rung uniformity, and
   pairwise-product estimates.  R-884's gate requires only a castle at each
   scale and does not state any of this compatibility.  It also suppresses the
   graph-row index: the tower scale is fixed first and the graph times are then
   taken sufficiently late, depending on that scale.
2. Zero entropy gives a small **global** catalogue of typical names.  Merely
   intersecting an arbitrary shrinking Rokhlin base with the corresponding
   name cells does not show that most of that base, hence most of the tower,
   carries those names.  The base can concentrate inside the global atypical
   set.  R-884 must either prove a compatible coloured-castle selection lemma
   or, for this negative attack, say **even granting a compatible coloured
   castle**, zero entropy supplies no conditional microreturn estimate.

The clean repair is to downgrade `B_h Delta_h` to an **exact local one-scale
gate**, list the full nested transfer package separately, and preserve the
open status.  No change to the frozen R-884 files is made by this audit.

---

## 1. Frozen boundary and primary sources

The primary manifest
`kalikow_spraying_transfer_attack_r884.sha256` has SHA-256

```text
1cddd1dc107bfc84b2caad763ef084140f871ea3fb7c68ca6b1a6828fe07ddc2.
```

It freezes

```text
c41828be0a73aea660f4a4982ef5ff8a108db75c4a676f0a2dc2585ac9740c6c
  r884_kalikow_spraying_transfer_attack.md

a30b282573c31ce1f74325e341c2370c0bc151f810d7b3796a11c56ac92f9186
  verify_r884_kalikow_spraying_transfer_attack.py
```

and pins the audited R-865, R-877, and R-881 route.  The primary manifest,
`py_compile`, and checker all pass.  The checker verifies only the finite
parity law, a tautological union bound, and required phrases; it cannot test
tower compatibility, conditional-base quantifiers, or the original proof.

This audit compared R-884 directly with:

* S. A. Kalikow, *Twofold mixing implies threefold mixing for rank one
  transformations*, Ergodic Theory Dynam. Systems **4** (1984), 237--259,
  DOI `10.1017/S014338570000242X`, especially Lemmas 5.10, 5.18, 5.26,
  5.37, 5.40, Theorems 1a--1b, and Section 6;
* V. V. Ryzhikov, *Around Kalikow's theorem on multiple mixing*,
  arXiv:`2607.11852` (2026), especially the Blum--Hanson lemma, small-return
  lemma, and the light-block/dust discussion.

Ryzhikov's note gives a useful joining-language synopsis, but its crucial
“heavy blocks generate light blocks” step is schematic.  It cannot certify an
unstated transfer from a one-scale conditional-atom bound to the full nesting
argument.

---

## 2. What the original rank-one proof actually supplies

R-884 correctly identifies repeated tower names, short spacers, a bounded
exceptional catalogue, and microreturn diffuseness.  The original proof makes
the dependencies more precise.

Fix the test sets first as unions of levels of one lower tower.  For every
higher nested tower:

1. every higher level is either contained in or disjoint from each fixed test
   set, and all levels have the same mass;
2. the tower error tends to zero and the normalized mean following gap tends
   to zero, which makes long-gap/unreasonable fibres negligible;
3. after the tower scale `n` is fixed, sufficiently separated graph times make
   the three rung variables pairwise approximately product;
4. Lemma 5.10 supplies the two-reader mixing estimates along current and
   successor generations;
5. Lemmas 5.18 and 5.26 give fewer than `2Q` bad middle-rung choices and fewer
   than `2Q` bad following-gap choices, hence at most `4Q^2` double-bad gap
   values after the appropriate extreme rungs are fixed;
6. Lemma 5.37 uses the rank-one word geometry twice: the same-coordinate rung
   is exactly independent of its following gap, while a remote-coordinate
   rung becomes approximately independent of the pair consisting of that rung
   and gap.  The approximation tolerance is allowed to depend on the already
   fixed tower height;
7. Lemma 5.40 first fixes a lower rung of small positive mass, then lets the
   higher tower scale tend to infinity.  Nestedness turns a prescribed high
   gap into a return of that fixed lower rung, so ordinary mixing yields a
   diffuse unconditional gap law;
8. Theorems 1a and 1b separately turn this bookkeeping into forward and
   backward adjacent-generation estimates.

Thus “unconditional spacer diffuseness” alone is not the rank-one input.  The
conditional estimate used in the double-bad sum is obtained from diffuseness
**plus** exact within-coordinate independence, late cross-coordinate
independence, equal rung masses, and the fixed-scale-then-late-times order.
R-884 gestures at this bookkeeping, but its displayed gate does not retain
its full type.

Ryzhikov's formulation uses the same structural resource in different
language.  His small-return lemma relies on one tower base whose translates
approximate every fixed measurable set.  Positive diffuse dust is then used
to select light fibres, and Blum--Hanson kills their diffuse shift average.
Neither the small-return lemma nor Blum--Hanson follows from entropy-rate
counting.

---

## 3. `B_h Delta_h` is an exact local gate, not the whole transfer

After a scale, an orientation, all admissible rung/colour data, and the set of
double-bad values have been defined, the elementary estimate

```text
P(double bad | fixed data) <= B Delta                       (3.1)
```

is exact.  Here `B` bounds the cardinality of that bad-value set and `Delta`
is the largest atom of the same gap variable under exactly the same
conditioning.  This useful local normal form passes.

The indices and quantifiers suppressed by R-884 matter.  If `r` is the index
of the off-diagonal graph row, the object is of the form

```text
Delta^(+/-)_(h,r)(fixed data).                              (3.2)
```

For a fixed accuracy and test algebra, Kalikow's order is:

```text
choose the finite nested scale chain h_0 << ... << h_g;
then choose one graph row r late enough for every scale and tolerance;
then apply both the successor and predecessor local estimates;
then run the deterministic nesting cover.                                 (3.3)
```

Writing only `Delta_h ->0` hides the triangular-array threshold
`r_0=r_0(h,tolerance)`.  A diagonal with `r=h` need not have any decay even
when every fixed `h` becomes good for all sufficiently late `r`.

More importantly, (3.1) only proves the local conclusion corresponding to
Theorem 1a, and—with a reverse analogue—Theorem 1b.  Section 6 of Kalikow's
proof still needs the following **full nested transfer package**:

* coloured towers/castles compatible across a finite scale chain, so the
  required generations and inter-generation gaps refine in the way used by
  the cover;
* fixed-reader approximation and controlled discarded mass at every scale;
* short normalized gaps and negligible unreasonable fibres;
* uniform/equal-mass rung bookkeeping and pairwise-product estimates after
  the scales are frozen;
* both forward and backward local double-bad releases;
* height separation and the boundary/small-generation estimates used to show
  that the uncovered set contracts at each nesting stage;
* a single sufficiently late graph row satisfying all finitely many scale
  requirements.

Without compatible nesting, local “no two adjacent bad generations” can hold
at every nominal scale while the same half of the ambient interval remains
uncovered forever.  Consequently the frozen implication

```text
B_h Delta_h + tower_error_h ->0
  => product joining                                              (3.4)
```

is not established by its stated hypotheses.  The repair should not attempt
to hide the missing structure inside the undefined word “castle”.  It should
state:

> `G_Kalikow-local-coloured-double-bad` is an exact one-scale release.  If,
> in addition, the full nested transfer package above is available with the
> ordered graph-row quantifiers, then Kalikow's deterministic nesting proves
> the triple limit.

This local gate is still theorem-strength in the general same-one-`T` graph
setting; the audit does not claim it follows from zero entropy.

---

## 4. The zero-entropy name claim needs base-conditioning repair

For a fixed finite partition `P`, zero entropy does give the global statement:
for every `delta>0` and all sufficiently large `h`, there is a family
`W_h` of at most `exp(delta h)` length-`h` names such that

```text
mu{x : P_[0,h)(x) belongs to W_h} >= 1-delta.             (4.1)
```

This follows either from the zero entropy form of Shannon--McMillan--Breiman
or directly by applying Markov's inequality to information after first making
`H(P_[0,h))/h` sufficiently small.

However, (4.1) is global.  If `B_h` is a Rokhlin base with mass of order
`1/h`, a global atypical set of mass `delta` can contain all of `B_h` once
`1/h<delta`.  Hence

```text
mu(typical_h | B_h)=0                                    (4.2)
```

is compatible with (4.1).  Intersecting that arbitrary base with the typical
name cells then discards the whole base, not a negligible fraction of its
tower.  If all name cells are retained, the desired subexponential catalogue
has not been proved.

There may be separate marker/castle constructions that arrange compatibility,
but R-884 neither states nor proves one, and it would also have to coexist
with the finite nested-scale package in Section 3.  For the negative result no
such theorem is needed.  The exact safe wording is:

> Zero entropy supplies a global subexponential typical-name catalogue.
> **Even granting a compatible coloured castle** on which that catalogue
> covers almost all relevant columns, it gives neither a colour-uniform bad
> spacer count nor conditional microreturn diffuseness.

With this repair, R-884's triangular-array objection is correct: ordinary
mixing is uniform over one already fixed finite partition, not over a moving
catalogue of shrinking colour cells chosen simultaneously with the return
scale.

---

## 5. The parity firewall is correct only in its stated weak scope

For independent uniform `A,B in Z/qZ` and `C=A+B`, all three pair marginals
are product and the top character relation is deterministic.  A fixed `q`
gives a constant, hence subexponential, catalogue, and a type selected as a
function of the revealed colours can have conditional atom one.  The primary
checker verifies these finite facts correctly.

The model does not preserve stationarity, mixing, the off-diagonal graph
origin, one-coordinate spacer measurability, or the nested tower chronology.
It therefore cannot refute a theorem using those hypotheses.  R-884 says all
of this explicitly.  It uses the model only to refute the bare formal
inference

```text
subexponential colour count + pairwise product faces
  => conditional diffuseness.                              (5.1)
```

That limited claim passes.  It neither proves that graph chronology cannot
repair the estimate nor gives a counterexample to Rokhlin's problem.

---

## 6. Signed triple quantifiers pass

For an invertible `Z`-action, take any three pairwise-separated signed times,
sort them as `t_(1)<t_(2)<t_(3)`, translate all three by `-t_(1)`, and permute
the three fixed readers accordingly.  The resulting row is

```text
0, M=t_(2)-t_(1), M+N=t_(3)-t_(1),
N=t_(3)-t_(2),                                           (6.1)
```

and pairwise separation is exactly `M,N->infinity`.  Along an arbitrary bad
sequence, one of the six reader permutations is constant on a subsequence.
Conversely every positive-gap row is pairwise separated.  Thus Kalikow's
positive-gap convention and the signed formulation used by the direct route
are equivalent for triples.  R-884 does not lose a quantifier here.

This equivalence is only an order-three statement.  The report correctly
retains the R-881 conclusion that a repaired triple transfer would close
`G_2` only; it would not prove every `G_s`, `s>=3`.

---

## 7. Required repair and exact surviving status

R-884 should be repaired as follows, without changing its negative theorem
status.

1. Replace every claim that `B_h Delta_h+tower_error_h->0` is the exact
   sufficient Kalikow replacement by the local one-scale statement (3.1).
2. Add the graph-row index, state the scale-first/times-late quantifiers, and
   require both forward and backward local releases.
3. List the full nested transfer package separately; only the local gate plus
   that package licenses the Section 6 cover and product conclusion.
4. Replace the arbitrary-base intersection claim by the global typical-name
   lemma (4.1), followed by “even granting a compatible coloured castle”.
5. State explicitly that Kalikow's conditioned gap estimate also uses exact
   rung/gap independence and late cross-coordinate independence.
6. Preserve the parity firewall's finite nonstationary/non-graph scope and the
   signed-triple/all-orders qualifications, which already pass.

After these repairs the honest status is

```text
zero entropy -> global subexponential typical names;                 PROVED

compatible nested coloured castles + ordered local B^(+/-)Delta^(+/-)
  -> Kalikow nesting/product triple limit;                           SUFFICIENT

zero entropy + same-one-T graph origin
  -> that full package;                                              OPEN

G_2 -> every G_s, s>=3;                                              NOT DERIVED
```

Accordingly R-887 accepts the obstruction diagnosis and the final `OPEN`
verdict, but rejects the current “exact sufficient gate” and tower-name
wording until repaired.
