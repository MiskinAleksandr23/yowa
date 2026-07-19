# Independent audit of R-682 — unimodular matchings and ends

## 0. Verdict

The Hall, end, full-translate, stationary-intensity, and superlacunary
claims in `unimodular_matching_r682.md` survive independent audit after one
local correction.  The correction does not change any theorem: in the
`K_{r,r}` example, cells are now explicitly indexed as `(row,column)`, and
column `i` is assigned to `((i+1) mod r,i)`.  This removes an ambiguity under
which the displayed cell need not have belonged to column `i`.

No target promotion is licensed.  None of the proved allocation statements
turns a collision, or the absence of one, into a nonzero correlation of a
fixed proper subset of the readers.  The proposed UCP statement remains
unproved and target-strength.

The audited input hashes after the correction are

```text
42965865a31ff8983b40e59cc9026c66feb134ebcdc9041583ae02d0613d459e  unimodular_matching_r682.md
39dd12d1de3ea1461390064299744e1b220a63f0a656f3ba6a78865e6f3ad301  verify_r682_unimodular_matching.py
6d76850546cbae274ff5f99e6cf322d130533a560a9440094e864d4b4d897c2b  verify_audit_r682_unimodular_matching.py
```

Both executable ledgers pass under direct execution and byte compilation.

## 1. Countable capacitated Hall theorem

Let the edge nodes be countable and let every edge node have its stated
finite set of `r` incident address vertices.  Replacing every address vertex
by `L` labelled copies converts an `L`-allocation into an ordinary matching
of all edge nodes.  For a finite edge set `F`, its copied neighborhood has
size `L|N(F)|`; hence the stated inequality is exactly finite Hall.

For sufficiency, take the product of the finite copied-neighbor sets of all
edge nodes.  A constraint saying that two named edge nodes choose different
copied vertices is clopen.  Any finite collection of these constraints
mentions only finitely many edge nodes and is satisfied by finite Hall.
Compactness therefore gives one choice satisfying all pairwise constraints.
This argument requires finite left degree, which is present because the
hyperedges are finite; it requires neither local finiteness on the address
side nor an equivariant measurable matching.  The report keeps those scopes
separate.

Taking the ceiling of the supremal finite Hall ratio is exact: an integer
`L` is feasible precisely when it dominates every such ratio.  If the edge
set is empty, the harmless convention `sup(empty)=0` gives load zero; all
uses in R-682 have nonempty edge sets.

Repeated hyperedges do not break the result.  They remain distinct edge
nodes in the bipartite incidence graph.  The independent checker exhausts
all multisets of up to five ternary edges on four address vertices and
compares the Hall formula with a separate backtracking allocator.

## 2. Cycle rank and the forest copy matching

For finite `F`, the incidence graph has

```text
nodes = |F|+|N(F)|,    links = r|F|.
```

Thus its first Betti number is

```text
beta(F)=r|F|-|F|-|N(F)|+c(F),
```

including the component correction and including repeated edge nodes.
Rearrangement gives the displayed formula and gives the strict overload
threshold exactly: `|F|>|N(F)|` is equivalent to

```text
beta(F)>(r-2)|F|+c(F).
```

For an incidence forest, let `J` be any finite set of the `r-1` formal
copies of the edge nodes and let `F` be its edge support.  Then

```text
|J| <= (r-1)|F| < (r-1)|F|+c(F)=|N(F)|=|N(J)|.
```

Finite Hall therefore holds for the copied countable system.  The countable
Hall theorem yields `r-1` distinct incident addresses for every edge, with
all choices globally distinct.  The independent checker verifies this on a
branched ternary forest, in addition to exhausting the cycle formula.

## 3. One-ended and two-ended allocations

The end constructions use local finiteness in an essential and correctly
stated way.

In a locally finite one-ended infinite tree, deleting any node leaves
exactly one infinite component.  There cannot be two because their rays
would define two ends; there cannot be zero because finitely many finite
components together with the deleted finite-degree node would make the
tree finite.  Hence every edge node has one parent address toward the end
and `r-1` child addresses.  Selecting the least-role child is defined
without a root.  If edge `e` selects address `v`, then `e` is the unique
neighbor of `v` toward the end.  Every other edge incident to `v` has `v` as
its parent and selects away from it.  The allocation is injective.

In a locally finite two-ended tree, the union of all bi-infinite paths is a
unique bi-infinite trunk.  Every component outside the trunk is finite: an
infinite one would contain a ray by local finiteness and create a third end.
An off-trunk edge has one address neighbor toward the trunk and `r-1`
neighbors away.  A trunk edge has exactly two trunk address neighbors and
`r-2` off-trunk neighbors.  At `r=3`, the latter set has exactly one member,
so the construction still works in the sharp case.  Every selected address
has the selecting edge as its unique neighbor toward the trunk, which proves
injectivity without orienting the two ends.

The measurability claim is also correctly scoped.  In the standard Borel
space of locally finite marked trees, the assertion that the component of
`T\{x}` through a named neighbor contains a ray is Borel: it is the
intersection over `n` of the finite-ball events that a simple path of length
`n` exists there.  The unique-end parent and the two-end trunk (nodes with
two infinite complementary components) are consequently Borel.  Taking the
least of finitely many role labels remains Borel and is preserved by every
label-preserving automorphism.  Applying this factor to a unimodular law
therefore produces a measurable equivariant allocation.  No general
``abstract Hall implies factor Hall'' principle is being assumed.

The independent checker builds separate branched models for the one-ended
rule and the two-ended arity-three rule.  In each, it verifies incidence,
the prescribed direction/trunk classification, and global injectivity.

## 4. Finite full-translate catalogues

For every type `m`, the map

```text
(m,a) -> a+s_{m,i_m}
```

is a bijection from anchors to addresses.  The union over `M` types
therefore has exactly constant incoming load `M`.  Conversely, the
`M(2N+1)` occurrences anchored in `[-N,N]` have all their neighbors in an
interval containing `2N+O(1)` integers.  Their Hall ratios tend to `M`, so
no integer load below `M` is possible.  Negative offsets and repeated shape
types do not change either argument.

Let `g` be the gcd of all within-shape differences.  Every incidence edge
stays inside one address residue class modulo `g`.  Conversely, those
differences generate `gZ`, so within a residue class any two addresses are
joined by a uniformly bounded concatenation for each generator word.  The
address projection is the Cayley graph of `gZ` for a finite generating set,
and inserting the finitely many occurrence-node types is a bounded
subdivision.  Hence each component is quasi-isometric to `Z` and has exactly
two ends.

The independent checker uses three shapes with negative as well as positive
offsets and global difference gcd two.  On a cyclic quotient it finds
exactly the two predicted components and constant type load three.  Its
finite-window Hall ratios approach three.  It also verifies that `K` full
types give degree exactly `rK` at every address.  Thus taking all translates
of infinitely many types really does leave the locally finite category; it
is not merely a large finite-degree effect.

## 5. Stationary mass transport and tail dilution

For a translation-covariant allocation, let an occurrence anchored at `a`
send one unit from `a` to its selected address.  Nonnegativity permits
Tonelli before any intensity is known.  Translation invariance gives

```text
E sum_m eta_(m,0) = E ell_0
```

as an identity of extended nonnegative quantities.  If `ell_0<=L`, the
right side is finite, proving `sum_m lambda_m=E ell_0<=L`.  Restricting the
same transport to `m>=M` gives the tail equality.  The two tail probability
bounds are simply the pointwise inequalities

```text
1_{ell_tail>=2} <= ell_tail/2,
1_{ell_tail>=1, ell_total>=2} <= ell_tail.
```

For `0<=ell_0<=L`,

```text
ell_0 <= 1_{ell_0>=1}+(L-1)1_{ell_0>=2},
```

and averaging gives the stated collision lower bound.  The audit checker
exhausts these inequalities for all short load words at caps two through
five; this catches both event-inclusion and denominator directions.

The converse colouring construction is valid.  Give each address one iid
colour `m` with probability `p_m`, with a possible empty colour, and create
the occurrence whose fixed-role address is that site.  The allocation back
to the coloured site has load at most one and is a translation-equivariant
factor.  At a fixed address the incidence degree has expectation
`r sum_m p_m<infinity`, hence is finite almost surely.  Countability of the
address set then gives local finiteness simultaneously everywhere.  The iid
source is ergodic and every type with `p_m>0` has positive intensity.  No
arithmetic property of the shapes is used, so the construction does include
the superlacunary sequence.

The report correctly warns that density dilution does not exclude a sparse
ordinary sequence of late-type collisions.  No density-one or Palm limit is
substituted for the required ordinary correlation limit.

## 6. Superlacunary and Laurent stresses

For

```text
S_m={2^(B_m+i)-2^B_m : 0<=i<r},
```

every positive within-shape difference is

```text
2^(B_m+i)(2^(j-i)-1),  i<j.
```

Its two-adic valuation determines `B_m+i`.  The exponent blocks are
disjoint, and the odd factor then determines `j-i`, so no positive
within-shape difference repeats anywhere in the family.  Consecutive
placement at the preceding diameter makes only adjacent edges meet, at one
endpoint.  Selecting a fixed interior role gives private, mutually distinct
targets.  The independent checker verifies this for arities three, four,
and five.

For two distinct such shapes, equality of two scalar sums would give an
equality of positive within-shape differences, unless both indices agree.
Thus the `r^2` grid cells are distinct.  The row/column incidence graph is
the subdivision of `K_{r,r}` and has cycle rank `(r-1)^2`, while the corrected
allocation

```text
row i    -> (i,i),
column i -> ((i+1) mod r,i)
```

uses `2r` distinct incident cells for every `r>=3`.  This is an explicit
counterexample to any proposed implication from a Laurent XOR cycle, or
from positive cycle rank alone, to Hall overload.

## 7. Adversarial boundary checks

The following attempted counterexamples do not refute the audited theorems,
but fix their exact hypotheses.

1. An infinite-degree star defeats the finite-ball argument that some
   complementary component is infinite, but Theorem 3.1 assumes local
   finiteness.  It does not defeat countable Hall, which does not assume
   address-side local finiteness.
2. A reflected two-ended trunk would make an orientation of the two ends
   noncanonical.  The R-682 rule never orients them; it selects an off-trunk
   incidence.  Arity three supplies exactly one such incidence at a trunk
   edge.
3. Duplicate full-translate shapes create many short incidence cycles, but
   the fixed-role map still has load exactly the number of labelled types.
   The Hall theorem treats occurrences, not distinct scalar neighborhoods.
4. A countably infinite full catalogue has infinite degree and hence cannot
   be fed into the locally finite end theorem.  Stationary thinning restores
   local finiteness only by making the type intensities summable; the iid
   colouring construction shows that this can preserve every type while
   eliminating all allocation collisions.
5. A load collision by itself does not fix the moving remainder
   `G_(m,i)`.  Neither the Hall proof nor mass transport produces a bounded
   proper-role reader, and the pure-top hyperforest law makes every proper
   projection vanish.  Therefore UCP is not a corollary of any audited
   statement.

## 8. Executable audit

Run from `/root/math/rokhlin`:

```text
python3 verify_r682_unimodular_matching.py
python3 verify_audit_r682_unimodular_matching.py
python3 -m py_compile verify_r682_unimodular_matching.py
python3 -m py_compile verify_audit_r682_unimodular_matching.py
```

The independent ledger checks repeated-edge Hall capacity, cycle rank,
`r-1` forest copies, one/two-ended arity-three allocations, gcd components
and finite-catalogue load, infinite-degree growth, superlacunary uniqueness,
the corrected `K_{r,r}` matching, the loose hyperray, and all pointwise
stationary tail/collision inequalities.  It supplies finite falsification
tests only; the countable compactness and Borel end arguments are proved
above.
