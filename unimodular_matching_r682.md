# R-682 — Unimodular matchings and ends of translated address hypergraphs

## 0. Verdict and strongest exact theorem

This branch does **not** prove that twofold mixing implies mixing of every
finite order.  Its strongest result is an exact Hall/end/intensity
classification which blocks the proposed purely geometric shortcut.

Let `r>=3`, and let an occurrence hypergraph have scalar address vertices in
`Z` and role-labelled `r`-edges.  An `L`-allocation assigns every occurrence
to one of its incident scalar vertices, with at most `L` occurrences assigned
to any vertex.  Write `N(F)` for the scalar vertices incident to a finite edge
set `F`.

### Theorem A (Hall capacity, end evacuation, and stationary dilution)

1. For every countable occurrence hypergraph, an abstract `L`-allocation
   exists exactly when

   \[
      |F|\leq L|N(F)|\quad\hbox{for every finite }F. \tag{0.1}
   \]

   Hence the least abstract load is

   \[
      L_*=
      \left\lceil\sup_{0<|F|<\infty}{|F|\over |N(F)|}\right\rceil . \tag{0.2}
   \]

   Here `L_*=infinity` when the displayed supremum is infinite.

   If `beta(F)` is the cycle rank of the finite bipartite incidence graph and
   `c(F)` its number of components, then

   \[
      |N(F)|=(r-1)|F|+c(F)-\beta(F).                 \tag{0.3}
   \]

2. Every role-labelled one-ended incidence tree has a canonical equivariant
   load-one allocation.  Every role-labelled two-ended incidence tree also
   has one.  Thus one or two ends do not force even a single allocation
   collision.  In an incidence forest one can abstractly assign `r-1`
   distinct scalar vertices to every edge, with all assigned vertices
   globally distinct.

3. Fix `M` finite integer shapes `S_1,...,S_M` and include every translate
   of every shape.  The least allocation load is exactly `M`.  Every
   nontrivial component of the incidence graph has two ends.  For `M=1`,
   the fixed-role map

   \[
       (m,a)\longmapsto a+s_{m,i_m}                 \tag{0.4}
   \]

   is a translation-equivariant bijection from occurrences to scalar
   addresses, even though every address has incidence degree `r` and no
   address is private.  For finite `M`, (0.4) has constant load `M` and is
   optimal.

4. Let a stationary locally finite selection of occurrences of countably
   many shapes have type intensities `lambda_m`.  If it admits a stationary
   equivariant allocation of load at most `L`, then

   \[
       \Lambda:=\sum_m\lambda_m=E\ell_0\leq L,      \tag{0.5}
   \]

   where `ell_0` is the incoming allocation load at address zero.  For the
   tail types `m>=M`,

   \[
   \begin{aligned}
      E\ell_0^{\geq M}&=\Lambda_M:=\sum_{m\geq M}\lambda_m\longrightarrow0,\\
      P(\ell_0^{\geq M}\geq2)&\leq\Lambda_M/2,\\
      P(\ell_0^{\geq M}\geq1,\ \ell_0\geq2)&\leq\Lambda_M.
                                                               \tag{0.6}
   \end{aligned}
   \]

   Conversely, every deterministic shape sequence, including a globally
   Sidon superlacunary one, has an ergodic stationary locally finite
   occurrence selection with every type of positive intensity and an
   equivariant load-one allocation.

Items 1--4 genuinely go beyond the finite private-vertex theorem of R-667
and the interval crossing-load identity of R-678: they classify arbitrary
countable incidence capacity, give intrinsic one/two-end allocations, and
identify the exact stationary tail loss.  They also show why the mechanism
does not close.  An infinite literal bad catalogue with **all** common
translates is not locally finite; a locally finite stationary thinning has
summable type intensity; and end orientation or Hall matching can evacuate
every selected interaction without a collision.

The first unresolved implication is not another matching theorem.  It is an
origin-sensitive **collision-to-proper-role compactness** statement: a
persistent infinite bad row of one fixed `T` and fixed readers would have to
force a bounded-load collision certificate whose nonzero response is a
product of fewer than `r` fixed local readers.  Its exact formulation is in
Section 8.  It is target-sufficient (and, under least-order minimality, is
the missing order descent).  Pure parity, hyperforest laws, and primitive
per-shape compilers show it is false for abstract incidence laws and for one
shape at a time.

All dynamical limits mentioned below are ordinary limits.  Signed and
interlaced tuples are retained, and no moving observable is called fixed.

## 1. Least-failed input and the unavoidable non-local-finiteness

Let `T` be an invertible probability-preserving automorphism which is mixing
of every order below the least failed order `r>=3`.  After centering fixed
bounded readers, passing to an ordinary subsequence, sorting by one fixed
role permutation, and making one common translation, a bad row has

\[
 S_m=\{s_{m,1},\ldots,s_{m,r}\}\subset\mathbb Z,
 \qquad \min S_m=0,                                  \tag{1.1}
\]

\[
 \min_{i\ne j}|s_{m,i}-s_{m,j}|\longrightarrow\infty, \qquad
 c_m:=\int\prod_{i=1}^r U^{s_{m,i}}f_i\,d\mu
       \longrightarrow\rho\ne0.                    \tag{1.2}
\]

The role label travels with the sorting permutation.  Negative original
times have not been discarded: subtracting the minimum is a common orbit
translation, and every statement can be translated back.

For every `a in Z`, invariance gives the identical full-row response

\[
 \int\prod_i U^{a+s_{m,i}}f_i\,d\mu=c_m.            \tag{1.3}
\]

Thus the literal occurrence catalogue supplied without any selection rule
is

\[
 {cal E}_{\rm full}=\{(m,a):m\geq1, a\in\mathbb Z\},
 \qquad e(m,a)=a+S_m.                               \tag{1.4}
\]

For every scalar address `v` and every type `m`, the `r` occurrences

\[
       (m,v-s_{m,1}),\ldots,(m,v-s_{m,r})            \tag{1.5}
\]

are incident to `v`.  Consequently `v` has infinite incidence degree in
(1.4).  This is the first provenance fact: no locally finite unimodular
incidence graph contains the entire literal translated catalogue of an
infinite row.  Local finiteness necessarily introduces a thinning or a
weight.  An independent thinning has no dynamical content, while a
data-dependent thinning must be audited for having already read the
full-row response.

## 2. Capacitated Hall theory and cycle excess

Let `H=(V,E)` be a countable `r`-uniform hypergraph.  Edges are allowed to
carry type and role marks; their `r` incident scalar vertices are distinct.
The following assertion is abstract: it does not yet say that the allocation
is Borel, invariant, unimodular, or measurable from a random graph.

### Theorem 2.1 (countable capacitated Hall theorem)

An incident `L`-allocation exists if and only if (0.1) holds.

#### Proof

Necessity is immediate: the `|F|` selected incidences from `F` land in
`N(F)`, which has total capacity `L|N(F)|`.

For sufficiency, replace every scalar vertex by `L` labelled copies and join
an edge node to all copies of each incident vertex.  The ordinary finite
Hall condition holds on every finite set of edge nodes by (0.1).  Every
finite subsystem therefore has a matching.  Take the product, over edge
nodes, of their finite sets of possible copied neighbors.  It is compact.
The constraints that two edges do not choose the same copied neighbor are
closed cylinder constraints, and every finite family of constraints is
satisfied by a finite Hall matching.  Compactness gives a simultaneous
matching.  Forgetting copy labels gives the required `L`-allocation.  This
also proves (0.2).  \(\square\)

For finite `F`, its incidence graph has `|F|+|N(F)|` nodes and exactly
`r|F|` links.  The Euler cycle-rank identity gives

\[
 \beta(F)=r|F|-|F|-|N(F)|+c(F),                     \tag{2.1}
\]

which rearranges to (0.3).  Therefore a load-one Hall failure requires

\[
      \beta(F)>(r-2)|F|+c(F).                       \tag{2.2}
\]

The existence of cycles is far too weak.  An incidence forest has
`beta(F)=0` and

\[
      |N(F)|=(r-1)|F|+c(F).                         \tag{2.3}
\]

Applying Hall after replacing every edge by `r-1` copies assigns `r-1`
globally distinct incident vertices to every edge.  This is an abstract
matching assertion.  The next section gives an intrinsic measurable choice
in the one- and two-ended cases.

## 3. Ends evacuate hyperforests rather than collide them

### Theorem 3.1 (canonical one/two-end allocations)

Let the bipartite incidence graph be a locally finite tree, with every edge
node of degree `r>=3`, and give the incidences at each edge node distinct
role labels.

1. If the tree has one end, it has an automorphism-equivariant injective map
   from edge nodes to neighboring address nodes.
2. If the tree has two ends, it has such a map without choosing one of the
   two ends.

The maps are Borel functions of the role-labelled tree, so applying them to
a unimodular random rooted incidence tree gives an invariant measurable
load-one allocation.

#### Proof: one end

Removing any node leaves exactly one infinite component; otherwise two
infinite components would determine two different ends.  Call the neighbor
toward that infinite component the parent.  An edge node has one parent and
`r-1` child address neighbors.  Assign it to its least-role child.

If an address vertex `v` is a child of an edge `e`, then `e` is the unique
parent of `v`.  Every other edge adjacent to `v` lies farther from the end
and regards `v` as its parent, so none of them selects `v`.  Thus the map is
injective.

#### Proof: two ends

The tree has a unique bi-infinite trunk joining its two ends.  If an edge
node is off the trunk, it has one neighbor toward the trunk and `r-1`
neighbors away from it; choose the least-role away neighbor.  If an edge
node is on the trunk, precisely two of its neighbors lie on the trunk.  It
therefore has `r-2>=1` off-trunk address neighbors; choose the least-role one.
This explicitly covers the possible concern that a trunk edge has no
off-trunk neighbor: that can occur at arity two, but the least failed order
here has `r>=3`.

Every selected address lies in a finite branch and has the selecting edge as
its unique neighbor toward the trunk.  Other adjacent edge nodes point
toward it and select away from it.  Hence the map is injective.  The unique
infinite component, the trunk, finite branches, and least role can all be
recognized from increasing finite balls, so both constructions are Borel
and intrinsic.  \(\square\)

This conclusion must not be conflated with Theorem 2.1.  Capacitated Hall
gives an unmarked abstract allocation and, on a general random graph, need
not give an invariant measurable one.  Theorem 3.1 is equivariant because
the unique end or unique trunk plus the fixed role labels supplies a
canonical orientation.  Likewise, the allocations in Theorem 4.1 below are
deterministically translation-equivariant.  No general ``Hall implies
factor matching'' assertion is used.

There is also an abstract unimodular sharpness model.  Take finite complete
`(r-1)`-ary hypertrees: each hyperedge joins one parent address to `r-1`
role-labelled children.  Root the finite incidence graph uniformly among all
of its nodes and let the height tend to infinity.  Every local weak limit is
unimodular by the finite mass-transport identity; it is the one-ended canopy
hypertree.  The first-child allocation survives and has load one.  This is
an abstract unimodular incidence law, not a stationary scalar-`Z` law with a
deterministic escaping shape sequence.

## 4. Full translate catalogues have exactly their trivial type load

Normalize finite shapes `S_m` to contain zero.  For `1<=m<=M`, include the
edge node `(m,a)` with scalar neighborhood `a+S_m` for every `a in Z`.

### Theorem 4.1 (finite full-catalogue capacity)

The least allocation load is exactly `M`.  Each nontrivial incidence
component has two ends.  A fixed-role allocation has constant load `M` and
is translation-equivariant.

#### Proof

Choose once and for all a role `i_m` for every type and use (0.4).  For a
fixed type, `a -> a+s_(m,i_m)` is a bijection of `Z`; hence each scalar
address receives exactly one edge of that type and the total load is `M`.

For the lower bound, take every edge with type in `[M]` and anchor in
`[-N,N]`.  There are `M(2N+1)` edges, while their neighbor set lies in an
interval of length `2N+O(1)`.  The ratios in (0.2) tend to `M`, so every
finite-load allocation has load at least `M`.

Let `g` be the gcd of all within-shape differences.  Address vertices in
different residue classes modulo `g` cannot be connected.  Within one
residue class, the finite difference set generates `gZ`, so the address
projection is a Cayley graph of `gZ` up to subdivision by the finitely many
edge-node types.  Adjacency changes the scalar coordinate by a uniformly
bounded amount, and a finite generating word gives the reverse coarse
bound.  Each component is therefore quasi-isometric to `Z` and has two
ends.  \(\square\)

For one type, every address belongs to exactly `r` distinct translates, so
there are no private vertices.  Nevertheless (0.4) is a load-one bijection.
This is the simplest literal two-ended obstruction to the proposed end
mechanism.

For infinitely many full translate types, (1.5) gives infinite degree at
every address.  Thus the alternatives are exact: finitely many full types
have optimal load equal to the number of types; infinitely many full types
leave the locally finite category.

## 5. Stationary mass transport and tail dilution

Let `eta_(m,a)` be a stationary `{0,1}` occurrence field on
`N x Z`, where `(m,a)` denotes `a+S_m`, and assume the address incidence
graph is locally finite almost surely.  Put

\[
 \lambda_m=E\eta_{m,0},\qquad
 D_0=\sum_{m,a,i}\eta_{m,a}1_{\{a+s_{m,i}=0\}}.      \tag{5.1}
\]

Tonelli and stationarity give

\[
       ED_0=r\sum_m\lambda_m,                       \tag{5.2}
\]

possibly with both sides infinite.  Suppose an allocation `Phi` is a
translation-covariant measurable function of the occurrence field and any
allowed independent marks.  Let

\[
 \ell_v=\sum_{m,a}\eta_{m,a}1_{\{\Phi(m,a)=v\}}.    \tag{5.3}
\]

### Theorem 5.1 (address mass transport and tail loss)

If `ell_v<=L` almost surely, then (0.5)--(0.6) hold.  In addition,

\[
 P(\ell_0\geq2)\geq { (\Lambda-1)_+\over L-1}
 \quad(L>1).                                        \tag{5.4}
\]

#### Proof

Every occurrence anchored at `a` sends one unit from `a` to its selected
address.  Stationarity of `Z` gives the mass-transport identity

\[
 E\sum_m\eta_{m,0}=E\ell_0.                         \tag{5.5}
\]

The left side is `sum_m lambda_m` by Tonelli.  Since `ell_0<=L`, this proves
(0.5), in particular summability.  Apply the same transport only to types
`m>=M` to obtain `E ell_0^(>=M)=Lambda_M`.  Summability gives
`Lambda_M -> 0`; Markov's inequality gives the second line of (0.6), and

\[
 1_{\{\ell_0^{\geq M}\geq1,\ell_0\geq2\}}
       \leq\ell_0^{\geq M}
\]

gives the third.  Finally

\[
 \Lambda=E\ell_0
 \leq P(\ell_0\geq1)+(L-1)P(\ell_0\geq2)
 \leq1+(L-1)P(\ell_0\geq2),                        \tag{5.6}
\]

which is (5.4).  \(\square\)

When `Lambda<infinity`, the stationary address-rooted law can be converted
to the usual unimodular rooted bipartite law by choosing an address root
with intensity weight `1/(1+Lambda)` and an occurrence-Palm root with weight
`Lambda/(1+Lambda)`.  Campbell's formula turns (5.5), with arbitrary
nonnegative transports, into the unimodular mass-transport principle.  An
address root alone and a root chosen uniformly from both node types are not
the same rooting; the distinction is important when quoting unimodularity.

Tail dilution is sharp and does not depend on ends.  Choose probabilities
`p_m>0` with `sum_m p_m<=1`, colour every scalar address independently by a
type `m` with probability `p_m` (or leave it empty), and fix one role `i_m`
per type.  A site `v` of colour `m` creates the occurrence

\[
       (m,v-s_{m,i_m}).                              \tag{5.7}
\]

Assign that occurrence back to `v`.  This is an ergodic stationary
translation-equivariant injection.  The incidence degree at a fixed address
has expectation `r sum_m p_m<=r`, hence is finite almost surely.  Every type
has positive intensity, but there are no allocation collisions.  This works
for every deterministic shape family, including the superlacunary family in
Section 6.

Equations (0.6) concern address density, not existence.  A collision of a
very rare late type could still exist and be selected along a sparse
ordinary sequence.  Therefore tail dilution blocks density amplification
and normalized Palm shortcuts; it is not itself an order-descent theorem.

## 6. Superlacunary, Laurent, and certificate stresses

### 6.1 A globally Sidon superlacunary hyperray

Fix `r>=3`.  Take disjoint exponent blocks

\[
 B_m=r2^{m+2},\qquad
 S_m=\{2^{B_m+i}-2^{B_m}:0\leq i<r\}.               \tag{6.1}
\]

Every positive within-shape difference has the unique form

\[
 2^{B_m+i}(2^{j-i}-1),\qquad i<j.                   \tag{6.2}
\]

Its `2`-adic valuation determines `B_m+i`, and its odd part then determines
`j-i`.  Thus no nonzero ordered difference is repeated anywhere in the
family.  Moreover the least gap is `2^(B_m)` and
`diam(S_(m+1))/diam(S_m)->infinity`.

Put `a_1=0` and `a_(m+1)=a_m+diam(S_m)`.  The scalar edges
`a_m+S_m` form a literal one-ended loose hyperray: consecutive edges share
only their common endpoint and all other pairs are disjoint.  Assign every
edge to any fixed interior role.  These selected addresses are private and
distinct.  Hence even global Sidon and superlacunary geometry does not make
one end collide.  This hyperray is a deterministic scalar construction, not
a stationary or unimodular probability rooting.

### 6.2 Laurent cycles need not create Hall pressure

Write

\[
       P_m(u)=\sum_{s\in S_m}u^s\in\mathbb F_2[u,u^{-1}]. \tag{6.3}
\]

The Laurent-domain theorem from R-667 says that no nonempty finite family
of translates of one `S_m` has zero mod-two boundary.  Across two different
shapes there is always the commutator certificate

\[
       P_mP_n+P_nP_m=0.                              \tag{6.4}
\]

For the globally difference-Sidon family (6.1), (6.4) is a particularly
transparent `2r`-edge hypergraph.  The `r` translates of `S_m` by elements
of `S_n` are the row edges, and the `r` translates of `S_n` by elements of
`S_m` are the column edges.  All `r^2` scalar sums are distinct; each belongs
to one row and one column.  The incidence graph is the subdivision of
`K_(r,r)` and has

\[
 |E|=2r,\qquad |N(E)|=r^2,\qquad \beta=(r-1)^2.      \tag{6.5}
\]

Nevertheless it has a load-one allocation.  With cells indexed as
`(row,column)`, assign row `i` to cell `(i,i)` and column `i` to
`(i+1 mod r,i)`; these `2r` cells are distinct
when `r>=3`.  Thus an exact parity cycle and large cycle rank still lie far
below the Hall-overload threshold (2.2).

Likewise, a binomial certificate

\[
       P_mQ_m=1+u^{N_m}                              \tag{6.6}

can have two-point mod-two boundary and arbitrarily growing weight
`|supp Q_m|`.  The Hall neighbor set is the **union** of the translated
edges, not their symmetric difference.  R-667's extreme elimination gives
every finite same-shape certificate a load-one allocation regardless of its
weight.  Certificate growth is therefore an analytic union-bound/soft-bias
problem, not matching overload.

## 7. Pure parity, primitive compilers, and why a collision is not a witness

### Proposition 7.1 (pure-top laws on infinite hyperforests)

Let `H` be a countable `r`-uniform incidence forest and choose
`rho_e in [-1,1]`.  There is a sign law on its scalar vertices for which
every edge has marginal

\[
  2^{-r}\left(1+\rho_e\prod_{v\in e}x_v\right),     \tag{7.1}
\]

and every set of fewer than `r` distinct scalar vertices is fair product.

#### Proof

On a finite connected edge subtree use

\[
  \nu_K(x)=2^{-|V(K)|}\prod_{e\in K}
                  \left(1+\rho_e\prod_{v\in e}x_v\right). \tag{7.2}
\]

It is nonnegative.  An edge added to a connected incidence subtree shares
one address with the old subtree and introduces `r-1` new addresses.
Summing any one of the new signs deletes its nonconstant factor.  Repeated
leaf elimination proves normalization and consistency under connected
subtree exhaustion.  Kolmogorov extension gives the infinite law.
Take independent products over different incidence components and add fair
independent signs at isolated address vertices.

In the Fourier expansion, one selected edge has boundary size `r`.  A
connected family of at least two selected edges has two leaf edges, each
contributing `r-1` degree-one boundary vertices, so its boundary has at least
`2(r-1)>=r` vertices.  Disconnected families only increase the boundary.
There is no finite XOR cycle in a forest, so different edge families have
different boundaries.  No nonconstant Fourier character on fewer than `r`
vertices occurs, and the coefficient at one edge is exactly `rho_e`.
\(\square\)

Applying Proposition 7.1 with constant nonzero `rho` to the one-ended canopy
hypertree from Section 3 gives an abstract unimodular marked law with a
nonzero pure-top interaction at every edge, no proper interaction, and an
equivariant collision-free matching.  It is not asserted to arise from
fixed powers of one scalar automorphism at deterministic integer offsets.

There is also a literal stationary one-shape stress.  For one finite shape

\[
       S=\{0=s_1<\cdots<s_r=D\},\qquad |\rho|<1,    \tag{7.3}
\]

start with a uniform `D`-block and use the transition

\[
 P(X_D=x_D\mid X_0=x_0,\ldots,X_{D-1}=x_{D-1})
 =\frac12\left(1+\rho\prod_{s\in S}x_s\right).      \tag{7.4}
\]

Both endpoint signs occur with positive probability.  The prefix and suffix
`D`-blocks are uniform; every state reaches every target state in exactly
`D` appends; and the all-plus state has a self-loop.  The finite-state chain
is primitive, hence its shift is mixing of every finite order.  Its selected
shape marginal is exactly (7.1), at every common translate.  The complete
translate incidence graph is two-ended and has the fixed-role bijection
(0.4).

This compiler is one literal scalar `T` for one arbitrary shape, but it
changes with `S` through its memory `D`.  It is not one fixed `T` and fixed
reader carrying a persistent infinite escaping row.  It rules out every
claim based only on stationarity, two ends, all translates of one shape,
proper edge marginals, or an invariant matching.

Finally, even a forced collision does not supply the desired correlation.
Rooting type `m` at role `i` writes its top product as

\[
  f_i\cdot G_{m,i},\qquad
  G_{m,i}=\prod_{j\ne i}U^{s_{m,j}-s_{m,i}}f_j.      \tag{7.5}
\]

The reader `G_(m,i)` moves with the whole shape.  If two allocated edges
collide, their root functions multiply, but the two moving remainders retain
up to `2r-2` other scalar sites.  A positive density of collisions gives a
fixed pair of role labels by finite pigeonhole, but gives neither a fixed
remainder nor a nonzero expectation of the product of the two edge
responses.  Pure parity makes every proper-face projection zero; for soft
edge means, their product may cancel.  This is the analytic wall after the
matching problem.

## 8. First unresolved assertion and its strength

The exact mechanism-specific closing assertion can be stated without
concealing the fixed-reader requirement.

### UCP (unimodular collision-to-proper-role compactness; unproved)

From every least-order input (1.1)--(1.2), construct—using a stationary
locally finite occurrence selection, an invariant bounded-load allocation,
and its collision marks—an integer `2<=s<r`, fixed bounded observables
`h_1,...,h_s`, a constant `epsilon>0`, and an ordinary signed row
`u_1(k),...,u_s(k)` such that

\[
 \min_{j\ne l}|u_j(k)-u_l(k)|\longrightarrow\infty \tag{8.1}
\]

and

\[
 \limsup_k\left|
   \int\prod_{j=1}^sU^{u_j(k)}h_j\,d\mu
      -\prod_{j=1}^s\int h_j\,d\mu
              \right|\geq\epsilon.                 \tag{8.2}
\]

The collision construction must supply an exact finite role/offset pattern
for the `h_j`; an edge-Palm reader depending on its escaping type, the whole
`S_m-S_m` bouquet, or an auxiliary root tag does not qualify.

The **first unsupported implication** is the passage from persistent
one-edge responses (1.2) to a collision product with a uniformly nonzero
proper-role projection.  Hall pressure alone is strictly weaker and can be
manufactured merely by putting two complete translate types together.
Sections 3, 5, and 7 show that ends, invariant matchings, collision density,
and pure-top edge laws do not imply the projection in an abstract/random
incidence model.  Whether the cross-scale fact that all edges come from one
fixed `T` and fixed readers forces it is unresolved.

UCP is target-sufficient.  At a least failed order, (8.2) contradicts the
already known order-`s` mixing.  Conversely, asking for UCP for every least
bad row is exactly asking this mechanism to perform the missing order
descent; it is theorem-strength, not a lemma hidden inside Hall or mass
transport.

If UCP were proved, the all-order audit would be ordinary and finite at each
stage: choose the least failed `r`, center fixed witnesses, sort one signed
bad row on an ordinary subsequence, apply UCP, contradict lower-order mixing,
and expand indicators back from their centered parts.  Repeating over finite
`r` gives all finite orders.  No Cesaro, density-one, random-root, or
ultrafilter limit may replace (8.1)--(8.2).

## 9. Provenance and quantifier audit

1. **Arbitrary signed rows.**  Only one finite sorting permutation and one
   common translation are used.  Role labels follow the permutation.  Every
   incidence and allocation identity is translation invariant.
2. **Fixed observables.**  The `f_i` in (1.2) are fixed.  The moving
   remainder (7.5), a Palm type, a selected edge, or a boundary of growing
   span is not renamed as a fixed observable.
3. **Ordinary limits.**  The only dynamical limit assumed is the ordinary
   subsequence in (1.2).  Stationary expectations in Section 5 are exact
   identities, not substitutes for ordinary mixing convergence.
4. **Abstract matching versus invariant matching.**  Theorem 2.1 proves only
   existence.  Theorems 3.1 and 4.1 give explicit equivariant rules.  No
   unproved measurable-Hall theorem is invoked.
5. **Abstract unimodular versus scalar `Z`.**  The canopy hyperforest is an
   abstract unimodular sharpness law.  The full translate and iid-colour
   constructions use literal deterministic integer shapes.  Neither is a
   persistent bad row of one fixed mixing `T`.
6. **Literal fixed-`T` catalogue.**  All translates of every bad shape are
   licensed by invariance but have infinite degree across infinitely many
   types.  A locally finite thinning is extra structure.  The primitive
   compiler is literal for one shape but its process and memory change with
   the shape.
7. **All finite arities.**  The end allocation uses `r>=3`; the two-ended
   trunk has `r-2` off-trunk choices.  Constants are not claimed uniform in
   `r`.  UCP would be applied separately at each least failed finite order.

## 10. Novelty and overlap ledger

| Earlier entry | Exact overlap | What is new or deliberately not claimed here |
|---|---|---|
| R-144 | Circuit/end charges, one/two-end audits, and a one-ended parity hyperforest adversary already occur in the cyclic-Markov branch. | No novelty is claimed for end charges or the abstract adversary.  R-682 adds the capacitated Hall/cycle-rank classification, canonical role-labelled end allocations, full-translate capacity, and stationary tail-intensity theorem. |
| R-638 | Integer incidence potentials, Sidon wedges/triangles, Laurent two-endpoint certificates, controlled-load hard parity, and the bounded-load proper-boundary frontier. | UCP is the same theorem-strength analytic frontier, not renamed as new.  R-682 determines exactly what infinite matching and end structure can and cannot add before that frontier. |
| R-650 | Priority/Palm mass transport, bounded-load terminal routing, multi-shape normalization loss, and the difference-bouquet wall. | Section 5 is an unweighted occurrence-intensity theorem for arbitrary stationary selections; no novelty is claimed for Palm bouquet deletion or priority Gram bounds. |
| R-667 | Finite extreme private vertices, same-shape Laurent-domain injectivity, parity leaf laws, and finite one-`T` catalogues. | R-682 treats countable Hall capacity and intrinsic infinite one/two-end matching.  The `K_(r,r)` commutator example separates exact cross-shape XOR cycles from Hall overload. |
| R-678 | Ordered-line divergence/current/load, collision-anchor limits, scalar Laurent-unit filters, parity, and the primitive one-shape compiler. | The compiler is reused only as a stress.  R-682 replaces line-crossing load by general hypergraph Hall capacity and proves that the complete translate graph is two-ended with exact type load. |
| R-671/R-672 | Physical cyclic certificates, quotient weights, and escaping certificate complexity. | R-682 proves only that symmetric-difference boundary weight and Hall neighbor load are different quantities; it claims no certificate-tightness theorem. |
| R-266/R-620 | Finite Markov completions and the infinite fixed-reader coherence wall. | The per-shape compiler is not promoted to a persistent process.  Cross-scale one-`T` coherence remains the essential missing input. |

## 11. Proof audit and executable ledger

The proof dependencies have been checked line by line as follows.

* Theorem 2.1 uses finite left neighborhoods and compactness only; local
  finiteness on the address side is not smuggled into Hall, and no
  equivariance conclusion is attached to it.
* Formula (0.3) counts all `r|F|` incidence links and includes the component
  correction.  The forest `r-1`-fold assignment applies Hall to edge copies.
* Theorem 3.1 treats trunk and off-trunk edge nodes separately.  The
  off-trunk choice at a trunk edge exists exactly because `r>=3`; injectivity
  is proved from the unique parent of the selected address.
* Theorem 4.1 has an explicit load-`M` allocation and an independent Følner
  lower bound.  Its two-end claim uses only finitely many bounded
  displacement generators.
* Theorem 5.1 uses nonnegative mass transport, so Tonelli is valid before
  summability is known.  Bounded incoming load then forces summability.
  Tail collision bounds are only density bounds and are not used to deny
  sparse collisions.
* Proposition 7.1 uses connected subtree consistency before Kolmogorov
  extension.  Incidence acyclicity supplies both leaf elimination and the
  absence of duplicate Fourier boundaries.
* The Markov compiler assumes `|rho|<1`, includes both endpoints of the
  shape, and changes with the shape.  It is never called an infinite-row
  counterexample.
* UCP explicitly outputs fixed readers, fewer than `r` roles, arbitrary
  signed separation, and an ordinary nonproduct limit.  It is labelled
  unproved and target-sufficient.

The companion `verify_r682_unimodular_matching.py` checks, with exact integer
or rational arithmetic:

* exhaustive capacitated Hall versus brute allocation on all small ternary
  hypergraphs in the declared range, and the cycle-rank identity;
* the `r-1`-fold forest allocation;
* loose two-ended chains, full-translate fixed-role bijections, and exact
  finite-catalogue type load;
* the explicit global-Sidon superlacunary sequence and scalar hyperray;
* the cross-shape `K_(r,r)` Laurent cycle, its cycle rank, and its load-one
  matching;
* a two-endpoint binomial certificate whose Hall load remains one;
* pure-top soft parity and all proper moments on a branching hyperforest;
* stationary intensity, incidence, tail-load, and collision inequalities;
* the primitive arbitrary-shape Markov compiler; and
* negative/interlaced role sorting by a common translation.

It passes direct execution and `python3 -m py_compile`.  Its SHA-256 is

```text
39dd12d1de3ea1461390064299744e1b220a63f0a656f3ba6a78865e6f3ad301
```

The frozen input hashes used for the overlap audit are

```text
R-667  c7f0c76e78b7319b61335ac787f17db683f59d4a516e186884379488b49916d6
R-678  42d38b9ad91a0ee134a05f9c56e2910a3f2928e08d377b3f7a6f9ed3305a4e06
R-638  3243ce123e4accd8588d4760a71969e9bff9e1205ae35738b4dcb1074fe46fdd
R-650  8276fe11e4da98d469caf807ffc4d603b95cbb60a86ad23ec5b73f1c87b593f5
```

The report's own SHA-256 is supplied in the handoff after file freeze; a
file cannot contain its own ordinary SHA-256 without changing it.
