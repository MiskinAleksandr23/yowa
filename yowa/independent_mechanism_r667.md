# R-667: junction-tree gluing, scalar translate leaves, and boundary holonomy

## 0. Scope and verdict

Fix a finite integer `r>=3`.  This note tests a mechanism which is separate
from stability polynomials, Boolean influence/Shapley decompositions,
replica likelihoods and inducing, tensor rematching norms, toric table
minors, and finite regenerative presentations.  The operation is
Vorob'ev/junction-tree gluing of compatible context laws, followed by exact
leaf elimination in the special incidence hypergraphs made by translates
of one finite subset of `Z`.

There are two origin-sensitive facts.

1. A bad arbitrary signed row of one fixed automorphism can be packed,
   without Cartesian replication, into any fixed number of contexts sharing
   one rerooted scalar site.  All other scalar addresses can be made jointly
   separated.  The limiting context law has the original bad joining on
   every branch and product marginals on every set of at most `r-1` distinct
   scalar sites.

2. Every finite family of distinct integer translates of one finite shape
   has an extreme private vertex.  Repeated extreme deletion makes every
   finite scalar translate **parity-factor** catalogue leaf-eliminable, even
   when its Berge incidence graph contains cycles.  This is not a general
   arbitrary-edge-law gluing assertion.  Equivalently, distinct monomial
   multiples of one nonzero Laurent polynomial are linearly independent over
   `F_2`.

For distinct translates of **one fixed finite shape**, the first genuinely
cyclic parity compatibility datum is therefore an infinite boundary datum.
Finite XOR-cycles made from different shapes do exist and are treated in
Section 6.  A bi-infinite one-shape recurrence can cancel all interior
vertices, but its finite truncations leave boundary readers whose number and
span depend on the moving row.  Qualitative lower-order mixing does not
control those moving boundaries.  Thus the mechanism gives a new exact
finite-catalogue obstruction and a precise infinite frontier, but no order
descent for an unrestricted mixing automorphism.

All limits below are ordinary limits.  The transformation, the arity, and
the readers remain fixed.  Negative times are never discarded.

## 1. Least-failed rows and fixed readers

Let `T` be an invertible probability-preserving automorphism of the standard
probability space `(X,B,mu)`.  Assume that `T` is mixing of every order below
`r`, and let

```text
n(m)=(n_(m,0),...,n_(m,r-1)),
min_(i!=j)|n_(m,i)-n_(m,j)| -> infinity.              (1.1)
```

Suppose this row fails order `r`.  After fixing measurable sets, passing to
a subsequence, and translating by the zeroth time, put

```text
p_i(m)=n_(m,i)-n_(m,0),       p_0(m)=0.              (1.2)
```

The graph joinings

```text
lambda_m=(Id,T^(p_1(m)),...,T^(p_(r-1)(m)))_*mu      (1.3)
```

have a joining subsequence converging to `lambda`.  Every proper coordinate
marginal of `lambda` is the corresponding product measure, while `lambda`
is not product.  Equivalently, there are fixed bounded readers
`f_0,...,f_(r-1)` such that

```text
int product_i f_i(x_i) dlambda
 != product_i int f_i dmu.                            (1.4)
```

Approximation by a fixed countable generating algebra licenses the same
statement with fixed indicator readers.  No reader depends on `m`.

The rerooting is signed: (1.1) gives

```text
|p_i(m)|->infinity,
|p_i(m)-p_j(m)|->infinity       for i,j>0, i!=j.      (1.5)
```

No ordering, positivity, or rate is assumed.

## 2. A same-one-T rooted-star packing lemma

### Theorem 2.1 (triangular packing at one scalar root)

For every fixed integer `M>=1` there are integer indices

```text
m_(k,a),       k>=1, 1<=a<=M,                         (2.1)
```

with `m_(k,a)->infinity` for every `a`, such that the finite set of nonroot
addresses

```text
P_k={p_i(m_(k,a)):1<=i<r, 1<=a<=M}                   (2.2)
```

has no repetitions and satisfies

```text
min( min_(q in P_k)|q|,
     min_(q!=q' in P_k)|q-q'| ) >= k.                (2.3)
```

After a further subsequence in `k`, the one-source graph laws

```text
Gamma_(M,k)=
 (x,(T^(p_i(m_(k,a)))x)_(1<=i<r,1<=a<=M))_*mu       (2.4)
```

converge to a law `Gamma_M` on `X^(1+M(r-1))` with the following properties.

* For every branch `a`, its marginal on the common root and the `r-1`
  coordinates of branch `a` is exactly `lambda`.
* Every marginal of `Gamma_M` on at most `r-1` distinct displayed scalar
  coordinates is the corresponding product measure.

These statements hold for arbitrary signed rows and ordinary `k->infinity`.

#### Proof

Fix `k`.  Choose `m_(k,1)>=k` so far along (1.5) that its nonroot addresses
are mutually at distance at least `k` and at distance at least `k` from zero.
Suppose branches `<a` have been chosen and let `F` be their finite address
set.  For each fixed `q in F` and each `i>0`, (1.5) gives

```text
|p_i(m)-q| >= |p_i(m)|-|q| -> infinity.              (2.5)
```

Choose `m_(k,a)` larger than all earlier indices and so far along that its
addresses obey the within-row separation and are at distance at least `k`
from `F union {0}`.  This finite induction proves (2.3); it uses two indices
`k,a`, not one fixed bad-row index.

Compactness of the finite self-joining space gives a convergent subsequence
of (2.4).  Since each `m_(k,a)->infinity` along the already selected joining
subsequence, every branch marginal tends to `lambda`.  Any choice of at most
`r-1` displayed scalar coordinates has pairwise-separated physical times by
(2.3), except that the common root is displayed only once.  Mixing of that
known lower order gives its product marginal.  This uses the original fixed
`T` and the original fixed coordinate readers throughout.  QED.

Theorem 2.1 is genuine graph-origin information, stronger than merely being
handed one abstract proper-product joining.  It does not say that different
branches are conditionally independent over the root; their union has more
than `r-1` scalar coordinates, outside the available mixing orders.

## 3. Junction trees and exact compatible extensions

Let `H=(V,E)` be a finite hypergraph with distinct `r`-element edges.  A
**join tree** is a tree `J` on `E` with the running-intersection property:
for every vertex `v`, the set `{e:v in e}` induces a connected subtree of
`J`.  If `e` is a leaf with neighbor `f`, then

```text
e setminus f != empty,                                (3.1)
```

because the edges are distinct and have the same size.  Moreover, every
vertex of `e setminus f` occurs in no other edge: otherwise the path from
`e` to that other edge would pass through `f`, contradicting that the vertex
is absent from `f`.  This is the licensed leaf-integration variable.

### Proposition 3.1 (Vorob'ev/junction-tree compiler)

Give each vertex `v` a standard probability space `(K_v,mu_v)`.  For every
edge `e`, let `lambda_e` be a probability law on `K_e`.  Suppose adjacent
edge laws have identical marginals on their separator `e intersect f`.
Then there is a probability law `nu_J` on `K_V` with every edge marginal
equal to `lambda_e`.  It is unique among laws for which the two components
of `J setminus {(e,f)}` are conditionally independent over every separator.

#### Proof

Root `J` at an edge `e_0`.  For a nonroot edge `e`, let

```text
S_e=e intersect parent(e),       R_e=e setminus S_e. (3.2)
```

Disintegrate `lambda_e` over its separator marginal as a kernel
`kappa_e(x_(S_e),dx_(R_e))`.  First sample the root with law `lambda_(e_0)`;
then, moving away from the root, sample each fresh block `R_e` using
`kappa_e`.  The running-intersection property says that a fresh block has
not appeared earlier.  Induction from the root proves every edge marginal.
The same disintegrations prove the stated conditional independences and
their uniqueness.  All assertions are modulo the completed separator laws,
so changing a kernel on a separator-null set changes no compiled law.  QED.

Apply this to the rooted star of Theorem 2.1.  Disintegrate

```text
lambda(dx_0,dy)=mu(dx_0) kappa(x_0,dy),
Gamma_M^JT(dx_0,dy_1...dy_M)
 =mu(dx_0) product_(a=1)^M kappa(x_0,dy_a).           (3.3)
```

Every branch marginal is `lambda`.  In addition, every marginal on at most
`r-1` scalar coordinates is product.  Indeed, if the root is included then
at most `r-2` remote coordinates are selected, and every corresponding
conditional marginal of `kappa(x_0,.)` is the fixed product marginal because
the associated marginal of `lambda` is product.  If the root is absent,
either all `r-1` selected coordinates lie in one branch, where the remote
marginal of `lambda` is product, or every branch contributes a proper remote
subset and the same conditional argument applies.

Thus all finite rooted-star constraints proved from one `T` are compatible
with an arbitrary proper-product `lambda`.  Proving that the actual
`Gamma_M` equals (3.3) would be an additional conditional-independence
theorem, not a consequence of lower-order mixing; even (3.3) itself does not
force `lambda` to be product.

## 4. Exact soft-parity join-tree laws

For a finite vertex set `V`, write

```text
chi_A(x)=product_(v in A)x_v,       x in {-1,+1}^V.  (4.1)
```

Let `H=(V,E)` be a finite distinct `r`-uniform join tree and choose
`rho_e in [-1,1]`.  Define

```text
nu_H(x)=2^(-|V|) product_(e in E)(1+rho_e chi_e(x)). (4.2)
```

### Proposition 4.1 (positive edge-law compiler)

The function (4.2) is nonnegative, sums to one, and for every `e in E` its
edge marginal is

```text
(nu_H)_e(x_e)=2^(-r)(1+rho_e chi_e(x_e)).             (4.3)
```

Consequently every proper face of every edge is fair product and its top
edge moment is exactly `rho_e`.

#### Proof

Positivity follows factor by factor from `|rho_e|<=1`.  Expand the product in
(4.2).  For any nonempty selected edge set, take the minimal subtree of `J`
spanning it.  A leaf of that spanning subtree is a selected edge.  A vertex
of the leaf outside the next edge on the spanning path occurs in no other
selected edge, by running intersection, so summing it kills the term.  (For
a singleton selected set, use any vertex of its edge.)  Only the empty term
normalizes the law.

For the marginal on a target edge `e_0`, eliminate a leaf different from
`e_0` and its private variable, repeating until only `e_0` remains.  Each
elimination replaces its factor by one.  The surviving factor is exactly
`1+rho_(e_0)chi_(e_0)`, proving (4.3).  QED.

For a **linear** join forest, meaning distinct edges meet in at most one
vertex, (4.2) is globally `(r-1)`-wise independent.  A nonempty product of
one edge character has support `r`.  A product of at least two selected
edge characters has two leaves, each contributing at least `r-1` private
vertices, so its symmetric-difference support has size at least
`2(r-1)>=r`.  Hence no nonconstant Fourier character supported on fewer
than `r` vertices occurs.  Rooted stars are the principal example.

Large overlaps are different: if two `r`-edges overlap in `s` vertices,
then (4.2) has petal moment

```text
E chi_(e triangle f)=rho_e rho_f,
|e triangle f|=2(r-s).                                (4.4)
```

When `2(r-s)<r`, (4.4) is already a lower-order witness.  This is recorded
only as the boundary of the present low-width gluing mechanism; invoking a
conditional minor to manufacture the needed overlap would return to the
separate toric-overlap family.

## 5. Scalar translates have finite extreme leaves

The join-tree hypothesis is sufficient but not necessary for leaf
integration.  Integer translates have a stronger one-dimensional
elimination order.

### Theorem 5.1 (finite scalar-translate leaf theorem)

Let `S` be a nonempty finite subset of `Z`, let

```text
a_1<...<a_M,
E_j=S+a_j.                                             (5.1)
```

Then `max(S)+a_M` belongs only to `E_M`, and `min(S)+a_1` belongs only to
`E_1`.  Repeating this observation after deletion gives an extreme private
vertex at every stage.  For a prescribed target `E_j`, eliminate all edges
above it in decreasing translation order using their private maxima and all
edges below it in increasing order using their private minima.

Therefore, for arbitrary `rho_j in [-1,1]`,

```text
nu_(S,A)(x)=2^(-|union_j E_j|)
             product_(j=1)^M(1+rho_j chi_(E_j)(x))    (5.2)
```

is a probability law and has exact edge marginal

```text
(nu_(S,A))_(E_j)=2^(-|S|)(1+rho_j chi_(E_j)).         (5.3)
```

This remains true even if the translate hypergraph contains a Berge cycle.

#### Proof

If `max(S)+a_M=s+a_j` with `s in S` and `j<M`, then
`s=max(S)+(a_M-a_j)>max(S)`, impossible.  The private-minimum statement is
the reverse inequality.  Expanding (5.2), summation over the current private
vertex kills every term containing its edge factor.  Descending elimination
proves normalization; elimination toward a target from both extremes proves
(5.3).  Positivity is factorwise.  QED.

There is an equivalent algebraic statement.  Put

```text
P_S(u)=sum_(s in S)u^s in F_2[u,u^(-1)].              (5.4)
```

For a finite subset `F` of translations,

```text
triangle_(a in F)(S+a)=empty
 iff P_S(u) sum_(a in F)u^a=0.                        (5.5)
```

The Laurent polynomial ring over `F_2` is an integral domain.  Hence no
nonempty finite family of distinct translates has zero symmetric difference.
In particular, a visible finite XOR-cycle cannot be extracted from one
moving scalar shape merely by drawing a Berge cycle in its incidence graph.

More precisely, the Fourier expansion of (5.2) is collision-free:

```text
E_(nu_(S,A)) chi_B = product_(a in F)rho_a
 if B=triangle_(a in F)(S+a) for one F subset A,
 =0 otherwise.                                         (5.6)
```

Thus (5.2) is `(r-1)`-wise independent, for `|S|=r`, exactly when

```text
|triangle_(a in F)(S+a)|>=r
for every nonempty F subset A with product_(a in F)rho_a !=0. (5.7)
```

If every `rho_a` is nonzero, this is every nonempty `F`.  Zero parameters
delete their factors and must not be used to infer a boundary obstruction.

The extreme-leaf theorem alone does not imply (5.7).  For example,
`S={0,1,2}` and `A={0,1}` have symmetric difference `{0,3}`; (5.6) gives a
two-site moment `rho_0 rho_1`.  A lower-order mixing audit must therefore
track boundary weight as well as normalization and edge compatibility.

### Proposition 5.2 (actual finite translate catalogues from one T)

Return to the least-failed row (1.2).  Fix once and for all a finite set of
integer translations `A={a_1,...,a_M}`.  For every role put

```text
Z_(i,m)=(T^(p_i(m)+a_j)x)_(1<=j<=M).                  (5.8)
```

After a subsequence, the joint laws of `(Z_(i,m))_(i<r)` converge.  Every
proper role-cluster marginal is the product of the fixed within-role window
law `(T^(a_j)x)_j`, and for every `j` the diagonal marginal

```text
(T^(p_i(m)+a_j)x)_(i<r)                               (5.9)
```

converges to the original `lambda`.

Indeed, the cluster anchors `p_i(m)` are pairwise separated while the
offset window `A` and all its readers are fixed, so each proper cluster law
has the lower-order mixing limit.  A common translation by `a_j` leaves the
full graph law in (5.9) unchanged by invariance of `mu`.  This is the exact
finite scalar-translate catalogue licensed by one fixed `T`; it neither
asserts that the cluster coordinates inside one role are independent nor
identifies the full cluster limit with the Riesz law (5.2).

For distinct **fixed** translations in `A`, the scalar edge sets
`{p_i(m)+a:i<r}` are in fact disjoint for all large `m`: an overlap between
translations `a!=b` would give the bounded internal difference
`p_i(m)-p_j(m)=b-a`, contrary to (1.5) unless `i=j`, which would force
`a=b`.  A nontrivial overlap catalogue must therefore use translations
`a=a(m)` depending on the row, typically an internal difference of the
shape.  Those moving offsets are not one fixed role-window reader.  Theorem
5.1 remains valid stage by stage, but it gives no license to pass the moving
elimination variables through ordinary mixing.

## 6. The first cyclic datum lives at an infinite boundary

Normalize `min S=0`, write `D=max S`, and assume `D>0`.  A bi-infinite
selector `q=(q_a)_(a in Z)` cancels every scalar vertex modulo two precisely
when

```text
sum_(s in S)q_(v-s)=0 mod 2       for every v in Z.    (6.1)
```

Unlike the finite Laurent-polynomial equation, (6.1) has nonzero periodic
solutions.  The coefficient of `q_(v-D)` and of `q_v` is one, so the
length-`D` state recurrence is invertible in both time directions.  It is a
permutation of the finite state space `F_2^D`, fixes zero, and every nonzero
state belongs to a periodic orbit.  Hence there is a nonzero solution of
period at most `2^D-1`.  If `|S|` is even, the constant selector `q_a=1` is
already a period-one solution.

On a finite cyclic quotient of a period `L`, write `I` for the incidence
matrix from translated edges to scalar vertices.  Hard parity assignments

```text
chi_(S+a)=sigma_a,       sigma_a in {-1,+1},          (6.2)
```

obey the exact compatibility condition

```text
product_(a:q_a=1)sigma_a=1
for every q in ker_(F_2) I.                           (6.3)
```

It is also sufficient: after writing signs as bits, (6.2) is the linear
system `I^T x=b`, and (6.3) says exactly that `b` is orthogonal to
`ker I`, hence lies in `im I^T`.

For a minimal four-context parity cycle, take any connected `r`-regular
multigraph on context vertices `{1,2,3,4}`.  Make one scalar vertex for each
multiedge and let context `j` contain the `r` multiedges incident to `j`.
Every scalar vertex lies in exactly two contexts, so the symmetric difference
of the four `r`-sets is empty.  Connectedness makes this dependence minimal.
Such a multigraph exists for every `r>=3`: use `K_4` when `r=3`; add equal
multiplicities on a four-cycle for larger odd `r`, and use equal
multiplicities on a four-cycle for even `r`.

For this four-context cycle, (6.3) is simply
`sigma_1 sigma_2 sigma_3 sigma_4=1`; connectedness also makes this the only
independent compatibility equation.  It can obstruct a prescribed hard
sign pattern, but four equal positive hard signs satisfy it, so the cycle is
not by itself a contradiction to a rerooted positive endpoint.

This finite cycle is a valid abstract compatibility stress, but by (5.5) it
cannot be a family of distinct translates of one finite integer shape.  It
can occur in a finite catalogue of different shapes, so it does not by
itself distinguish a mixing system from an arbitrary finite symbolic
compiler.

Truncate a periodic solution of (6.1) to an interval of translations.  All
interior scalar vertices cancel; the remaining symmetric difference lies
in the two endpoint strips of width at most `D`.  Multiplying hard relations
therefore yields an exact boundary identity.  For a moving bad shape
`S=S_m`, however, `D=D_m` and the boundary readers both move and may grow.
For soft correlations, expectations of many edge parities do not equal the
product of their individual biases.  Replacing either fact by a fixed
bounded-reader ordinary limit is the unresolved infinite-boundary
compatibility theorem; it is not supplied by twofold mixing or by finite
leaf elimination.

This cancellation is an uncoloured same-reader parity calculation: the
variable attached to a scalar vertex must be literally the same sign in
every incident context.  General role-specific readers do not cancel merely
because their scalar times coincide.  The arbitrary-reader conclusions of
this note are Theorem 2.1 and Proposition 5.2; Section 6 is a sharply scoped
hard-parity stress, not a reduction of every least-order defect.

## 7. Primitive finite one-T stress

Every finite catalogue of translation-inequivalent signed shapes is
realizable by fixed readers in one Bernoulli shift, with a nonzero exact top
coefficient at each listed shape.  This prevents finite incidence algebra
from being mistaken for persistent-row provenance.

Let the catalogue be

```text
q^a=(q_(a,0),...,q_(a,r-1)),       1<=a<=M,          (7.1)
```

with pairwise distinct entries in each tuple, and assume their rooted shapes
`q_(a,i)-q_(a,r-1)` are distinct.  On a
Bernoulli shift take independent Rademacher lanes `xi_(a,i,t)`,
`1<=a<=M`, `0<=i<r-1`, `t in Z`.  Define lane readers

```text
g_(i,a)(x)=xi_(a,i,-q_(a,i)),                 i<r-1,
g_(r-1,a)(x)=product_(i<r-1)xi_(a,i,-q_(a,r-1)),     (7.2)
f_i=M^(-1/2) sum_(a=1)^M g_(i,a).                    (7.3)
```

With the shift convention making evaluation at time `q` add `q` to the
lane coordinate, expansion and independence give

```text
E product_(i<r) f_i(T^(q_(a,i))x)=M^(-r/2)           (7.4)
```

for every catalogued shape.  A nonzero term requires all roles to choose
the same lane `a` and all `r-1` latent coordinates to match; rooted-shape
inequivalence excludes every other lane.  Every proper role product has
expectation zero because one latent coordinate from the last-role product
is unmatched.  The system is one fixed Bernoulli automorphism, hence mixing
of all orders, and the readers are fixed bounded functions.  The example is
finite: adding infinitely many shapes with a uniform nonzero coefficient
would violate the fixed `L2` budget in (7.3).

The construction handles negative and interlaced times without change.
It realizes the four-context **scalar-time incidence catalogue** above after
its vertices are given generic distinct integer labels and the four incident
`r`-tuples are put in the catalogue.  Such labels can be chosen inductively,
avoiding the finitely many affine equalities which would make two already
formed finite sets translates.  Thus the four rooted shapes can be made
translation-inequivalent; they are not a family of translates of one shape,
exactly as Theorem 5.1 requires.  The compiler uses role-coloured readers
`f_i`; if one scalar time occupies different roles in two contexts, it need
not carry the same sign.  Hence this stress does **not** realize the
uncoloured hard constraints (6.2) or their cocycle (6.3).  It shows instead
that finite scalar-time incidence plus nonzero top moments is benign until
literal same-reader identifications are proved.

## 8. Quantifier and provenance audit

The conclusions proved here have the following exact scope.

1. Theorem 2.1 starts from one fixed `T`, one least-failed order `r`, one
   ordinary graph-joining subsequence, and fixed readers.  Its two-index
   selection `m_(k,a)` gives arbitrary signed cross-address separation.
2. Proposition 3.1 is an abstract standard-Borel compiler.  It proves
   compatibility, not that the actual one-source limit is Markov on the join
   tree.
3. Propositions 4.1 and 5.1 are finite exact probability identities.
   They neither take a density-one limit nor replace ordinary convergence by
   Cesaro convergence.
4. The finite scalar-translate theorem applies separately to every moving
   shape `S_m`; its private vertices and elimination order may depend on
   `m`.  It supplies no fixed observable after `m->infinity`.
5. The cyclic condition (6.3) concerns hard parity assignments.  A soft
   nonzero edge expectation is not a hard constraint and cannot be
   multiplied as though the edge variables were independent.
6. The Bernoulli stress is a primitive all-orders-mixing one-`T` realization
   of every fixed finite catalogue.  It does not realize one persistent
   infinite bad row with a coefficient bounded away from zero.
7. Every statement is valid for each finite `r>=3`.  No constant is claimed
   uniform in `r`, and no induction from one selected `r` to all orders is
   asserted.

The remaining possible junction-tree route would have to turn the
stage-dependent periodic recurrence (6.1) into a fixed finite boundary
reader with a nonzero ordinary correlation, or prove an equivalent
origin-sensitive tightness statement for those boundaries.  The finite
leaf and cyclic calculations do not do this.  Consequently this branch does
not prove or disprove unrestricted multiple mixing.

## 9. Verification ledger

The companion `verify_r667_independent_mechanism.py` checks, using exact
rational arithmetic and symbolic `F_2` supports:

* join-tree positivity, normalization, and every edge marginal;
* global `(r-1)`-wise independence for linear stars and loose chains;
* the translate extreme-leaf order and collision-free Fourier map;
* elimination toward every possible target translate from both extremes;
* the low-boundary example `S={0,1,2}`, `A={0,1}`;
* periodic nonzero solutions of (6.1) for shapes of both parities;
* the four-context minimal XOR-cycle construction for sample arities
  `3<=r<=9`, together with its exact hard-sign compatibility set;
* failure of that cycle to be distinct translates of one integer shape;
* the fixed-reader Bernoulli finite-catalogue identity (7.4), including
  negative times and vanishing of every proper role moment.

The checker is a finite algebra audit only.  The same-one-T compactness and
ordinary convergence statements are proved in Theorem 2.1.
