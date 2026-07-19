# R-465: the positive replica/reroot tree operad and its first cyclic boundary

## 0. Scope and exact outcome

Let `r=s+1>=3`, put `I={0,...,s}`, and let

```text
p(m)=(p_0(m),...,p_s(m)),
min_(i!=j)|p_i(m)-p_j(m)| -> infinity.               (0.1)
```

After a common translation one may take `p_0(m)=0`.  Suppose the graph
laws of one transformation converge,

```text
(T^(p_i(m))x)_(i in I) _* mu -> lambda,              (0.2)
```

where `lambda` is a proper-product joining:

```text
(pi_J)_*lambda=mu^J       for every J proper subset I. (0.3)
```

The question in this note is deliberately narrower than an additive or
Latin return question.  Starting from one copy of `lambda`, use only the
following positive operations, finitely many times:

1. disintegrate one copy of `lambda` over any one of its roles;
2. conditionally independently attach that copy at one already present
   physical cell;
3. change the distinguished role by Bayesian rerooting;
4. choose a new, sufficiently late row index for every new attachment.

No signed inverse of a probability kernel and no negative-probability map
is allowed.  The exact conclusions are:

1. Every such finite circuit is an oriented `r`-uniform hypertree.  It has
   a canonical positive probability law obtained by successive conditional
   kernels of `lambda`.
2. The entire hypertree law is an ordinary ordered limit of powers of the
   same `T`.  If an edge is attached at time `tau` in role `j`, its role
   `i` is placed literally at

   ```text
   tau+p_i(n)-p_j(n).                                (0.4)
   ```

   The row indices can be diagonally chosen so that all distinct final
   vertex times are pairwise separated.
3. Every new proper subarm is independent of the whole previously built
   tree.  In particular, every two distinct vertices of the final tree
   have law `mu tensor mu`.  Consequently no finite tree circuit can force
   equality of a nontrivial common factor at two distinct physical cells.
4. This remains a no-go even for the maximally symmetric binary hard
   secret kernel

   ```text
   lambda_r=Haar{x in F_2^r:sum_i x_i=0}.            (0.5)
   ```

   For this kernel all roles are parastrophic.  On every finite hypertree,
   the recursively glued law is exactly Haar measure on the simultaneous
   edge-parity equations.  The dual code has minimum distance at least
   `r`, so it has no two-vertex return relation.
5. A cyclic mechanism first appears only when one later row is required to
   meet the existing complex at two old cells, or when the same row scale
   is reused at several anchors so that two path sums coincide.  The
   literal one-`T` example is the commuting sum-grid diamond

   ```text
   tau+q_i(m)+r_j(n)
     =(tau+q_i(m))+r_j(n)
     =(tau+r_j(n))+q_i(m).                           (0.6)
   ```

   This is not a fresh conditional-replica attachment.  A cycle is
   necessary for a parity endpoint relation, but is not sufficient: the
   tensor parity grids `W^(tensor d)` satisfy all axis-line parity laws and
   all literal interchange identities while every set of fewer than `r`
   cells is still product.

Thus the shape-free positive tree operad is completely exhausted.  It
cannot supply the return required by the product-base contradiction in
R-455.  A successful route must use genuinely cyclic same-source data, not
another finite schedule of fresh conditional replicas or parastrophes.

---

## 1. All rerooted row kernels

For `j in I`, let `kappa^[j]` be a regular conditional distribution in

```text
lambda(dx_I)=mu(dx_j) kappa_x^[j](dx_(I\{j})).       (1.1)
```

The physical row rerooted at role `j` is

```text
G_m^[j](x)
 =(T^(p_i(m)-p_j(m))x)_(i in I),                    (1.2)
```

where its `j`th coordinate is `x`.  Invariance of `mu` gives

```text
(G_m^[j])_*mu -> lambda                              (1.3)
```

with the original role labels retained.  Indeed, writing
`x=T^(p_j(m))y` turns (1.2) into the row in (0.2).

For a product rectangle `h=product_(i!=j)h_i`, set

```text
Q_m^[j]h(x)
 =product_(i!=j)h_i(T^(p_i(m)-p_j(m))x),

Q^[j]h(x)
 =int product_(i!=j)h_i(y_i) kappa_x^[j](dy).        (1.4)
```

Then (1.3) is precisely the weak convergence

```text
int f Q_m^[j]h dmu -> int f Q^[j]h dmu              (1.5)
```

for every bounded measurable `f` and every rectangle `h`, first on a
countable determining algebra and then for all bounded tests by the usual
monotone-class argument.  Only this weak, fixed-test statement will be
used below.

### Lemma 1.1 (conditional privacy of a proper subarm)

For every `j in I` and every

```text
J proper subset of I\{j},                           (1.6)
```

the `J`-marginal of `kappa_x^[j]` equals `mu^J` for `mu`-almost every
`x`:

```text
(pi_J)_*kappa_x^[j]=mu^J.                            (1.7)
```

#### Proof

The marginal of `lambda` on `{j} union J` is product because that set omits
at least one role.  Disintegrating this product marginal over role `j`
gives (1.7), first on a countable determining class.  Standardness supplies
one common conull set.  QED.

Notice the strict word `proper` in (1.6).  The complete arm of `r-1`
coordinates may carry all of the dependence on its anchor.  Every smaller
piece is conditionally invisible.

---

## 2. The finite positive replica/reroot operad

### Definition 2.1 (oriented attachment schedule)

Start with one root vertex `o`.  At step `ell`, choose

```text
a_ell in V_(ell-1),             j_ell in I.          (2.1)
```

Add one hyperedge `e_ell` by identifying its role `j_ell` with the old
vertex `a_ell` and introducing `r-1` new vertices

```text
v_(ell,i),                 i in I\{j_ell}.           (2.2)
```

Different steps introduce disjoint new vertex sets.  Several edges may be
attached at the same old vertex.  Rerooting means only changing `j_ell` or
the distinguished role of an already present edge; it does not identify
two previously distinct vertices.

The resulting incidence complex is an `r`-uniform Berge hypertree: every
new edge meets the preceding complex in exactly one vertex.

### Definition 2.2 (canonical tree law)

Give `X_o` law `mu`.  At step `ell`, conditional on all variables already
constructed, sample the new vector by

```text
Law((X_(v_(ell,i)))_(i!=j_ell) | F_(ell-1))
 =kappa_(X_(a_ell))^[j_ell].                         (2.3)
```

Write `P_H` for the resulting law on `X^V`.  Formula (2.3) is an ordinary
probability kernel.  Conditional replicas at one anchor are obtained by
using the product of several copies of (2.3).  Every ordering of independent
branches gives the same law, by Fubini.

This is the maximal finite law generated by positive conditional
replication and Bayesian rerooting alone.  A rule which selects `j_ell` as
a function of the sampled values is not a fixed off-diagonal time
configuration and is not included.

### Theorem 2.3 (old-complex privacy)

At attachment step `ell`, let `N_ell` be its `r-1` new vertices.  For every
proper `J subset N_ell`,

```text
Law(X_J | F_(ell-1))=mu^J                 a.s.       (2.4)
```

Consequently:

```text
Law(X_u,X_v)=mu tensor mu          for all u!=v.     (2.5)
```

More generally, any proper subarm of the new edge is independent of the
entire old complex, not merely of its anchor.

#### Proof

Equation (2.4) follows immediately from (2.3) and Lemma 1.1.  If `u` is
old and `v` is new, take `J={v}` in (2.4): for bounded `f,g`,

```text
E[f(X_u)g(X_v)]
 =E[f(X_u) E(g(X_v)|F_(ell-1))]
 =E f(X_u) int g dmu.                                (2.6)
```

Thus a new vertex is independent of every old variable.  Two vertices
introduced by the same edge have product law by the proper two-role
marginal of `lambda`; vertices introduced at different steps are covered
by (2.6), using the later step.  The root has law `mu`, and every new
vertex does as well.  This proves (2.5).  QED.

### Corollary 2.4 (no single-cell hard-secret return on a tree)

Let `d:X->Z` be any nontrivial standard probability factor.  There is a
finite-valued nonconstant quotient `b o d:X->A`; write its distribution as
`pi`.  For all distinct tree vertices `u,v`,

```text
P_H(bd(X_u)=bd(X_v))=sum_(a in A)pi(a)^2<1.          (2.7)
```

Hence no identity obtained solely from the supports of the edge laws and
the tree operations can force

```text
d(X_u)=d(X_v)                                        (2.8)
```

at distinct vertices.

#### Proof

Apply `(bd) tensor (bd)` to (2.5).  If (2.8) were a logical consequence of
the edge constraints, it would hold `P_H`-almost surely, contradicting
(2.7).  QED.

Suppose in particular that one oriented row has a hard common factor

```text
d(X_0)=H(X_1,...,X_s)                 lambda-a.s.    (2.9)
```

The complete remote arm of an edge can reproduce the anchor secret.  But
Theorem 2.3 says that no proper part of that arm, and especially no one
fresh physical cell, carries the secret.  A subsequent physical row can
be anchored only at a cell, not at the derived value `H` unless a new
origin identity first realizes that value at a cell.  Rerooting (1.1) is a
Bayesian change of conditioning role; it does not assert
`d(X_i)=d(X_j)`.

This is the exact obstruction to a shape-free tree return.  If an
additional cyclic construction did produce an approximate equality of
two finite quotients at physical times with escaping gap, twofold mixing
would make the left side of (2.7) tend to its strict product value.  If the
construction instead transported a moving return to the product decoder
`H`, the product-base moving-return theorem of R-455 gives the same
contradiction in `L2(mu^s)`.

---

## 3. Literal one-`T` realization and the complete time ledger

The abstract law `P_H` above is not merely a formal gluing.  Every fixed
finite oriented tree is licensed by the original row sequence.

### Theorem 3.1 (ordinary same-`T` diagonal for every finite tree)

Fix a finite oriented schedule with edges `e_1,...,e_L` in topological
order.  There are row indices `n_ell(M)` and integer times
`tau_v(M)`, `v in V`, such that

```text
tau_o(M)=0,                                           (3.1)

tau_(v_(ell,i))(M)
 =tau_(a_ell)(M)+p_i(n_ell(M))-p_(j_ell)(n_ell(M))   (3.2)
```

for `i!=j_ell`, and

```text
min_(u!=v)|tau_u(M)-tau_v(M)| -> infinity.           (3.3)
```

Moreover,

```text
(T^(tau_v(M))x)_(v in V) _*mu -> P_H.                (3.4)
```

Negative row entries and negative intermediate times require no separate
case; all separation statements use absolute differences.

#### Proof

First fix all indices used before step `ell`.  Then the old physical times,
including `tau_(a_ell)`, are fixed.  For a rectangle test, collect every
old-cell factor into one bounded function `F(x)`.  The integral added at
step `ell` has the form

```text
int F(x) product_(i!=j_ell)
 h_i(T^(tau_(a_ell)+p_i(n)-p_(j_ell)(n))x) dmu(x).
                                                               (3.5)
```

After `z=T^(tau_(a_ell))x`, this is

```text
int F(T^(-tau_(a_ell))z) Q_n^[j_ell]h(z) dmu(z),     (3.6)
```

which converges by (1.5) to the conditional-kernel gluing in (2.3).
Iterating over the finite topological order gives the nested ordinary
limit `P_H` on a countable determining rectangle algebra.  A standard
finite diagonal through these nested limits gives indices `n_ell(M)` for
which the first `M` determining tests are within `1/M` of `P_H`.

At the selection of `n_ell(M)`, all earlier times form a finite fixed set.
In addition to the finitely many test inequalities, impose

```text
|p_i(n)-p_(j_ell)(n)|>M,

|tau_(a_ell)+p_i(n)-p_(j_ell)(n)-tau_u|>M           (3.7)
```

for every `i!=j_ell` and every earlier vertex `u`, and impose separation
greater than `M` between two new vertices.  These conditions are possible:
every nonzero row difference in (0.1) escapes, and subtracting any one of
finitely many fixed integers does not change that fact.  Later choices use
the enlarged finite support.  Therefore every new edge meets the preceding
physical support only at its designated anchor and all other gaps exceed
`M`.  This proves (3.3), while the determining diagonal proves (3.4).
QED.

### Corollary 3.2 (path-sum formula with orientations retained)

If the path from the root to `v` traverses edges `e_1,...,e_k`, and on edge
`e_a` it leaves anchor role `j_a` through role `i_a`, then

```text
tau_v(M)
 =sum_(a=1)^k
   [p_(i_a)(n_(e_a)(M))-p_(j_a)(n_(e_a)(M))].        (3.8)
```

Thus a parastrophe changes the ordered pair `(j_a,i_a)` in the literal
signed row difference; it is not erased by notation.  Formula (3.8) also
shows that a common translation of all times and arbitrary signs of the
row entries cause no difficulty.

### Proposition 3.3 (why the ordered operad cannot close a cycle)

In the construction of Theorem 3.1, a new edge never contains two old
physical vertices, and two different root-to-vertex paths never identify
their terminal physical cells.  Hence the incidence complex has no Berge
cycle.

#### Proof

The inequalities (3.7) separate every nonanchor cell of the new edge from
the entire preceding support.  A repeated terminal cell would violate the
same inequality at the later of its two creation steps.  Attaching one
edge along exactly one old vertex preserves acyclicity inductively.  QED.

The conclusion is not a generic-position convention hiding useful data.
It is exactly the quantifier order which licenses conditional independence:
freeze the old finite graph, then send the new row index to infinity.  A
collision imposed simultaneously across two still-moving row indices is a
different, common-scale operation.

---

## 4. A maximally hard positive stress: parity on every hypertree

The pair-product theorem was general.  The following model additionally
shows that all parastrophes, deterministic complementary recovery, and
every positive tree identity can coexist without a return.

Let `G=F_2`, let `mu` be uniform on `G`, and let

```text
lambda_r=Haar C_e,
C_e={x in G^I:sum_(i in I)x_i=0}.                    (4.1)
```

Every proper marginal is uniform product.  Every coordinate is determined
by the other `r-1`, and every role permutation is an automorphism.  Thus
this is a hard secret-sharing kernel in every orientation, not merely in
one preferred anchor role.

For a finite `r`-uniform Berge forest `H=(V,E)`, define

```text
C_H={x in G^V:sum_(v in e)x_v=0 for every e in E}.   (4.2)
```

### Proposition 4.1 (recursive gluing equals one positive Haar law)

The canonical tree law of Definition 2.2 for `lambda_r` is exactly Haar
measure on `C_H`.  It is independent of the order in which branches are
attached and is covariant under every edge parastrophe.

#### Proof

Conditioned on the anchor bit of a new edge, its other `r-1` bits are
uniform on the affine parity hyperplane, which has `2^(r-2)` points.  The
new equation is linearly independent of all old equations because it
contains a new vertex absent from every old row.  Therefore each recursive
step multiplies the number of solutions by exactly `2^(r-2)` and gives
equal mass to every extension.  Induction yields uniform measure on (4.2).
Coordinate permutations preserve (4.1), and Fubini identifies all branch
orders.  QED.

All maps here are probability kernels or coordinate permutations.  Solving
the parity equation for a chosen role is a deterministic parastrophe on
the other `r-1` roles, but no signed linear combination of probability
measures is used.

### Theorem 4.2 (dual distance of a parity hypertree)

Let `A_H` be the edge-vertex incidence matrix of a nonempty `r`-uniform
Berge forest.  Every nonzero word in the row space of `A_H` has Hamming
weight at least `r`.  More precisely, if a selected connected subforest
has `k` edges, the mod-two sum of those edge rows has at least

```text
k(r-2)+2                                             (4.3)
```

nonzero vertices.

#### Proof

A connected Berge tree with `k` edges has

```text
|V|=1+k(r-1).                                       (4.4)
```

Let `n_j` be the number of its vertices of degree `j`.  Since the sum of
degrees is `kr`,

```text
sum_(j>=1)(j-1)n_j=kr-|V|=k-1.                      (4.5)
```

Hence the number of vertices of degree at least two is at most `k-1`.
There are therefore at least

```text
|V|-(k-1)=k(r-2)+2                                  (4.6)
```

degree-one vertices.  Every degree-one vertex survives in the mod-two sum
of the selected edge rows.  This proves (4.3) on each selected connected
component.  A general nonzero edge selection is a disjoint union of such
components, whose supports add.  Its weight is therefore at least the
one-edge value `r`.  QED.

### Corollary 4.3 (all subcritical cell marginals are product)

Under Haar measure on `C_H`, every set of fewer than `r` vertices consists
of iid fair bits.  In particular, no marginalization of hidden tree
vertices can create a relation on two retained vertices.

#### Proof

For a linear code `C`, its projection to a coordinate set `S` is onto iff
the dual code `C^perp` contains no nonzero word supported in `S`.  Here
`C_H^perp` is the row space of `A_H`, and Theorem 4.2 excludes such a word
when `|S|<r`.  Haar measure pushes forward to Haar measure on the full
space `G^S`.  Marginalization is precisely that pushforward.  QED.

One may take iid copies of this entire tree assignment over `t in Z` and
shift the time coordinate.  Every vertex is then a Bernoulli process,
every edge has the hard parity joining coordinatewise, the diagonal action
is Bernoulli, and every positive tree identity holds at every time.  This
process-valued lift is an abstract stress for the tree axioms; it is not
claimed to be an off-diagonal joining of powers of one vertex process.

---

## 5. The first cyclic operation in the one-`T` geometry

### 5.1 Two equivalent ways a cycle first enters

A finite attachment complex ceases to be a tree exactly when one of the
following first occurs.

1. A new row edge is constrained to contain at least two vertices already
   present in the complex.
2. Two distinct path sums in (3.8) are constrained to be the same integer,
   so two nominally fresh vertices are one physical orbit cell.

Both conditions are excluded by (3.7).  They can occur when row scales are
synchronized instead of sent to infinity one fresh edge at a time.

For example, choose anchor roles `a,b` and put

```text
q_i(m)=p_i(m)-p_a(m),
r_j(n)=p_j(n)-p_b(n).                                (5.1)
```

The physical sum grid has cells

```text
tau_(i,j)=tau+q_i(m)+r_j(n).                         (5.2)
```

Integer addition gives the pointwise diamond identity

```text
(tau+q_i(m))+r_j(n)
  =(tau+r_j(n))+q_i(m).                              (5.3)
```

Thus the same `n`-row is used at every `q_i(m)` anchor and the same
`m`-row at every `r_j(n)` anchor.  Parallel branches reconnect.  This is
literal one-`T` information, but it is not conditional-iid replication:
the nonshared arms are coupled because some of their cells are identical.

For the parity kernel, a two-vertex equality is a dual word
`e_u+e_v`.  Theorem 4.2 proves that no forest of edge constraints has such
a boundary.  Therefore some cyclic selected edge subcomplex is necessary.
For `r=3`, two triples sharing two vertices already suffice:

```text
{a,b,c}+{a,b,d}={c,d}              over F_2.         (5.4)
```

For general `r`, two `r`-edges sharing `r-1` vertices give the analogous
binomial boundary.  A generic Berge cycle need not have boundary two, so
cyclicity is necessary, not sufficient.

### 5.2 Even all finite interchange grids need not return a cell

Let

```text
V_0=F_2^r,
epsilon(x)=sum_(i=1)^r x_i,
W=ker epsilon.                                       (5.5)
```

Identify `V_0^(tensor d)` with arrays on `[r]^d`, and let `K_d=W^(tensor
d)`.  Equivalently, `K_d` is the space of arrays having even parity on
every coordinate-axis line.

### Proposition 5.1 (tensor parity grid stress)

Haar measure on `K_d` has the following properties.

1. Every axis line has law `lambda_r`.
2. Every axis permutation, every independent permutation of the `r` role
   labels, and every path-interchange identity is literal.
3. Every set of fewer than `r` cells is iid fair.  In particular no two
   distinct cells are equal almost surely.

#### Proof

The all-even-line characterization follows by choosing
`e in V_0` with `epsilon(e)=1` and decomposing

```text
V_0=W direct_sum F_2 e.                              (5.6)
```

Under (5.6), the intersection of the kernels of contraction by `epsilon`
in every tensor coordinate is exactly the single summand
`W^(tensor d)`.  Restriction to one axis line is a
surjective linear map `K_d->W`, so Haar measure pushes forward to the
uniform parity law.

For completeness, let `S` be a set of `k<r` cells and fix one target cell
`z in S`.  Assign each other `y in S\{z}` to one tensor coordinate in
which `y` differs from `z`.  In each tensor factor choose `w in W` which
is `1` at the coordinate of `z` and `0` at all coordinates assigned to
that factor.  At most `k<r` coordinate values are prescribed, and the
projection of `W` to any at most `r-1` coordinates is onto.  The tensor
product of these `w`'s is therefore `1` at `z` and `0` at every other
cell of `S`.  Summing such point selectors proves that

```text
K_d -> F_2^S                                          (5.7)
```

is onto.  Its Haar pushforward is uniform, proving item 3.  Item 2 holds
because all cells belong to one actual array and the defining contraction
conditions are symmetric.  QED.

The tensor grid is not asserted to be the limit of powers of one mixing
`Z`-automorphism.  Its role is exact and limited: even after the first
commuting diamonds are admitted, local hard lines, positivity, all finite
interchanges, and subcritical independence do not algebraically force a
two-cell return.  A proof must exploit additional compatibility peculiar
to cyclic off-diagonal limits of one generator.

---

## 6. Quantifier and provenance audit

1. **Arbitrary signs of times.**  Every time is given by the signed path
   sum (3.8); only absolute pairwise gaps are used.
2. **Ordinary rather than Cesaro limits.**  Theorem 3.1 uses finitely many
   nested weak row limits and one ordinary diagonal.  No averaging or
   density-one extraction occurs.
3. **Fixed tests.**  At every attachment, all prior indices are frozen
   before (1.5) is used.  No moving old-tree test is inserted into weak
   convergence.
4. **All physical cells are powers of the same `T`.**  Formula (3.2) lists
   every time.  Derived secrets are not silently promoted to orbit cells.
5. **No hidden higher mixing.**  The only input is the one-row graph limit
   and its proper-product marginals.  The conditional replicas are finite
   ordered limits.
6. **Parastrophes are audited.**  They change the anchor role in (1.1) and
   the oriented difference in (3.8).  They do not identify two roles or
   turn collective recovery into single-cell recovery.
7. **The abstract stresses have a limited provenance claim.**  The parity
   hypertree exactly models every positive tree operation.  The tensor
   parity grid exactly models finite interchange identities.  Neither is
   advertised as the missing one-generator off-diagonal realization.
8. **Full assertion not claimed.**  The result eliminates a mechanism:
   fresh replica/reroot trees.  The first remaining locus is cyclic
   same-source compatibility, beginning with common-scale collisions such
   as (5.3).

**R-465 status.**  Completed exact tree-operad theorem, same-`T` time
realization, universal pair-product obstruction, parity dual-distance
stress, and first-cycle audit.  No unrestricted order descent is claimed.
