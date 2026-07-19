# R-340 — Mixed-scale partition lattices, diagonal coalescence, and a nonmedial common-block/Fubini stress

## 0. Scope and exact outcome

Fix a pairwise-separated row

```text
p(m)=(p_0(m),...,p_(r-1)(m)),
min_(i!=j)|p_i(m)-p_j(m)| -> infinity.                (0.1)
```

For `d` axes, a set partition `pi` of `{1,...,d}` specifies an equality
pattern for the row stages: axes in one block use one common stage, while
different blocks use different stages and are sent to infinity in a
declared nested order.  The one-block partition is the synchronized
count-simplex limit of R-335; the discrete partition is the ordered/Fubini
hierarchy of R-109/R-226.

This note gives four exact conclusions.

1. After one ordinary subsequence, every finite ordered-partition limit is
   well defined on a countable determining algebra.  Its axis lines are
   the original cluster joining, its within-block count collisions are
   literal, and all deletion faces are the corresponding lower
   ordered-partition laws.  The construction works for arbitrary signed
   times.
2. Refinement and coarsening are **not maps between these limiting laws**.
   A coarsening sets several stage variables equal before taking a limit;
   a refinement takes independent nested limits.  The fixed-observable
   Bernoulli kernel `1_(m=n)` proves exact diagonal discontinuity.  More
   strongly, a coordinate-preserving coalescence arrow is incompatible
   with the proper-slab product law already for two axes.
3. Nevertheless, the strongest natural static package combining a
   synchronized block with a genuine Fubini axis does not force role
   alignment or mediality.  For `r=3` and `G=A_5`, a triangular
   count-simplex law `S_d` has iid Haar **full arrays** separately in each
   role component `A`, `B`, and `C`.  Two independent `S_d` slabs can
   therefore be joined to a third `S_d` slab by conditioning its complete
   `C`-array to equal the pointwise product of the first slab's `A`-array
   and the second slab's `B`-array.  Every pair of complete slabs remains
   independent, every common-block collision and internal division is
   exact, and every external line has the same full-division law `C=AB`.
   The operation is still nonmedial and has no nontrivial abelian Pexider
   quotient.
4. The stress fails exactly the dynamic graph-recursion arrow.  In an iid
   time lift its diagonal action is Bernoulli, so graph-clustering its
   common-block law along a separated row gives product slabs, whereas the
   constructed mixed law has the hard cellwise equation.  Thus the first
   potentially useful mixed-scale assertion is not another finite Latin
   identity: it is the one-`T`, same-marked-row graph equation linking a
   one-block law to a mixed law.

The result is stronger than a stress satisfying only synchronized
collisions or only ordered slab products: the construction in Section 6
satisfies both packages in one mixed law.  What remains is precisely the
cross-scale provenance equation, not a hidden diagonal/Fubini exchange.

---

## 1. Ordered set-partition graph arrays

Let `A={1,...,d}` be the axis set.  Let

```text
pi={B_1,...,B_k}                                     (1.1)
```

be a set partition, and fix an order `o=(B_(o(1)),...,B_(o(k)))` of its
blocks.  For a block-stage tuple `m=(m_1,...,m_k)` and a role word
`alpha in [r]^A`, put

```text
tau_(pi,m)(alpha)
 =sum_(ell=1)^k sum_(a in B_ell) p_(alpha_a)(m_ell). (1.2)
```

The finite graph law is

```text
Gamma_(pi,m)
 =Law_mu((T^(tau_(pi,m)(alpha))x)_(alpha in [r]^A)). (1.3)
```

If two words have the same role-count vector inside every block of `pi`,
their exponents in (1.2) are equal.  Thus (1.3) is supported on the literal
collision quotient

```text
K_pi=product_(B in pi){c in N^r:sum_i c_i=|B|}.      (1.4)
```

We retain word coordinates when discussing axis lines and use (1.4) when
discussing distinct physical cells.

### Lemma 1.1 (one ordinary extraction for all nested limits)

There is an increasing subsequence `s:N->N` such that, simultaneously for
every finite `d`, every partition `pi`, every block order `o`, and every
finite cylinder test from a fixed countable determining algebra, the
iterated ordinary limit

```text
lim_(n_(o(k))->infinity) ... lim_(n_(o(1))->infinity)
 test(Gamma_(pi,(s(n_1),...,s(n_k)))))               (1.5)
```

exists.  At each inner limit the other block indices are fixed.  Removing
the finitely many choices at which two block indices coincide does not
change any limit, so different blocks may be required to use distinct
stages.

#### Proof

For one bounded array with values in a compact metric space and one order
of `k` indices, first choose a subsequence on which the innermost index has
a limit for every fixed choice of the other `k-1` integer indices.  There
are only countably many such choices.  Apply compactness diagonally.  The
resulting `(k-1)`-index array of inner limits is again compact-valued;
repeat.  Further subsequences preserve all limits already obtained.

There are countably many finite axis sets, partitions, orders, and tests.
Diagonalize over that countable list.  Standard probability spaces admit a
countable determining Boolean algebra, and the set of couplings with the
prescribed one-coordinate marginal is compact in the resulting joining
topology.  Hence the cylinder limits determine probability laws.  QED.

Denote the law from (1.5) by

```text
eta_(pi,o).                                           (1.6)
```

No ultrafilter is part of (1.6).  An ultrafilter can abbreviate the nested
limits, but every assertion below is obtained on the ordinary subsequence
of Lemma 1.1.

### Proposition 1.2 (the licensed face and line identities)

Every `eta_(pi,o)` has the following properties.

1. It is invariant under the diagonal action of `T` and every cell has
   marginal `mu`.
2. Every axis line, with the other role labels fixed, has the original
   off-diagonal cluster law `lambda` of the row `p(m)`.
3. Words with equal within-block histograms are the same coordinate
   almost surely.
4. Fix an axis `a` to a role `t` and delete it.  The resulting face law is
   `eta_(pi\a,o\a)`, where `a` is removed from its block and an empty block
   is removed from the block order.
5. An axis permutation sends `eta_(pi,o)` to the law indexed by the
   permuted partition and permuted block order.  It does not exchange two
   nested limit orders while leaving the order label fixed.

#### Proof

Items 1 and 3 hold at every finite stage.  On an axis line, all terms in
(1.2) except `p_(alpha_a)(m_(B(a)))` form one common shift.  Invariance of
`mu` removes it, leaving exactly the original row graph law at that stage;
taking its limit proves item 2.

On the face `alpha_a=t`, the contribution
`p_t(m_(B(a)))` is common to every remaining coordinate.  Remove it by
invariance before taking any limit.  This is exactly the lower graph array,
which proves item 4 without a moving-test argument.  Item 5 follows from
commutativity of the finite integer sum, with the scale variables and their
declared nesting order carried along.  QED.

---

## 2. The complete three-axis ledger

For three axes write `F(m_1,m_2,m_3)` for the finite law (1.3) with three
formally distinct stage variables.  The five set partitions give the
following genuinely different limits.

```text
{123}:       lim_m F(m,m,m);                          (2.1)

{12|3}:      lim_n lim_m F(m,m,n),
              lim_m lim_n F(m,m,n);                  (2.2)

{13|2}:      the two orders of F(m,n,m);              (2.3)

{23|1}:      the two orders of F(n,m,m);              (2.4)

{1|2|3}:     the six nested orders of
              F(m_1,m_2,m_3).                        (2.5)
```

All limits are along the one extracted subsequence and all are ordinary.
The repetitions in (2.1)--(2.4) are made **before** the corresponding
limits.

The refinement

```text
{1|2|3} -> {12|3}                                    (2.6)
```

would set `m_1=m_2` inside the three-index array.  It is not a marginal of
any law in (2.5).  Similarly,

```text
{12|3} -> {123}                                      (2.7)
```

sets the two remaining block indices equal before taking a limit.  The
face identities of Proposition 1.2 survive (2.6)--(2.7); a coalescence
identity between the resulting complete laws does not.

At finite stage, coalescence of index variables is associative and agrees
with the set-partition operad.  After the index variables are discarded,
the laws (2.1)--(2.5) retain only their individual values.  This is the
precise sense in which the partition operad acts on **index-coupled nets**,
not on the cluster laws alone.

---

## 3. Diagonal coalescence is not continuous

### Proposition 3.1 (fixed-system diagonal kernel)

Let `T` be the two-sided fair Bernoulli shift and let `f(x)=x_0` be the
centered coordinate sign.  Then

```text
K(m,n)=int f(T^m x)f(T^n x)dmu(x)=1_(m=n).            (3.1)
```

Consequently

```text
lim_m K(m,m)=1,
lim_m lim_n K(m,n)=lim_n lim_m K(m,n)=0.             (3.2)
```

This uses one fixed mixing automorphism and one fixed observable.

#### Proof

Different Bernoulli coordinates are independent centered signs, while a
coordinate has square one.  QED.

Thus neither qualitative mixing nor fixed-observable provenance supplies
continuity from a Fubini limit to a synchronized diagonal.  The problem is
not merely an abstract scalar array such as `1_(m<n)`.

There is also a categorical obstruction.

### Proposition 3.2 (no coordinate-preserving coalescence arrow)

Let `nu` be a nontrivial probability law.  Suppose a refined two-axis law
has independent coordinates `Y_(0,1),Y_(1,0)~nu`, while the coarsened
one-block law has one collision coordinate `Z_{ {0,1} }`.  There is no
coupling, and hence no deterministic factor arrow, satisfying

```text
Z_{ {0,1} }=Y_(0,1)=Y_(1,0) almost surely.            (3.3)
```

#### Proof

Two independent variables with the same nontrivial law are not equal
almost surely.  For a finite law their equality probability is
`sum_a nu(a)^2<1`; for a general law, equality almost surely together with
independence makes the common variable measurable with respect to two
independent sigma-algebras and therefore constant.  QED.

In a least-order ordered grid, the two open-core cells in Proposition 3.2
are independent full source states.  In the synchronized grid they are the
same physical time.  Hence a projective system having both the proper-slab
law and literal coordinate coalescence cannot exist.  The actual prelimit
construction avoids the contradiction because it evaluates the refined
multi-index net on its diagonal before taking a limit; it never applies a
factor map to the Fubini limit.

---

## 4. Hard typed relations on every mixed line

Let `r=3`, let `G` be a finite group, and write a full cell state as

```text
(A,B,C) in G^3,              C=AB.                   (4.1)
```

The one-site graph law `rho` is obtained from independent Haar `A,B`.
Every proper marginal of `(A,B,C)` is product Haar and every role is a
function of the other two.  On an external axis line the typed reading is

```text
A from the role-0 cell,
B from the role-1 cell,
C from the role-2 cell.                              (4.2)
```

Proposition 1.2 shows that if an actual cluster joining has this hard
response relation, then (4.2) holds on every line of every mixed-partition
law.  At a cell shared by two axes the two axes generally read different
components.  Coalescing their scale labels identifies the full base cell,
not its role components.

For reference, there is one simultaneous equality-pattern model.  Let
`L` be a countable set of scale labels and let `H=N^(L)` denote the
finitely supported histograms.  Take independent Haar families

```text
(U_h)_(h in H), (V_h)_(h in H), (W_h)_(h in H).      (4.3)
```

For a finite axis set with scale assignment `sigma:A->L` and role word
`alpha`, let `h_i` count, at each scale label, the axes carrying role `i`.
Set

```text
A_alpha=U_(h_1)^(-1)V_(h_2),
B_alpha=V_(h_2)^(-1)W_(h_0),
C_alpha=U_(h_1)^(-1)W_(h_0).                         (4.4)
```

Then `C_alpha=A_alpha B_alpha` internally.  Varying one axis with scale
label `ell`, the selected values are

```text
U_g1^(-1)V_g2,
V_g2^(-1)W_g0,
U_g1^(-1)W_g0,                                      (4.5)
```

so every line has the same external relation.  Words with the same
within-scale histograms are literally the same cell.  Distinct collision-
quotient cells share at most one of the three Haar potentials, and hence
their full states are pairwise independent.

The model (4.4) is nonmedial for nonabelian `G`, but it does **not** have
the complete proper-slab law of an ordered Fubini grid.  For two distinct
scale labels `a,b`, both role-0 and role-1 slabs in the `a` direction
recover the same nonconstant ratio

```text
V_0^(-1)V_(e_b).                                     (4.6)
```

For example, it is `A_(0,0)^(-1)A_(0,2)` in the first
slab and `A_(1,0)^(-1)A_(1,2)` in the second.  Thus the slabs are not
independent.  Section 6 replaces this overly rigid pure-gauge field by a
conditional full-array construction and satisfies both packages.

---

## 5. The triangular count-simplex law has iid role arrays

Let

```text
Delta_d={(i,j,k) in N^3:i+j+k=d},
N_d=|Delta_d|=(d+1)(d+2)/2.                          (5.1)
```

Take independent Haar variables

```text
(A_(i,j,k))_((i,j,k) in Delta_d),
(B_(i,j,0))_(i+j=d).                                 (5.2)
```

For `k>=1`, set

```text
B_(i,j,k)
 =A_(i,j,k)^(-1)A_(i+1,j,k-1)B_(i,j+1,k-1),
C_(i,j,k)=A_(i,j,k)B_(i,j,k).                        (5.3)
```

Let `S_d` be the law of the full state array
`X=(A_u,B_u,C_u)_(u in Delta_d)`.

Every site has law `rho`, and for every parent
`(i,j,k-1) in Delta_(d-1)`,

```text
A_(i+1,j,k-1) B_(i,j+1,k-1)=C_(i,j,k).              (5.4)
```

Thus `S_d` is the synchronized `d`-axis count-simplex hard law of R-335.

### Theorem 5.1 (rolewise full-array Haar theorem)

Under `S_d`, each of the following three **complete arrays** has product
Haar law on `G^(Delta_d)`:

```text
(A_u)_u,                 (B_u)_u,                 (C_u)_u.  (5.5)
```

#### Proof

The assertion for `A` is the definition.

For `B`, consider the map

```text
(A_u all u, B_u on k=0)
  ->(B_u all u, A_u on k=0).                         (5.6)
```

It is bijective.  Given the right side, recover the remaining `A` values
in increasing order of `k` from

```text
A_(i,j,k)
 =A_(i+1,j,k-1)B_(i,j+1,k-1)B_(i,j,k)^(-1).         (5.7)
```

The domain and codomain of (5.6) carry uniform counting measure on the
same finite power of `G`, so the complete `B`-array is product Haar.

For `C`, retain one anchor on each horizontal `k`-level:

```text
H_k=A_(0,d-k,k),             0<=k<=d.                (5.8)
```

The map

```text
(A_u all u, B_u on k=0)
  ->((C_u)_u,(H_k)_(0<=k<=d))                        (5.9)
```

is also bijective.  Indeed, suppose the right side is given.  On level
`k`, start from `H_k`.  For adjacent sites

```text
u_left=(i,j+1,k),
u_right=(i+1,j,k),
v=(i,j,k+1),                                         (5.10)
```

equation (5.4) and `B_left=A_left^(-1)C_left` give

```text
A_right=C_v C_left^(-1) A_left.                      (5.11)
```

This recovers all `A` values on the level.  Then put
`B_u=A_u^(-1)C_u`.  Equations (5.11) are exactly (5.4), hence (5.3), so
the recovery is inverse to (5.9).  Uniform measure is therefore carried
to product Haar on the `N_d+d+1` output coordinates.  In particular the
complete `C`-array is product Haar.  QED.

### Corollary 5.2 (explicit conditional kernel)

For every `c in G^(Delta_d)`, the conditional law

```text
K_d(c,.)=Law(S_d | (C_u)_u=c)                        (5.12)
```

is obtained by choosing the `d+1` anchors (5.8) independently Haar and
using (5.11), followed by `B=A^(-1)C`.  Every fiber has the same cardinality
`|G|^(d+1)`.

This is a finite exact disintegration; there is no null-set or measurable-
selection issue.

---

## 6. A mixed common-block/Fubini law satisfying both packages

### Theorem 6.1 (hard nonmedial `{1...d}|{d+1}` stress)

There is a law `M_d` on three complete `Delta_d`-slabs

```text
X^0,X^1,X^2 in (G^3)^(Delta_d)                       (6.1)
```

with all of the following properties.

1. Every slab has law `S_d`.
2. Every proper family of slabs is product.  Equivalently, each of
   `(X^0,X^1)`, `(X^0,X^2)`, and `(X^1,X^2)` has law
   `S_d tensor S_d`.
3. At every count cell `u`,

   ```text
   A(X^0_u) B(X^1_u)=C(X^2_u)                        (6.2)
   ```

   almost surely.
4. Inside each slab, all synchronized count collisions and all internal
   and common-block external equations (5.3)--(5.4) hold.
5. Consequently, after expanding count cells back to words, `M_d` has the
   exact common-scale geometry on a block of `d` axes and the genuine
   proper-slab product law on one independently indexed Fubini axis.

#### Construction

Sample

```text
X^0,X^1 independently with law S_d.                  (6.3)
```

Put, coordinatewise,

```text
z_u=A(X^0_u)B(X^1_u),                 u in Delta_d.  (6.4)
```

By Theorem 5.1, the first factor array and second factor array in (6.4)
are independent product-Haar arrays.  Hence `z` is product Haar on
`G^(Delta_d)`.  Conditional on `(X^0,X^1)`, sample

```text
X^2~K_d(z,.),                                          (6.5)
```

using fresh anchors.

#### Proof

Since `z` has the `C`-array marginal of `S_d`, mixing the kernel (5.12)
over `z` gives `X^2~S_d`.  Equation (6.2) is built into (6.4)--(6.5).

It remains to prove the full-array independence in item 2.  The pair
`(X^0,X^1)` is independent by construction.  Conditional on the complete
slab `X^0`, multiplication by its fixed `A`-array sends the product-Haar
`B`-array of `X^1` to product Haar.  Therefore

```text
Law(z | X^0)=Haar^(Delta_d),                          (6.6)
```

independently of the value of `X^0`; that is, `z` and `X^0` are
independent.  The fresh anchors in (6.5) are also independent of `X^0`.
Since `(z,anchors) |-> X^2` has law `S_d`, this proves

```text
(X^0,X^2)~S_d tensor S_d.                            (6.7)
```

The same argument conditions on `X^1`: the product-Haar `A`-array of
`X^0` is a one-time pad, so `z` is independent of the complete `X^1`.
This proves the third pairwise product assertion.  All claims inside a
slab follow from its `S_d` marginal.  QED.

For the three-axis partition `{12|3}`, take `d=2`.  The count cells of
`Delta_2` are the synchronized axis-1/axis-2 cells, while the superscript
`0,1,2` is the role on axis 3.  Thus Theorem 6.1 is an exact stress for the
minimal mixed partition requested in Section 2.

The operation is not medial when `G` is nonabelian.  Choose `a,b` with
`ab!=ba`; the two-by-two matrix with off-diagonal entries `a,b` gives `ab`
under row-first multiplication and `ba` under column-first multiplication.
If `G=A_5`, every coordinatewise Pexider map to an abelian group is
constant, because it reduces to a homomorphism from the perfect group
`A_5`.  Also, any two same-point role coordinates under `rho` are
independent, so their factor intersection is trivial.  Hence `M_2` forces
neither role alignment, mediality, nor an abelian quotient.

The same static law satisfies the support, face, collision, and proper-
slab statements common to both nested orders in (2.2).  Those two orders
still have different graph-recursion provenance, addressed next.

---

## 7. The exact dynamic arrow which the stress does not satisfy

Let `I=Delta_d`, let `eta_d` be a genuine one-block common-scale cluster
law on `X^I`, and let

```text
S_d=(T)^(times I)                                    (7.1)
```

be its diagonal action.  If the common block is formed first and the
singleton block is the outer Fubini scale, the genuine mixed law
`eta_(d|1)` satisfies, for every **fixed** bounded
`F_0,F_1,F_2 on X^I`,

```text
int prod_(i=0)^2 F_i(z_i)deta_(d|1)(z_0,z_1,z_2)
 =lim_(m->infinity) int prod_(i=0)^2
    F_i(S_d^(p_i(m))z)deta_d(z).                     (7.2)
```

The limit is along the marked subsequence chosen for this graph cluster.
Equation (7.2) is not implied by the line support or by pairwise product
slabs; it states that the whole mixed array is one off-diagonal graph
cluster of the **fixed source system** `(X^I,eta_d,S_d)`.

For the reverse nesting order, the singleton joining is formed first and
the synchronized block is clustered outside it.  Its corresponding graph
equation applies a common-block map to that fixed joining.  The two
equations have the same finite two-parameter ancestors but neither one
identifies the two resulting laws, and neither supplies a diagonal/Fubini
exchange.

### Proposition 7.1 (precise failure of graph provenance in `M_d`)

Take iid ordinary-time copies of `S_d` and `M_d`, producing invariant
process laws, and let `R` be the ordinary-time shift.  The diagonal system
of the `S_d` process is Bernoulli and therefore mixing of all orders.  For
any pairwise-separated row `p(m)`,

```text
Law((R^(p_i(m))Z)_(i=0)^2) -> (S_d^Z)^(tensor 3).    (7.3)
```

The iid-time lift of `M_d`, however, satisfies (6.2) at time zero with
probability one and is nonproduct.  Hence it violates (7.2) exactly.

#### Proof

The first statement is ordinary all-order mixing of a Bernoulli shift,
applied to fixed cylinders and then extended by finite-coordinate
approximation.  In the product law on the right of (7.3), the probability
of the nontrivial group equation (6.2) is `1/|G|`, whereas in `M_d` it is
one.  QED.

Thus Theorem 6.1 defeats every finite mixed-partition conclusion short of
the graph equation (7.2).  Conversely, appending (7.2) to the static stress
is not a harmless compatibility axiom: it is the original same-sequence
off-diagonal provenance at the level of a whole common-block system.

---

## 8. What is and is not obtained from the partition lattice

The legitimate mixed-scale package for an actual transformation is:

```text
ordinary ordered-partition laws eta_(pi,o);
literal count collisions inside each block;
the original cluster joining on every axis line;
all deletion faces and axis/block relabelings;
and a graph-recursion equation such as (7.2) in each declared nesting
order.                                                     (8.1)
```

What is not part of (8.1) is a continuous coalescence map between two laws
whose partitions differ.  Proposition 3.2 shows that such a map conflicts
with the proper-slab law.  Therefore a proof cannot take the Fubini product
boundary from a refinement and the literal cell identifications from a
coarsening inside one limiting probability space without proving a new
diagonal-selection theorem.

Theorem 6.1 shows that even combining the synchronized count law and the
proper Fubini slab law in one hard nonmedial mixed array is consistent.
The only surviving possible mechanism is to exploit (7.2) jointly across
two nesting orders or jointly with the coarsened graph net while keeping
all tests fixed.  Any such argument must produce an identity beyond the
support and conditional laws of `M_d`; otherwise the `A_5` stress applies.

A useful minimal target is therefore:

```text
Given one marked graph sequence, its one-block cluster eta_d, and the two
ordinary mixed graph limits obtained from the same two-parameter net,
derive a fixed cross-cell multiplicative-domain or role-alignment identity
from the two graph-recursion equations, without identifying either mixed
limit with the synchronized diagonal.                           (8.2)
```

Statement (8.2) is narrower than the unrestricted conjecture because it is
posed inside the hard full-division endpoint, but it is not proved by the
partition lattice alone.

---

## 9. Quantifier and convergence audit

1. Lemma 1.1 uses ordinary nested subsequences and fixed cylinder tests.
   No Cesaro, density-one, or ultrafilter conclusion is substituted for an
   ordinary limit.
2. All times are signed.  Only common shifts are removed, by exact
   invariance at a finite stage.
3. Axes in different blocks use distinct indices in Fubini limits; deleting
   finitely many accidental equalities does not alter a one-variable
   ordinary limit.
4. A coalescence sets indices equal before the limit.  It is never inferred
   from compactness of the refined law.
5. The full-array independence in Theorem 6.1 is proved by conditioning on
   complete slabs, not inferred from cellwise independence.
6. The rolewise iid assertion in Theorem 5.1 is a pair of explicit finite
   bijections; no entropy count is used as a substitute for surjectivity.
7. `A_5` is used only as a nonmedial, perfect-group stress.  The invariant
   lift is Bernoulli and is not claimed to be an off-diagonal counterexample.
8. Equation (7.2) permits only fixed block tests `F_i`.  No decoder depending
   on the running graph stage is inserted.
9. The two Fubini orders are kept distinct.  Neither is equated to the
   common diagonal or to the other order.
10. The result is for the minimal hard `r=3` mixed diagram.  It refutes a
    proposed general diagrammatic implication; it is not promoted to a
    conclusion for every `r`.

---

## 10. Registry ledger

### Proposed mechanism

Use all equality patterns of repeated row stages, together with ordered
Fubini limits for different blocks, and chase face/coalescence compatibility
through a hard typed full-division endpoint until the synchronized cells
and product slabs form one shared medial rectangle.

### Strongest rigorously proved statements

All ordered set-partition laws exist simultaneously along one ordinary
subsequence and have the exact line, collision, face, and permutation
identities of Propositions 1.2 and Section 2.  Coalescence is a diagonal
restriction of the parameter net, not a map of limit laws (Propositions
3.1--3.2).

The triangular count-simplex law has iid complete arrays separately in
all three roles (Theorem 5.1).  This yields the mixed law `M_d`, which has
exact synchronized common-block geometry, the genuine full proper-slab
product law on a Fubini axis, the same hard internal/external group
relation, and a nonmedial `A_5` response (Theorem 6.1).

### Exact unresolved step

Exploit the source graph-recursion equation (7.2), possibly together with
the reverse-order graph equation, to obtain a fixed cross-cell identity not
shared by `M_d`.  No diagonal/Fubini exchange is licensed.

### Strength classification

The finite mixed-partition compatibility statement is strictly weaker than
the conjecture and is false as a route to mediality by Theorem 6.1.  The
remaining graph-provenance assertion is genuinely stronger than the static
package and narrower than the full conjecture because it lies in the hard
`r=3` endpoint.  A role-alignment consequence of the two graph equations
would be material progress.

### Concrete tests

The full three-axis partition lattice; the Bernoulli delta kernel; the
histogram pure-gauge field and its explicit slab leakage; the triangular
nonabelian count-simplex; the conditional full-array mixed law `M_2`; and
its iid-time Bernoulli lift.

### Adversarial objections remaining

`M_d` is not a graph cluster of its one-block marginal under one fixed
automorphism.  Conversely, the actual graph equation has not been turned
into a same-point role alignment or multiplicative domain.  Any use of a
coalescence arrow after taking a Fubini limit would contradict Proposition
3.2 and would be an unproved diagonal-continuity assumption.

**Status:** completed as a mixed partition-lattice and combined-package
audit.  Reopen only at the explicit graph-recursion arrow (7.2), not by
adding further static refinement/coarsening identities.
