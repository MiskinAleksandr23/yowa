# R-770: rank-one spraying versus a literal one-`T` root packet

## 0. Verdict

The terminal analytic step in the Kalikow--Ryzhikov rank-one argument does
transfer cleanly: a convex average of translates of one **fixed** centered
feature is small in `L2` when its largest scalar weight tends to zero.  This
remains true against a moving, uniformly `L2`-bounded response reader.  In the
notation of the synchronized-root obstruction, the following certificate is
sufficient:

```text
V_kappa P_top h_n
 =sum_(q<=Q)c_(n,q)sum_z a_(n,q,z)U^z f_q+r_n,      (0.1)

f_q fixed and centered,       Q fixed,
a_(n,q,z)>=0,                 sum_z a_(n,q,z)=1,
max_z a_(n,q,z)->0,           sup_n,q|c_(n,q)|<infinity,
||r_n||_2->0.                                       (0.2)
```

Then, for every fixed bounded side color `d` and every bounded root sequence
`x_n`,

```text
<x_n,P_0 M_d V_kappa P_top h_n>->0.                (0.3)
```

Call (0.1)--(0.2), on the actual licensed graph rows and after anchoring the
diagonal gauge, `G_PG-fixed-feature-spray`.  It is a precise sufficient lemma
for `G_PG-synchronized-root`.

What does **not** transfer from the words "one literal source" is the spray
certificate.  Rank one is used before Blum--Hanson in two geometric steps:

1. one tower partition approximates the whole sigma-algebra, so joining mass
   can be disintegrated into scalar column offsets while the tested color stays
   fixed; and
2. the small-return/light-column argument makes the largest normalized column
   weight tend to zero.

A literal graph pullback gives products of powers of one `T`, but neither a
common tower feature nor diffuse scalar offset weights.  There is an exact
one-`T` firewall.  For a Bernoulli coordinate `f` and separated shifts `s_j`,

```text
a_j=1/M,             g_j=U^[-s_j]f,
sum_(j<=M)a_j U^[s_j]g_j=f.                        (0.4)
```

Thus the weights are maximally diffuse and all branch features are transported
copies of one fixed color, yet the average has norm `||f||_2`, not `o(1)`.
Pulling the branches to a common feature frame cancels the shifts and turns the
nominal diffuse measure into the point mass at zero.  This is the same diagonal
co-translation gauge isolated in R-769, now at the exact spraying step.

The recent note [V. V. Ryzhikov, *Around Kalikow's theorem on multiple
mixing*, arXiv:2607.11852v2](https://arxiv.org/abs/2607.11852) proves and
discusses the rank-one theorem; it does not assert the needed tower-free
packet theorem.  Its final displayed proof has precisely the fixed-color
convex translate average described above.

The scope-exact ledger is

```text
fixed finite feature catalogue + positive diffuse scalar shifts
+ L2-small remainder
 -> every uniformly bounded moving-reader response vanishes;          PROVED

rank-one tower approximation + small returns/light columns
 -> a joining-level fixed-feature spray;                              AVAILABLE
                                                          rank-one setting

literal one-T graph pullback
 -> scalar convex shift average of a common anchored feature;          NO ARROW

diffuse weights + branch-adaptive transported features
 -> L2 decay;                                                         FALSE
                                                    equation (0.4)

mixing alone
 -> small returns uniformly for moving shrinking sets;                FALSE
                                                    Bernoulli chain

G_PG-fixed-feature-spray
 -> G_PG-synchronized-root for the certified branch;                  PROVED

literal graph origin + typed root-cycle incidence
 -> G_PG-fixed-feature-spray;                                         OPEN.
```

No nonproduct graph cluster, counterexample to multiple mixing, or proof of
the universal Rokhlin implication is constructed.

---

## 1. What the 2026 rank-one note actually uses

The source is arXiv:2607.11852v2, dated 14 July 2026.  Its rank-one
definition is a sequence of partitions

```text
xi_j={E_j,TE_j,...,T^[h_j]E_j,tilde E_j}           (1.1)
```

converging to the partition into points.  Section 2 gives two analytic
ingredients.

First, if `a_j^z>=0`, `sum_z a_j^z=1`, and
`max_z a_j^z->0`, then for mixing `T`,

```text
sum_z a_j^z U^z f -> int f dmu                    (1.2)
```

in `L2`.  This is the Blum--Hanson step.

Second, for the **rank-one bases** in (1.1),

```text
a_j^z=mu(T^z E_j | E_j)
       satisfies max_(z>0)a_j^z->0.               (1.3)
```

The proof of (1.3) uses more than mixing.  Disjoint tower levels handle
`0<z<=h_j`.  If a later return retained positive relative mass, the same
return would appear on all tower levels.  Since unions of those levels
approximate an arbitrary fixed set, this would contradict mixing.  The
approximation of arbitrary sets by **one** tower is the rank-one clause.

Section 3 cuts a pairwise-independent threefold joining into tower blocks.
Heavy blocks are sprayed into light blocks; positive dust supplies almost
invariant fibers; and the choice lemma selects fibers whose conditional
measures approach the original ergodic joining.  On a selected fiber, the
last factor appears in the form

```text
sum_(s in S_j)a_j^s chi_(T^s C),
sum_s a_j^s=1,              max_s a_j^s->0.        (1.4)
```

Here `C` is fixed while `s` ranges.  The other two sets and the tower fiber
form a moving reader.  For a fixed positive fiber width its normalized
`L2` size is uniformly bounded.  Applying (1.2) to (1.4), then using
pairwise independence on the other face, gives the product threefold
moment.

This separates the mechanism into four clauses:

```text
tower spatialization -> scalar column offsets;
small returns        -> no heavy offset atom;
fiber selection      -> same conditional joining is retained;
Blum--Hanson         -> the fixed tested color becomes constant.       (1.5)
```

Only the last arrow is a soft consequence of mixing.  The first three are
the structural spraying package.  The note itself states its main theorem
for mixing rank-one transformations and refers separately to finite-rank
and positive-local-rank extensions; it gives no theorem for arbitrary
mixing automorphisms.

---

## 2. Exact conditional transfer to the synchronized-root coefficient

Let `U` be the Koopman unitary of a mixing transformation on
`H_0=L2_0(mu)`.

### Lemma 2.1 (moving-reader fixed-feature spraying)

Fix `Q<infinity` and `f_1,...,f_Q in H_0`.  For each `n,q`, let
`a_(n,q,z)` be a finitely supported probability distribution on `Z`, and
put

```text
P_(n,q)f_q=sum_z a_(n,q,z)U^z f_q,
delta_n=max_(q,z)a_(n,q,z).                        (2.1)
```

Assume `delta_n->0`.  Let `R_(n,q) in L2` and `c_(n,q) in C` satisfy

```text
sup_(n,q)||R_(n,q)||_2<=C_R,
sup_(n,q)|c_(n,q)|<=C_c.                           (2.2)
```

Then

```text
sum_(q<=Q)c_(n,q)<R_(n,q),P_(n,q)f_q> ->0.        (2.3)
```

The same conclusion holds after adding an error `epsilon_n->0`.

#### Proof

Fix `eta>0`.  Mixing gives `K` such that, simultaneously for the finite
catalogue,

```text
|<U^w f_q,f_q>|<=eta      when |w|>K.              (2.4)
```

The coefficient mass of the pairs with `|z-z'|<=K` is at most
`(2K+1)delta_n`.  Therefore

```text
||P_(n,q)f_q||_2^2
 <=(2K+1)delta_n||f_q||_2^2+eta.                  (2.5)
```

First let `n->infinity`, then `eta->0`.  Thus every norm in the fixed
finite catalogue tends to zero.  Cauchy--Schwarz, (2.2), and the finite
sum prove (2.3).  Notice that the readers may move arbitrarily with `n`;
the norm convergence occurs before the pairing.  QED.

### Corollary 2.2 (root-tail spray certificate)

Let `kappa` be an `r`-fold diagonally invariant joining with product proper
marginals, and let

```text
v_n=V_kappa P_top h_n.                             (2.6)
```

Suppose (0.1)--(0.2) hold and `sup_n||x_n||_2<infinity`.  Then for every
`d in L_infinity`,

```text
D_n=<x_n,P_0M_dv_n>->0.                            (2.7)
```

#### Proof

Lemma 2.1 shows that the finite sum in (0.1) tends to zero in `L2`.
Consequently `||v_n||_2->0`.  Since `P_0` is a contraction,

```text
|D_n|<=||x_n||_2||d||_infinity||v_n||_2->0.       (2.8)
```

QED.

For the R-767 root-cycle coefficient, `x_n=U^[q_w(n)]f_y` has constant
norm and `d=U^L f-U^R f` is bounded.  Thus Corollary 2.2 applies literally.
It is stronger than the common-tail selection of R-768C: a certified branch
vanishes without choosing among many outer histories.

The typing conditions in (0.1) are binding.  The catalogue and its frame
must be fixed before `n` moves; the weights must be scalar and nonnegative;
the maximal atom must vanish; and the approximation must hold in `L2` on
the same physical row, not only weakly on each fixed test.

---

## 3. What literal graph origin supplies instead

At a finite graph row, after normalizing the root coordinate, one has

```text
lambda_m=(Id,T^[s_1(m)],...,T^[s_(r-1)(m)])_*mu.  (3.1)
```

For a bounded remote tensor `H=tensor_(a>0)h_a`, its literal conditional
pullback is

```text
V_m^alg H=product_(a>0)U^[s_a(m)]h_a.             (3.2)
```

This proves that all factors live on one source and that the pullback is
multiplicative.  It is not a convex average.  Passing to a cluster gives
only fixed-test weak-operator convergence.  For the physical root-cycle
tail the tensor `H=h_n` moves with the active row, so (3.2) gives neither
an `L2` approximation nor a fixed finite feature catalogue.

One may artificially average several graph rows or several outer branches,
but then the pulled-back features also depend on the averaged address.  A
positive scalar average

```text
sum_j a_j U^[s_j]g_j                              (3.3)
```

is not the Blum--Hanson expression (1.2) unless `g_j` is one common
anchored feature.  The phrase "all entries are powers of the same `T`"
does not impose that independence.

There is also no canonical analogue of the rank-one base `E_j`.  A general
Rokhlin tower may cover most of the space, but its levels need not
approximate the colors in the moving graph packet.  Refining its base by
the color names produces many column types; the type becomes an
operator-valued or branch-dependent coefficient.  Treating those types as
new features returns to (3.3), with a catalogue whose size and vectors move
with the row.

Finally, averaging diagonal co-translations cannot create the missing
spray.  Adding one common integer to every occurrence time preserves the
literal graph moment and every gap.  In one frame the leaves and tails are
separated translates; pulling them back to a common frame makes both
identical.  Hence the apparent shift diffusion is pure gauge.

---

## 4. Exact adaptive one-`T` spray firewall

Let `T` be the fair Bernoulli shift and let `f=chi_{ {0} }`.  Choose
distinct, arbitrarily far apart integers `s_1,...,s_M`, set

```text
g_j=U^[-s_j]f,             a_j=1/M.                (4.1)
```

The branch features `g_j` are orthonormal and are all transported copies
of one fixed bounded centered color.  The scalar weights are positive,
sum to one, and have maximal atom `1/M`.  Nevertheless

```text
U^[s_j]g_j=f                    for every j,
sum_j a_jU^[s_j]g_j=f,
<f,sum_j a_jU^[s_j]g_j>=1.                          (4.2)
```

Thus even exact pairwise orthogonality of the unshifted branch features
does not help.  The shift and feature are perfectly coupled.

This has a literal source-moment reading:

```text
int f U^[s_j](U^[-s_j]f)dmu=||f||_2^2.             (4.3)
```

Every branch uses only powers of one `T`, the branch shifts may be as
separated as desired, and the color before transport is the same `f`.
What fails is precisely the rank-one condition that the color in (1.4) is
independent of the column offset.

If one pulls `g_j` forward by `U^[s_j]` to declare the common feature to be
`f`, every resulting displacement is zero.  Equivalently,

```text
diffuse shifts + adaptive features
 <-> one atom at shift zero + one common feature.               (4.4)
```

Therefore an unanchored "spraying" assertion based only on the displayed
orbit labels is either false by (4.2) or, after gauge reduction, contains
no diffuse weights.

The example is a quantifier firewall, not a nonproduct graph cluster of the
Bernoulli shift.  Since that shift mixes of all orders, its separated graph
clusters are product.  Equations (4.1)--(4.3) show only that the desired
certificate cannot be inferred from one-`T` typing, positivity of external
weights, and separation without an anchored common-feature theorem.

### 4.1 A fully separated literal graph packet

The same firewall has an exact higher-order graph realization.  For the
Bernoulli shift and `r>=5`, let

```text
lambda_m=(Id,T^m,...,T^[(r-1)m])_*mu.              (4.5)
```

Choose nonempty finite Walsh supports `S_0,...,S_(r-1)` whose symmetric
difference is empty.  For an active row `n` and a branch gauge `b_j`, test
coordinate `a` by

```text
F_(a,n,j)=U^[b_j-a n]chi_(S_a).                    (4.6)
```

At the tracking graph row `m=n`, every pullback support is `S_a+b_j`, so

```text
int tensor_(a<r)F_(a,n,j) d lambda_n=1             (4.7)
```

for every `j`.  For each fixed `(n,j)`, when `|m-n|` is large the pulled-back
supports `S_a+b_j+a(m-n)` are disjoint, so the moment is zero.  Thus
`lambda_m` converges to product on every fixed cylinder test, exactly as
multiple mixing of the Bernoulli shift requires, while its moving tracking
diagonal stays one.

Now choose arbitrarily many pairwise distant `b_j` and weights `1/M`.  The
largest branch weight is `1/M`, but the weighted average of the literal
graph moments in (4.7) is still one.  All graph-coordinate gaps in (4.5)
escape pairwise as `m->infinity`.  The common shifts `b_j` alter no internal
gap and are precisely diagonal gauge copies.  Anchoring that gauge makes
all branches the same test, so once again the apparent diffusion collapses
to one atom.

This is stronger typing than (4.3): the measures themselves are separated
one-`T` graph measures.  It still is not a nonproduct cluster; it proves the
fixed-test/moving-packet nonuniformity that prevents the rank-one fiber
average from being inferred from literal graph origin alone.

---

## 5. Mixing does not give the rank-one small-return input

The small-return lemma also has a moving-set firewall.  In the fair
Bernoulli shift let `A={x_0=1}`.  Choose `z_j->infinity` and put

```text
E_j=intersection_(i=0)^j T^[-i z_j]A.             (5.1)
```

The coordinates in (5.1) are independent, so

```text
mu(E_j)=2^[-(j+1)]->0,
mu(T^[z_j]E_j | E_j)=1/2.                          (5.2)
```

Depending on the Koopman orientation, the translate adds the next or the
previous coordinate; in either convention the conditional probability is
`1/2`.  Hence twofold mixing gives no uniform return estimate for sets
chosen together with the return time.

This does not contradict the rank-one lemma: the sets in (5.1) are not the
bases of one generating tower sequence.  It identifies exactly where that
hypothesis is used.  Literal graph origin supplies moving orbit products,
which have the same adverse quantifier order as (5.1), not generating
tower bases for which arbitrary fixed sets are level-approximable.

---

## 6. Relation to the current gates

R-768C isolated `G_outer-common-tail-retention`; R-769 sharpened it to an
anchored origin-frame statement and showed that diagonal co-translated
packets cannot be counted as independent branches.  The present spray gate
fits strictly on the strong side:

```text
G_PG-fixed-feature-spray
 -> ||V_kappa P_top h_n||_2->0
 -> G_PG-synchronized-root.                        (6.1)
```

If only many candidate branches are available, a positive-density retained
subfamily satisfying a uniform version of (0.1)--(0.2) also gives the
R-768C branch-energy bound.  But no packet averaging is needed once the
certificate holds branchwise.

The tower-free theorem still needed would be:

### `G_literal-to-fixed-feature-spray`

For every actual response-weighted transverse root-cycle packet arising
from one separated graph row, after quotienting common diagonal
co-translations, the conditional root tail admits (0.1)--(0.2) on a
licensed nested subsequence, with one fixed finite catalogue and a
response-retaining `L2` remainder.

Corollary 2.2 would then close the current synchronized-root gate.  Rank-one
towers prove an analogue for their column fibers.  The literal identity
(3.2), pairwise separation, proper-product marginals, and twofold mixing do
not prove `G_literal-to-fixed-feature-spray`; (4.1)--(4.4) and (5.1)--(5.2)
block the two soft routes.

Proving `G_literal-to-fixed-feature-spray` without a rank/local-rank
hypothesis would be a substantive new origin theorem, not a formal
abstraction of the published Kalikow--Ryzhikov proof.

---

## 7. Scope

The paper audit and Lemma 2.1 identify a usable sufficient hypothesis, but
they do not provide it for an arbitrary mixing transformation.  The
adaptive Bernoulli calculations are soft or moving-test firewalls; they do
not construct a pairwise-independent nonproduct cluster of a mixing
`Z`-action.  The universal theorem, the finite-swap fusion, and the later
row-release endpoint all remain unproved.
