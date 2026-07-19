# R-769C: literal-origin packet reverse reduction and typed-parity audit

## 0. Verdict

Literal one-`T` graph origin supplies one exact finite-family invariant:
after finitely many bounded branch tests have been fixed, one common far-out
graph row approximates all of their cluster moments.  It does **not** supply
bounded variation, a uniform correlation decay, or a low-rank relation
between the physical tails belonging to different outer histories.

There is an exact reason that an unrestricted averaging theorem cannot be
obtained merely by emphasizing the common source.  If one synchronized
coefficient is written

```text
D_n=<phi,z_n>,
phi=U^[L]f^0-U^[R]f^0,                              (0.1)
```

then every diagonal co-translation

```text
phi_j=U^[s_j]phi,
z_(j,n)=U^[s_j]z_n                                 (0.2)
```

has exactly the same value:

```text
<phi_j,z_(j,n)>=D_n.                               (0.3)
```

The shifts `s_j` can be chosen so that the leaf translates are an
arbitrarily good Blum--Hanson family.  On a Bernoulli source the tails in
(0.2) can simultaneously be exactly orthogonal and span dimension `M`.
Adding the same shift to every occurrence time preserves a literal graph
moment, every time gap, and every R-730 legality inequality.  Thus one
literal row is compatible with maximally adaptive co-moving packets.

Consequently any origin-sensitive estimate which, without first quotienting
this diagonal gauge, asserts

```text
M^(-1)sum_(j<=M)|<phi_j,z_(j,n)>|^2 ->0            (0.4)
```

is exactly the original assertion `D_n->0`, because the left side is
`|D_n|^2` for every `M`.  If every branch is pulled back to a common payload
frame, the leaves also pull back to the same `phi`, so the orthogonality gain
disappears.  This is a scope-exact reverse reduction, not a new proof.

There is nevertheless one genuine positive incidence result.  The old
Bernoulli parity joining stress is invisible to every **typed transverse
all-two root-cycle tail**.  Its conditional operator keeps only a Walsh
support which occurs identically in every remote edge payload.  For large
active gaps, a centered remote edge payload has nonempty support in each of
its two disjoint `Q`-label windows.  After the distinguished `P` edge is
removed, no `Q` label belongs to all `r-1` remote edges when `r>=5`.
Therefore the common support is empty:

```text
||V_par h_n||_2 ->0.                               (0.5)
```

It is exactly zero for bounded cylinder colors and follows for arbitrary
bounded colors by bounded cylinder approximation.  Hence the parity packet
of R-767/R-768 is a valid soft-operator stress but is not a physical
root-cycle incidence witness.  This removes one proposed obstruction; it
does not prove (0.1) for an arbitrary literal graph cluster.

The strongest honest ledger is

```text
one literal graph subsequence + finitely many fixed branch tests
 -> one simultaneous graph-approximation tail;                 PROVED

that simultaneous fixed-test tail
 -> uniformity for a moving packet of histories;                FALSE
                                            literal Bernoulli cylinder stress

one common one-T source / diagonal gauge
 -> bounded-rank or decorrelated adaptive tails;                 FALSE
                                            co-translation packet

sublinear packet energy including co-translated copies
 -> synchronized-root decay;                                   EQUIVALENT
                                            exact reverse reduction

Bernoulli parity joining + legal all-two root-cycle incidence
 -> nondecaying synchronized coefficient;                       FALSE
                                            typed Fourier intersection

typed-parity exclusion
 -> decay for every nonproduct literal graph cluster;            NO ARROW

anchored, gauge-quotiented outer-history frame bound
 -> one retained small branch after licensed simultaneous thinning;
                                                               SUFFICIENT,
                                                               OPEN.
```

No nonproduct graph cluster, graph-origin counterexample, or proof of
multiple mixing is constructed.

---

## 1. Exact source pins and the literal invariant

The frozen sources make the available provenance precise.

1. `r766_graph_origin_reverse_ha_attack.md:80`--`:89` fixes one
   pairwise-separated graph row and one ordinary cluster subsequence.  No
   arbitrary proper-product joining may replace it.
2. The same file at `:127`--`:142` writes the literal two-row moment and its
   cluster identity for every **fixed** second-row test.
3. Lemma 1.1 at `:144`--`:179` chooses the graph index after one moving test
   and finitely many legality thresholds.  The last paragraph explicitly
   says that the selected diagonal still has the full occurrence budget.
4. Its Bernoulli calculation at `:364`--`:425` proves that graph convergence
   on fixed finite cylinders has no orbit-uniform upgrade.
5. `r767_corner_defect_root_cycle_attack.md:255`--`:283` takes the matching
   row first and defines the transported remote tensor for one frozen outer
   history.  Lines `:285`--`:315` prove weak nullness and the exact
   leaf-weighted top coefficient for that history.
6. `r767_two_order_hard_atom_transfer_attack.md:448`--`:487` gives one
   adaptive grid and polynomial catalogue for a prescribed finite family of
   laws.  Lines `:498`--`:515` certify the existential chronology.  They do
   not identify the evaluated payload vectors belonging to different laws.

It follows that one finite family of already fixed branch tests may be put
on one common graph subsequence: take the maximum of their finitely many
fixed-test convergence thresholds.  Call this property

```text
finite simultaneous graph spatialization.                      (1.1)
```

Property (1.1) has no quantitative modulus and no statement for a family
whose tests change with the chosen graph row.  It also compares cluster
moments, not the `L2` vectors obtained by conditionally pulling different
histories onto the source.  Those distinctions are exactly the scope of the
next two sections.

---

## 2. Diagonal co-translation is an exact reverse reduction

For the real orientation of one R-768C tail,

```text
D_n=int phi conjugate(x_n)V_kappa h_n dmu,
z_n=conjugate(x_n)V_kappa h_n.                     (2.1)
```

Let `s` be any integer.  Unitarity gives

```text
<U^[s]phi,U^[s]z_n>=<phi,z_n>.                     (2.2)
```

At the literal source level, a graph moment has the form

```text
F=int product_(x in O)U^[t_x]f_x dmu.              (2.3)
```

Replacing every `t_x` by `t_x+s` changes the integrand to `U^[s]` of the
old product, so `F` is unchanged.  Every difference `t_x-t_y` is unchanged.
Hence pairwise separation, signed gap multiplicities and R-730 dominance
conditions are unchanged.  The co-translated packet (0.2) is not an
artificial second source; it is the diagonal gauge orbit of one literal
source moment.

### Proposition 2.1 (packet estimate reverse equivalence)

Let `mathcal D` be any class of synchronized-root coefficients closed under
the diagonal co-translations (0.2).  The following statements are
equivalent.

1. Every `D_n in mathcal D` tends to zero.
2. For every such coefficient, every sequence `M_n->infinity`, and every
   co-translation packet of size `M_n`,

   ```text
   M_n^(-1)sum_(j<=M_n)|<phi_j,z_(j,n)>|^2 ->0.     (2.4)
   ```

#### Proof

Statement 1 makes every summand tend to zero because (2.2) makes it equal
to `D_n`; hence 2.  Conversely, by (2.2) the average in 2 is identically
`|D_n|^2`, so 2 gives 1.  QED.

An unnormalized estimate bounded independently of `M` is even stronger:

```text
sum_(j<=M)|<phi_j,z_(j,n)>|^2=M|D_n|^2.            (2.5)
```

It would force the coefficient to vanish pointwise if arbitrarily large
packets were allowed at fixed `n`.

The frame choice cannot evade this identity.  Pulling each branch back by
`U^[-s_j]` gives one common payload `z_n`, but it also gives the same leaf
`phi` in every branch.  Keeping the leaves separated keeps the payloads
co-moving.  The two descriptions are unitarily equivalent:

```text
separated leaves + adaptive tails
 <-> one leaf + one common tail repeated M times.               (2.6)
```

Thus an averaged theorem must first anchor the diagonal gauge and exploit a
relation between genuinely different outer histories.  Literal origin by
itself supplies no such relation.

---

## 3. No bounded rank, variation, or correlation gain

Take the fair Bernoulli shift and `f=chi_{ {0} }`.  For pairwise distant
`s_1,...,s_M`, the translates

```text
U^[s_j]f=chi_{ {s_j} }                              (3.1)
```

are exactly orthonormal.  If `z_n` is a nonzero finite Walsh character and
the `s_j` are farther apart than its diameter, the co-translated tails
`U^[s_j]z_n` are also exactly orthonormal.  Their span therefore has
dimension `M`, although every branch comes from the same source and the
same diagonal gauge orbit.

Their off-diagonal correlations are zero, the strongest possible
decorrelation.  Nevertheless the paired diagonal coefficients are all the
same by (2.2).  Hence correlation decay of the tails without a fixed leaf
frame gives no gain.

The scalar branch sequence has total variation zero:

```text
<phi_j,z_(j,n)>=D_n             for every j.        (3.2)
```

Thus bounded variation is also irrelevant: a constant branch profile may
be constantly nonzero.  Conversely, R-768C's rotating spike shows that a
uniform square-sum bound can coexist with maximal full-tail variation in
the minimizing branch.  A useful origin statement must combine an anchored
frame bound, a licensed common scalar thinning, and response retention on
one fixed subfamily.  None follows from rank, correlation, or variation
alone.

---

## 4. One literal graph row still has moving-packet nonuniformity

The R-766B stress can be made into an arbitrary finite co-translated packet
without changing its graph row.  Let

```text
lambda_m=(Id,T^m,...,T^[(r-1)m])_*mu               (4.1)
```

for the Bernoulli shift.  Choose nonempty finite Walsh supports
`S_0,...,S_(r-1)` with empty symmetric difference, exactly as in frozen
R-766B Section 4.  For a branch shift `s_j`, put

```text
Phi_(n,j)(z_0,...,z_(r-1))
 =product_(a<r)U^[s_j-an]chi_(S_a)(z_a).           (4.2)
```

At the tracking diagonal `m=n`, every pulled-back support is `S_a+s_j`, so
their symmetric difference is empty and

```text
int Phi_(n,j)d lambda_n=1                           (4.3)
```

for every branch `j`.  For every fixed `(n,j)`, once `m-n` is large the
coordinate supports are disjoint, and the same moment is zero.  Thus one
literal separated row and one fixed Bernoulli source support arbitrarily
large finite moving packets with no uniform graph tail.

This is still not a nonproduct cluster or a synchronized-root
counterexample: the cluster of (4.1) is product, and a graph index chosen
after the fixed test lies beyond the diagonal in (4.3).  The example proves
only that one common literal row does not upgrade fixed-test convergence to
the moving packet bound needed by averaging.

---

## 5. Typed parity joining kills the physical root-cycle tail

The soft parity stress has more structure than an arbitrary conditional
operator.  Let the remote Bernoulli tracks be independent and set their
pointwise product equal to the root track.  For bounded remote functions
with Walsh expansions

```text
g_a=sum_A hat(g_a)(A)chi_A,
```

the conditional operator is exactly

```text
V_par(tensor_(a=1)^(r-1)g_a)
 =sum_A [product_(a=1)^(r-1)hat(g_a)(A)]chi_A.      (5.1)
```

Indeed, the `A`-th root Walsh coefficient of the left side is
`product_a int g_a chi_A dmu`, which is the displayed product.  Thus a
nonzero output requires one identical support `A` in every remote factor.

Now impose the actual transverse all-two incidence.  Each remote `P` edge
joins two distinct `Q` labels.  For large `n`, the finite coordinate windows
belonging to distinct normalized labels are disjoint.  If the occurrence
colors are centered cylinders, every Fourier support of their edge product
has a nonempty part in **both** endpoint windows.  Its scalar mean is zero;
subtracting the mean introduces no empty support.

The projected graph on the `r` labels has `r` two-endpoint edges and every
label has degree two.  Remove the distinguished edge.  There remain `r-1`
edges.  Since every label belongs to at most two of them and `r-1>=4`, no
label belongs to every remote edge.  Because the label windows are disjoint,

```text
intersection_(a!=a_*)
 (window_(alpha(a),n) union window_(beta(a),n))=empty. (5.2)
```

No nonempty Walsh support can therefore occur in every remote edge factor.
Formula (5.1) gives

```text
V_par h_n=0                                         (5.3)
```

eventually for centered cylinder occurrence colors.

For general bounded centered colors, take conditional expectations onto a
finite coordinate sigma-algebra and subtract their means.  These
approximants remain uniformly bounded and converge in `L2`.  Translation is
isometric; products of two uniformly bounded colors converge in `L2`, and a
finite tensor telescoping estimate makes the remote tensors converge in the
product `L2` norm uniformly in `n`.  Since `V_par` is an `L2` contraction,
(5.3) yields (0.5).

The identical remote tensor

```text
tensor_(a=1)^(r-1)chi_{ {L,q_n} }                  (5.4)
```

used in the old parity stress violates this incidence support pattern: it
places the same two label windows on every remote `P` edge.  It is a valid
top tensor, but it is not generated by one transverse root-cycle chart.

---

## 6. Strongest scope-exact origin target

R-769C rules out two overstatements in opposite directions.

First, a general outer-packet Bessel theorem cannot follow from the words
"one literal source" unless diagonal co-translations are anchored away.
Without anchoring it is exactly equivalent to the coefficient decay being
sought.  Second, the parity joining is not evidence that the physical
incidence dictionary can track every nonproduct conditional operator; its
Fourier diagonal is annihilated by the root-cycle edge geometry.

The strongest noncircular sufficient statement left by the audit is:

### `G_anchored-origin-frame-retention`

After quotienting common diagonal co-translations, arbitrarily large finite
families of genuinely distinct legal outer histories admit

1. a sublinear branch-energy bound for the actual typed response defects;
2. one licensed simultaneous inner thinning on which all branch defect and
   response scalars converge; and
3. a fixed positive-density subfamily retaining the grouped response on
   that thinning.

R-768C then selects one fixed retained branch with small limiting defect.
No frozen theorem supplies item 1 or the compatibility of items 2--3.
Finite simultaneous graph spatialization (1.1) is strictly weaker because
it starts only after the branch tests have been fixed and has no uniformity
as the packet moves.

Whether literal graph origin plus the exact root-cycle incidence implies
`G_anchored-origin-frame-retention` is open.  Proving it would be genuine
new origin-sensitive progress; asserting it for packets containing the
co-translated copies (0.2) would merely rename
`G_PG-synchronized-root` through Proposition 2.1.
