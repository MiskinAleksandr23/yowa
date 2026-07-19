# R-307 — Additive sum grids cannot implement independent role desynchronization

## 0. Result of the round

Let `r=s+1>=3` be a least possibly failed order.  The conditional-replica
bouquet has a root `X` and complete remote arms

```text
Y^1,Y^2,...,                    Y^a=(Y_1^a,...,Y_s^a),
```

which are iid with law `kappa_X` conditional on `X`.  R-300/R-304 show that,
after any one fixed strictly positive full-rank finite observation channel,
the matched statistic

```text
D_N=N^(-1)sum_(a=1)^N product_(i=1)^s h_i(Z_i^a)       (0.1)
```

converges in `L2` to a nonzero response `q(X)`, whereas independently and
secretly permuting the arm labels in the `s` roles sends the second moment
of (0.1) to zero.  Thus proving that a genuine one-`T` additive grid makes
the two experiments asymptotically equal would close the defect.

This note tests exactly that proposed bridge.  Its conclusions are as
follows.

1. There is an algebraic incidence obstruction before any limit is taken.
   Write the entries of `N` replica rows as formal generators `x_(a,i)`.
   The additive Hamming grid consists of sums which use at most one entry
   from each whole row `a`.  The rolewise map

   ```text
   x_(a,i) -> x_(pi_i(a),i)                             (0.2)
   ```

   preserves this grid if and only if

   ```text
   pi_1=...=pi_s.                                      (0.3)
   ```

   Hence commutativity of integer sums licenses only synchronous
   permutations of complete axes.  It does not license the independent
   role permutations in R-300.
2. The conclusion is unchanged in an `N by N` or any higher array made
   from several replica-row families.  Every physical axis remains one
   block in the partition matroid of admissible sums.  Row/column
   decompositions use axis-parallel lines.  Independent perfect matchings
   select transversals, and no transversal is turned into a line by
   commutativity alone.
3. Averaging over the genuine symmetry group fixes (0.1).  Averaging over
   the larger, non-geometric group `S_N^s` gives the exact permanent identity

   ```text
   E_pi D_N^pi
     =product_(i=1)^s [N^(-1)sum_a h_i(Z_i^a)].         (0.4)
   ```

   Its aligned response coefficient is `N^(1-s)`.  A canonical pointwise
   invariant which retains the scattered top interaction under arbitrary
   role permutations is the product over all `N` arms; that object has
   replica degree `N`, and fixed nondegenerate noise damps its soft-parity
   coefficient exponentially.  Thus finite sum identities preserve the
   degree-one matched incidence and may preserve full-orbit high-degree
   products, but they do not identify the two.
4. Additive collisions cannot give a universal repair.  For every fixed
   finite grid, a dominance choice of the actual bad-row scales makes all
   cell times distinct and arbitrarily separated, even when the original
   row has negative entries or stable affine relations.  The formal
   obstruction is therefore realized by honest integer powers.
5. The obstruction has a robust graph-origin stress.  For every prescribed
   finite family of additive grids, conditional replicas, orientations,
   full-rank noisy observations, and every separation threshold, the
   cyclic microstate and varying-conjugate theorems R-287/R-295 produce one
   all-orders-mixing automorphism and literal integer sampling powers which
   approximate the strict-soft parity bouquet arbitrarily well while
   preserving every named additive relation exactly.  In that bouquet the
   total-variation distance between the matched and independently
   role-scrambled complete-row histogram laws tends to one.  The
   automorphism may at every finite request be chosen conjugate to one
   prescribed all-orders-mixing zero-entropy automorphism; the conjugating
   coordinate changes with the request.

Consequently no exact finite same-`T` sum-grid identity reaches the
replica-degree-one statistic in R-304.  A successful continuation must use
one constant automorphism and one constant source algebra coherently across
unboundedly many replica depths.  This is genuinely non-finite information:
it is precisely what the cyclic finite-prefix stresses discard.  No such
constant-`T` norm or limit-interchange theorem is proved here.

All observation channels, alphabets, and tests below are fixed before each
graph limit.  Every finite grid uses literal integer powers.  No rate of
mixing, positivity of times, or absence of affine relations is assumed.

---

## 1. The physical replica matrix and its additive grid

Normalize the bad row by a common translation:

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)| -> infinity.                (1.1)
```

For fixed `N`, choose replica scales `m_1,...,m_N`.  Put

```text
x_(a,i)=p_i(m_a),             a in [N], i in [s].     (1.2)
```

At the formal level it is useful first to regard the `x_(a,i)` as a basis
of the free abelian group

```text
F=direct_sum_((a,i) in [N] times [s]) Z x_(a,i).      (1.3)
```

One cell of the `N`-axis Hamming sum grid chooses either zero or one remote
role in each axis.  Its formal exponent belongs to

```text
C_N={sum_(a=1)^N x_(a,u_a):
     u_a in {0,1,...,s}, x_(a,0)=0}.                  (1.4)
```

Thus the nonzero generators are partitioned into the axis blocks

```text
B_a={x_(a,1),...,x_(a,s)},             a in [N],      (1.5)
```

and a subset of generators occurs in a cell exactly when it contains at
most one member of every `B_a`.  This is the partition-matroid incidence
which finite integer addition preserves.

After evaluation of the formal generators by (1.2), a cell
`u=(u_1,...,u_N)` is the honest orbit point

```text
T^(tau(u))x,
tau(u)=sum_(a=1)^N p_(u_a)(m_a).                     (1.6)
```

Commutativity says that whole summands in (1.6) may be reordered.  It does
not yet say that the entries belonging to one summand may be distributed
among several different summands.

---

## 2. The exact extension theorem

For `pi=(pi_1,...,pi_s) in S_N^s`, define the rolewise permutation of the
formal generators by

```text
Phi_pi(x_(a,i))=x_(pi_i(a),i).                        (2.1)
```

This is exactly the label change used in hidden independent role
scrambling.

### Theorem 2.1 (rolewise maps extend to the additive grid only synchronously)

The following are equivalent.

1. `Phi_pi(C_N)=C_N`.
2. `Phi_pi` preserves the partition-matroid incidence of the grid.
3. There is one `sigma in S_N` such that

   ```text
   pi_i=sigma                    for every i in [s].   (2.2)
   ```

In particular, an independent role permutation is not the restriction of
an automorphism of the additive Hamming grid unless all its role
permutations accidentally coincide.

#### Proof

The implication 1 to 2 follows because, in the free group, a cell sum has
a unique set of basis generators.  Thus membership of a finite generator
set in one cell is read directly from `C_N`.

Assume 2.  Two distinct generators `x_(a,i),x_(b,j)` can occur together in
one cell exactly when `a!=b`.  In particular, for fixed `a` and arbitrary
roles `i,j`, the generators `x_(a,i)` and `x_(a,j)` cannot occur together.
Their images cannot occur together either, so

```text
pi_i(a)=pi_j(a).                                      (2.3)
```

This holds for every `a,i,j`.  Hence the common value
`sigma(a)=pi_i(a)` is well-defined.  Every `pi_i` is a permutation, so
`sigma` is a permutation and (2.2) follows.

Conversely, if every `pi_i=sigma`, then `Phi_pi` merely sends the whole
block `B_a` to `B_(sigma(a))`.  It therefore permutes the axes of (1.4) and
preserves `C_N`.  This proves 3 to 1 and completes the equivalence.  QED.

### Corollary 2.2 (the symmetry group has the wrong diagonal)

The subgroup of role-preserving grid automorphisms visible on the
weight-one star is the diagonal copy

```text
Delta S_N={(sigma,...,sigma):sigma in S_N} subset S_N^s.  (2.4)
```

It sends complete arms to complete arms.  The group used in R-300 is the
whole `S_N^s`; its non-diagonal elements split at least one complete arm
among several grid axes.

The probability that independent uniform `pi_1,...,pi_s` happen to define
a grid automorphism is

```text
P{pi_1=...=pi_s}=(N!)^(1-s).                         (2.5)
```

#### Proof

The first assertion is Theorem 2.1.  Given `pi_1`, every other permutation
must equal it, independently with probability `1/N!`, which proves (2.5).
QED.

### Example 2.3 (`N=s=2`)

Let `pi_1=id` and let `pi_2` transpose the two axes.  The first matched arm
uses the two weight-one cells with formal exponents

```text
x_(1,1), x_(1,2).                                    (2.6)
```

After rematching it uses

```text
x_(1,1), x_(2,2).                                    (2.7)
```

The cells in (2.6) lie on one axis line; the cells in (2.7) lie on two
different axes and form a transversal.  No permutation of the two axes
maps (2.6) to (2.7).  The same obstruction holds even though multiplication
of all four observed values is unchanged.

---

## 3. Several row families, squares, and higher arrays

Suppose that several replica-row families are used.  Index all physical
axes by a finite set `A`; an axis may carry an additional layer, row, or
column label.  Give axis `a` the formal block

```text
B_a={x_(a,1),...,x_(a,s)}.                            (3.1)
```

Every exponent in the resulting finite same-`T` array is still a sum which
uses at most one element from each `B_a`.  The proof of Theorem 2.1 applies
word for word with `A` in place of `[N]`.

### Proposition 3.1 (higher depth does not enlarge the rolewise symmetry)

For any finite number of row families and any finite additive depth, a
role-preserving permutation of the primitive row entries preserves the
complete set of cell sums only if it maps every whole axis block `B_a` to
one whole axis block.  Consequently:

1. a row or column permutation is legal only when it acts synchronously on
   all roles in that physical axis;
2. an axis-parallel line is mapped to an axis-parallel line;
3. a rolewise perfect matching which sends the different entries of one
   line to different axes is a transversal selector, not a grid
   automorphism.

#### Proof

The incompatibility relation

```text
v~w  iff v and w are distinct generators which cannot occur in one cell
```

has equivalence classes exactly the blocks `B_a`.  The set of formal cell
sums determines this relation.  Every automorphism of the cell-sum set
therefore permutes the classes as whole blocks.  The three conclusions are
immediate.  QED.

This proposition covers an `N by N` array made from two replica families:
calling one family rows and the other columns does not change the
partition.  Commutativity exchanges the two complete summands in a cell;
it never exchanges the role-`i` entry of a row with the role-`j` entry of a
different row while keeping the remaining roles fixed.

---

## 4. Perfect matchings and the degree-one permanent coefficient

Retain the conditional iid bouquet.  Let the fixed observation channel in
role `i` have an output score `h_i` with

```text
E(h_i(Z_i)|Y_i)=f_i(Y_i),
int f_i dmu=0.                                        (4.1)
```

Put

```text
q(X)=E(product_i h_i(Z_i^1)|X),
D_N^pi=N^(-1)sum_(a=1)^N product_i h_i(Z_i^(pi_i(a))). (4.2)
```

For a deterministic tuple of permutations define the aligned fraction

```text
alpha(pi)=N^(-1)|{a:pi_1(a)=...=pi_s(a)}|.            (4.3)
```

The proper-product conditional marginals give the exact selector identity

```text
E(D_N^pi|X)=alpha(pi)q(X).                            (4.4)
```

Indeed a selected output row with more than one source label partitions
the roles into proper nonempty blocks; conditional independence between
source arms and (4.1) make its centered expectation zero.  This is the
finite perfect-matching form of the R-113/R-304 selector theorem.

For independent uniform permutations,

```text
E alpha(pi)=N^(1-s).                                  (4.5)
```

On the other hand, a genuine grid automorphism has `pi_1=...=pi_s`, hence

```text
alpha(pi)=1.                                         (4.6)
```

Thus the legal commutative symmetry and the desired random matching occupy
the two opposite coefficient regimes.

### Proposition 4.1 (exact permanent average)

For every deterministic observed array `z=(z_i^a)`,

```text
E_(pi_1,...,pi_s) D_N^pi(z)
 =product_(i=1)^s [N^(-1)sum_(b=1)^N h_i(z_i^b)],    (4.7)
```

where the permutations are independent and uniform.  In contrast,
averaging over the diagonal subgroup `Delta S_N` leaves `D_N^id`
unchanged pointwise.

#### Proof

For fixed output label `a`, the random indices `pi_i(a)` are independent
and uniform in `[N]`.  Average the product in (4.2), then average over `a`;
the result is (4.7).  A common permutation only reorders the `N` complete
summands in `D_N^id`.  QED.

Equation (4.7) is the relevant first permanent coefficient.  Multiplying
it by `N^(s-1)` restores its conditional mean, but not concentration.  In
the strict-soft parity example the unnormalized right side has typical
size `N^(-s/2)`.  The normalized noise therefore has size
`N^(s/2-1)`: it is nondegenerate for `s=2` and diverges for `s>2`.
Consequently the factor `N^(1-s)` cannot be divided out to obtain a
consistent bounded decoder.

There is one elementary statistic invariant under all deterministic
rolewise permutations:

```text
P_N(z)=product_(a=1)^N product_(i=1)^s h_i(z_i^a).    (4.8)
```

It uses each role entry once, so every `pi_i` merely reorders its factors.
It has replica degree `N`.  For soft parity signs observed through a fixed
BSC, if the matched one-arm parity has conditional mean `beta X` with
`0<|beta|<1`, then

```text
E(P_N|X)=(beta X)^N.                                  (4.9)
```

This tends exponentially to zero.  R-113's orbit formula is the general
version: rematching stores dependence in products over complete orbits of
the relative permutation group.  Random matchings move it away from
replica degree one; commutativity does not move it back.

---

## 5. Honest integer grids can be made collision-free

The formal calculation would be irrelevant if one-dimensional integer
addition forced collisions which identified the two incidence structures.
It does not.

For a row put

```text
g(m)=min_(i!=j)|p_i(m)-p_j(m)|,
D(m)=max_i p_i(m)-min_i p_i(m).                       (5.1)
```

### Lemma 5.1 (finite dominance realization)

Fix a depth `d` and `L>0`.  There are row indices `m_1,...,m_d`, chosen in
any prescribed cofinal order allowed by the replica construction, such
that all cell times

```text
tau(u)=sum_(a=1)^d p_(u_a)(m_a),       u in [r]^d,    (5.2)
```

are distinct and satisfy

```text
min_(u!=v)|tau(u)-tau(v)|>L.                          (5.3)
```

The assertion is valid for arbitrary signed row entries and in the
presence of stable affine relations within a row.

#### Proof

Choose the axes recursively.  After `m_1,...,m_(a-1)` have been fixed, let
`R_(a-1)` be the diameter of their finite partial-sum set.  Choose `m_a`
so late that

```text
g(m_a)>2R_(a-1)+L.                                   (5.4)
```

This is possible by (1.1).  If two depth-`a` sums use different labels in
the newest row, their newest-row difference has modulus at least `g(m_a)`;
the difference of their old partial sums has modulus at most `R_(a-1)`, so
their total difference exceeds `L`.  If the newest labels agree, cancel
them and use the induction hypothesis.  Increasing earlier separation
targets recursively gives (5.3) simultaneously at the final depth.
Only absolute values occur, so signs are immaterial.  A relation among
three or more entries in one row is irrelevant because a cell chooses only
one entry from that row.  QED.

Lemma 5.1 is the finite dominance diagonal used in R-172/R-226.  It shows
that an argument intended for arbitrary separated rows cannot use additive
collisions to enlarge `Delta S_N` to `S_N^s`.

---

## 6. A robust mixing finite-prefix stress

The preceding obstruction is algebraic.  We now record that it persists in
literal powers of mixing automorphisms and after fixed full-rank noise.

### 6.1 The ideal soft bouquet

Let `X` be a fair sign.  Conditional on `X=x`, let the arms be iid with

```text
P(Y^a=y|X=x)
 =2^(-s)(1+rho x product_(i=1)^s y_i),
0<|rho|<1.                                            (6.1)
```

Every proper role marginal is fair product.  Apply independent BSC noise
of fixed attenuation `alpha`, `0<|alpha|<1`, to every cell and call the
outputs `Z_i^a`.  Put

```text
beta=rho alpha^s,                                    (6.2)
D_N^id=N^(-1)sum_a product_i Z_i^a.                  (6.3)
```

Then

```text
E(D_N^id|X)=beta X,
E|D_N^id-beta X|^2=(1-beta^2)/N.                     (6.4)
```

If the roles are independently uniformly permuted and the permutations
are hidden, (4.4) and the Efron--Stein estimate give

```text
E|D_N^pi|^2
 <=2s^2/N
   +beta^2 N^(-s)[1+(N-1)^(2-s)] ->0.                (6.5)
```

Consequently, for the event

```text
E_N={|D_N|>|beta|/2},                                 (6.6)
```

Chebyshev's inequality gives

```text
P_mat(E_N)->1,
P_scr(E_N)->0.                                       (6.7)
```

In particular

```text
TV(P_N^mat,P_N^scr)->1.                              (6.8)
```

This is stronger, in this strict-soft test, than the positive lower bound
needed in R-300.  The separating event depends only on the complete-row
histogram and uses the fixed score `product_i z_i`; its normalization is
the same at every `N`.

### 6.2 Literal cyclic microstates

We use the following already audited finite-pattern theorem in its exact
scope.

* R-287, Theorem 2.1: every finite partition diagram of a pmp
  `Q^k direct_sum Zc`-action has, to arbitrary total-variation accuracy, a
  primitive finite-state Markov `Z`-model.  The sampling map is an exact
  homomorphism on the named finite-denominator lattice, sends the central
  generator to `1`, and makes distinct spatial labels arbitrarily far
  apart.
* R-295, Sections 4--5: rational strict-soft simplex-parity actions admit
  the finite conditional-replica diagrams used here.  Every prescribed
  finite family of replicas, orientations, rational roots, returned-source
  labels, and additive grids therefore has such cyclic microstates.  By
  varying-conjugate universality, each finite prefix may instead be placed
  in a conjugate of one prescribed all-orders-mixing zero-entropy
  automorphism, with fixed source events and exact integer inverse/return
  identities.  The conjugate is allowed to change with the prefix.

These hypotheses include the finite strict-soft bouquet (6.1), any fixed
number of its conditional replicas, and any fixed collection of sums of
the named spatial directions.

### Theorem 6.1 (finite same-`T` stress for desynchronization)

Fix

```text
s, rho, alpha, N,
a finite additive-grid depth D,
a finite list of orientations/replica diagrams,
a separation threshold L,
and eta>0.                                            (6.9)
```

There are an invertible transformation `T_eta` which is mixing of all
orders, one finite observable, and literal integer sampling powers such
that:

1. all named additive relations and sum-grid commutation identities are
   exact;
2. all distinct named spatial samples are separated by more than `L`;
3. the named bouquet and grid laws are within `eta` in total variation of
   their strict-soft model laws;
4. after applying the fixed BSC, the matched and hidden independently
   role-scrambled laws satisfy

   ```text
   TV(P_(N,eta)^mat,P_(N,eta)^scr)
      >=TV(P_N^mat,P_N^scr)-2eta.                    (6.10)
   ```

Moreover, for each finite request `T_eta` may be chosen conjugate to one
preassigned all-orders-mixing zero-entropy automorphism.

#### Proof

Include every named cell, sum, orientation, and replica in the finite
diagram supplied to R-287/R-295.  The sampling homomorphism makes every
additive relation exact.  Its separation clause gives item 2.  The
primitive finite-state Markov shift is invertible on its two-sided path
space and mixing of all orders, proving the first version of item 4's
ambient assertion.  R-295 Theorem 4.3 gives the conjugate version.

Apply the same independent BSC to the ideal and microstate diagrams.
Markov kernels contract total variation, so their observed matched laws
remain within `eta`.  Hidden role scrambling is another Markov kernel and
also contracts total variation.  The triangle inequality therefore gives

```text
TV(P_(N,eta)^mat,P_(N,eta)^scr)
 >=TV(P_N^mat,P_N^scr)
   -TV(P_(N,eta)^mat,P_N^mat)
   -TV(P_(N,eta)^scr,P_N^scr)
 >=TV(P_N^mat,P_N^scr)-2eta,                         (6.11)
```

which is (6.10).  QED.

Choose first `N` large in (6.8), then `eta` small.  Theorem 6.1 gives
finite literal sum grids of an all-orders-mixing automorphism for which the
matched/scrambled distance is arbitrarily close to one.  Hence no estimate
depending only on a fixed finite collection of additive identities,
proper marginals, separation, qualitative mixing assertions, and fixed
full-rank noise can imply the R-300 desynchronization condition uniformly
over systems.

This is not a counterexample to multiple mixing.  The automorphism,
conjugating coordinate, observable placement, and long sampling powers may
change when `N,D`, or the finite diagram grows.  A genuine failed row would
keep all of them inside one fixed standard system.  Theorem 6.1 identifies
that constant placement, rather than finite cyclic ancestry, as the only
origin information not present in the stress.

---

## 7. Exact boundary of the attempted proof

For the genuine fixed-`T` replica construction the licensed order is

```text
fix N and every finite grid/test;
choose the finitely many graph scales in their nested order;
take the graph limits;
then let N grow.                                      (7.1)
```

At every fixed `N`, this gives the conditional bouquet and therefore the
positive R-304 separation.  Lemma 5.1 permits the finite physical sites to
be simultaneously collision-free.  Exact commutativity has already been
used, and Theorem 2.1 proves that it supplies only the diagonal axis group.

To derive R-300 from an auxiliary grid one would need an estimate which is
uniform simultaneously over

```text
the growing decoder D_N,
the S_N^s family of role matchings,
and the moving finite source tables created by the other grid axes.     (7.2)
```

Ordinary mixing through order `s` controls each fixed finite list of fixed
observables.  It gives no estimate uniform in (7.2).  More importantly,
Theorem 6.1 shows that no such uniform estimate can be a consequence of
any bounded finite prefix of the additive graph language: every prefix is
realized, to arbitrary accuracy, while the degree-one separation remains.

The first genuinely new datum would therefore have to be a
constant-automorphism compactness or norm-retention statement coupling
unboundedly many prefixes on one fixed diagonal source algebra.  If that
statement implied

```text
TV(P_N^mat,P_N^scr)->0,                              (7.3)
```

then R-300 would kill every nonzero top response.  Thus (7.3) is not a
routine row/column or permanent identity: in the least-order setting it is
already an order-reduction theorem.

---

## 8. Quantifier and adversarial audit

1. **Fixed channel.**  `alpha`, the output alphabet, and the score in
   (6.3) are fixed before `N` and every graph limit.  No vanishing-noise
   diagonal is used.
2. **Ordinary finite graph limits.**  For each fixed `N,D` only finitely
   many cell laws are requested.  The microstate approximation is in
   ordinary finite-dimensional total variation.
3. **Negative times.**  Lemma 5.1 and all sampling statements use absolute
   differences.  A common translation is unnecessary.
4. **Additive collisions.**  No algebraic independence of the original row
   is assumed.  Dominance makes the selected finite cell times distinct.
5. **Perfect matchings.**  A transversal is never called a line.  Theorem
   2.1 proves exactly when a role matching extends to a grid automorphism.
6. **Hidden permutations.**  The permutations in the scrambled experiment
   are averaged and not revealed.  Revealing them would trivially recover
   the original matching and is not R-300's experiment.
7. **Complete-row versus role histograms.**  `D_N` is a statistic of the
   complete-row histogram.  Equation (4.7) is its projection to the
   separate-role histogram algebra.  These two sigma-algebras are not
   identified.
8. **Degree bookkeeping.**  The matched decoder has replica degree one.
   The full-product invariant (4.8) has degree `N`.  Noise damping of the
   latter does not damp the former.
9. **Mixing approximants.**  Every finite-prefix model in Theorem 6.1 is
   itself mixing of all orders.  The theorem changes the automorphism or
   its conjugating placement with the prefix and is not a single-system
   counterexample.
10. **No circular conclusion.**  No pairwise-independent joining is called
    product, no nested limits are exchanged, and (7.3) is explicitly not
    asserted.  Proving it from one fixed `T` would be the missing theorem,
    not a consequence established in this note.

The strongest new lemma is Theorem 2.1 together with its finite-prefix
stress Theorem 6.1: independent role desynchronization is not contained in
the exact symmetry of any finite additive sum grid, and every finite
attempt to add it is defeated inside literal powers of an all-orders-mixing
automorphism.  The route is blocked until a genuinely infinite
constant-`T` mechanism attacks the replica-degree-one incidence sector.
