# R-122: adaptive scale diagonals and the cancellation--factorization fork

## 0. Outcome

This round tests a genuinely triangular use of qualitative mixing.  Start
with a bad separated row, freeze every finite observable and decoder built
from the rows already selected, and only then choose the next row far enough
to beat all of their mixing thresholds.  The order of choices is legitimate
and gives two useful exact conclusions.  It does not, by itself, lower the
order of a soft dependence.

The main results are as follows.

1. **Past-threshold thinning.**  A new separated row can be chosen so that
   every translate of every previously fixed finite network by any of its
   edge differences is pairwise independent up to a prescribed error.  This
   is an ordinary, not Cesaro, estimate and is valid for signed and
   interlaced rows.  It controls only translates of fixed networks.  It does
   not control the grouped moving petal formed from two or more coordinates
   of the new row.
2. **Exact diagonal adversary.**  On the fair Bernoulli shift one can choose
   superlacunary scales `L_j` recursively so that scale `L_j` beats every
   threshold named before stage `j`, while the newly created two-site block
   event `B_j={X_0=X_(L_j)=1}` satisfies

   ```text
   mu(B_j intersect T^(-L_j)B_j)-mu(B_j)^2=1/16.       (0.1)
   ```

   Thus the self-dependent collision shift can fail by a fixed amount even
   in a Bernoulli system although it tends to infinity and dominates all old
   thresholds.
3. **Fixed-modulus Laurent reduction.**  In the homogeneous sign model,
   reduce all later row polynomials modulo one earlier row polynomial `p`.
   After thinning, their residues are constant.  If two later rows are
   separated by a freely chosen large shift in one fixed congruence class,
   mixing factors their soft means and their sum is in the ideal `(p)`, but
   its boundary has `2r` sites.  Aligning the rows cancels sites and gives at
   most `2r-2` boundary sites, but the aligning shift is self-dependent and
   mixing supplies no estimate for the product.  For `r=3` this is the exact
   six-site versus four-site fork.
4. **Recursive typed-support invariant.**  Represent a multiplicative
   certificate by a binary tree.  At a node whose two operands are already
   fixed, a fresh shift can be chosen beyond the mixing threshold and outside
   the finite set of shifts causing a typed collision.  The expectation then
   factors, but typed support weight adds exactly.  Hence every tree all of
   whose analytic steps are justified by fresh qualitative mixing has final
   weight equal to the sum of its leaf weights.  A bounded endpoint
   certificate must contain a collision node.  At that node the admissible
   shift belongs to a finite set determined by the moving operands, so the
   needed diagonal factorization is not a consequence of mixing.  Formula
   (0.1) shows that this is a real quantifier failure, not merely an absent
   rate estimate.
5. **Sparse innovations.**  Once a row statistic is fixed, freely translated
   copies can be placed recursively with nearly product joint law.  This can
   create one independent finite-partition innovation per chosen row, but the
   placement can be arbitrarily sparse.  Every mixing zero-entropy system has
   maximal entropy along such a recursively selected sparse sequence.  No KS
   entropy is produced without an orbit-density estimate.
6. **The one licensed collision.**  The fixed-anchor replica theorem does
   control the product of two rows sharing their anchor.  If the top kernel is
   `q(x)`, two conditionally independent rows give `int |q|^2 dmu>0` after
   the common anchor cancels.  Their `2(r-1)` remote sites remain exposed.
   Thus the origin-sensitive collision that is presently available raises
   order from `r` to `2r-2`; it does not descend to two sites.

The result is a precise obstruction to the triangular **multiplicative or
Laurent certificate** mechanism, not a claim that every possible adaptive
argument has been excluded.  Reopening this route requires a new
one-generator identity which licenses sufficiently many self-dependent
collision shifts, or a density theorem which turns the safe sparse
innovations into ordinary time entropy.

## 1. Normalization and the valid triangular thinning

Let `T` be mixing and let

```text
F_m={n_0(m),...,n_(r-1)(m)} subset Z,
min_(i!=j)|n_i(m)-n_j(m)| -> infinity.                 (1.1)
```

Common translation of a row does not change its correlation.  Normalize

```text
n_0(m)=0.                                             (1.2)
```

Then every nonzero coordinate and every edge difference escapes in absolute
value.  Negative coordinates and changes in their order are allowed.

A *past network* means any bounded measurable function fixed after finitely
many earlier rows, shifts, products, conditional expectations onto finite
partitions, and finite-valued decoders have been fixed.  It may be very
complicated; the only important word is fixed.

### Lemma 1.1 (finite past-threshold package)

Let `G_1,...,G_K,H_1,...,H_K in L^infinity(mu)` be fixed, let `C` be a
finite set of integers, and let `epsilon>0`.  For all sufficiently large
`m`, simultaneously for every `k`, every `c in C`, and every `i!=j`,

```text
| int G_k U^(n_i(m)-n_j(m)+c)H_k dmu
   -int G_k dmu int H_k dmu | <epsilon.               (1.3)
```

The same assertion holds cell by cell for any finite list of pairs of
finite partitions.  Consequently an arbitrary sequence of finite
past-network packages and accuracies `epsilon_j>0` admits a recursively
chosen subsequence `m_j` on which every package has its requested error.

**Proof.**  For fixed `i!=j` and `c`,

```text
|n_i(m)-n_j(m)+c|
 >=|n_i(m)-n_j(m)|-|c| -> infinity.                   (1.4)
```

Mixing for bounded functions gives (1.3).  There are only finitely many
requirements.  For finite partitions apply the set form to every pair of
atoms.  At stage `j`, everything in the package is already fixed; choose
`m_j` in the remaining tail beyond the maximum of the finitely many
thresholds.  QED.

The permitted shifts in Lemma 1.1 are edge forms plus fixed offsets.  One
must not replace them by arbitrary integer linear forms in the row.  For
example,

```text
F_m={0,s_m,-s_m},       s_m->infinity,                 (1.5)
```

is separated but its two nonzero coordinates sum to zero.  This elementary
example will matter whenever Laurent reduction creates sums rather than
edge differences.

### Corollary 1.2 (pairwise laws of copies of an old network)

Let `Q` be one fixed finite partition generated by past networks.  After a
choice as in Lemma 1.1, every two partitions among

```text
U^(-n_0(m))Q,...,U^(-n_(r-1)(m))Q                     (1.6)
```

have joint law arbitrarily close to the product law.  Nothing in the proof
identifies the joint law of all `r` copies.  A noisy parity joining is the
finite probability model showing that pairwise product laws do not determine
that joint law.

This is the first exact boundary of the triangular proposal.  It lets the
new row defeat all old **two-block** tests, but the row may create one new
top-only coupling of the old network.

## 2. Order three: the grouped moving petal remains outside the package

At a failed third-order correlation one may work, after finite symbolic and
centered-tensor reduction, with fixed bounded centered functions `f_0,f_1,
f_2` and integers `(a_m,b_m)` satisfying

```text
|a_m|, |b_m|, |a_m-b_m| -> infinity,
| int f_0 U^(a_m)f_1 U^(b_m)f_2 dmu | >=delta>0.      (2.1)
```

Define the moving petal

```text
P_m=(U^(a_m)f_1)(U^(b_m)f_2).                         (2.2)
```

For every fixed past network `G`, Lemma 1.1 controls its pair correlations
with a fixed function translated by `a_m`, by `b_m`, or by `b_m-a_m`.
It does not say

```text
int f_0 P_m dmu - int f_0 dmu int P_m dmu ->0,        (2.3)
```

because `P_m` is created only after the same row `(a_m,b_m)` has been
chosen.  Indeed (2.1) says precisely that (2.3) can remain nonzero.

Trying to choose `a_m` and then `b_m` successively does not repair the
quantifier.  The given bad sequence supplies the pair `(a_m,b_m)` as one
bundled choice.  Pairwise separation gives no cofinal fiber of admissible
`b` after a prescribed `a` has been fixed.  A subsequence chooses among
already bundled pairs; it does not turn them into two independently
selectable parameters.

There is a valid different construction.  Fix one earlier row statistic
`E`.  Choose `h_1` large enough to factor `E` from `U^(h_1)E`; after that
product is fixed, choose `h_2` large enough to factor it from
`U^(h_2)E`, and so on.  This creates a genuinely iterated independent
family.  Its coefficient uses hybrid directions chosen from different
stages, not the trinomial `1+u^(a_m)+u^(b_m)` of any one bad row.  Section 5
shows why the resulting freedom prevents algebraic cancellation.

## 3. A fixed-system adversarial schedule for moving thresholds

The self-dependence in (2.2) cannot be dismissed as an issue caused by slow
mixing.  It occurs in the fair Bernoulli shift, where disjoint coordinate
blocks are exactly independent.

Let `(X_t)_(t in Z)` be iid fair bits and let `T` be the shift.  Recursively
suppose a finite collection of old networks and all thresholds requested by
an adaptive procedure have been fixed.  Choose `L_j` larger than all those
thresholds and larger than any prescribed growth function of
`L_1,...,L_(j-1)`.  Put

```text
B_j={X_0=1, X_(L_j)=1}.                               (3.1)
```

Then

```text
mu(B_j)=1/4,
mu(B_j intersect T^(-L_j)B_j)=1/8,                   (3.2)
```

because the intersection requires the three bits at `0,L_j,2L_j` to be
one.  Therefore (0.1) holds for every `j`.

Every `L_j` may beat every mixing threshold of every old network.  The new
event `B_j`, however, contains `L_j` in its own definition.  Its collision
shift `L_j` is not a large shift of one fixed event as `j` varies.

The same example works with blocks of any fixed size `q>=2`:

```text
B_(j,q)={X_0=X_(L_j)=...=X_((q-1)L_j)=1},             (3.3)

mu(B_(j,q) intersect T^(-L_j)B_(j,q))-mu(B_(j,q))^2
 =2^(-(q+1))-2^(-2q)>0.                              (3.4)
```

Thus a growing overlap network can retain a fixed diagonal error in an
all-order mixing system.  This is not a multiple-mixing counterexample: the
sets in (3.1) and (3.3) move with `j`.  It is an exact counterexample to the
inference

```text
|h_j|->infinity and all old thresholds are beaten
  => the j-th newly built block factors at h_j.        (3.5)
```

The scales can be positive, negative after reflection, alternating, or
superlacunary.  No rate of mixing is being hidden.

## 4. What the free translations do give: sparse innovations

There is an exact adaptive independence lemma in the opposite order of
choices.

### Lemma 4.1 (adaptive independent placement)

Let `P_1,P_2,...` be finite measurable partitions.  The partition `P_j`
may be selected after `c_1,...,c_(j-1)` have been fixed, but it must be
fixed before `c_j` is chosen.  Given summable positive errors
`epsilon_j` and arbitrary lower bounds `M_j`, there are integers `c_j`
with `|c_j|>=M_j` such that

```text
H(U^(-c_j)P_j | join_(i<j)U^(-c_i)P_i)
 >=H(P_j)-epsilon_j.                                  (4.1)
```

Equivalently, the joint finite-dimensional law at every stage can be made
arbitrarily close to the product of the selected one-partition laws.

**Proof.**  At stage `j`, the preceding join is one fixed finite partition
`Q_j`.  Mixing gives cell-by-cell convergence of
`Q_j vee U^(-c)P_j` to the product joint law as `|c|->infinity`.
Continuity of finite-alphabet conditional entropy gives (4.1), and `c` may
also be required to exceed `M_j`.  QED.

If `P_j=sigma(E_j)` is generated by a fixed row-error statistic selected at
stage `j`, Lemma 4.1 produces almost independent translated row errors.
Their entropy satisfies

```text
H(join_(j<=N)U^(-c_j)P_j)
 >=sum_(j<=N)H(P_j)-sum_(j<=N)epsilon_j.              (4.2)
```

This is a genuine new innovation per selected row whenever the one-row
entropies are bounded below.  It is not ordinary entropy production.  The
lower bounds `M_j` are arbitrary, so the selected sites and the supports of
the row blocks can have zero density faster than any prescribed rate.

For comparison, taking one fixed nontrivial partition `P_j=P` in a mixing
zero-KS-entropy system still permits

```text
lim_(N->infinity) N^(-1)
 H(join_(j<=N)U^(-c_j)P)=H(P).                        (4.3)
```

This is maximal sequence entropy along a sparse sequence and is fully
compatible with `h_mu(T)=0`.  Therefore the second hoped-for output of the
triangular construction, an independent entropy innovation, needs a
separate positive-density or bounded-span theorem before it contradicts
the Pinsker reduction.

## 5. Reducing a later row modulo one earlier Laurent network

This section treats the homogeneous binary sign model exactly.  It is the
setting in which a proposed reduction modulo an earlier network is
strongest.  Let `X_t in {+-1}` be a stationary sign process.  For
`a in F_2[u,u^(-1)]`, set

```text
C_a(x)=product_(k in supp a) X_k(x).                  (5.1)
```

Then

```text
C_(a+b)=C_a C_b,
C_(u^h a)=U^h C_a.                                   (5.2)
```

After a monomial rebase, fix an earlier polynomial

```text
p in F_2[u],       p(0)=1,       deg p=d>=1.          (5.3)
```

The class of `u` is a unit in the finite ring

```text
A_p=F_2[u]/(p).                                       (5.4)
```

Let `L=L(p)>=1` be its finite multiplicative order.  Thus

```text
u^L=1 mod p,       equivalently p divides 1+u^L.      (5.5)
```

### Lemma 5.1 (constant-residue subsequence)

For every sequence of finite row polynomials `p_m`, there is an infinite
subsequence on which `[p_m] in A_p` is constant.  If every row has been
normalized to contain the anchor monomial `1`, then for two rows on this
subsequence

```text
p_j+p_k in (p),             |p_j+p_k|<=2r-2           (5.6)
```

when `|p_j|=|p_k|=r`.  Here `|a|=|supp a|`.

**Proof.**  The ring `A_p` is finite, so one residue repeats infinitely
often.  Equal residues give divisibility in (5.6), and the two anchor
monomials cancel.  QED.

The divisibility in (5.6) is exact, but it gives no estimate for

```text
int C_(p_j+p_k)dmu=int C_(p_j)C_(p_k)dmu.             (5.7)
```

The two rows are aligned at their anchor.  Even fixed nonzero individual
means do not in general bound (5.7) away from zero in the soft regime.
Explicitly, for `0<rho<=1/2` the two-sign law

```text
P(A=a,B=b)=1/4(1+rho a+rho b)                         (5.7a)
```

has `E A=E B=rho` and `E(AB)=0`.  Thus the lost estimate is not a
consequence of positivity or of the two marginal biases.

There is a complementary estimate with the correct analytic choice order.

### Theorem 5.2 (safe congruence shift doubles the boundary)

Fix two row polynomials `p_j,p_k` from the constant-residue subsequence.
For every `c in L Z`,

```text
p_j+u^c p_k in (p).                                   (5.8)
```

Moreover, along `|c|->infinity` inside `L Z`,

```text
int C_(p_j+u^c p_k)dmu
 ->int C_(p_j)dmu int C_(p_k)dmu.                     (5.9)
```

The shift `c` may be chosen outside the finite collision set

```text
D_(j,k)={a-b:a in supp p_j, b in supp p_k}.           (5.10)
```

For such a choice,

```text
|p_j+u^c p_k|=2r.                                     (5.11)
```

**Proof.**  Since `u^c=1` in `A_p`, the two residues in (5.8) cancel.
Equation (5.2) and mixing give (5.9), because both row functions are fixed
before `c` is sent to infinity.  The arithmetic progression `L Z` is
unbounded in both directions, while (5.10) is finite.  Outside it the two
supports are disjoint, which gives (5.11).  QED.

For `r=3`, Lemma 5.1 and Theorem 5.2 give the exact fork

```text
aligned:       ideal relation with at most 4 boundary sites,
safe shifted:  factorized ideal relation with exactly 6 boundary sites.
                                                               (5.12)
```

There is a completely explicit separated family already in the zero
residue class.  Take

```text
p=1+u+u^2,       p_j=1+u^(3A_j+1)+u^(3B_j+2),        (5.13)
```

where `A_j,B_j` are chosen recursively so that `A_j->infinity`,
`B_j-A_j->infinity`, every new **remote** marked time is arbitrarily far
from the finite previous set of remote marked times, and all finite
gap-coincidence equations between different rows are avoided.  (The anchor
at zero is deliberately common to every row.)  Since `u^3=1 mod p`, every
`p_j` is divisible by `p`, while every row and every selected cross-row
marked-time family can be made pairwise separated apart from that common
anchor.  The quotient
supports grow with the scale: before the first remote numerator coefficient,
long division by `1+u+u^2` repeats the coefficient word `110`, so the
quotient already has at least `2A_j` nonzero terms.  Thus even exact
membership of every later
row in one fixed earlier ideal does not supply an expectation for the long
product of earlier error checks.

One may try to choose a collision shift and a congruence shift
simultaneously.  After stabilizing each role time modulo `L`, a difference
between matching role times is indeed in `L Z`.  But that difference is a
single value determined by the newly selected moving row.  Its magnitude
tending to infinity does not imply (5.9); the Bernoulli schedule in Section
3 is the exact diagonal warning.

To reduce two trinomials to a binomial, their translated supports must share
two sites.  Equivalently, two of their internal gaps must agree.  An
arbitrary separated sequence need not contain such a pair.  For instance a
strongly Sidon or sufficiently superlacunary choice of all marked gaps
prevents it.  A single translation then gives at most the anchor
cancellation in (5.6).

Theorem 5.2 is the strongest unconditional output of fixed-modulus
reduction.  It produces a nonzero, bounded-*arity* boundary in the ideal of
one old check, but the arity is `2r`, which is above the failed order rather
than below it.  Iterating the safe construction continues to add boundary
sites.

## 6. The recursive typed-support invariant

Laurent polynomials can incorrectly cancel observables of different roles.
The exact bookkeeping uses a free typed module.  Let `Theta` be a finite set
of observable types and put

```text
M_Theta=direct_sum_(theta in Theta)
          F_2[u,u^(-1)] e_theta.                      (6.1)
```

For

```text
v=sum_(theta,t)v_(theta,t)u^t e_theta                 (6.2)
```

define its typed weight

```text
w(v)=|{(theta,t):v_(theta,t)=1}|.                     (6.3)
```

Given sign observables `X^theta` with `(X^theta)^2=1`, define

```text
C_v=product_((theta,t):v_(theta,t)=1)U^t X^theta.     (6.4)
```

Then `C_(v+w)=C_v C_w`.  Two occurrences cancel only when both their time
and their type coincide.

For fixed `v,w`, define the finite collision set

```text
D(v,w)={a-b:
  u^a e_theta occurs in v and u^b e_theta occurs in w
  for some theta}.                                   (6.5)
```

### Lemma 6.1 (safe node)

After `v,w` have been fixed, for every `epsilon>0` and every lower bound
`M`, there is an integer `h` such that

```text
|h|>=M,       h notin D(v,w),                         (6.6)

|int C_v U^h C_w dmu-int C_v dmu int C_w dmu|
 <epsilon,                                               (6.7)

w(v+u^h w)=w(v)+w(w).                                 (6.8)
```

**Proof.**  Mixing gives (6.7) on a cofinite tail.  The collision set is
finite, so `h` can also satisfy (6.6).  The two typed supports are then
disjoint, proving (6.8).  QED.

Call a finite rooted binary tree a *fresh-shift mixing tree* if its leaves
are typed patterns, and at every internal node the two child patterns are
first fixed and the translation of the right child is then chosen using
Lemma 6.1.  The pattern at the node is the sum of the left pattern and the
translated right pattern.

### Theorem 6.2 (adaptive support conservation)

For every fresh-shift mixing tree with leaves `v_1,...,v_N`,

```text
w(v_root)=sum_(j=1)^N w(v_j).                         (6.9)
```

The shifts can be chosen recursively so that the expectation at every node
is within a prescribed error of the product of the expectations of its
children.  Consequently, if a proposed tree starts with total leaf weight
`W` and ends with typed weight at most `K<W`, at least one internal node is
not a fresh-shift mixing node.  Its shift must belong to the finite
collision set of its two already assembled operands.

**Proof.**  Equation (6.9) follows by induction from (6.8).  At each node
there are only finitely many requirements inherited from the already fixed
subtree, so (6.7) may be imposed with any prescribed error.  If the root
weight is smaller than the total leaf weight, additivity must fail at some
node, which by (6.5)--(6.8) means that its shift is a collision shift.  QED.

This is the exact cancellation--factorization fork:

```text
fresh cofinal shift  => ordinary mixing factorization, no cancellation;
typed cancellation  => self-dependent finite shift set, no mixing limit.
                                                               (6.10)
```

Across a sequence of growing operands, selected collision shifts may tend
to infinity.  That is only a diagonal assertion with moving functions.
Section 3 supplies one fixed Bernoulli system on which the asserted
factorization fails by a constant at every stage.

### Corollary 6.3 (no fully fresh bounded endpoint certificate)

Suppose every leaf is an `r`-site homogeneous row check.  A multiplicative
certificate all of whose expectation factorizations are justified by fresh
qualitative-mixing shifts has root weight `Nr`.  It cannot be a two-site or
uniformly bounded-site endpoint relation as `N->infinity`.

For typed roles the conclusion is stronger, since spatial coincidence of
two different types does not cancel.  For a formal certificate

```text
q p=1+u^D                                             (6.11)
```

the translated copies of `p` indexed by `supp q` must therefore contain
collision nodes.  Ordinary mixing controls products of freely separated
copies of `C_p`; it does not control the aligned error product needed by
(6.11).  A bound on the certificate weight alone does not change this
choice-order issue.

The theorem concerns multiplicative sign/Laurent certificates.  It does not
assert that every nonlinear conditional-expectation or operator-algebraic
construction is a tree of this form.  Any such broader construction must,
however, identify the new operation which replaces the collision nodes in
(6.10).

## 7. General order and the fixed-anchor exception

Let `r=s+1` be a least failed order.  The audited fixed-anchor replica
theorem gives an equivariant kernel `x |-> eta_x` on `s` remote roles and,
for suitable centered bounded role functions `f_1,...,f_s`,

```text
q(x)=int product_(i=1)^s f_i(y_i)d eta_x(y)
      is not identically zero.                        (7.1)
```

After a hereditary reindexing, every fixed number of remote rows becomes
conditionally iid with law `eta_x`.  If `Y^1,Y^2` are two such rows, then

```text
E[ product_i f_i(Y_i^1)
   conjugate(product_i f_i(Y_i^2)) | x]=|q(x)|^2,

E product_i f_i(Y_i^1)
   conjugate(product_i f_i(Y_i^2))
 =||q||_2^2>0.                                        (7.2)
```

At finite graph stages the two original rows share the same anchor.  If the
full row witnesses are written in the homogeneous sign form and include the
same anchor sign, multiplying them cancels that anchor.  Equivalently, one
may omit the explicit anchor and read (7.2) as the conditional second moment
of the two remote petals over their common base point.  Formula (7.2) is
therefore one genuine origin-sensitive collision whose expectation is
controlled without a moving-block mixing estimate.

The reindexing simultaneously makes all `2s` remote marked times pairwise
separated.  Hence no remote occurrence cancels, and (7.2) is a pure
`2s=2r-2`-site coefficient.  For `r=3` it is a four-point coefficient.
For arbitrary `r` it raises the order from `r` to `2r-2`.

In the homogeneous sign sector there is an exact invariant for every
further multiplication of these licensed two-row collisions.  Put

```text
W_a=product_(i=1)^s f_i(Y_i^a) in {+-1},
E_(ab)=W_a W_b.                                       (7.3)
```

For a finite graph `G=(V,E)`, pointwise

```text
product_({a,b} in E) E_(ab)
 =product_(a in boundary G)W_a,                       (7.4)
```

where `boundary G` is the set of odd-degree vertices.  Conditional iid
replication gives

```text
E[product_(e in E)E_e | x]=q(x)^|boundary G|.         (7.5)
```

Thus a cycle product is one, and multiplying two adjacent licensed edges
merely replaces them by the edge joining their other endpoints.  By the
handshaking lemma every boundary has even cardinality.  The smallest
nonconstant replica boundary has two complete remote rows and therefore
`2s` physical role occurrences.  This parity obstruction is pointwise at
every finite graph stage; it is not a weak-limit artifact.

More generally, `N` conditional replicas give powers of the top kernel.
Even powers are nonnegative, but their formal remote support has `Ns`
typed occurrences.  Rolewise rematching does not lower this count: a hybrid
row using more than one replica label has zero top conditional mean, while
the product over a closed permutation orbit is pointwise the same product
of complete source rows.  The selector has moved to higher replica order.

Thus the common anchor is an exception to the fresh-tree obstruction, but
it licenses only one cancellation per matched collection.  To reach two
sites one still needs many remote collision identities.  A superlacunary
reindexing can make all those prospective coincidences absent.  No such
additional licensed collision follows from past-threshold thinning.

The general-order analogue of Section 2 is also exact.  A new bad row has
`s` remote coordinates bundled together.  Lower-order mixing controls every
proper subfamily and every pair of old networks translated by row edges.
It does not factor the complete moving `s`-role petal from the anchor.  That
missing factorization is precisely the order-`r` defect.

## 8. Stress tests

### 8.1 Projective/Singer common-syndrome model

In the R-120 model on the nonzero vectors of `F_2^d`, every projective line
is a three-site row, all distinct coordinate pairs are product, and every
line syndrome is the same sign `Z`, with `E Z=rho`.  Two aligned line
syndromes satisfy

```text
E(S_e S_f)=1,          E S_e E S_f=rho^2.             (8.1)
```

Eliminating a shared vertex between two lines produces a four-site circuit,
not a pair.  This is exactly the collision branch of (6.10): the product is
algebraically smaller, but it does not factor.  Placing two line checks by a
fresh independent translation would factor their means, but their disjoint
boundary has six sites.

The recurrence state has dimension `d` and the Singer period is `2^d-1`.
Reducing later lines modulo the common recurrence therefore gives complete
syndrome redundancy with a certificate whose order and period grow with the
stage.  It supplies neither a bounded collision tree nor an orbit-density
innovation.  The model is finite and nonmixing and is used only to test the
static algebra/information inference.

### 8.2 Finite Gibbs-prefix models

For every finite collection of the projective line filters, the R-120
finite-range Gibbs construction gives one primitive mixing Markov law with
all proper row moments exactly zero and all selected top moments at least

```text
1-(log 2)/beta.                                       (8.2)
```

The entropy can be made arbitrarily small and positive.  Hence no
contradiction that uses only a fixed number of triangular rows, their exact
proper moments, and their soft biases can be uniform over mixing systems.
The interaction range, recurrence order, and mixing thresholds are allowed
to deteriorate with the finite stage.  This does not refute a theorem about
one fixed infinite system; it rules out treating the passage from every
finite triangular prefix to one common infinite mixing law as compactness.

### 8.3 Polynomial phases

In the R-112 zero-entropy affine toral model, all bad scales live in one
system and their compatibility is carried by a fixed Kronecker eigenphase.
After a finite Laurent elimination, a nonconstant surviving residue is an
eigencharacter.  Thus the desired triangular dichotomy is valid in that
special class:

```text
new polynomial coefficient, or a fixed compact phase.              (8.3)
```

Mixing would exclude the second branch.  What is special is the finite
polynomial-phase module, which turns every moving decoder into a harmonic
of one fixed finite-dimensional state.  An arbitrary mixing zero-entropy
process can have growing remote-tail decoders with no eigenfunction.  The
step from generic soft row redundancy to (8.3) is an inverse theorem, not a
consequence of the triangular choice order.

### 8.4 Tensor-code and replica kernels

The all-dimensional tensor-code model `W^(tensor d)` has exact compatible
axis-line syndromes, product proper faces, and an iid open core.  Adding a
new abstract tensor direction after every earlier finite diagram has been
fixed does not destroy the common top code coordinate.  Static triangular
extendibility therefore does not imply a fresh one-dimensional entropy
innovation.

In the soft replica kernel

```text
P(Y=y|Z=z)=2^(-s)(1+rho z product_i y_i),             (8.4)
```

complete-row parities are noisy observations of the same secret `Z`.
Given `Z`, new rows contain fresh noise; unconditionally, the information
they add about `Z` eventually saturates at `H(Z)`.  Every proper role
coalition remains independent of `Z`.  This separates private entropy
innovation from descent of the top dependence.

At `rho=1` every complete-row syndrome equals `Z`, so there is no syndrome
innovation after the first row although all proper faces remain product.
At `0<rho<1`, iid row noise gives linear replica entropy but no ordinary-time
density.  Both cases obey the support-growth and rematching formulas in
Section 7.  These kernels lack the required one-orbit provenance; they test
only deductions made from the triangular replica identities themselves.

## 9. Quantifier and convergence audit

1. **Ordinary limits.**  Lemmas 1.1, 4.1, 6.1, and Theorem 5.2 choose one
   integer beyond a finite threshold at each stage.  They use no averaging,
   density-one exceptional set, IP-limit, or Cesaro convergence.
2. **Signed times.**  All estimates use absolute values of edge differences.
   Laurent monomial rebasing handles negative exponents.  Congruence classes
   `L Z` are unbounded in both directions.
3. **Arbitrary slowness.**  No function bounds a mixing threshold.  Every
   next scale is chosen only after the finite old package is fixed.  The
   Bernoulli schedule shows that even the fastest possible block mixing does
   not control a new block at its own overlap displacement.
4. **No bundled-coordinate factorization.**  A row's pairwise separation is
   never used to assert joint independence of all its coordinates.  The
   grouped petal is kept as a moving observable.
5. **No entropy-density exchange.**  The entropy gain in (4.2) is normalized
   by the number of selected blocks, not by the length of their integer
   span.  No positive KS entropy is claimed.
6. **No pairwise-independent-joining assumption.**  The Singer, parity, and
   tensor-code models are retained precisely because their proper marginals
   are product while their full laws are not.
7. **Scope of the no-go theorem.**  Theorem 6.2 excludes only certificates
   whose analytic control is assembled from multiplicative sign identities
   and fresh twofold-mixing factorizations.  It does not label a different
   nonlinear or operator mechanism impossible.
8. **All finite orders.**  The edge-threshold lemma and typed-support theorem
   hold for every fixed `r`.  The explicit order-three calculation is not
   promoted by an unjustified induction; Section 7 separately gives the
   `2r-2` replica formula and graph-boundary invariant for general `r`.

## 10. Exact frontier

The adaptive order of choices is useful, but it creates a strict trilemma.

```text
(A) choose a fresh shift after fixing the network:
      expectation factors, typed boundary weight adds;

(B) choose a shift which cancels the boundary:
      the shift is self-dependent, ordinary mixing gives no diagonal bound;

(C) keep the fresh independent innovations:
      their orbit locations may have zero density, so KS entropy need not grow.
                                                               (10.1)
```

Fixed-anchor off-diagonal origin supplies one controlled instance of (B),
but it leaves `2r-2` remote sites.  Fixed-modulus reduction supplies exact
ideal membership, but safe shifts double rather than lower the boundary.

A materially new reopening mechanism must prove at least one of the
following from the common cyclic-power origin:

1. a family of remote collision shifts whose products are controlled even
   though each shift is determined by its moving operands;
2. a recursive endpoint certificate in which the number of uncontrolled
   collision nodes is uniformly bounded and their soft error is summable;
3. a positive-density bound for the safe innovations in their actual
   integer span; or
4. a finite-dimensional state/inverse theorem, analogous to the polynomial
   eigenphase calculation, derived for an arbitrary off-diagonal cluster.

Merely thinning so that every new row defeats all earlier thresholds gives
none of these four statements.  The triangular multiplicative/Laurent route
is therefore blocked exactly at the self-dependent collision nodes, while
the sparse-entropy route is blocked exactly at orbit density.
