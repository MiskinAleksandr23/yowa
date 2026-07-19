# R-316 — Exchangeable arrays, role rematching, and sparse graph provenance

## 0. Exact outcome

Let `T` be a mixing automorphism, let `r>=3`, and suppose that along a
normalized pairwise-separated row

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)| -> infinity                 (0.1)
```

the laws of

```text
(T^(p_0(m))x,...,T^(p_(r-1)(m))x),    x distributed as mu,             (0.2)
```

have a nonproduct cluster `lambda`.  At a least failed order, every proper
marginal of `lambda` is the corresponding product marginal.

This note tests whether finite or infinite exchangeability can turn this
cluster into a dissociated array to which de Finetti or Aldous--Hoover
forces product.  The exact outcome is:

1. If `lambda` were the `r`-marginal of exchangeable laws of arbitrarily
   large lengths, with their two-coordinate marginals equal to `mu^2`, then
   `lambda=mu^r`.  Projective consistency is unnecessary.  A quantitative
   bound for bounded product tests is proved in Theorem 2.2.
2. A stronger colored version is also decisive.  If replicas of each role
   form a jointly **separately exchangeable** family under independent
   permutations of the replica labels, and two distinct replicas in each
   role are independent, then all roles and replicas are mutually
   independent.
3. These decisive symmetries are not supplied by one orbit.  Common time
   shifts give diagonal invariance, and a permutation of the `r` times
   carries `lambda` to a permuted cluster; it does not make `lambda`
   invariant.  On countably many product copies, one obtains exact
   exchangeability and dissociation of whole `r`-blocks, but only the same
   permutation may be applied to the copy label in every role.
4. This distinction is sharp.  For any coupling `lambda`, the iid block
   array `lambda^N` is block-exchangeable and dissociated.  It is invariant
   under swapping the copy labels in one role alone if and only if that
   role is independent of its complement.  At a least failed order, one
   such role-rematching identity already implies `lambda=mu^r`.
5. Independently symmetrizing the replica labels in all roles does produce
   separate exchangeability, but attenuates a pure order-`r` defect by the
   exact factor `K^(1-r)` for `K` blocks.  A full permutation of `rK` scalar
   cells attenuates it by

   ```text
   K r!/(rK)_r = O(K^(1-r)).                          (0.3)
   ```

   Correlated/common permutations retain the defect but give only block
   exchangeability.  This is an exact symmetry-versus-defect dichotomy.
6. Conditional iid replicas of one coordinate always create an infinite
   exchangeable sequence.  Their pair covariance is the squared norm of
   the conditional response.  A bad cluster therefore makes this sequence
   non-dissociated.  Showing that two such replicas have a separated
   same-orbit realization would prove product, but that realization is the
   unproved squared-defect compatibility statement.
7. Aldous--Hoover dissociation does not cure the problem for arrays.  The
   edge array `Y_ij=A_i A_j` is jointly exchangeable and dissociated; all
   distinct pairs of cells are independent, while the product around a
   cycle is one.  The Latin array `Y_ij=A_i+B_j` is separately exchangeable
   and dissociated, while every rectangle has a pure four-cell relation.
   Dissociation controls vertex-disjoint subarrays, not overlapping cells.
8. The exchangeable parity coupling and the Ledrappier Frobenius triples
   show why finite role symmetry and common-translation symmetry are both
   insufficient.  The parity law is not exchangeably extendible even one
   level beyond its order; the Ledrappier field is translation invariant,
   not permutation invariant.
9. Ramsey extraction produces an asymptotically exchangeable scalar
   subsequence, and mixing then makes its limit iid.  Such a subsequence is
   free to retain only one cell from each prescribed bad block.  Requiring
   it to retain whole blocks is false already for iid parity blocks and
   yields only block exchangeability.

Thus exchangeability gives a clean sufficient criterion and a quantitative
target, but the needed independent role-rematching symmetry is exactly the
missing content.  The exchangeability that can be generated without
Cesaro averaging or moving observables is block exchangeability, which is
fully compatible with a pure top-order defect.

---

## 1. The exact symmetry ledger of an off-diagonal law

For an integer row `p=(p_0,...,p_(r-1))`, write

```text
gamma_p = Law_mu(T^(p_0)x,...,T^(p_(r-1))x).          (1.1)
```

### Proposition 1.1 (symmetries actually present)

For every `c,k in Z` and every coordinate permutation `sigma in S_r`,

```text
gamma_(p+c 1) = gamma_p,                              (1.2)
(T^k times ... times T^k)_* gamma_p = gamma_p,        (1.3)
sigma_* gamma_p = gamma_(sigma p).                    (1.4)
```

Here `(sigma p)_i=p_(sigma^(-1)i)` with the same convention for permuting
coordinates.  In general none of the following is valid:

```text
sigma_*gamma_p=gamma_p,
gamma_(p_0+c_0,...,p_(r-1)+c_(r-1))=gamma_p,
gamma_(-p)=gamma_p.                                  (1.5)
```

#### Proof

Equation (1.2) follows by replacing `x` by `T^c x` and using invariance of
`mu`; (1.3) is the same calculation on the target coordinates.  Equation
(1.4) is only relabelling.  The assertions in (1.5) would respectively be
coordinate exchangeability, independent coordinate shift invariance, and
time-reversal symmetry.  None is part of the definition of a
measure-preserving automorphism.  QED.

Consequently an ordinary cluster `lambda` of `gamma_(p(m))` is invariant
under the common diagonal `T` action.  A coordinate permutation sends it to
another admissible cluster, not necessarily to itself.  Averaging

```text
Sym(lambda)=1/(r!) sum_(sigma in S_r) sigma_*lambda   (1.6)
```

creates a symmetric probability measure, but (1.6) is a convex average of
graph clusters and is not itself known to be a graph cluster along one
ordinary row.  A deterministic sequence of permutations has a constant
subsequence, so it does not realize the average in (1.6).  Realizing the
average with an invariant finite selector would make the ambient system
nonergodic, hence nonmixing.  A time-dependent selector changes the maps or
observables with `m`.

### 1.2 Symmetry cancellation is not the principal obstruction

A nonsymmetric signed top-order defect can cancel in (1.6).  Tensor-square
symmetrization removes this algebraic cancellation, but not the graph-origin
problem.

### Lemma 1.2 (tensor-square role symmetrization retains a defect)

Assume every proper marginal of `lambda` is product and
`lambda!=mu^r`.  On the role space `(X times X)^r`, put

```text
theta=lambda tensor lambda,
bar theta=1/(r!) sum_sigma sigma_*theta.              (1.7)
```

Then every proper marginal of `bar theta` is `(mu tensor mu)^I`, and

```text
bar theta != (mu tensor mu)^r.                        (1.8)
```

#### Proof

Put `eta=lambda-mu^r`.  Choose a bounded test `F` with `eta(F)!=0` and
replace it by its Hoeffding top component relative to `mu^r`.  This
replacement is a finite alternating sum of conditional expectations, is
bounded, has zero integral after integrating out any one role, and has the
same `eta`-integral because all proper marginals of `eta` vanish.

For every `sigma`, set `F_sigma=F o sigma`.  Test (1.7) with the invariant
bounded function

```text
H(x,y)=sum_sigma F_sigma(x)F_sigma(y).                (1.9)
```

The terms `mu^r tensor eta` and `eta tensor mu^r` integrate to zero against
`H`.  If `G=S_r` and `g eta` denotes the pushforward of `eta`, the remaining
value is exactly

```text
1/|G| sum_(g,h in G) ((g eta)(F_h))^2.               (1.10)
```

It is nonnegative, and the term `g=h=id` is `eta(F)^2>0`.  Hence (1.8).
Proper marginals are product before and after averaging.  QED.

If `lambda` comes from `T`, then `lambda tensor lambda` comes from the
mixing product `T times T` along the same row.  The final averaging in
(1.7), however, is still a measure-level symmetrization rather than one
ordinary graph law.  Lemma 1.2 therefore removes only a possible
cancellation objection.

---

## 2. What ordinary exchangeability would prove

### 2.1 Infinite de Finetti rigidity

### Theorem 2.1 (exchangeability plus pair independence is iid)

Let `(Z_a)_(a>=1)` be an exchangeable sequence in a standard Borel space
`E`.  Suppose

```text
Law(Z_1,Z_2)=mu tensor mu.                            (2.1)
```

Then the whole sequence is iid with law `mu`.

#### Proof

By de Finetti there is a random probability measure `Theta` such that,
conditional on `Theta`, the variables are iid with law `Theta`.  For every
bounded real `f`,

```text
E Theta(f)=mu(f),
E Theta(f)^2=E f(Z_1)f(Z_2)=mu(f)^2.                 (2.2)
```

Thus `Theta(f)=mu(f)` almost surely.  Apply this to a countable determining
algebra and use a monotone-class argument to obtain `Theta=mu` almost
surely.  QED.

The theorem would immediately finish a bad `r`-tuple if that tuple were the
first `r` entries of such a sequence.  No higher-order mixing hypothesis is
needed once infinite exchangeability and the twofold product marginal are
available.

### 2.2 A quantitative finite theorem

For `N>=r`, call a law `rho` on `E^r` `N`-exchangeably extendible if it is
the first `r` marginal of an `S_N`-invariant law `rho_N` on `E^N`.

### Theorem 2.2 (finite extendibility bound)

Let `(Z_1,...,Z_N)` have an exchangeable law, common marginal `mu`, and

```text
Law(Z_a,Z_b)=mu tensor mu       whenever a!=b.        (2.3)
```

For bounded real `f_1,...,f_r`, put `M=product_j ||f_j||_infinity`.  Then

```text
| E product_(j=1)^r f_j(Z_j) - product_j mu(f_j) |
 <= M r(r-1)/N
    +1/sqrt(N) sum_j ||f_j-mu(f_j)||_2
                     product_(l!=j)||f_l||_infinity. (2.4)
```

Consequently, if one fixed pairwise-product law on `E^r` is
`N`-exchangeably extendible for arbitrarily large `N`, it is `mu^r`.
The extensions need not be mutually consistent.

#### Proof

Let

```text
L_N(f)=1/N sum_(a=1)^N f(Z_a).                       (2.5)
```

Take iid uniform indices `I_1,...,I_r` in `{1,...,N}`, independently of the
`Z`'s, and let `D` be the event that the indices are distinct.  Conditional
on `D`, exchangeability gives

```text
E product_j f_j(Z_(I_j)) = E product_j f_j(Z_j).     (2.6)
```

Without conditioning, the left side is
`E product_j L_N(f_j)`.  Since

```text
P(D^c)<=r(r-1)/(2N),                                 (2.7)
```

conditioning changes the expectation by at most
`M r(r-1)/N`.

Pair independence gives

```text
E |L_N(f)-mu(f)|^2 = ||f-mu(f)||_2^2/N.              (2.8)
```

Telescope the product of the `L_N(f_j)` against the product of their
means, use the uniform bounds on all other factors, and apply Cauchy--
Schwarz with (2.8).  This yields (2.4).  The final assertion follows by
sending `N` to infinity and testing a determining algebra of rectangles.
QED.

### Corollary 2.3 (an exact sufficient construction)

Suppose that for every arbitrarily large `N` one could construct an
exchangeable cluster law of `N` orbit variables such that

1. all pairs of its time parameters separate, and
2. its first `r` marginal is one fixed nonproduct encoding of `lambda`.

Then mixing and Theorem 2.2 would contradict nonproductness.  This is a
valid local-to-global target.  The rest of the note audits why the actual
symmetries do not supply item 2.

---

## 3. Colored exchangeability and the exact role-rematching identity

The natural replica object has cells

```text
Z_i^a,       i in {0,...,r-1}, a in N,               (3.1)
```

where `i` is the time role and `a` is a replica label.  There are two very
different permutation laws.

```text
block exchangeability:
  Z_i^a -> Z_i^(sigma(a)) with the same sigma for every i;

separate exchangeability:
  Z_i^a -> Z_i^(sigma_i(a)) with independent choices of sigma_i.      (3.2)
```

### Theorem 3.1 (multi-exchangeable de Finetti)

Assume the array (3.1) is invariant under every finite permutation
`sigma_i` of the replica labels in each role separately.  Then there are
random probability measures `Theta_0,...,Theta_(r-1)` such that,
conditional on their vector, all cells are mutually independent and the
sequence in role `i` is iid with law `Theta_i`.

If, for every `i`, two distinct replicas in role `i` have law `mu^2`, then

```text
Theta_i=mu almost surely for every i,                (3.3)
```

and all cells are iid `mu`.

#### Proof

For each color let

```text
L_(i,N)=1/N sum_(a=1)^N delta_(Z_i^a).               (3.3a)
```

Ordinary de Finetti in that color makes `L_(i,N)` converge almost surely,
on a countable determining class, to a random probability measure
`Theta_i`.  Let `I` be the sigma-field invariant under all finite
permutations in all colors.  Given finitely many tests `f_(i,a)`, average
their cylinder product over independent uniform injections of the used
indices into `{1,...,N}` in each color.  Invariance does not change its
conditional expectation given `I`.  Replacing sampling without replacement
by sampling with replacement costs at most

```text
sum_i m_i(m_i-1)/N product_(i,a)||f_(i,a)||_infinity, (3.3b)
```

where `m_i` is the number of used cells in color `i`.  The with-replacement
average is

```text
product_(i,a) L_(i,N)(f_(i,a)).                      (3.3c)
```

Letting `N->infinity` gives

```text
E(product_(i,a) f_(i,a)(Z_i^a) | I)
 =product_(i,a) Theta_i(f_(i,a)).                    (3.3d)
```

The right side is measurable with respect to the vector `Theta`; taking a
second conditional expectation proves that, conditional on this vector,
all cells are independent and color `i` has iid law `Theta_i`.

For a bounded real `f`, two replicas in color `i` give

```text
E Theta_i(f)^2=mu(f)^2,
E Theta_i(f)=mu(f).                                  (3.4)
```

The countable-determining-class argument of Theorem 2.1 gives (3.3), after
which the conditional product law is deterministic.  QED.

Thus separate exchangeability would be even more useful than flattening all
cells into one exchangeable sequence.  The issue is that an orbit supplies
only the first symmetry in (3.2).

### Proposition 3.2 (one-role swap is already independence)

Let `lambda` be a probability law on `X_0 times Z`, and take two iid blocks

```text
(X_0^1,Z^1),(X_0^2,Z^2) distributed as lambda tensor lambda.          (3.5)
```

Let `tau_0` swap `X_0^1,X_0^2` while leaving `Z^1,Z^2` fixed.  Then

```text
(tau_0)_*(lambda tensor lambda)=lambda tensor lambda  (3.6)
```

if and only if

```text
lambda=lambda_(X_0) tensor lambda_Z.                 (3.7)
```

#### Proof

The implication (3.7) to (3.6) is immediate.  Conversely, test the first
output block in (3.6) by `f(X_0^1)G(Z^1)`.  Before the swap its expectation
is `lambda(fG)`.  After the swap, `X_0^2` and `Z^1` belong to independent
blocks, so it is

```text
lambda_(X_0)(f) lambda_Z(G).                         (3.8)
```

Equality for all bounded `f,G` is (3.7).  QED.

At a least failed order, take `Z` to be the other `r-1` roles.  Its law is
already `mu^(r-1)`.  Hence invariance of two iid bad blocks under a swap of
one role alone is **equivalent** to `lambda=mu^r`.  The missing independent
role-rematching symmetry is not a weaker substitute for the conjectural
conclusion at that cluster; it is an exact independence identity.

---

## 4. What many translated orbit blocks actually provide

Fix a finite number `K` of block labels.  Set

```text
M_m=max_i |p_i(m)|,
L_m=3M_m+m,
q_(i,a)(m)=p_i(m)+aL_m,       1<=a<=K.               (4.1)
```

If `a!=b`, then

```text
|q_(i,a)(m)-q_(j,b)(m)|
 >=L_m-2M_m=M_m+m -> infinity.                       (4.2)
```

Within one block, separation is (0.1).  Thus every pair of distinct cells
in the `r by K` array is separated.  Moreover, by common-shift invariance,
the law of each block

```text
(T^(q_(0,a)(m))x,...,T^(q_(r-1,a)(m))x)              (4.3)
```

is exactly `gamma_(p(m))`, not merely asymptotic to it.

After taking a cluster, all scalar two-cell marginals are `mu^2`, and every
block marginal is `lambda`.  If `r` is a least failed order, any collection
of at most `r-1` distinct cells has product law.  Averaging this finite law
over a **common** permutation of the block labels makes it block-
exchangeable while preserving all of these statements.

It does not make the roles separately exchangeable.  The same common
permutation must act in all roles, since the cells in (4.3) come from one
translated orbit block.

### 4.1 Exact infinite block exchangeability with same-`Z` provenance

There is an even cleaner construction.  On

```text
Y=X^N,       nu=mu^N,       S=T^N                    (4.4)
```

use the countable diagonal product transformation.  It is mixing: finite
cylinder functions reduce to a finite product of mixing systems, and
`L2` approximation handles arbitrary functions.  Along the same row
`p(m)`, the finite-component laws are

```text
gamma_(p(m)) tensor ... tensor gamma_(p(m)),          (4.5)
```

so the cluster, regrouped by component label `a`, is

```text
lambda^N.                                             (4.6)
```

The blocks are iid.  Therefore (4.6) is infinitely exchangeable and
dissociated under common permutations of `a`, has genuine graph provenance
for one mixing `Z`-automorphism `S`, and retains the nonproduct law
`lambda` inside every block.

This is an exact no-go theorem for block-level de Finetti: its deterministic
directing measure is simply `lambda`.  De Finetti makes the blocks
independent; it says nothing about the coordinates inside a block.

The centralizer of (4.4) contains permutations of the product components
and componentwise powers of `T`.  Applied to the graph array, every such
map acts diagonally across all roles.  It cannot permute component labels in
role `i` independently of role `j`, because that would no longer be one
change of the common base point.

### Proposition 4.1 (abstract block stress)

For every law `lambda` whose proper role marginals are product, the iid
block array `lambda^N` has all of the following properties:

1. block exchangeability;
2. block dissociation;
3. product law for every collection of at most `r-1` distinct scalar
   cells, even if the cells occupy several blocks;
4. nonproduct law `lambda` on each complete block.

#### Proof

Different blocks are independent.  Inside a block, every proper selection
is product.  A collection of fewer than `r` cells therefore contributes a
proper subset from every occupied block, and all factors are product.
QED.

Thus block exchangeability, dissociation, and the full lower-order induction
hypothesis are jointly compatible with the exact abstract shape of a bad
cluster.

---

## 5. Symmetrization necessarily dilutes the aligned defect

### 5.1 Independent role permutations

Take `K` iid blocks

```text
Z^a=(Z_0^a,...,Z_(r-1)^a),       Z^a distributed as lambda.           (5.1)
```

Let `pi_0,...,pi_(r-1)` be independent uniform permutations of
`{1,...,K}`, and define

```text
Y_i^a=Z_i^(pi_i(a)).                                  (5.2)
```

### Proposition 5.1 (exact separate-symmetry dilution)

The array (5.2) is separately exchangeable under independent permutations
of the replica labels.  For any fixed choice of one replica in each role,

```text
Law(Y_0^(a_0),...,Y_(r-1)^(a_(r-1)))
 =K^(1-r) lambda +(1-K^(1-r))mu^r.                   (5.3)
```

#### Proof

Right composition of each uniform `pi_i` by a deterministic permutation
preserves their independent joint law, proving separate exchangeability.
For fixed `a_i`, the source labels `pi_i(a_i)` are iid uniform in
`{1,...,K}`.  They are all equal with probability

```text
K/K^r=K^(1-r).                                       (5.4)
```

On that event the role tuple has law `lambda`.  Otherwise every occupied
source block contributes a proper subset of roles, hence a product
marginal; independence of source blocks makes the whole tuple `mu^r`.
QED.

If the same permutation is used in every role, an aligned tuple retains
law `lambda`, but the array is invariant only under common block
permutations.  More generally, the action of `(S_K)^r` on tuples of
permutations by independent right composition is transitive.  Its only
invariant probability is the uniform product law.  Hence there is no
correlated permutation choice which both retains a positive alignment
probability and gives full separate exchangeability.

### 5.2 Full permutation of scalar cells

Flatten the `K` iid blocks into `N=rK` scalar cells and apply a uniform
permutation of all `N` positions.  Denote coordinate symmetrization of
`lambda` by `Sym(lambda)`.

### Proposition 5.2 (exact full-exchangeability dilution)

The first `r` output cells have law

```text
w_K Sym(lambda)+(1-w_K)mu^r,
w_K=K r!/(rK)_r.                                     (5.5)
```

In particular `w_K=O(K^(1-r))`.

#### Proof

The first `r` outputs are an ordered sample without replacement from the
`rK` source cells.  They contain one whole source block exactly when one
chooses a block and then orders its `r` role cells, giving `K r!` favorable
ordered samples among `(rK)_r`.  Conditional on this event the law is
`Sym(lambda)`.  On its complement every source block contributes fewer
than `r` roles, so proper-product marginals and block independence give
`mu^r`.  QED.

If `Sym(lambda)` happens to be product through cancellation, Lemma 1.2
allows tensor-square symmetrization first.  The coefficient `w_K` still
tends to zero.

### 5.3 The translate-packing version

Let `P={p_0,...,p_(r-1)}` be one fixed row pattern of distinct integers and
let `A subset Z` have `N` elements.  The number of translates `c+P`
contained in `A` is at most `N`, since `c` is determined by the point
`c+p_0 in A`.  Even after allowing all role permutations, the fraction of
ordered distinct `r`-tuples in `A` certified to be a translate of `P` is at
most

```text
N r!/(N)_r=O(N^(1-r)).                               (5.6)
```

Thus common time translation, the exact symmetry in Proposition 1.1,
cannot populate a positive density of the tuples required by full
symmetrization.  Correlations on the remaining separated tuples are
precisely the unknown order-`r` correlations.  Declaring them product would
be circular.

### 5.4 Ramsey extraction gives scalar exchangeability but drops the blocks

There is a standard subsequence mechanism which really does create an
infinite exchangeable limit, but it cannot preserve the aligned bad rows.

### Proposition 5.3 (asymptotically exchangeable scalar subsequence)

Let `(V_n)` be identically distributed random variables in a standard
probability space.  After passing to a subsequence `(V_(n_j))`, there is an
exchangeable law `Q` on `E^N` such that, for every fixed `k` and every
bounded test from a fixed countable determining algebra,

```text
E F(V_(n_(j_1)),...,V_(n_(j_k))) -> int F dQ_k       (5.7)
```

as `j_1<...<j_k` and `j_1->infinity`.

#### Proof sketch with the exact compactness used

Replace the standard Borel model by a compact metric probability model and
choose a countable dense family of bounded continuous tests on every finite
power.  For the first `s` tests and each `k<=s`, discretize their expectation
values into intervals of length `2^(-s)`.  Infinite Ramsey gives an infinite
set on which every resulting coloring of `k`-subsets is constant.  Nest
these sets and take a diagonal subsequence.  The oscillation of every fixed
test on late increasing `k`-tuples tends to zero, defining consistent laws
`Q_k`.  Their invariance under increasing injections makes `Q`
spreadable; the classical spreadability theorem for sequences makes it
exchangeable.  Monotone-class approximation extends (5.7) to bounded
measurable rectangle tests.  QED.

If `V_n=T^(a_n)x` and

```text
min_{j!=l, j,l>=N}|a_j-a_l| -> infinity,             (5.8)
```

then mixing gives `Q_2=mu^2`; Theorem 2.1 makes `Q=mu^N`.  This is a valid
Ramsey-subsequence multiple-independence statement.

It does not treat the original rows.  Enumerate translated bad blocks as

```text
V_(rm+i)=T^(c_m+p_i(m))x.                            (5.9)
```

The common shifts `c_m` may be chosen recursively so that different late
blocks, as well as the cells within each block, satisfy (5.8); common-shift
invariance leaves every block law unchanged.

The scalar Ramsey subsequence may, and in general must, discard different
roles in different blocks.  There is no theorem that makes it contain all
`r` members of infinitely many prescribed disjoint blocks.  Indeed iid
parity blocks from (8.1) are pairwise independent scalar variables, but
every block retains its parity relation after passing to any subsequence of
**whole blocks**.  Hence a block-preserving version of Proposition 5.3 is
false under exactly the lower-order hypotheses available here.

Applying Ramsey with whole blocks as the atoms yields only block
exchangeability, already realized exactly in (4.6).  A product/partite
Ramsey limit with independent role indices sends the diagonal alignment
`a_0=...=a_(r-1)` to a zero-density set, which is the dilution in (5.3).
Thus Ramsey symmetrization gives an almost-multiple-mixing subsequence, not
the required ordinary limit along every bad row.

---

## 6. Conditional replicas: de Finetti diagnoses rather than removes the defect

Write a bad coupling as

```text
lambda(dx,dz)=kappa_z(dx) beta(dz),                  (6.1)
```

where `x` is one target role and `z` is the complementary `r-1` tuple.  At
a least failed order, `beta=mu^(r-1)`.  Sample `Z` with law `beta`, and,
conditional on `Z`, sample

```text
Y_1,Y_2,... iid with law kappa_Z.                    (6.2)
```

This is an infinite exchangeable sequence whose de Finetti directing
measure is exactly `kappa_Z`.

### Proposition 6.1 (squared response identity)

For every bounded real `f`,

```text
E f(Y_1)f(Y_2)-(mu f)^2
 =|| kappa_Z(f)-mu(f) ||_(L2(beta))^2.               (6.3)
```

Moreover, `lambda=mu tensor beta` if and only if the sequence (6.2) is
dissociated, equivalently iid `mu`.

#### Proof

Conditional independence gives

```text
E(f(Y_1)f(Y_2)|Z)=kappa_Z(f)^2.                      (6.4)
```

The one-coordinate marginal gives `E kappa_Z(f)=mu(f)`, yielding (6.3).
If all these variances vanish on a countable determining algebra, then
`kappa_Z=mu` almost surely, which is the product law.  The converse is
immediate.  QED.

Thus a bad `lambda` automatically creates exchangeability, but it creates a
nontrivial directing variable rather than dissociation.  To use mixing, one
would have to prove that `(Y_1,Y_2)` is a cluster of

```text
(T^(a_m)x,T^(b_m)x),       |a_m-b_m|->infinity.       (6.5)
```

Then twofold mixing would make the left side of (6.3) zero for every `f`
and force product.  Conditional resampling in (6.2) is external to the
single orbit, and no such realization follows from (0.2).  Proving (6.5)
is exactly the conditional-replica or squared-defect compatibility step.

Refreshing `Z` independently for every replica makes the `Y_a` iid and
dissociated, but then no two replicas share the complement that carries the
original joint law.  Keeping the bad law and removing its directing
variable are the two incompatible operations.

For the soft parity law

```text
P_delta(x_0,...,x_(r-1))
 =2^(-r)(1+delta product_i x_i),  |delta|<=1,         (6.6)
```

all proper marginals are product and the top moment is `delta`.  The
conditional mean of `X_0` given its complement is

```text
delta product_(i>0)X_i,                              (6.7)
```

so two conditional replicas have covariance `delta^2`.  The obstruction is
present for arbitrarily soft, not only deterministic, defects.

---

## 7. Aldous--Hoover dissociation is too weak for overlapping cells

### 7.1 Exact definitions

A jointly exchangeable `k`-array `(W_e)_(e in [N]^k_distinct)` is invariant
under simultaneous finite permutations of the vertex labels.  It is
dissociated if subarrays supported on disjoint vertex sets are independent.
In an Aldous--Hoover representation, dissociation removes the global latent
variable, but variables attached to vertices and other proper faces remain.
Cells with overlapping vertex sets may therefore share latent variables.

A separately exchangeable matrix `(W_ij)` is invariant under independent
row and column permutations.  Dissociation means independence of subarrays
whose row sets and column sets are both disjoint.  Its representation may
still contain a row latent and a column latent in every cell.

These notions are much weaker than separate exchangeability of the scalar
vertex family in Theorem 3.1.

### 7.2 XOR cycle array

Let `(A_i)` be iid fair signs and define, for unordered pairs,

```text
W_{ij}=A_i A_j.                                      (7.1)
```

The edge array is jointly exchangeable and dissociated.  Any two distinct
edges are independent: disjoint edges use disjoint signs, and two edges
sharing one vertex are two independent linear forms of three fair bits.
Nevertheless

```text
W_12 W_23 W_31=1.                                   (7.2)
```

More generally, for every simple cycle with `ell>=3` edges, the product of
the edge variables is one, while every proper subset of those `ell` edges
is a family of independent fair signs.  Over `F_2`, the incidence vectors
of a proper subset of a cycle are linearly independent, whereas the full
cycle has the unique sum-zero relation.

Hence joint exchangeability, dissociation, pairwise independence, and even
proper-subfamily independence do not force product for an overlapping
array configuration.

### 7.3 Latin rectangle array

Let `(A_i)` and `(B_j)` be independent iid uniform variables in a finite
abelian group `G`, and put

```text
W_ij=A_i+B_j.                                        (7.3)
```

This matrix is separately exchangeable and dissociated.  Every three cells
of a `2 by 2` rectangle are independent uniform variables, while

```text
W_11-W_12-W_21+W_22=0.                              (7.4)
```

Indeed, any prescribed values of `W_11,W_12,W_21` have exactly `|G|`
preimages among the `|G|^4` choices of `A_1,A_2,B_1,B_2`, so their law is
uniform on `G^3`; the fourth value is then forced.

The distinction from Theorem 3.1 is type-critical.  The **cell array** is
separately exchangeable in row and column vertices, but the four selected
cells share row/column latents.  Dissociation applies only to rectangles on
disjoint row and column vertex sets.

### 7.4 Hyperedge-specific latent variables

One can place an independent copy of an arbitrary law `lambda` on every
`r`-uniform hyperedge.  The resulting hyperedge-block array is jointly
exchangeable and dissociated, yet each hyperedge retains `lambda`.  In the
Aldous--Hoover representation the entire coupling sits in the
hyperedge-specific latent variable.  If instead one requires a single
scalar variable at each vertex to be shared by every incident hyperedge,
then one is back in Theorem 2.1, and pairwise independence plus vertex
exchangeability forces iid.  Off-diagonal graph provenance supplies
neither a dense exchangeable hypergraph of translated rows nor the needed
vertex-rematching symmetry.

---

## 8. Finite and algebraic stresses

### 8.1 Exchangeable parity is not extendible

Let `epsilon_1,...,epsilon_r` be uniform on

```text
{(x_1,...,x_r) in {+1,-1}^r: product_i x_i=1}.       (8.1)
```

This law is invariant under all `S_r` coordinate permutations and every
proper marginal is the fair product law.

### Proposition 8.1 (failure already at `r+1`)

The law (8.1) is not the `r`-marginal of an exchangeable law on `r+1`
coordinates having the same marginal.

#### Proof

If such an extension existed, exchangeability would imply

```text
product_(i in I) epsilon_i=1                         (8.2)
```

almost surely for every `r`-subset `I` of
`{1,...,r+1}`.  Comparing the subsets which omit `r` and `r+1` gives
`epsilon_r=epsilon_(r+1)` almost surely.  But their two-coordinate marginal
must be the product of two fair signs, a contradiction.  QED.

Finite exchangeability at exactly the failed order is therefore no
evidence for the infinite extendibility required by de Finetti.

### 8.2 No infinite exchangeable partition into finite bad blocks

Suppose an exchangeable random equivalence relation on `N` has all classes
of size at most a fixed finite `r`.  By exchangeability,
`P(1 equivalent j)=p` is constant for `j>=2`.  Since the class of `1` has
bounded expected size,

```text
1+(N-1)p<=r                                           (8.3)
```

for every `N`, so `p=0`; all classes are singletons almost surely.

Thus one cannot hide positive-density finite `lambda`-blocks inside an
infinitely exchangeable scalar sequence.  In a uniform finite partition
into `r`-blocks, the chance that `r` specified vertices occupy one block is
of order `N^(1-r)`, exactly the dilution in (5.5).

### 8.3 Ledrappier translation stress

Let

```text
X={x in F_2^(Z^2): x_g+x_(g+e_1)+x_(g+e_2)=0 for all g}              (8.4)
```

with Haar measure and the shift action.  This `Z^2` action is mixing.  In
characteristic two,

```text
(1+u+v)^(2^n)=1+u^(2^n)+v^(2^n),                    (8.5)
```

so, for the sign character `f(x)=(-1)^(x_0)`,

```text
f(x) f(S^(2^n e_1)x) f(S^(2^n e_2)x)=1              (8.6)
```

for every `n`.  Each proper marginal of this triple is product.  The
three-variable parity law in (8.6) is itself coordinate-exchangeable, but
the whole spatial field is only invariant under common translations (and a
small algebraic automorphism group), not arbitrary finite permutations of
sites.

This is a group-action stress, not a counterexample for one mixing
`Z`-automorphism.  It exactly demonstrates that common-shift invariance and
finite symmetry of the selected tuple do not imply an infinitely
exchangeable extension.

---

## 9. Candidate mechanisms classified by their exact missing premise

### 9.1 Full scalar exchangeability

**Sufficient statement.**  Produce arbitrarily long exchangeable scalar
extensions of the bad `r`-law while retaining separated-time pair
marginals.

**Consequence.**  Theorem 2.2 forces product.

**Missing premise.**  A common translation supplies only `O(N)` copies of
one `r`-pattern among `O(N^r)` scalar tuples.  Full symmetrization dilutes
the certified defect by `O(N^(1-r))`; the other order-`r` tuples are
uncontrolled.

### 9.2 Separate role exchangeability

**Sufficient statement.**  Produce infinitely many replicas in each role,
invariant under independent rolewise permutations, with within-role time
differences escaping.

**Consequence.**  Theorem 3.1 and mixing force every transversal to be
product.

**Missing premise.**  Only common block permutations are induced by one
base-point relabelling.  Proposition 3.2 shows that a one-role swap of two
iid complete blocks is already target-versus-complement independence.
Independent role symmetrization gives (5.3) and destroys the defect.

### 9.3 Conditional replicas

**Available statement.**  Disintegration gives an infinite exchangeable
replica sequence and the positive square (6.3).

**Needed statement.**  Realize two replicas as one separated same-orbit
pair with fixed observables.

**Strength.**  That realization would make (6.3) vanish by mixing and is
exactly the squared-response compatibility problem, not a consequence of
exchangeability.

### 9.4 Aldous--Hoover arrays

**Available statement.**  Replication may create joint or separate array
exchangeability and dissociation on disjoint vertex sets.

**Missing premise.**  One must eliminate all shared lower-face latents from
the cells in the target configuration.  XOR cycles and Latin rectangles
show that pairwise/proper independence does not do this.  Calling the array
dissociated removes only the global latent, not the overlapping-face
latents.

### 9.5 Block products

**Available statement.**  The countable product system in (4.4) gives
exact same-`Z` graph provenance, infinite block exchangeability, and full
block dissociation.

**Consequence.**  None: de Finetti identifies the deterministic block law
as `lambda` and leaves its internal top interaction untouched.

This route is therefore fully classified.  Exchangeability is decisive
only after changing from diagonal block symmetries to independent role or
scalar symmetries, and that change is precisely where the original defect
is either assumed away or diluted to zero.

---

## 10. Quantifier and provenance audit

1. The row is normalized only by a common shift; negative times are
   retained.
2. Every use of mixing concerns two fixed observables at a time difference
   tending to infinity, or a previously assumed lower mixing order.
3. Theorem 2.2 uses ordinary finite laws and has an explicit error; no
   Cesaro, density-one, or subsequential conclusion is substituted.
4. Coordinate permutation covariance (1.4) is never upgraded silently to
   invariance.
5. Measure symmetrizations are explicitly marked as convex averages and
   are not called off-diagonal graph laws.
6. The countable product construction uses one fixed mixing `Z`-
   automorphism and the original ordinary row; its exchangeability is only
   at block level.
7. Separate role exchangeability is distinguished from exchangeability of
   whole blocks and from Aldous--Hoover vertex exchangeability.
8. Proposition 3.2 proves that the first independent role swap is already
   an independence assertion; it is not called a harmless relabelling.
9. The dilution formulas (5.3) and (5.5) use iid external/product-system
   blocks.  For translated blocks of one scalar orbit, cross-block
   order-`r` terms are left uncontrolled rather than factored circularly.
10. Conditional replicas retain fixed tests but are not asserted to have a
    same-orbit realization.
11. XOR, Latin, and Ledrappier are used only to falsify overly broad array
    lemmas.  Ledrappier is not imported as a `Z` result.
12. Finite exchangeability is never confused with infinite extendibility;
    Proposition 8.1 gives an exact failure.
13. Ramsey extraction is recorded only as a scalar subsequence result; it
    is never applied to the discarded aligned blocks or promoted to an
    ordinary full-sequence limit.

---

## 11. Registry conclusion

The strongest surviving positive theorem is the quantitative criterion

```text
arbitrarily large exchangeable extensions
 + pairwise product marginals
 => fixed r-marginal is product, with error O_r(N^(-1/2)).             (11.1)
```

The strongest origin-specific construction is

```text
countable product of the mixing Z-system
 => iid exchangeable/dissociated blocks with law lambda.              (11.2)
```

The precise unavailable symmetry is an independent rematching of product
components in one time role.  For two iid blocks it is equivalent to

```text
target role independent of its complement.                           (11.3)
```

Independent role symmetrization enforces (11.3) only by attenuating the
aligned top defect by `K^(1-r)`.  Conditional exchangeability instead
retains the defect as a nontrivial directing kernel whose replica covariance
is the exact square (6.3).  Aldous--Hoover dissociation permits the same
phenomenon through shared face latents.

No Cesaro theorem, moving observable, unrestricted joining principle, or
group-action result is used.  All exact identities, finite bounds, symmetry
groups, and stress models are recorded above.

**Status:** completed/registered.
