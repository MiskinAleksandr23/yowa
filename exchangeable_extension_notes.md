# R-070: vertex exchangeability, finite extendibility, and orbit provenance

## 0. Outcome

Let `r>=3` be the least failed mixing order.  A separated off-diagonal
cluster

```text
lambda=lim_m (T^(n_(1,m)),...,T^(n_(r,m)))_* mu
```

has every proper marginal equal to the corresponding product marginal, but
is not `mu^r`.  The following conclusions are exact.

1. An infinite **vertex-exchangeable** extension of `lambda` cannot exist.
   In fact, an exchangeable joining of countably many copies of `(X,mu)`
   whose two-coordinate marginal is `mu^2` is `mu^N`.  This is the exact
   de Finetti obstruction.
2. In the stable theory of atomless probability algebras, a vertex
   indiscernible extension would therefore be a Morley sequence and hence
   iid.  A Morley sequence of whole `r`-blocks is allowed and says nothing
   of this kind about the vertices inside a block.
3. There is a quantitative finite obstruction.  If a symmetric proper-
   product `r`-law has a centered rectangle coefficient `c!=0` and is the
   `r`-marginal of an exchangeable `N`-law, then `|c|=O_r(1/N)`, with an
   explicit bound below.  Thus even mutually incompatible finite
   extensions for every `N` are impossible for one fixed bad law.
4. The one-orbit hypothesis does force an infinite **anchored sunflower**:
   arbitrarily many `(r-1)`-vertex petals can share one anchor and each
   completed row can have law `lambda`.  It yields, after thinning or
   external permutation, exchangeability of petals as whole blocks.  It
   does not yield exchangeability of all vertices.
5. Random origins, random permutations, Ramsey thinning, direct/Sidon
   separation, and ultrapower saturation all lose the same datum.  A known
   bad translated shape occupies at most `N` of the `binom(N,r)` vertex
   `r`-sets, so full vertex symmetrization dilutes its coefficient.  Ramsey
   can retain a homogeneous color, but has no reason to retain the sparse
   bad color.  Saturation cannot realize a schema whose sufficiently large
   finite fragments violate the quantitative bound.

Consequently, ordinary one-orbit provenance is not an exchangeable-
extension principle.  The missing origin-sensitive input would have to
spread one fixed, permutation-coherent bad coefficient over a positive
fraction of all `r`-subsets of arbitrarily large orbit configurations, or
identify the common sunflower selector with a fixed standard orbit factor.
Neither follows from the graph representation alone.

## 1. Least-order setup and a pure top coefficient

After a common time shift, write the bad shapes as

```text
S_m={0,n_(1,m),...,n_(r-1,m)},
```

where every difference between distinct members of `S_m` tends to
infinity.  Let

```text
Delta_m=(Id,T^(n_(1,m)),...,T^(n_(r-1,m)))_*mu
          -> lambda != mu^r.                          (1.1)
```

Minimality of `r` says that every proper marginal of `lambda` is product.
Choose a rectangle `A_0 x ... x A_(r-1)` on which `lambda` and `mu^r`
differ, and put

```text
f_i=1_(A_i)-mu(A_i).
```

Expanding each `1_(A_i)=f_i+mu(A_i)` and using the product law on every
proper marginal gives

```text
c := integral product_(i=0)^(r-1) f_i(x_i) dlambda
   = lambda(product_i A_i)-product_i mu(A_i) != 0.    (1.2)
```

Thus no generality is lost by tracking one pure top-order coefficient.
All `f_i` are centered and bounded by one.  Formula (1.2) also makes the
retention issue exact: a proposed extension retains the bad color only if
it retains a nonzero coefficient of this kind, possibly after an explicitly
audited coordinate symmetrization.

### Lossless symmetrization by a paired square

Naively averaging the coordinate roles can erase the defect; Section 10.2
gives an exact example.  There is, however, a lossless finite-observable
repair which is important before testing extendibility.

Choose a finite partition for which the induced law `p` on `K^r` is not the
product `u=nu^r`.  Put `delta=p-u`.  Every proper marginal of `delta` is
zero.  Take two independent copies of `p`, pair equal roles into vertices
in `(K x K)^r`, and then average the paired roles:

```text
q=1/r! sum_(sigma in S_r) sigma_*(p tensor p).         (1.3)
```

Then `q` is vertex-exchangeable and every proper marginal is
`(nu tensor nu)^k`.  It is also nonproduct.  Indeed, in the finite-
dimensional space of signed measures, project (1.3) onto the component
centered in every coordinate of each copy.  Its value is

```text
D=1/r! sum_sigma delta^sigma tensor delta^sigma.      (1.4)
```

Regard each tensor `v tensor v` as a positive rank-one Gram operator.
Then `D` is positive semidefinite and nonzero because `delta!=0`; equivalently
its Hilbert--Schmidt norm has the nonnegative expansion

```text
||D||^2=(r!)^(-2) sum_(sigma,tau)
                    <delta^sigma,delta^tau>^2>0.      (1.5)
```

Thus no permutation cancellation survives the paired square.

This square can retain one-orbit provenance at the finite-observable level.
For fixed `m`, translate the entire bad block by a further distance `h`.
Twofold mixing, applied after `m` is fixed, makes the two block observables
independent as `|h|->infinity`.  A diagonal choice `h=h_m` therefore makes
the paired law converge to `p tensor p`, while all `2r` entries remain
powers of the same original point.  What has changed is the vertex sort:
one new vertex is a paired observable at two orbit sites.  The later
vertex-exchangeability test is legitimate on this paired finite alphabet,
but it must not be described as an exchangeable extension of the original
unsymmetrized `lambda` itself.

## 2. Exact infinite de Finetti obstruction

### Theorem 2.1 (pair-product exchangeability is iid)

Let `(X,mu)` be standard Borel and let `rho` be an exchangeable probability
measure on `X^N`, where here `N` denotes the countably infinite set.  If

```text
rho_(i,j)=mu tensor mu       for i!=j,                (2.1)
```

then

```text
rho=mu^N.                                                   (2.2)
```

**Proof.**  De Finetti gives a random probability measure `Theta` such
that, conditional on `Theta`, the coordinates are iid with law `Theta`.
For every bounded measurable `f`,

```text
E Theta(f)=mu(f),
E Theta(f)^2=integral f(x)f(y) d rho_(1,2)
            =mu(f)^2.                                  (2.3)
```

Hence `Var(Theta(f))=0`.  Apply this to a countable determining algebra and
intersect the resulting conull sets.  Then `Theta=mu` almost surely, so the
de Finetti mixture is the single product `mu^N`.  QED.

The same proof works directly for exchangeable self-joinings of a separable
probability algebra: apply it to every finite partition in a countable
dense family and then use metric completion.  In particular, an infinite
vertex-exchangeable joining whose `r`-marginal is `lambda` would have pair
marginal `mu^2`, and Theorem 2.1 would make that `r`-marginal `mu^r`, a
contradiction.

### Conditional form

Let `C` be a base sigma-algebra.  Suppose a sequence is exchangeable over
`C`, its common conditional one-site law is the kernel `K_C`, and every
pair has the relative product law `K_C tensor K_C`.  Conditional de
Finetti gives a random directing kernel `Theta`.  For every bounded `f`,

```text
E(Theta(f) | C)=K_C(f),
E(Theta(f)^2 | C)=K_C(f)^2.                            (2.4)
```

Thus `Theta=K_C` almost surely and all coordinates are conditionally iid
over `C`.

The word **relative** is essential.  Unconditional pair independence does
not imply that a sequence is Morley over an arbitrary nontrivial base.

## 3. Stable probability algebras and Morley sequences

Work first in the reduct to atomless probability algebras, not in an
expansion by the distinguished automorphism.  The exact stable-theoretic
dictionary is:

* the theory of atomless probability algebras is stable;
* nonforking over a probability subalgebra `C` is conditional probabilistic
  independence over `C`;
* a Morley sequence in a stationary type over `C` is a sequence of copies
  with their common conditional law, conditionally iid over `C`.

Moreover, in a stable theory an order-indiscernible sequence is an
indiscernible set.  Otherwise a formula distinguishing a finite permutation
can be interleaved along the sequence to produce the order property.  Hence
a `C`-indiscernible sequence of probability-algebra copies is exchangeable
over `C` in the measure-theoretic sense used in Section 2.

It follows from the conditional theorem that:

**Corollary 3.1.**  A `C`-indiscernible sequence of probability-algebra
copies whose two members are conditionally independent over `C` is a
Morley sequence over `C`.  All of its finite coordinate laws are relative
products.

For `C` trivial, the proper-product marginals of `lambda` make every two
vertices nonforking.  Therefore a vertex-indiscernible extension of the bad
`r`-tuple would be Morley and its first `r` vertices would have product
law.  The bad `r`-tuple is a finite independence circuit: every proper
subtuple is independent, while the last vertex forks with the algebra
generated by the preceding `r-1`.  Such a circuit is not an initial segment
of a Morley sequence.

There are two important scope restrictions.

1. A tuple

   ```text
   B_j=(B_(j,0),...,B_(j,r-1))
   ```

   may itself have type `lambda`, and stable existence freely supplies a
   Morley sequence of the **blocks** `B_j`.  This makes different blocks
   independent but preserves the dependence inside each block.  Flattening
   the blocks does not give a vertex-indiscernible sequence.
2. The graph-origin tag `B_(j,i)=T^(n_i)B_(j,0)` lives in a dynamical
   expansion or as an external hyperpower tag.  Stability of the pure
   probability-algebra reduct does not manufacture new copies satisfying
   that tag.  Forgetting the tag before taking a Morley extension is exactly
   the illegitimate step.

## 4. Exact finite-`N` coefficient bound

There is an elementary finite de Finetti/Bessel estimate which avoids any
projective compactness argument.

### Theorem 4.1 (finite vertex-extendibility bound)

Let `N>=r`, let `rho_N` be an `S_N`-exchangeable law on `X^N`, and suppose
its two-coordinate marginal is `mu^2`.  Let `lambda_N` be its marginal on
the first `r` distinct coordinates.  For centered bounded functions
`f_1,...,f_r`, put

```text
c_N=integral product_(j=1)^r f_j(x_j) d lambda_N,
a_(N,r)=(N)_r/N^r,
M=product_j ||f_j||_infinity.                         (4.1)
```

Then

```text
a_(N,r)|c_N|
 <= (1-a_(N,r))M
    + [sqrt(mu(f_1^2)mu(f_2^2))/N]
      product_(j=3)^r ||f_j||_infinity.               (4.2)
```

In particular, if every `||f_j||_infinity<=1`,

```text
|c_N| <= [1-a_(N,r)+1/N]/a_(N,r).                    (4.3)
```

For centered indicators, the last `1/N` in (4.3) improves to `1/(4N)`.

**Proof.**  Let

```text
L_N(f)=N^(-1) sum_(i=1)^N f(X_i)
```

be the empirical average.  Equivalently sample iid uniform indices
`I_1,...,I_r` from `[N]`, independently of the vertices.  The probability
that the indices are all distinct is `a_(N,r)`.  Conditional on that event,
exchangeability makes the ordered selected tuple have law `lambda_N`.
On the collision event the integrand is bounded by `M`.  Therefore

```text
E product_j L_N(f_j)=a_(N,r)c_N+R,
|R|<=(1-a_(N,r))M.                                   (4.4)
```

Pair-product and centering give the exact identity

```text
E L_N(f)^2=mu(f^2)/N.                                (4.5)
```

Consequently Cauchy--Schwarz, with the remaining empirical averages
bounded in `L^infinity`, gives

```text
|E product_j L_N(f_j)|
 <= [sqrt(mu(f_1^2)mu(f_2^2))/N]
    product_(j=3)^r ||f_j||_infinity.                 (4.6)
```

Combining (4.4) and (4.6) proves (4.2).  Centered indicators have variance
at most `1/4`.  QED.

Since

```text
1-a_(N,r)
 <= binom(r,2)/N,                                    (4.7)
```

the right side of (4.3) is `O_r(1/N)`.  More explicitly, if
`N>=r(r-1)`, then `a_(N,r)>=1/2`, and

```text
|c_N| <= [r(r-1)+2]/N                                (4.8)
```

for unit-bounded tests.  The constant is not optimized.

When the law is iid on every set of at most `r-1` vertices, as it is in the
least-order application, the decay exponent improves.  Put

```text
k=floor((r-1)/2).
```

For one centered `|f|<=M`, let `S_N=sum_i f(X_i)` and let `S_N^iid` be the
corresponding sum of iid copies.  In the expansion of the `r`-th moment,
every noninjective index map uses at most `r-1` vertices and hence agrees
with the iid law.  Therefore the exact identity is

```text
(N)_r E product_(i=1)^r f(X_i)
  =E S_N^r-E (S_N^iid)^r.                             (4.9)
```

The `2k`-th moment also agrees exactly with the iid moment.  Centering shows
that only index patterns using at most `k` distinct indices contribute, so
for a constant `C_k` depending only on `k`,

```text
E|S_N|^(2k)=E|S_N^iid|^(2k)
 <=C_k M^(2k)N^k.                                    (4.10)
```

Using `|S_N|<=NM` in the remaining `r-2k` powers and applying the same
bound to the iid sum gives

```text
|E product_(i=1)^r f(X_i)|
 <=2C_k M^r N^(r-k)/(N)_r
 =O_r(M^r N^(-k)).                                   (4.11)
```

This is initially a diagonal estimate, but the `r`-coordinate coefficient
is a symmetric `r`-linear form `B`.  Real polarization,

```text
B(f_1,...,f_r)
 =1/(2^r r!) sum_(epsilon in {-1,1}^r)
    (product_i epsilon_i)
    B(sum_i epsilon_i f_i,...,sum_i epsilon_i f_i),   (4.12)
```

extends (4.11), with a different `r`-dependent constant, to arbitrary
centered role functions.  Thus the strongest general least-order rate is
`O_r(N^(-floor((r-1)/2)))`.  The empirical estimate (4.2) remains useful
because it is completely explicit and assumes only the pair-product law.

### Consequences

* If a fixed `r`-law `lambda` has all proper marginals product and is
  nonproduct, (1.2) supplies `c!=0`.  If `lambda` is symmetric, it can be
  the `r`-marginal of an exchangeable `N`-law only for bounded `N`; (4.2)
  gives the bound.  Thus exact extensions for every `N`, even with no
  compatibility between the different `N`-laws, are impossible.
* If `lambda` is not symmetric, it has no vertex-exchangeable extension
  even at `N=r`, because every marginal of an `S_N`-exchangeable law is
  invariant under `S_r`.
* If an exchangeable `r`-marginal has test coefficient within `epsilon` of
  a fixed coefficient `c`, then

  ```text
  |c| <= epsilon+[1-a_(N,r)+1/N]/a_(N,r).             (4.13)
  ```

  Hence approximate indiscernibility cannot retain a fixed defect either.

This estimate is the precise finite obstruction which an ultrapower or a
Ramsey compactness argument would have to evade.  It cannot be evaded by
choosing incompatible extensions at successive `N`.

## 5. What the orbit sequence really does force: an anchored sunflower

The negative vertex conclusion should not obscure a genuine replication
lemma.

### Lemma 5.1 (triangular common-anchor replication)

For every sequence `K_m->infinity`, after slowing it down if necessary one
can choose indices

```text
ell(m,1)<...<ell(m,K_m)                               (5.1)
```

such that:

1. every joining at shape `S_(ell(m,j))` is close to `lambda` on the first
   `m` tests of a fixed determining algebra;
2. every two remote times in the entire finite array, including times from
   different rows, differ in absolute value by at least `m`;
3. every remote time differs from the common anchor time zero by at least
   `m`.

**Proof.**  Convergence to `lambda` makes every sufficiently late row close
on the first `m` tests.  Having selected finitely many rows, all of their
remote times form a finite set.  Every coordinate of a sufficiently late
bad shape escapes every fixed finite set, and the internal gaps escape by
hypothesis.  Choose the next row late enough to meet the three finite sets
of requirements.  Repeat finitely often, then diagonalize in `m`.  QED.

In the metric ultrapower, write `A_0` for the constant anchor algebra and
`A_(j,i)` for the copy represented by time
`n_(i,ell(m,j))`.  Then:

```text
Law(A_0,A_(j,1),...,A_(j,r-1))=lambda                (5.2)
```

for every standard `j`, while every selection of at most `r-1` distinct
vertex algebras from the whole sunflower has product law.  The latter is
exactly where minimality of `r` is used.

Finite random permutation of the row labels, or Ramsey thinning in the
block sort, makes the petals exchangeable as `(r-1)`-tuples over the marked
anchor.  This is a nontrivial sunflower forced by the orbit tail.  It is
still block exchangeability: the anchor has a distinguished incidence with
every petal, and the positions inside each petal remain distinguished.

### The tempting Bessel contradiction and its exact failure

For the witness in (1.2), define on petal `j`

```text
G_j=product_(i=1)^(r-1) f_i(A_(j,i)),
H=f_0(A_0).                                           (5.3)
```

Then `E G_j=0` and

```text
<H,G_j>=c                                             (5.4)
```

for every `j`.  If the `G_j` were pairwise orthogonal, Bessel would give

```text
K |c|^2 <= ||H||_2^2 sup_j ||G_j||_2^2,              (5.5)
```

contradicting arbitrarily large `K`.

But `E G_jG_k` is a correlation of `2(r-1)` remote vertices.  Mixing of
orders below `r` gives no information about it.  If the petals have been
made block-exchangeable, put

```text
q_0=E G_1^2,
q=E G_1G_2.
```

Cauchy--Schwarz applied to `H` and `sum_(j=1)^K G_j` gives the exact Gram
bound

```text
|c|^2
 <= ||H||_2^2 [q+(q_0-q)/K].                         (5.6)
```

Thus an infinite sunflower forces

```text
q >= |c|^2/||H||_2^2 >0,                             (5.7)
```

not a contradiction.  The petals acquire a common high-order component.
This is the Bessel alternative: orthogonality would close the argument, but
the hypotheses force only individual-vertex independence, not orthogonality
of the complete petal products.

### Exact sunflower countermodel

Let `H` and all `Z_(j,i)`, `1<=i<=r-2`, be independent fair signs, and put

```text
Z_(j,r-1)=H product_(i=1)^(r-2) Z_(j,i).             (5.8)
```

Every selection of at most `r-1` vertices from

```text
{H} union {Z_(j,i):j>=1,1<=i<=r-1}
```

is jointly independent.  Indeed, a partial petal contains an unused fair
pad, while a complete petal without `H` is itself uniformly distributed.
On the other hand,

```text
H product_(i=1)^(r-1) Z_(j,i)=1,
G_j=product_i Z_(j,i)=H                              (5.9)
```

for every `j`.  The petals are iid conditional on `H` and exchangeable as
blocks, while all the `G_j` are identical.  This saturates (5.7) and proves
that proper-product laws, arbitrary sunflower size, and block
exchangeability alone cannot justify the Bessel step.

The model is not asserted to be a separated one-generator off-diagonal
limit.  Its role is to isolate the additional identity that such provenance
would have to supply.

## 6. Block exchangeability is not vertex exchangeability

There are two useful exact finite constructions.

### Independent bad blocks

Let `bar(lambda)=r!^(-1) sum_(sigma in S_r) sigma_*lambda`.  For
`N=kr+s`, `0<=s<r`, take `k` independent ordered `lambda`-blocks and `s`
independent `mu`-singletons, then uniformly permute all `N` vertex labels.
The resulting law `rho_N` is vertex-exchangeable.  Every marginal of order
less than `r` is product, and its `r`-marginal is

```text
rho_N^r=(1-p_N)mu^r+p_N bar(lambda),
p_N=k/binom(N,r).                                     (6.1)
```

The reason is exact: an `r`-sample sees dependence only when it selects all
vertices of one original block.  Thus block randomization retains only an
`O_r(N^(1-r))` fraction of the symmetrized defect.

If `bar(lambda)=mu^r`, this marginal has lost the color rather than merely
diluted it.  Subsection 10.2a gives a uniform repair: replace each vertex by
a paired vertex and `lambda` by the lossless exchangeable law
`q=Sym(lambda tensor lambda)`.  The same calculation gives

```text
rho_N^r=(1-p_N)(mu tensor mu)^r+p_N q.                (6.1a)
```

Thus the bad direction survives for every fixed finite `N`, but only with
coefficient `p_N`; pairing does not remove the dilution.

### The common-anchor sunflower

Take `K` petals from (5.8), so `N=1+K(r-1)`, and uniformly permute all
vertices.  Again every proper marginal is product.  The parity coefficient
of a random `r`-set equals

```text
K/binom(N,r),                                         (6.2)
```

because it is nonzero precisely for the `K` sets consisting of the anchor
and one complete petal.  Extra iid vertices handle the other values of
`N`.  Thus even the strongest common-anchor replication forced in Section
5 becomes sparse when the anchor and petal roles are forgotten.

### No infinite exchangeable finite-block partition

There is no nontrivial exchangeable partition of the countable vertex set
whose blocks all have a fixed finite size `r>1`.  If `B(1)` is the block of
vertex 1, exchangeability makes

```text
p=P(j in B(1))
```

the same for every `j>=2`.  By monotone convergence,

```text
E(|B(1)|-1)=sum_(j>=2) p.                             (6.3)
```

This is finite only if `p=0`, in which case it is zero.  Hence finite
non-singleton blocks disappear in every infinite vertex-exchangeable limit.
This is the partition-level version of the dilution in (6.1).

Marking the blocks, the anchor, or the within-block roles avoids this
conclusion only by changing the structure.  It produces an exchangeable
relational array or a block-indiscernible sequence, not an exchangeable
self-joining of the original unmarked vertices.

## 7. Random origins and random permutations

Several superficially similar randomizations have different force.

### One common random origin

Replacing every time `v_i` by `v_i+G` for one random integer `G` changes no
joint law, by stationarity.  It creates no new permutation symmetry.

### Independent random origins for whole blocks

For fixed `m`, let

```text
B_m(x)=(T^(n_(1,m))x,...,T^(n_(r,m))x).
```

If `T` is ergodic and `g_1,...,g_k` are averaged independently over
`{0,...,H-1}`, then for bounded block tests `F_j`,

```text
H^(-k) sum_(g_1,...,g_k)
 integral product_j F_j(B_m(T^(g_j)x)) dmu
=integral product_j A_H(F_j o B_m)(x) dmu
 -> product_j integral F_j(B_m(x)) dmu.              (7.1)
```

Here `A_H` is the ergodic average; `L^2` convergence and a telescoping
bound prove the last limit.  Taking `H=H_m` sufficiently large and then
`m->infinity` makes the randomly shifted blocks converge to
`lambda^k`.  This rigorously recovers the independent-block model of
Section 6 from convex averages of configurations lying on one orbit.

It still does not give a deterministic graph joining with fixed time tags.
The origins are external random variables, and full vertex permutation
again gives (6.1), not `lambda`.

### Adaptive remote copies from one origin (finite `N` only)

One can avoid external block origins for each fixed finite size.  For a
finite-valued moving bad block `B_m:X->Y` and fixed `K`, choose shifts
`c_(1,m),...,c_(K,m)` so that

```text
Law((B_m(T^(c_(j,m))x))_(j<=K)) -> lambda_Y^K.       (7.1a)
```

At fixed `m`, after choosing `j-1` shifts, every old joint atom is one fixed
set `F` and every new block atom is one fixed set `G`.  Mixing gives
`mu(F intersect T^(-c)G)->mu(F)mu(G)`.  Choose `c` past the finitely many
thresholds and outside all forbidden time differences, then induct on `j`.
The shifts depend on `m`; no uniform moving-set estimate is used.

Use `2 floor(N/r)` remote copies, pair them role by role, take fillers from a
proper marginal of one further paired block, and read an equiprobable
`N!`-atom permutation seed at one more remote time.  For this fixed `N` the
whole construction comes from one original orbit, and its common
`r`-marginal is exactly

```text
(mu tensor mu)^r
 + [floor(N/r)/binom(N,r)] [q-(mu tensor mu)^r].      (7.1b)
```

It is performed separately for each `N`, has no projective coherence, and
its retained coefficient is asymptotic to `(r-1)!N^(1-r)`.  This is a
literal one-origin finite extension, not an infinite extension or a
restatement of an abstract product joining.

### Symmetrizing a fixed orbit configuration

For distinct times `v_1,...,v_N`, the law

```text
rho_v=(T^(v_1),...,T^(v_N))_*mu
```

need not be exchangeable.  Averaging `rho_v` over `S_N` makes it exactly
exchangeable, but its `r`-marginal is the average of the symmetrized
off-diagonal laws of all `binom(N,r)` time subsets.  Only those subsets
whose shapes are known to be bad can be counted as retained bad color; the
other terms can be product, different defects, or cancellations.

For a fixed finite shape `S` and a finite time set `V`, let

```text
H_S(V)={E in [V]^r:E=g+S for some g in Z}.
```

The translating integer `g` is unique and the least point of `g+S`
determines it, so

```text
|H_S(V)|<=|V|.                                        (7.2)
```

Therefore the proportion of `r`-subsets whose bad law follows merely from
translation of one known shape is at most

```text
N/binom(N,r)=O_r(N^(1-r)).                            (7.3)
```

This is exactly the block-dilution scale.  Unknown cross-subsets cannot be
declared product: doing so would insert the missing order-`r` conclusion.

## 8. Ramsey and direct/Sidon attempts

### Ramsey homogenizes some color, not the bad color

Color an `r`-subset of a long time set by a small neighborhood of its
symmetrized off-diagonal law on finitely many tests.  Finite Ramsey gives a
large subset on which all `r`-laws have approximately one color.  Repeating
over finer test families can produce an order-indiscernible limit.

Since the probability-algebra reduct is stable and the pair laws are
product, Section 3 says that every infinite vertex-indiscernible limit so
obtained has the **product** color.  Ramsey therefore proves the existence
of homogeneous product subsequences; it does not promote a preselected bad
edge to a homogeneous bad clique.

Retention would require the bad color itself to have arbitrarily large
cliques, or at least a same-sign positive density strong enough to survive
vertex averaging.  Neither is supplied by one translated shape.

### Exact translate cliques are impossible

Already `r+1` increasing integers cannot have every `r`-subset translate
congruent to one fixed `r`-shape.  If

```text
y_1<...<y_(r+1),
```

the subset omitting an interior vertex has diameter `y_(r+1)-y_1`, while
the subset omitting `y_1` has strictly smaller diameter.  Translates (and
even reflected translates) have equal diameter.

There are also infinite translate-free sets for every fixed shape `S`.
Construct one greedily.  After finitely many vertices have been chosen,
only finitely many new integers can complete a translate of `S`, because
the role of the new point and the remaining `r-1` old points determine the
translation.  Avoid those finitely many values at the next step.  Thus the
known bad edges are not Ramsey-unavoidable.

### Direct/Sidon separation

A direct or Sidon choice of origins is useful for preventing accidental
collisions and for ensuring that every proper subconfiguration is
separated.  If one deliberately takes a disjoint union of `k` translates
of `S`, such a choice can arrange that the only recognizable copies are the
`k` intended blocks.  But then their density is precisely
`k/binom(kr,r)`.  Sidon separation controls coincidences of exponents; it
does not assert that a new `r`-shape has product law.  In this problem it is
therefore a clean way to realize block sparsity, not a mechanism for
vertex-level replication.

## 9. Ultrapowers and the finite-satisfiability barrier

Let `U` be a nonprincipal ultrafilter and let

```text
V_[a_m] [A_m]=[T^(a_m)A_m]
```

denote internal hyperpowers on the probability-algebra ultrapower.  The bad
tuple gives embeddings

```text
iota_i(A)=[T^(n_(i,m))A]                              (9.1)
```

whose every proper family is independent and whose full joint type is
`lambda`.

Three different extension operations must be separated.

1. **Extend one vertex type by nonforking.**  Stability supplies a Morley
   sequence of copies of the one-vertex type.  Its first `r` vertices are
   product; it does not contain the original dependent circuit as an
   initial segment.
2. **Extend the whole bad block type by nonforking.**  Stability supplies
   independent `lambda`-blocks.  This is legitimate block exchangeability,
   already covered by Section 6.
3. **Demand an indiscernible vertex sequence with bad `r`-type.**  This is
   a partial type containing, for every finite `N`, all permutation copies
   of the bad `r`-type.  Countable saturation applies only if every finite
   fragment is approximately satisfiable.  Theorem 4.1 shows a uniform
   failure of finite satisfiability once `N` is larger than `O_r(1/|c|)`.

Thus saturation does not turn one internal hyperpower circuit into an
indiscernible set.  Naming the hyperpowers does not help: it preserves the
one block's provenance but supplies no finite configurations realizing the
extension schema.  Conversely, forgetting the hyperpower tags before a
Morley construction gives copies with no reason to lie on the orbit of one
constant origin.

The common-anchor sunflower from Section 5 does survive in the ultrapower.
Its exchangeable tail can carry the common component detected by (5.7).
What is missing is a theorem putting that tail component back into a fixed
standard orbit algebra or a fixed invariant factor.  A moving Loeb
empirical selector is not such a standard factor.

## 10. Explicit structured couplings and loss of bad color

### 10.1 Symmetric parity law

On fair signs, for any `|theta|<=1`, define

```text
lambda_theta(x_1,...,x_r)
 =2^(-r)(1+theta product_i x_i).                      (10.1)
```

Every proper marginal is uniform product, the law is fully `S_r`-symmetric,
and its top coefficient is `theta`.  This is the canonical test for every
claim that proper-product symmetry alone forces product.  Theorem 4.1 says
that a fixed `theta!=0` has no arbitrarily large vertex-exchangeable
extensions.

### 10.2 Symmetrization can erase the entire defect

Let `mu` be uniform on a three-point set and choose bounded linearly
independent centered functions `a,b`, together with nonzero centered
functions `h_3,...,h_r`.  Put

```text
q(x_1,...,x_r)
 =[a(x_1)b(x_2)-b(x_1)a(x_2)] product_(j=3)^r h_j(x_j).
```

For sufficiently small nonzero `epsilon`,

```text
dlambda/dmu^r=1+epsilon q                             (10.2)
```

is positive.  Integrating out any coordinate kills `q`, so every proper
marginal is product.  The law is nonproduct, but swapping coordinates 1 and
2 changes `q` to `-q`; hence

```text
bar(lambda)=mu^r.                                     (10.3)
```

Therefore a random permutation may lose not merely a factor but the whole
bad color.  Retaining an exposed orientation label changes the language to
a colored or ordered structure; de Finetti for the original unmarked
vertices no longer applies to that label.

### 10.3 A nonzero finite defect for every `N`

For fair signs and `N>=r`, let

```text
e_r(x)=sum_(S in [N]^r) product_(i in S)x_i,
d rho_N/d mu^N=1+[theta/binom(N,r)]e_r(x),
|theta|<=1.                                           (10.4)
```

Since `|e_r|<=binom(N,r)`, this is an exchangeable probability density.
All Fourier coefficients below degree `r` vanish, so all proper marginals
are product, while the coefficient on each fixed `r`-set is

```text
theta/binom(N,r).                                     (10.5)
```

Thus nonproduct finite extensions exist at every size when the retained
coefficient is allowed to decay.  Compactness fails only for a **fixed**
bad type, exactly as Theorem 4.1 asserts.

### 10.4 The `O(1/N)` bound is sharp in small orders

For `r=3`, let `N=2^d-1`, take `U` uniform in `F_2^d`, and set

```text
X_a=(-1)^(a dot U),       a in F_2^d\{0}.
```

Randomly permute the `N` labels.  Distinct pairs are independent.  A triple
has product one exactly when `a+b+c=0`.  There are `N(N-1)/6` such unordered
triples, hence the common triple coefficient after permutation is

```text
1/(N-2).                                              (10.6)
```

For `r=4`, index `N=2^d` variables by vectors `(1,x)` in `F_2^(d+1)` and
use the same random-linear-functional construction.  Every three distinct
index vectors are linearly independent.  A fourfold product is one exactly
when `x_1+x_2+x_3+x_4=0`; counting gives common coefficient

```text
1/(N-3).                                              (10.7)
```

These models attain the `1/N` scale in Theorem 4.1.  They obtain many
overlapping linear circuits, not translates of one fixed one-dimensional
shape.  They therefore do not supply the missing orbit provenance.

## 11. The exact missing origin-sensitive conditions

The failed extension argument can be repaired only by adding a statement
which is absent from the hypotheses.  Two equivalent-looking formulations
make the gap concrete.

### Vertex-spread condition

For a fixed centered witness `f_1,...,f_r`, define the symmetrized orbit
coefficient

```text
kappa_m(v_1,...,v_r)
 =1/r! sum_(sigma in S_r)
   integral product_(j=1)^r T^(v_(sigma(j))) f_j dmu. (11.1)
```

To obtain a vertex-exchangeable contradiction one would need, for
arbitrarily large `N`, separated time arrays
`v_(1,m),...,v_(N,m)` for which the average of (11.1) over all `r`-subsets
has one fixed nonzero sign and magnitude bounded below independently of
`N`; the stronger clique version asks this of every `r`-subset.  Symmetrizing
the `N` orbit vertices would then retain a fixed bad coefficient while all
proper marginals tend to product.

Theorem 4.1 proves that such arrays cannot exist for arbitrarily large `N`.
The original graph joining controls one bad edge, common translations
control only `O(N)` edges, and Ramsey does not preserve their color.  Thus
vertex spread is a genuine new origin identity, not a compactness
consequence of being powers of one generator.

### Standard-selector condition

The anchored sunflower and (5.7) force a common high-order petal component.
A contradiction would follow if one could prove that this component is
measurable in a fixed standard remote-tail or invariant factor of the
original system, or if one could prove pairwise orthogonality of the petal
products from their internal hyperpower relations.  Mixing would then kill
the fixed selector or Bessel would kill the repeated correlation.

What the construction actually supplies is only a block-exchangeable tail
or a moving Loeb empirical variable.  It need not be a fixed observable,
and `E G_jG_k` lies at order `2r-2`, outside the minimality hypothesis.  The
secret-sharing sunflower (5.8) saturates every origin-free constraint while
keeping the selector nontrivial.

These are the two precise frontiers:

```text
one bad orbit circuit
   --missing positive-density/permutation-coherent propagation-->
vertex exchangeability,

block-exchangeable sunflower tail
   --missing standard-origin localization-->
fixed factor or orthogonal petals.
```

Neither arrow is supplied by translations, random origins, Ramsey/Sidon
selection, or ultrapower saturation.

## 12. Final audit

* Infinite de Finetti is decisive only for **vertices**, not rows, petals,
  cubes, or other compound blocks.
* A non-symmetric bad joining must first be symmetrized; the symmetrized
  defect can be zero.
* A colored orientation can retain an antisymmetric coefficient only by
  adding structure not present in the original exchangeable joining.
* Common translations preserve one bad block but create only linearly many
  recognized bad `r`-sets.  Unknown cross shapes cannot be called product
  without assuming the desired order-`r` mixing.
* Ramsey gives an unspecified homogeneous color.  Stable de Finetti shows
  that an infinite homogeneous vertex color with product pairs must be the
  product color.
* Ultrapower saturation requires finite satisfiability; Theorem 4.1 gives a
  quantitative finite inconsistency for a fixed bad coefficient.
* The orbit tail does force a genuine common-anchor sunflower, but the
  Bessel step requires `2r-2`-point control.  The common component in (5.7)
  is allowed and is realized exactly by (5.8).

Hence R-070 closes the pure exchangeable/indiscernible-extension route.
Reopen it only with a proved one-generator identity that supplies vertex
spread of a noncancelling defect or localizes the sunflower directing
component in a fixed standard orbit factor.
