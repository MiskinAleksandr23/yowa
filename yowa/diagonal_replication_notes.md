# Diagonal reindexing, replicated defects, and the secret-sharing boundary

This route uses a property absent from the moving-partition model of R-017:
the observables are fixed, so every subsequence and every simultaneous
reindexing of a convergent bad sequence has the same one-block limit.  It
produces countably many copies of the defect sharing one diagonal anchor.
The exact replication lemma is stronger than an isolated off-diagonal
joining, but an explicit exchangeable secret-sharing array shows that
replication and all proper-product laws still do not force the product.

## 1. Minimal-order normalization

Suppose `r>=3` is the least failed order.  After a common time translation,
a fixed coordinate permutation, and passage to a subsequence, write the bad
tuples as

```text
0=n_0^m<n_1^m<...<n_(r-1)^m,
min_i(n_(i+1)^m-n_i^m)->infinity.                       (1)
```

Pass once more so that the off-diagonal joinings converge:

```text
Delta_m=(Id,T^(n_1^m),...,T^(n_(r-1)^m))_*mu -> lambda. (2)
```

Minimality says every proper marginal of `lambda` is the corresponding
product marginal, while `lambda!=mu^r`.

## 2. Exact diagonal replication lemma

**Lemma 2.1.**  There are integers `K_m->infinity` and indices
`k(m,j)`, `1<=j<=K_m`, such that

```text
min |n_i^(k(m,j))-n_l^(k(m,j'))| -> infinity            (3)
```

over all distinct remote sites `(j,i)!=(j',l)`, and for every fixed `j`,

```text
(Id,T^(n_1^(k(m,j))),...,T^(n_(r-1)^(k(m,j))))_*mu
       ->lambda.                                        (4)
```

Consequently, in a metric probability-algebra ultrapower there are
subalgebras

```text
A_0=A_Delta,
A_(j,i)=U^[n_i^(k(m,j))] A_Delta                         (5)
```

such that every collection of at most `r-1` distinct algebras in (5) is
jointly independent, whereas for every standard `j` the `r` algebras

```text
A_0,A_(j,1),...,A_(j,r-1)                               (6)
```

have joint law `lambda`.

**Proof.**  Thin (1) so its least remote time and every internal gap exceed
the subsequence index.  For each `m`, choose successively `K_m=m` tuple
indices, each so far out that its least remote time exceeds the largest
remote time already selected by `m`.  This proves (3), and all selected
indices tend to infinity, proving (4) from (2).  Formula (5) then has the
law asserted in (6).  Any at most `r-1` selected algebras correspond at
stage `m` to a pairwise-separated tuple of at most `r-1` fixed observables;
minimality of `r` gives its product law.  Approximation by a countable dense
algebra extends the assertion to the completed subalgebras.  QED.

The fixed diagonal copy is essential in this proof.  Reindexing the
moving events `[P_m]` in R-017 replaces them by `[P_(k(m,j))]`; there is no
single common anchor algebra whose one-block law is forced to remain the
same under all rows.

## 3. Exchangeable refinement

For a countable dense family of bounded observables in each algebra, take
joint distributional cluster points of the replicated blocks.  Repeated
finite Ramsey thinning, followed by a diagonal argument over the dense
family and the block length, gives a spreadable subsequence of blocks.
Spreadability of a sequence of random elements in a standard Borel space
implies exchangeability.  Thus the replication can be represented on an
ordinary probability space by

```text
X_0, W_1,W_2,...,       W_j=(X_(j,1),...,X_(j,r-1)),    (7)
```

where the `W_j` are exchangeable conditional on the distinguished `X_0`,
each `(X_0,W_j)` has law `lambda`, and all proper selections covered by
Lemma 2.1 have product law.

Conditional de Finetti supplies a random directing probability measure
`Theta` on `X^(r-1)` such that the blocks are conditionally iid given the
exchangeable invariant sigma-algebra (which may retain information about
`X_0`).  For `r=3`, independence of two copies of the first remote
coordinate gives, for every centered bounded `f`,

```text
E[(int f(y) dTheta(y,z))^2]=0,                           (8)
```

and similarly for the second coordinate.  Hence both one-coordinate
marginals of `Theta` equal `mu` almost surely.  Nothing forces the random
coupling `Theta` itself to be `mu^2`, or to be independent of `X_0`.

## 4. Exact exchangeable secret-sharing test

Let `G` be a nontrivial compact metrizable abelian group with Haar measure.
Take a Haar variable `S`, and independently for every `j` take Haar pads

```text
Y_(j,1),...,Y_(j,r-2).
```

Set

```text
Y_(j,r-1)=S-sum_(i=1)^(r-2)Y_(j,i).                    (9)
```

Then the blocks `W_j=(Y_(j,1),...,Y_(j,r-1))` are iid conditional on `S`
and exchangeable in `j`.  Every collection of at most `r-1` distinct
variables among `S` and all the pad coordinates has product Haar law.  To
verify this, observe that a proper selection leaves at least one independent
Haar input in every equation (9); the corresponding triangular linear map
has full row rank.  On the other hand,

```text
S=sum_(i=1)^(r-1)Y_(j,i)                                (10)
```

for every `j`, so each anchored `r`-tuple is nonproduct.

Taking every variable in (9) to be an entire copy of a Bernoulli compact
group shift and applying (9) coordinatewise makes the array invariant and
mixing under the simultaneous shift.  Thus invariance, exchangeability,
mixing of every coordinate system, all proper-product laws, and countably
many replicated defects are mutually compatible.

For finite replication, the same phenomenon needs only logarithmic seed
entropy: finite-field linear forms give `N` pairwise-independent shares
from `O(log N)` Haar bits.  Hence zero entropy or sublinear name complexity
does not turn Lemma 2.1 into an additive information contradiction.

## 5. Surviving issue

Diagonal reindexing is a genuine origin-sensitive consequence: a bad fixed
correlation automatically replicates around one common standard anchor.
The secret-sharing model proves that this consequence alone, even after an
exchangeable refinement and conditional de Finetti, is insufficient.

What remains unrepresented in Section 4 is the simultaneous affine field

```text
U^(sum_(j,i) q_(j,i) alpha_(j,i)) A_Delta,
q_(j,i) in Z,                                           (11)
```

inside hyperpowers of one standard generator, with the anchor still the
constant diagonal copy.  Free-abelian Ledrappier/secret-sharing fields
model every bounded standard part of (11), and R-017 models the internal
cyclic relations with a moving anchor.  A contradiction requires an
identity that uses constant diagonal standardness and the unbounded cyclic
relations at once; replication, Ramsey exchangeability, and de Finetti do
not provide it.
