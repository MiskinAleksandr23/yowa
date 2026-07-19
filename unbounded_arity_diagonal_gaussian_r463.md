# R-463: unbounded-arity clusters and the diagonal Gaussian moment bridge

## 0. Scope

Assume that a mixing automorphism `T` has a nonproduct separated
off-diagonal cluster whose proper coordinate marginals are product.  This
note combines the origin-preserving conditional-square construction of
R-425 with the physical complete-grid cumulant calculation of R-446.  It
records exactly what the unbounded arity buys and audits whether one may
diagonalize it into the missing common-to-independent bridge.

The conclusion is a genuine all-fixed-degree Gaussianization statement
for finite Koopman polynomials of the same `T`.  It does not identify the
common-word and independently rematched statistics: the joining, its
arity, and its response payload change along the arity diagonal.  That
quantifier loss is explicit below.

## 1. Unbounded-arity physical Gaussianization

Let `lambda_0 in C_(r_0)(T)` be nonproduct and have product law on every
proper coordinate marginal.  Iterating R-425 gives

```text
lambda_n in C_(r_n)(T),
r_n=2^n(r_0-2)+2,                                    (1.1)
```

with the same two properties.  Fix `K>=3` and choose `n` with `r_n>K`.
Let `p^(n)(m)` be a separated row realizing `lambda_n`, normalized by a
common translation, and let `eta_(n,d)` be its literal ordered depth-`d`
same-row hierarchy.  For bounded centered `f_1,...,f_K`, write

```text
A_(n,d)f=r_n^(-d/2) sum_(w in [r_n]^d) J_w f.        (1.2)
```

### Proposition 1.1

For every `2<=k<=K`, every indices `i_1,...,i_k`, and every `d>=0`,

```text
kappa_k(A_(n,d)f_(i_1),...,A_(n,d)f_(i_k))
 =r_n^(d(1-k/2)) kappa_k(f_(i_1),...,f_(i_k)).       (1.3)
```

In particular, as `d->infinity`, all joint moments of total degree at
most `K` tend to the Wick moments with covariance
`int f_i f_j dmu`.

#### Proof

At finite scales (1.2) unfolds into a composition of the commuting
Koopman polynomials

```text
R_m=r_n^(-1/2)sum_(a<r_n)U_T^(p_a^(n)(m)).           (1.4)
```

Commute the oldest polynomial next to the fixed observable before taking
its row limit.  In a joint `k`-cumulant expansion, every label map using
between two and `k` row labels is contained in a proper coordinate
marginal of `lambda_n`, and hence its mixed cumulant is zero.  Since
`k<r_n`, no surjective all-role label map occurs.  The `r_n` constant
label maps give the multiplier `r_n^(1-k/2)`.  Iteration in the literal
nested order proves (1.3).  The moment--cumulant formula gives the last
claim.  No limit exchange or mixing above the least failed order is used.

### Corollary 1.2 (one ordinary diagonal of finite graph polynomials)

Fix a countable bounded dense family `(f_j)` in `L^p(mu)` for every finite
`p`.  There are finite uniform Koopman polynomials

```text
P_N=r_(n_N)^(-d_N/2)
    sum_(w in [r_(n_N)]^(d_N)) U_T^(q_(N,w))         (1.5)
```

obtained from ordinary finite stages of the R-425/R-446 graph
constructions such that, for the first `N` functions, all joint moments
of total degree at most `N` are within `1/N` of their Gaussian Wick
values.  The sites `q_(N,w)` may be chosen distinct and with minimum gap
tending to infinity.

#### Proof

Choose `n_N` with `r_(n_N)>N`, then `d_N` large in (1.3).  The hierarchy
moment is an iterated ordinary cluster limit of finite expressions.  For
the finite list of moment tests, choose its finitely many scale indices
successively far enough to approximate the iterated limit within `1/N`.
At each choice require the new row gaps to dominate the diameter of all
previous partial sums; this makes all final word sums distinct and gives
the declared minimum gap.  A diagonal choice over the finite test list
finishes.

This corollary is an ordinary numerical statement; ultrafilters are not
needed.

## 2. The response ledger along the arity diagonal

For a joining `lambda_n`, reroot at one coordinate and let

```text
C_n:L2_0(mu)->tensor_(j<r_n-1)L2_0(mu)               (2.1)
```

be its full Hoeffding response operator.  Nonproductness says only
`C_n!=0`.  R-425 realizes `lambda_(n+1)` by taking two conditional replicas
and deleting their common anchor.  If `Q_n` is the corresponding Markov
operator, a witness `h` in the remote block has new covariance

```text
int h(y^0)h(y^1)d lambda_(n+1)
 -(int h dmu^(r_n-1))^2
 =||Q_n h-int h||_2^2.                              (2.2)
```

Thus the lift preserves the assertion "some response is nonzero", but it
does not preserve a fixed scalar payload, a fixed lower bound, or a fixed
operator norm.  In the soft sector the relevant singular values square at
each conditional replica step (R-448); in the hard sector a norm-one
common factor may persist.  Consequently (1.3) cannot be applied with one
fixed nonzero `y=Cf` while sending `r_n` to infinity unless an additional
hard-factor theorem supplies that compatibility.

## 3. Why the diagonal CLT does not perform independent rematching

For one fixed `lambda_n`, put `s_n=r_n-1`.  On `s_n` role copies the two
word statistics are

```text
B_(n,d)y=N^(-1/2)sum_w J_w^(tensor s_n)y,
D_(n,d)y=(A_(n,d)^(tensor s_n))y,
N=r_n^d.                                             (3.1)
```

The first is an empirical/common-word CLT statistic; the second is the
degenerate independently rematched `s_n`-fold chaos.  Proposition 1.1,
even for arbitrarily large `r_n`, concerns `B_(n,d)` after regarding the
role product as one base system.  It gives no state-preserving map from
`B_(n,d)y` to `D_(n,d)y`.  Their Hilbert angle remains

```text
N^((1-s_n)/2),                                       (3.2)
```

and positive averaging over the `N^(s_n-1)` rematchings retains exactly
that attenuation (R-442/R-453).

Nor may one take `n=n(K)` in Proposition 1.1 and conclude moment
convergence for a single response law.  The logical form obtained is

```text
for every K there exist lambda_(n(K)), y_(n(K)), d
such that moments up to K have the stated behavior,                  (3.3)
```

whereas the missing comparison would require one fixed
`lambda,y!=0` and a norm-preserving positive rematching for all depths.
Interchanging these quantifiers would silently assume uniform response
or compatibility across the conditional-square tower.

As a sanity check, every mixing Bernoulli shift admits lacunary finite
Koopman sums with the Gaussian moment property of Corollary 1.2.  Hence
that property alone cannot distinguish a bad off-diagonal origin.  The
abstract hard-parity secret-sharing tower also satisfies (1.3) at every
finite degree while retaining common secrets, showing that finite-moment
Gaussianization and private high-arity response are probabilistically
compatible.  The latter model is not asserted to have the required
one-`T` off-diagonal origin.

## 4. Status

R-425 plus R-446 removes the fixed-degree incidence boundary by allowing
the arity to vary: every prescribed finite moment range can be made purely
Gaussian in a genuine one-`T` physical hierarchy.  It does not remove the
alignment/positivity boundary, because the nonproduct response is not
uniformly identified along that varying-arity diagonal.  Any use of this
route must add an origin theorem giving either a persistent hard payload
or a positive common-to-independent rematching; neither is contained in
the diagonal moment statement.
