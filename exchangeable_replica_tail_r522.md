# R-522 — Exchangeable replica tails, separate block shifts, and the exact contiguity wall

## 0. Outcome and scope

Let `r=s+1` be a least failed mixing order and let `lambda` be a
nonproduct off-diagonal cluster along a pairwise-separated row.  After
disintegrating over one marked coordinate,

```text
lambda(dx,dy)=mu(dx) kappa_x(dy),             y in Y=X^s,       (0.1)
```

every proper coordinate marginal of `kappa_x` is the corresponding product
marginal and `int kappa_x dmu(x)=mu^s`.  This report develops the infinite
replica route without assuming an abstract de Finetti family has the required
one-`Z` origin.

The following facts are proved.

1. There is one triangular array of ordinary integer times, with the minimum
   separation of *all* its cells tending to infinity, whose first `k` blocks
   converge for every fixed `k` to

   ```text
   rho_k(dx,dy^1,...,dy^k)
      =mu(dx) product_(j=1)^k kappa_x(dy^j).                     (0.2)
   ```

   Thus all finite conditional-iid replicas really are ordinary one-orbit
   off-diagonal limits.  No Cesaro or density-one assertion is used.

2. In the projective limit `rho_infinity`, the replica tail is exactly the
   directing factor `sigma(kappa_x)`.  Its time action is the factor
   `kappa_x -> kappa_(Tx)=T_*^s kappa_x`; hence it is a mixing factor, not an
   invariant random variable.  Ergodicity therefore does not make it
   trivial.

3. Shifting replica block `j` by an arbitrary fixed integer `a_j` is also
   licensed by ordinary separated diagonals.  If

   ```text
   q_F(x)=int F d kappa_x,
   ```

   then the exact shifted-replica identity is

   ```text
   E[f(x) product_j F_j(S^a_j y^j)]        (S=T^s)
      =int f(x) product_j q_(F_j)(T^a_j x)dmu(x).                 (0.3)
   ```

   Thus separate shifts reproduce ordinary correlations in the directing
   factor; they do not make the directing kernel invariant.

4. There is a sharp Hellinger/zero-one dichotomy.  Let `nu` be the row-only
   law `int kappa_x^tensor-infinity dmu(x)`, and let `R_(N,h)` shift the first
   `N` complete replica blocks by `S^h=(T^s)^h`, leaving the rest fixed.  The
   number

   ```text
   c_h=Hel(kappa_x,kappa_(T^h x))                                (0.4)
   ```

   is almost surely constant, and

   ```text
   Hel(nu,(R_(N,h))_*nu)=c_h^N.                                 (0.5)
   ```

   For `h!=0`, either `kappa_x=mu^s` almost surely, or `c_h<1` and the two
   measures in (0.5) become asymptotically singular in total variation.
   Shifting any infinite coinfinite set of replica labels already gives a
   measure singular to `nu` in the nonconstant case.

5. Consequently, any one of the following additional origin statements
   would force `kappa_x` to be constant: invariance or nonsingularity under
   one infinite coinfinite partial block shift, uniform contiguity of the
   prefix-shifted laws, or a replica-number-uniform Hellinger lower bound.
   Conversely, each statement holds when `kappa_x` is constant.  This is an
   exact constancy criterion, not a proof that the needed statement follows
   from twofold mixing.

6. A Bernoulli noisy-parity process satisfies exchangeability,
   conditional iid, equivariance, proper-product faces, a Bernoulli (hence
   mixing-of-all-orders) tail dynamics, every finite separate-shift identity,
   and nevertheless has a nonconstant directing kernel.  In that model the
   partial shifts are singular exactly as (0.5) predicts.  It is not claimed
   to be an off-diagonal cluster of the Bernoulli shift; it shows that a
   successful final identity must use more than the abstract replica and
   time-action package.

The exact unresolved step in this family is therefore not a vague appeal to
de Finetti.  It is a uniform-in-replica-number comparison between two
projective off-diagonal limits differing by bounded shifts on an increasing
set of complete blocks.  Twofold mixing controls every fixed pair of cells
but supplies no such contiguity.  In fact, at every finite physical stage the
two full-state graph joinings are normally mutually singular, so Hellinger
semicontinuity cannot provide the comparison.

## 1. Least failed order and the anchored kernel

Assume `T` is mixing and that some finite order fails.  Let `r>=3` be the
least failed order and put `s=r-1`.  Translating every tuple by its zeroth
time gives integers

```text
d(m)=(d_1(m),...,d_s(m))
```

such that

```text
min({|d_i(m)|:i<=s}
    union {|d_i(m)-d_j(m)|:i!=j}) -> infinity.                   (1.1)
```

After passing to a subsequence of a bad sequence, the graph joinings

```text
Delta_m=Law(x,T^d_1(m)x,...,T^d_s(m)x)                           (1.2)
```

converge on a countable determining algebra to a joining `lambda`.  The
ordinary bad correlation ensures `lambda!=mu^r`.  Minimality of `r` and
(1.1) imply

```text
(lambda)_I=mu^I                    for every proper I subset [r]. (1.3)
```

Negative and interlaced times cause no change: all uses of (1.1) are through
absolute differences.

Disintegrate over coordinate `0` as in (0.1).  Standard-Borel
disintegration and (1.3) give, on one conull set,

```text
(kappa_x)_J=mu^J                  for every proper J subset [s], (1.4)
int kappa_x dmu(x)=mu^s,                                      (1.5)
kappa_(Tx)=(T^s)_*kappa_x.                                   (1.6)
```

To verify (1.4), test the marginal on `{0} union J`; it is product by
(1.3), so its conditional law over `x` is the constant kernel `mu^J`.
Equation (1.6) follows from diagonal invariance of `lambda` and uniqueness of
disintegration.

For bounded `F` on `Y=X^s`, define the Markov operator

```text
QF(x)=int F(y)d kappa_x(y).                                  (1.7)
```

Then, for every bounded `b` on `X`,

```text
int b(x)F(T^d_1(m)x,...,T^d_s(m)x)dmu(x)
  ->int b(x)QF(x)dmu(x).                                     (1.8)
```

Rectangle tests give (1.8) first on a countable algebra.  Since the remote
row marginal tends to `mu^s`, bounded approximation in `L1(mu^s)` extends it
to every bounded measurable `F` needed below.

Finally,

```text
kappa_x is a.e. constant  <=>  kappa_x=mu^s a.e.
                            <=> lambda=mu^r.                    (1.9)
```

Thus a bad cluster makes the directing kernel genuinely nonconstant.

## 2. A single ordinary one-orbit triangular replica array

The next lemma gives the exact quantifiers needed for countably many
replicas.  It avoids treating an arbitrary abstract conditional product as
though it had cyclic provenance.

### Lemma 2.1 (simultaneous triangular replica realization)

There are, for every `M>=1`, indices

```text
m_(M,1),...,m_(M,M)                                             (2.1)
```

such that, with

```text
Y_j^M(x)=(T^d_1(m_(M,j))x,...,T^d_s(m_(M,j))x),                 (2.2)
```

the following hold.

1. All physical cells are separated at scale `M`:

   ```text
   min |u-v| >=M,                                                (2.3)
   ```

   where `u,v` range over distinct elements of
   `{0} union {d_i(m_(M,j)):i<=s,j<=M}`.

2. For every fixed `k`,

   ```text
   Law(x,Y_1^M,...,Y_k^M)
      ->mu(dx) product_(j=1)^k kappa_x(dy^j)                    (2.4)
   ```

   as `M->infinity`, on all bounded measurable cylinder tests.

#### Proof

Choose countable bounded algebras `B_0 subset L-infinity(X)` and
`Phi subset L-infinity(Y)` determining the respective standard probability
algebras.  At stage `M`, impose only the first `M` tests and an error
`epsilon_M`, where `epsilon_M->0` fast enough to absorb the finite
telescoping constants.

Select the row indices backwards, from label `M` down to label `1`.  When
rows with labels greater than `j` have already been selected, every product
of their finitely many tested observables is one fixed bounded function of
`x`.  Equation (1.8) permits choosing `m_(M,j)` so far out that replacing
each tested `F(Y_j^M)` by `QF(x)` changes every currently listed integral by
at most `epsilon_M`.  At the same time, (1.1) and

```text
|d_i(m)-c|->infinity            for every fixed integer c       (2.5)
```

allow the new row to be chosen at distance at least `M` from zero and from
all already selected cells.  Include in the finite test list all products
of the `QF` functions that will occur when earlier labels are eliminated.

Starting with a product involving any selected subset of row labels,
eliminate its least label, then the next, and so on.  The construction and a
finite telescoping sum give

```text
int b(x) product_(j in J)F_j(Y_j^M(x))dmu
  =int b(x) product_(j in J)QF_j(x)dmu+o_M(1)                    (2.6)
```

for every fixed finite test.  This is precisely (2.4).  The remaining
within-row inequalities in (2.3) follow from (1.1).  A diagonal enumeration
over `B_0` and `Phi`, followed by the same uniform symmetric-difference
approximation used for ordinary joining convergence, proves (2.4) for all
measurable cylinders.  QED

Every stage in Lemma 2.1 is a single map from the original point `x`; there
are no independent external copies.  For each fixed `k`, (2.3) is the full
pairwise-separation hypothesis of the problem for the `1+ks` displayed
times.

The laws in (2.4) are projectively consistent.  Kolmogorov extension gives

```text
rho_infinity(dx,dy^1,dy^2,...)
 =mu(dx) product_(j>=1)kappa_x(dy^j).                            (2.7)
```

This is an abstract infinite law only after every finite ordinary diagonal
has been certified by Lemma 2.1.

## 3. The tail is exactly the directing factor

Let

```text
nu(dy^1,dy^2,...)=int product_(j>=1)kappa_x(dy^j)dmu(x)          (3.1)
```

be the row-only marginal, and let

```text
Tail=intersection_(N>=1)sigma(y^j:j>=N).                         (3.2)
```

Write `K(x)=kappa_x`, viewed as a point of the standard Borel space
`Prob(Y)`.

### Lemma 3.1 (exact tail identification)

Modulo completion under `rho_infinity`,

```text
Tail=sigma(K(x)).                                                (3.3)
```

#### Proof

Let `(F_l)` be a countable bounded convergence-determining family on `Y`.
Conditional on `x`, the rows are iid, so simultaneously for every `l`,

```text
N^-1 sum_(j=1)^N F_l(y^j) ->int F_l dK(x)       almost surely.   (3.4)
```

Deleting finitely many rows leaves the limits unchanged.  Hence `K(x)` is
tail measurable.

Conversely, conditional on `K`, the rows have product law `K^infinity`.
Kolmogorov zero-one makes its tail trivial.  If `A` is a tail event, then
`p(K)=P(A|K)` is `0` or `1` almost surely and

```text
E[(1_A-p(K))^2]=E[p(K)-p(K)^2]=0.                               (3.5)
```

Thus `A` is `sigma(K)`-measurable.  QED

Let `S=T^s` on `Y` and `V(K)=S_*K` on `Prob(Y)`.  Equation (1.6) says

```text
K(Tx)=V(K(x)).                                                  (3.6)
```

The diagonal transformation `S^infinity` preserves `nu`, maps the tail to
itself, and induces `V` on the tail factor.  If `theta=K_*mu`, then for all
bounded measurable `Phi,Psi` on `Prob(Y)`,

```text
int Phi(K)Psi(V^nK)dtheta(K)
 =int Phi(K(x))Psi(K(T^n x))dmu(x)
 ->int Phi dtheta int Psi dtheta.                               (3.7)
```

Thus the tail factor is mixing.  This does **not** say each tail event is
fixed by `S^infinity`; it says the tail sigma-algebra is globally invariant
and carries a possibly nontrivial mixing action.  The noisy-parity model in
Section 7 realizes this distinction with a Bernoulli tail.

## 4. Admissible separate shifts and what they actually imply

For integers `a_1,...,a_k`, apply `S^a_j` to row `j`.  From (1.6),

```text
(S^a)_*kappa_x=kappa_(T^a x).                                  (4.1)
```

Consequently the shifted finite law is

```text
rho_k^a(dx,dy^1,...,dy^k)
 =mu(dx) product_(j=1)^k kappa_(T^a_j x)(dy^j).                  (4.2)
```

It has ordinary one-orbit provenance: in Lemma 2.1 replace every physical
time `d_i(m_(M,j))` by `d_i(m_(M,j))+a_j`.  Fixed integer perturbations do
not affect the limit in (2.3).  Equivalently, (4.2) is the coordinatewise
pushforward of (2.4).  This proves (0.3).

For an arbitrary fixed integer sequence `a=(a_j)_(j>=1)`, the coordinate
map

```text
R_a(y^1,y^2,...)=(S^a_1y^1,S^a_2y^2,...)                       (4.3)
```

is a Borel bijection.  Every finite marginal of `(R_a)_*nu` has the ordinary
origin just described.  Moreover `R_a` maps the coordinate tail bijectively
onto itself.  A known, label-dependent de-shift therefore retains the full
directing factor; large values of the `a_j` do not by themselves erase it.

The next calculation makes the point quantitative.

### Lemma 4.1 (fixed tests wash out, de-shifted tests do not)

Suppose the integer sequence `(a_j)` satisfies, for every fixed `H`,

```text
# {(j,l):1<=j<l<=N, |a_j-a_l|<=H}=o(N^2).                       (4.4)
```

For every bounded `F` on `Y`, under `(R_a)_*nu`,

```text
N^-1 sum_(j=1)^N F(y^j) ->int F dmu^s              in L2,       (4.5)
```

whereas

```text
N^-1 sum_(j=1)^N F(S^-a_j y^j) ->QF(x)             in L2        (4.6)
```

in the extension retaining `x`.

#### Proof

Conditional on `x`, the rows in (4.2) are independent and

```text
E[F(y^j)|x]=q_F(T^a_j x),       q_F=QF.                         (4.7)
```

The conditional variance of their average is `O(||F||_infinity^2/N)`.
For the conditional mean, expand its squared centered norm.  Mixing makes
`<q_F-Eq_F,U_T^n(q_F-Eq_F)>` small for `|n|>H`; (4.4) makes the remaining
pair count `o(N^2)`.  This proves (4.5).  After applying `S^-a_j`, the rows
are iid with law `kappa_x`, so the conditional strong law proves (4.6).
QED

Hence the common empirical measure of the visibly shifted blocks can tend
to product while the full labelled tail remains nontrivial.  Replacing
label-dependent tests by the fixed tests in (4.5) is a genuine weakening.

## 5. Partial-shift Hellinger amplification

For probability measures `P,Q` on a standard Borel space, write

```text
Hel(P,Q)=int sqrt(dP/dsigma dQ/dsigma) dsigma in [0,1]           (5.1)
```

for their Hellinger affinity; the value is independent of the dominating
measure `sigma`.  It equals `1` exactly when `P=Q`, and

```text
Hel(P^N,Q^N)=Hel(P,Q)^N.                                       (5.2)
```

Fix `h!=0`.  Define `R_(N,h)` on the row array by shifting rows
`1,...,N` by `S^h` and fixing all later rows.  Put

```text
nu_(N,h)=(R_(N,h))_*nu.                                        (5.3)
```

### Theorem 5.1 (exact affinity exponent)

There is a constant `c_h in [0,1]` such that

```text
Hel(kappa_x,kappa_(T^h x))=c_h                for a.e. x,        (5.4)
Hel(nu,nu_(N,h))=c_h^N                        for every N.       (5.5)
```

Furthermore,

```text
c_h=1  <=>  kappa_x=mu^s a.e.                                  (5.6)
```

For a nonproduct cluster, `c_h<1` for every `h!=0`, and

```text
||nu-nu_(N,h)||_TV ->1.                                        (5.7)
```

Here total variation is `sup_A|nu(A)-nu_(N,h)(A)|`.

#### Proof

Hellinger affinity is invariant under a common bimeasurable pushforward.
Using (1.6),

```text
Hel(kappa_(Tx),kappa_(T^(h+1)x))
 =Hel(S_*kappa_x,S_*kappa_(T^h x))
 =Hel(kappa_x,kappa_(T^h x)).                                  (5.8)
```

Mixing makes `T` ergodic, so (5.4) is constant.

The untouched infinite tail in both `nu` and `nu_(N,h)` empirically recovers
the same `K`.  Disintegrating both measures over this common tail parameter
gives

```text
nu        =int theta(dK) K^N tensor K^tail,
nu_(N,h) =int theta(dK) (V^hK)^N tensor K^tail.                  (5.9)
```

For two measures with the same base marginal, Hellinger affinity is the
base integral of the conditional affinities.  Applying this disintegration
identity and (5.2) to (5.9) gives

```text
Hel(nu,nu_(N,h))
 =int Hel(K,V^hK)^N dtheta(K)=c_h^N,                            (5.10)
```

which proves (5.5).

If `c_h=1`, then `kappa_(T^h x)=kappa_x` almost surely.  For every member
`F` of a countable determining family, `QF` is `T^h`-invariant.  Since a
mixing transformation has every nonzero power ergodic, all these functions
are constant.  Hence `kappa_x` is constant and (1.5) identifies it with
`mu^s`.  The converse is immediate.  Finally,

```text
1-||P-Q||_TV <=Hel(P,Q),                                       (5.11)
```

so (5.7) follows from `c_h^N->0`.  QED

This is stronger than merely finding one tail event on which contiguity
fails.  It says any nonzero directing channel is amplified by iid replicas
into an exponentially sharp phase distinction between an unshifted prefix
and an `h`-shifted prefix.

### Corollary 5.2 (infinite coinfinite partial shifts)

Let `J subset N` have both `J` and `J^c` infinite, and let `R_(J,h)` shift
exactly the rows in `J` by `S^h`.  If `kappa_x` is nonconstant, then

```text
(R_(J,h))_*nu perpendicular nu.                                (5.12)
```

#### Proof

Under `nu`, the empirical measures along `J` and `J^c` both converge to
`K`.  Under the shifted law they converge to `V^hK` and `K`, respectively.
By (5.6), `V^hK!=K` almost surely.  The event that the two empirical limits
are equal therefore has probabilities `1` and `0` under the two laws.
QED

### Corollary 5.3 (the exact uniform-contiguity criterion)

For fixed `h!=0`, the following are equivalent in this setup.

1. `kappa_x=mu^s` almost surely.
2. Every partial block shift `R_(N,h)` preserves `nu`.
3. The sequence `(nu_(N,h))` is contiguous with respect to `nu`: whenever
   `nu(E_N)->0`, one has `nu_(N,h)(E_N)->0`.
4. For one infinite coinfinite `J`, `(R_(J,h))_*nu` is not singular to
   `nu`.

Only `3=>1` needs an argument beyond Theorem 5.1.  If the tail is
nontrivial, choose a tail event `A` with `0<nu(A)<1`, and cylinder events
`B_N in sigma(y^1,...,y^N)` with `nu(A triangle B_N)->0`.  Tail membership is
unchanged by altering the first `N` rows, while `R_(N,h)` agrees with the
global shift `S^(h infinity)` on `B_N`.  Hence, with
`E_N=A triangle B_N`,

```text
nu_(N,h)(E_N)
 =nu(A triangle (S^(h infinity))^-1 B_N)
 ->nu(A triangle (S^(h infinity))^-1A)>0.                       (5.13)
```

The last inequality follows because the tail factor is ergodic under
`V^h`.  Thus contiguity fails.

Corollary 5.3 is the precise 0-1/positivity identity sought by this branch.
What is not proved is that ordinary off-diagonal origin supplies any of
conditions 2--4.

## 6. Why literal graph origin does not give the missing affinity bound

For each fixed `N`, both `nu` and `nu_(N,h)` are limits of ordinary
pairwise-separated graph joinings: the latter is obtained by adding `h` to
every time in the first `N` complete blocks while retaining at least one
unshifted tail block.  This bounded modification is fully legitimate, but
it does not preserve the limiting law.  Notice that the prefix marginals
alone are equal: shifting *all* of their blocks is one global shift after
integrating the anchor.  The discrepancy in Theorem 5.1 is entirely across
the shifted-prefix/unshifted-tail interface.

There is not even a finite-stage nonsingularity estimate to pass to the
limit.  Suppose the nontrivial mixing system is essentially free, as every
nontrivial mixing automorphism is.  For an integer vector
`u=(u_1,...,u_L)`, let

```text
Gamma_u=Law(T^u_1x,...,T^u_Lx).                                 (6.1)
```

If two vectors `u,v` do not differ by one common additive constant, then

```text
Gamma_u perpendicular Gamma_v.                                 (6.2)
```

Indeed, an intersection of their graph supports would give, after using
one coordinate to identify the two base points,

```text
u_l-u_1=v_l-v_1              for every l                          (6.3)
```

outside the null set of periodic points.  A partial block shift changes
some but not all relative differences, so (6.2) applies.

Thus the physical unshifted and prefix-shifted laws have Hellinger affinity
zero at every finite stage.  Weak limits may have the positive affinity
`c_h^N`, since Hellinger affinity has no lower semicontinuity capable of
repairing (6.2).  The common one-orbit source is therefore not a hidden
uniform absolute-continuity estimate.

The identity that would finish the route can be stated without ambiguity:

> **Needed origin lemma.**  For every projective replica array produced by
> Lemma 2.1 from a mixing automorphism, the prefix-shifted laws are uniformly
> contiguous (or, equivalently by Corollary 5.3, one infinite coinfinite
> partial shift is nonsingular).

By Sections 1--5 this lemma would rule out every least failed order.  On the
other hand, Corollary 5.3 shows that for the replica arrays under
consideration the lemma is equivalent to constancy of the original
off-diagonal kernel.  It cannot be inserted as a routine consequence of
mixing or compactness.

## 7. Bernoulli noisy-parity stress

This model tests every abstract step above while keeping the time dynamics
as strong as possible.  Let

```text
X={-1,1}^Z,       mu=(fair coin)^Z,
```

and let `T` be the Bernoulli shift.  Write the anchor process as
`A=(A_t)_(t in Z)`.  Fix `0<rho<=1`.  Conditional on `A`, and independently
over replica labels `j` and times `t`, choose fair signs
`U_(j,1,t),...,U_(j,s-1,t)` and a sign `E_(j,t)` with mean `rho`, and put

```text
U_(j,s,t)=A_t E_(j,t) product_(i<s)U_(j,i,t).                    (7.1)
```

Let `kappa_A` be the law of the complete row
`Y^j=(U_(j,1),...,U_(j,s))`.  Then

```text
(kappa_A)_I=mu^I                         for every proper I,     (7.2)
int kappa_A dmu(A)=mu^s,                                        (7.3)
kappa_(TA)=(T^s)_*kappa_A.                                     (7.4)
```

For the bounded row observable

```text
F(y)=product_(i=1)^s y_i(0),                                   (7.5)
```

one has

```text
QF(A)=rho A_0.                                                 (7.6)
```

Thus the kernel is nonconstant.  From infinitely many rows,

```text
N^-1 sum_(j=1)^N product_i U_(j,i,t) ->rho A_t                 (7.7)
```

for every `t`, so the replica tail recovers the full Bernoulli anchor
process.  The row-array process is iid in the ordinary time coordinate:
different time slices use independent `A_t`, `E_(j,t)`, and `U_(j,i,t)`.
Hence its global time action and its tail factor are both Bernoulli and
mixing of all orders.

For every `h!=0`, `kappa_A` and `kappa_(T^hA)` are mutually singular for
almost every `A`.  One way to see this is that at the positive-density set
of times where `A_t!=(T^hA)_t`, the one-time parity likelihoods differ by a
fixed nonzero amount; Kakutani's product criterion gives affinity zero.
Thus `c_h=0` in (5.4), and even one shifted prefix row is conditionally
singular once the unshifted tail identifies `A`.

More elementarily, let

```text
Aevent={A_0=1},
B_N={sum_(j=1)^N product_i U_(j,i,0)>0}.                         (7.8)
```

Then `nu(Aevent triangle B_N)->0`, while after shifting the first `N` rows
by `h`, the same majority estimates `A_h`, and

```text
nu_(N,h)(Aevent triangle B_N)->P(A_0!=A_h)=1/2.                 (7.9)
```

This is the concrete form of (5.13).

For any prescribed `c in [0,1)`, an additional affinity stress is obtained
from the hard kernel `eta_A` (`rho=1`) by

```text
kappa_A^c=c mu^s+(1-c)eta_A.                                  (7.10)
```

The hard supports for distinct anchor paths and the product component are
mutually singular, so

```text
Hel(kappa_A^c,kappa_(T^hA)^c)=c,
Hel(nu^c,nu_(N,h)^c)=c^N.                                     (7.11)
```

This realizes the whole exponential range in Theorem 5.1.

The stress is not an off-diagonal cluster of the Bernoulli shift, which is
mixing of all orders.  Its role is exact and limited: exchangeability,
conditional iid, proper-product faces, standard-Borel tail recovery,
equivariance, a Bernoulli tail action, fixed-shift moment identities, and
all positivity/Hellinger identities do not force the kernel to be constant.

## 8. Quantifier and order-descent audit

1. Lemma 2.1 uses one ordinary triangular family.  For every fixed `k`, all
   `1+ks` integer times have pairwise differences tending to infinity.
2. Adding any fixed finite family of positive or negative shifts preserves
   that separation.  No time is assumed positive or ordered.
3. The infinite law is used only after all of its finite marginals have been
   realized by ordinary limits.  No assertion about a nonstandard number of
   replicas is fed directly into mixing.
4. The tail decoder uses a replica number tending to infinity.  It is not a
   fixed measurable-set test in the original order-`r` correlation.
5. Fixed observables along a separated shift sequence wash out by Lemma 4.1,
   but label-dependent inverse shifts retain the kernel.  Replacing the
   latter by the former would silently change the quantifiers.
6. If Corollary 5.3(3) or (4) were proved from literal one-`T` origin, then a
   least failed order would give a nonconstant kernel by (1.9), while the
   corollary would make it constant.  This would exclude the least failed
   order and hence prove mixing of every finite order.  No separate induction
   from threefold to higher orders would be needed.
7. The finite graph singularity (6.2) prevents treating the needed
   contiguity as weak-limit continuity.  Establishing it is theorem-strength
   relative to the original conjecture.

The branch therefore yields a complete one-orbit replica construction and
an exact origin-sensitive constancy criterion, together with an exponential
obstruction to obtaining that criterion from the presently available
symmetries.  It does not assert the missing uniform contiguity lemma.
