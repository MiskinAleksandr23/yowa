# R-108: cofinal reindexing, the fixed diagonal, and relative replicas

## 0. Outcome

This branch isolates a property which the moving-copy construction in R-103
does not have.  In the Frechet reduced sequence algebra, every cofinal
reindexing fixes the constant copy of the original probability algebra and
changes only the marked time sequences.  No automorphism of a free
ultrafilter is needed.  In fact the constant copy is exactly the fixed-point
algebra of all coordinate permutations.

For a least failed order `r=s+1`, that observation has a sharp consequence.
After one hereditary Banach--Saks/Ramsey thinning, the bad rows have a
countable synchronous family of reindexed replicas with all of the following
properties.

* Every marked time in one replica is separated from every marked time in
  every other replica.
* Every replica has the same limiting joining and the same nonzero
  `D`-valued top channel.
* The ordinary joint limits of the replicas form, conditionally over the
  fixed anchor, an iid family with a measurable row kernel `eta_x`.
* The kernel has product marginals on every proper set of roles, has product
  barycenter, is equivariant under the ordinary `Z`-action, and retains the
  top defect.

Thus reindexing does produce a genuine relative de Finetti, or replica,
family; it is not merely a collection of unrelated sparse bad rows.  It does
not make the pure top channel vanish.  An explicit full-support noisy-parity
sunflower realizes every replica identity.  A second, algebraic construction
adds a fixed origin algebra, commuting additive role maps, exact row
permutation/reindexing symmetry, relative iid petals, and a strict soft top
coefficient.  The ordinary time action in that construction is Bernoulli.
The sole feature it deliberately does not realize is that all of the
commuting role maps are coordinatewise powers of the *same* ordinary
automorphism acting on its own constant diagonal.  R-103 realizes those role
maps by internal powers only after allowing the origin copy to move.

Consequently the new symmetry gives a fixed-point theorem and a sharp
relative-replica theorem, but not a proof of multiple mixing.  A further
step would have to exploit a compatibility between coordinate reindexing
and internal powers which is absent from the countermodel below; merely
asserting factorization of the relative row kernel is the order-`r`
statement again.

## 1. Least-order setup and the ordinary quantifier

Suppose that `r>=3` is a least failed mixing order and put `s=r-1`.  Translate
each row by its zeroth time.  After a subsequence, write

```text
d(m)=(d_1(m),...,d_s(m)),
min({|d_i(m)|}_i union {|d_i(m)-d_j(m)|}_{i!=j}) -> infinity.    (1.1)
```

Let `A=L^infinity(X,mu)`, let `alpha` be the automorphism on `A`, and use
fixed bounded observables throughout.  On a countable dense algebra, pass
to one diagonal subsequence so that all the joining moments

```text
tau(a_0 product_(i=1)^s alpha^(d_i(m))(a_i))                   (1.2)
```

converge.  Denote the limiting joining by `lambda`.  Since `r` is least,
every proper marginal of `lambda` is the corresponding product marginal.
If `lambda` is not product, fixed centered `a_i` may be chosen so that the
limit in (1.2) is nonzero.

This use of a subsequence preserves the required ordinary quantifier.  A
failure of ordinary convergence supplies a subsequence on which a fixed
correlation stays a fixed distance from its proposed limit; compactness then
supplies the displayed convergent subsequence.  Every further cofinal
subsequence has the same limit.  No Cesaro-good set is substituted for the
given bad sequence.

All distances in (1.1) are absolute.  Neither positivity nor an ordering of
the actual times is used, so negative and interlaced configurations remain
covered.

## 2. A Frechet reduced power with honest reindexing maps

Let

```text
l^infinity(A)={x=(x_m): sup_m ||x_m||_infinity<infinity},
J_2={x: ||x_m||_2 ->0},
A_F=l^infinity(A)/J_2.                                         (2.1)
```

The set `J_2` is a norm-closed two-sided star ideal: multiplication by a
uniformly bounded sequence preserves `L^2` convergence to zero, and uniform
norm limits preserve it.  Thus `A_F` is a unital C-star algebra.  Write

```text
D={(a,a,...)+J_2:a in A} subset A_F                             (2.2)
```

for the named constant diagonal.

If `sigma:N->N` satisfies `sigma(m)->infinity`, define

```text
R_sigma[(x_m)]=[(x_(sigma(m)))].                                (2.3)
```

This is a well-defined unital star endomorphism of `A_F`.  It fixes `D`
pointwise.  If `sigma` is a permutation it is an automorphism.  If `sigma`
is injective, it is surjective, although it can have a kernel when its range
has infinite complement.  Composition is literal:

```text
R_tau R_sigma=R_(sigma o tau).                                  (2.4)
```

For an integer sequence `h=(h_m)`, coordinatewise powers give an
automorphism

```text
Theta_h[(x_m)]=[(alpha^(h_m)(x_m))],
Theta_h Theta_k=Theta_(h+k).                                    (2.5)
```

The exact covariance relation is

```text
R_sigma Theta_h=Theta_(h o sigma) R_sigma.                       (2.6)
```

In particular, for `a in D`, reindexing leaves the observable fixed and
changes only its marked hyper-time:

```text
R_sigma Theta_h(a)=Theta_(h o sigma)(a).                         (2.7)
```

Equations (2.3)--(2.7), unlike a purported reindexing automorphism of a
chosen tracial ultrapower, require no invariant ultrafilter.  A free
ultrafilter can later be applied to any finite family merely to evaluate a
joint cluster state.

### The fixed-point theorem

The new representation identifies the constant diagonal intrinsically.

**Lemma 2.1.**

```text
(A_F)^(Sym(N))=D,                                                (2.8)
```

where all permutations act through (2.3).

**Proof.**  Constants are fixed.  Conversely, let `x=[(x_m)]` be fixed by
every permutation.  If `(x_m)` were not Cauchy in `L^2`, there would be an
`epsilon>0` and pairwise distinct indices `p_j,q_j -> infinity` with

```text
||x_(p_j)-x_(q_j)||_2>=epsilon.                                 (2.9)
```

Let a permutation interchange every `p_j` with `q_j` and fix all remaining
indices.  Along `m=p_j`, the `L^2` norm of `R_sigma x-x` is at least
`epsilon`, contradicting equality in `A_F`.  Hence `(x_m)` is `L^2`-Cauchy.
Its limit `a` lies in `A` because the sequence is uniformly bounded, and
`[(x_m)]=[(a)]`.  QED.

This fixed-point statement is stronger than merely naming `D`, but it is not
a multiplicative projection theorem.  To see the exact limitation, let
`W` be defined on the classes having a weak `L^2` limit by

```text
W[(x_m)]=weak-L2-lim_m x_m in A.                                (2.10)
```

It is well defined modulo `J_2`, unital, positive, star preserving, and
`D`-bimodular on its domain.  For every cofinal `sigma`,

```text
W R_sigma=W.                                                     (2.11)
```

But `W` is not multiplicative.  Weak convergence of `x_m` and `y_m` does
not determine the weak limit of `x_my_m`.  This is precisely the freedom in
the joint law of two reindexed bad rows.

For fixed `a_1,...,a_s`, put

```text
M(a_1,...,a_s)
 =[(product_i alpha^(d_i(m))(a_i))] in A_F.                      (2.12)
```

After the extraction in Section 1,

```text
W M(a_1,...,a_s)=Q(a_1 tensor ... tensor a_s),                   (2.13)
W R_sigma M(a_1,...,a_s)=Q(a_1 tensor ... tensor a_s)            (2.14)
```

for every cofinal reindexing.  Here `Q` is the same `D`-valued top-only
Markov channel as in R-094 and R-103.  Thus the fixed observables and their
full ordinary weak limit really are retained under every reindexing.

## 3. A countable complete clique of separated replicas

The reindexed rows can be made mutually separated, not merely separated
from the anchor one at a time.

**Lemma 3.1 (synchronous clique).**  There are countably many increasing
cofinal injections `sigma_a:N->N`, `a=1,2,...`, such that, for every fixed
distinct pairs `(a,i)!=(b,j)`,

```text
|d_i(sigma_a(m))-d_j(sigma_b(m))| -> infinity,                   (3.1)
```

and every `|d_i(sigma_a(m))|` tends to infinity.  Within a row the original
separation (1.1) is retained.

**Proof.**  At column `m`, construct rows `a=1,...,m` successively.  When a
new index is chosen, only finitely many already chosen time values must be
avoided.  For every fixed integer `c`,

```text
|d_i(k)-c| -> infinity                                          (3.2)
```

because `|d_i(k)|->infinity`.  Hence the new index can be chosen beyond its
previous value so that its entire row is at distance at least `m` from all
previous rows in that column, from zero, and internally.  Fill the finitely
many initial values for each `sigma_a` in increasing order.  For fixed
`a,b`, the required estimates hold in every column
`m>=max(a,b)`.  QED.

Equivalently, first thin to rows `k_j` satisfying the stronger gliding-hump
condition

```text
|d_i(k_j)-d_l(k_q)|>=min(j,q)       (j!=q),                       (3.3)
```

and take `sigma_a(m)=k_(m+a)`.  In this form the replicas are the orbit of
one reindexing shift:

```text
R_shift^a M,       shift(m)=m+1.                                 (3.4)
```

The overlap `sigma_a(m+1)=sigma_(a+1)(m)` is an exact coherence, not a
sparse selection.  It does not compare products at two different sequence
coordinates and hence does not create a missing uniform mixing estimate.

For a finite number `k` of replicas, take a cluster limit of their joint
off-diagonal joinings on

```text
X_anchor x product_(a=1)^k product_(i=1)^s X_(a,i).              (3.5)
```

Call it `Lambda_k`.  Every anchor-plus-one-row marginal is `lambda`.  By
minimality of `r` and (3.1), the following exact marginals are forced:

```text
every set of at most s remote cells:             product;
anchor plus at most s-1 remote cells:            product.        (3.6)
```

No assertion is made for the anchor together with `s` cells drawn from a
mixed collection of rows, nor for products of two complete petals.  Those
are again correlations at order at least `r`.

The additive provenance is also retained.  In any ultrafilter cluster put

```text
H_(a,i)=[d_i(sigma_a(m))].                                      (3.7)
```

All copies in (3.5) are `Theta_(H_(a,i))(D)`, and every exact integer
relation among the `H_(a,i)` gives the corresponding exact identity of
automorphisms.  One may not declare an arbitrary nonzero integer word
infinite: for example a relation `d_2(m)=2d_1(m)` survives every
reindexing.  The clique lemma supplies only the explicitly stated
pairwise escape.

## 4. The relative replica theorem

There is a canonical strengthening of the clique construction.  It gives a
relative iid family, but the directing kernel need not be product.

Use a finite symbolic coding and then its full two-sided name.  Let `Y` be
the compact name space, let `nu` be the name law, and define the remote row

```text
R_m(x)=(S^(d_1(m))pi(x),...,S^(d_s(m))pi(x)) in Y^s.             (4.1)
```

After a diagonal weak extraction there is a Markov kernel

```text
x |-> eta_x in Prob(Y^s),
Q phi(x)=integral phi(y)d eta_x(y),                              (4.2)
```

with

```text
(eta_x)_I=nu^I                         (I proper),
integral eta_x dmu(x)=nu^s,
eta_(Tx)=(S^s)_*eta_x.                                         (4.3)
```

A bad top coefficient says that `Q` is nonconstant on the full Hoeffding
sector.  These identities follow by testing a proper row cylinder against
one fixed anchor function: the total number of separated blocks is at most
`s`, so lower-order mixing applies.

The following extraction records exactly what cofinal reindexing adds.

**Theorem 4.1 (fixed-anchor iid replica limit).**  There is a further
subsequence of rows and increasing cofinal reindexings `sigma_a`, with the
complete separation (3.1), such that for every fixed `k`,

```text
Law(x,R_(sigma_1(m))(x),...,R_(sigma_k(m))(x))
 -> integral mu(dx) delta_x tensor eta_x^(tensor k)              (4.4)
```

on every finite collection of cylinders, as an ordinary limit in `m`.
The limits are consistent in `k` and invariant under every permutation or
increasing injection of the replica labels.

**Proof.**  The proof has three steps.  Fix a uniformly dense countable real
cylinder algebra `Phi` in `C(Y^s)` and a countable algebra `B_0` of bounded
functions dense in `L^2(X,mu)`.  All later extractions are simultaneous for these
two families, so the anchor is retained over its full sigma-algebra.

1. Write `f_m^ell=phi_ell(R_m)-Qphi_ell` for an enumeration of `Phi`.
   Choose positive weights `c_ell` so that
   `g_m=(c_ell f_m^ell)_ell` is a bounded weakly-null sequence in the Hilbert
   direct sum of countably many copies of `L^2(mu)`.  A gliding-hump
   extraction can arrange

   ```text
   |<g_(m_j),g_(m_i)>|<=2^(-j)                 (i<j).             (4.5a)
   ```

   Indeed, at stage `j` weak nullity imposes (4.5a) against finitely many
   earlier vectors, while escape of each marked time from every fixed
   integer imposes the finitely many row-separation requirements (3.3).
   Expanding the squared norm of an average and using (4.5a) proves,
   simultaneously for every `phi in Phi`,

   ```text
   N^(-1)sum_(j=1)^N phi(R_(m_j)) ->Qphi strongly in L^2,         (4.5)
   ```

   and the same estimate holds for the Cesaro averages of every further
   subsequence.  Thus the property is hereditary under the Ramsey thinning.

2. For each `k`, encode the joint law

   ```text
   Law(x,R_(m_(j_1)),...,R_(m_(j_k))),     j_1<...<j_k.           (4.6)
   ```

   by the countable moments
   `int b(x) product_a phi_a(R_(m_(j_a))(x))dmu`, with `b in B_0`
   and `phi_a in Phi`.  These moment vectors range in a compact metrizable
   product of bounded intervals.  Applying infinite Ramsey successively to
   finite epsilon-nets, and taking a nested diagonal over `epsilon`, `k`,
   and the countable tests, gives a further subsequence on which the law in
   (4.6) has a limit depending only on `k`, uniformly over all tuples with
   `j_1` sufficiently large.  This tail-uniform form is what will turn the
   pair average below into the two-replica moment.

   The consistent infinite limit is spreadable over the unchanged anchor
   `x`.  Disintegrate it over `x`.  Uniqueness of disintegration, applied to
   the countably many finite-coordinate order embeddings, makes the
   conditional row law spreadable almost everywhere.  Ryll--Nardzewski then makes it exchangeable,
   and conditional de Finetti gives a measurable kernel `kappa_x` on
   `Prob(Y^s)` for which the limit is

   ```text
   integral mu(dx)delta_x tensor
       [integral eta^(tensor infinity)d kappa_x(eta)].            (4.7)
   ```

3. The hereditary strong convergence in (4.5) makes the mixture in (4.7)
   degenerate.  For a real `phi in Phi`, `b in B_0`, and
   `A_N=N^(-1)sum_(j=1)^N phi(R_(m_j))`, expand

   ```text
   integral b A_N^2dmu.                                          (4.8)
   ```

   The diagonal terms are `O(1/N)`.  Tail-uniform Ramsey convergence makes
   the average of the off-diagonal terms tend to the spreading two-replica
   moment: pairs with their smaller index below a fixed `J` have density
   `O(J/N)`.  On the other hand (4.5) makes (4.8) tend to

   ```text
   integral b(Qphi)^2dmu.                                       (4.9)
   ```

   The one-replica limit and the preceding identity, first against `B_0`
   and then by `L^2` density, give conditionally on `x`

   ```text
   E_(kappa_x)[eta(phi)]=Qphi(x),
   E_(kappa_x)[eta(phi)^2]=(Qphi(x))^2.                           (4.10)
   ```

   Hence `eta(phi)` has zero `kappa_x`-variance.  Intersecting the full-measure
   sets for the countable measure-determining family `Phi` gives
   `kappa_x=delta_(eta_x)` almost everywhere.  Finally take consecutive
   far-out selected rows, `sigma_a(m)=m_(m+a)`.  Tail-uniform Ramsey
   convergence gives (4.4) as an ordinary limit, while (3.3) gives complete
   separation.  Approximation by `B_0` and `Phi` extends the statement to
   every bounded anchor test and every finite cylinder test.  QED.

The theorem is a relative de Finetti or Morley-sequence conclusion over the
actual fixed anchor.  It is stronger than the empirical kernel alone: the
finite replica laws factor over `eta_x`.  It still permits an autonomous
top secret carried by `x`.

The Ramsey language may simultaneously include the countable family of
copies at every finite integer word in the marked times.  Consequently all
identities `Theta_hTheta_k=Theta_(h+k)` and all genuine relations among the
marked integer sequences survive in the enlarged cluster.  The relative-iid
claim concerns the star-row reduct; no mixing is inferred for an affine word
which has not been proved to escape.

Repeating the extraction simultaneously over an increasing countable family
of finite generating partitions gives projectively consistent kernels on
the full standard probability algebra.  Approximation of indicator
functions costs at most the sum of their symmetric-difference errors,
uniformly in every moving time.  Hence no special symbolic generator or
finite alphabet is an additional hypothesis of Theorem 4.1.

## 5. A full-support autonomous sunflower

The following process is the exact countertest for Theorem 4.1.  Fix
`0<|rho|<1`.  At every `t in Z`, choose a fair sign `A_t`.  Conditional on
the whole anchor process `A=(A_t)`, and independently over rows `a` and
times `t`, give

```text
(Y_(a,1,t),...,Y_(a,s,t))
```

the law

```text
P(Y_(a,i,t)=y_i for all i | A_t)
 =2^(-s)(1+rho A_t product_i y_i).                               (5.1)
```

Equivalently, choose the first `s-1` signs fair, choose an independent sign
`E_(a,t)` with mean `rho`, and put

```text
Y_(a,s,t)=A_t E_(a,t) product_(i<s)Y_(a,i,t).                    (5.2)
```

The time slices are iid, so the ordinary diagonal time shift is Bernoulli
and mixing of all orders.  Direct calculation gives:

```text
all proper coordinates of one row are fair independent,          (5.3)
all rows are iid conditional on A,                                (5.4)
E(product_i Y_(a,i,t)|A)=rho A_t,                                (5.5)
E(A_t product_i Y_(a,i,t))=rho.                                  (5.6)
```

Moreover every collection of at most `s` remote cells is product, and the
anchor together with at most `s-1` remote cells is product.  To check the
only borderline case, `s` remote cells forming one complete row have parity
coefficient `rho E A_t=0`, so their unconditional law is product.

Replica permutations and injections preserve the law and fix the anchor
pointwise.  The row parity averages satisfy

```text
N^(-1)sum_(a=1)^N product_iY_(a,i,t) ->rho A_t   almost surely.  (5.7)
```

Thus the reindexing fixed point is exactly the soft secret which the row
ensemble estimates.  Equations (5.1)--(5.7) realize (3.6), (4.3), and (4.4)
with a strict, full-support top channel.  They show that permutation
invariance, relative iid replication, and a fixed anchor do not imply
vanishing.  This model has autonomous role tracks rather than role maps
coming from one additive action; the next construction retains that extra
formal structure too.

## 6. A fixed-origin algebraic model with additive role maps

This construction simultaneously retains a fixed origin, a commuting
additive action, row-injection symmetry, relative iid petals, all the lower
face identities, and a strict soft top coefficient.

Let `p` be any prime divisor of `r=s+1`, and let

```text
G=direct_sum_(a>=1,1<=i<=s) Z e_(a,i).                            (6.1)
```

On `F_p^G` consider the compact subgroup

```text
K={h: h_g+sum_(i=1)^s h_(g+e_(a,i))=0
       for every g in G and every a}.                            (6.2)
```

Give `K` Haar measure.  Its dual module is

```text
M=F_p[u_(a,i)^+-1]/(1+sum_i u_(a,i):a>=1).                       (6.3)
```

Solving for the last variable in every row identifies `M` with the
localization

```text
F_p[u_(a,i)^+-1 (i<s),
    (1+sum_(i<s)u_(a,i))^-1:a>=1],                               (6.4)
```

so it is a nonzero integral domain.

### Exact named-coordinate ledger

For finitely many rows, a linear relation among the named coordinate
characters at

```text
{0} union {e_(a,i):a in B,1<=i<=s}                               (6.5)
```

has coefficients `c_0,c_(a,i)` satisfying, after the substitution in
(6.4),

```text
c_(a,i)=c_(a,s) for every i<s,
c_0=sum_a c_(a,s).                                               (6.6)
```

Thus the relation space is generated exactly by the individual star
relations in (6.2).  In particular:

* every at-most-`s` named coordinates are Haar independent;
* the origin plus at most `s-1` remote coordinates are independent;
* conditional on the origin coordinate, the complete remote stars for
  different `a` are iid and each has its one parity constraint.

There are no hidden lower-weight relations.  The least nonzero named
relation has weight `s+1=r`; the sum of two star relations has weight `2s`.

### A soft affine twist

Let `chi:F_p->C` be a nontrivial character.  Independently of `h`, take
variables `E_(a,i)` with a full-support law `q` such that

```text
eta=E chi(E_(a,i)),       0<|eta|<1.                             (6.7)
```

For example `q=(1-epsilon)delta_0+epsilon Haar(F_p)` gives
`eta=1-epsilon`.  Because `p` divides `r`, every constant configuration in
`F_p^G` lies in `K`.  Define affine transformations

```text
P_(a,i)(h,E)=(h',E),
h'_g=h_(g+e_(a,i))+E_(a,i).                                     (6.8)
```

They are invertible and Haar preserving.  They commute, since

```text
P_(a,i)P_(b,j)h_g
 =h_(g+e_(a,i)+e_(b,j))+E_(a,i)+E_(b,j),                         (6.9)
```

and (6.2) is preserved because adding a constant contributes
`rE_(a,i)=0` in `F_p`.

Now take independent copies of `(K,E)` at every ordinary time `t in Z`.
Let `S` be the time shift, and apply all `P_(a,i)` coordinatewise in time.
Then `S` is Bernoulli, the `P_(a,i)` commute with `S`, and the latter form an
honest additive `G`-action.

Let

```text
Z_0(t)=chi(h_0(t)),
D=sigma(Z_0(t):t in Z).                                         (6.10)
```

In Koopman notation `theta_(a,i)Z_0=chi(E_(a,i))chi(h_(e_(a,i)))`.
The star identity becomes

```text
Z_0 product_(i=1)^s theta_(a,i)Z_0
 =chi(sum_i E_(a,i)),                                           (6.11)
```

and hence

```text
E[Z_0 product_i theta_(a,i)Z_0]=eta^s !=0.                       (6.12)
```

Every proper marginal of these `r` role processes is product.  The full
row law has full support: the sum of the full-support noises can realize
every discrepancy from the Haar star equation.  All its nontrivial Fourier
singular values have modulus strictly below one for the displayed choice of
`q`, so this is a genuinely soft channel, not a deterministic graph in the
observed role algebras.

Explicitly, in additive coordinates the remote observed vector `Y` is
uniform on `F_p^s`, and

```text
Law(H_0=a | Y=y)=Law(sum_i E_(a,i)=a+sum_i y).                   (6.13)
```

Thus the anchor-from-row channel is convolution by `sum_iE_(a,i)`; its
nonconstant Fourier singular values are `|eta_c|^s<1`, where
`eta_c=E chi(cE)`.  For the mixture in (6.7), all of them equal
`(1-epsilon)^s`.

By (6.6), conditional on the whole origin process `D`, the row tuples

```text
(theta_(a,1)D,...,theta_(a,s)D),       a=1,2,...                 (6.14)
```

are iid.  Finite permutations of the row label `a` are implemented by
permuting the corresponding generators in `K` and the corresponding noise
blocks.  They fix `D` pointwise, commute with the time shift, and conjugate
the role maps in the expected way.  Conditional Hewitt--Savage therefore
gives

```text
sigma(D,theta_(a,i)D:a,i)^(finite row permutations)=D.           (6.15)
```

An injection of the row labels induces a measure-preserving factor map.  On
the dual side it is the injective localization homomorphism
`u_(a,i)->u_(sigma(a),i)`; dualizing gives a surjective Haar map, and the iid
noise array is reindexed in the same way.  Thus the named structure is
spreadable under all row injections.

If an invertible replica shift is desired, take the row label `a` in `Z`
instead of `N`; the same localization proof applies, and `a->a+1` becomes a
measure-preserving automorphism fixing `D`.  This matches the fact that the
cofinite sequence shift is an automorphism modulo `J_2`.

This model retains more than generic joining geometry:

```text
fixed-point origin D;
relative iid replicas over D;
strict soft top dependence;
proper-face product laws;
commuting additive role automorphisms;
exact finite-word group identities;
row permutation and injection covariance;
a Bernoulli ordinary time action commuting with everything.     (6.16)
```

It is not a counterexample to Rokhlin's conjecture.  The independent role
maps `P_(a,i)` are extra directions of a `Z^(infinity)`-action; they are not
all coordinatewise powers of the ordinary time shift on its own constant
copy.  Nevertheless, (6.16) disproves every promotion based only on the
abstract additive ledger, the fixed-point description of `D`, and
reindexing/spreadability of the replicas.  A valid promotion must use the
specific reduced-power covariance (2.6) for internal powers of one original
automorphism, not merely an abstract commuting action with the same finite
identities.

## 7. Stress tests against the earlier mechanisms

### 7.1 The R-103 stretched-axis copy

In the concrete stretched-axis construction of R-103, an element of the
embedded mixing copy has a moving representative

```text
b=[(b_m)] in B subset A^omega.                                  (7.1)
```

The tower errors there tend to zero ordinarily, so the same representatives
also define a Frechet reduced copy.  In that copy,

```text
R_sigma b=[(b_(sigma(m)))]                                      (7.2)
```

generally belongs to a different copy `B^sigma`.  It is not fixed by all
permutations.  Lemma 2.1 shows sharply that if every element of `B` were
fixed by every coordinate permutation, then `B` would be contained in the
constant diagonal `D`.  Thus the reindexing invariant really distinguishes
the R-103 moving copy.

That distinction alone does not kill the channel.  Sections 5 and 6 have a
fixed origin, even a fixed-point origin, and still support the same soft
replica channel.  They show why replacing the moving copy by an abstractly
fixed named copy is not enough; one must use its literal constant
representatives jointly with the fact that the role maps are internal powers
of the same transformation.

### 7.2 Banach--Saks and the soft core

The Banach--Saks average does not attenuate the defect.  It identifies the
reindexing-invariant selector:

```text
N^(-1)sum_(a=1)^N phi(replica_a) -> integral phi d eta_x.        (7.3)
```

Theorem 4.1 shows that after a stable extraction the replicas are actually
conditionally iid with this kernel.  In the sunflower (5.1), the parity
selector is `rho A`; in the algebraic model it is the corresponding noisy
character of the origin.  Squaring or taking more replicas estimates powers
of the selector; it does not turn a nonzero selector into a lower-face
correlation.

### 7.3 Selector dependence on the reindexing

For every single cofinal `sigma`, (2.14) fixes the barycentric kernel `Q`.
Without the stable extraction, the coupling of two different reindexings can
depend on their joint choice.  In symbols,

```text
W(R_sigma M)=W(R_tau M)=Q
```

does not determine

```text
W((R_sigma M)^*R_tau M).                                       (7.4)
```

Ramsey and hereditary Banach--Saks select one coherent coupling and identify
it as the relative iid coupling.  This is an existence theorem for a very
structured family, not uniqueness of all reindexing couplings.  Proving such
uniqueness, or proving that `eta_x=nu^s` for the selected family, would
already force the missing top channel to vanish.

## 8. Exact strength of the remaining step

For the original constant diagonal and separated integer sequences, the
desired order-`r` identity is

```text
W[(product_(i=1)^s alpha^(d_i(m))(a_i))]
 =product_i tau(a_i)1                                           (8.1)
```

for all fixed `a_i`; pairing with arbitrary fixed `a_0` is exactly
order-`r` mixing.  Reindexing proves that the left side is unchanged under
every cofinal reindexing and that it is the directing kernel of a relative
iid replica family.  The soft models prove that neither fact implies (8.1)
from generic probability, fixed-point, de Finetti, or abstract additive
considerations.

The remaining compatibility can be phrased without an ultrafilter:

```text
R_sigma Theta_h=Theta_(h o sigma)R_sigma,
D=(A_F)^(Sym(N)),
Theta_h is formed from powers of the same alpha on every coordinate.       (8.2)
```

What is missing is a new consequence of all three clauses in (8.2) which is
not shared by the algebraic model of Section 6.  An assertion that this
consequence is directly (8.1), uniform orthogonality of all reindexed
petals, or triviality of every relative directing kernel is equivalent in
strength to the order under audit unless separately proved.

## 9. Quantifier and circularity audit

1. **Fixed observables.**  Every `a_i` in (2.12)--(2.14) is fixed.  Only the
   integer row index is reindexed.
2. **Ordinary convergence.**  The initial contradiction subsequence and all
   replica limits are ordinary limits.  Cesaro averages are used only inside
   the proof of the replica identification and are converted, by Ramsey
   stability, to the ordinary limits (4.4).
3. **Conditional anchor.**  Ramsey stabilization includes a countable
   `L^2(mu)`-dense algebra of anchor tests.  Conditional spreadability and
   the zero-variance identity therefore hold over the full original
   sigma-algebra, not just over the finite symbolic coding.
4. **Full pairwise separation.**  Lemma 3.1 separates every marked time in
   every fixed finite family of replicas.  No arithmetic progression or
   positive cone is assumed.
5. **Negative times.**  Only absolute differences occur.
6. **Least-order induction.**  The marginal conclusions (3.6) and (4.3) use
   mixing only through order `s=r-1`.  No step infers higher orders from
   twofold mixing without the least-counterexample induction.
7. **No ultrafilter automorphism.**  Reindexing is performed in `A_F`.
   Ultrafilters are optional cluster-state evaluators and are never assumed
   invariant under a reindexing.
8. **Pairwise versus joint independence.**  Only the marginals in (3.6) are
   forced directly.  Relative iid replication is obtained by a proved
   Banach--Saks/Ramsey/de Finetti extraction; its within-row kernel is not
   declared product.
9. **Additive words.**  Every genuine relation among the marked integer
   sequences is retained.  Only pairwise differences supplied by (1.1) and
   (3.1) are declared infinite.
10. **Countermodel scope.**  The models in Sections 5 and 6 test intermediate
   lemmas.  They are not advertised as mixing `Z` counterexamples: the role
   directions in Section 6 are additional commuting automorphisms, not
   powers of the Bernoulli time shift on its own constant diagonal.

The strongest surviving statement of this route is therefore Theorem 4.1
together with the intrinsic fixed-point formula (2.8).  The route is blocked
at top-channel vanishing unless a genuinely new identity is derived from
the simultaneous internal-power and literal-constant-representative origin
in (8.2).  A separate line-by-line verification, including the abstract
countermodel audit, is recorded in `reindexing_replica_audit.md`.
