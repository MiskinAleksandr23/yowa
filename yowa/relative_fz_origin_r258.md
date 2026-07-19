# R-258 — Relative Furstenberg--Zimmer structure and the directional origin gap

## 0. Scope and outcome

Let `r=s+1>=3` be a least failed order.  After translating every row by
one of its entries and passing to a subsequence, write

```text
lambda_m=(id,T^(n_1(m)),...,T^(n_s(m)))_*mu -> lambda,       (0.1)
min_(0<=i<j<=s)|n_i(m)-n_j(m)| -> infinity,                  (0.2)
```

where `n_0(m)=0`.  Every proper coordinate marginal of `lambda` is the
corresponding product.  Put `Y=X^s` and disintegrate in both directions:

```text
lambda(dx,dy)=mu(dx) kappa_x(dy)=mu^s(dy) K_y(dx).           (0.3)
```

This note applies Furstenberg--Zimmer to the extension over the remote
coalition `Y` and then interfaces it with the separated-replica theorem
R-237.  The exact conclusions are as follows.

1. There are two different conditional squares.  FZ over `Y` controls the
   reverse square, with two anchors sharing one complete `Y`.  Its anchor
   projection is a nonproduct twofold self-joining.  An unweighted
   separated graph realization of that projection would immediately close
   the least-order problem.
2. R-237 realizes the forward square, with two complete coalitions sampled
   conditionally independently over one anchor.  After deleting the common
   anchor, this gives a new origin-sensitive statement: an ordinary fully
   separated, nonproduct, properly independent joining on `2r-2`
   coordinates.  Thus the common anchor can be removed without weights,
   but the arity rises rather than falls.
3. The two square operators have the same nonzero singular spectrum, but
   the polar partial isometry is not a spatial power of `T` and does not
   transport graph provenance.  FZ is therefore oriented in exactly the
   direction opposite to the available replica construction.
4. A finite-rank compact module can be pulled back to finite-tensor moving
   approximate cocycle sections.  If FZ is instead taken over the singleton
   anchor, R-237 strengthens this to asymptotically full partial-unitary
   frames.  At every fixed accuracy the frame is a bounded finite sum of
   literal products of fixed coordinate functions.  However, the replica
   count, tensor rank, and coordinate functions may all grow as the error
   tends to zero.  The polar normalization does not produce one fixed
   bounded-complexity orbit observable.
5. In the relatively weak-mixing branch the whole joining is weakly mixing,
   and independent translated copies of it retain unweighted separated
   graph provenance.  They erase the synchronized remote coalition and
   again increase arity.  Relative weak mixing supplies no operation which
   changes a forward star into the reverse square.

The compact soft-convolution model, iid noisy parity, and a mixing
zero-entropy noise model verify that neither relative compactness nor
relative weak mixing, even with zero relative entropy, forces a coordinate
multiplicative-domain vector.  They are not asserted to be cyclic cluster
joinings.  Their role is to show precisely which further assertion would
have to use the one-generator origin.

All time variables below are signed.  Only absolute differences are used.

## 1. The channel and the two directional squares

Let `U` be the Koopman operator of `T` and `U_s=U^(tensor s)`.  Define

```text
C:L^2(mu^s)->L^2(mu),
CG(x)=int G(y) kappa_x(dy).                              (1.1)
```

Then

```text
C U_s=U C,
C^*f(y)=int f(x)K_y(dx).                                (1.2)
```

For a proper set `J subsetneq {1,...,s}`, the marginal of `(x,y_J)` is
`mu times mu^J`; hence

```text
(kappa_x)_J=mu^J                         for mu-a.e. x. (1.3)
```

Consequently `C` kills every nonconstant proper Hoeffding sector of
`L^2(mu^s)`, and `C^*L^2_0(mu)` is contained in the top sector
`L^2_0(mu)^(tensor s)`.  The joining is product if and only if `C` kills
the whole centered space.

There are two natural relative products.

### Forward square over the singleton anchor

```text
Lambda_+ (dx,dy,dy')
 =mu(dx) kappa_x(dy)kappa_x(dy').                       (1.4)
```

Its `(y,y')` projection, denoted `zeta`, has Markov operator `C^*C`:

```text
int G(y) conjugate(H(y')) dzeta
 =<CG,CH>=<G,C^*C H>.                                  (1.5)
```

### Reverse square over the remote coalition

```text
Lambda_- (dy,dx,dx')
 =mu^s(dy)K_y(dx)K_y(dx').                              (1.6)
```

Its `(x,x')` projection, denoted `theta`, has Markov operator `CC^*`:

```text
int f(x) conjugate(g(x')) dtheta
 =<C^*f,C^*g>=<f,CC^*g>.                               (1.7)
```

If `lambda` is nonproduct, there is centered `f` with `C^*f!=0`, and

```text
int f(x)conjugate(f(x'))dtheta=||C^*f||_2^2>0.          (1.8)
```

Thus `theta` is a nonproduct invariant twofold self-joining.  It is not
known to be an off-diagonal limit.

The operators `C^*C` and `CC^*` have the same nonzero spectral data.  If
`C=V|C|` is the polar decomposition, `V` identifies their nonzero spectral
subspaces.  This is an abstract Hilbert-space identification between
`L^2(mu^s)` and `L^2(mu)`.  It is not induced by a factor map, a coordinate
projection, or a power of `T`; in particular it does not turn (1.5) into a
two-coordinate graph formula.

### Proposition 1.1 (the reverse-square realization is decisive)

If there were integers `|d_k|->infinity` such that

```text
(id,T^(d_k))_*mu -> theta,                              (1.9)
```

then `lambda=mu^(s+1)`.

#### Proof

Twofold mixing makes the left side of (1.9) converge to `mu^2`.  Hence
`theta=mu^2`, so (1.7) gives `C^*f=0` for every centered `f`.  Therefore
`C` has only its constant part, and (0.3) is product.  QED.

The same proof works for any unweighted separated two-coordinate graph
sequence whose limit is the anchor projection of (1.6).  Thus constructing
such a sequence is already theorem-strength; it cannot be supplied merely
by naming the relative square.

## 2. Common-anchor subtraction: a new unweighted origin lemma

R-237 applies in the forward direction.  For `q=2`, it gives an ordinary
off-diagonal realization of (1.4): there are pairs of row indices selected
by nested limits such that all `1+2s` times

```text
0,
n_1(m_1(k)),...,n_s(m_1(k)),
n_1(m_2(k)),...,n_s(m_2(k))                             (2.1)
```

are pairwise separated and their graph laws converge to `Lambda_+`.
Projecting away time zero preserves an unweighted graph law.  This yields
the following useful strengthening of the usual replica statement.

### Theorem 2.1 (common-anchor subtraction)

The measure `zeta` in (1.5) is an ordinary off-diagonal cluster joining of
`T` on `2s=2r-2` fully pairwise-separated times.  It is nonproduct whenever
`lambda` is nonproduct.  Moreover every proper coordinate marginal of
`zeta` is product.

#### Proof

For completeness, the R-237 selection works verbatim at arity `s+1`.
For bounded product tests `G=product_jg_j`, `H=product_jh_j`, first hold a
row index `a` fixed and let a second index `b` tend to infinity in

```text
int G(T^(n_1(a))x,...,T^(n_s(a))x)
    H(T^(n_1(b))x,...,T^(n_s(b))x)dmu(x).              (2.2a)
```

The first row is one fixed bounded anchor multiplier, so (0.1) turns the
second row into `CH(x)`.  Letting `a` tend to infinity next turns the first
row into `CG(x)`, giving `int CG CH dmu`, the rectangle moment of `zeta`.
A diagonal choice over a countable rectangle algebra, while requiring every
new row time to avoid the finitely many earlier times by an increasing gap,
gives one ordinary sequence of `2s` fully separated graph rows.  No limits
are exchanged.

It remains to verify the proper marginals.  Select coordinate sets `J`
from the first coalition and `K` from the second.  If the selected set is a
proper subset of all `2s` coordinates, at least one of `J,K`, say `J`, is a
proper subset of `{1,...,s}`.  By (1.3), conditionally on `x` the `J`
marginal of the first coalition is the constant law `mu^J`.  Therefore

```text
int mu(dx) (kappa_x)_J(dy_J)(kappa_x)_K(dy'_K)
 =mu^J(dy_J) mu^K(dy'_K).                              (2.2)
```

The internal laws are product as well, because every coalition marginal is
`mu^s`.  Hence every proper marginal is the full product.

For nonproductness, choose centered top-sector `G` with `CG!=0`.  Equation
(1.5) gives

```text
int G(y)conjugate(G(y'))dzeta=||CG||_2^2>0,             (2.3)
```

whereas the product value is zero.  The graph-origin and separation claims
follow by projecting the R-237 realization of `Lambda_+`.  QED.

This removes the common anchor completely and uses no weight, Cesaro
average, or collision.  It does not lower the failed order:

```text
r=s+1  ->  2s=2r-2 >= r.                               (2.4)
```

Iterating the construction grows the arity further.

R-080 previously retained one collision-free `2r-2` Gram coefficient after
thinning two bad rows.  Theorem 2.1 is its law-level strengthening in the
R-237 language: it identifies the complete limiting measure, proves every
proper marginal product, and keeps an ordinary diagonal realization for a
countable determining algebra rather than only the selected coefficient.

### Why grouping the two coalitions does not invoke twofold mixing

As a coupling of two copies of `(Y,mu^s)`, `zeta` is nonproduct.  However,
the finite graph approximants use two generally noncongruent shape vectors

```text
v_k=(n_j(m_1(k)))_(j<=s),
w_k=(n_j(m_2(k)))_(j<=s).                              (2.5)
```

They would be graph powers of the product transformation
`T times ... times T` only if

```text
w_(k,j)-v_(k,j)=d_k       for every j,                 (2.6)
```

or, after absorbing fixed offsets into the observables, if the left side
were `d_k+c_j` with fixed `c_j`.  R-237 supplies no congruence of this kind.
Its nested selection controls only scalar pairwise separation.  Replacing
the first moving graph marginal by `mu^s` against the second moving test is
exactly the nonuniform exchange of limits which the original conjecture
asks one to justify.

## 3. Furstenberg--Zimmer over the coalition controls the wrong square

Assume first that `lambda` is ergodic.  View

```text
(X times Y,lambda,T times T^s) -> (Y,mu^s,T^s)         (3.1)
```

as an extension.  FZ gives a maximal relatively compact intermediate
factor `Z_c` and a relatively weak-mixing extension above it:

```text
Y <- Z_c <- X times Y.                                 (3.2)
```

This is a tower, not a two-case partition unless one of the stages is
trivial.  The relative product relevant to (3.2) is precisely (1.6), not
(1.4).  In particular:

* if the whole extension over `Y` is relatively weak mixing, `Lambda_-` is
  ergodic (indeed relatively ergodic over `Y`);
* a nontrivial compact intermediate creates finite-rank relative modules
  and nontrivial invariant relative geometry in `Lambda_-`;
* R-237 gives graph provenance to `Lambda_+`, whose two samples share `x`
  rather than `Y`.

If `lambda` is not ergodic, passing to an ergodic component preserves every
proper product marginal by R-098 but loses the original unweighted graph
tag.  Applying FZ componentwise therefore introduces an earlier provenance
loss; none of the conclusions below silently selects a component.

The polar equivalence between `C^*C` and `CC^*` does not repair the
orientation.  In the scalar noisy-parity mode one has, for a top remote
character `G` and an anchor character `f`,

```text
CG=rho f,
C^*f=rho G.                                            (3.3)
```

Both directional squares have coefficient `|rho|^2`.  The forward one is
the `2s`-role coefficient `G(y)conjugate(G(y'))`; the reverse one is the
two-role coefficient `f(x)conjugate(f(x'))`.  Identifying the two vectors
abstractly is exactly the arity-changing step and is not a spatial
coordinate identification.

## 4. What a compact module retains at the graph stages

Let `M` be a rank-`d` invariant `L^infinity(Y)`-module in the relatively
compact part of (3.2).  In the standard finite-module representation one
may choose a conditional orthonormal basis vector `F=(F_1,...,F_d)^t` and a
measurable unitary cocycle `A:Y->U(d)` such that

```text
F((T times T^s)(x,y))=A(y)F(x,y).                      (4.1)
```

The following is the exact graph-origin remnant of (4.1).

### Proposition 4.1 (finite-tensor moving cocycle sections)

For every `epsilon>0` there are bounded finite sums of rectangular tensors
`P_epsilon:X times Y->C^d` and `Q_epsilon:Y->M_d(C)` such that, putting

```text
p_(m,epsilon)(x)
 =P_epsilon(x,T^(n_1(m))x,...,T^(n_s(m))x),

q_(m,epsilon)(x)
 =Q_epsilon(T^(n_1(m))x,...,T^(n_s(m))x),              (4.2)
```

one has

```text
limsup_(m->infinity)
 ||p_(m,epsilon) o T-q_(m,epsilon)p_(m,epsilon)||_2
 <=c_d epsilon,                                       (4.3)
```

and the limiting norms and conditional Gram tests differ from those of
`F,A` by at most `c_d epsilon`.

For fixed `epsilon`, the coordinate functions and the number of tensor
summands in (4.2) are fixed independently of `m`.

#### Proof

Truncate `F` and approximate it in `L^2(lambda)` by a bounded finite sum
of rectangular tensors.  Approximate `A` in `L^2(mu^s)` by a bounded
matrix-valued finite rectangular sum.  Do the same simultaneously for
`F o (T times T^s)` and for the finitely many products which occur in the
squared norm of the defect.  The algebraic tensor algebra is dense on a
standard product probability space.

Equation (4.1) says that the true defect has `L^2(lambda)` norm zero.  The
approximating defect therefore has norm `O_d(epsilon)` under `lambda`.
Every term in its squared norm is a finite rectangular test, so (0.1)
makes its integral under `lambda_m` converge to the corresponding integral
under `lambda`.  Since the graph map in (0.1) intertwines `T` with the
diagonal transformation, its pullback is exactly the left side of (4.3).
The same argument applies to each declared Gram test.  QED.

This is stronger than merely finding an abstract finite module: it retains
one unweighted graph row and, at fixed accuracy, bounded finite tensor
rank.  It still does not give a fixed section.  The functions in (4.2)
move with the entire separated row, and the cocycle coefficient
`q_(m,epsilon)` also moves because its base is the remote coalition.
Sending `epsilon` to zero may change every tensor factor and send the tensor
rank to infinity.

The compact FZ alternative would close only with an additional compactness
statement making a nonzero part of these moving sections converge in a
fixed coordinate algebra, or with an identity turning (4.1) into a
multiplicative-domain function of one coordinate.  Neither assertion is a
consequence of finite module rank.

## 5. The orientation compatible with R-237 and the finite-frame lemma

For comparison, apply relative compact structure to the extension over the
singleton anchor `X`, rather than over `Y`.  Suppose it has a rank-`d`
module with conditional orthonormal basis `F` and common cocycle
`A:X->U(d)`:

```text
F(Tx,T^s y)=A(x)F(x,y),
E(F F^*|x)=I_d.                                        (5.1)
```

This is the orientation to which the R-237 conditional replicas apply.

### Proposition 5.1 (origin-sensitive partial-unitary frames)

For every `epsilon>0` there are a finite `q`, a bounded measurable
`d by q` matrix `W` on the `q`-replica law

```text
lambda^[q](dx,dy_1,...,dy_q)
 =mu(dx) product_(a<=q)kappa_x(dy_a),                  (5.2)
```

and an invariant event `E` such that

```text
P(E)>1-epsilon,
W W^*=1_E I_d,
W(Tx,T^s y_1,...,T^s y_q)=A(x)W(x,y_1,...,y_q).       (5.3)
```

Moreover, at every fixed accuracy `delta>0`, `W` can be approximated in
`L^2(lambda^[q])` by one bounded finite sum of literal coordinate-product
tensors.  Pulling that fixed approximation back along the R-237 separated
graph realization gives unweighted moving matrix functions on `X` which
satisfy (5.3) up to `O(delta)` and whose frame norm is at least
`d(1-epsilon)-O(delta)`.

#### Proof

Conditionally on `x`, the column vectors

```text
F^(a)=F(x,y_a)                                        (5.4)
```

are iid with second-moment matrix `I_d`.  Put

```text
M_q=q^(-1/2)[F^(1) ... F^(q)].                        (5.5)
```

The conditional strong law, applied to the finitely many matrix entries,
gives

```text
M_q M_q^* -> I_d                                      (5.6)
```

almost surely.  Choose `q` so that the event

```text
E={1/2 I_d <=M_qM_q^*<=2I_d}                          (5.7)
```

has probability greater than `1-epsilon`, and define

```text
W=1_E (M_qM_q^*)^(-1/2)M_q.                           (5.8)
```

Equation (5.1) left-multiplies every column by the same `A(x)`.  Functional
calculus in (5.8) therefore gives the covariance in (5.3), and (5.7) is
invariant.  The algebraic tensor algebra is dense in `L^2(lambda^[q])`, so
`W` has the declared bounded finite-tensor approximation.  R-237 realizes
the whole law (5.2) along `1+qs` pairwise-separated powers; convergence on
the finite tensor expansion and on its squared defect proves the pullback
claim.  QED.

### Complexity audit

The proposition does preserve literal finite-product structure at every
fixed tolerance.  It does not preserve it uniformly as the tolerance tends
to zero:

* `q` is chosen after `epsilon` and may diverge;
* the polar map in (5.8) is an arbitrary bounded measurable function of the
  sample matrix; its finite-tensor approximation rank may diverge with
  `delta^(-1)`;
* the chosen tensor coordinate functions may change with `delta`;
* even at fixed tensor rank, their orbit positions are the moving fully
  separated cloud and need not be precompact in `L^2(mu)`.

Thus the polar step supplies no one fixed finite tensor formula with error
tending to zero.  It would be incorrect to replace these moving frames by
one standard cocycle section.

The cocycle equation by itself is also nonrestrictive for a `Z`-action.
If `T` is aperiodic and `A:X->U(d)` is arbitrary, a Rokhlin tower of height
`H` permits a measurable unitary `V_H` with

```text
mu({x:V_H(Tx)!=A(x)V_H(x)})<=1/H+o_H(1):              (5.9)
```

set `V_H=I` at the tower base and define it recursively up the tower.  This
does not reproduce the separated finite-tensor origin of Proposition 5.1,
so it is not a counterexample to a future origin theorem.  It proves that
the frame norm and approximate cocycle equation alone cannot be the missing
contradiction.  A successful use of (5.3) must exploit a uniform
same-`T` tensor identity which survives `epsilon,delta->0`; the present
construction loses exactly that uniformity.

Finally, Proposition 5.1 concerns compact structure over `X`, while the
order-lowering reverse square and FZ tower in Section 3 are over `Y`.
For coalition-based modules the replicas have cocycle matrices `A(y_a)`
which vary from replica to replica, so the common left factor used in
(5.8) is absent.

## 6. The relatively weak-mixing branch

Suppose the whole extension (3.1) is relatively weak mixing.  Since the
base `(Y,mu^s,T^s)` is mixing, the joining system
`(X times Y,lambda,T^(s+1))` is weakly mixing.  This yields one honest
origin statement, but it is the independent rather than the relative
square.

### Proposition 6.1 (translated independent copies retain origin)

For every finite `p`, `lambda^p` is an ordinary off-diagonal cluster of
`T` on `pr` pairwise-separated times.

#### Proof

Weak mixing supplies, by a standard countable diagonal selection, integer
translation vectors

```text
0=k_1(l),k_2(l),...,k_p(l),
min_(a!=b)|k_a(l)-k_b(l)| -> infinity,                 (6.1)
```

such that the joint law of the `p` diagonal translates of a point with law
`lambda` converges to `lambda^p`.  This can be chosen successively: after
fixing the first `a-1` translates and finitely many tests, weak mixing of
the relevant finite Cartesian power gives a density-one set of admissible
values for the next translate.

For each fixed `l`, approximate these finitely many translated tests by a
sufficiently late graph row (0.1).  Choose the row so late that every
internal difference has magnitude greater than

```text
2 max_a|k_a(l)|+l.                                    (6.2)
```

Then all times `n_j(m(l))+k_a(l)`, including the translated anchors, are
pairwise separated by more than `l`.  A second diagonalization over a
countable rectangle algebra proves the claim.  QED.

The limit in Proposition 6.1 has independent remote coalitions.  The
reverse square (1.6) requires the coalitions to be literally equal.  Thus
weak mixing makes the wrong identification disappear.

R-237 independently realizes every forward common-anchor replica law.
Relative weak mixing over `Y` does not imply relative weak mixing over `X`,
so it need not make those forward replica systems ergodic.  Even under the
additional assumption that both orientations are relatively weak mixing,
one obtains weakly mixing higher-arity replica clusters and their
independent translated powers; no projection has fewer than `r`
coordinates while retaining the defect.

The reverse square is ergodic when the extension over `Y` is relatively
weak mixing, and its anchor projection `theta` is then an ergodic
nonproduct twofold self-joining.  A mixing automorphism may have such
joinings.  Ergodicity does not turn `theta` into an off-diagonal limit.

## 7. Exact matching formula and disintegration discontinuity

Let `P={B_1,...,B_N}` be a finite measurable partition of `Y`, with
positive atom masses.  The finite-partition approximation to the reverse
anchor square has coefficient

```text
sum_a |int f(x)1_(B_a)(y)dlambda|^2 / mu^s(B_a).       (7.1)
```

Equivalently, it is obtained from two independent copies of `lambda` by
the density

```text
w_P(y,y')=
 sum_a 1_(B_a)(y)1_(B_a)(y')/mu^s(B_a).               (7.2)
```

As `P` refines, (7.1) increases to `||C^*f||_2^2`.  Formula (7.2) records
exactly what posterior matching costs: a weight depending on the whole
remote coalition.  Rejection sampling changes the source marginal;
selecting one successful pair makes its time index random; and choosing a
single term in (7.2) retains a full-coalition conditioning event.  None is
an unweighted two-coordinate graph joining.

The discontinuity is already exact at the finite graph stages.  The remote
coalition in `lambda_m` contains, for example, `T^(n_1(m))x` and therefore
determines `x`.  The reverse relative square of `lambda_m` has `x=x'`
almost surely, so its anchor projection is the diagonal joining for every
`m`.  The reverse square of the weak limit is (1.6), which can be a strict
soft joining.  Hence

```text
relative-square(lim lambda_m)
 !=lim relative-square(lambda_m).                     (7.3)
```

In the forward direction, using the same graph stage twice also gives a
diagonal remote pair.  R-237 obtains (1.4) only by two ordered, distinct
stage limits.  There is no analogous ordered construction for (1.6): two
different anchors would have to share all `s>=2` remote graph sites.  One
translation can align one site, while aligning the remaining sites is
exactly the congruence system (2.6).

This proves that common-anchor subtraction plus ergodicity of a relative
square does not yield an unweighted two-role coefficient.  The missing
operation is synchronization of an entire moving coalition, not an
ordinary disintegration identity.

## 8. Compact and relatively weak-mixing stress tests

### 8.1 A soft compact extension with no coordinate MD

Let `K={+-1}^Z` with Haar Bernoulli measure and shift.  Choose irrational
`alpha` and `p in (0,1)\{1/2}` with `p notin Z alpha+Z`.  On the circle with
irrational rotation, put

```text
N_t(z)=(-1)^(1_[0,p)(z+t alpha)).                      (8.1)
```

Let `Y_1,...,Y_s` be independent Haar Bernoulli sign processes, independent
of `z`, put `P=product_jY_j`, and define

```text
X=P N.                                                 (8.2)
```

Every proper role family among `X,Y_1,...,Y_s` is independent Haar
Bernoulli: whenever `X` is present and one pad is omitted, that pad is a
processwise one-time pad.  The full joining over the coalition `Y` is the
compact circle extension obtained by adjoining `z`.

For a nonempty finite `F subset Z`, write
`chi_F(x)=product_(t in F)x_t`.  Then

```text
E(chi_F(X)|Y)=nu_hat(F) chi_F(P),
nu_hat(F)=E product_(t in F)N_t.                       (8.3)
```

All `2|F|` discontinuity points of the circle function in (8.3) are
distinct by the choice of `p`; crossing one toggles its sign.  The function
is therefore nonconstant and

```text
|nu_hat(F)|<1                 (F nonempty).            (8.4)
```

For `F={0}`, `nu_hat(F)=1-2p!=0`, so the joining is nonproduct and has a
strict soft top coefficient.

There is no nonconstant deterministic common factor between `X` and `Y`.
Indeed, under the Haar change of variables the only part of `Y` relevant to
`X` is `P`; the remaining pads are conditionally independent.  Convolution
by the law of `N` diagonalizes on the Walsh basis with multipliers
`nu_hat(F)`.  Equality in conditional expectation would require
`|nu_hat(F)|=1` on every nonzero Fourier coefficient, which (8.4) excludes.

The full tuple nevertheless recovers the compact secret `N=XP`, whose
characters have modulus one.  Thus a compact intermediate can give a
norm-one full-tuple secret without giving a coordinate MD vector.  If such
a joining were a graph cluster, pulling the secret back would give moving
approximate eigenvectors made from the whole row, not a fixed eigenfunction
of `T`.  This model is not a cluster of the Bernoulli shift.

### 8.2 Noisy parity

If `N` in (8.2) is iid with mean `rho`, `0<|rho|<1`, then

```text
nu_hat(F)=rho^|F|.                                     (8.5)
```

The extension over `Y` is relatively Bernoulli and relatively mixing, the
full joining is Bernoulli, every proper process marginal is product, and
the two directional square coefficients both equal `rho^(2|F|)`.  The
forward coefficient lives on `2s` roles and the reverse one on two roles,
exactly as in (3.3).  No finite-rank, spectral, or weak-mixing argument can
identify those spatial realizations.  Again this joining is not a cyclic
cluster of the Bernoulli shift.

### 8.3 Zero relative entropy does not close the RWM branch

Let `(Z,nu,R)` be any mixing zero-entropy probability automorphism, and
choose a nonconstant sign observable `n` of nonzero mean.  Put

```text
N_t(z)=n(R^t z)                                        (8.6)
```

in (8.2).  Then every role marginal is still the fair Bernoulli shift and
every proper role family is product.  The full joining is isomorphic to

```text
(Y_1,...,Y_s,N),                                       (8.7)
```

so it is mixing.  Over the coalition `Y` it is the product extension by the
mixing zero-entropy process `N`; hence it is relatively mixing with relative
entropy zero.  Its top coefficient is `E n!=0`.

This gives an exact zero-relative-entropy relatively weak-mixing endpoint
with a nonzero soft channel and all proper product marginals.  No entropy
increment, Pinsker argument, or assertion that zero-entropy RWM extensions
are trivial can be used.  The example again lacks cyclic off-diagonal
origin, which is the only remaining possible source of rigidity.

## 9. Strength classification and exact reopening condition

The genuinely new origin-sensitive facts proved here are:

1. forward common-anchor replication followed by deletion of the anchor
   produces a nonproduct properly independent `2r-2`-fold **unweighted**
   separated cluster;
2. compact finite modules pull back, at every fixed accuracy, to bounded
   finite-tensor moving cocycle sections;
3. in the anchor-oriented compact case, finite separated replicas produce
   asymptotically full partial-unitary cocycle frames;
4. a relatively weak-mixing cluster joining has independent finite powers
   which remain unweighted fully separated clusters.

None lowers arity.  The exact first missing property is a
**reverse-coalition origin theorem**: construct the anchor projection of
(1.6), or a nonzero part of it, as an unweighted two-coordinate separated
graph limit.  By Proposition 1.1 that property closes the conjecture and is
not weaker than the desired order-lowering step.

A potentially weaker new route would have to exploit more than existence
of the FZ module or the frames in Proposition 5.1.  It must prove one of:

* row-shape congruence of the form (2.6) on a subsequence retaining the
  nonzero forward-square coefficient;
* precompactness in one fixed coordinate algebra of a nonzero compact-module
  graph pullback, not merely moving approximate cocycle sections;
* an unweighted posterior-matching construction eliminating the full-base
  density (7.2) while keeping its positive anchor coefficient.

The first is not supplied by relative weak mixing, the second is not
supplied by finite module rank, and the third is exactly where conditional
disintegration is discontinuous.  These are strictly origin-sensitive
requirements; they do not restate the abstract FZ dichotomy, but none has
been derived here from twofold mixing.
