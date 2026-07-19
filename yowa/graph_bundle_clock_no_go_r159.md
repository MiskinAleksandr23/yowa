# R-159: Probability graph bundles, stationary clocks, and the two-anchor barrier

## 1. Question and verdict

Assume that a least failed order has already been reduced as in R-141.  Thus
`r>=3`, `T` is mixing through order `r-1`, `G` is one fixed centered bounded
observable (indeed a balanced sign), and, after passing to a subsequence,

```
C_m = int_X prod_(i=0)^(r-1) G(T^(n_i(m))x) dmu(x) -> rho != 0,
```

where

```
Delta_m = min_(i!=j) |n_i(m)-n_j(m)| -> infinity.
```

This note tests whether the moving `r`-point coefficient can be put into one
ordinary two-point coefficient by adding a stationary clock, an orbit skew
product, a probability bundle of off-diagonal graphs, an induced map, or a
countable multiplex of such devices.

There is an exact obstruction for all of these literal routing
constructions.  An invariant probability bundle supported on *actual*
off-diagonal graphs of `T` makes every relative coordinate cocycle a
stationary integer coboundary.  Its partial sums are therefore uniformly
tight.  More generally, two fixed endpoint observables in any stationary
orbit-clock construction see at most two orbit clusters, each having a
tight internal diameter.  An `r>=3` tuple whose every pairwise distance tends
to infinity cannot be routed into those two clusters with probability
bounded away from zero.  Countably many graph components do not repair the
problem: their atomic weights, or their orthogonal `L2` weights, tend to
zero.

This is a no-go theorem for the specified construction family, not a no-go
theorem for an arbitrary extension invented by some different mechanism.
The exact frontier is identified in Section 10: a successful graph-bundle
route would have to put positive mass on a boundary of graphs at infinity,
or use a non-graph fiber code.  Proving that such a boundary extension is
mixing is not supplied by twofold mixing and is precisely where the original
higher-order joining can survive.

Throughout, all cocycles and identities are two-sided.  No ordering or sign
condition is imposed on the `n_i(m)`.

## 2. Three elementary probability lemmas

### Lemma 2.1 (uniform tightness of stationary coboundary sums)

Let `(Z,C,nu,R)` be an invertible probability-preserving system and let
`Q:Z->Z^d` be measurable.  Then the family

```
Q(R^k z)-Q(z),             k in Z,
```

is uniformly tight.  More precisely, for every `M>0`, using the sup norm,

```
sup_(k in Z) nu(|Q o R^k-Q|>2M) <= 2 nu(|Q|>M).
```

Consequently, if integer cocycle sums `A_k` satisfy

```
A_k = Q o R^k-Q
```

for every signed `k`, then no sequence of events of uniformly positive
measure can have `|A_(k_m)|->infinity` uniformly on those events.

#### Proof

The event `|Q(R^kz)-Q(z)|>2M` is contained in

```
{|Q(R^kz)|>M} union {|Q(z)|>M}.
```

Both terms have the same measure because `R` preserves `nu`.  Since every
probability law on the countable group `Z^d` is tight, the right side tends
to zero with `M`.  This proof is unchanged for negative `k`.  QED.

### Lemma 2.2 (escaping clock labels have vanishing weight)

Let `L:Z->A` be a measurable random variable with values in a countable set.
If `a_m` leaves every finite subset of `A`, then

```
nu(L=a_m) -> 0.
```

If `A=Z^d` and sets `D_m subset A` satisfy

```
inf{|a|:a in D_m} -> infinity,
```

then `nu(L in D_m)->0`.  Thus a bounded integrand supported on such a routing
event contributes `o(1)`.

#### Proof

For `epsilon>0`, choose a finite `K subset A` with `nu(L in K)>1-epsilon`.
Eventually `a_m` is outside `K`, proving the first assertion.  For `Z^d`,
take `K` to be a sufficiently large finite ball.  If `|W_m|<=M`, then
`|int 1_(L in D_m)W_m dnu|<=M nu(L in D_m)`.  QED.

### Lemma 2.3 (there is no nontrivial mixing deterministic atomic clock)

Let a probability-preserving automorphism `R` permute a countable measurable
partition `(E_a)_(a in A)` exactly:

```
R E_a = E_(tau a)       modulo null sets.
```

Every positive-mass `tau`-orbit is finite.  If `R` is ergodic, the atomic
factor is one finite cycle.  If `R` is mixing, the atomic factor is trivial:
there is only one positive-mass atom.

#### Proof

Invariance gives `nu(E_(tau a))=nu(E_a)`.  An infinite orbit of a
positive-mass atom would have infinite total mass.  Ergodicity permits only
one finite orbit of positive atoms.  A finite cycle of length `q>1` is not
mixing, since `nu(E_a intersect R^(-kq)E_a)=nu(E_a)` for all `k`, rather than
`nu(E_a)^2`.  A factor of a mixing transformation is mixing.  QED.

This rules out the most literal clock `m -> m+1`.  A mixing Markov clock can
of course have countably many states, but Lemma 2.2 then says that a distinct
state assigned to the `m`-th shape has vanishing stationary weight.

## 3. Invariant bundles of actual off-diagonal graphs

We first treat deterministic graph labels.  Random mixtures are covered at
the end of the section by adjoining the graph label to the clock state.

Let `d>=2`, let `q_i:Z->Z` and `a_i:Z->Z` be measurable, and put

```
J(z,x) = (z,T^(q_0(z))x,...,T^(q_(d-1)(z))x),
lambda = J_*(nu tensor mu).
```

On `Z times X^d`, consider the coordinatewise orbit map

```
S_hat(z,x_0,...,x_(d-1))
  = (Rz,T^(a_0(z))x_0,...,T^(a_(d-1)(z))x_(d-1)).       (3.1)
```

The only degenerate case below is a one-point `X`, in which the multiple
mixing assertion is already trivial.  On every nontrivial mixing system the
powers of `T` are faithful: `T^u=T^v` almost everywhere implies `u=v`.
Indeed, otherwise a nonzero power of `T` is the identity, contradicting
mixing on any set of measure strictly between zero and one.

### Proposition 3.1 (graph invariance is exactly a relative coboundary)

Suppose `T` is nontrivial and mixing.  The measure `lambda` is invariant
under (3.1) if and only if, almost surely, there is an integer `b(z)` such
that

```
q_i(z)+a_i(z) = q_i(Rz)+b(z)       for every i.          (3.2)
```

Equivalently, with relative graph labels

```
Q_i=q_i-q_0,
```

one has

```
a_i-a_0 = Q_i o R-Q_i.                                  (3.3)
```

After the graph is parametrized by its zeroth coordinate, `S_hat` is
conjugate to the single-fiber skew product

```
S(z,x)=(Rz,T^(a_0(z))x),                                 (3.4)
```

and all other graph coordinates are the stationary offsets
`T^(Q_i(z))x`.

#### Proof

Disintegrate `lambda` over `z`.  Its fiber is the off-diagonal graph measure

```
gamma_(q(z))=(T^(q_0(z)),...,T^(q_(d-1)(z)))_*mu.
```

The image of this fiber under (3.1) is
`gamma_(q(z)+a(z))`, while the prescribed fiber over `Rz` is
`gamma_(q(Rz))`.  Two such graph measures are equal exactly when all their
relative exponents are equal.  To see this, project onto coordinates
`(0,i)` and reparametrize the first coordinate.  Equality says

```
(Id,T^(q_i-q_0))_*mu=(Id,T^(p_i-p_0))_*mu.
```

Equality of two graph measures forces the two graph maps to agree almost
everywhere, and faithfulness of the powers gives
`q_i-q_0=p_i-p_0`.  Applied fiberwise, this is (3.3), which is equivalent to
(3.2) with `b=q_0+a_0-q_0 o R`.

Using `x_0=T^(q_0(z))x` as the fiber parameter changes the other coordinates
to `T^(Q_i(z))x_0`.  Formula (3.2) then sends `x_0` to
`T^(a_0(z))x_0`, proving (3.4).  The converse follows by substituting (3.2)
directly in `S_hat J`.  QED.

For signed `k`, define the usual cocycle sums

```
A_i(k,z)=sum_(t=0)^(k-1) a_i(R^t z)                 if k>0,
A_i(0,z)=0,
A_i(k,z)=-sum_(t=k)^(-1) a_i(R^t z)                if k<0.
```

### Corollary 3.2 (relative graph velocities cannot escape)

Under Proposition 3.1,

```
A_i(k,z)-A_j(k,z)
 = (Q_i-Q_j)(R^kz)-(Q_i-Q_j)(z)                         (3.5)
```

for every signed `k`.  Hence all relative coordinate displacements are
uniformly tight in `k`.

In particular, if `v_i(m)` are deterministic integers with
`|v_i(m)-v_j(m)|->infinity`, then

```
nu(A_i(k_m)-A_j(k_m)=v_i(m)-v_j(m)) -> 0                (3.6)
```

for every sequence of signed times `k_m`.  The same holds with equality
replaced by an error bounded in probability uniformly in `m`.

#### Proof

Sum (3.3) along the signed orbit; it telescopes to (3.5).  Lemma 2.1 gives
uniform tightness.  For the last statement, if `E_m` is a tight integer
error, then a sum of the tight left side and `-E_m` is tight and cannot equal
an escaping deterministic sequence with positive limiting probability.
QED.

### Random graph labels

Suppose a fiber is a probability mixture of the countable family of actual
graphs `gamma_q`, rather than one graph.  Lift the bundle by adjoining `q`
to the clock state.  Distinct normalized graph measures are mutually
singular: already `(Id,T^u)_*mu` and `(Id,T^v)_*mu`, `u!=v`, meet only where
`T^(u-v)x=x`, a null set in a nontrivial mixing system.  Thus the graph label
is a legitimate measurable countable variable in the lifted bundle.
Invariance transports it by

```
Q_i' = Q_i+a_i-a_0.
```

The lifted stationary law makes `Q_i'-Q_i` a coboundary exactly as above.
Consequently Corollary 3.2 applies without change.  Randomizing the graph
label does not create a non-tight relative velocity in a probability bundle.

## 4. Mixing of the common direction can be proved, but does not help

The preceding obstruction is not the assertion that every graph skew
product fails to be mixing.  The common direction in (3.4) can mix perfectly
well.

Let

```
B(k,z)=sum_(t=0)^(k-1)a_0(R^t z)
```

with the signed convention above.

### Proposition 4.1 (a standard clock-skew mixing criterion)

If `R` and `T` are mixing and

```
|B(k,z)| -> infinity in nu-probability as |k|->infinity,                (4.1)
```

then the skew product (3.4) is mixing.

#### Proof

It is enough to use simple tensors `F(z,x)=phi(z)f(x)` and
`H(z,x)=psi(z)h(x)`.  Their correlation is

```
int_Z phi(z) psi(R^kz)
      [int_X f(x)h(T^(B(k,z))x)dmu(x)] dnu(z).             (4.2)
```

For fixed `f,h`, mixing of `T` makes the expression in brackets tend to
`mu(f)mu(h)` uniformly over all integers `n` with `|n|>=N`, once `N` is
chosen.  Condition (4.1) makes the complementary set negligible.  The
remaining term is

```
mu(f)mu(h) int phi(z)psi(R^kz)dnu(z),
```

which converges by mixing of `R`.  Bounded approximation proves the claim
for all `L2` observables.  The proof is two-sided.  QED.

For example, `a_0=1` and a Bernoulli clock give the mixing product
`R times T`.  Proposition 3.1 says that every other coordinate in an
invariant actual-graph bundle can differ from this common motion only by a
stationary endpoint coboundary.  Thus one may prove mixing of the extension
from twofold mixing of `T`; what one cannot do is make several graph
coordinates acquire mutually divergent prescribed velocities.

## 5. The two-anchor capacity theorem

The graph calculation is a special case of a more elementary obstruction.
Two fixed observables are evaluated at only two stationary endpoints.  Any
finite orbit monomial inside one endpoint has a tight random diameter.

Let `(Z,nu,R)` be probability preserving, let `B(k,z)` be any integer
cocycle, and consider the orbit skew

```
S(z,x)=(Rz,T^(b(z))x).
```

Let

```
U_1,...,U_p, V_1,...,V_q : Z -> Z
```

be measurable integer offsets.  A monomial at the first endpoint uses the
source times

```
U_1(z),...,U_p(z),
```

and a monomial evaluated after `k` uses

```
B(k,z)+V_1(R^kz),...,B(k,z)+V_q(R^kz).                  (5.1)
```

Put

```
D_U(z)=max_(a,a') |U_a(z)-U_(a')(z)|,
D_V(z)=max_(b,b') |V_b(z)-V_(b')(z)|,
```

with the diameter of a singleton or empty set defined to be zero.

### Theorem 5.1 (two stationary endpoints have separated-role capacity two)

Let `r>=3` and let `(n_0(m),...,n_(r-1)(m))` have minimum separation
`Delta_m->infinity`.  Fix any assignment of the `r` roles to distinct slots
among the two lists in (5.1), and allow a common translation of all source
times.  Let `E_m` be the event that the assigned source times equal the
translated target times.  Then, uniformly in the signed choice of `k_m`,

```
nu(E_m)
 <= nu(D_U>=Delta_m)+nu(D_V>=Delta_m) -> 0.              (5.2)
```

The conclusion remains true for a finite union of assignments and for
matching errors whose diameters are uniformly tight (in particular for a
fixed bounded error).

#### Proof

There are only two endpoint lists.  By the pigeonhole principle, at least
two of the `r>=3` target roles are assigned to the same list.  Their target
times differ by at least `Delta_m`.  The common translation and the common
cocycle value `B(k_m,z)` cancel on taking the difference.  If the two roles
belong to the first endpoint, `D_U(z)>=Delta_m`; if they belong to the second,
`D_V(R^(k_m)z)>=Delta_m`.  Since `R` preserves `nu`, the latter has the same
law as `D_V`.  Both `D_U` and `D_V` are finite almost surely and hence have
tight laws.  This proves (5.2).  A finite union costs only a fixed factor.
Adding tight matching errors merely replaces the two diameters by sums of
tight random variables.  QED.

### Corollary 5.2 (bounded routing amplitudes cannot retain the defect)

If `|W_m|<=M` and a proposed copy of the target correlation in a two-point
coefficient is supported on one of the routing events of Theorem 5.1, then

```
|int_(E_m) W_m dnu| <= M nu(E_m) -> 0.                  (5.3)
```

Thus its coefficient cannot stay bounded away from zero.  To compensate for
the disappearing routing probability with a bounded `F` and `H` is
impossible.

### Corollary 5.3 (actual graph bundles)

In the bundle of Section 3, take the `U` and `V` lists to be any fixed
finite lists of graph coordinates at the initial and final endpoint.
Theorem 5.1 applies directly.  Alternatively, if the proposed route puts
several roles into distinct coordinate trajectories and uses their
cumulative velocities, Corollary 3.2 already shows that their relative
velocity is tight.  Hence no invariant probability actual-graph bundle can
route an arbitrary pairwise-separated `r>=3` row into a fixed two-point
coefficient with nonvanishing bounded weight.

The theorem is insensitive to negative and interlaced target times.  It
uses only `Delta_m`, not a normalization such as `0<n_1<...<n_(r-1)`.

## 6. Fixed cylinder functions and the uniform approximation audit

Consider the algebra generated by bounded clock functions and finite orbit
monomials

```
phi(z) prod_(a=1)^p f_a(T^(U_a(z))x).                   (6.1)
```

For two functions of the form (6.1), evaluation of the second after `S^k`
has exactly the two lists in (5.1).  Expanding finite linear combinations
produces only finitely many assignments, so every literal occurrence of a
fully separated target row has a coefficient tending to zero by Theorem
5.1.

If this cylinder algebra is dense in the `L2` space of a proposed
orbit-clock extension, passage to general fixed observables has a uniform
error bound.  Namely, for every unitary Koopman operator `U_S^k`,

```
|<F,U_S^k H>-<F_0,U_S^k H_0>|
 <= ||F-F_0||_2 ||H||_2 + ||F_0||_2 ||H-H_0||_2.        (6.2)
```

The bound is independent of `k`, including negative `k`.  Therefore an
infinite cylinder expansion cannot rescue a *routing proof* by postponing
the approximation until after `k=k_m`: choose fixed approximants first, use
Theorem 5.1 on their finitely many routes, and then let the approximation
error tend to zero.

There is an important logical qualification.  Formula (6.2) excludes an
encoding whose claimed copy of `C_m` is obtained by matching the `r` source
factors in finite orbit monomials, or by an `L2` limit of such uniformly
controlled matches.  It does not prove that an arbitrary nonlinear fiber
isomorphism could never have a numerically related matrix coefficient.
Such an isomorphism would no longer be a graph/clock routing construction;
proving that its resulting `S` is mixing and that the identity holds would
be the new theorem.

## 7. Countable multiplexes and disappearing weights

There are two common attempts to install the `m`-th target row in the
`m`-th component.

### Proposition 7.1 (disjoint probability components)

Let `(E_j)_(j in J)` be disjoint measurable routing components in a
probability space and let `F,H` be bounded by `M`.  If the `m`-th target is
carried only on `E_(j_m)`, where the `j_m` are distinct, then its possible
contribution is at most

```
M^2 nu(E_(j_m)) -> 0.                                   (7.1)
```

If the dynamics deterministically advances these components, Lemma 2.3
gives the stronger conclusion that a mixing probability automorphism has no
such nontrivial component clock at all.

#### Proof

The component masses form a summable family, so they tend to zero along
distinct indices.  Bound the integrand by `M^2`.  QED.

Trying amplitudes of order `nu(E_j)^(-1)` violates `L-infinity`.  Even the
symmetric `L2` amplification `nu(E_j)^(-1/2)` costs order one squared norm
on every component and hence has infinite total `L2` norm.

### Proposition 7.2 (orthogonal Hilbert multiplex)

Let

```
Hcal = direct_sum_(j in J) Hcal_j
```

and let `P_j` be the coordinate projections.  For fixed `F,H in Hcal`, if
`j_m` and `l_m` are channel indices and at least one sequence leaves every
finite subset, then

```
|<P_(j_m)F,U_m P_(l_m)H>|
 <= ||P_(j_m)F|| ||P_(l_m)H|| -> 0                     (7.2)
```

for arbitrary contractions `U_m:Hcal_(l_m)->Hcal_(j_m)`.  The same holds
for a uniformly bounded number of escaping routes.

#### Proof

The squares `||P_jF||^2` and `||P_jH||^2` are summable over `j`; hence their
terms tend to zero along distinct escaping indices.  Apply Cauchy--Schwarz.
For finitely many routes, sum the bounds.  QED.

This includes direct sums of graph joinings and centered orthogonal sectors
of independent product layers.  In a countable product, martingale
convergence gives the same conclusion for a fresh tail layer: a fixed `L2`
observable has arbitrarily small norm outside the sigma-algebra of a large
finite prefix.  Therefore the R-142 moving-coordinate phenomenon cannot be
made fixed merely by assigning every moving witness its own independent
standard coordinate.

## 8. Induced maps and stationary time changes

The same two-anchor theorem applies to an orbit extension or time change.
Let `(Y,nu,S)` carry a measurable anchor `pi:Y->X` and an integer cocycle
`c:Y->Z` satisfying

```
pi(Sy)=T^(c(y))pi(y).                                    (8.1)
```

Write `c(k,y)` for its signed sums.  A fixed finite orbit-cylinder at the
initial endpoint has times `U_a(y)`.  A second fixed finite orbit-cylinder
after `S^k` has times

```
c(k,y)+V_b(S^k y).                                      (8.2)
```

The random diameters of `(U_a)` and `(V_b)` have stationary tight laws.
The proof of Theorem 5.1, with `R` replaced by `S`, is word for word
unchanged.  Consequently no stationary induced-map, skyscraper, or
integer-time-change construction using two fixed finite orbit cylinders can
route a fully pairwise-separated `r>=3` row with positive limiting mass.
Density plus (6.2) covers fixed `L2` limits whenever the orbit-cylinder
algebra is the asserted generating algebra.

Notice the distinction between the common cocycle and relative geometry.
The common value `c(k,y)` may go to `+infinity`, `-infinity`, or oscillate;
it cancels within the second endpoint cluster.  It can supply one large gap
between the two endpoints, but it cannot supply the `r-1` mutually divergent
relative gaps needed by a fully separated `r`-tuple.

## 9. Stress tests

### 9.1 The arithmetic triangle

Try to carry `(0,k,2k)` by three coordinates with constant velocities
`a=(0,1,2)`.  Invariance of an actual diagonal-graph probability bundle
would require

```
Q_1 o R-Q_1=1,
Q_2 o R-Q_2=2.
```

After `k` steps this gives `Q_1 o R^k-Q_1=k`, contradicting Lemma 2.1.
Orbit-averaging the graphs can instead converge only after their labels
escape to infinity; the limit is a boundary joining, not a probability
mixture of actual finite-offset graphs.

### 9.2 Negative and interlaced velocities

For `(-2k,k,3k)` the relative velocities are `(3,5)`.  The same coboundary
equations and the signed version of Lemma 2.1 give the contradiction.  No
positivity of `k` or ordering of coordinates was used.

### 9.3 A mixing common clock

Take a Bernoulli `R` and `S=R times T`.  This is mixing by Proposition 4.1.
Let a fixed final observable choose an offset `D(R^kz)`.  If it is asked to
equal an escaping prescribed offset `d_m`, then
`nu(D=d_m)->0` by Lemma 2.2.  Replacing one offset by finitely many offsets
gives Theorem 5.1.  Thus the obstruction persists even when mixing of the
extension is completely elementary.

### 9.4 Repeating stage labels

A deterministic countable clock cannot shift through infinitely many
positive-mass stages by Lemma 2.3.  A Markov clock may revisit stages, but
distinct escaping graph labels still have vanishing stationary mass.  If a
single stage is intended to encode infinitely many growing relative
displacements through cocycle sums, graph invariance makes those relative
sums coboundaries and returns to Corollary 3.2.

### 9.5 Why `r=2` is different

Two endpoints have capacity exactly two.  One role may be placed at each
endpoint, and a common cocycle can provide their diverging gap.  Thus the
argument does not reprove twofold mixing or introduce a false obstruction at
`r=2`.  In the least-failed-order setting relevant here, twofold mixing is
given and `r>=3`.

## 10. Exact frontier

The following possibilities are not excluded by the preceding theorems.

1. **A boundary of graph joinings.**  The off-diagonal graphs
   `(T^(n_0(m)),...,T^(n_(r-1)(m)))_*mu` may converge to a nonproduct
   pairwise-independent joining.  Its relative offsets are at infinity and
   are not represented by a `Z^(r-1)`-valued random variable.  Lemma 2.1
   therefore does not apply.  However, no mixing extension has been obtained
   merely by declaring this boundary joining to be a fiber law.  The bad top
   joining is exactly what can obstruct mixing of the proposed bundle.

2. **A non-graph fiber code.**  A general measure-space isomorphism can hide
   many orbit samples inside one standard fiber coordinate.  Unless its
   dynamics is generated by actual `T` powers and stationary finite offsets,
   it is outside Proposition 3.1 and Theorem 5.1.  One must then prove from
   scratch both the fixed-observable correlation identity and mixing of the
   resulting automorphism from twofold mixing of `T`.

3. **A synchronized non-coboundary relative cocycle.**  Such a cocycle can
   have escaping partial sums, but it cannot preserve a probability bundle
   supported on actual off-diagonal graphs: Proposition 3.1 says precisely
   that relative graph cocycles are coboundaries.  It must act on an
   independent/product fiber, where the original `r` source factors no
   longer share one anchor, or on a boundary fiber as in item 1.

Thus the strongest surviving lemma is the **two-anchor capacity theorem**:
stationary actual-orbit routing can carry at most two mutually separating
roles.  A countable multiplex cannot raise this capacity with fixed bounded
observables because its probability or Hilbert weights disappear.  Any
successful extension proof must introduce a new source of positive-mass
infinite-offset coherence rather than another clock, actual graph bundle,
skyscraper, or orthogonal list of stages.

## 11. Quantifier and circularity audit

- Every tightness bound is uniform over all signed extension times `k`; no
  subsequence has been silently fixed before the bound.
- The target times are used only through
  `Delta_m=min_(i!=j)|n_i(m)-n_j(m)|`.  Negative and interlaced tuples are
  included.
- The pigeonhole step uses `r>=3` and does not purport to address `r=2`.
- The graph-invariance proof uses only twofold mixing to guarantee faithful
  powers; no higher-order mixing is inserted.
- Proposition 4.1 proves mixing of the common skew direction only from
  twofold mixing of `R` and `T` plus the explicitly stated escape-in-
  probability condition.
- No density-one, Cesaro, or ultrafilter convergence is substituted for an
  ordinary limit.
- The countable multiplex bounds use fixed bounded, or fixed `L2`,
  observables.  They explicitly expose why stage-dependent amplification is
  illegal.
- The final frontier is not called a proof of multiple mixing.  Promoting a
  boundary joining at infinity to a mixing extension is left unproved and
  would be theorem-strength; it is not smuggled in as a compactness lemma.
