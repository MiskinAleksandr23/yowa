# R-550 — Proper-product joining dynamics: quotient-escape collapse,
# exposed XOR, and a sparse off-diagonal stress

## 0. Scope and outcome

Let `T` be an invertible mixing automorphism of a standard probability
space.  At a least failed order `r`, every separated off-diagonal cluster
`lambda` is an `r`-fold joining whose every proper marginal is product.
This report studies the compact affine action obtained by shifting the
coordinates independently.

The main positive result is stronger than the usual separated-direction
annihilation lemma.

> **Quotient-escape theorem.**  If `eta` is any proper-product `r`-fold
> self-joining and an integer coordinate vector escapes to infinity modulo
> the common diagonal, then its translate of `eta` converges to `mu^r`.
> Full pairwise separation of the translating vector is not required.

Consequently every nonproduct proper-product joining is a completely
transient point for the coordinate action: it has trivial stabilizer, no
unbounded return sequence, and orbit closure equal to its free orbit plus
the product point.  The product point is the unique minimal point and the
only invariant probability measure on any compact invariant subset of the
proper-product face.  Every element at infinity of the Ellis semigroup
restricts to the constant product map on that face.

This still does not contradict off-diagonal origin.  Two exact tests locate
the boundary.

1. The coordinatewise XOR joining of a Bernoulli shift is a diagonally
   mixing, proper-product joining and is a uniquely exposed extreme point
   of the proper-product face.  Its full-coalition conditional Markov
   channel is deterministic, yet its coordinate orbit escapes to product.
   It is not an off-diagonal cluster of that Bernoulli shift.
2. For `G=Z^(r-1)` there is an explicit abstract compact `G`-subshift with a distinguished
   point `Delta_*`, an exposed extreme point `lambda_*`, and a fixed point
   `Pi_*` such that a genuinely pairwise-separated sequence satisfies

   ```text
   g_m Delta_* -> lambda_*,       h lambda_* -> Pi_* as h->infinity.
   ```

   The action on probability measures is by positive affine Markov
   homeomorphisms, and the analogue of the proper-product set is a closed
   invariant face.  Thus compactness, affinity, Choquet extremality,
   exposedness, Ellis multiplication, and an abstract one-orbit cluster tag
   do not force recurrence of the cluster point.

There is also an exact almost-mixing consequence.  On the compact set of
separated graph clusters, coordinate Følner averages converge uniformly to
the product point.  Equivalently, for every fixed correlation test, bad
configurations have zero translated-box upper density.  Sparse bad
sequences are fully compatible with this statement.

No implication from twofold mixing to the next order is claimed here.  A
successful extremal argument would need a new property of actual
off-diagonal joining clusters which excludes the explicit sparse-orbit
mechanism; that property is not supplied by compact affine dynamics.

---

## 1. The coordinate action and the proper-product face

Write

```text
G=Z^r / Z(1,...,1).
```

We represent a class `a in G` by `a=(a_0,...,a_(r-1))` and put

```text
osc(a)=max_(i,j)|a_i-a_j|.                            (1.1)
```

Thus `a^(m)->infinity` in `G` means `osc(a^(m))->infinity`.  This is much
weaker than

```text
sep(a^(m))=min_(i!=j)|a_i-a_j|->infinity.             (1.2)
```

Let `J_r(T)` be the compact metrizable space of probability measures on
`X^r` which are invariant under `T^(times r)` and have all one-coordinate
marginals `mu`.  For `a in G`, define

```text
A_a eta=((T^(a_i))_(i<r))_*eta.                       (1.3)
```

Common translation does not change (1.3), by diagonal invariance.  The
maps `A_a` are continuous affine homeomorphisms and form a `G`-action.
Put

```text
Pi=mu^r,
P_r={eta in J_r(T):(pi_I)_*eta=mu^I for every proper I subset [r]}.
                                                               (1.4)
```

The set `P_r` will be called the proper-product face.

### Proposition 1.1 (the set `P_r` really is a face)

If `T` is mixing, then `P_r` is a closed `G`-invariant face of `J_r(T)`.
Its extreme points are exactly the joinings in `P_r` which are ergodic for
the diagonal transformation `T^(times r)`.

#### Proof

Closedness and invariance are immediate from (1.3)-(1.4).  Mixing of `T`
implies mixing, hence ergodicity, of every finite Cartesian power.  Suppose

```text
eta=t nu+(1-t)zeta in P_r,        0<t<1,              (1.5)
```

with `nu,zeta in J_r(T)`.  For every proper nonempty `I`, projection gives

```text
mu^I=t(pi_I)_*nu+(1-t)(pi_I)_*zeta.                   (1.6)
```

The measure `mu^I` is ergodic for `T^(times I)` and is therefore extreme
among invariant probabilities.  Hence both projected measures in (1.6)
equal `mu^I`.  Thus `nu,zeta in P_r`, proving the face assertion.

In the diagonal ergodic decomposition of an element of `P_r`, almost every
component again has every proper marginal `mu^I`: project the decomposition
and use ergodicity of `mu^I`.  The standard characterization of extreme
invariant probabilities now gives the last assertion.  QED.

If `r` is the least failed order of mixing and

```text
Delta_(p(m))=(x |->(T^(p_i(m))x)_(i<r))_*mu ->lambda,
sep(p(m))->infinity,                                  (1.7)
```

then `lambda in P_r`.  This uses mixing at every order below `r`, on every
proper projected row.  Negative and interlaced times cause no issue because
only absolute pairwise differences occur.

---

## 2. Escape modulo the diagonal annihilates every PI joining

The following is the strongest lemma of this report.

### Theorem 2.1 (quotient-escape collapse)

Let `eta in P_r`.  If `a^(m) in G` satisfies

```text
osc(a^(m))->infinity,                                 (2.1)
```

then

```text
A_(a^(m))eta -> Pi                                    (2.2)
```

in the joining topology.  No lower bound on every pairwise difference of
`a^(m)` is assumed.

#### Proof

It is enough to prove that every subsequence has a further subsequence
converging to `Pi`.  On such a further subsequence define an equivalence
relation on `[r]` by

```text
i~j  iff  a_i^(m)-a_j^(m) is bounded.                 (2.3)
```

There are only finitely many pairs.  After repeated extraction, every
bounded integer difference in (2.3) is constant, while every unbounded
difference has absolute value tending to infinity.  Let

```text
B_0,B_1,...,B_(k-1)                                   (2.4)
```

be the resulting blocks.  Condition (2.1) gives `k>=2`.  Choose a
representative `i_j in B_j`, subtract the common exponent
`a_(i_0)^(m)`, and put

```text
b_j^(m)=a_(i_j)^(m)-a_(i_0)^(m),
c_i=a_i^(m)-a_(i_j)^(m)       (i in B_j).             (2.5)
```

The integers `c_i` are fixed and `|b_j^(m)|->infinity` for `j>=1`.

Fix bounded rectangle functions `f_0,...,f_(r-1)`.  On `X^(B_j)` define

```text
F_j((x_i)_(i in B_j))=product_(i in B_j) f_i(T^(c_i)x_i).
                                                               (2.6)
```

Both `B_0` and its complement are proper coordinate sets.  Thus their
marginals under `eta` are respectively `mu^(B_0)` and
`mu^([r]\B_0)`.  Disintegration gives a contraction

```text
Q_eta:L^2(mu^([r]\B_0))->L^2(mu^(B_0)),
Q_eta H=E_eta(H(x_([r]\B_0))|x_(B_0)).                (2.7)
```

Let `U_j` be the Koopman operator of the Cartesian power
`T^(times B_j)`.  Up to the harmless complex-conjugation convention, the
rectangle moment of `A_(a^(m))eta` is

```text
<F_0,
  Q_eta( tensor_(j=1)^(k-1) U_j^(b_j^(m))F_j )>.      (2.8)
```

Every finite Cartesian power of a mixing transformation is mixing.  Hence

```text
U_j^(b_j^(m))F_j -> integral F_j dmu^(B_j)            (2.9)
```

weakly for every `j>=1`.  The tensor in (2.8) converges weakly to the
tensor of these constants.  Indeed this is immediate on elementary tensor
tests, where the matrix coefficient factors, and then follows for all
tests by density and the uniform norm bound.  The fixed contraction
`Q_eta` preserves weak convergence.  Therefore (2.8) tends to

```text
product_(j=0)^(k-1) integral F_j dmu^(B_j)
 =product_(i=0)^(r-1) integral f_i dmu.                (2.10)
```

Rectangle moments determine joinings, proving (2.2).  QED.

The proof is sign-safe: each `b_j^(m)` may tend to either `+infinity` or
`-infinity`, and invertible two-sided mixing covers both cases.

### Corollary 2.2 (complete orbit classification inside `P_r`)

If `eta in P_r\{Pi}`, then:

1. its stabilizer in `G` is trivial;
2. it has no unbounded return sequence;
3. its orbit closure is

   ```text
   closure(G eta)=G eta union {Pi};                   (2.11)
   ```

4. the orbit closure is equivariantly homeomorphic to the one-point
   compactification `G union {infinity}`, with `infinity` represented by
   `Pi`.

#### Proof

If `A_g eta=eta` for a nonzero `g`, then `A_(ng)eta=eta` for every integer
`n`, whereas `ng->infinity` in `G`; Theorem 2.1 forces `eta=Pi`.  The same
theorem excludes every unbounded return and shows that every unbounded
orbit sequence converges to `Pi`.  A bounded sequence in the discrete group
has a constant subsequence.  These facts prove (2.11) and the asserted
topology.  QED.

### Corollary 2.3 (unique invariant probability and unique minimal set)

Let `K` be any nonempty compact `G`-invariant subset of `P_r`.  Then
`Pi in K` and

```text
delta_Pi
```

is the only `G`-invariant Borel probability measure on `K`.  The only
minimal compact invariant subset of `P_r` is `{Pi}`.

#### Proof

Amenability supplies an invariant probability on every nonempty compact
`G`-flow.  More directly, let `theta` be any invariant probability on
`P_r`, let `g_m->infinity`, and let `F` be continuous.  By invariance,
Theorem 2.1, and dominated convergence,

```text
integral F dtheta
 =integral F(A_(g_m)eta)dtheta(eta)
 ->F(Pi).                                             (2.12)
```

Thus `theta=delta_Pi`, which also forces `Pi in K`.  Every minimal compact
flow supports an invariant probability whose support is the whole minimal
set, so it must be `{Pi}`.  QED.

This is proximality without recurrence: a compact invariant subset may
still contain arbitrarily many transient nonproduct points.

---

## 3. Ellis semigroup and Choquet consequences

Let

```text
E=closure{A_g:g in G} subset J_r(T)^(J_r(T))          (3.1)
```

be the Ellis enveloping semigroup in the topology of pointwise
convergence.  Call an element of `E` an element at infinity if it is the
limit of a net which eventually leaves every finite subset of `G`.

### Proposition 3.1 (the Ellis remainder is constant on `P_r`)

If `p in E` is an element at infinity, then

```text
p eta=Pi                    for every eta in P_r.     (3.2)
```

Consequently, if `q Delta=lambda in P_r` for a directional off-diagonal
Ellis limit and `p` is at infinity, then

```text
(p o q)Delta=Pi.                                     (3.3)
```

Every idempotent directional Ellis element sends `Delta` to `Pi`.

#### Proof

Equation (3.2) is Theorem 2.1 for nets.  If it failed, metrizability of the
joining space and the fact that `G` is countable would allow selection of
an escaping sequence whose images stay outside a fixed neighborhood of
`Pi`, contradicting Theorem 2.1.  Equation (3.3) follows because
`q Delta in P_r`.  If `q` is itself directional and idempotent, then

```text
q Delta=q^2 Delta=q(q Delta)=Pi,                      (3.4)
```

again by (3.2).  QED.

Thus idempotent or minimal-ideal selection erases a defect; it does not
make it recurrent.

There are two different legitimate extremizations, neither of which
changes this conclusion.

### Proposition 3.2 (the exact Choquet ledger)

Let `C_r(T)` be the compact set of separated off-diagonal cluster joinings
at a least failed order, and let

```text
K=closed convex hull C_r(T).                          (3.5)
```

Then `K` is a compact invariant subset of `P_r`.  Moreover:

1. every continuous affine defect functional has a maximizer in `C_r(T)`;
2. a maximizer may be chosen extreme in `K`, and every extreme point of
   `K` belongs to `C_r(T)`;
3. extremality in `K` need not be extremality in `P_r` or diagonal
   ergodicity;
4. selecting a diagonal ergodic component stays in `P_r` but need not stay
   in `C_r(T)`.

#### Proof

Compactness of `C_r(T)` follows by the standard diagonal selection of
ordinary separated graph rows.  Fixed coordinate shifts preserve the
cluster tag, so `K` is invariant.  Leastness puts it in `P_r`.

An affine functional has the same supremum on a compact set and its closed
convex hull.  Its maximizing face contains an extreme point of `K`.
Milman's converse to Krein--Milman gives

```text
Ext(K) subset C_r(T),                                 (3.6)
```

because `C_r(T)` is compact.  This proves 1-2.  Items 3-4 follow from the
fact that `K` is only a relative convex hull, while ergodic decomposition
is an operation in the full invariant-measure simplex.  QED.

Even unique exposedness gives no uniformity.  If `lambda in K` is exposed
by `L` and `g in G`, put `eta_g=A_(-g)lambda`.  Then

```text
L(A_g eta_g)=L(lambda)                                (3.7)
```

for every `g`, although `A_g eta->Pi` for each fixed `eta in K` as
`g->infinity`.  The maximizing input simply moves with `g`.  Indeed, for
every continuous `F`, invariance gives the exact identity

```text
sup_(eta in K)|F(A_g eta)-F(Pi)|
 =sup_(eta in K)|F(eta)-F(Pi)|.                       (3.8)
```

Thus pointwise quotient-escape convergence can never become uniform on a
nontrivial invariant `K`.

---

## 4. Uniform Følner averages and density-zero bad configurations

The preceding unique-invariant-measure statement has a quantified
consequence.  Normalize `G` by setting `a_0=0`, so `G=Z^(r-1)`, and write

```text
B_N=[-N,N]^(r-1).                                    (4.1)
```

### Theorem 4.1 (uniform translated-box convergence)

Retain the standing twofold-mixing hypothesis on `T`, and assume that `T`
is mixing of every order below `r` (for `r=2`, twofold mixing is the only
hypothesis needed).  For every continuous
function `F` on `J_r(T)`,

```text
sup_(h in G) 1/|B_N| sum_(a in B_N)
 |F(Delta_(h+a))-F(Pi)| ->0.                          (4.2)
```

In particular, for fixed bounded observables `f_0,...,f_(r-1)` and every
`epsilon>0`, the set

```text
E_epsilon={a in G:
 |int product_i f_i(T^(a_i)x)dmu
       -product_i int f_i dmu|>=epsilon}              (4.3)
```

has zero upper density with respect to translated cubes:

```text
lim_(N->infinity) sup_(h in G)
 |E_epsilon intersect(h+B_N)|/|B_N|=0.                (4.4)
```

#### Proof

If (4.2) failed, choose translations `h_N` witnessing failure and form

```text
Theta_N=1/|B_N| sum_(a in B_N) delta_(Delta_(h_N+a)). (4.5)
```

Pass to a weak limit `Theta` in `Prob(J_r(T))`.  The Følner boundary
estimate for cubes makes `Theta` invariant under the coordinate `G`-action.

We next show that `Theta(P_r)=1`.  Given `R`, the number of points in any
translated cube for which

```text
min_(i!=j)|a_i-a_j|<=R                                (4.6)
```

is `O_r(R N^(r-2))`, uniformly in the translate.  This is a finite union
of width-`R` strips around the affine hyperplanes `a_i=a_j`, including
`a_i=0`.

On the complement of those strips, every proper projected tuple is
separated.  Mixing at the orders below `r` implies that all proper
marginals of `Delta_a` approach their product marginals uniformly as
`R->infinity`.  Equivalently,

```text
sup_(sep(a)>R) dist(Delta_a,P_r)->0.                  (4.7)
```

To justify the equivalent formulation, a countersequence to (4.7) would
have a joining cluster whose every proper marginal is product, hence would
belong to `P_r`, a contradiction.  Equations (4.6)-(4.7) imply that every
weak limit in (4.5) is supported on `P_r`.

By Corollary 2.3, the only invariant probability supported on `P_r` is
`delta_Pi`.  Hence `Theta=delta_Pi`.  Applying this to the continuous
function `eta |->|F(eta)-F(Pi)|` contradicts the chosen failure of (4.2).
This proves (4.2), and Markov's inequality gives (4.4).  QED.

For completeness, the last implication applies to arbitrary bounded
measurable observables, not only to a preselected countable algebra.  If
`f_i,g_i` are uniformly bounded, telescoping and the fixed one-coordinate
marginals give, uniformly for `eta in J_r(T)`,

```text
| integral product_i f_i deta-integral product_i g_i deta |
 <=sum_i ||f_i-g_i||_1 product_(j!=i)
      max(||f_j||_infinity,||g_j||_infinity).         (4.8)
```

Approximation by simple functions from a countable measure-algebra
generator therefore makes every fixed bounded rectangle functional
continuous in the joining topology, with no error depending on the
translated tuple.

Theorem 4.1 is an ordinary uniform Cesaro/density statement, not ordinary
mixing.  It explicitly permits isolated bad rows of zero density.

---

## 5. Actual PI stress: an exposed XOR joining of a Bernoulli shift

Let

```text
Omega={-1,+1}^Z,      mu=(1/2,1/2)^Z,
T=the two-sided Bernoulli shift.                       (5.1)
```

Choose independent `Omega`-valued random variables
`Z_1,...,Z_(r-1)` with law `mu` and define coordinate processes

```text
X_i=Z_i                    (1<=i<=r-1),
X_r(n)=product_(i=1)^(r-1) Z_i(n)    (n in Z).        (5.2)
```

Let `lambda_XOR` be the law of `(X_1,...,X_r)`.

### Proposition 5.1 (extreme and exposed PI joining)

The joining `lambda_XOR` has the following properties.

1. Every proper coordinate marginal is the corresponding product of
   Bernoulli measures.
2. It is mixing, hence ergodic, for the diagonal shift and is an extreme
   point of `P_r`.
3. It is uniquely exposed in `P_r` by

   ```text
   L(eta)=integral product_(i=1)^r x_i(0)deta;         (5.3)
   ```

   namely `L<=1` and equality holds only for `lambda_XOR`.
4. Every coordinate escape modulo the diagonal sends it to `Pi`.
5. The full-coalition conditional channel is deterministic: any one
   coordinate is measurable from the other `r-1` coordinates.

#### Proof

View the signs as the additive group `F_2`.  Any `r-1` of the linear forms

```text
z_1,...,z_(r-1), z_1+...+z_(r-1)                     (5.4)
```

are linearly independent.  Applied at every time, Haar measure therefore
gives item 1.  The joining system is isomorphic to the product of `r-1`
Bernoulli shifts, proving item 2.

Under `lambda_XOR`, the integrand in (5.3) is identically one.  Conversely,
if `eta in P_r` has `L(eta)=1`, the sign integrand equals one almost surely.
Diagonal invariance makes the same identity hold at every integer time.
The first `r-1` coordinates have law `mu^(r-1)`, and the identity uniquely
determines the last coordinate by (5.2).  This proves item 3 and also item
5.

Item 4 follows from Theorem 2.1.  Directly, on any fixed finite collection
of cylinder times, quotient escape makes at least one difference
`a_i-a_r` tend to infinity.  The corresponding independent `Z_i` segment
in the last coordinate becomes a fresh one-time pad, so the finite joint
law is eventually product.  QED.

This example disproves all origin-blind implications of the forms

```text
extreme PI => product,
exposed PI => product,
deterministic Markov endpoint + coordinate proximality => product.       (5.5)
```

It is not an off-diagonal cluster of this Bernoulli shift: the Bernoulli
shift is mixing of all orders.  Thus it tests the joining and extremality
parts of an argument while deliberately not supplying graph origin.

---

## 6. A multidimensional sparse abstract orbit with a separated tag

We now retain the missing orbit tag in a purely compact affine model.  Let

```text
G=Z^(r-1),
v=(1,2,...,r-1),
N_m=2^(2^m),
g_m=N_m v.                                             (6.1)
```

With the implicit zeroth coordinate equal to zero,

```text
sep(g_m)=N_m->infinity.                               (6.2)
```

Let `G` act by shifts on `{0,1}^G`, with

```text
(tau_g q)(h)=q(h+g).                                  (6.3)
```

Set

```text
S={g_m:m>=1},
x=1_S,
y=1_{ {0} },
z=0,
Y=closure{tau_g x:g in G}.                            (6.4)
```

The lacunarity in (6.1) gives

```text
tau_(g_m)x -> y.                                      (6.5)
```

Indeed, for every finite `K subset G`, eventually
`(S-g_m) intersect K={0}`.  Also

```text
tau_h y ->z                 as h->infinity in G.      (6.6)
```

The closed invariant set

```text
Y_0={tau_g y:g in G} union {z}                        (6.7)
```

is the one-point compactification of `G`.

Pass to the Bauer simplex `Prob(Y)` and define

```text
Delta_*=delta_x,       lambda_*=delta_y,
Pi_*=delta_z,          F_0=Prob(Y_0).                 (6.8)
```

The set `F_0` is a closed invariant face, and every `tau_g*` is a positive
affine Markov homeomorphism.  Equations (6.5)-(6.6) become

```text
(tau_(g_m))_*Delta_* ->lambda_*,
(tau_h)_*lambda_* ->Pi_*       as h->infinity.        (6.9)
```

In fact every fixed probability in `F_0` converges to `Pi_*` under
quotient escape, by dominated convergence on the countable compactum
`Y_0`.

The cluster `lambda_*` is not merely extreme; it is exposed in the whole
simplex.  Enumerate `G\{0}={h_1,h_2,...}`, choose positive weights
`w_j` with `sum_j w_j<1`, and define the uniformly convergent continuous
function

```text
f(q)=q(0)-sum_(j>=1)w_j q(h_j).                       (6.10)
```

Then `f(y)=1`, while `f(q)<1` for every `q!=y`: if `q(0)=0` then
`f(q)<=0`, and if `q(0)=1` but `q!=y`, at least one strictly positive
penalty occurs.  Hence the affine functional

```text
nu |->integral f dnu                                  (6.11)
```

uniquely exposes `delta_y`.

This model simultaneously has:

```text
compact metrizability;
positive affine homeomorphisms;
a closed invariant face with C0 collapse to one fixed point;
an abstract pairwise-separated `G`-orbit tag for a nonfixed cluster;
global exposed extremality of that cluster;
transience of the cluster under every unbounded coordinate shift.       (6.12)
```

It is not asserted to be a joining compactum of a mixing transformation.
Its role is exact: any proposed proof using only the properties in (6.12)
is false before the special measure-theoretic structure of graph joinings
is used.

---

## 7. Markov-operator and recurrence audit

For `eta in P_r`, choose one coordinate as anchor and write the remaining
`r-1` coordinates as the remote block.  The conditional expectation

```text
Q_eta:L^2(mu^(r-1))->L^2(mu)                          (7.1)
```

is a positive unital contraction.  Proper-product marginals imply that its
centered part vanishes on every proper Hoeffding sector; only the full
`(r-1)`-fold tensor sector can survive.  The XOR example has norm one on
that top sector.

Coordinate Ellis composition and Markov composition are different typed
operations.  The former sends a PI joining to product at the next escaping
step by Theorem 2.1.  The latter forms `Q_eta^*Q_eta` or
`Q_eta Q_eta^*` and can preserve a nonzero top channel indefinitely.  At a
finite graph row, the remote marginal is a singular graph measure rather
than `mu^(r-1)`, so the finite conditional operators do not have the fixed
domain (7.1).  Passing from graph rows to (7.1) and then composing is not a
continuous graph-origin-preserving operation.

The exact recurrence ledger is therefore:

| proposed mechanism | rigorous output | obstruction test |
|---|---|---|
| Choquet/ergodic component | extreme PI joining | XOR is extreme and nonproduct; graph tag is lost |
| exposed maximizer in graph hull | exposed or relative-extreme graph cluster | sparse model has an exposed transient orbit cluster |
| Ellis idempotent/minimal ideal | product at `Delta` | Theorem 2.1 makes every remainder constant on `P_r` |
| invariant measure on the PI cluster set | `delta_Pi` only | nonproduct points may be wandering and measure-zero |
| pointwise coordinate proximality | complete C0 collapse for each fixed PI point | convergence is maximally nonuniform on every invariant nontrivial compact set |
| fixed-domain Markov powers | persistent positive top channel | not an Ellis/off-diagonal composition |

Off-diagonal origin says that `lambda` is a recurrent *pattern near the
moving graph orbit of `Delta`*.  It does not say that `lambda` is recurrent
under its own coordinate orbit.  The sparse construction separates these
two statements exactly.

---

## 8. Conclusion and theorem-strength boundary

The compact-dynamics route yields a clean structural theorem: the entire
proper-product face is a `C_0` region for the coordinate group, with product
as its unique recurrent and invariant state.  It also yields uniform
Følner-average convergence and therefore rules out positive-density bad
families.

It does not rule out a sparse nonproduct off-diagonal cluster.  To complete
an extremal proof one would have to derive from actual graph joinings a
property absent from Section 6, for example a quantitative self-return of
the limiting joining, a nonproduct invariant probability supported on its
cluster hull, or a graph-origin-preserving operation which turns a sparse
visit into such recurrence.  Theorem 2.1 shows that ordinary coordinate
shifts and Ellis products cannot provide this: every unbounded self-return
would already force the joining to be product.  The density theorem shows
that positive-density recurrence is unavailable as well.

Accordingly the route is blocked at an origin-specific anti-sparsity or
compatibility theorem, not at the generic classification of
pairwise-independent joinings.  No such theorem is proved in this report,
and no multiple-mixing conclusion is asserted.
