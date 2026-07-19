# R-385 — Lexicographically exposed tail clusters, legal orbit swaps, and the tower-transport gap

## 0. Outcome

Let `r=s+1` be a least failed order, let

```text
Gamma_g=(x |-> (T^(g_0)x,...,T^(g_s)x))_*mu,
sep(g)=min_(i<j)|g_i-g_j|,                              (0.1)
```

and let `K_infinity` be the compact tail set of cluster points of
`Gamma_g` as `sep(g)->infinity`.  A fixed centered finite-partition cost
detecting the failure can be maximized on this set.  There is in fact a
fully rigorous countable lexicographic selection:

* maximize the top cost on the closed convex hull of `K_infinity`;
* successively maximize a countable separating family of finite-partition
  costs on the preceding face;
* the nested faces have a singleton intersection `lambda_*`;
* `lambda_*` is extreme in the convex hull and belongs to the original
  nonconvex set `K_infinity`.

Thus lack of an exposed tail cluster is not the obstruction.  The exact
obstruction is legality of the transport competitors.

There is one genuine multi-marginal exchange operation which stays inside
unweighted scalar-power graph rows.  Couple source points along one orbit,
`x,T^q x`, and exchange a fixed set of roles.  The two crossed tuples are
again graph rows, with exponent vectors `g+q1_S` and `g-q1_S` after a
common normalization.  At the maximizer this yields

```text
2F(lambda_*)
 >=F(A_(q1_S)lambda_*)+F(A_(-q1_S)lambda_*).            (0.2)
```

More general finite orbit cycles give only sums of the same individual
root-translate inequalities.  They do not give pointwise cyclical
monotonicity on the support.

Trying to make the orbit-paired samples independent by taking a
row-dependent `q_m->infinity` is legal and needs no mixing rate: for each
row choose `q_m` after the finitely many moving block functions have been
fixed.  But an unlocalized crossed row then converges to

```text
(lambda_*)_S tensor (lambda_*)_(S^c)=mu^S tensor mu^(S^c)=Pi,  (0.3)
```

because both blocks are proper marginals.  It exposes no conditional
kernel.  Selecting the exchange only on a favorable pair of atoms is the
step which creates ordinary optimal-transport monotonicity; that selector
makes the exponent correction depend on the source point and is no longer
one scalar power.

The tower audit makes this failure quantitative.

1. On a Rokhlin tower a scalar power acts, away from the top and bottom, by
   one constant level displacement `q`.  A cut-and-paste permutation
   `pi_b(t)` is close to a scalar power only if the displacement
   `pi_b(t)-t` has one atom of mass tending to one.  Small tower boundary
   does not change this modal-displacement obstruction.
2. In a Bernoulli shift there is a full-group involution `Q` which swaps the
   two atoms of the zero-coordinate sign partition.  It is approximable in
   uniform metric by finite Rokhlin-tower permutations `Q_H`, and

   ```text
   int f(x)f(Q_Hx)dmu ->-1.                              (0.4)
   ```

   For every scalar power,

   ```text
   int f(x)f(T^q x)dmu =1_(q=0)>=0.                     (0.5)
   ```

   Hence even on one fixed two-atom cost, an arbitrarily accurate tower
   swap remains a distance almost one outside the scalar-power cost set.
3. Concatenating columns with different displacements produces a piecewise
   full-group cocycle or, after external averaging, a convex/Cesaro mixture
   of graph rows.  It never turns those displacements into one unweighted
   scalar power of the fixed `T`.

The static obstruction is also exact.  For every `r>=3` and `0<rho<1`, the
coordinatewise iid noisy-parity joining of `r` Bernoulli shifts has every
proper marginal product and root profile

```text
F(A_h lambda_rho)=rho 1_(h=0).                          (0.6)
```

It is a strictly exposed extreme point of the convex hull of its root
orbit, satisfies all-direction root escape to product, but its anchor
conditional kernel given the remote block is non-Dirac.  The unrestricted
proper-product transport plan `lambda_1` improves the cost from `rho` to
one; it is simply not a legal root-orbit competitor.  This is not claimed
to be an off-diagonal cluster of one automorphism.  It proves that exposed
maximality, extremality, proper-product marginals, and every legal fixed
root exchange do not imply Monge rigidity without a new origin-specific
compiler.

Consequently the proposed tower optimal-transport route stops at a sharp
authorization boundary.  A legal exchange inequality exists, but it is
only root-orbit maximality.  Every exchange capable of conditioning on the
profitable atoms is a point-dependent full-group transport.  Approximating
such transports by scalar powers is false even for a Bernoulli shift and a
fixed binary cost, with vanishing tower boundary.  No order descent is
obtained.

---

## 1. The compact tail set and an actual lexicographic maximizer

Work in root coordinates modulo common translation.  For `L>=1`, put

```text
K_L=closure{Gamma_g:sep(g)>=L},
K_infinity=intersection_(L>=1)K_L.                     (1.1)
```

The joining topology is the topology of all finite rectangle moments.  On
a standard probability space it is compact metrizable on the set of
probabilities with fixed marginals.  The `K_L` are nonempty nested compact
sets, so `K_infinity` is nonempty compact.

At a least failed order, every `lambda in K_infinity` is diagonally
`T`-invariant, has all one-coordinate marginals `mu`, and has every proper
coordinate marginal equal to product.  The last assertion uses only the
already proved lower orders.  It includes arbitrary signed rows because
`sep(g)`, rather than positivity of the individual powers, is used.

### 1.1 A fixed top detector

Expand the failed indicator correlation into means and centered parts.
Every proper term converges by least-order minimality.  After a subsequence
and, if needed, changing one sign, there are fixed bounded centered simple
functions `f_0,...,f_s` from finite partitions and `eta>0` such that

```text
F_0(lambda)=int product_(i=0)^s f_i(x_i)dlambda,
F_0(Pi)=0,
sup_(lambda in K_infinity)F_0(lambda)>=eta.             (1.2)
```

All costs below can be taken to be real finite linear combinations of
rectangle indicators.  They are continuous affine functionals in the
joining topology.

### Theorem 1.1 (countably lex-exposed maximizer in the nonconvex tail)

Let

```text
C=closed convex hull(K_infinity).                       (1.3)
```

There is `lambda_* in K_infinity` which maximizes `F_0` and is the unique
point selected after countably many lexicographic finite-partition
tie-breakers.  Moreover `lambda_*` is extreme in `C`.

#### Proof

The barycenter map from the compact space of probabilities on
`K_infinity` into the joining space is continuous.  Its image is exactly
`C`, so `C` is compact.

Choose a countable family `(F_j)_(j>=1)` of finite-partition affine costs
which separates points of `C`.  These may be chosen as finite sums of
products of centered simple one-role functions: every point of `C` has the
same proper marginals, so centering a rectangle changes its functional only
by a constant determined by those already fixed marginals.  Set

```text
C_0=argmax_(lambda in C)F_0(lambda),
C_j=argmax_(lambda in C_(j-1))F_j(lambda).              (1.4)
```

Every `C_j` is a nonempty compact face of `C_(j-1)`.  Their intersection is
nonempty by compactness.  Two points in the intersection agree on all
`F_j`, hence are equal.  Write the singleton as `{lambda_*}`.  An
intersection of faces is a face, so `lambda_*` is extreme in `C`.

Finally represent `lambda_*` as a barycenter of a probability `zeta` on
`K_infinity`.  If `zeta` were not concentrated at `lambda_*`, a separating
finite-partition functional and a measurable split of `zeta` would give a
nontrivial convex decomposition of `lambda_*`, contradicting extremality.
Thus `zeta=delta_(lambda_*)` and `lambda_* in K_infinity`.  QED.

This is countable lexicographic exposure, not necessarily exposure by one
continuous functional.  Maximization directly among separated graph rows
need not attain its supremum; passage to the compact tail is essential.
Convexification is used only to select an extreme point which is proved to
return to the original tail.  It does not authorize arbitrary convex
competitors later.

### 1.2 Exact root-orbit legality

For fixed `h in Z^(s+1)/Z1`, coordinate translation gives

```text
A_h Gamma_g=Gamma_(g+h),
sep(g+h)>=sep(g)-2||h||_infinity.                       (1.5)
```

Therefore `A_hK_infinity=K_infinity`.  The top maximality supplies

```text
F_0(lambda_*)>=F_0(A_hlambda_*)       for every fixed h. (1.6)
```

If equality holds, the later tie-breakers can compare the two points in
lexicographic order.  If it is strict, no later cost authorizes a
perturbation which loses any amount of `F_0`.

An arbitrary plan with the same one-coordinate marginals, an arbitrary
proper-product plan, or a graph of a full-group map need not lie in
`K_infinity` or even in `C`.  Extremality relative to `C` says nothing
about those competitors.

---

## 2. The complete legal orbit-cycle inequality

Ordinary multi-marginal cyclical monotonicity samples independent tuples
`z^1,...,z^ell` from a plan and permutes their coordinates.  For an
off-diagonal graph row, independent source points are almost surely on
different `T`-orbits:

```text
(mu times mu){(x,y):y in {T^n x:n in Z}}=0,             (2.1)
```

because every orbit is countable and `mu` is nonatomic.  A crossed tuple
which takes some roles from `x` and others from `y` therefore has no common
source and is not a scalar-power graph row.

There is, however, one exact repair: take `y=T^q x`.

### Proposition 2.1 (legal two-source orbit swap)

Let `S` be a nonempty proper role set and let `q in Z`.  Starting from the
two graph tuples with source points `x` and `T^q x`, exchange the roles in
`S`.  After averaging over `x`, the two crossed laws are

```text
Gamma_(g+q1_S),              Gamma_(g+q1_(S^c))
 =Gamma_(g-q1_S)             modulo common shift.       (2.2)
```

Consequently the exposed tail maximizer obeys (0.2).

#### Proof

The role `i` taken from the second source is `T^(g_i+q)x`; the role taken
from the first is `T^(g_i)x`.  This gives the first formula.  Subtracting
the common vector `q1` from `g+q1_(S^c)` gives `g-q1_S` without changing
the graph law.  Both root translates belong to `K_infinity`, and (1.6)
applied separately proves (0.2).  QED.

For `ell` orbit sources `T^(q_a)x` and role permutations `sigma_i`, every
crossed output still has one source `x` and exponent vector

```text
g_i+q_(sigma_i(a)).                                    (2.3)
```

After normalizing a common shift it is one root translate.  Summing (1.6)
over the outputs gives the corresponding finite-cycle inequality.  Thus
all completely legal orbit cycles reduce term by term to root maximality;
they add no support-level constraint.

### 2.1 Making the two sources asymptotically independent

There is no rate obstruction to making the two orbit sources independent
for an **unselected** finite-partition exchange.  Let
`Gamma_(g(m))->lambda_*`, fix a split `S`, and write a finite-partition
cost as

```text
c(z)=sum_(a=1)^N u_a(z_S)v_a(z_(S^c)).                 (2.4)
```

For the `m`th row, the finitely many pullbacks of the `u_a` and `v_a` are
fixed bounded functions of the source.  Ordinary twofold mixing lets us
choose `q_m`, after those functions are fixed, so large that all relevant
mixing errors are below `1/m`.  If
`R_m=max_i g_i(m)-min_i g_i(m)`, take in addition
`q_m>2R_m+m`.  Within either side of the split the original signed
differences are unchanged, while every cross-side difference has absolute
value at least `q_m-R_m`; hence both crossed exponent vectors remain
pairwise separated.  Then

```text
int c dGamma_(g(m)+q_m1_(S^c))
 ->int c d[(lambda_*)_S tensor (lambda_*)_(S^c)]
 =int c dPi.                                           (2.5)
```

The same holds for the opposite cross.  No uniform rate for the moving
block functions was used: `q_m` was selected only after the `m`th finite
list was known.  A diagonal enumeration extends (2.5) from one cost to all
finite rectangles.

Equation (2.5) is the strongest independent-sample approximation supplied
by a scalar power.  Because `S` and `S^c` are proper, it sees only product
marginals.  For the centered top product its right side is zero.

To obtain ordinary optimal-transport monotonicity one must exchange roles
only on the set where the crossed cost is larger.  That event depends on
the two observed tuples.  For one crossed output the exponent correction
then has the form

```text
c_(i,m)(x)=q_m 1_(E_m)(x,T^(q_m)x)1_(i in S),           (2.6)
```

with complementary corrections on the second output.  Finite
mass-balancing of the selected atoms replaces these formulas by a
measure-preserving tower permutation, but its integer cocycle still takes
different values on different source atoms.  The output is a piecewise
orbit map, not one exponent vector.  Equation (2.6) is exactly the
authorization step which a tower swap performs and a scalar graph row
forbids.

---

## 3. Quantitative tower legality

Let

```text
U=disjoint_union_(t=0)^(H-1)T^tB,
mu(U)>=1-epsilon,                                      (3.1)
```

and let a tower cut-and-paste map be

```text
Q_pi(T^t b)=T^(pi_b(t))b,                              (3.2)
```

where `pi_b` is a measurable permutation of the `H` levels; extend it by
the identity outside `U`.  Put

```text
d_b(t)=pi_b(t)-t,
p_q=[Hmu(B)]^(-1)int_B #{t:d_b(t)=q}dmu(b).             (3.3)
```

### Lemma 3.1 (modal-displacement obstruction)

For every `|q|<H`,

```text
d_u(Q_pi,T^q)
 >=mu(U)(1-p_q)-|q|mu(B)
 >=(1-epsilon)(1-p_q)-|q|/H.                           (3.4)
```

In particular, if `sup_(|q|<=L)p_q<=1-delta`, then

```text
inf_(|q|<=L)d_u(Q_pi,T^q)
 >=(1-epsilon)delta-L/H.                               (3.5)
```

#### Proof

On a level with `0<=t,t+q<H`, both images remain in the displayed tower
column.  Aperiodicity and disjointness of the levels give

```text
Q_pi(T^t b)=T^q(T^t b)  iff  pi_b(t)=t+q.              (3.6)
```

The unsafe top or bottom strip contains `|q|` levels.  The safe mismatches
therefore have measure at least
`mu(U)(1-p_q)-|q|mu(B)` and are contained in
`{Q_pi!=T^q}`.  This proves (3.4)--(3.5).  QED.

For the adjacent-pair permutation

```text
pi(2j)=2j+1,       pi(2j+1)=2j,                        (3.7)
```

the displacement is `+1` on half the levels and `-1` on half.  Every
nearby scalar power stays at uniform distance at least `1/2-o(1)`, even
though the tower boundary tends to zero.

The conclusion is not peculiar to one tower presentation.  Concatenating
long columns carrying different displacements still gives a function
`d_b(t)` with several macroscopic values.  A scalar power of the fixed `T`
has one displacement on every safe level.  Making the concatenation into a
single translation would require changing the successor map at the column
cuts, hence constructing a different automorphism rather than selecting a
power of `T`.

### 3.1 Cost and boundary ledger

If two tuple maps agree outside coordinate exceptional sets `E_i` and
`|c|<=M`, telescoping indicators of disagreement gives

```text
|int c(Phi(x))dmu-int c(Psi(x))dmu|
 <=2M sum_i mu(E_i).                                   (3.8)
```

Thus a tower boundary can be made harmless for every fixed finite list of
costs.  Lemma 3.1 says that the interior legality error remains macroscopic
unless one displacement is already dominant.  In that dominant case the
tower swap reduces, up to small error, to the root translate already
covered by (1.6).

Small error is also insufficient for a later lexicographic tie-breaker if
it loses any amount in an earlier exactly maximized cost.  A genuine
primary-cost improvement would survive sufficiently small boundary error,
but only if the resulting tower plan belonged to `K_infinity`; the next
section gives a fixed-cost disproof of that membership compiler.

---

## 4. A fixed Bernoulli cost separates tower swaps from every scalar power

Let `T` be the two-symbol Bernoulli shift, let

```text
f(x)=x_0 in {-1,1},
A_+={f=1},       A_-={f=-1}.                            (4.1)
```

Here `mu(A_+)=mu(A_-)=1/2`, `int f dmu=0`, and `||f||_2=1`.  The standard
orbit-matching lemma for an ergodic countable probability equivalence
relation gives a measure-preserving partial full-group isomorphism
`phi:A_+->A_-`.  Defining `Q=phi` on `A_+` and `Q=phi^(-1)` on `A_-`
produces a measure-preserving involution `Q in [T]` satisfying

```text
Q A_+=A_-,       Q A_-=A_+,
f(Qx)=-f(x)              almost everywhere.            (4.2)
```

For completeness, the orbit-matching lemma follows by taking a maximal
disjoint family of partial orbit maps between equal-measure sets.  If
positive unmatched pieces remained on both sides, ergodicity would supply
one more partial orbit map, contradicting maximality; equality of the
original masses makes the two remainders vanish together.

### Lemma 4.1 (finite tower approximation of the full-group swap)

For every `delta>0`, there is a finite Rokhlin-tower permutation `Q_H` of
the form (3.2) such that

```text
d_u(Q_H,Q)<delta.                                      (4.3)
```

#### Proof

Write `Qx=T^(c_Q(x))x`.  Choose `J` with
`mu(|c_Q|>J)<delta/4`.  Choose a tower of height `H` with complement below
`delta/4` and `2J/H<delta/2`.  On levels at distance at least `J` from the
top and bottom and on `{|c_Q|<=J}`, the map `Q` is an injective partial
permutation of the levels in the same column.  Every injective partial
permutation of a finite set extends to a permutation; use the canonical
increasing matching of the two complements to make the extension
measurable in the base point.  Extend by identity off the tower.  The
result agrees with `Q` outside a set of measure less than `delta`.  QED.

Equations (4.2)--(4.3) and `|f|=1` give

```text
int f(x)f(Q_Hx)dmu <=-1+2delta.                         (4.4)
```

On the other hand, Bernoulli independence gives, for every signed integer
`q`,

```text
int f(x)f(T^q x)dmu
 =1,  q=0;
 =0,  q!=0.                                            (4.5)
```

Consequently

```text
inf_(q in Z)|int f f o Q_H-int f f o T^q|
 >=1-2delta.                                           (4.6)
```

This is a fixed two-atom cost, not a moving tower-level detector.  It
separates the tower swap from **all** positive and negative scalar powers,
including powers too large for the safe-level estimate (3.4).  Hence no
choice of a taller tower, a nearby power, or a diagonal power after the
tower can compile arbitrary finite tower transports into graph rows of the
same fixed `T`.

The graph of `Q_H` is generally not even invariant under `T times T`; graph
invariance would require `Q_H T=TQ_H`.  Diagonally averaging its translates
can restore invariance only as a Cesaro/convex operation.  It does not
produce one unweighted graph of `T^q`, and ordinary tail-cluster
maximality supplies no authorization for replacing the former by the
latter.

---

## 5. The noisy-parity exposed maximizer is not Monge

The following model tests every static conclusion used before the tower
authorization step.

Let each coordinate system be the two-symbol Bernoulli shift.  At every
time `n`, independently over `n`, give the `r` role signs the law

```text
p_rho(x_0,...,x_(r-1))
 =2^(-r)[1+rho product_i x_i],       0<rho<1.           (5.1)
```

Call the resulting diagonal-shift invariant joining `lambda_rho`.  Every
proper role marginal is product.  With `f(x)=x_0` on each role,

```text
F(lambda)=int product_i f(x_i)dlambda,
F(A_hlambda_rho)=rho 1_(h=0 in Z^r/Z1).                (5.2)
```

Indeed a nonzero root displacement puts the roles into at least two time
blocks; every block is a proper role set, has centered product moment zero,
and the time blocks are independent.

It follows that `lambda_rho` is uniquely exposed by `F` in the closed
convex hull of its root orbit and the product point.  It is also extreme in
that convex hull: evaluating the coefficient in (5.2) at the origin forces
weight one on `lambda_rho` in any convex representation.  Its root orbit
escapes to product in all directions, exactly as required of a
proper-product joining under a mixing generator.

Nevertheless the anchor conditional law is

```text
P(x_(0,n)=a | (x_(i,k))_(i>=1,k in Z))
 =1/2[1+rho a product_(i=1)^(r-1)x_(i,n)].              (5.3)
```

For `0<rho<1` this is nowhere Dirac.  Thus exposed root maximality and
extremality relative to the legal root hull do not imply a Monge kernel.

In the unrestricted finite proper-product polytope, the hard parity law
`p_1` has the same proper marginals and raises the top cost from `rho` to
one.  The direction is visible from

```text
p_rho=((1+rho)/2)p_1+((1-rho)/2)p_(-1).                (5.4)
```

This is precisely the tempting optimal-transport hardening.  But `p_1` is
not in the root-orbit convex hull of `lambda_rho`; all legal nonidentity
root translates have top cost zero.  The model is an abstract invariant
joining package, not an off-diagonal tail cluster of one mixing
automorphism.  It proves that a successful argument must use more than all
the static properties listed above.

For two marginals, full bistochastic extremality has Birkhoff--permutation
rigidity.  For several marginals, Latin/parity plans are natural hard
endpoints, and arbitrary full-group tower matching can realize their finite
tables.  Neither fact enlarges the scalar-power tail set.  The Bernoulli
separation (4.6) is already the binary two-marginal instance of this gap.

---

## 6. Why column selection and full-group symmetry do not repair legality

### 6.1 Constant mixtures versus name-dependent selection

Using displacement `q_a` on a fixed proportion `theta_a` of columns gives
a piecewise full-group map.  If the column choice is independent of every
cost name, its finite table behaves like the convex mixture

```text
sum_a theta_a Gamma_(g+q_a).                            (6.1)
```

The exposed maximizer already dominates every component and hence the
mixture for its linear top cost.  But (6.1) is still a convex mixture, not
an ordinary graph row.

If the column or level displacement is selected from the observed names,
the selector can implement the profitable part of an optimal-transport
swap.  Its weights are then correlated with the top cost and (6.1) is
false.  This is exactly a moving conditional predictor on the complete
remote block.  One scalar exponent cannot retain that selector.

### 6.2 The R-145 tight-cocycle boundary

Suppose one instead seeks selective full-group maps `Q_m` whose anchor
action is nontrivial while every remote conjugate

```text
T^(g_i(m))Q_mT^(-g_i(m))                               (6.2)
```

tends strongly to identity.  R-145 proves that uniform tightness of the
integer cocycles forces `Q_m->Id` in uniform full-group metric.  Hence a
nontrivial selective construction must put positive cocycle mass beyond
every fixed bound.

Long return maps inside finite name fibers provide exactly that escape and
can realize arbitrary finite tower matchings.  But escaping cocycles make
the displacement even less like one constant scalar power.  Their exact
finite interpolation cost is the dependence of the anchor partition on
the **joint** remote partition, namely the top defect itself.  Thus the
tight branch is trivial and the escaping branch is universal but illegal
as a graph row.  Exposed optimality does not change this dichotomy.

### 6.3 Exact symmetry versus a new competitor

Every finite graph row has the symmetry

```text
(Q,T^(g_1)QT^(-g_1),...,T^(g_s)QT^(-g_s))_*Gamma_g
 =Gamma_g.                                             (6.3)
```

A tower permutation inserted through (6.3) changes the parametrization of
the same plan; it does not manufacture a competitor.  Passing a selective
limit through (6.3) would be useful only with strong convergence on fixed
coordinate maps.  The R-145 cost identity shows that constructing precisely
that convergence is equivalent, at finite partition level, to erasing the
top anchor--remote dependence.

---

## 7. Stress and quantifier audit

### 7.1 Actual Bernoulli graph rows

For a Bernoulli automorphism every separated finite graph row converges to
product by disjoint-cylinder approximation.  Nevertheless the full-group
tower swap in Section 4 exists and remains separated in a fixed cost from
every scalar power.  Thus even an all-orders-mixing system does not supply
the proposed tower-to-power compiler accidentally.

### 7.2 Rank-one and general Rokhlin towers

Lemma 3.1 uses only the literal tower levels and aperiodicity.  Rank-one
coverage approaching one makes its boundary term smaller but leaves the
modal displacement distribution unchanged.  Arbitrary level permutations
belong to the approximate full group; scalar powers remain constant
translations on the tower interior.  No finite-rank or rank-one hypothesis
may be inferred from the existence of the tower.

### 7.3 Noisy XOR, hard Latin, and arbitrary bistochastic tables

The noisy-parity package is full support, proper-product, diagonally
invariant, root-transient, strictly exposed, and conditionally non-Monge.
The hard parity endpoint shows why unrestricted transport looks promising.
Orbit-full-group matching can realize arbitrary finite bistochastic tables
with the prescribed atom masses, whereas the tables of scalar powers of a
mixing `T` have only fixed-power tables and product as an escaping limit.
Section 4 gives an exact antidiagonal table outside that scalar closure.

### 7.4 Ordinary convergence, convexity, and Cesaro operations

All tail limits and the diagonal choice in (2.5) are ordinary subsequential
limits of individual separated graph rows.  Convexification in Theorem 1.1
is discharged by proving the selected extreme point lies back in
`K_infinity`.  No convex mixture is subsequently called a graph row.
Randomizing tower maps, distributing displacements among columns, or
diagonally averaging a noninvariant tower plan produces a convex/Cesaro
object and cannot replace the ordinary limit required by multiple mixing.

### 7.5 Negative times and collisions

All root formulas allow signed `g_i` and signed `q`.  In (2.5), after the
`m`th row is fixed, choose `|q_m|` larger than several times its total span;
then roles on the two sides of the split are far from one another and the
original within-block separations are unchanged.  The tower safe strip in
Lemma 3.1 has size `|q|` at the appropriate top or bottom.  No positivity
cone or arithmetic progression restriction is used.

### 7.6 Every finite order

The compact tail selection, root-cycle formula, split argument, and
noisy-parity stress hold for every fixed `r>=3`.  The `r=2` Bernoulli tower
model is used only to disprove a proposed universal tower-to-scalar-power
approximation lemma.  It is then embeddable as a coordinate face of any
higher transport construction.  No induction from threefold to higher
mixing is asserted.

---

## 8. Exact frontier

The strongest surviving statements are:

```text
lexicographic compactness
 => an actual exposed/extreme bad tail cluster;          (8.1)

fixed orbit-paired swaps
 => only root-translate maximality;                      (8.2)

large unselected orbit separation
 => independent proper blocks, hence product;           (8.3)

localized profitable swaps
 => point-dependent full-group cocycles;                (8.4)

tower approximation
 -/-> approximation by one scalar power, even on one
      fixed Bernoulli binary cost.                       (8.5)
```

A reopening would require a new theorem peculiar to bad off-diagonal
clusters which converts a **localized**, name-dependent exchange into an
ordinary sequence of pairwise-separated scalar-power rows while retaining
a fixed amount of the cost improvement.  Theorem 4.1 proves this compiler
for arbitrary tower transports is false.  Assuming it only for the
top-defect-selected swaps would already be the origin-sensitive
order-reduction assertion; neither lexicographic exposure nor tower
boundary control supplies it.

**Status.**  Completed compact maximizer, legal orbit-cycle, moving-power,
tower-boundary, modal-displacement, fixed-cost Bernoulli, noisy-parity,
tight-cocycle, signed-time, ordinary-limit, and all-order audits.  The only
fully legal exchange inequalities are integrated root-orbit comparisons
and do not force a Monge conditional kernel or a lower-order coefficient.
No unrestricted order descent is claimed.
