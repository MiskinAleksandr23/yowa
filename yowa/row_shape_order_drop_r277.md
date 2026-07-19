# R-277 — Row-shape descent, monomial auxiliary systems, and the fixed-observable boundary

## 0. Outcome

Put `r=s+1>=3` and suppose that `r` is a least failed order.  After
normalizing the anchor time to zero, write the bad rows as

```text
0,p_1(m),...,p_s(m).
```

R-272 forms the conditional square

```text
zeta(d(y_i^1,y_i^2)_(i<=s))
  =int kappa_x(dy^1)kappa_x(dy^2)dmu(x),              (0.1)
```

which is a nonproduct proper-product order-`s` joining of
`(X^2,mu^2,T times T)`.  Its physical role pairs occur at the exponent
table

```text
P_(a,i)=p_i(m_a),             a=1,2, 1<=i<=s.         (0.2)
```

One product-power row would instead require, after harmless fixed role
pre-shifts,

```text
P_(a,i)=b_a+d_(a,i)+c_a n_i.                          (0.3)
```

For `T times T`, `c_1=c_2=1` and `d_(a,i)=0`.  This note audits all of the
suggested elementary ways of changing (0.2) into (0.3).

There are two positive inheritance theorems.

1. If `T` is mixing of order `s`, then every finite product of nonzero
   powers of `T` is mixing of order `s`.
2. More generally, every countable weighted coordinate permutation of
   copies of `T` is mixing of order `s` provided that the total `T`-power
   around each finite coordinate cycle is nonzero.  Infinite coordinate
   cycles are conjugate to Bernoulli shifts, and finite cycles reduce to
   products of powers after taking one fixed power.

Thus these auxiliary systems would be legitimate if they realized
`zeta`.  They do not manufacture the required row shape.  On a finite
coordinate cycle their exponent tables are affine after passing to fixed
time residues.  On an infinite cycle, separated powers read independent
alphabet coordinates.  Factors inherit order-`s` mixing and do not alter
this conclusion.

There is an exact arithmetic stress.  A separated row sequence can be
chosen superlacunary so that no two late distinct row shapes are affinely
congruent, even after arbitrary fixed nonzero scalings and fixed role
pre-shifts.  Moreover no bounded-depth sum-grid, parallelepiped, or
bounded-multiplicity regrouping creates such a congruence: bounded integer
relations are excluded by dissociation.  Integer linear dependence in
fixed dimension reappears only with coefficients tending to infinity.
Those coefficients require a growing number of axes or moving role
observables.

The fixed-observable loss is real.  There is one fixed standard
all-orders-mixing product transformation with a moving sign `G_m` having
the same prescribed nonzero noisy-parity coefficient on the `m`-th
superlacunary row.  The `G_m` live in mutually orthogonal coordinate
layers; every fixed `L2` observable has vanishing projection onto the
escaping layer.  Hence a construction which packages the unbounded
integer relation by moving to a new coordinate at each scale proves
nothing about the one fixed observable of the conjecture.

Regenerative inducing has an equally sharp dichotomy.  Deterministic
return gaps give only an affine rescaling.  For every nondegenerate iid
return law, the largest atom of an `n`-step roof sum tends to zero, so an
exact bridge selector realizing an arbitrary escaping physical row has
vanishing mass.  Arbitrary inducing cannot replace this scheme because
mixing, even twofold mixing, is not inherited in either direction (R-251).

The surviving gap is consequently narrower than the abstract conditional
square: one needs a nonlinear, origin-sensitive operation which keeps the
same fixed observables and the common anchor while changing the row shape.
Products of powers, fixed role shifts, coordinate permutations, bounded
sum grids, regenerative inducing, and escaping-coordinate coding do not
provide it.

All limits and all times below are ordinary and signed.

---

## 1. Exact common-shift ledger

Let

```text
S=T^(c_1) times ... times T^(c_N),       c_a in Z\{0},
```

on `(X^N,mu^N)`.  Allow the `i`-th fixed role observable to read a fixed
pre-shift in each component:

```text
Phi_i(z)=product_(a=1)^N G_(a,i)(T^(d_(a,i))z_a).     (1.1)
```

Then

```text
Phi_i(S^(n_i)z)
 =product_a G_(a,i)(T^(d_(a,i)+c_a n_i)z_a).         (1.2)
```

Thus a literal recoding of replica `a` from the physical table has to
satisfy (0.3).  Subtracting a fixed reference role `i_*` removes `b_a`:

```text
p_i(m_a)-p_(i_*)(m_a)
 =delta_(a,i)+c_a(n_i-n_(i_*)),                       (1.3)
delta_(a,i)=d_(a,i)-d_(a,i_*).
```

For two replicas, elimination of the common row parameter gives the
necessary equations

```text
c_2[p_i(m_1)-p_(i_*)(m_1)-delta_(1,i)]
 =c_1[p_i(m_2)-p_(i_*)(m_2)-delta_(2,i)]              (1.4)
```

for every `i`.  R-272's desired `T times T` realization is the special
case `c_1=c_2=1`, `delta=0`.

Equation (1.4) is not a cosmetic choice of coordinates.  It is the
homomorphism law for powers of one fixed automorphism.  Allowing the
numbers `c_a` or `delta_(a,i)` to change with the graph stage changes the
auxiliary transformation or the role observables and cannot be submitted
to order-`s` mixing.

### Theorem 1.1 (products of powers preserve a fixed mixing order)

If `T` is mixing of order `s` and all `c_a` are nonzero, then `S` is
mixing of order `s`.

#### Proof

For rectangle functions `F_i(z)=product_a f_(i,a)(z_a)`,

```text
int product_i F_i(S^(n_i)z)dmu^N
 =product_a int product_i f_(i,a)(T^(c_a n_i)x)dmu(x). (1.5)
```

If `min_(i!=j)|n_i-n_j|->infinity`, then for every fixed `a`,

```text
min_(i!=j)|c_a n_i-c_a n_j|->infinity.
```

Order-`s` mixing of `T` makes each factor in (1.5) tend to the product of
its means.  Finite linear combinations prove the assertion on the
rectangle algebra.  For arbitrary bounded functions, approximate in `L1`
by that algebra; invariance and telescoping bound the correlation error
uniformly in the signed time tuple.  Indicator approximation gives the
set formulation.  QED.

This proves the inheritance direction needed by the proposed order drop.
It supplies no reason for (1.4).

---

## 2. Weighted coordinate permutations do not enlarge the mechanism

Let `I` be countable, let `sigma` be a permutation of `I`, and let
`d:I->Z`.  On `(X^I,mu^I)` define

```text
(Sy)_j=T^(d_j)y_(sigma(j)).                            (2.1)
```

This includes finite products of powers, finite coordinate rotations,
and bilateral coordinate shifts decorated by arbitrary powers of `T`.

### Theorem 2.1 (complete orbit decomposition)

Assume that `T` is mixing of order `s`.  For each finite cycle `C` of
`sigma`, put

```text
D_C=sum_(j in C)d_j.                                  (2.2)
```

Then `S` is mixing of order `s` if `D_C!=0` for every finite cycle.  If
`mu` is nontrivial and some `D_C=0`, `S` is not mixing.

#### Proof

On an infinite orbit, enumerate `j_n` so that
`sigma(j_n)=j_(n+1)`.  Choose integers `q_n` recursively by

```text
q_(n+1)=q_n+d_(j_n).
```

The coordinatewise isomorphism

```text
z_n=T^(q_n)y_(j_n)                                    (2.3)
```

conjugates (2.1) on this orbit to the bilateral coordinate shift
`z_n |-> z_(n+1)`.  It is a Bernoulli shift with alphabet `(X,mu)` and
therefore mixes of all orders.

On a finite cycle `C` of length `L_C`, the power `S^(L_C)` acts on every
coordinate in the cycle by `T^(D_C)`.  Let `L` be a common multiple of the
lengths of the finitely many cycles used by a cylinder test.  On those
coordinates, `S^L` is a finite product of nonzero powers of `T`, so
Theorem 1.1 makes it mixing of order `s`.

For a row of `S`-times, pass to one of finitely many subsequences on which
every labeled time has a fixed residue modulo `L`.  Write
`n_i=Lq_i+r_i`.  Pairwise separation of the `n_i` implies pairwise
separation of the `q_i`, and

```text
S^(n_i)=S^(r_i)(S^L)^(q_i).                            (2.4)
```

The fixed residue powers merely change the fixed test functions.  Thus
`S^L` mixing of order `s` proves the desired limit for every finite
cylinder.  Approximation first in finitely many coordinate orbits and then
inside each orbit proves it on the countable product.

If `D_C=0`, then `S^(L_C)` is the identity on the nontrivial cycle
sigma-algebra.  A nonconstant set in that algebra has a nondecaying
two-point correlation along multiples of `L_C`.  QED.

### Corollary 2.2 (finite-cycle exponent shape)

On a finite coordinate cycle, after passing to fixed residues modulo its
length, every exponent read from one source coordinate has the form

```text
D_C q_i+e_(a,i),                                      (2.5)
```

where `e_(a,i)` is fixed.  Hence two physical replica rows carried by
finite coordinate cycles must satisfy (1.4), with fixed slopes and fixed
role pre-shifts.

On an infinite coordinate orbit, two distinct source alphabet coordinates
are independent under `mu^I`.  A fixed cylinder read at separated shift
times eventually uses disjoint alphabet coordinates and factors exactly.
General bounded observables follow by cylinder approximation.  Therefore
an infinite coordinate shift cannot store the common anchor of (0.1).

Every factor of a system in Theorem 2.1 is again mixing of order `s`.
Thus passing to a finite- or countable-coordinate factor does not create a
new inheritance loophole.  A nonlinear factor map capable of producing
(0.1) as an off-diagonal cluster would itself be the missing order-drop
proof, not a consequence of coordinate regrouping.

---

## 3. A separated row with no affine replica pair

Choose positive integers `(A_n)` so rapidly increasing that

```text
A_(n+1)>A_n^2+n sum_(j<=n)A_j                         (3.1)
```

for every `n`; for example, after enlarging the first terms one may take
`A_(n+1)=2^(A_n)`.  Define

```text
p_0(m)=0,
p_i(m)=A_(sm+i),                 1<=i<=s.              (3.2)
```

Every two entries of a row separate, and every nonzero entry escapes.
Put, with reference role `1`,

```text
w_i(m)=p_i(m)-p_1(m),            2<=i<=s.              (3.3)
```

In particular `w_2(m)>0` and

```text
w_2(m+1)/w_2(m)->infinity.                            (3.4)
```

### Proposition 3.1 (fixed-affine antichain)

Fix nonzero integers `c_1,c_2` and fixed integers
`delta_(a,i)`.  There do not exist sequences of distinct stage indices
`m_1(k),m_2(k)->infinity` satisfying (1.4) for all `i`.

#### Proof

Pass to a subsequence on which `m_2(k)>m_1(k)`.  The equation for role
`i=2` would give

```text
c_2[w_2(m_1(k))-delta_(1,2)]
 =c_1[w_2(m_2(k))-delta_(2,2)].                        (3.5)
```

After division by `w_2(m_1(k))`, the absolute value of the left side
tends to `|c_2|`, while by (3.4) the absolute value of the right side tends
to infinity.  This is impossible.  The case with the reverse ordering is
symmetric.  QED.

For `s=2`, (3.5) already uses the only nonreference role.  Thus the stress
applies to the threefold-to-twofold order drop, not only to higher orders.
It allows arbitrary fixed powers, signs of powers, component translations,
and role pre-shifts.  In particular it rules out the exact equality (6.3)
of R-272 for every pair of late distinct replicas.

This is a purely arithmetic stress on a proposed universal row-shape
lemma.  It does not assert that the rows (3.2) are bad for a fixed
transformation.

---

## 4. Bounded sum grids and parallelepipeds remain noncongruent

The first nonreference differences

```text
B_m=w_2(m)=A_(sm+2)-A_(sm+1)                         (4.1)
```

are eventually dissociated with every prescribed coefficient bound.

### Lemma 4.1 (bounded dissociation)

For every `K>=1` and `D in Z`, there is `M` such that the following holds.
If `gamma_m in Z`, `|gamma_m|<=K`, have finite support in `m>=M` and

```text
sum_m gamma_m B_m=D,                                  (4.2)
```

then every `gamma_m=0` and `D=0`.

#### Proof

By (3.1), after increasing `M`,

```text
B_l>K sum_(M<=m<l)B_m+|D|                             (4.3)
```

for every `l>M`.  If (4.2) has a largest nonzero index `l`, the term
`|gamma_l|B_l>=B_l` is strictly larger than the sum of the absolute values
of all earlier terms plus `|D|`, a contradiction.  Repeating downward
leaves no nonzero coefficient and then forces `D=0`.  QED.

A bounded-depth additive sum-grid line has, after rebasing, a shape of the
form

```text
sum_m alpha_m w_i(m)+e_i,                              (4.4)
```

where the number and multiplicity of active axes are bounded.  Fixed
parastrophes, signs, fixed powers, and a bounded number of repeated roles
only change the common coefficient bound.  If two such synthetic lines
were affinely congruent with fixed slopes, their role-`2` equation would
be (4.2).  Lemma 4.1 says that their scaled coefficient patterns must be
literally identical.  In particular, two constructions supported on
disjoint conditional-replica axes cannot be congruent.

Identical coefficient patterns reuse the same physical stage axes.  In a
one-orbit graph model their corresponding cells collide; they are not two
conditionally independent copies over the anchor.  Thus bounded additive
parallelepipeds offer only the two alternatives already visible in R-237:

```text
distinct conditional replicas  => noncongruent row shapes;
congruent translated shapes     => moved/lost common anchor.          (4.5)
```

The finite-dimensional observation that sufficiently many integer row
vectors have an integer linear dependence does not contradict Lemma 4.1.
For the rows (3.2), the coefficients of every such dependence must escape
every fixed bound.  Implementing them needs an unbounded number of repeated
axes, an unbounded product coordinate, or role observables depending on the
stage.

---

## 5. A one-fixed-transformation stress for moving role observables

The unbounded-coefficient escape can be tested inside one fixed standard
mixing system.

Fix `0<|rho|<1`.  For every `m`, apply the row-adapted Markov construction
of R-203, Theorem 7.1, to the finite row

```text
0,p_1(m),...,p_s(m).
```

It gives a finite-state mixing Markov shift `(X_m,mu_m,T_m)` and a centered
sign `G_m` such that

```text
int product_(i=0)^s G_m o T_m^(p_i(m)) dmu_m=rho,     (5.1)
```

while every proper selected subfamily is iid fair.  Form the countable
product

```text
(X,mu,T)=product_m (X_m,mu_m,T_m).                    (5.2)
```

### Proposition 5.1 (escaping-layer stress)

The transformation in (5.2) is mixing of all orders.  The coordinate
signs, still denoted `G_m`, satisfy (5.1) in this one fixed system for the
pairwise-separated rows (3.2).  Nevertheless, for every fixed
`F in L2(mu)`,

```text
||E(F|X_m)-E F||_2 ->0.                               (5.3)
```

In particular no fixed `L2` observable retains a nonzero projection on
the moving row layer.

#### Proof

A cylinder involving finitely many layers lives in a finite product of
finite-state mixing Markov shifts, hence mixes of all orders by the
rectangle calculation in Theorem 1.1 (with the factors not necessarily
equal).  Cylinder approximation, uniform under time translates, proves
all-order mixing of the countable product.

Equation (5.1) and the proper-subfamily laws depend only on layer `m` and
therefore remain exact in (5.2).

For centered `F`, the functions `E(F|X_m)` belong to mutually orthogonal
one-coordinate subspaces.  Bessel's inequality gives

```text
sum_m ||E(F|X_m)||_2^2<=||F||_2^2.                    (5.4)
```

Hence their norms tend to zero.  Adding back the mean proves (5.3).  QED.

This is not a counterexample to multiple mixing: the observable `G_m`
changes with the row.  It is an exact one-fixed-`T` adversarial model for
any proposed step which replaces an unbounded row-dependent integer
relation by an escaping product coordinate and then treats the resulting
role function as fixed.  The same issue appears for a fixed linear
combination of layers: square summability forces its coefficient in the
`m`-th orthogonal layer to tend to zero.

The example also explains why standardness does not compactify the moving
coordinate.  A Loeb or ultraproduct observable can retain an internal
escaping coordinate, but it need not descend to a fixed observable on a
standard probability factor.  Equation (5.3) is the exact Hilbert-space
loss in the standard product.

---

## 6. Regenerative inducing: affine or vanishing bridge mass

The only inducing construction with a proved inheritance direction in
R-251 is the independent regenerative marker extension.  Its induced map
has the form

```text
S(x,L)=(T^(L_0)x, shift L),                            (6.1)
```

where `(L_j)` are iid positive integer gaps.  For `n>0`, the physical
time of `S^n` is

```text
Z_n=L_0+...+L_(n-1).                                  (6.2)
```

### Lemma 6.1 (roof-sum atom dichotomy)

If `L_0=c` almost surely, then `Z_n=cn` and the physical exponent table is
affine.  If `L_0` is nondegenerate, then

```text
sup_t P(Z_n=t)->0                                     (6.3)
```

as `n->infinity`.  Moreover, for arbitrary sequences `n_k>=0,t_k` with
`n_k+|t_k|->infinity`,

```text
P(Z_(n_k)=t_k)->0                                     (6.4)
```

unless a bounded subsequence is being tested at a bounded physical time.

#### Proof

Choose two distinct atoms `a,b` of the gap law with total mass
`theta>0`.  Conditional on which increments fall in `{a,b}`, on all other
increment values, and on their positions, the contribution of the selected
increments is a binomial sum with two distinct step values.  The number
`M_n` of selected increments is binomial `(n,theta)`.  The maximal atom of
a binomial `(M,p)` is `O(M^(-1/2))`.  Splitting according to
`M_n>=theta n/2` proves (6.3), with an exponentially small complementary
probability.  If `n_k` is bounded and `t_k->infinity`, (6.4) follows from
the tail of one of finitely many fixed convolution laws.  If `n_k` is
unbounded, use (6.3).  QED.

The same statement holds for negative signed times by using the backward
iid gaps.  Consequently an exact bridge event forcing one escaping
physical difference of an arbitrary target row has probability tending to
zero.  The intersection of all bridge equations has no larger mass, and
its contribution to a correlation of bounded observables is bounded by
that probability.  If the gap law is deterministic, one obtains only the
fixed affine scaling already excluded by Proposition 3.1.

This does not rule out a new Tauberian theorem recovering a correlation
from a random smoothing without selecting exact bridges.  R-251's
superlacunary spike calculation shows that no such inversion is valid for
arbitrary bounded correlation arrays, and ordinary mixing provides no
rate or regularity which would supply it here.

For an arbitrary measurable inducing set, the bridge atoms need not obey
Lemma 6.1, but the required inheritance premise is false: R-251 constructs
induced maps with finite cyclic factors inside every aperiodic system, and
constant-height towers whose base is mixing while the tower is not.
Therefore arbitrary inducing cannot be used as a lower-order auxiliary
system without a new hypothesis.

---

## 7. Why the conditional square still does not descend

The exact positive lower-order object remains (0.1), with

```text
int product_(i=1)^s G(y_i^1)G(y_i^2) dzeta=||q||_2^2>0. (7.1)
```

Theorem 1.1 proves that `T^(c_1) times T^(c_2)` has the required
order-`s` mixing for every fixed pair of nonzero powers.  Theorem 2.1
extends this to every weighted coordinate-permutation construction.
Proposition 3.1 shows that the physical conditional replicas need not fit
any of their power rows.  Lemma 4.1 shows that no bounded additive grid
repairs the exponent table.  Proposition 5.1 shows why moving the repair
to an escaping coordinate loses the fixed observable.  Lemma 6.1 shows
that regenerative time changes either remain affine or dilute exact row
selection to zero.

There is one useful distinction between an arithmetic and a dynamical
claim.  The superlacunary rows refute the universal arithmetic assertion

```text
every two physical replica rows admit a fixed common-shift recoding.
```

They do not refute a theorem saying that a **nonproduct off-diagonal
limit** forces an additional nonlinear cross-scale identity which then
creates a different lower-order witness.  No such identity is proved
here.  It would have to use the same fixed `G`, the common anchor, and
unboundedly many graph stages simultaneously; finite row arithmetic and
abstract conditional independence do not contain it.

## 8. Quantifier and circularity audit

1. Products of powers are used only after proving the correct inheritance
   direction in Theorem 1.1.  No property is reflected from an extension
   to its base.
2. Signed times are allowed.  Residue extraction in Theorem 2.1 uses one
   of finitely many subsequences and keeps the labeled role sets fixed.
3. The affine obstruction allows fixed negative powers and fixed role
   pre-shifts.  It does not claim to control stage-dependent shifts, which
   would make the observables move.
4. The superlacunary sequence is only an arithmetic/adversarial row.  It
   is not asserted to be a bad row for a fixed transformation.
5. Bounded dissociation controls only bounded-depth grids.  Unbounded
   integer relations are acknowledged, and Proposition 5.1 identifies
   the exact fixed-observable loss in packaging them by scale.
6. The product Markov stress uses one fixed transformation but moving
   observables.  It is not called a counterexample to the conjecture.
7. The induced bridge estimate is an ordinary pointwise probability
   limit, not a Cesaro or density-one statement.  It is applied only to
   exact bridge selectors.
8. No abstract proper-product joining is assumed to be off-diagonal.  The
   whole unresolved issue is precisely the provenance of (0.1).

## 9. Registry verdict

The strongest surviving positive lemma is the full order-`s` inheritance
theorem for weighted coordinate permutations, including all finite
products of nonzero powers.  It licenses a broad auxiliary-system order
drop if a common-shift representation is actually constructed.

The exact obstruction is row shape plus anchor provenance.  Arbitrary
separated rows can avoid every fixed affine recoding and every bounded
additive recoding.  Unbounded recodings either move the role observables,
move to an escaping coordinate, reuse/collide the same physical axes, or
condition on a bridge event of vanishing mass.  These statements are
strictly weaker than the conjecture: they block the listed elementary
descent mechanisms but do not exclude a new nonlinear identity peculiar
to nonproduct off-diagonal limits.

Reopen this family only with a construction which keeps all three data
simultaneously:

```text
same fixed observables + same common anchor + one fixed lower-order power row.
```
