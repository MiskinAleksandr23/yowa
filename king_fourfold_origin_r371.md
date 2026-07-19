# R-371 — King-style fourfold compression and the two-source origin barrier

## 0. Scope and outcome

Let `r>=5` be a least failed mixing order.  Normalize a bad row at role
zero and pass to a cluster

```text
lambda_m=(id,T^(n_1(m)),...,T^(n_s(m)))_*mu -> lambda,
s=r-1,
min_(0<=i<j<=s)|n_i(m)-n_j(m)| -> infinity,            (0.1)
```

where `n_0(m)=0`.  Every proper marginal of `lambda` is product.  This note
audits the finite joining operations behind order-four/PID diagrams, but
keeps the cyclic graph origin at every step.  The conclusions are exact.

1. There is a canonical **static** fourfold compression.  Take the forward
   conditional square over coordinate zero, group its `s` role-pairs into
   four nonempty blocks, and add independent padding.  This gives a
   nonproduct invariant fourfold self-joining `Xi` of one fixed Cartesian
   power `S` of `T`; every proper state marginal of `Xi` is product.
2. This is not an off-diagonal compression.  Minimality gives order-four
   mixing of `T`, hence of every independent product of nonzero powers of
   `T` and every factor of such a product.  Therefore every separated
   fourfold off-diagonal cluster of the resulting `S` is product, whereas
   `Xi` is not.
3. Relative products are discontinuous at the graph approximants in the
   exact direction needed here.  At every finite stage, any nonempty face
   of an invertible orbit graph determines the whole row, so its relative
   square consists of two identical rows.  The nontrivial conditional square
   of `lambda` appears only after taking two different graph scales.  Its
   exponent table is

   ```text
   E_(a,i)=n_i(m_a),                                   (0.2)
   ```

   and a product-power off-diagonal row would require additive rank one in
   every shared state slot.  Pairwise separation supplies no such shape
   recurrence.
4. Shape recurrence would still not suffice.  The physical replicas in
   (0.2) have one common orbit source.  A Cartesian power uses independent
   source coordinates.  Under the product source the proposed fourfold
   correlation factors into correlations containing at most four centered
   functions and tends to zero by the already known lower orders.  Under
   the common source it tends to the positive conditional-square norm.
   A fixed common-origin graph source is isomorphic to `T` and is itself
   order-four mixing; a moving graph source retains the coefficient but is
   not one fixed auxiliary system.
5. For `r=5` the conditional square already has exactly four role-pairs,
   and the complete two-by-four exponent table is displayed in Section 6.
   For `r=6` the five role-pairs group as `2+1+1+1`; Section 7 gives the
   four-track table.  Both calculations retain arbitrary signs and ordinary
   pairwise-separated limits.
6. The same dichotomy covers every finite diagram made from coordinate
   permutations/projections, independent products and padding, grouping,
   and relative independent products over coordinate faces.  Forward
   relative products introduce different row shapes; reverse relative
   products have no finite graph roots; multi-coordinate common faces
   require an additional affine shape match before they can even be drawn.
   Iterating these operations does not repair the first provenance loss.

Thus the strongest surviving result is a full static fourfold compression
plus a sharp no-go for its realization by products, factors, literal graph
extensions, or the canonical replica extension.  The narrower new input
which a King-style route would need is not another PID diagram: it is an
off-diagonal **cyclic recoupling identity** which either realizes a reverse
conditional product by one unweighted orbit graph, or replaces the moving
common-source graph by the fixed product source against the particular
four moving block tests.  The latter replacement is already the decisive
order-descent assertion for the chosen bad row, not a consequence of weak
convergence or order-four mixing.

All transformations below are invertible modulo null sets and all spaces
are standard.  No ordering or positivity of the integer times is used.

---

## 1. Least-order setup and a pure top response

By the usual centering expansion, there are bounded centered functions

```text
f_0,...,f_s in L-infinity(mu)                           (1.1)
```

for which, after passing to a subsequence if necessary,

```text
int f_0(x) product_(i=1)^s f_i(T^(n_i(m))x)dmu(x)
   -> c !=0.                                           (1.2)
```

Indeed every term in the centering expansion which omits at least one role
is evaluated by a proper marginal of `lambda`, hence agrees with its product
value.  Translating the row by `-n_0(m)` is a change of variable and changes
no pairwise difference, including for negative or interlaced tuples.

Disintegrate over coordinate zero:

```text
lambda(dx,dy)=mu(dx) kappa_x(dy),
y=(y_1,...,y_s).                                       (1.3)
```

For every proper `I subsetneq [s]`, proper-productness gives

```text
(pi_I)_*kappa_x=mu^I             for mu-a.e. x.        (1.4)
```

Put

```text
q(x)=int product_(i=1)^s f_i(y_i) dkappa_x(y).         (1.5)
```

Then `int f_0 q dmu=c`, so `q!=0`.  On the other hand the remote marginal
of `lambda` is `mu^s`, and hence

```text
int q dmu=product_(i=1)^s int f_i dmu=0.               (1.6)
```

The graph-stage remote product

```text
F_m(x)=product_(i=1)^s f_i(T^(n_i(m))x)                (1.7)
```

converges weakly in `L2(mu)` to `q`: test (0.1) against an arbitrary fixed
bounded function of coordinate zero, and then use density.  It need not
converge strongly.

---

## 2. The exact static fourfold compression

Take two conditionally independent remote coalitions over one anchor:

```text
zeta(dy^1,dy^2)
 =int kappa_x(dy^1)kappa_x(dy^2)dmu(x).                (2.1)
```

Regard `zeta` as a joining of the `s` role-pairs

```text
z_i=(y_i^1,y_i^2) in X^2.                              (2.2)
```

For complex functions use

```text
Phi_i(z_i)=f_i(y_i^1) conjugate(f_i(y_i^2)).           (2.3)
```

Equations (1.4)--(1.6) give

```text
(pi_I)_*zeta=(mu^2)^I             (I proper in [s]),   (2.4)
int product_(i=1)^s Phi_i dzeta=||q||_2^2>0.           (2.5)
```

In particular every `Phi_i` is centered under `mu^2`.  The joining `zeta`
is invariant for the rolewise action of `T times T`.

Partition the remote roles into four nonempty blocks

```text
[s]=B_0 disjoint_union B_1 disjoint_union B_2
                      disjoint_union B_3,              (2.6)
```

and set `K=max_j |B_j|`.  Inject each `B_j` into `K` slots.  Let

```text
Y=(X^2)^K,       nu=(mu^2)^K,
S=(T times T)^(times K).                               (2.7)
```

Sample the active role-pairs with law `zeta`, put the roles in their
assigned state slots, and fill every unused slot independently with law
`mu^2`, independently between states and of `zeta`.  Denote the resulting
law on `Y^4` by `Xi`.

### Theorem 2.1 (static fourfold compression)

`Xi` is an invariant fourfold self-joining of `(Y,nu,S)`.  Every proper
subcollection of its four state coordinates has product law, but `Xi` is
not product.  More precisely, for

```text
H_j(z)=product_(i in B_j) Phi_i(z_(slot_j(i)))         (2.8)
```

(with all fillers ignored),

```text
int_(Y^4) product_(j=0)^3 H_j(z_j)dXi=||q||_2^2,
int_Y H_j dnu=0.                                      (2.9)
```

#### Proof

The marginal of the active slots in one state is product by (2.4), because
each `B_j` is proper; padding makes the complete state marginal `nu`.  A
proper collection of states uses the roles in a union of at most three
blocks.  The fourth block is nonempty, so that union is a proper subset of
`[s]`.  Equation (2.4), together with independent fillers, makes the state
marginal the corresponding power of `nu`.

Invariance follows from invariance of `zeta` and of the independent
fillers.  Formula (2.9) is exactly (2.5).  The mean of `H_j` is zero because
under `nu` its active `Phi_i` variables are independent and centered.  Thus
the product joining gives zero while `Xi` gives the positive number in
(2.9).  QED.

This is the exact joining-level content that an order-four/PID diagram can
use.  It uses neither rank nor entropy.  It is also exactly where a PID
argument ceases to be a multiple-mixing argument: order-four mixing tests
only off-diagonal clusters, not all invariant fourfold joinings.

---

## 3. Product and factor closure rules out the desired provenance

Minimality of `r>=5` says that `T` is mixing of order four.  The following
standard closure statement includes fixed nonzero powers and nonlinear
factors.

### Lemma 3.1 (order-four product/factor closure)

Let `S_0` be a finite or countable independent product of nonzero powers of
`T` and of systems mixing of order four.  Every measurable equivariant
factor of `S_0` is mixing of order four.

#### Proof

A nonzero power `T^a` is order-four mixing because multiplication of all
integer gaps by `a` preserves their escape.  For a finite product, a
fourfold correlation of rectangular tensors factors coordinatewise and
has the product limit.  Finite tensor sums are dense, and replacing one
bounded test by an `L2` approximation changes the correlation by at most
its `L2` error times the fixed sup norms of the other three tests.  This
bound is uniform in all signed times.  Countable products reduce to finite
cylinders by the same uniform approximation.  Factor tests are pulled back
to the product.  QED.

The system `S` in (2.7) is therefore order-four mixing.  For every fixed
bounded `G_0,...,G_3` and every integer row with

```text
min_(j!=j')|t_j(k)-t_(j')(k)| -> infinity,             (3.1)
```

one has

```text
int_Y product_(j=0)^3 G_j(S^(t_j(k))z)dnu(z)
 ->product_j int_Y G_jdnu.                             (3.2)
```

Consequently `Xi` cannot be a cluster of such off-diagonal laws.  The same
conclusion holds after arbitrary nonlinear factor coding, independent iid
randomization, finite/countable independent products, or replacement of
the coordinates by fixed nonzero powers of `T`.

There is also a useful direct calculation for the particular tests (2.8).
Allow each active role in `H_j` a fixed coordinate offset.  Under `nu`, the
correlation factors over the `K` slots and the two replica tracks.  Each
nonempty factor is a correlation of at most four centered `f_i`'s at times
`t_j(k)` plus fixed offsets.  Its times remain pairwise separated, so a
known mixing order at most four makes the factor tend to the product of
its means, which is zero.  Hence

```text
int_Y product_j H_j o S^(t_j(k)) dnu ->0.              (3.3)
```

This exposes the loss: the common-anchor value `||q||_2^2` in (2.9) is
split into independent source tracks by the Cartesian product measure.

---

## 4. Relative products do not commute with the graph limit

The obstruction is already exact at one finite graph row.  Let

```text
Gamma_m=(Phi_m)_*mu,
Phi_m(x)=(T^(n_0(m))x,...,T^(n_s(m))x).                (4.1)
```

For every nonempty coordinate set `A subset [0,s]`, the projection
`pi_A o Phi_m` determines `x` modulo null sets: any coordinate `i in A`
has inverse `T^(-n_i(m))`.  Thus the conditional law of the entire row
given its `A`-face is a Dirac mass.

### Lemma 4.1 (finite graph relative-square collapse)

For every nonempty `A`, the relatively independent square

```text
Gamma_m tensor_(pi_A Gamma_m) Gamma_m                  (4.2)
```

is supported on equality of the two complete graph rows.  In particular,
even when `Gamma_m->lambda`, (4.2) need not converge to the relatively
independent square of `lambda` over its `A`-marginal.

#### Proof

Disintegrating `Gamma_m` over `pi_A Gamma_m`, the fiber measure is the
Dirac mass at the unique full graph row compatible with the face.  The
product of that Dirac mass with itself is supported on the diagonal.  Weak
convergence of the barycentric laws does not imply convergence of their
conditional kernels, so the last statement is a warning with an explicit
finite-stage calculation, not an appeal to pathology.  QED.

For `A={0}`, the nontrivial forward square (2.1) can nevertheless be
recovered by using **two different scales**.  Since `F_m` in (1.7)
converges weakly to `q`, first let `b` tend to infinity with `a` fixed and
then let `a` tend to infinity:

```text
int F_a conjugate(F_b)dmu -> int F_a conjugate(q)dmu
                           ->||q||_2^2.                (4.3)
```

A diagonal choice gives indices `a_k,b_k` for which all sites

```text
n_i(a_k), n_i(b_k),       1<=i<=s,                    (4.4)

```

are pairwise separated and the complete laws converge to (2.1).  At each
choice one first fixes the earlier finite row and then chooses the later
row outside a prescribed finite neighborhood; (0.1) guarantees this.  No
limits are exchanged.  For completeness, on a product test `G(y^1)H(y^2)`
the first limit is

```text
int G(T^(n_i(a))x)_i H(T^(n_i(b))x)_i dmu
 ->int G(T^(n_i(a))x)_i [int H(y)dkappa_x(y)]dmu(x),   (4.4a)
```

because the bracketed first factor is fixed while `b` varies.  Sending
`a` to infinity gives

```text
int [int G(y)dkappa_x(y)][int H(y)dkappa_x(y)]dmu(x),  (4.4b)
```

the rectangle moment of (2.1).  Diagonalize over a countable determining
rectangle algebra while imposing the finite separation constraints.  This
proves the asserted complete-law convergence without a simultaneous-limit
assumption.

For a common face containing two roles, two different graph rows can be
made to share that face only if, after a common translation, their internal
face differences agree.  For roles `i,j` this requires

```text
n_i(a)-n_j(a)=n_i(b)-n_j(b).                           (4.5)
```

There is no such requirement in pairwise separation.  Thus a singleton
anchor is the only face for which the forward construction is universally
available.

In the reverse orientation the finite graph obstruction is stronger.  If
the remote coalition is fixed, any one of its coordinates determines the
anchor.  Hence two conditionally independent anchors over a finite remote
graph are identical, not independent samples from the reverse kernel of
`lambda`.  Producing the reverse conditional square after the limit would
require a new unweighted root-realization theorem.  This is the precise
orientation gap; a polar or Markov-operator identity does not change the
underlying graph fibers.

---

## 5. The exponent and source ledgers for forward replicas

For `N` forward replicas supplied by different scales, the rolewise
exponent matrix is

```text
E_(a,i)(k)=n_i(m_a(k)),
1<=a<=N, 1<=i<=s.                                    (5.1)
```

After grouping roles into four states, inject each block into `K` state
slots.  Suppose one tries to represent the physical common-source cells by
four powers of the fixed product action in (2.7), allowing fixed offsets in
each observable.  If role `i in B_j` occupies slot `ell`, the necessary
literal equation is

```text
n_i(m_a(k))
 =beta_(ell,a)(k)+t_j(k)+delta_(j,ell,a),              (5.2)
```

where `delta` is fixed, `beta` is the orbit offset of the source coordinate,
and the four `t_j(k)` are the state times.  Coordinate permutations have
only finitely many possibilities and may be stabilized before writing
(5.2).

For two states `j,j'` active in the same slot, subtracting (5.2) first
between the states and then between replicas `a,a'` gives

```text
[n_i(m_a)-n_(i')(m_a)]-[n_i(m_(a'))-n_(i')(m_(a'))]
 =[delta_(j,ell,a)-delta_(j',ell,a)]
  -[delta_(j,ell,a')-delta_(j',ell,a')].               (5.3)
```

The right side is fixed.  Thus each shared slot requires a fixed affine
recurrence of the row shapes in `Z^s/Z(1,...,1)`.  Separation does not imply
(5.3).

Even if (5.3) happens, (5.2) describes a **graph source**

```text
rho_k=Law_mu((T^(beta_(ell,a)(k))x)_(ell,a)),          (5.4)
```

not the product source `nu`.  Full separation of the replica cells forces
the relevant differences between the `beta_(ell,a)(k)` to escape.  Hence a
literal graph source retaining one common `x` must move with `k`.  Replacing
`rho_k` by `nu` is exactly the source-splitting step which changes (4.3)
from `||q||_2^2` to (3.3), namely zero.

A fixed literal orbit graph does not help.  Its coordinate offsets are
fixed, its diagonal action is isomorphic to `T`, and it is therefore
order-four mixing.  Moreover fixed replica-coordinate gaps are incompatible
with the full separation in (4.4).  This yields the exact trichotomy

```text
fixed product source       -> independent tracks and coefficient 0;
fixed common-origin graph  -> fixed gaps and order-four mixing;
moving common-origin graph -> retains ||q||_2^2 but is not one system.
                                                               (5.5)
```

The formulas are algebraic and use no ordering of the `n_i`.  They remain
valid with arbitrary negative entries and after any common translation.

---

## 6. The complete `r=5` table

Here `s=4`, so the forward conditional square is already a fourfold
self-joining of `T times T`, with no block padding.  The two physical rows
selected in (4.3) give the exponent table

```text
                 state 1       state 2       state 3       state 4
track 1          n_1(a_k)      n_2(a_k)      n_3(a_k)      n_4(a_k)
track 2          n_1(b_k)      n_2(b_k)      n_3(b_k)      n_4(b_k).
                                                               (6.1)
```

The common-source correlation tends to the nonzero value

```text
int_X product_(i=1)^4
  f_i(T^(n_i(a_k))x) conjugate(f_i(T^(n_i(b_k))x))dmu
 ->||q||_2^2.                                         (6.2)
```

For (6.1) to be four powers of `T times T` from a literal graph source,
fixed observable offsets would force, for every `i,j`,

```text
[n_i(b_k)-n_i(a_k)]-[n_j(b_k)-n_j(a_k)]=c_(ij)        (6.3)
```

with `c_(ij)` independent of `k`.  This is exactly (5.3).  Without fixed
offsets all constants are zero, and the two row shapes must differ by a
common diagonal translation.

If the source is instead `mu^2`, the same four state observables give

```text
int_(X^2) product_(i=1)^4
 [f_i(T^(t_i(k))x_1) conjugate(f_i(T^(t_i(k))x_2))]
 dmu(x_1)dmu(x_2)

 = [int_X product_i f_i(T^(t_i(k))x)dmu(x)]
   conjugate([int_X product_i f_i(T^(t_i(k))x)dmu(x)])
 ->0,                                                 (6.4)
```

because `T` is order-four mixing and all `f_i` are centered.  Fixed
coordinate offsets only replace `t_i(k)` by `t_i(k)+O(1)` and do not alter
the conclusion.  Thus (6.3) cannot bridge the source mismatch.

Notice that (6.2) is one eight-site common-source correlation, whereas
(6.4) is the product of two four-site correlations.  Calling both arrays
"two copies of the row" suppresses the decisive probability-space
difference.

---

## 7. The complete `r=6` table

Now `s=5`.  Use the block partition

```text
B_0={1,2},       B_1={3},       B_2={4},       B_3={5}, (7.1)
```

and two state slots.  With the singleton blocks placed in slot one, the
active exponent table is

```text
                         state 0   state 1   state 2   state 3
slot 1, replica a_k      n_1(a_k)  n_3(a_k)  n_4(a_k)  n_5(a_k)
slot 2, replica a_k      n_2(a_k)      *         *         *
slot 1, replica b_k      n_1(b_k)  n_3(b_k)  n_4(b_k)  n_5(b_k)
slot 2, replica b_k      n_2(b_k)      *         *         * .       (7.2)
```

Stars are independent padding coordinates ignored by the observables.  The
four static block tests are

```text
H_0=Phi_1 Phi_2,       H_1=Phi_3,
H_2=Phi_4,             H_3=Phi_5,                     (7.3)
```

and their integral under `Xi` is `||q||_2^2`.

For a literal common-origin product-power drawing, slot one would require

```text
[n_i(b_k)-n_i(a_k)]-[n_j(b_k)-n_j(a_k)]=c_(ij),
i,j in {1,3,4,5}.                                    (7.4)
```

Slot two contains no cross-state equation because the other entries are
padding.  Under the genuine product source, however, the correlation
factorizes over the four displayed coordinate tracks.  The slot-two track
contains only the centered function `f_2`, so its factor is exactly zero.
Thus the proposed fourfold product-power correlation is zero at every
stage, not merely in the limit.

If the singleton roles are distributed between both slots, the product
source still factors trackwise.  Each nonempty track contains functions
from at most four states, all centered; its correlation tends to zero by a
mixing order at most four.  Hence changing the padding layout or a fixed
slot permutation does not help.  The same argument works for every
`r>6`: every track in a four-state Cartesian power sees at most four state
times, while the common-anchor interaction couples the tracks only through
the moving graph source.

---

## 8. Audit of the finite King-style operations

Consider finite diagrams generated by the following standard measure
operations:

```text
coordinate permutation and projection;
independent product and independent padding;
relative independent product over a coordinate face;
grouping several coordinates into one state;
passing to a fixed product action or an equivariant factor of it.       (8.1)
```

These are the operations needed for the usual static order-four/PID
compression.  Their graph-origin audit is exhaustive within (8.1).

### No relative product

Projection of a bad `r`-row to four individual roles is product, since
`4<r`.  To retain the top witness, some state must contain at least two
roles.  Under one fixed state time their internal offset is fixed; in the
physical row it tends to infinity.  One may put the offset into a moving
observable or a moving graph state, but neither gives a fixed off-diagonal
fourfold test.

### First relative product in the forward direction

At one graph stage Lemma 4.1 gives identical replicas.  Nontrivial
conditional independence is obtained only by different scales, producing
the matrix (5.1).  A multi-coordinate common face first requires (4.5); a
singleton face produces (5.1) without that preliminary restriction.  Any
later grouping into four fixed product states then meets both (5.3) and the
source trichotomy (5.5).

### First relative product in the reverse direction

At every finite graph stage the conditioning coalition determines the
root, so there are no two distinct conditional roots.  The reverse square
of the limiting joining is a valid invariant joining, but has no unweighted
graph realization supplied by (0.1).  Projection, padding, or a second
relative product cannot retroactively create the missing first pair of
roots.

### Iterated relative products

Once a forward product has introduced different row scales, further
forward products append more rows to (5.1) and increase the rank-one
requirements.  Once a reverse product has been used, its first missing root
realization remains a factor of the larger diagram.  Thus a finite
iteration does not evade the first provenance loss.  Coordinate
identifications which make two physical sites coincide violate the required
pairwise separation; averaging over identifications gives a Cesaro or
randomized statement rather than the ordinary off-diagonal law.

### Fixed replica suspensions

The bilateral conditional-iid replica extension over the anchor stores all
rows in one standard system, but separated auxiliary times move every
finite label set to disjoint labels.  Conditional independence then reduces
its order-`k` correlations exactly to those of `T`, so it inherits order
four.  Role-dependent label speeds would collide the desired pieces, but
they do not preserve the conditional-iid row measure unless all role
permutations agree; common motion cannot collide at separated times.  This
is the fixed-system version of (5.5).

### The limiting joining as base

The diagonal system `(X^r,lambda,T^(times r))` is invariant, but its mixing
does not follow from proper product marginals.  Even if a particular static
joining system is mixing, its same-time block dependence need not survive
at separated diagonal times; the noisy-parity stress in Section 9 is
Bernoulli as a joining system.  A compact or other dependent extension is
therefore useful only after two new facts are proved: its mixing and a fixed
separated fourfold transfer identity.  If it is merely mixing, a fourfold
defect in that extension does not contradict the already known order-four
mixing of `T`.  If it is a product/factor for which order four is inherited,
Lemma 3.1 rules the defect out.

This classification deliberately does not assert that every imaginable
dependent extension is in (8.1).  Rather, it closes the precise finite
joining operations used by the proposed King-style compression.  A new
dependent skew or compact construction would have to prove its own mixing,
its fixed correlation identity, and a mechanism returning the defect to
`T`; those are substantive new ingredients.

---

## 9. Static and cyclic stress tests

### 9.1 Noisy parity: the static fourfold diagram can be fully soft

On signs `a,y_1,...,y_s in {+1,-1}`, let

```text
lambda_rho(a,y)
 =2^(-(s+1))[1+rho a product_(i=1)^s y_i],
0<|rho|<1.                                             (9.1)
```

Every proper marginal is uniform product, while the top moment is `rho`.
The conditional kernel is

```text
kappa_a(y)=2^(-s)[1+rho a product_i y_i].              (9.2)
```

Its forward square, after deleting `a`, is

```text
zeta_rho(y,z)=2^(-2s)[1+rho^2 product_i(y_i z_i)].     (9.3)
```

Thus every proper family of role-pairs is product and

```text
E_(zeta_rho) product_i(y_i z_i)=rho^2.                 (9.4)
```

For `s=4`, this is exactly the nonproduct static fourfold joining in
Section 6; for `s=5`, group it as in Section 7.  Take independent copies of
(9.1) at every integer time.  The resulting diagonal joining action is a
Bernoulli shift and hence mixing of all orders, while (9.4) remains a
same-time identity.  At separated times it disappears.  This proves that
even mixing of the static joining action does not turn its four blocks into
an off-diagonal defect.

The model is a stress for the joining operation, not a cyclic cluster of
one marginal Bernoulli shift.  Claiming the latter would contradict that
shift's all-orders mixing.

### 9.2 Superlacunary graph rows: origin and separation do not force shape

Choose distinct nonzero integers `c_1,...,c_s` and positive integers `M_m`
so rapidly increasing that

```text
M_(m+1)>10(max_i|c_i|)M_m,
n_i(m)=c_i M_m.                                       (9.5)
```

The normalized rows are pairwise separated; the `c_i` may have arbitrary
signs.  Sites from finitely many different rows can also be required
pairwise separated by taking successive indices.  For `a<b`,

```text
[n_i(b)-n_i(a)]-[n_j(b)-n_j(a)]
 =(c_i-c_j)(M_b-M_a),                                 (9.6)
```

which cannot be a fixed constant along an escaping family.  Hence (5.3),
(6.3), and (7.4) all fail.

Use these rows in one two-sided Bernoulli shift.  They are literal
one-generator off-diagonal graphs with every required separation property,
but their finite laws are product and have no top defect.  This shows that
cyclic origin plus pairwise separation alone has no hidden affine-rank-one
consequence.  It does not rule out a new theorem saying that a persistent
top defect forces such a consequence; that would be an additional
origin-sensitive result, not a combinatorial fact about separated rows.

The two stresses are complementary.  Noisy parity supplies the complete
static top interaction without cyclic provenance; the Bernoulli graph rows
supply exact cyclic provenance without the top interaction.  Combining
their conclusions as though one model had both packages would be invalid.

---

## 10. The exact remaining identity and its strength

The arithmetic part of a possible reopening can be stated sharply.  For
`r=5`, a two-replica product-power drawing with fixed local offsets requires
a subsequence and constants `c_i` such that

```text
n_i(b_k)-n_i(a_k)=D_k+c_i,       i=1,2,3,4.            (10.1)
```

For a general four-block layout, the analogous equality is required only
among roles sharing each state slot, as in (5.3).  Proving that every bad
row has such recurrent quotient shapes would be a concrete new lemma
strictly weaker than the desired conclusion: Section 6 shows that (10.1)
alone does not split the common source.

After (10.1), the exact remaining source assertion for the chosen fixed
block tests is

```text
int product_j H_j o S^(t_j(k)) d(rho_k-nu) ->0,        (10.2)
```

where `rho_k` is the moving common-origin graph in (5.4), `nu` is the fixed
product source, and the `t_j(k)` are pairwise separated.  Weak convergence
`rho_k->nu` tests fixed functions, whereas the function in (10.2) moves.
For the top detector, the `rho_k` integral tends to `||q||_2^2` and the
`nu` integral tends to zero.  Thus proving (10.2) rules out the least bad
row; it is the theorem-strength cyclic recoupling step, not a technical
compactness lemma.

The alternative reverse-oriented identity is equally explicit: realize
the reverse conditional square (or a four-root reverse relative product)
of `lambda` as an ordinary unweighted off-diagonal cluster of `T`.  At the
finite graphs the roots are identical by Lemma 4.1, so such a realization
would be genuinely new.  Twofold mixing would already make a nonproduct
reverse square impossible.  Naming the reverse joining or its Markov
operator does not prove the graph realization.

Accordingly the approach-family registry is:

```text
mechanism:
  conditional square -> four role blocks -> fixed Cartesian state;

strongest proved lemma:
  Theorem 2.1, a nonproduct proper-product invariant fourfold
  self-joining, plus Lemmas 3.1 and 4.1 and the exact tables (6.1),(7.2);

exact unresolved step:
  a cyclic recoupling (10.2), or an unweighted reverse-root realization;

strength:
  quotient-shape recurrence (10.1) is weaker but insufficient;
  cyclic recoupling is equivalent to excluding the selected least-order
  failure through this route; a generic dependent mixing compiler without
  return to T is stronger/different and gives no contradiction;

tested examples:
  r=5 and r=6 exponent tables, soft noisy parity, iid-in-time parity,
  superlacunary signed Bernoulli graph rows, fixed literal graph sources,
  product sources, and the conditional-iid replica suspension;

unanswered adversarial objection:
  a persistent top defect might impose a new recurrence or compatibility
  on quotient row shapes which is absent for ordinary Bernoulli graphs.
  No such implication is proved here; even if it held, source splitting
  (10.2) would still be required.
```

---

## 11. Quantifier and circularity audit

1. Normalization subtracts one entry of each row and retains every signed
   pairwise difference.  No time is assumed positive.
2. The conditional-square diagonalization first fixes old rows and tests,
   then chooses a new row outside a finite forbidden neighborhood.  It gives
   ordinary convergence along one sequence, not a Cesaro or density-one
   statement.
3. The four auxiliary times in every claimed off-diagonal representation
   are required to be pairwise separated.  Fixed coordinate offsets do not
   change this property.
4. Theorem 2.1 is expressly a static invariant joining theorem.  It is not
   labeled an off-diagonal cluster, and no PID assumption is made.
5. Product/factor closure uses order four already available from minimality;
   it does not assume all-orders mixing.
6. Weak convergence of graph sources is never applied to a moving test.
   Equation (10.2) records exactly that prohibited exchange.
7. Relative products of the limiting joining are not silently passed
   through the finite graph sequence.  Lemma 4.1 computes the finite
   disintegrations and shows the discontinuity.
8. The `r=5` and `r=6` product-source correlations are written entirely in
   terms of fixed state observables.  Their factorization is over genuinely
   independent Cartesian coordinates, not over coordinates of `lambda`.
9. The noisy-parity and Bernoulli graph stresses are not merged into a
   purported counterexample.  Each tests a different intermediate claim.
10. A merely mixing dependent extension with a fourfold defect is not used
    as a contradiction to minimality for `T`; a factor/product provenance
    or a return identity would still be necessary.

The King-style route is therefore blocked at a precisely origin-sensitive
identity, after a complete static fourfold compression and explicit finite
graph audit.  No order descent is claimed.
