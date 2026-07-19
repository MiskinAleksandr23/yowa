# R-116: minimal failed order versus a fixed threefold off-diagonal

## 0. Outcome

Let `r>=4` be a least failed order and let `lambda` be a bad `r`-fold
off-diagonal cluster.  Grouping the roles into three nonempty blocks does
give a nonproduct pairwise-independent joining of three Cartesian powers.
It does **not** give a threefold off-diagonal cluster of one fixed Cartesian
power.  There are two exact ways to see the loss of provenance.

* If the internal offsets of a block are kept in its observable, that
  observable depends on the row index `m`.
* If those offsets are made literal state coordinates so that the block
  observable is fixed, the state is distributed according to an
  `m`-dependent graph measure.  Although each internal block graph tends
  weakly to product, its test is moving at the other two block times, and
  weak convergence cannot be used.

For `r=4` this is visible in one line: with times `0,a_m,b_m,c_m`,

```text
nu_m=(Id,T^(a_m))_*mu,
C_m=integral_(X^2) F (G o (T x T)^(b_m))
                       (H o (T x T)^(c_m)) dnu_m,       (0.1)
```

where `F=f_0 tensor f_1`, `G=f_2 tensor 1`, and `H=f_3 tensor 1`.
Here `nu_m->mu^2`, but replacing `nu_m` by `mu^2` makes (0.1) exactly zero
for centered `f_1`, while `C_m` stays nonzero.

There is also a fixed standard extension naturally supplied by the R-108
replicas.  Put countably many conditionally iid bad rows over the fixed
anchor and shift the row label while applying `T` to all values.  This
extension is twofold mixing; more strongly, it inherits every mixing order
already possessed by `T`.  Consequently it is threefold mixing at a least
failed order `r>=4`.  Shifting different role blocks at different label
speeds would make three separated observations meet the same replica, but
an exact invariance theorem shows that the replica measure is preserved
only when all role permutations are identical.  Identical speeds separate
the row labels and erase the top interaction.

Thus product powers, factors of product powers, fixed monomial coordinate
extensions, the grouped limiting joining, and the fixed-anchor replica
extension do not provide an order reduction.  The obstruction is not merely
that a general pairwise-independent joining need not be product: the
formulas below locate exactly the moving graph measure or moving observable
which is needed to retain off-diagonal origin.

## 1. Least-order setup and a pure top witness

Normalize one time to zero.  After taking a subsequence of a failed
ordinary limit, there are integer rows

```text
n_0(m)=0,
min_(i<j)|n_i(m)-n_j(m)| -> infinity,                  (1.1)
```

and an off-diagonal cluster

```text
lambda_m=Law_mu(T^(n_0(m))x,...,T^(n_(r-1)(m))x)
        -> lambda.                                     (1.2)
```

Minimality of `r` says

```text
lambda_J=mu^J                 for every proper J subset [r].    (1.3)
```

If `lambda!=mu^r`, a rectangle distinguishes them.  Center every factor in
that rectangle.  Every term in the centering expansion which omits a role
has the same integral under `lambda` and `mu^r` by (1.3).  Hence fixed
bounded centered functions `f_0,...,f_(r-1)` can be chosen with

```text
C_m=integral product_i f_i(T^(n_i(m))x)dmu -> c !=0.    (1.4)
```

This extraction loses neither negative times nor the ordinary quantifier.
All later subsequences are cofinal in a sequence on which (1.4) has the
fixed nonzero limit.

## 2. What grouping proves, and what it does not prove

Partition `[r]` into three nonempty blocks `B_0,B_1,B_2`.  Regard `lambda`
as a measure on

```text
Y_0 x Y_1 x Y_2,       Y_j=X^(B_j).                    (2.1)
```

Its `Y_j` marginal is `mu^(B_j)`, and each two-block marginal is product,
because the union of two blocks omits the nonempty third block.  The joining
is nonproduct, witnessed by

```text
F_j((x_i)_(i in B_j))=product_(i in B_j) f_i(x_i).      (2.2)
```

It is invariant for the product of the three diagonal systems
`T^(x|B_j|)`.  This is a valid joining-level reduction.

Let `k=max_j |B_j|`.  Add independent `mu`-coordinates to the smaller
blocks and let the added observables be `1`.  This gives a nonproduct
pairwise-independent threefold self-joining `tilde(lambda)` of

```text
S=T^(x k) on (X^k,mu^k).                               (2.3)
```

The padding does not give off-diagonal provenance.  Indeed, minimality and
`r>=4` imply that `T` is threefold mixing.  A Cartesian power of a
threefold-mixing transformation is threefold mixing: prove it first on
rectangles, where the correlation factors coordinatewise, and then use
uniform symmetric-difference approximation.  Therefore every cluster of

```text
Law_(mu^k)(y,S^(p_m)y,S^(q_m)y),
min(|p_m|,|q_m|,|p_m-q_m|)->infinity                  (2.4)
```

is `(mu^k)^3`.  The nonproduct `tilde(lambda)` cannot be a cluster in
(2.4).  Thus the statement

```text
grouped PI joining = fixed-product off-diagonal cluster             (2.5)
```

is not a consequence of grouping; in the least-order setup it is false.

Using the grouped joining itself as the auxiliary base does not fix this.
The diagonal system `(X^r,lambda,T^(x r))` is invariant, but weak limits of
mixing graph systems need not have a uniform mixing threshold, so its
twofold mixing has not been proved.  Proper product marginals do not imply
it: for a compact-group Bernoulli shift, take independent Haar Bernoulli
processes `A,B` and an independent stationary nonmixing process `N`, and
put `C=A+B+N`.  The three coordinates `A,B,C` are pairwise independent and
each has the Bernoulli marginal, while their joining system recovers
`N=C-A-B` and is not mixing.  This is only a stress model, not an
off-diagonal cluster; it shows why auxiliary mixing cannot be inferred from
the grouped marginals.  Moreover, the coefficient (2.2) occurs at one
common time in this joining.  Turning its three blocks into separated
times still requires the provenance construction being sought.

### The exact block dichotomy

Choose a representative `i_j in B_j` and put

```text
tau_j(m)=n_(i_j)(m),
d_(j,i)(m)=n_i(m)-tau_j(m).                            (2.6)
```

On the original base `X`, define the moving block observable

```text
Phi_(j,m)(x)=product_(i in B_j)f_i(T^(d_(j,i)(m))x).    (2.7)
```

Then the exact identity is

```text
C_m=integral product_(j=0)^2 Phi_(j,m)(T^(tau_j(m))x)dmu.         (2.8)
```

The three anchor times are pairwise separated, but the three observables
in (2.8) move.  Threefold mixing tests three fixed observables, so it does
not apply.

Alternatively, let

```text
Z_(j,m)(x)=(T^(d_(j,i)(m))x)_(i in B_j),               (2.9)
rho_(j,m)=Law(Z_(j,m)).
```

Then `Phi_(j,m)=F_j o Z_(j,m)` with the fixed `F_j` of (2.2).  Since every
block is proper and its internal times are separated,

```text
rho_(j,m) -> mu^(B_j).                                  (2.10)
```

But now the graph map `Z_(j,m)`, and hence the joint common-origin law of
the three block states, depends on `m`.  Replacing (2.9) by three independent
product states is exactly the unjustified replacement which changes the
nonzero left side of (2.8) to the product answer.  Thus (2.7) and (2.9) are
the same obstruction in the two possible ledgers: fixed base means moving
observables; fixed observables mean a moving graph base.

## 3. The complete `r=4` calculation

Write the four times as

```text
0,a_m,b_m,c_m,
min(|a_m|,|b_m|,|c_m|,|a_m-b_m|,|a_m-c_m|,|b_m-c_m|)
 -> infinity.                                          (3.1)
```

First use the partition `{0,1}|{2}|{3}`.  On `Y=X^2` let

```text
S=T x T,                 nu_m=(Id,T^(a_m))_*mu,
F(y_0,y_1)=f_0(y_0)f_1(y_1),
G(y_0,y_1)=f_2(y_0),     H(y_0,y_1)=f_3(y_0).           (3.2)
```

Then, with no approximation,

```text
integral_Y F(y)G(S^(b_m)y)H(S^(c_m)y)dnu_m(y)
 =integral_X f_0(x)f_1(T^(a_m)x)f_2(T^(b_m)x)
              f_3(T^(c_m)x)dmu(x)
 =C_m.                                                   (3.3)
```

Twofold mixing gives `nu_m->mu^2`, including when `a_m->-infinity`.
Nevertheless the same moving test against the limiting measure is

```text
integral_Y F(y)G(S^(b_m)y)H(S^(c_m)y)dmu^2(y)
 = (integral f_1 dmu)
   integral f_0(x)f_2(T^(b_m)x)f_3(T^(c_m)x)dmu(x)
 =0.                                                     (3.4)
```

Thus

```text
integral F(G o S^(b_m))(H o S^(c_m))d(nu_m-mu^2) -> c,  (3.5)
```

not zero.  Weak convergence of the internal block graph is insufficient
because its test changes with `m`.

The other shape of unequal grouping has the identical defect.  For the
partition `{0}|{1}|{2,3}`, put

```text
nu_m=(Id,T^(c_m-b_m))_*mu,
F(y)=f_0(y_0),  G(y)=f_1(y_0),
H(y)=f_2(y_0)f_3(y_1).                                  (3.6)
```

Then

```text
C_m=integral F(y)G(S^(a_m)y)H(S^(b_m)y)dnu_m(y),         (3.7)
```

while replacing `nu_m` by `mu^2` gives zero because `f_3` is centered.
All six gaps in (3.1), including `|c_m-b_m|`, are the exact hypotheses used.

At the limiting-joining level, define a measure on `(X^2)^3` by sampling
`(x_0,x_1,x_2,x_3)` with law `lambda`, sampling independent fillers
`u_1,u_2` with law `mu`, and setting

```text
Y_0=(x_0,x_1),  Y_1=(x_2,u_1),  Y_2=(x_3,u_2).           (3.8)
```

This is the padded PI self-joining of `S=T x T`; (3.2)'s observables,
with the unused coordinates ignored, retain the coefficient `c`.  But `T`
is threefold mixing by minimality, hence `S` is threefold mixing, and (3.8)
cannot be an off-diagonal cluster of `S`.  The finite-stage formula which
retains `c` is (3.3), whose base is `nu_m`, not `mu^2`.

## 4. Fixed finite Cartesian and monomial extensions

The preceding failure is not repaired by a finite coordinate clock.  The
following exact lemma includes coordinate permutations and fixed powers.

**Lemma 4.1 (finite monomial extension).**  Let `K` be finite and

```text
(Sy)_v=T^(e_v)y_(P v),                                 (4.1)
```

on `(X^K,mu^K)`, where `P` is a permutation and `e_v` are fixed integers.
If `T` is threefold mixing and `S` is twofold mixing, then `S` is threefold
mixing.

**Proof.**  On a cycle `C` of `P`, after `|C|` powers each coordinate is
acted on by

```text
T^(E_C),                 E_C=sum_(v in C)e_v.            (4.2)
```

If `E_C=0`, a nonconstant function of a coordinate in `C` is fixed by a
power of `S`; hence `S` is not mixing.  Therefore twofold mixing forces
`E_C!=0` on every cycle.  For a common multiple `L` of the cycle lengths,
`S^L` is a Cartesian product of nonzero powers of `T`, and is threefold
mixing.  To pass from `S^L` to `S`, take any separated three time rows and
split into the finitely many residue classes modulo `L`.  On a fixed residue
class, absorb `S^r` into each fixed observable and divide the remaining
times by `L`; their pairwise differences still tend to infinity.  Every
residue-class subsequence has the product limit, so the original sequence
does too.  This works for signed times.  QED.

There is a complementary literal-coordinate obstruction.  In a tensor
monomial of a fixed observable, a role has a fixed starting coordinate and
a fixed `T`-offset.  Under a common power `S^t`, two roles starting in
different coordinates still land in different coordinates because `P^t`
is injective.  They are therefore independent under `mu^K`.  Two roles
starting in the same coordinate acquire the same cocycle sum from (4.1),
so their `T`-offset difference remains fixed.  Hence a single shifted block
observable cannot place two of its roles at a pair of orbit times whose
difference tends to infinity.  With `r>=4`, one of three blocks contains at
least two roles.  The only alternative is to put them in different product
coordinates, which splits the pure top coefficient into proper-role
correlations and loses it.

The same conclusion holds on a fixed literal graph base

```text
nu_kappa=Law_mu((T^(kappa_v)x)_(v in K)).                (4.3)
```

Indeed, invariance of this graph under (4.1) forces

```text
e_v+kappa_(P v)=kappa_v+b                               (4.4)
```

with one integer `b` independent of `v`: both sides are the exponents of
the same common graph parameter after applying `S`.  Iterating (4.4), every
role in one shifted fixed observable has effective time `bt` plus a fixed
offset.  Its internal differences are fixed.  To realize (1.1), the
`kappa_v` must therefore depend on `m`, which returns exactly to the moving
graph measures in Section 3.

Lemma 4.1 also audits a finite periodic label trick.  Stabilizing the three
times modulo a finite clock can make coordinate labels coincide repeatedly.
If the total orbit cocycle is zero, a power of the auxiliary map fixes a
nonconstant coordinate and the map is not mixing.  If it is nonzero, the
underlying `T`-offset grows through the repeated clock cycles, and the
static block witness is no longer being sampled at one fixed state.

### An exact linear reindexing stress test

There is, in fact, no purely Diophantine obstruction to coding four times
by three.  This makes the measure obstruction especially transparent.  For
the row `0,a_m,b_m,c_m`, put

```text
Y=X^4,              S=T x T^2 x T x T,
p_m=a_m,            q_m=a_m+b_m,       u_m=a_m+c_m,     (4.5)
F(y)=f_0(y_0)f_1(y_1),
G(y)=f_2(y_2),      H(y)=f_3(y_3).
```

The three auxiliary times are pairwise separated because

```text
q_m-p_m=b_m,   u_m-p_m=c_m,   q_m-u_m=b_m-c_m.          (4.6)
```

On the diagonal common-origin measure

```text
Delta_4=Law_mu(x,x,x,x),                                (4.7)
```

one has the exact identity

```text
integral F o S^(p_m) G o S^(q_m) H o S^(u_m) dDelta_4
 =integral f_0(T^(a_m)x)f_1(T^(2a_m)x)
              f_2(T^(a_m+b_m)x)f_3(T^(a_m+c_m)x)dmu
 =C_m,                                                   (4.8)
```

where the last equality is the change of variable `x->T^(-a_m)x`.
Thus fixed integer slopes can encode an arbitrary four-row, including all
sign patterns.

But `Delta_4` is not `S`-invariant: its image has coordinates
`(Tx,T^2x,Tx,Tx)`.  On the invariant product measure `mu^4`, the left side
of (4.8) is zero because the four centered roles lie in independent
coordinates.  This is not an accident of the slopes `1,2,1,1`.

**Lemma 4.2 (all finite affine-speed codings).**  Let

```text
S_v=T^(v_1) x ... x T^(v_K)                             (4.9)
```

with fixed integers `v_l`, and suppose a literal common-origin graph
`Law((T^(kappa_l)x)_l)` is invariant under `S_v`.  On every nontrivial
active coordinate, all `v_l` are equal.  Consequently any two roles in one
fixed block observable have a fixed relative `T`-offset.

**Proof.**  Fix one active coordinate `l_0`.  An output point of the graph
has coordinates `T^(kappa_l+v_l)x`.  If it belongs to the same graph, it has
the form `(T^(kappa_l)z)_l`.  The `l_0` coordinate determines
`z=T^(v_(l_0))x`.  Hence every other coordinate gives

```text
T^(kappa_l+v_l)x=T^(kappa_l+v_(l_0))x.
```

Since a nontrivial mixing transformation is aperiodic, this forces
`v_l=v_(l_0)`.  Thus all active speeds have one common value `b`.  QED.

More generally, allow fixed offsets in the observables and a fixed integer
coefficient table

```text
effective time of role i
 =v_(c_i) t_(block(i))(m)+delta_i+h_m.                  (4.10)
```

The common term `h_m` disappears after changing the orbit parameter.  If
the coefficients in one block are unequal, (4.10) can create a diverging
internal gap, as (4.8) shows, but Lemma 4.2 says that the required diagonal
graph is not invariant.  If the coefficients are equal, every within-block
gap is fixed.  Under product measure unequal-coordinate terms are invariant
but independent and lose the pure top coefficient.  A finite coordinate
permutation adds only finitely many residue phases; after stabilizing them,
its exponent sums are affine in the quotient time and the same argument,
or directly (4.4), applies.  Hence all finite-dimensional affine/linear
reindexings have the same trichotomy:

```text
unequal slopes + common origin  -> noninvariant graph;
unequal slopes + invariant base -> independent product coordinates;
invariant common-origin graph   -> equal slopes and fixed block gaps. (4.11)
```

Lemma 4.2 deliberately says *literal common-origin graph*.  It does not
classify arbitrary invariant joinings of unequal powers such as `T` and
`T^2`.  Substituting such a joining would be a different construction and
would require two new proofs: that its diagonal auxiliary action is mixing,
and that the fixed three-time correlation equals (1.4).  Neither follows by
taking a weak cluster of the noninvariant graphs `S^n_*Delta_K`: a sparse
orbit cluster need not be `S`-invariant, while Cesaro averaging produces an
invariant measure only after replacing the required unweighted ordinary
coefficient by an average.  Thus (4.11) closes finite linear reindexing with
product base or literal orbit coordinates; it does not hide a joining-
classification assumption.

## 5. The fixed-anchor replica extension

The R-108 replicas allow all moving rows to be stored in fixed state
coordinates, so it is important to test whether that construction evades
Sections 2--4.  It does not, for a more structural reason.

Disintegrate the bad joining over coordinate zero:

```text
lambda(dx,dy)=mu(dx) eta_x(dy),             y in X^s,
s=r-1.                                                    (5.1)
```

By (1.3), for every proper `I subset [s]`,

```text
(eta_x)_I=mu^I                 for mu-a.e. x,             (5.2)
```

and invariance of `lambda` gives

```text
eta_(Tx)=(T^(x s))_*eta_x.                               (5.3)
```

For the centered witness in Section 1 put

```text
q(x)=integral product_(i=1)^s f_i(y_i)deta_x(y).          (5.4)
```

Then `integral f_0 q dmu=c`, so `q` is nonzero.

Let

```text
Omega=X x (X^s)^Z,
M=integral mu(dx) delta_x tensor eta_x^(tensor Z),        (5.5)
```

and write a point as `(x,(y_a)_(a in Z))`.  Define

```text
R(x,(y_a)_a)=(Tx,((T^(x s))y_(a+1))_a).                  (5.6)
```

Equation (5.3) shows directly that `R` is an invertible
measure-preserving transformation of the fixed standard probability space
`(Omega,M)`.

**Theorem 5.1 (order inheritance).**  If `T` is mixing of order `k`, then
`R` is mixing of order `k`.

**Proof.**  It suffices first to use bounded cylinder functions `A_j` which
depend on the anchor and on finite replica-label sets `I_j subset Z`.
For pairwise-separated integers `t_j(m)`, the shifted source sets

```text
I_j+t_j(m)                                                (5.7)
```

are pairwise disjoint for all large `m`.  Conditional on the anchor `x`,
the corresponding replica rows are independent.  If

```text
a_j(x)=E_M[A_j|x],                                       (5.8)
```

then equivariance (5.3) gives the exact large-`m` identity

```text
integral product_j A_j o R^(t_j(m)) dM
 =integral product_j a_j(T^(t_j(m))x)dmu(x).              (5.9)
```

The right side tends to `product_j integral a_j dmu` by order-`k` mixing
of `T`, and these integrals are `integral A_j dM`.  Approximate arbitrary
bounded measurable functions by finite-label conditional expectations.
The `L^1` error is unchanged by every power of `R`, so the approximation is
uniform in all moving times.  QED.

In particular, `R` is twofold mixing whenever `T` is, but at a least failed
order `r>=4` it is also threefold mixing.  Thus the most direct fixed
replica suspension retains the top coefficient only at one time and cannot
turn it into a separated bad triple.

## 6. Why different replica speeds are not an invariant repair

One might try to let the three role blocks move through the replica labels
at three different speeds, so that observations made at separated times
can be aimed at the same row.  The conditional iid measure itself forbids
this.

For each remote role `i=1,...,s`, let `P_i` be a permutation of `Z`, and
define the rolewise rematching map

```text
V_P(x,(y_(a,i))_(a,i))
  =(x,(y_(P_i(a),i))_(a,i)).                             (6.1)
```

**Lemma 6.1 (replica-permutation rigidity).**  If `(V_P)_*M=M`, then

```text
P_1=P_2=...=P_s.                                        (6.2)
```

Conversely, a common permutation preserves `M`.

**Proof.**  Fix a row label `a`.  Before rematching,

```text
integral f_0(x) product_i f_i(y_(a,i))dM=c.              (6.3)
```

If the labels `P_i(a)` are not all equal, partition the roles according to
their source labels.  Each part is a proper subset of `[s]`.  Conditional
independence of distinct rows and (5.2) show that the conditional moment of
the rematched product is zero: every nonempty part contributes the product
of the centered means of its roles.  Thus the rematched version of (6.3)
is zero, contradicting invariance.  Hence `P_i(a)` is independent of `i`
for every `a`, which is (6.2).  A common permutation merely permutes iid
rows conditionally on `x`.  QED.

The same statement holds if (6.1) is composed with the common value action
`(x,y)->(Tx,T^(x s)y)`: the latter already preserves `M`, so its quotient
with a purported invariant rolewise-speed map is (6.1).

For translations `P_i(a)=a+v_i`, Lemma 6.1 forces all velocities `v_i` to
be equal.  If a role in block `B_j` is read from one fixed label `c_j`, then
under the common bilateral shift at auxiliary time `t_j` its source label
is `c_j+t_j`.  Having the three blocks read the same bad row would require

```text
c_0+t_0=c_1+t_1=c_2+t_2,                                (6.4)
```

which makes every `t_j-t_l` a fixed integer.  It is incompatible with
pairwise separation.  Distinct velocities could solve a family of equations
like (6.4), but by Lemma 6.1 they destroy the invariant measure precisely
because a matched bad row becomes a hybrid product row.  For general fixed
finite label sets, separated times make the shifted sets disjoint, which is
the mechanism in Theorem 5.1.

This gives an exact replica ledger:

```text
common label motion  + invariance + mixing  => top row is refreshed away;
different label motion + row collision      => measure is not invariant. (6.5)
```

It also explains why R-108 reindexings do not make the internal offsets
literal coordinates of a bad threefold off-diagonal.  They make a fixed
conditional-iid array, but the only label symmetries preserving its top
channel move every remote role together.

## 7. Quantifier and edge-case audit

### `r=4` and unequal blocks

Every partition of four roles into three nonempty blocks has sizes
`2,1,1`.  The doubleton has a gap tending to infinity, so it is represented
either by the moving observable (2.7) or by the moving graph measure in
(3.2) or (3.6).  No choice of which block contains time zero changes the
calculation.

### Larger and unequal blocks

For arbitrary `r>=4`, the pigeonhole principle puts at least two roles in
one of the three blocks.  Their difference tends to infinity.  Padding to
the largest block uses independent state coordinates and the constant
observable `1`; it neither changes `c` nor supplies a common-origin graph.
Padding by constants in the observable therefore does not repair (2.5).

### Negative and interlaced times

Every formula uses integer powers of an invertible map and absolute
differences.  The graph convergence in (3.2) uses `|a_m|->infinity`, the
conditional replica source sets in (5.7) separate in both directions, and
the residue proof of Lemma 4.1 works for negative integers.  No ordering of
the roles is used.

### Passing to a subsequence

One may stabilize the order of the times, their signs, or their residues
modulo a fixed finite clock.  One cannot stabilize an internal difference:
for distinct roles, (1.1) says its absolute value tends to infinity on
every cofinal subsequence.  More generally, if a fixed finite extension
offers only finitely many internal offset patterns, a further subsequence
chooses one pattern and again contradicts (1.1).  Stabilizing residues does
not stabilize the unbounded quotient; Lemma 4.1 accounts for that quotient.

### Factors and countable product storage

Factors inherit threefold mixing.  Finite and countable Cartesian powers
of a threefold-mixing system are threefold mixing, the countable case by
finite-cylinder approximation.  Hence a fixed product coordinate selected
farther and farther out cannot retain a bounded nonzero signal: fixed
observables are uniformly approximable by functions of finitely many
coordinates.  The replica construction (5.5) is stronger than raw product
storage because it keeps the conditional top kernel, but Theorem 5.1 still
makes its common-shift version threefold mixing.

## 8. Exact status of this route

The strongest valid order-three statement obtained from a least failed
order is the static one: `lambda`, after grouping and padding, is a
nonproduct pairwise-independent threefold self-joining of a fixed Cartesian
power.  Threefold mixing does not classify all such joinings, and in fact
the grouped joining cannot be an off-diagonal cluster of that power because
the power is already threefold mixing.

At finite stages, the provenance is exactly (2.8) or (3.3): it uses moving
within-block observables or an `m`-dependent graph base.  The R-108 replicas
give a fixed mixing base, but Theorem 5.1 and Lemma 6.1 show that the label
motion which proves mixing is exactly what separates the matched roles and
kills the top interaction.

A genuine reduction would therefore need a new fixed mixing multiplexing
system outside the product/monomial/conditional-iid mechanisms above, with
three fixed observables and separated times, together with a proved
unweighted identity retaining (1.4).  Merely taking weak limits of the
internal blocks, padding the grouped joining, or stabilizing finite clock
data does not provide that identity.
