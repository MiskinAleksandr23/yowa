# Affine-configuration compatibility of a separated bad triangle

These notes isolate exactly what survives if one simultaneously extracts all
fixed integer-affine modifications of a sequence of off-diagonal joinings.
They use no assumption beyond invertibility and twofold mixing.

## 1. Normalization and the universal affine limit

After a common time translation, a permutation, and passage to a subsequence,
write a separated triangle as

```text
0 < a_m < b_m,      a_m -> infinity,      b_m-a_m -> infinity.
```

Put `Gamma = Z^3`, with standard basis `e_1,e_2,e_3`, and define the
homomorphism

```text
ell_m(p,q,c) = p a_m + q b_m + c.
```

For each finite `F subset Gamma`, let

```text
Lambda_m^F = (x |-> (T^{ell_m(g)}x)_{g in F})_* mu.
```

The space of couplings with all one-coordinate marginals `mu` is compact in
the rectangle (joining) topology.  A diagonal extraction over the countable
family of finite subsets of `Gamma` gives a consistent family and hence a
probability measure `Lambda` on `X^Gamma`.  At the same time one can arrange,
for every `g in Gamma`, that `ell_m(g)` is either eventually a fixed integer
or tends to infinity in absolute value.

Every limit of a fixed finite list of affine forms
`p_i a_m+q_i b_m+c_i` is exactly the corresponding finite marginal of
`Lambda`.  Thus `Lambda` is not merely an auxiliary construction: it is the
entire simultaneous fixed-affine orbit closure of the original sequence.

## 2. Exact identities

Let `theta_h` be translation of the `Gamma` index set.  Then:

1. **Stationarity:** `(theta_h)_* Lambda = Lambda` for every `h in Gamma`.
   This follows by changing the base point from `x` to `T^{ell_m(h)}x` before
   taking the limit.
2. **Vertical graph identity:**
   `x_{g+c e_3}=T^c x_g` for `Lambda`-almost every field and every
   `g in Gamma, c in Z`.
3. Define

   ```text
   K = {g in Gamma : ell_m(g)=0 eventually}.
   ```

   Then `K` is a primitive subgroup, `x_{g+k}=x_g` almost surely for
   `k in K`, and `rank(K)<=1`.
4. For `g,h in Gamma`, exactly one of the following occurs:

   - `g-h-c e_3 in K` for a unique `c`; then
     `x_g=T^c x_h` almost surely;
   - `|ell_m(g-h)| -> infinity`; then `(x_g,x_h)` has law `mu tensor mu`.

The rank assertion in (3) is elementary but useful.  If two independent
integer relations killed `(a_m,b_m,1)` eventually, that vector would be
parallel to their fixed cross product.  Its last coordinate is one, so both
`a_m` and `b_m` would then be eventually constant.  This contradicts
separation.  Primitivity follows from `d ell_m(g)=0 => ell_m(g)=0`.

Consequently the marked cyclic groups

```text
(Z; a_m,b_m,1)
```

have fixed-word limit `Gamma/K`, which is `Z^3` if there is no persistent
affine relation and `Z^2` if there is one.  Fixed affine words retain no
one-generator relation in the generic case.

For normalized triple marginals

```text
lambda(u,v) = Law_Lambda(x_0,x_u,x_v),
```

all covariance identities can be written explicitly:

```text
Law(x_g0,x_g1,x_g2) = lambda(g1-g0,g2-g0),

(T^c0 x T^c1 x T^c2)_* lambda(u,v)
  = lambda(u+(c1-c0)e3, v+(c2-c0)e3),

P_01 lambda(u,v) = lambda(-u,v-u),
P_02 lambda(u,v) = lambda(u-v,-v),
P_12 lambda(u,v) = lambda(v,u).
```

The other permutations follow from these.  These formulas cover fixed
translations, sums, differences, rebasing, negative times, and coordinate
permutations.  None gives invariance under a single coordinate unless an
additional equality of marginals is separately proved.

## 3. A genuine two-step annihilation identity

Let `J_3(T)` be the compact space of diagonal-`T`-invariant threefold
self-joinings, and put

```text
R_(p,q) eta = (Id x T^p x T^q)_* eta.
```

Call a net `(p_i,q_i)` directional if

```text
|p_i|, |q_i|, |p_i-q_i| -> infinity.
```

Two facts hold for **every** starting joining, not only the diagonal one.

**Lemma 3.1.** Every cluster point of `R_(p_i,q_i) eta` along a directional
net has all three two-coordinate marginals equal to `mu tensor mu`.

For a two-coordinate marginal `rho`, write its Markov operator as `P_rho`.
A shifted marginal has correlations of the form
`<f,P_rho U^n g>`.  Mixing makes `U^n g` converge weakly to its constant
part; boundedness of `P_rho` completes the proof.  Apply this with the three
differences `p_i,q_i,q_i-p_i`.

**Lemma 3.2.** If `eta` has product `(1,2)`-marginal and
`|p_i|,|q_i| -> infinity`, then

```text
R_(p_i,q_i) eta -> mu^3.
```

Indeed, product marginal `(1,2)` makes

```text
V_eta : L^2(mu tensor mu) -> L^2(mu),
V_eta F = E_eta(F(x_1,x_2) | x_0),
```

a bounded operator.  For centered `f_1,f_2`,
`U^{p_i}f_1 tensor U^{q_i}f_2 -> 0` weakly in the tensor product.  Apply
`V_eta`, pair with `f_0`, and then expand arbitrary functions into constant
and centered parts.

Combining the lemmas gives the exact iterated-limit statement

```text
lim_i lim_j R_(p_i+a_j,q_i+b_j) eta = mu^3
```

whenever both parameter nets are directional and the inner cluster limit is
taken first.  Equivalently, in the Ellis pointwise compactification of the
`Z^2` action on `J_3(T)`, the composition of any two directional remainder
operators is the constant map `eta |-> mu^3`.  Thus the directional remainder
is a two-step null semigroup; every directional idempotent is the product
operator.

This is stronger than merely identifying the pair marginals of one cluster
joining.  It also pinpoints the remaining compatibility issue: it controls an
**iterated** limit, whereas the affine configurations supplied by one tuple
sequence give a **diagonal** limit.  Replacing

```text
lim_i lim_j R_(u_i+v_j) eta
```

by `lim_i R_(u_i+v_i) eta` would require joint continuity/equicontinuity not
present in the joining topology.  The action on singular diagonal joinings is
not known to be weakly almost periodic; treating the diagonal functional as a
Hilbert-space vector is precisely the invalid tensor-diagonal step.

## 4. Adversarial models for the fixed-affine identities

These models do **not** assert realizability as off-diagonal limits of one
mixing automorphism.  They test which conclusions follow from the exact
fixed-affine covariance identities alone.

### 4.1 No persistent affine relation (`K=0`)

Let each site carry `X={0,1}^Z` with Bernoulli measure and internal shift `T`.
Take Haar measure on arrays `Y_(i,j,k)` satisfying, independently at every
internal coordinate `k`, the Ledrappier relation

```text
Y_(i,j,k)+Y_(i+1,j,k)+Y_(i,j+1,k)=0 mod 2.
```

The spatial `Z^2` shifts and the internal `k`-shift give a stationary `Z^3`
field.  Every two distinct spatial sites are independent copies of the
Bernoulli `T`-system, while the triangle at `(0,0),(1,0),(0,1)` is nonproduct.
The vertical graph identity and every covariance formula in Section 2 hold.
Thus those identities alone do not force an individual-coordinate
invariance or product triangle.

### 4.2 One persistent affine relation (`rank(K)=1`)

Let `X=T^2` with Haar measure and let `T` be a hyperbolic toral automorphism.
On `X^2`, write the two Haar coordinates as `(A,B)` and define commuting
automorphisms

```text
D(A,B)=(T A,T B),       S(A,B)=(A+B,B).
```

Use the site observable `pi(A,B)=A`.  For every `r != 0` and every `s`, the
pair

```text
(pi, pi o S^r D^s) = (A, T^s A + r T^s B)
```

has Haar-product law, because multiplication by the nonzero integer `r` is
surjective on the torus.  For `r=0` it is the graph joining of `T^s`, exactly
as required along the vertical subgroup.  Yet any three distinct observables
`pi o S^{r_i}D^{s_i}` are images of only the two Haar variables `(A,B)` and
can have a nonproduct joint law (in particular suitable three-site marginals
are supported on a proper closed subgroup).  Also `D=T x T` is mixing.

This realizes the quotient-rank, vertical action, stationarity, pair laws,
and nonproduct triple simultaneously.  Hence a contradiction in the
rank-one-kernel case must use the off-diagonal **approximability tag**, not
only its fixed-word limit action.

## 5. Strongest surviving conclusion and exact open substep for this route

The full fixed-affine extraction is completely described by a stationary
`Gamma/K` process with the vertical graph identity and the pair laws above.
The only additional fully proved global constraint found here is the
two-step annihilation/iterated-limit lemma of Section 3.

To make this route prove threefold mixing, one would need a new argument that
turns the diagonal cluster of a single directional sequence into a product
of two directional remainder operators, or otherwise promotes the iterated
annihilation identity to the diagonal.  Such a promotion is not a formal
compactness fact: multiplication in the Ellis compactification is only
one-sided continuous, and fixed-affine consistency supplies no uniform
control on the moving joining in the outer limit.

## 6. Minimal-failed-order version

The useful part of Lemma 3.2 has an exact `r`-fold analogue.  Suppose `r` is
the least failed order, and let `lambda` be a cluster point of a fully
separated `r`-fold off-diagonal sequence.  Every proper marginal of `lambda`
is then the appropriate product measure.  In particular, the marginal on
coordinates `1,...,r-1` is `mu^{r-1}`, so conditional expectation defines a
contraction

```text
V_lambda : L^2(mu^{r-1}) -> L^2(mu).
```

If, for every `i=1,...,r-1`, `|c_i^(j)| -> infinity`, then on elementary
tensors

```text
(U^{c_1^(j)} tensor ... tensor U^{c_(r-1)^(j)})
```

converges weakly to the projection onto constants: after expanding each
factor into its constant and centered parts, every nonconstant summand has a
centered factor whose matrix coefficient tends to zero.  Applying
`V_lambda` gives

```text
(Id x T^{c_1^(j)} x ... x T^{c_(r-1)^(j)})_* lambda -> mu^r.
```

Thus at a least failed order, a first separated cluster is annihilated by a
second independently taken separated limit.  The same diagonal-versus-
iterated obstruction remains for every `r`; this observation by itself is
not an induction step.

## 7. Can affinity and positivity eliminate a square root of the product map?

This section tests the following possible shortcut.  In the pointwise Ellis
compactification, let `c` denote the constant map `eta |-> mu^3`.  Section 3
shows that directional remainder maps satisfy

```text
p q = c
```

for every two such maps.  In particular `p^2=c`.  Could positivity,
affinity, commutativity, or the fact that the approximating maps are affine
homeomorphisms force `p=c`?  The answer is no for all of those properties,
even in a faithful root-coordinate model.  What is missing is much more
specific to the coordinate-shift realization on actual self-joinings.

### 7.1 A compact flow with a nonconstant `p` satisfying `p^2=c`

Let

```text
A = {+/- 3^k : k>=1},
```

let `a in {0,1,2}^Z` have value `2` at zero, value `1` on `A`, and value
`0` elsewhere; let `b` have its unique `1` at zero, and let `z` be the
all-zero point.  (The unique `2` is only a marker making every translate of
`a` isolated.)  With `S` the shift, set

```text
Y_0 = closure{S^j a : j in Z}
    = {S^j a:j in Z} union {S^j b:j in Z} union {z}.
```

The displayed description follows from the gaps in `A` tending to infinity.
Indeed, a translate centered a bounded distance from one of the points
`+/-3^k` converges to a translate of `b`; a translate whose distance from
`A` tends to infinity converges to `z`.  Write

```text
a_j=S^j a,       b_j=S^j b.
```

Then, pointwise on all of `Y_0`,

```text
S^{3^k} -> p_0,
p_0(a_j)=b_j,       p_0(b_j)=z,       p_0(z)=z.
```

Thus `p_0` is nonconstant and `p_0^2=c_0`, where `c_0` is the constant map
to `z`.  Notice that `p_0` is continuous: if
`a_{+/-3^k+r}->b_r`, then `p_0(a_{+/-3^k+r})=b_{+/-3^k+r}->z=p_0(b_r)`;
the continuity check at `z` is equally direct.

All pointwise limits of powers with `|n|->infinity` are

```text
{p_r=S^r p_0:r in Z} union {c_0}.
```

For every `r,s`,

```text
p_r p_s=c_0,
```

and `c_0` is absorbing.  In particular the compactification is not hiding a
failure of separate continuity: its multiplication table is a compact
commutative semitopological semigroup, and all its elements are continuous
maps of `Y_0`.

To mirror the three roots `p,q,q-p` of the coordinate-shift action, take

```text
Y=Y_0^3,
A_(m,n)(y_1,y_2,y_3)
  =(S^m y_1, S^n y_2, S^{n-m} y_3).
```

This is a faithful abelian `Z^2`-action by homeomorphisms.  Along every
directional sequence, all three exponents tend to infinity in absolute
value; hence every remainder is a coordinatewise choice of a `p_r` or
`c_0`, and the composition of any two remainders is the constant map
`c=(c_0,c_0,c_0)`.  Nevertheless, for `N_k=3^k`,

```text
A_(N_k,2N_k) -> p=(p_0,c_0,p_0),
```

because `2*3^k` escapes a growing distance from `A`.  This `p` is
nonconstant and satisfies `p^2=c`.

The reflection `i |-> -i` preserves `a,b,z` and conjugates `S` to `S^{-1}`.
Together with permutations of the three root coordinates this model can
also be equipped with the same sign/permutation symmetries used when
rebasing an off-diagonal triangle.

### 7.2 Convexification preserves every proposed soft property

Let `K=P(Y)` with its weak topology.  Each `A_(m,n)` induces the affine
homeomorphism `(A_(m,n))_*` of `K`.  These maps extend to positive,
mass-preserving linear isometries of the signed-measure space `M(Y)`.  By
bounded convergence, the pointwise limits above induce

```text
P(nu)=p_* nu,             C(nu)=delta_(z,z,z),
```

on every probability measure `nu`.  Thus on the compact metrizable Bauer
simplex `K`:

* the action is faithful, abelian, positive, affine, and by homeomorphisms;
* it preserves extreme points;
* `c` is a fixed extreme point and an absorbing constant affine map;
* all remainder maps are continuous and commute with the action;
* every product of two directional remainders is `c`;
* a nonconstant directional remainder `p` still has `p^2=c`.

Consequently none of affinity, positivity, preservation of extreme points,
commutativity, continuity of `p`, separate continuity of the Ellis product,
or base-norm isometry of the approximants proves `p=c`.

There is also an exact analogue of the pair-marginal filtration.  Collapse
`{b_j:j in Z} union {z}` to one point in each copy of `Y_0`.  Every first
directional remainder becomes constant on each of these three quotient
factors, although it can retain the hidden `b_j` information in `Y`; every
second remainder erases that information.  Thus the model has precisely the
three-level pattern

```text
arbitrary point  --first remainder-->  hidden pair-product level
                 --second remainder--> product point.
```

### 7.3 A joining-shaped realization with fixed marginals

The preceding model can be embedded, affinely and homeomorphically, into a
compact set of genuine probability couplings with fixed marginals, while
retaining the distinction between the first and second remainder levels.
This verifies that the ordinary convex geometry of coupling spaces supplies
no contradiction.

Let `(Omega,mu)` be a nonatomic product probability space carrying
countably many independent mean-zero Rademacher functions.  Choose:

* nonnegative continuous functions `d_(ell,j)` on `Y`, one for each root
  coordinate `ell` and integer `j`, with
  `d_(ell,j)(y)=1_{a_j}(y_ell)` (the points `a_j` are clopen);
* a norm-dense sequence `(phi_k)` in
  `{phi in C(Y):phi(z,z,z)=0}`, with `||phi_k||_infinity<=1`;
* mutually orthogonal Rademacher pair products `F_(ell,j)` on prescribed
  pairs of coordinates of `Omega^3`, and mutually orthogonal triple products
  `G_k` on all three coordinates.

With positive weights summing to less than `1/4`, define a coupling
`lambda_y` by the density

```text
d lambda_y / d mu^3
 = 1
   + sum_(ell,j) eps_(ell,j) d_(ell,j)(y) F_(ell,j)
   + sum_k delta_k phi_k(y) G_k.
```

Absolute convergence makes the density positive.  Every one-coordinate
marginal is `mu`; the triple terms have all pair marginals zero.  For
`nu in P(Y)`, put `lambda_nu=int lambda_y dnu(y)`.  Orthogonality recovers
all coefficients, and density of `(phi_k)` recovers `nu`, so

```text
nu |-> lambda_nu
```

is an affine homeomorphism onto a compact convex set of threefold couplings.
Moreover:

```text
lambda_nu has all pair marginals mu^2
iff nu is supported on ({b_j} union {z})^3,
```

whereas `lambda_delta_(z,z,z)=mu^3`.  Hence a first directional remainder of
the transferred action always lands in the pairwise-product stratum and a
second always lands at the product coupling, while the first can remain
nonproduct.  The transferred action is still positive and affine on its
natural signed cone.

This is a realization inside the fixed-marginal coupling compactum (and,
formally, inside `J_3(Id)`, since the identity diagonal action fixes every
coupling).  It is **not** an equivariant realization by the coordinate maps
`Id x T^m x T^n` of one mixing automorphism.  For `T=Id` those coordinate
maps are trivial.

### 7.4 Strengthening: exact one-axis decorrelation projections

The preceding root-product model already refutes the proposed soft
semigroup argument, but the actual coordinate action has another exact
property.  For every fixed joining `eta`, mixing gives

```text
R_(m,0) eta -> D_1 eta = mu_(coordinate 1) tensor eta_(0,2),
R_(0,n) eta -> D_2 eta = mu_(coordinate 2) tensor eta_(0,1),
R_(m,m) eta -> D_0 eta = mu_(coordinate 0) tensor eta_(1,2)
```

as the displayed exponent tends to infinity in absolute value.  For
example, condition a bounded function of `(x_0,x_2)` on `x_1` and apply
ordinary mixing to the resulting fixed function of `x_1`.  Hence each
one-root limit is a unique continuous affine block-independence projection,
not an arbitrary remainder.

Even these three projections do not make the abstract semigroup argument
valid.  Here is a model which includes them exactly.

Let

```text
Q={q_j:j in Z} union {q_infinity}
```

be the one-point compactification of `Z`, with `S q_j=q_(j+1)` and
`S q_infinity=q_infinity`.  Then `S^n` converges pointwise to the constant
map `q_infinity` whenever `|n|->infinity`.

Next work in `{0,1,2}^{Z^2}`.  Let `h` have a unique marker `2` at the
origin, value `1` at

```text
V={+/-(3^k,2*3^k):k>=1},
```

and zero elsewhere.  Let `b` have a unique `1` at the origin and let `z_2`
be zero.  The orbit closure under the `Z^2` shift is

```text
H={tau^w h:w in Z^2} union {tau^w b:w in Z^2} union {z_2}.
```

Translations tending to infinity along either coordinate axis or along the
diagonal have distance tending to infinity from `V`, so their pointwise
limit on `H` is the constant map to `z_2`.  On the other hand,

```text
tau^(3^k,2*3^k) -> rho,
rho(tau^w h)=tau^w b,       rho(tau^w b)=z_2,       rho(z_2)=z_2,
```

and `rho^2` is constant.

Set

```text
Y_sharp=Q_01 x Q_02 x Q_12 x H
```

and define

```text
B_(m,n)(q01,q02,q12,h)
  =(S^m q01, S^n q02, S^(n-m) q12, tau^(m,n) h).
```

Then the three one-axis limits exist on every point and are exactly

```text
D_1(q01,q02,q12,h)=(q_infinity,q02,q_infinity,z_2),
D_2(q01,q02,q12,h)=(q01,q_infinity,q_infinity,z_2),
D_0(q01,q02,q12,h)=(q_infinity,q_infinity,q12,z_2).
```

They are continuous retractions, and `D_i D_j=c` for `i!=j`.  The three
`Q` coordinates behave exactly like the `(0,1)`, `(0,2)`, and `(1,2)`
marginal factors.  Every directional remainder sends all of them to
`q_infinity`.  Nevertheless, along `(3^k,2*3^k)` the `H` coordinate retains
the nonconstant map `rho`; a second directional remainder sends it to
`z_2`.  Thus again `p!=c` but `p^2=c`.  It also satisfies the further exact
relations `D_i p=p D_i=c`, just as the genuine joining action does.

Passing to `P(Y_sharp)` gives positive affine block projections with the
same identities.  It also gives a sharper version of the coupling embedding
in Section 7.3: use pair-product density terms whose nonnegative
coefficients are the clopen indicators `1_{qroot=q_j}`, and use triple
Rademacher terms to encode the rest of `P(Y_sharp)`.  The coefficient
functions for the triple terms may be chosen to vanish on the union of the
three one-axis images `D_i(Y_sharp)`; single-root pair functions already
separate measures on that union.  With this choice the transferred `D_i`
are not merely analogous to block independence: on the embedded coupling
set they are exactly

```text
eta |-> mu_i tensor eta_(other two coordinates).
```

Furthermore,

```text
all pair marginals are product
iff the measure is supported on
    {q_infinity}^3 x H;
```

a first directional remainder always enters this stratum, and a second
always reaches the product point.  Consequently even the exact one-axis
decorrelation formulas and all three marginal factor maps are insufficient
without the genuine coordinate-pushforward realization.

### 7.5 What the countermodel does not reproduce

The unresolved extra property is therefore exactly the coordinate origin of
the affine maps on the singular self-joining compactum.  The model above
shows that merely saying "compact convex set of joinings" is insufficient;
one must use that

```text
R_(m,n) eta=(Id x T^m x T^n)_* eta
```

for the same mixing `T` that defines diagonal invariance and the fixed
marginals.

It is also important that `p=c` as a map on **all** of `J_3(T)` is stronger
than the multiple-mixing conclusion, which only requires
`p(Delta)=mu^3` for the diagonal joining `Delta`.  In the countermodel one
may designate an isolated `h`-level extreme point as the analogue of
`Delta`; its orbit consists of homeomorphic extreme points and its image
under `p` is still nonconstant.  What the model cannot reproduce is the
measure-algebra statement that every point in the actual orbit of `Delta`
is a graphical off-diagonal joining in which any one coordinate determines
all the others by powers of the same `T`.  That deterministic property is
not closed in the joining topology and disappears at the first cluster
limit.

There are two useful boundary checks.

1. On the twofold joining compactum the Markov-operator representation is a
   Hilbert-space linearization.  Weak limits of powers of an abelian unitary
   representation lie in an abelian von Neumann algebra and are normal; a
   normal operator with square zero is zero.  Thus the three-level model
   cannot be hidden in the ordinary two-point spectral data.
2. If a nonproduct self-joining of a weakly mixing `T` were absolutely
   continuous with respect to `mu^3`, its density would be invariant under
   the ergodic diagonal action `T x T x T`, hence constant.  Therefore any
   genuine coordinate realization of the hidden level for a mixing `T` must
   use singular joinings.  The bounded conditional-operator linearization
   works only after a pair marginal has become product, which is why it
   proves `p|_(pairwise product)=c` but gives no continuous Hilbert
   linearization at the diagonal joining.

Accordingly, proving `p=c` would require a new reduced/normal Hilbert-type
linearization of the singular triple-dependence fiber, or an equivalent
uniform continuity theorem for coordinate shifts at off-diagonal limits.
Neither follows from positivity or affinity, and the construction above
shows exactly why a purely compact-convex semigroup argument cannot supply
it.
