# R-168: Kazhdan rerooting, singular shear fibers, and the finite Weyl boundary

## 0. Scope and verdict

This note tests the following possible least-order induction mechanism.
Starting with a bad homogeneous row, reroot it at all of its vertices,
regard the resulting affine fields as different coordinate charts, and try
to realize elementary lattice shears on one Hilbert space.  If the bad row
gave a nonzero weak-null vector almost invariant under a Kazhdan set in
`SL_d(Z)`, `d>=3`, property `(T)` would give a fixed vector.  One could then
hope to turn that fixed vector into a forbidden lower-order factor.

The mechanism does not reach the premise of property `(T)`.  The failure is
exact and occurs in three increasingly strong forms.

1. Rerooting one `d`-simplex generates only its finite Weyl group
   `S_(d+1)`, not the elementary transvections of `SL_d(Z)`.
2. A transvection is not measure preserving for a finite-stage cyclic graph
   law.  In the relation-free affine normal form, the original and sheared
   graph laws are mutually singular for every sufficiently large stage.
3. For the fixed centered sign supplied by the homogeneous reduction, two
   row words whose cells differ by one elementary shear are asymptotically
   orthogonal by ordinary twofold mixing.  Their displacement tends to
   `sqrt(2)`, rather than to zero.

The weak-null approximate invariant vectors in R-123 are approximate only
for the common one-dimensional Koopman shift.  Assigning commuting powers
of that shift to the root subgroups of `SL_d(Z)` violates the Steinberg
commutator relation unless every root subgroup acts trivially.  Passing to
a bundle over the shear orbit either gives an infinite-measure disjoint
union, or uses independent fibers and loses the synchronized defect.

The binary tensor-simplex/Ledrappier field makes the boundary sharp.  It is
invariant under every genuine simplex rerooting and has a deterministic (or
soft) top syndrome on the elementary simplex.  One elementary transvection
sends that cell to an iid cell and makes the syndrome coefficient exactly
zero.  The torsion tensor-parity model gives the same axis-line versus
oblique-line failure for every order.

Thus property `(T)` does not supply a new constraint from the currently
proved rerooting and affine-field data.  A continuation would first have to
construct an actual measure-preserving `SL_d(Z)` action and prove norm
almost-invariance under its elementary generators while retaining the
same-index cyclic defect.  That assertion is not a consequence of
rerooting; for the natural graph and row-word realizations it is false in
the strongest possible way.

---

## 1. Affine graph laws and the required Kazhdan premise

Work in the relation-free quotient of R-134.  Thus for some `d>=2` there
are homomorphisms

```text
alpha_m:Z^d -> Z
```

such that

```text
|alpha_m(g)| -> infinity       for every fixed 0!=g in Z^d.       (1.1)
```

At stage `m`, put

```text
Phi_m(x)_g=T^(alpha_m(g))x,
nu_m=(Phi_m)_*mu                    on X^(Z^d).                    (1.2)
```

For `A in GL_d(Z)`, let

```text
(R_A y)_g=y_(Ag).                                                  (1.3)
```

Then the exact covariance identity is

```text
(R_A)_*nu_m=nu_(alpha_m A).                                      (1.4)
```

It is covariance between two laws, not invariance of one law.  If
`nu_m=(R_A)_*nu_m` were known for a finite Kazhdan generating set, the maps
`R_A` would yield Koopman unitaries on one `L2(nu_m)`.  Formula (1.4) is
strictly weaker and normally gives mutually singular measures, as proved
in Section 3.

For the homogeneous sign reduction, write

```text
C={0,e_1,...,e_d},
P_(m,A)=product_(v in C) U^(alpha_m(Av))G,             |G|=1,
integral G dmu=0.                                      (1.5)
```

The original bad coefficient is `lim integral P_(m,I) dmu=rho!=0` after
the appropriate affine normalization.  A property-`(T)` argument would
need all of the following, on one Hilbert space and for one honest unitary
representation `pi_m` (or their Hilbert direct sum):

```text
the bad coefficient is detected by a unit vector xi_m;
max_(s in Q)||pi_m(s)xi_m-xi_m|| ->0                 (1.6)
```

for a fixed Kazhdan set `Q subset SL_D(Z)`, and the fixed vector produced
from (1.6) would have to contradict lower-order mixing.  Neither the
representation nor the second line of (1.6) follows from (1.1)--(1.5).

---

## 2. Rerooting generates a finite Weyl group

Put `v_0=0` and `v_i=e_i`, `1<=i<=d`.  For a permutation
`pi in S_(d+1)`, define the integer matrix `W_pi` by

```text
W_pi e_i=v_(pi(i))-v_(pi(0)),       1<=i<=d.                       (2.1)
```

### Lemma 2.1 (exact rerooting group)

The maps `W_pi` form a subgroup of `GL_d(Z)` isomorphic to `S_(d+1)`, and

```text
W_pi C=C-v_(pi(0)),
det W_pi=sgn(pi).                                      (2.2)
```

Consequently the orientation-preserving rerootings form the finite group
`A_(d+1) subset SL_d(Z)`.  No nontrivial elementary transvection belongs
to this group.

#### Proof

The differences `v_i-v_0` are a basis of the root lattice

```text
{(z_0,...,z_d) in Z^(d+1):sum_i z_i=0}.
```

Permuting the `d+1` coordinates gives (2.1), and composition gives
`W_pi W_sigma=W_(pi sigma)`.  The image of the vertex set is exactly the
translated vertex set in (2.2).  The determinant on the difference lattice
is the sign of the coordinate permutation.  The representation is
faithful.  Finally a nonidentity elementary transvection has infinite order
over `Z`, whereas this image is finite.  QED.

For the row word, (2.2) gives only

```text
P_(m,W_pi)=U^(-alpha_m(v_(pi(0)))) P_(m,I).            (2.3)
```

Thus its expectation is rerooting invariant, but the two vectors in (2.3)
are separated by a generally huge common shift and need not be close in
`L2(mu)`.  Moreover (2.3) concerns this one cell.  It does not imply
`(R_(W_pi))_*nu=nu` for the entire affine field.

Index translations are genuine symmetries of every `nu_m`, since
translating all lattice sites adds one common power of `T`.  Even if one
optimistically adjoins all simplex rerootings as global symmetries, the
resulting group is only

```text
Z^d semidirect S_(d+1),                                (2.4)
```

which is virtually abelian.  The actual affine extraction forces less:
only the translation subgroup is a symmetry of the whole law.

An elementary shear replaces one vertex by an integer affine combination
of two vertices.  It is a new `r`-point time configuration, not a
reordering or rerooting of the old configuration.  No lower-order mixing
hypothesis compares their two top coefficients.

---

## 3. Fixed elementary shears make graph laws mutually singular

We first record the graph-support obstruction independently of the chosen
observable.

### Lemma 3.1 (kernel singularity)

Let `alpha,beta:Z^d->Z` be homomorphisms with different kernels, and let
`nu_alpha,nu_beta` be the graph laws defined as in (1.2) for a nontrivial
mixing automorphism `T`.  Then

```text
nu_alpha perp nu_beta.                                  (3.1)
```

#### Proof

Choose `k in ker(alpha)\ker(beta)`.  Since `X` is standard Borel, the
diagonal is measurable, and so is

```text
D_k={y:y_0=y_k}.
```

Under `nu_alpha`, this event has probability one.  Under `nu_beta`, its
probability is

```text
mu{x:T^(beta(k))x=x}.                                  (3.2)
```

For every nonzero `q`, the fixed-point set of `T^q` is `T`-invariant.  It
therefore has measure zero or one.  Measure one would give `T^q=Id` modulo
null sets, which contradicts mixing on any set of measure strictly between
zero and one.  Hence (3.2) is zero.  QED.

### Corollary 3.2 (maximal displacement under a Kazhdan generator)

Let `E_ij=I+e_i e_j^t`, so that `E_ij e_j=e_j+e_i`.  Under (1.1), for every
fixed `i!=j` and all sufficiently large `m`,

```text
nu_m perp (R_(E_ij))_*nu_m.                            (3.3)
```

In particular `R_(E_ij)` is not a measure-preserving transformation of
`(X^(Z^d),nu_m)`.  The total-variation norm of the difference of the two
probability measures is `2`; their square-root/Hellinger vectors are
orthogonal and have distance `sqrt(2)`.

#### Proof

If `ker(alpha_m E_ij)=ker(alpha_m)`, the two nonzero rational linear forms
are proportional.  Since `E_ij` is unipotent, the proportionality scalar
must be one.  But

```text
(alpha_m E_ij-alpha_m)(e_j)=alpha_m(e_i),              (3.4)
```

which is nonzero eventually by (1.1).  Apply Lemma 3.1 and (1.4).  QED.

This also identifies the topology mismatch.  The event `D_(k_m)` detecting
the two graph laws uses a vector in the moving kernel; its location escapes
with `m`.  Cylinder convergence of `nu_m` controls every fixed `D_k`, but
not this moving event.  Property `(T)`, by contrast, needs norm
almost-invariance.  In every norm that sees total variation or Hellinger
distance, the displacement in (3.3) stays maximal.

At the limit, `R_A` always gives a unitary

```text
L2(A_*nu) -> L2(nu),                                   (3.5)
```

but it is a Koopman unitary on one `L2(nu)` only when `A_*nu=nu` (or at
least a nonsingular action after extra Radon--Nikodym data).  Affine
functoriality supplies (3.5), not that missing invariance.

---

## 4. The natural row words are orthogonal across every shear edge

The preceding singularity uses the entire graph field.  For the actual
fixed sign and the actual one-generator system there is an even shorter
calculation.

### Proposition 4.1 (shear-edge orthogonality)

Fix `A in GL_d(Z)` and `E_ij` as above.  For the unit row words in (1.5),

```text
<P_(m,A),P_(m,A E_ij)>
 =<G,U^(alpha_m(Ae_i))G> ->0.                          (4.1)
```

Consequently

```text
||P_(m,A E_ij)-P_(m,A)||_2^2 ->2.                     (4.2)
```

#### Proof

The two cells `AC` and `AE_ij C` have every vertex in common except that
`Ae_j` is replaced by `A(e_j+e_i)`.  In
`conjugate(P_(m,A))P_(m,AE_ij)`, all common unit-modulus factors cancel.
After removing a common power of `T`, the remaining integral is the
two-point coefficient in (4.1).  The vector `Ae_i` is fixed and nonzero,
so (1.1) and twofold mixing make it tend to zero.  Both row words have norm
one, which gives (4.2).  QED.

Thus the most literal candidate orbit vector is asymptotically regular,
not almost invariant, in each elementary-shear direction.  This conclusion
already uses the simultaneous fixed `T` and fixed `G`; it is not merely an
abstract joining countermodel.

R-123 produces a different kind of vector.  If

```text
xi_m=L_m^(-1)sum_(0<=t<L_m) U^t H_m,
```

then for fixed `q`

```text
||(U^q-I)xi_m||_2 <= 2|q| ||H_m||_2/L_m.              (4.3)
```

This is approximate invariance under the common shift that moves every
vertex of a row together.  An elementary shear moves only one vertex and
is transverse to (4.3).  There is no estimate converting (4.3) into small
displacement in (4.2).  Smoothing (4.2) by a slowly growing common-time
average creates `r+1`-cluster cross terms, which are not controlled by the
least-order induction hypothesis.  The tensor-simplex example in Section
7 shows that the invariant projection of the original cell may be nonzero
while that of the sheared cell is exactly zero.

---

## 5. The Steinberg relation forbids a cyclic Koopman extension

One might try to bypass coordinate reindexing by assigning the common
Koopman shifts directly to the elementary root subgroups.  This cannot
define the required group representation.

For distinct `i,j,k`, the elementary matrices in `SL_D(Z)`, `D>=3`, obey

```text
[E_ij(a),E_jk(b)]=E_ik(ab).                            (5.1)
```

### Lemma 5.1 (commuting-root obstruction)

Suppose a homomorphism from the elementary subgroup of `SL_D(Z)` to the
cyclic unitary group generated by `U` has

```text
pi(E_ij(n))=U^(n q_ij).                                (5.2)
```

If `U` has infinite order, then every `q_ij=0`.

#### Proof

All powers of `U` commute.  Applying (5.2) to (5.1), with `a=b=1`, gives
`U^(q_ik)=I`.  There is an intermediate index `j` for every ordered pair
`i!=k`, and infinite order gives `q_ik=0`.  QED.

A nontrivial mixing Koopman operator has infinite order.  The same proof
applies if the proposed root operators lie in any common abelian group of
commuting diagonal shifts.  Thus the `Z`-almost-invariant vectors in (4.3)
cannot be reinterpreted as Kazhdan vectors by naming several commuting
powers as elementary generators.

The same-index affine identities do not give an approximate representation
in operator norm.  They hold on selected moving cylinder words, and the
failure on a shear edge has the fixed size in (4.2).  Property `(T)` is a
theorem about honest unitary representations (or suitable uniformly
controlled variants); it cannot be applied to a collection of maps between
different `L2` spaces or to weak convergence of finitely many matrix
coefficients.

---

## 6. Orbit bundles do not repair the missing action

Let `Gamma=SL_d(Z)` and consider the orbit `{A_*nu:A in Gamma}`.

### 6.1 Disjoint-union bundle

On

```text
bigsqcup_(A in Gamma) (X^(Z^d),A_*nu)                 (6.1)
```

the group can permute the fibers covariantly.  If the orbit is infinite,
there is no invariant probability measure assigning the fiber of `nu`
positive mass: invariance gives every orbit fiber the same mass.  Counting
measure gives a valid infinite-measure representation, but it is outside
the probability problem.

The Hilbert version is the direct sum

```text
H=sum_A^direct L2(A_*nu).                              (6.2)
```

Left translation is unitary.  A vector supported in the original fiber,
or in the finitely many reroot fibers, is moved to an orthogonal fiber by a
generator leaving that finite set.  Making (6.2) almost invariant would
require spreading mass over almost-invariant finite subsets of the group.
For a Kazhdan group this is precisely what its spectral gap excludes.  The
property diagnoses the absence of the desired vector; it does not create
one from the bad coefficient.

### 6.2 Coindependent probability bundle

One may instead take independent copies over all `A in Gamma` and let
`Gamma` permute them.  This is an honest probability-preserving coinduced
action.  A centered cylinder in the identity fiber and its translate to a
different fiber are orthogonal.  More importantly, the same sample that
carried the synchronized affine cell has been replaced by independent
samples in different shear charts.  The top defect is no longer a
same-index object across the orbit.

### 6.3 Diagonal orbit coupling

The synchronization can be retained by taking one `y` and setting

```text
y_A=R_A y                 for all A.                  (6.3)
```

But the law of (6.3) is `Gamma`-invariant only if `A_*nu=nu` for every
`A`: inspecting the identity coordinate after translating by `A` gives
this necessity immediately.  Thus (6.3) restates the missing shear
invariance rather than proving it.

These are the probability-bundle versions of the synchronized/Fubini fork
in R-150: synchronization retains the defect but changes the law under a
shear; independent indexing gives an invariant action but erases the
defect.

---

## 7. Exact Ledrappier/tensor-simplex stress

Let

```text
R=F_2[u_1^(+-1),...,u_d^(+-1)],
p=1+u_1+...+u_d,                                      (7.1)
```

and let `lambda_p` be Haar measure on the principal algebraic field with
dual module `R/(p)`.  For a finite binary character with Laurent polynomial
`q`,

```text
integral chi_q d lambda_p = 1_(q in (p)).              (7.2)
```

The elementary simplex `C` has character polynomial `p`, hence

```text
integral product_(v in C)(-1)^(y_v) d lambda_p=1.      (7.3)
```

Every proper subset of `C` is iid fair.

### Lemma 7.1 (reroot invariance, shear annihilation)

Every reroot matrix `W_pi` from Section 2 preserves `lambda_p`.  On the
other hand, let `E` send `e_d` to `e_d+e_1` and fix the other basis
vectors.  Then the `E C` marginal of `lambda_p` is iid product and

```text
integral product_(v in EC)(-1)^(y_v) d lambda_p=0.     (7.4)
```

#### Proof

The monomial substitution belonging to `W_pi` sends `p` to a Laurent
monomial multiple of `p`, because it merely chooses another vertex of `C`
as origin and permutes the vertices.  It therefore preserves the principal
ideal and its Haar field.

The polynomial of `EC` is

```text
p_E=1+u_1+...+u_(d-1)+u_1u_d.                         (7.5)
```

Modulo `p`, one has `u_d=1+u_1+...+u_(d-1)`, so

```text
p_E=u_d(1+u_1)!=0       in R/(p).                      (7.6)
```

The quotient is a localization of a Laurent polynomial domain, so the
last inequality is valid.

There is in fact no nonzero relation supported in any subset of `EC`.
Indeed, if such a polynomial `q` were `ph`, its Newton polytope would be

```text
Newt(q)=Newt(p)+Newt(h).                               (7.7)
```

It would contain a translate of the standard unimodular simplex while
being contained in the equally voluminous transvection image `E Newt(p)`.
The two full-dimensional polytopes would have to be equal, forcing
`Newt(h)` to be a point and `EC` to be a translate of `C`.  An elementary
transvection does not have that property.  A lower-dimensional support is
even more plainly impossible in (7.7).  Haar duality now gives the iid
marginal and (7.4).  QED.

Thus the rerooting group is a genuine symmetry in this stress model, while
one Kazhdan generator changes the marked cell law by total variation
`1/2`: it changes the uniform parity law on `r=d+1` bits into the uniform
product law.  Its top row word has `L2` distance `sqrt(2)` from the sheared
word.

For any `0<theta<1`, the mixture

```text
lambda_theta=theta lambda_p+(1-theta)lambda_product   (7.8)
```

has all proper `C` marginals product, coefficient `theta` on `C`, and the
product marginal on `EC`.  It retains stationarity and every reroot
symmetry, so the failure is not confined to a deterministic norm-one
endpoint.  Taking independent copies over an internal time `t in Z` gives
an `X=(F_2)^Z`-valued field whose diagonal internal transformation is a
Bernoulli mixing shift.  All conclusions above then hold processwise.

R-134 further shows that every prescribed finite collection of these
rerooted and sheared diagrams has finite-state mixing cyclic
approximations.  Since a Kazhdan set is finite, no argument based only on a
finite list of affine cylinder laws and stagewise cyclicity can manufacture
the missing norm almost-invariance.  It must use a new cross-stage identity
from one fixed `T` and one fixed `G`.

### 7.2 Tensor-parity axis stress for every order

The R-104/R-118 model gives the same obstruction in a different algebraic
geometry.  For `r>=3`, on

```text
Gamma_0=direct-sum_m Z/rZ
```

there is one stationary centered sign `G` and bad axis rows

```text
{0,e_m,...,(r-1)e_m}
```

with coefficient `rho`, while every family of fewer than `r` distinct
sites is iid.  Rerooting on an axis merely translates the same cyclic line,
so all row words and all rerooted Gram identities are preserved exactly.

At a two-direction finite stage the Haar code is `W tensor W`, where

```text
W={z in F_2^r:sum_j z_j=0}.                            (7.9)
```

The parity of every coordinate-axis line is deterministic.  The parity of
the oblique line `{(j,j):j in Z/rZ}` is nonconstant: choose even-weight
vectors

```text
w=(1,1,0,...),        w'=(1,0,1,0,...),
```

so that `w tensor w' in W tensor W` has diagonal pairing
`sum_j w_jw'_j=1`.  Therefore an elementary transvection sending an axis
to this oblique line changes its top coefficient from `rho` to zero.  The
iid soft noise in the R-104 construction does not change that conclusion.

This stress satisfies stationarity, a fixed observable, lower-order
mixing, rerooting, and the complete Gram/cocycle package.  It misses only
the powers of one infinite-order generator.  In particular no abstract
tensor, positivity, or rerooting identity supplies shear almost-invariance.

---

## 8. Dimension, quantifier, and property-`(T)` audit

1. **Rank.**  If the relation-free affine rank is below three, ordinary
   property `(T)` of `SL_d(Z)` is unavailable.  Adding dummy affine axes or
   conditional replicas does not propagate the bad coefficient to shears
   involving those axes.  Tensoring the Ledrappier field with iid unused
   axes gives an explicit failure: a shear into a dummy direction kills the
   marked syndrome.
2. **The triple case.**  A least failure at `r=3` naturally gives rank at
   most two, and `SL_2(Z)` does not have property `(T)`.  Embedding the
   plane in `SL_3(Z)` introduces exactly the uncontrolled dummy shears from
   item 1.
3. **Signs and ordering.**  Lemma 3.1 and Proposition 4.1 use only absolute
   escape of a fixed nonzero integer form.  They allow negative,
   interlaced, and unordered original times.
4. **Fixed versus moving shears.**  Property `(T)` uses a fixed finite
   Kazhdan set.  Smith normalization supplies matrices depending on `m`.
   Conjugating a Kazhdan set by those matrices would still require an
   actual representation and control of moving cylinder tests, neither of
   which affine compactness provides.
5. **Weak versus norm convergence.**  Weak-null almost invariance under
   `U` in R-123 is a norm statement for one fixed generator.  Affine laws
   converge only on fixed cylinders, while the graph-support discriminator
   in Section 3 moves.  Property `(T)` cannot exchange these topologies.
6. **Invariant vector versus contradiction.**  Even if an artificial
   shear action were installed, a property-`(T)` fixed vector is not by
   itself a contradiction.  One must prove that it lies in a factor killed
   by lower-order mixing or that the relevant representation has no fixed
   vectors.  Neither is part of the affine extraction.  The coinduced
   action has the needed spectral gap but no almost-invariant defect vector;
   the synchronized action has the defect but no invariant probability.
7. **Banach replacements.**  Total variation gives maximal shear
   displacement in (3.3), and the row-word Hilbert norm gives (4.2).
   Passing to a uniformly convex Banach representation cannot repair the
   absent action or turn weak cylinder convergence into norm convergence.

---

## 9. Approach-family ledger

### Proposed mechanism

Use all rerooted affine charts of a least-order bad row to realize elementary
shears on one probability space, turn the slow weak-null vectors into
almost-invariant vectors for `SL_D(Z)`, and apply Kazhdan spectral gap to
obtain a fixed lower-order factor.

### Strongest proved lemmas

1. The exact rerooting matrices form only the finite Weyl group
   `S_(d+1)` (Lemma 2.1).
2. Every fixed elementary shear makes the relation-free finite-stage graph
   law mutually singular to its pushforward (Lemma 3.1 and Corollary 3.2).
3. On the actual fixed mixing `T` and fixed homogeneous sign `G`, adjacent
   shear row words are asymptotically orthogonal (Proposition 4.1).
4. Commuting Koopman powers cannot satisfy the elementary Steinberg
   relations nontrivially (Lemma 5.1).
5. The Ledrappier/tensor-simplex and tensor-parity models preserve every
   genuine rerooting while a single transvection annihilates the top
   syndrome (Section 7).

### Exact unresolved step and strength

One would need a construction, peculiar to the simultaneous fixed-`T`,
fixed-`G` off-diagonal origin, of an honest probability-preserving
`SL_D(Z)` action and nonzero vectors satisfying (1.6), together with a proof
that the Kazhdan fixed vector contradicts lower-order mixing.  Coordinate
reindexing, graph laws, row words, slow common shifts, disjoint orbit
bundles, and coinduction all fail one of these requirements explicitly.

Such a construction would already give a least-order contradiction (and
would still need a separate treatment of rank below three), so it is at
least theorem-strength and in its stated group-action form stronger than
the original assertion.  Calling the missing step “compatibility of all
rerootings” does not weaken it.

### Stress tests

* exact finite-stage cyclic graph measures and their moving kernels;
* homogeneous sign row words on the original `Z`-system;
* the principal binary tensor-simplex field, including a soft mixture and
  an internal Bernoulli time;
* the R-104 tensor-parity axis/oblique-line code at every order;
* disjoint-union, direct-sum, coinduced, and synchronized orbit bundles;
* the `r=3` embedding into a dummy third direction.

### Remaining adversarial objection

Any future group-rigidity proposal must display the group law, one invariant
probability law, and a quantitative norm estimate for every generator of a
fixed Kazhdan set.  Affine functoriality between different laws, equality of
one rerooted cell coefficient, weak convergence on fixed cylinders, or
approximate invariance under the common `Z` shift supplies none of these.
The elementary-shear tests above must be answered rather than bypassed by a
change of topology.

**Status:** the Kazhdan/shear route is blocked at the construction of the
representation and its almost-invariant vector.  The obstruction is
strictly before any application of property `(T)` and is witnessed both by
the literal finite-stage graph origin and by exact algebraic stress models.
