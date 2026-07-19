# R-283 — Stationary cocycle sampling, fixed-anchor tightness, and the row-shape barrier

## 0. Outcome

Put `r=s+1` and suppose that `r` is a least failed order.  The
conditional-replica construction of R-272 produces two physical rows

```text
(p_i(a_m))_(1<=i<=s),       (p_i(b_m))_(1<=i<=s)              (0.1)
```

on the same source orbit.  Their rolewise relative gaps are

```text
Delta_i(m)=p_i(b_m)-p_i(a_m).                                (0.2)
```

This note tests whether a stationary random clock or a monomial extension
can turn (0.1) into one fixed order-`s` power row while retaining the
common source anchor.

There are four exact conclusions.

1. A signed stationary cocycle skew product does inherit order-`s`
   mixing from its base and from `T`, provided that every physical cocycle
   difference tends to infinity in probability.  This gives the precise
   legitimate inheritance theorem for the proposed auxiliary system.
2. In every **fixed probability auxiliary system which retains a common
   orbit anchor**, the relative displacement between two reads of a fixed
   role observable is a fixed integer-valued random variable `R_i`.
   Stationarity gives

   ```text
   P(R_i o S^(n_i(m))=Delta_i(m))=P(R_i=Delta_i(m)).           (0.3)
   ```

   Therefore this probability tends to zero whenever
   `|Delta_i(m)|->infinity`.  The same is true with any fixed finite error
   set.  A countably branched observable cannot compensate for the loss:
   the `L2` mass of its branch over an escaping displacement tends to
   zero.  Thus a uniformly positive exact selector forces every relative
   row shape to be bounded and, after a subsequence, fixed.  That is the
   fixed-affine/fixed-role-shift case already covered by R-277.
3. The premise in item 2 is essential.  The canonical finite graph pair
   at stages `(a_m,b_m)` has deterministic displacement which changes
   with `m`; it is a triangular array of measures, not one stationary
   displacement variable on one fixed probability space.  Packaging the
   stages in a disjoint probability mixture gives stage masses tending to
   zero.  Compactifying the displacement by an infinity point gives the
   product joining at infinity, where the common anchor is lost.  Hence
   the theorem blocks stationary packaging but is not circularly applied
   to the original triangular graph limit.
4. Poincare recurrence or stationarity alone cannot supply a stronger
   row-shape theorem.  On the dyadic odometer there is, for every prescribed
   sequence `t_m in Z^q`, an explicit stationary ergodic cocycle such that

   ```text
   P(A_(2^m)=t_m)=1/2,                                      (0.4)
   ```

   and any `s` distinct prescribed occurrences have joint probability
   `2^(-s)`.  For sufficiently superdoubling positive targets all
   increments may be positive.  The odometer is not mixing, so the
   corresponding skew product retains a nonmixing factor and cannot be
   used for order descent.

The remaining possible mechanism would have to be nonstationary at the
replica scale, or replace literal common-orbit reads by a genuinely new
origin-sensitive operation.  A fixed stationary cocycle/monomial system
cannot preserve simultaneously a positive amount of the common anchor
and an escaping rolewise replica gap.

All cocycles below are two-sided and all times may be negative.

---

## 1. Signed stationary clocks and the exact inheritance theorem

Let `(Omega,F,P,sigma)` be an invertible probability automorphism and let

```text
D=(D_1,...,D_q):Omega->Z^q
```

be measurable.  Define the two-sided additive cocycles

```text
A_a(n,omega)=sum_(j=0)^(n-1) D_a(sigma^j omega),       n>0,
A_a(0,omega)=0,
A_a(n,omega)=-sum_(j=n)^(-1) D_a(sigma^j omega),       n<0.  (1.1)
```

Thus

```text
A_a(n+k,omega)=A_a(n,omega)+A_a(k,sigma^n omega).      (1.2)
```

On `(X^q times Omega,mu^q times P)` put

```text
S((x_a)_a,omega)
 =((T^(D_a(omega))x_a)_a,sigma omega).                 (1.3)
```

This is invertible and measure preserving.

### Definition 1.1 (properness of the clock at order `s`)

The vector cocycle is `s`-proper if, for every sequence of integer
`s`-tuples `(n_0(m),...,n_(s-1)(m))` satisfying

```text
min_(i<j)|n_i(m)-n_j(m)|->infinity,
```

one has

```text
P{min_(a,i<j)
   |A_a(n_i(m),omega)-A_a(n_j(m),omega)|<K}->0          (1.4)
```

for every fixed `K`.

### Theorem 1.2 (order inheritance for stationary random clocks)

If `sigma` and `T` are mixing of order `s` and the cocycle is `s`-proper,
then `S` is mixing of order `s`.

#### Proof

It suffices first to use product functions

```text
F_i(x,omega)=h_i(omega) product_(a=1)^q f_(i,a)(x_a),  (1.5)
```

bounded by one.  Conditional on `omega`, their correlation at the times
`n_i` is

```text
product_a int_X product_i
 f_(i,a)(T^(A_a(n_i,omega))x)dmu(x),                  (1.6)
```

multiplied by `product_i h_i(sigma^(n_i)omega)`.

For the fixed finite family of functions in (1.6), sequential order-`s`
mixing is equivalent to the uniform assertion that the correlation error
is at most `epsilon` whenever the minimum physical gap is at least a
sufficiently large `K`.  Otherwise one could select a violating tuple for
each `K`.  On the event complementary to (1.4), every factor in (1.6) is
therefore uniformly close to the product of its means.  The exceptional
event has probability tending to zero.  After integration in `omega`,
mixing of order `s` for `sigma` gives the product of the means of the
`h_i`.  This proves the result for (1.5).

Finite linear combinations of (1.5) are dense in bounded functions on
the product space.  Replacing one test at a time changes every moving
correlation by at most its `L1` approximation error, uniformly in all
signed time tuples.  The same telescoping estimate controls the product
of the means.  The result follows for indicators.  QED.

If `D_a>=1` almost surely for every `a`, then

```text
|A_a(n)-A_a(k)|>=|n-k|,                                (1.7)
```

so properness is deterministic.  If `D_a` is integrable and has nonzero
mean, the two-sided ergodic theorem gives properness in probability.  No
integrability is used in Theorem 1.2 itself.

The base hypothesis is necessary for this route: `Omega` is a factor of
`S`.  Hence a nonmixing stationary increment system can never yield a
mixing auxiliary automorphism through (1.3).

---

## 2. Vanishing bridge cells and the graphical null ideal

The following elementary estimate records why an exact bridge cell of
vanishing mass cannot carry a bounded defect.

### Lemma 2.1 (no normalization of a vanishing selector)

Let `E_m` be events and let `Z_m` be uniformly bounded random variables.
Then

```text
|E(1_(E_m)Z_m)|<=sup_m ||Z_m||_infinity P(E_m).        (2.1)
```

Consequently a bridge selector with `P(E_m)->0` contributes zero to an
ordinary correlation.  Dividing by `P(E_m)` either makes the test depend
on `m` or makes its norm unbounded; neither operation is licensed by
mixing for fixed measurable sets.

There is a more intrinsic version using R-275.  Let `G=Z^r/Z(1,...,1)`
and let `phi in c_0(G)` be a fixed detector of a nonproduct pure-top graph
cluster.  If `(rho_m)` are probability measures on `G` such that

```text
rho_m(F)->0 for every finite F subset G,                      (2.2)
```

then

```text
sum_(g in G) rho_m(g)phi(g)->0.                              (2.3)
```

Indeed, choose finite `F` so that `|phi|<epsilon` off `F`; the part on
`F` tends to zero and the other part is at most `epsilon`.  In particular,
`sup_g rho_m({g})->0` implies (2.2).  Thus a diffuse stationary-clock
error distribution averages a graphical defect into the null ideal.  A
nonvanishing atom is not by itself a proof—it can still be cancelled by
the other cells—but some nonescaping mass is necessary for this literal
sampling mechanism.

---

## 3. Fixed-anchor tightness

The central point does not require mixing.

### Theorem 3.1 (stationary relative-gap obstruction)

Let `(Z,H,nu,S)` be a probability automorphism.  Suppose a fixed role
observable reads two points on one `T`-orbit at measurable finite offsets

```text
C_(i,1),C_(i,2):Z->Z.
```

At auxiliary time `n`, their relative physical displacement is

```text
R_i(S^n z),       R_i=C_(i,2)-C_(i,1).                       (3.1)
```

For arbitrary integers `Delta_i(m)` and `n_i(m)`, let `E_m` be any event
on which the two reads at role `i` have relative displacement exactly
`Delta_i(m)`.  Then

```text
nu(E_m)<=nu{R_i=Delta_i(m)}.                                (3.2)
```

If `|Delta_i(m)|->infinity`, the right side tends to zero.  More generally,
for every fixed finite `K subset Z`,

```text
nu{R_i o S^(n_i(m)) in Delta_i(m)+K}->0.                    (3.3)
```

#### Proof

The inclusion defining (3.2), followed by invariance of `nu`, gives

```text
nu(E_m)<=nu{R_i o S^(n_i(m))=Delta_i(m)}
        =nu{R_i=Delta_i(m)}.
```

The fibers of an integer-valued random variable are disjoint, so their
probabilities tend to zero along every sequence of distinct values.  The
finite-error statement is the same argument applied to the finite union
of fibers; tightness of a probability measure on `Z` makes its mass in a
translate of a fixed finite set tend to zero.  QED.

For the scalar skew product

```text
S(x,omega)=(T^(D(omega))x,sigma omega),                       (3.4)
```

a fixed local paired read has the form

```text
F_i(x,omega)=H_i(omega)
 G(T^(C_(i,1)(omega))x)G(T^(C_(i,2)(omega))x).        (3.5)
```

At time `n`, the two absolute exponents are

```text
A(n,omega)+C_(i,a)(sigma^n omega),       a=1,2,       (3.6)
```

and their difference is precisely (3.1).  The random common clock cancels
from the relative gap.  Thus no choice of stationary signed increments,
including a nonintegrable choice, evades Theorem 3.1.

### Corollary 3.2 (uniform exact occurrences force a fixed row shape)

Suppose a fixed anchored auxiliary system realizes the paired table (0.1)
on events `E_m` with `inf_m nu(E_m)>0`.  Then every sequence
`Delta_i(m)` is bounded.  After one subsequence, all finitely many of them
are constant.  The two rows consequently differ only by fixed role
pre-shifts, the case licensed—and already arithmetically classified—by
R-277.

For the superlacunary antichain of R-277, every pair of distinct late rows
has an escaping nonreference relative gap.  Hence its exact occurrence
mass in any fixed anchored stationary sampler tends to zero.

### 3.1 Countably many branches do not help

Let a fixed `F in L2(nu)` be decomposed over the disjoint displacement
fibers,

```text
F=sum_(k in Z) F 1_{R=k}.                                  (3.7)
```

Then

```text
sum_k ||F 1_{R=k}||_2^2=||F||_2^2,                         (3.8)
```

so `||F1_{R=k_m}||_2->0` for every escaping sequence `k_m`.
If all other tests are bounded, Cauchy--Schwarz shows that the part of a
correlation carried by this branch tends to zero.  An unbounded fixed test
is first truncated in `L2`.  Thus assigning a different countable branch
to every replica scale does not restore a fixed positive signal.

A still simpler version applies to a stationary scale label `J`.  Distinct
scale labels have probabilities summing to at most one, hence the masses
of labels escaping to infinity tend to zero.  This is the probability
counterpart of the escaping-coordinate `L2` loss in R-277.

---

## 4. Finite-cylinder form of the obstruction

Pass, as in R-272, to the stationary process factor generated by the fixed
bounded observable `G`:

```text
A_G=sigma(G o T^k:k in Z).                                (4.1)
```

Every fixed bounded observable in this factor is approximable in `L1` by
a function of a finite window `(G o T^e)_(e in E)`.  Under the scalar
sampler (3.4), a finite-window role test at auxiliary time `n_i` reads only

```text
{A(n_i,omega)+e:e in E_i},                               (4.2)
```

where `E_i` is fixed.  Its internal differences lie in the fixed finite
set `E_i-E_i`.  Replacing the original fixed role test by this cylinder
changes every order-`s` correlation by at most the chosen `L1` error,
uniformly in all moving signed times.

Consequently an arbitrary fixed process observable cannot conceal a
positive-norm family of literal paired reads whose internal gaps escape:
after a finite-window approximation those gaps are absent, while the
discarded tail has arbitrarily small uniform correlation norm.  This is
the measurable-cylinder version of (3.8).  It does not assert that two
different higher-correlation arrays can never have the same numerical
limit by accidental cancellation; it proves the required no-go for an
**exact common-anchor encoding** of the conditional replicas.

The same dichotomy holds for an anchored monomial coordinate extension.
On its one-orbit component, the relative locations of any two fixed reads
form a stationary integer-valued displacement and Theorem 3.1 applies.
On an independent-coordinate component the two replica sources are
independent, so the common-anchor coefficient `||q||_2^2` is absent.

---

## 5. Graph compactification and the canonical triangular array

For `k in Z` write

```text
gamma_k=(id,T^k)_*mu,       gamma_infinity=mu times mu.      (5.1)
```

Twofold mixing says that `gamma_k->gamma_infinity` as `|k|->infinity`.
Thus `k |-> gamma_k` extends continuously to the one-point
compactification `Z union {infinity}`.

A fixed probability packaging of common-orbit source pairs has a
stationary displacement law `pi` on this compactification.  For distinct
escaping finite displacements `k_m`,

```text
pi({k_m})->0.                                               (5.2)
```

Mass at `infinity` has source law `mu^2`.  Conditional on that component,
the two replica correlations factorize; along separated order-`s` rows
they have the product limit by the least-order hypothesis.  Hence the
infinity component cannot carry the conditional-square coefficient.

This statement must not be misapplied.  At two finite graph stages the
canonical construction starts from

```text
gamma_(d_m),       d_m=p_(i_*)(b_m)-p_(i_*)(a_m),             (5.3)
```

and then tests it with powers which also depend on `m`.  The measure in
(5.3) changes with `m`; there is no fixed random variable `R` whose law is
stationary through the triangular array.  Weak convergence
`gamma_(d_m)->mu^2` is not uniform for the simultaneous moving tests.  It
is exactly this nonuniformity which stores `||q||_2^2`.

If one tries to make (5.3) one fixed probability system by taking a
disjoint union of the stages, their weights form a summable sequence and
hence tend to zero.  If one adds the limit stage, it has displacement
`infinity` and product source law.  Therefore Theorem 3.1 applies to every
proposed **fixed stationary packaging**, but not directly to the original
stage-dependent off-diagonal measures.  No circular uniqueness of the
graph limit is being assumed.

This is also the exact relation with the `c_0` null ideal of Section 2:
finite graph spikes may survive on a triangular diagonal, while every
fixed probability averaging which sends their displacement mass to
infinity erases them.

---

## 6. An integrable asymptotic row-shape theorem

There is a complementary rigidity statement for integrable vector
increments.

### Proposition 6.1 (positive-mass targets are asymptotically rank one)

Let `sigma` be ergodic, let `D in L1(P;Z^q)`, and put

```text
d=int D dP in R^q.
```

Let `|n_i(m)|->infinity` and let `v_i(m) in Z^q`.  If

```text
inf_m P{A(n_i(m),omega)=v_i(m) for every i}>0,               (6.1)
```

then, for every `i`,

```text
v_i(m)/n_i(m)->d.                                           (6.2)
```

#### Proof

The two-sided ergodic theorem gives `A(n,omega)/n->d` in probability as
`|n|->infinity`.  If (6.2) failed for one role, then along a subsequence
its distance from `d` would exceed some `epsilon>0`.  The event in (6.1)
would be contained in

```text
{|A(n_i(m))/n_i(m)-d|>=epsilon},
```

whose probability tends to zero, a contradiction.  QED.

For two replicas, (6.2) says that the target exponent columns lie
asymptotically on the fixed ray spanned by `(d_1,d_2)`.  When one mean is
nonzero it forces all rolewise exponent ratios to have the same limit.
This excludes constant-mass encoding of the superlacunary affine
antichain for every integrable clock.  It is only an asymptotic statement,
not the exact affine identity required to invoke mixing without a rate.
Nonintegrable stationary clocks require Theorem 3.1 rather than (6.2) for
the fixed-anchor obstruction.

---

## 7. Exact odometer stress: stationarity and recurrence are insufficient

The following construction refutes any proposed row-shape rigidity theorem
which assumes only stationary ergodicity of the increments.

Let `Omega=Z_2` be the compact group of dyadic integers with Haar measure,
and let

```text
sigma x=x+1.                                                (7.1)
```

This odometer is ergodic.  Let `(t_m)_(m>=0)` be an arbitrary sequence in
`Z^q`.  Define vectors `(a_m)` recursively by

```text
a_0=t_0,
a_(m+1)=t_(m+1)-2t_m+a_m.                                  (7.2)
```

For Haar-almost every `x`, put

```text
v(x)=nu_2(x+1),       D(x)=a_(v(x)).                        (7.3)
```

The exceptional point `x=-1` has measure zero.  Thus `D` is a finite
integer vector almost surely and defines a stationary ergodic increment
process.

### Proposition 7.1 (arbitrary targets with a uniform atom)

For the cocycle of (7.3),

```text
P{A(2^m,x)=t_m}=1/2                                        (7.4)
```

for every `m`.  For distinct `m_1,...,m_s`, the displayed equalities hold
simultaneously on an event of measure `2^(-s)`.

#### Proof

Among the `2^m` consecutive dyadic integers

```text
x+1,x+2,...,x+2^m
```

there are exactly `2^(m-k-1)` terms of dyadic valuation `k` for every
`k<m`, and exactly one term divisible by `2^m`.  Write that term as
`2^m q_m(x)`.  Hence

```text
A(2^m,x)=C_m+a_(m+nu_2(q_m(x))),
C_m=sum_(k=0)^(m-1)2^(m-k-1)a_k.                            (7.5)
```

Writing `x=l+2^m z`, `0<=l<2^m`, shows that `q_m(x)=z+1`.
Consequently `q_m(x)` is odd exactly when the `m`-th binary digit of `x`
is zero.  These events are independent for distinct `m` and each has
measure `1/2`.

On `{q_m odd}`, (7.5) becomes `C_m+a_m`.  The recursion (7.2) is equivalent
to

```text
t_m=C_m+a_m
```

for every `m` (induction, using `C_(m+1)=2C_m+a_m`).  This proves (7.4)
and its simultaneous version.  QED.

If every coordinate satisfies `t_0>=1` and

```text
t_(m+1)>=2t_m
```

coordinatewise, then (7.2) makes every `a_m>=1`.  Thus the increments can
be positive and the physical cocycle is deterministically proper, while
the target sequence can grow arbitrarily fast.

There is no contradiction with Proposition 6.1: such a superdoubling
choice is nonintegrable.  More importantly, the odometer is not mixing; it
has nontrivial dyadic eigenvalues.  Every skew product (1.3) has the
odometer as a factor and is therefore not even twofold mixing.  The
construction proves that Poincare recurrence, multiple recurrence, and
stationary ergodicity cannot force affine row shapes.  The mixing of the
auxiliary base and the fixed-anchor tightness premise must both be kept in
the ledger.

By assigning a countable list of desired two-replica row vectors to
distinct indices `m`, Proposition 7.1 realizes any prescribed finite
number `s` of them with the uniform joint mass `2^(-s)`.  This includes
signed targets.  It still supplies no admissible order-`s` auxiliary
system.

---

## 8. Quantifier and circularity audit

1. Theorem 1.2 treats arbitrary signed auxiliary rows.  Properness is in
   probability jointly over every physical coordinate; no almost-sure or
   Cesaro replacement is made.
2. The base mixing hypothesis is explicit.  It is not inferred from the
   skew product, except in the necessary factor direction.
3. Theorem 3.1 assumes one fixed probability system, fixed role
   observables, and a measurable finite integer displacement.  Those are
   exactly the premises of stationary common-anchor packaging.
4. The canonical graph measures form a triangular array and are expressly
   excluded from the premise of Theorem 3.1.  No uniform weak convergence
   against their moving tests is asserted.
5. A displacement at infinity means product source law by twofold mixing;
   it is not treated as a finite orbit point or assigned an artificial
   anchor.
6. Vanishing selector mass is used only for bounded correlations.  Fixed
   `L2` tests are truncated before the estimate; no row-dependent
   normalization is allowed.
7. The finite-cylinder approximation error is uniform under every moving
   power because the transformation is measure preserving.
8. Proposition 6.1 gives only asymptotic rank one and is not silently
   upgraded to exact affine congruence.
9. The odometer example is an adversarial stationary model, not a
   counterexample to multiple mixing.  Its failure of the auxiliary
   inheritance premise is explicit.
10. The `c_0` averaging lemma is used only for random translations of a
    fixed graphical detector.  It is not claimed to classify all
    off-diagonal limits.

## 9. Registry verdict

The strongest new lemma is Theorem 3.1: a fixed stationary
common-anchor sampler has a tight stationary relative-gap distribution,
so an escaping two-replica row shape can occur only on a vanishing-mass
cell.  Countable branching and arbitrary fixed process observables do not
repair the loss because of `L2`/finite-cylinder approximation.  Combined
with Theorem 1.2, this closes the stationary-cocycle and anchored monomial
version of the R-272 order-drop proposal.

The exact unresolved alternative is strictly more origin-sensitive: use
the canonical triangular array of changing graph measures without
packaging its stages into one stationary probability displacement, while
nevertheless producing one fixed lower-order observable and one fixed
auxiliary automorphism.  Doing so would have to defeat the summable-stage
mass and product-at-infinity dichotomy proved above.  Merely invoking
Poincare recurrence cannot do this, by Proposition 7.1.

