# R-100: hyperfinite uniform selectors and standardization

## 0. Scope and outcome

This branch tests a precise response to the countable-weight losses in
R-065 and R-091.  Instead of assigning row `m` a standard probability
`b_m->0`, put `H` row labels on one hyperfinite cycle and give every label
the internal mass `1/H`.  An infinite hyperinteger `H` has no last standard
scale, so the uniform average samples only tail rows and can retain a bad
limit with total mass one.

That idea works algebraically.  If

```text
q_m=product_(i=1)^(r-1) U^(n_i(m))f_i,
c_m=<f_0,q_m> ->c!=0,                                  (0.1)
```

then on a Loeb-uniform label `M` the fixed bounded observable

```text
Q(M,x)=q_M(x)                                           (0.2)
```

has `<f_0,Q>=c`.  Rotating the label while holding `x` fixed even gives
the same nonzero coefficient at every standard time.  Thus the hyperfinite
uniform selector really does remove the numerical atom attenuation.

It does not produce a mixing extension.  The exact conclusions are these.

1. The Loeb action of a hyperfinite cycle is not ergodic.  A half-cycle has
   infinitesimal boundary and becomes a nontrivial invariant Loeb set.  A
   macroscopic step gives a circle rotation factor, and nested cycles give
   the usual compact/odometer obstruction.
2. Every standard `N`-valued quotient of the uniform selector has an
   ordinary probability vector `(b_m)`, hence `b_m->0`.  The uniform label
   itself is nonstandard almost surely.  Therefore exposing a standard row
   index restores countable-weight attenuation.
3. Normalized singleton indicators and rare-cell amplitudes do not repair
   the descent.  They either vanish for bounded observables or fail Loeb
   `S`-integrability/uniform integrability.  Their Hilbert nonstandard hull
   can produce a regular representation and a mixing Gaussian system, but
   pointwise multiplication and the `r`-fold signal do not pass to that
   hull.
4. For a standard skew product

   ```text
   S_a(omega,x)=(R omega,T^(a(omega))x),                (0.3)
   ```

   with `T` nontrivial mixing, there is an exact criterion:

   ```text
   S_a is mixing
   iff R is mixing and |A_k|->infinity in probability, (0.4)
   ```

   in both time directions.  Sufficiency needs no independence between the
   cocycle and the label.  Necessity follows from a Rokhlin-set test.
5. For selector-dependent row observables the residual displacement is

   ```text
   D_k=A_k+b(R^k omega)-b(omega).                       (0.5)
   ```

   The complete coefficient formula is given in Theorem 5.1.  Setting
   `D_k=0` preserves the bad row average, but makes the cocycle a gauge and
   exposes an invariant core.  If `D_k` escapes, the skew product is mixing
   and every coefficient of two fixed bounded observables vanishes.
6. Random or sofic colorings can give a Bernoulli factor of the Loeb cycle,
   but that factor forgets absolute row identity.  Independent scenery then
   matches a prescribed hyperfinite label with probability `1/H`; shared
   scenery is an invariant core.  Adjoining a schedule observable which
   retains a nondecaying coefficient simply enlarges the factor to a
   nonmixing one.
7. A zero-type counting-cell base followed by Gaussian or Poisson suspension
   has the same dichotomy.  Bounded rare-cell interactions are `O(1/H)`.
   Aligning all `H` cells with total mass one creates a non-zero-type overlap;
   compensating one cell by an unbounded amplitude loses uniform
   integrability.

There is also a genuine standard mixing construction.  With a standard
countable label law `(b_m)`, an iid label shift times `T`, and the fixed
observable `q_(L_0)`, the zero-time coefficient can be arbitrarily close to
`c`.  At lag `k` it is exactly `<f_0,U^k Q_b>`, where
`Q_b=sum_m b_mq_m`, and tends to zero by twofold mixing.  This is a
constructed twofold-mixing extension, not a contradiction.

The final verdict is a no-stationary-uniform-selector theorem for the
audited architectures.  Uniform hyperfinite transport retains the schedule
only in a nonmixing Loeb/gauge sector.  Standard mixing descent either
groups the labels into weights tending to zero, discards the absolute row
identity, or makes the residual displacement escape and hence erases the
fixed coefficient.  A route beyond this theorem would need a non-skew,
non-regenerative coherent action whose mixing is proved independently of
the desired coefficient.

## 1. Least-order input and the hyperfinite average

Let `T` be a nontrivial mixing probability automorphism and `U f=f o T`.
At a least failed order `r>=3`, after a common translation and a subsequence,
take bounded centered witnesses with

```text
n_0(m)=0,
min_(i!=j)|n_i(m)-n_j(m)| ->infinity,
q_m=product_(i=1)^(r-1)U^(n_i(m))f_i,
c_m=<f_0,q_m> ->c!=0.                                 (1.1)
```

The times may have arbitrary signs.  Invertibility of `T` is the only fact
needed to normalize one time to zero.

After Banach--Saks thinning, as in R-094, assume also

```text
N^(-1)sum_(m=1)^N q_m ->F strongly in L^2,
<f_0,F>=c.                                             (1.2)
```

Lower-order mixing gives `int F=0`.  No compactness of the row templates is
asserted.

Fix a nonprincipal nonstandard enlargement and an infinite hyperinteger
`H`.  Put

```text
C_H={0,1,...,H-1}                                      (1.3)
```

with its internal uniform probability and Loeb completion `lambda_H`.
Extend the selected row sequence internally through `H`, and let `M` be the
identity coordinate on `C_H`.

**Lemma 1.1 (uniform tail selector).**  For every standard `K`,

```text
lambda_H(M<K)=K/H=0.                                  (1.4)
```

Thus `M` is an infinite hyperinteger almost surely.  Moreover

```text
st[H^(-1)sum_(m<H)c_m]=c,                              (1.5)
st[H^(-1)sum_(m<H)q_m]=F       in L^2.                 (1.6)
```

**Proof.**  Equation (1.4) is immediate.  Equations (1.5)--(1.6) are the
nonstandard characterizations of ordinary scalar convergence and the
strong Cesaro convergence in (1.2).  Changing finitely or standardly many
terms changes the hyperfinite averages by an infinitesimal amount.  QED.

Define on the Loeb product with the enlarged source

```text
Q(M,x)=q_M(x),             F_0(M,x)=f_0(x).            (1.7)
```

Both are bounded fixed observables.  For every standard source test `h`,

```text
int conjugate(h(x))Q(M,x)d(lambda_H x mu)
 =<h,F>.                                                (1.8)
```

Thus the conditional standard shadow of the hyperfinite row observable is
the R-094 soft core `F`; the uniform selector has not manufactured a new
finite template.

The same calculation applies simultaneously to every proper row
subproduct.  Its hyperfinite average is zero because the corresponding
proper correlations vanish on the tail.  The full row retains (1.5).  This
is the exact local noisy-parity ledger of the uniform selector.

## 2. Two label dynamics: retained signal versus mixing shadow

Let `R_HM=M+1 mod H`.  First hold the source point fixed:

```text
S_0(M,x)=(R_HM,x).                                     (2.1)
```

For every standard integer `k`, wraparound affects only `|k|/H` of the
labels, and hence

```text
<F_0,U_(S_0)^kQ>
 =st[H^(-1)sum_(m<H)c_(m+k)]
 =c.                                                    (2.2)
```

The attenuation is gone and the two observables are fixed and bounded.
But `F_0` is itself invariant, and Section 3 gives an independent Loeb
rigidity obstruction.  Equation (2.2) is a coefficient in a nonmixing
system.

Now move the common source by one power as the label rotates:

```text
S_1(M,x)=(R_HM,Tx).                                    (2.3)
```

Then

```text
U_(S_1)^kQ(M,x)=U^k q_(M+k)(x),                        (2.4)
<F_0,U_(S_1)^kQ>=<f_0,U^kF>.                           (2.5)
```

The last identity follows from (1.6), including the negligible wraparound
terms.  Since `f_0,F` are centered and `T` is mixing,

```text
<F_0,U_(S_1)^kQ>->0.                                  (2.6)
```

The full Loeb cycle in (2.3) is still not ergodic, but the **standard
source shadow** of the selector is now exactly the ordinary mixing
coefficient `<f_0,U^kF>`.  This is the basic standardization formula: a
common uniform row ensemble collapses to its fixed weak/strong core, and a
genuine remote source translation makes that core decorrelate.

The construction can be randomized.  If the label at time `k` is an
independent uniform hyperfinite label, its marginal average in (2.5) is
still `F`.  Randomness removes deterministic label coherence; it does not
turn the zero-time value `<f_0,F>` into a remote value.

## 3. The Loeb cycle and every deterministic uniform transport are nonmixing

The pure cycle already has a visible invariant factor.

**Lemma 3.1 (half-cycle rigidity).**  Let

```text
A_H={0,...,floor(H/2)-1}.                              (3.1)
```

Then

```text
lambda_H(A_H)=1/2,
lambda_H(A_H triangle R_H^(-1)A_H)=0.                  (3.2)
```

Hence the standard `Z`-action generated by `R_H` on the Loeb space is not
ergodic.

**Proof.**  The symmetric difference has at most two points, of internal
mass `2/H`, whose standard part is zero.  QED.

Equivalently, the map

```text
M |->st(M/H) in R/Z                                   (3.3)
```

is a nonconstant invariant factor for the step-one cycle.  If the internal
step is `a_H` and `st(a_H/H)=alpha`, (3.3) becomes the circle rotation
`z|->z+alpha`.  It is compact and never mixing.  Compatible nested cycles
retain finite rotations or an odometer factor.

The obstruction is not peculiar to one cycle.

**Lemma 3.2 (internal permutation obstruction).**  Let `P` be any internal
permutation of an infinite hyperfinite uniform set.  Its standard Loeb
`Z`-action has a nontrivial invariant set.

**Proof.**  Decompose the internal set into cycles.  If a union of whole
cycles has normalized size in `[1/4,3/4]`, it is an invariant set of
nontrivial Loeb measure.  Such a union exists whenever all cycles have size
at most `H/4`: add whole cycles until the total first reaches `H/4`, with
total then at most `H/2`.  Otherwise one cycle has size greater than
`H/4`.  If its size is at most `3H/4`, that whole cycle works.  If its size
is larger, take an arc occupying half of it.  The arc has normalized size
in `(3/8,1/2]`, and only its two endpoints move across the boundary.  Its
symmetric-difference mass is at most `2/H`, hence zero in the Loeb measure.
QED.

The lemma explains a common sofic confusion.  A typical finite coloring of
long cycles can have all fixed-window frequencies arbitrarily close to an
iid Bernoulli process.  The countably generated name factor is then
Bernoulli and mixing.  The absolute vertex coordinate, half-cycle sets, and
the uniform row identity do not belong to that factor.  Even if different
vertices have different complete internal names set-theoretically, there
is no standard measurable inverse from the separable name factor to the
nonseparable Loeb vertex algebra.

## 4. No standard uniform row selector

There is no countably additive uniform probability on `N`.  The Loeb
replacement does not evade this fact after standardization.

**Theorem 4.1 (standard row-label attenuation).**  Let `J` be any
standard `N`-valued random variable measurable in a countably generated
factor of the Loeb selector space.  Put

```text
b_m=P(J=m).                                             (4.1)
```

Then

```text
sum_m b_m=1,                 b_m->0.                   (4.2)
```

In particular, every disjoint standard row channel has vanishing tail
mass.  The identity hyperinteger `M` cannot be such a variable: its event
of taking any standard value has total measure zero.

**Proof.**  Countable additivity gives the first assertion and hence the
second.  Equation (1.4) gives the last assertion.  QED.

A diffuse standard label, say in `[0,1]`, changes no part of this ledger if
it is subsequently decoded into the countable row sequence: the inverse
images of the row indices again have masses `(b_m)`.  If no standard row
index is decoded, only bounded averages such as (1.8) remain; those are the
soft core/kernel standardization of R-094, not row-by-row access.

There is also a dynamical version.

**Lemma 4.2 (deterministic label reuse prevents weak mixing).**  Let
`J` have countable values of positive probabilities and suppose

```text
J o R=pi(J)                                             (4.3)
```

for a permutation `pi`.  If the selector is nontrivial, `R` is not weakly
mixing.

**Proof.**  The probabilities are constant on every `pi`-orbit.  A positive
mass cannot occur on an infinite orbit, so every positive orbit is finite.
If a positive orbit has more than one point, its cell indicators span a
nonconstant finite-dimensional invariant subspace.  If all positive orbits
are singletons but `J` is nonconstant, one cell indicator is itself a
nonconstant invariant function.  Either case rules out weak mixing.  QED.

For a randomized mixing selector, exact reuse is lost.  Two independent
uniform hyperfinite labels satisfy

```text
P(M_0=M_k)=1/H=0                                       (4.4)
```

in Loeb measure; the same holds for matching a prescribed bijection of one
label to the other.  With a standard countable law, remote mixing gives the
collision limit `sum_m b_m^2`.  It equals one only for a trivial one-atom
selector, and it can be made arbitrarily small by spreading the weights.

Together, Theorem 4.1 and Lemmas 3.2/4.2 are the promised
no-stationary-uniform-selector theorem:

```text
standard row identity       -> tail atom masses b_m->0;
hyperfinite deterministic identity -> nonergodic Loeb action;
mixing randomized identity  -> same-row collision is lost.             (4.5)
```

## 5. Exact skew-product coefficient and mixing criterion

The cocycle calculation gives the sharpest form of the dichotomy.  Let
`(Omega,P,R)` be an invertible probability system, let `a:Omega->Z`, and
put

```text
S_a(omega,x)=(R omega,T^(a(omega))x),                  (5.1)
A_k(omega)=sum_(j=0)^(k-1)a(R^j omega)                 (5.2)
```

for positive `k`, with the usual inverse formula for negative `k`.

Let `J:Omega->N` be a row selector and `b:Omega->Z` a row potential.  For
bounded clock functions `alpha,beta`, define

```text
calF(omega,x)=alpha(omega) U^(b(omega))f_0(x),
calG(omega,x)=beta(omega)
  product_(i=1)^(r-1)U^(b(omega)+n_i(J(omega)))f_i(x). (5.3)
```

For a row `m` and a common displacement `d`, set

```text
Gamma_m(d)=int conjugate(f_0(x))
  product_(i=1)^(r-1)U^(d+n_i(m))f_i(x)dmu.            (5.4)
```

**Theorem 5.1 (selector coefficient formula).**  For every integer `k`,

```text
<calF,U_(S_a)^k calG>
 =int_Omega conjugate(alpha(omega)) beta(R^komega)
      Gamma_(J(R^komega))(D_k(omega))dP(omega),         (5.5)
D_k=A_k+b o R^k-b.                                    (5.6)
```

**Proof.**  The destination fiber point after `k` steps is
`T^(A_k(omega))x`.  Substitute (5.3), then change the source variable from
`x` to `T^(b(omega))x`.  All destination exponents acquire the common
relative displacement (5.6), while their internal row gaps remain those
of `J(R^komega)`.  QED.

Thus exact row preservation is `D_k=0`.  This condition is a gauge, not a
mixing mechanism.  If

```text
a=b-b o R,                                             (5.7)
```

then `D_k=0` for every `k` and the coordinate change

```text
(omega,x)|->(omega,T^(b(omega))x)                      (5.8)
```

conjugates `S_a` to `R x Id_X`.  In those coordinates `calF` contains the
fixed core `f_0(x)`.  The same gauge calculation applies on the Loeb cycle
with internal hyperinteger potentials; apparent huge cocycle increments do
not establish mixing when they telescope in the encoded core coordinate.

For standard integer cocycles, mixing has a complete criterion.

**Theorem 5.2 (escape is necessary and sufficient).**  Let `T` be a
nontrivial mixing automorphism.  Then the skew product `S_a` is mixing if
and only if

1. `R` is mixing; and
2. for every finite `K subset Z`,

   ```text
   P(A_k in K)->0             as |k|->infinity.         (5.9)
   ```

Equivalently, `|A_k|->infinity` in probability.  No independence of `A_k`
from the label process is required.

**Proof of sufficiency.**  For simple tensors
`Phi=alpha tensor f`, `Psi=beta tensor g`, the centered fiber coefficient
is

```text
int conjugate(alpha(omega))beta(R^komega)
     <f,U^(A_k(omega))g>dP.                            (5.10)
```

Given `epsilon`, mixing of `T` makes the fiber coefficient smaller than
`epsilon` outside one finite set of exponents.  Equation (5.9) handles the
exceptional event.  The constant fiber part mixes under `R`.  Finite tensor
sums are dense in `L^2(Omega x X)`, so the conclusion holds for all fixed
observables.

**Proof of necessity.**  The base is a factor, so `R` must be mixing.  If
(5.9) fails, there are a finite set `K`, a `delta>0`, and `k_j->infinity`
with `P(A_(k_j) in K)>=delta`.  Because a nontrivial mixing automorphism is
aperiodic, the Rokhlin lemma gives a set `E` of arbitrarily small positive
measure whose translates `(T^vE)_(v in K)` are disjoint.  Put

```text
B=union_(v in K)T^vE.                                  (5.11)
```

Whenever `A_(k_j)=v in K`, one has `E subset T^(-v)B`.  Therefore

```text
P x mu[(Omega x E) intersect S_a^(-k_j)(Omega x B)]
 >=delta mu(E).                                        (5.12)
```

The product of the marginal masses is
`|K|mu(E)^2`.  Choose `mu(E)<delta/(2|K|)`; then (5.12) contradicts mixing.
The negative-time proof is identical.  QED.

Apply the theorem after the gauge (5.8).  The relevant cocycle sums are
exactly the residual displacements `D_k` in (5.6).  A standard
integer-valued potential, finite almost surely, cannot hide escape in a pure
coboundary: uniformly in `k`,

```text
P(|b o R^k-b|>2L)<=2P(|b|>L).                          (5.13)
```

Thus a pure schedule gauge is tight and nonmixing.  Adding a residual
cocycle whose sums escape makes the extension mixing, but Theorem 5.2 then
forces the coefficient of the two fixed observables in (5.3) to factor.
Formula (5.5) shows exactly where the row schedule was displaced.

The phrase “label-independent escape” can therefore be strengthened:
**independence is unnecessary**.  Escape in probability, even with full
label dependence, is enough for twofold mixing because every fixed
selector-dependent `L^2` observable is approximable by finitely many simple
tensors.  Pointwise escape for each moving label without the probability
statement is not enough.

## 6. Loeb `S`-integrability and the rare-cell capacity

Let `E_m={M=m}` be one internal selector cell.  Its internal mass is `1/H`
and its Loeb mass is zero.  A bounded observable supported on `E_m` is zero
as a Loeb `L^p` class.  In particular, for `|Z_i|<=C`,

```text
|int_(E_m) product_(i=1)^r Z_i d lambda_H|
 <=C^r/H=0.                                            (6.1)
```

The standard normalization of one cell is

```text
e_m=sqrt(H)1_(E_m),       *||e_m||_2=1.                (6.2)
```

It is not `S`-integrable as a square: for every infinite cutoff `K<H`,

```text
*int_(|e_m|^2>K)|e_m|^2=1.                            (6.3)
```

Its pointwise standard part is zero almost everywhere.  Thus it does not
descend as a norm-one function in the ordinary Loeb `L^2` space.  It does
define a vector in the larger nonstandard Hilbert hull; this distinction is
important in the Gaussian audit below.

To compensate one `r`-fold rare-cell product, use amplitude `H^(1/r)` on
each leg.  On one cell,

```text
*int product_(i=1)^r H^(1/r)1_(E_m)=1,
*||H^(1/r)1_(E_m)||_2^2=H^(2/r-1)=0                  (6.4)
```

because `r>2`.  Every individual leg is zero in the Hilbert standard part
while the **internal** product integral is one.  The product is not
`S`-integrable, so its Loeb pointwise standard part has integral zero:
multiplication and integration are not continuous under this
standardization.  If the same amplitude is placed on all `H` cells to code
every row simultaneously, then

```text
*||H^(1/r)||_2^2=H^(2/r),                              (6.5)
```

which is unlimited.  This is the uniform-cell version of R-065's weak
`L^r`/two-block boundary.

There is no contradiction with the fact that all cells together can carry
a bounded average of size one.  With amplitude one, each cell contributes
`1/H` and the `H` contributions sum to one.  To make those contributions
appear at one remote lag, however, the dynamics must transport the complete
uniform ensemble coherently.  Sections 3--5 show that deterministic
transport is nonmixing and mixing transport decorrelates fixed observables.

## 7. Gaussian and Poisson standardization

The normalized cell vector (6.2) has an honest role in the nonstandard
Hilbert hull.  Its standard translates under the hyperfinite cycle are
orthonormal until a nonstandard wraparound, so their separable span is the
regular `l^2(Z)` representation.  Gaussianizing that span gives a standard
mixing Gaussian system.

This does not preserve the parity signal.  Gaussian functors retain Hilbert
pairings, while (6.4) lives in an `r`-fold pointwise product which is
discontinuous in the Hilbert hull.  A hyperfinite flat superposition whose
matrix coefficient stays nonzero has, by that coefficient alone, a
nonmixing cyclic representation; Gaussianization then remains nonmixing.
Thus the alternatives are

```text
regular singleton orbit -> mixing Hilbert/Gaussian factor, no r-product;
coherent flat ensemble  -> retained coefficient, nonmixing representation.
                                                               (7.1)
```

For Poissonization, let a selector cell have intensity `1/H`.  The chance
that it contains any point is

```text
1-exp(-1/H)<=1/H.                                     (7.2)
```

Any bounded mixed interaction carried only by that cell is consequently
`O(1/H)`.  Unit-modulus Poisson characters give the sharper R-065 bound
`2^r/H`.  An amplitude which cancels this loss produces the non-uniformly-
integrable spikes in (6.3)--(6.5).  Such first-chaos variables can survive
in an `L^2` ultraproduct while converging to zero in probability; their
products do not descend to fixed bounded observables.

Now add a counting layer and let an infinite-measure base translate it, as
in R-065.  If the base is zero type, every two fixed finite-measure support
sets satisfy

```text
nu(E intersect R^(-k)F)->0.                            (7.3)
```

The Gaussian first-chaos coefficient is exactly this overlap, and bounded
Poisson cylinder correlations are continuous combinations of such
overlaps.  Their suspensions are mixing.  If all `H` selector graphs align
with total overlap bounded below along remote `k`, then (7.3) fails and the
base is not zero type; if only one graph aligns, its overlap is `1/H`.
Uniform hyperfinite cells therefore do not create a third case.

A finite-intensity Poissonization of the probability Loeb cycle is also not
a solution: the total point count is invariant, in addition to the cycle's
rigid factor.  Conditioning on a fixed count or taking a mixing chaos
removes that invariant count but returns to Hilbert pairings and the moving
schedule vector.

## 8. Random and sofic labelings

Random labeling can make the **name factor** of a long cycle mixing.  It
cannot simultaneously make absolute row transport stationary and retain
the common source diagonal.

There are three exact tests.

1. **Independent scenery per label.**  At two remote iid labels, the chance
   of using the same hyperfinite scenery is `1/H`; a bounded row signal is
   attenuated by that amount.
2. **One shared scenery point.**  The row average is retained, but holding
   that point fixed gives an invariant core.  Transporting it by the pure
   gauge (5.7) merely hides the same core in selector-dependent coordinates.
3. **Escaping scenery cocycle.**  If the random/sofic name factor is mixing
   and the residual cocycle satisfies (5.9), Theorem 5.2 proves that the
   whole skew extension is mixing.  Every coefficient of fixed bounded
   observables then vanishes, including the selector formula (5.5).

A typical colored-cycle factor may be Bernoulli even when its complete
internal names separate vertices.  Adding the absolute schedule observable
`Q(M,x)=q_M(x)` enlarges that factor.  If its standard-time coefficient is
(2.2), the enlarged factor is nonmixing by definition; if the enlargement
remains mixing, the coefficient must follow (2.5)/(5.10) and vanish.  Sofic
local convergence does not certify mixing after adjoining this nonlocal
schedule decoder.

## 9. A genuine twofold-mixing extension

It is useful to exhibit the standard construction which survives all
measure-theoretic checks but gives no contradiction.  Choose an ordinary
probability vector `(b_m)` supported on a sufficiently late subsequence so
that

```text
|sum_m b_mc_m-c|<epsilon.                              (9.1)
```

Let `(L_k)_(k in Z)` be iid with `P(L_k=m)=b_m`, independently of `X`, and
let

```text
S=sigma x T.                                           (9.2)
```

This is an invertible mixing probability extension.  Define fixed bounded
observables

```text
calF(ell,x)=f_0(x),
calG(ell,x)=q_(L_0)(x),
Q_b=sum_m b_mq_m.                                      (9.3)
```

Then

```text
<calF,calG>=sum_m b_mc_m=c+O(epsilon),                 (9.4)
<calF,U_S^kcalG>=<f_0,U^kQ_b>->0.                     (9.5)
```

The first equality is the selector-coded zero-lag soft defect.  The second
is an ordinary two-point coefficient of two fixed observables and behaves
exactly as mixing requires.  Spreading `(b_m)` more diffusely makes each
row atom rarer; taking a hyperfinite uniform limit replaces `Q_b` by the
soft core `F` from (1.2), so (9.5) becomes `<f_0,U^kF>`.

This construction must not be reported as a counterexample: it is mixing,
but it does not identify the nonzero coefficient (9.4) with any remote
coefficient.  Conversely, the Loeb rotation (2.1) makes that identification
and is explicitly nonmixing.

## 10. Separable-factor descent

Given any finite or countable family of Loeb observables, the sigma-algebra
generated by all of their **standard** integer translates is countably
generated.  Its completed probability algebra is separable and has a
standard probability-space model.

This standardization preserves every coefficient of the retained
observables.  Therefore:

**Lemma 10.1 (retained coefficient prevents mixing descent).**  If fixed
centered `F,G` in that factor satisfy

```text
limsup_(j->infinity)|<F,U^(k_j)G>|>0
```

for standard `|k_j|->infinity`, then the standard factor is not mixing.
No further quotient which retains both observables and their coefficient
can be mixing.

The proof is the definition of mixing.  Its role is to prevent a misleading
use of the word “standardization.”  Passing from a Loeb space to the
separable factor generated by the encoded observables may produce a standard
system, but it does not add mixing.  If the hyperfinite identity lives only
at a hyperinteger time, it is absent from the standard translate factor; if
it lives along standard times, it witnesses nonmixing there.

For selector spikes, there is an earlier failure: (6.2)--(6.4) do not give
ordinary Loeb `L^2` or bounded observables with the claimed norms.  For
bounded uniform averages, descent succeeds and gives the soft core `F`,
whose remote coefficients vanish as in (2.5).  These are the only two
standard shadows produced by the audited uniform-selector constructions.

## 11. Quantifier and obstruction audit

* All results hold for every fixed finite `r>=3`.  The hyperfinite rare-cell
  exponent `2/r-1` in (6.4) is negative exactly in this range.
* Arbitrary signed original times are allowed.  Only invertibility and
  pairwise separation enter (1.1); no ordering or positive cone is used.
* The Loeb average samples nonstandard tail indices, so ordinary convergence
  `c_m->c` is enough for (1.5).  It supplies no standard row index and no
  uniform mixing rate.
* A pure hyperfinite cycle has a hidden invariant macroscopic coordinate;
  a macroscopic step has a compact circle factor; nested coherent phases
  have finite/odometer factors.  Random local refresh removes these factors
  only by losing exact label transport.
* Normalized infinitesimal cells fail `S`-integrability or multiplication
  continuity.  A nonstandard Hilbert hull can retain their norm, but not the
  bounded pointwise parity operation.  This is the same uniform-integrability
  boundary as R-065, not a new counterexample.
* Distributional escape of the residual cocycle is both necessary and
  sufficient for mixing of the standard skew product.  It is stronger than
  pointwise escape on each moving label and does not require independence.
* A finite or countable label law always restores tail masses tending to
  zero.  A diffuse random label avoids atoms but cannot decode the countable
  schedule without recreating such masses.
* Zero-type Gaussian/Poisson suspensions are genuine mixing systems.  Their
  bounded coefficients vanish; persistent unbounded cumulants record loss
  of uniform integrability and are not set-level counterexamples.
* The construction in Section 9 is a genuine twofold-mixing extension.  The
  persistent construction in Section 2 is a genuine fixed-observable Loeb
  coefficient.  They are different systems, and only the latter retains the
  coefficient remotely; it is not mixing.

## 12. Status

Hyperfinite uniform averaging removes the numerical `b_m->0` loss at one
time and gives a fixed bounded Loeb observable.  Deterministic transport of
that average creates a nonergodic cycle or a gauge-invariant core.  Every
standard row-valued quotient restores countable tail attenuation, while
random/sofic transport loses same-row matching.  Rare-cell amplification
fails `S`-integrability, and zero-type Gaussian/Poisson suspension either
attenuates the cell or ceases to be mixing.  The skew-product escape
criterion proves that even label-dependent residual escape is enough to
mix the standard extension and hence erase every fixed coefficient.

Accordingly, no standard mixing factor retaining an unweighted remote
two-point coefficient is produced.  The remaining possibility would have
to be a coherent non-skew action which transports an arbitrary tail of
one-generator row shapes without a standard selector state, without a
compact/gauge core, and without rare-event or Hilbert attenuation.  Proving
such an action mixing while retaining the coefficient would already supply
the missing theorem-strength construction.
