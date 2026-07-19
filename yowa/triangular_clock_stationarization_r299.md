# R-299 — Positive root-hull detectors and the stationary boundary of the replica square

## 0. Outcome

Let `r=s+1` be a least failed order and retain the notation of R-272.  Thus

```text
lambda(dx,dy)=mu(dx) kappa_x(dy),       y in X^s,
q(x)=int product_(i=1)^s G(y_i) d kappa_x(y),
```

where `G` is bounded and centered, `q!=0`, and the conditional replica
square is

```text
zeta(dy^1,dy^2)=int kappa_x(dy^1) kappa_x(dy^2)dmu(x).       (0.1)
```

This note tests whether the triangular physical realizations of (0.1) can
be made stationary by a random origin, an empirical stage measure, a
marker suspension, or an ultraproduct clock.  The strongest conclusions
are as follows.

1.  The joining `zeta` is not merely proper-product in its `s` paired
    roles.  Viewed as a `2s`-fold self-joining of `T`, **every proper
    individual-coordinate marginal is product**.  Consequently, with

    ```text
    H=Z^(2s)/Z(1,...,1),
    ```

    every escaping root translate `B_g zeta` converges to the `2s`-fold
    product joining.  In particular

    ```text
    Psi(g)=|int product_(a=1)^2 product_(i=1)^s
                    G(y_i^a) d(B_g zeta)|^2                 (0.2)
    ```

    is one fixed nonnegative function in `c_0(H)`, and

    ```text
    Psi(0)=||q||_2^4>0.                                    (0.3)
    ```

    Thus a fiberwise stationary hull which really preserves the canonical
    replica fiber has a cancellation-free detector.  This is stronger
    than selecting one favorable clock atom.
2.  Suppose a fixed mixing integer clock, with fixed stationary endpoint
    reads, represents the **full squared defect** as an average of (0.2)
    evaluated at the residual physical exponent table.  Persistence of
    that average forces a uniformly positive finite residual cell.  The
    atom-rigidity theorem of R-296 then makes each clock increment
    cohomologous to a constant and gives, after one subsequence,

    ```text
    p_i(m_a)-p_(i_*)(m_a)
       =c_a[n_i(m)-n_(i_*)(m)]+k_(a,i),       a=1,2.        (0.4)
    ```

    These are exactly the affine row equations of R-277.  If the clock
    base mixes of order `s`, the resulting fixed-power system is covered
    by the proved order-`s` inheritance theorem.  Twofold mixing of the
    clock base alone is not enough for that last inheritance step.
3.  Palm or Folner randomization of a deterministic nonautonomous stage
    sequence produces only an invariant increment hull, not a mixing one.
    If an invariant hull is mixing and its increments descend as ordinary
    integer-valued functions, item 2 applies.  If its increments escape to
    the infinity point, there is no standard `T^D` skew product and the
    limiting graph edge is the product coupling.  Direct stage labels have
    vanishing mass.  Hence empirical stationarization has the sharp
    trichotomy

    ```text
    nonmixing clock / affine standard clock / loss of the orbit anchor. (0.5)
    ```
4.  Integrable marker suspensions cannot hide this loss.  Escaping stage
    labels or escaping roof heights have stationary mass tending to zero.
    Infinite mean gives no invariant probability.  Thickening rare stage
    sites to positive density has a different failure: every random-origin
    limit retains a shift-invariant phase or role label and is not ergodic
    unless the label becomes trivial.
5.  A Loeb ultraproduct can retain a moving stage in a hyperinteger fiber,
    but an ordered hyperfinite-cycle clock has a nonconstant invariant
    circle phase.  Every standard factor retaining that phase is nonmixing.
    If a standard mixing factor discards the phase and retains a standard
    integer cocycle and the fixed detector, R-296 applies.  If the
    hyperinteger displacement does not descend, it no longer defines a
    common-orbit read of the original standard `T`.

These statements rule out a materially broad class of fixed-system
stationarizations.  They do not prove that the triangular R-272 graph
array admits a representation by the root-hull average in item 2.  That
identity is the exact remaining issue.  A construction which only embeds
the stages as a sequence of changing measures, or only produces an
internal hyperinteger selector, has not produced fixed observables in a
standard order-`s` system.

All times and cocycles below are two-sided.  No mixing rate or moment
assumption is used.

---

## 1. The replica square is pure top on all `2s` coordinates

Write the coordinates of (0.1) as

```text
y=(y_i^a)_(a in {1,2}, 1<=i<=s).
```

For `I subset {1,...,s}`, R-272 gives

```text
(pi_I)_* kappa_x=mu^I for almost every x              (1.1)
```

whenever `I` is proper, and

```text
int kappa_x dmu(x)=mu^s.                              (1.2)
```

### Lemma 1.1 (individual-coordinate pure-top property)

For every proper subset

```text
J subsetneq {1,2} times {1,...,s},
```

the `J`-marginal of `zeta` is `mu^J`.

#### Proof

Put

```text
J_a={i:(a,i) in J},       a=1,2.
```

Because `J` is proper, at least one of `J_1,J_2` is a proper subset of
`{1,...,s}`.  Suppose first that both are proper.  Conditional on `x`, the
two replicas are independent, and (1.1) gives

```text
(pi_J)_*(kappa_x times kappa_x)=mu^(J_1) times mu^(J_2),
```

independently of `x`.  Integration proves the assertion.

If, say, `J_1` is proper and `J_2` is full, then conditional independence,
(1.1), and (1.2) give

```text
int [mu^(J_1) times kappa_x]dmu(x)
   =mu^(J_1) times mu^s.
```

The other case is symmetric.  QED.

Let

```text
N=2s,
H=Z^N/Z(1,...,1).
```

For a diagonally `T`-invariant `N`-fold joining `eta` and
`g=[(g_1,...,g_N)] in H`, let

```text
B_g eta=(T^(g_1) times ... times T^(g_N))_*eta.       (1.3)
```

### Lemma 1.2 (full escape of a pure-top joining)

If `T` is twofold mixing and every proper marginal of `eta` is product,
then

```text
B_g eta -> mu^N             as g leaves finite sets in H.   (1.4)
```

#### Proof

It is enough to treat an arbitrary escaping sequence `g(m)`.  Normalize
its representatives by `g_1(m)=0`.  After a subsequence, every bounded
coordinate is constant and every unbounded coordinate escapes in absolute
value.  Let `C` be the nonempty set of constant coordinates and `D` its
nonempty complement.  Both are proper.

The joining `eta` defines a contraction

```text
K:L2(mu^D)->L2(mu^C),
KF=E_eta(F(x_D)|x_C).                                 (1.5)
```

For bounded coordinate tests `f_j`, the `D`-tensor

```text
F_D(m)=tensor_(j in D) U_T^(g_j(m)) f_j
```

converges weakly in `L2(mu^D)` to

```text
[product_(j in D) mu(f_j)] 1.                        (1.6)
```

Indeed this follows first against elementary tensors by twofold mixing in
each product coordinate, and then by density.  Apply `K`, test against the
fixed `C`-tensor, and use `K1=1` and the product `C`-marginal.  The limit is
`product_j mu(f_j)`.  Rectangle density proves (1.4).  Since every
subsequence has a further subsequence with this limit, the original
sequence converges.  QED.

Apply Lemmas 1.1 and 1.2 to `zeta`.  Define

```text
a(g)=int product_(a=1)^2 product_(i=1)^s G(y_i^a)
                                      d(B_g zeta)(y),
Psi(g)=|a(g)|^2.                                      (1.7)
```

Because `G` is centered, the product joining gives zero.  Hence

```text
a in c_0(H),       Psi in c_0(H),       Psi>=0.       (1.8)
```

At the origin, Fubini and (0.1) give

```text
a(0)=int |q(x)|^2dmu(x)=||q||_2^2,
Psi(0)=||q||_2^4.                                    (1.9)
```

This is the promised fixed positive detector.  It uses only twofold
mixing and the exact proper-marginal identities; it does not assume that
arbitrary pairwise-independent joinings are product.

### Corollary 1.3 (no invariant root-hull support)

The root orbit closure of a nonproduct `zeta` is

```text
{B_g zeta:g in H} union {mu^N},                       (1.10)
```

with the last point as the point at infinity.  Its only `H`-invariant
probability is the point mass at `mu^N`.

#### Proof

Lemma 1.2 gives the one-point compactification.  The root stabilizer is
trivial: if `B_h zeta=zeta` for `h!=0`, then `nh->infinity` in the
torsion-free group `H`, while `B_(nh)zeta=zeta`; Lemma 1.2 would give
`zeta=mu^N`.  If `M` is invariant, the
mass of every finite root point is equal to that of all its translates.
It must therefore be zero.  All mass is at infinity.  QED.

Thus a Palm or Folner average over root translates cannot put positive
invariant mass near `zeta`.  This is already a cancellation-free statement:
the invariant expectation of `Psi` is zero.

There is also a formulation which does not assume that the common-orbit
carrier was obtained from local reads.

### Lemma 1.4 (finite-energy common-orbit carriers are tight)

Assume `T` is nontrivial and mixing, and let

```text
E_T={(x,T^k x):x in X,k in Z}
```

be its orbit relation.  If `rho` is any finite positive measure on
`X times X` supported on `E_T`, there is a measurable displacement
`d:E_T->Z`, unique `rho`-almost surely, such that `y=T^(d(x,y))x`.  For
every finite `K subset Z` and every `|h_m|->infinity`,

```text
rho{d in h_m+K}->0.                                  (1.11)
```

If `F in L2(rho)`, then also

```text
int 1_{d in h_m+K}|F|^2d rho->0.                     (1.12)
```

#### Proof

A nontrivial mixing automorphism is essentially free.  Indeed each
`Fix(T^k)` is invariant; positive measure would make `T^k=id` almost
surely, which is incompatible with nontrivial mixing.  The graphs of the
different powers are therefore disjoint modulo null sets, and their
countable union makes `d` measurable.  The pushforward `d_*rho` is a finite
measure on `Z`, so its mass in translates of a fixed finite set tends to
zero.  Equation (1.12) follows from absolute continuity of the integral of
`|F|^2`.  QED.

Thus no fixed standard positive kernel supported on the orbit relation can
carry a uniform finite-energy square on escaping replica gaps.  A Loeb
hyperinteger carrier avoids (1.11) only by failing to descend as such a
measure on the original standard orbit relation.

---

## 2. Fixed stationary root-hull clocks force affine row shapes

Let `(Omega,F,P,sigma)` be an invertible mixing probability system.  Let

```text
D=(D_1,D_2):Omega->Z^2
```

be measurable and let `A_a(n,omega)` be its signed cocycles.  A fixed
role read may have an arbitrary stationary endpoint offset

```text
C_(a,i):Omega->Z.
```

At auxiliary role time `n_i(m)`, its physical exponent in replica `a` is

```text
E_(a,i)(m,omega)
 =A_a(n_i(m),omega)+C_(a,i)(sigma^(n_i(m))omega).     (2.1)
```

Let `t_(a,i)(m)` be the desired physical exponent table; for R-272 it is

```text
t_(1,i)(m)=p_i(a_m),       t_(2,i)(m)=p_i(b_m).       (2.2)
```

Write

```text
R_m(omega)=[(E_(a,i)(m,omega)-t_(a,i)(m))_(a,i)] in H. (2.3)
```

The quotient is correct because a common physical translation of all
`2s` coordinates leaves `zeta` unchanged.

### Definition 2.1 (positive root-hull realization)

A fixed-clock construction positively realizes the canonical squared
defect if there are fixed data as above and uniformly bounded nonnegative
weights `W_m` such that

```text
limsup_m int W_m(omega) Psi(R_m(omega))dP(omega)>0.   (2.4)
```

The weights may contain arbitrary bounded fixed base decorations evaluated
at the moving role times.  Their precise form is irrelevant below.  What
matters is that the **full** squared fiber defect is the fixed function
`Psi` of the residual table.  A single favorable cell contribution without
this identity is not a positive root-hull realization.

### Lemma 2.2 (positive detection gives one finite residual cell)

Under (2.4), after a subsequence there are a finite set `K subset H` and
`delta>0` such that

```text
P{R_m in K}>=delta.                                  (2.5)
```

#### Proof

Let `0<=W_m<=M` and suppose the left side of (2.4) is at least `epsilon`
on a subsequence.  Choose finite `K` so that

```text
sup_(g notin K) Psi(g)<epsilon/(2M).
```

Then

```text
epsilon
 <=M ||Psi||_infinity P{R_m in K}+epsilon/2,
```

which gives (2.5).  QED.

No cell was chosen by sign, and cancellation is impossible because
`Psi>=0`.

### Theorem 2.3 (affine classification of a mixing root-hull clock)

Assume (2.4) and

```text
min_(i!=j)|n_i(m)-n_j(m)|->infinity.                 (2.6)
```

Fix a reference role `i_*`.  Then, after one subsequence, there are
constants `c_1,c_2 in Z` and fixed integers `k_(a,i)` such that

```text
t_(a,i)(m)-t_(a,i_*)(m)
 =c_a[n_i(m)-n_(i_*)(m)]+k_(a,i)                    (2.7)
```

for every `a=1,2` and every `i`.  Moreover

```text
D_a=c_a+b_a o sigma-b_a                             (2.8)
```

for measurable `b_a:Omega->Z`.

#### Proof

Choose `K,delta` from Lemma 2.2.  Every coordinate-difference map

```text
[(z_(a,i))] |-> z_(a,i)-z_(a,i_*)                  (2.9)
```

is well defined on `H`; its image of `K` is finite.  Hence (2.5) implies,
for fixed `a,i`,

```text
P{ A_a(n_i)-A_a(n_i_*)
    +C_(a,i) o sigma^(n_i)-C_(a,i_*) o sigma^(n_i_*)
    -(t_(a,i)-t_(a,i_*)) in L_(a,i) }>=delta,        (2.10)
```

where `L_(a,i)` is fixed and finite.

Put `k_i(m)=n_i(m)-n_i_*(m)` and change variables
`omega'=sigma^(n_i_*(m))omega`.  The cocycle identity turns (2.10) into

```text
P{ A_a(k_i,omega')
    +C_(a,i)(sigma^(k_i)omega')-C_(a,i_*)(omega')
    -(t_(a,i)-t_(a,i_*)) in L_(a,i) }>=delta.        (2.11)
```

For `i!=i_*`, (2.6) gives `|k_i(m)|->infinity`.  Corollary 6.5 of R-296,
which permits arbitrary stationary endpoint decorations and requires no
integrability, applies to (2.11).  It proves (2.8).

Substitute

```text
A_a(k)=c_a k+b_a o sigma^k-b_a                     (2.12)
```

in (2.11).  Choose finite ranges carrying all but `epsilon` of each of the
finitely many random variables `b_a,C_(a,i),C_(a,i_*)`, with the total
discarded probability smaller than `delta`.  On the remaining part of the
event in (2.11),

```text
[t_(a,i)(m)-t_(a,i_*)(m)]-c_a k_i(m)                (2.13)
```

lies in one fixed finite set.  Pass to a constant subsequence, simultaneously
for the finitely many pairs `(a,i)`.  This is (2.7).  QED.

If each physical row `(t_(a,i)(m))_i` is pairwise separated, then
`c_a!=0`; otherwise (2.7) makes all of its role differences fixed.  On
eliminating the common auxiliary difference from (2.7), one obtains

```text
c_2[t_(1,i)-t_(1,i_*)-k_(1,i)]
 =c_1[t_(2,i)-t_(2,i_*)-k_(2,i)],                   (2.14)
```

which is exactly R-277, equation (1.4).  Thus `T^(c_1) times T^(c_2)` and
fixed role pre-shifts give the only surviving arithmetic row shape.  If the
root-hull provenance has been honestly established, R-277 then supplies
the corresponding product-power implementation and proves that this
product of powers is mixing of order `s` whenever `T` is.

The clock base also appears as a factor of every ordinary skew-product
implementation.  It must therefore itself mix of order `s` before the
auxiliary system can be submitted to an order-`s` contradiction.  A merely
stationary or merely twofold-mixing base does not meet this requirement.

### 2.1 What the positivity square licenses, and what it does not

For a root-hull fiber with residual `g`, its full correlation is `a(g)`.
Taking two conditionally independent fiber replicas over the **same** clock
gives `|a(g)|^2=Psi(g)` and removes cancellation.  This shared-clock square
is legitimate in the independent-scenery stationary cocycle models of
R-283: it only adds finitely many scenery coordinates, and Theorem 1.2 of
R-283 proves order-`s` inheritance from an order-`s` clock base, order-`s`
mixing of `T`, and cocycle properness.

For an arbitrary extension, a relative square over a factor need not
inherit mixing.  Replacing it by an ordinary product square uses independent
clocks and gives a different expression.  Therefore (2.4) may not be
asserted merely because one selected fiber has a positive coefficient.
The fixed root-hull identity and the inheritance of its shared-clock square
must both be proved.

---

## 3. Empirical stages and Palm random origins

Consider first a deterministic nonautonomous integer clock word

```text
omega^0=(D_j,M_j)_(j in Z),                          (3.1)
```

where `D_j in Z^2` are increments and `M_j` contains any finite or compact
stage decoration.  Put this word in

```text
K=( (Z^2 union {infinity}) times M )^Z               (3.2)
```

and let `sigma` be the shift.  For intervals `I_N` whose lengths tend to
infinity, the random-origin laws are

```text
P_N=|I_N|^(-1) sum_(j in I_N) delta_(sigma^j omega^0). (3.3)
```

Every weak cluster point `P` is shift invariant.  This is the exact Palm or
empirical-stage construction; invariance follows from the two boundary
terms of (3.3).  It gives no mixing conclusion.

### Proposition 3.1 (empirical-clock trichotomy)

Let `P` be a random-origin limit of (3.3).

1. If `P` is supported on finite integer increments, the coordinate
   `D_0` is a stationary integer cocycle increment.  If the shift on the
   factor generated by the fixed clock data is mixing and a positive
   root-hull detector persists, Theorem 2.3 applies and the target tables
   are affine.
2. If the clock factor is not mixing of order `s`, a skew product carrying
   it as a factor is not mixing of order `s`; it cannot be the auxiliary
   order-drop system.
3. If `P{D_0=infinity}>0`, `T^(D_0)` is not a standard measurable power of
   `T`.  Replacing the escaping graph edge by its weak limit replaces it by
   `mu times mu`, so that component no longer has a common orbit anchor.

#### Proof

The first assertion is the definition of a stationary cocycle followed by
Theorem 2.3.  The factor assertion in item 2 is immediate from the
definition of mixing of order `s`.  For item 3, twofold mixing says

```text
(id,T^k)_*mu ->mu times mu       as |k|->infinity.    (3.4)
```

There is no integer power indexed by the compactification point
`infinity`.  The only continuous joining extension of the graph edge is
the product coupling in (3.4), which is not supported on the orbit
relation of a nontrivial mixing `T`.  QED.

The last support statement is literal.  A nontrivial mixing automorphism
is essentially free: if `T^k x=x` on positive measure for `k!=0`,
ergodicity makes `T^k=id` almost surely, contradicting mixing on a
nontrivial space.  Its orbit relation is countable, whereas `mu` is
nonatomic; consequently it has `mu^2`-measure zero.

### Lemma 3.2 (successor stage labels escape)

Let `J=N union {infinity}` with the one-point compactification and

```text
u(j)=j+1,       u(infinity)=infinity.
```

The only `u`-invariant probability is `delta_infinity`.

#### Proof

Invariance gives zero mass to `0`, since it has empty inverse image, and
then recursively zero mass to every finite integer.  QED.

The bilateral version on `Z` has zero mass on every singleton under any
translation-invariant probability; all mass of a compactification lies on
its boundary.  Thus putting the graph stages in a disjoint stationary
mixture never gives a uniformly positive finite stage.  Decorating the
boundary by the weak limit `zeta` retains a static joining as an alphabet,
but does not supply integer offsets which align its `s` roles at separated
powers of one fixed automorphism.  If those offsets are supplied by finite
increments, one returns to Proposition 3.1(1).

### Corollary 3.3 (Folner averages on the root hull erase the square)

Let `g_j in H` leave every finite subset.  For any probabilities `rho_N`
on the indices such that `rho_N({1,...,L})->0` for every fixed `L`,

```text
sum_j rho_N(j) Psi(g_j)->0.                           (3.5)
```

In particular all Cesaro, Palm, and Folner random-origin averages over an
escaping list of root shapes erase the positive square.

#### Proof

This is the defining `c_0` property of `Psi`: first make `Psi(g_j)` small
outside a finite list, then use the hypothesis on the list.  QED.

This is stronger than an atom count.  It treats the full fixed detector and
allows arbitrary cancellation in the unsquared correlation.

---

## 4. Marker and suspension packages

The standard probability suspension already gives a sharp mass ledger.
Let `(B,beta,R)` be a probability automorphism and let
`L:B->N` have finite mean.  Its discrete suspension is

```text
Omega_L={(b,j):0<=j<L(b)},
nu(E)= [int sum_(j=0)^(L(b)-1) 1_E(b,j)d beta(b)]/int L d beta. (4.1)
```

### Proposition 4.1 (finite-mean marker dilution)

Let `(E_m)` be disjoint base events used as stage labels.  The stationary
mass of the corresponding tower pieces is

```text
nu{b in E_m}=int L 1_(E_m)d beta / int Ld beta ->0.  (4.2)
```

If instead stage `m` requires `L>=h_m` with `h_m->infinity`, then

```text
nu{L>=h_m}=int L 1_{L>=h_m}d beta/int Ld beta ->0.   (4.3)
```

Every bounded selected correlation and every fixed finite-energy positive
square carried by these events tends to zero.  If `int L= infinity`, (4.1)
does not define an invariant probability.

#### Proof

The nonnegative numbers in the numerator of (4.2) are summable with sum at
most `int L`, so they tend to zero.  Equation (4.3) is dominated
convergence applied to the integrable function `L`.  A bounded contribution
is bounded by the event mass.  If `F in L2(nu)`, then

```text
int_(event) |F|^2dnu ->0                             (4.4)
```

by absolute continuity of the integral, so a positive `L2` square cannot
amplify the rare carrier.  QED.

This includes independent renewal markers and arbitrary integrable Palm
roof laws.  It does not use a local central limit theorem.

One may try to thicken a rare role site until it occupies positive density.
The following elementary boundary calculation records the cost.

### Lemma 4.2 (thick blocks retain an invariant phase)

Let `nu_m` be shift-invariant laws of finite cyclic words over a fixed
finite label alphabet and suppose

```text
nu_m{ell_0!=ell_1}->0.                                (4.5)
```

Every weak limit `nu` satisfies

```text
ell_n=ell_0 for all n in Z, almost surely.            (4.6)
```

Hence `ell_0` is shift invariant.  If its limiting law is nonconstant, the
limit is not ergodic; if it is constant, the stage or role distinction has
been lost.

#### Proof

The event in (4.5) is a cylinder, so its limiting probability is zero.
Shift invariance and a countable intersection give (4.6).  QED.

For a word made of blocks whose lengths tend to infinity, the fraction of
boundaries is exactly the left side of (4.5).  Thus a fixed number of thin
role markers per growing stage has vanishing density by Proposition 4.1,
while thickening them into macroscopic blocks creates the nonmixing phase
of Lemma 4.2.  Overlapping markers can avoid this particular dichotomy only
by ceasing to be a positive stage selector.  If their action is instead
encoded through an integer increment process, Proposition 3.1 applies.

---

## 5. Positive carriers with bounded overlap

The preceding marker estimate has a useful Hilbert-space form which also
covers soft empirical selectors.

### Lemma 5.1 (bounded-overlap positive squares vanish by stage)

Let `w_m>=0` be measurable on a probability space and suppose

```text
sum_m w_m<=M almost surely.                           (5.1)
```

For every `F in L2`,

```text
sum_m int w_m |F|^2<=M||F||_2^2,                     (5.2)
```

and therefore `int w_m|F|^2->0`.

#### Proof

Tonelli's theorem and (5.1) give (5.2).  QED.

Disjoint stage mixtures have `M=1`.  Marker constructions in which every
point belongs to at most `M` candidate stage blocks also satisfy (5.1).
Thus neither a hard selector nor a soft partition of unity can preserve a
fixed positive square on an escaping sequence of stages.

Nested multiscale carriers do not have bounded overlap, but their genuinely
new `L2` information still has square-summable energy.  If
`F_m` is an increasing family of sigma-algebras and `P_m` the conditional
expectation projections, then

```text
sum_m ||(P_m-P_(m-1))F||_2^2<=||F||_2^2.             (5.3)
```

Consequently a positive square attached to the new information at level
`m` tends to zero.  A component surviving all levels belongs to the limiting
sigma-algebra and is no longer a stage selector.  This observation does
not prove that such a limiting component is trivial; it identifies exactly
where a nonlinear construction would have to live.

---

## 6. Ultraproduct and standard-factor descent

Let `N_j->infinity`, let `C_(N_j)=Z/N_jZ` with uniform measure, and let
`rho_j(k)=k+1`.  In the Loeb ultraproduct define

```text
Theta([k_j])=st(exp(2 pi i k_j/N_j)).                 (6.1)
```

### Lemma 6.1 (the ordered hypercycle has invariant phase)

`Theta` is a nonconstant invariant measurable function of the Loeb shift.
Its law is Haar measure on the circle.  Hence the Loeb shift is not
ergodic.

#### Proof

Uniform counting on `C_(N_j)` makes the standard part in (6.1) Haar
distributed.  Moreover

```text
Theta o rho/Theta=st(exp(2 pi i/N_j))=1              (6.2)
```

almost surely.  QED.

This applies to cyclic empirical packages which keep the ordered location
of the graph stage.  Any countably generated standard factor which retains
`Theta` is nonergodic and therefore cannot be the order-`s` clock.

There are two ways to discard the phase.

1. The standard factor generated by the increment and fixed role data may
   be mixing.  If the increment is an ordinary `Z^2`-valued function and
   the positive detector (0.2) descends, Theorem 2.3 applies and forces the
   affine case.
2. The displacement may remain a hyperinteger.  Then `T^[k_j]` is an
   internal transformation of an ultraproduct scenery, not an integer
   power of the original standard `T`.  A Boolean internal carrier may
   descend to a standard event, but the assertion that its two scenery
   endpoints lie on one original `T`-orbit does not.  If their standard
   coupling is obtained by weakly limiting escaping graph joinings, (3.4)
   makes it the product coupling.

Thus standardness by itself does not turn a hyperinteger common anchor
into a standard finite offset.  Conversely, once all data needed for the
root-hull identity descend to a standard mixing integer clock, R-296 is
available.  This is the exact ultraproduct dichotomy; no appeal to Los's
theorem can transfer mixing, since mixing is an iterated-limit property.
Lemma 6.1 already shows the more elementary warning that ultraproducts of
ergodic finite cycles can acquire a nontrivial invariant standard factor.

---

## 7. Adversarial audit of the proposed stationarizations

### 7.1 Moving indicators

The event

```text
{R_m=0}
```

depends on `m` and cannot be inserted as a fixed mixing observable.  The
argument above never does this.  It uses the one fixed function `Psi in
c_0(H)`.  A finite-cell event is extracted only to classify a clock by
R-296, not as a test in the final mixing correlation.

### 7.2 Vanishing mixture weights

Disjoint empirical stages, tower labels, and bounded-overlap soft carriers
are covered respectively by Lemma 3.2, Proposition 4.1, and Lemma 5.1.
Renormalizing their vanishing weights makes the test stage-dependent or
unbounded.  Ordinary mixing of fixed sets gives no estimate for either
operation.

### 7.3 Cancellation

The unsquared detector `a(g)` can change sign, and a favorable cell can be
cancelled by other cells.  The fixed `Psi=|a|^2` cannot.  Nevertheless a
shared-clock relative square is an additional dynamical construction.  It
is licensed for the R-283 independent-scenery cocycle class, not for an
arbitrary joining extension.  This distinction prevents a hidden
inheritance assumption.

### 7.4 Common anchor

At finite graph stages the two replicas are read from one source orbit and
their relative gaps escape.  A fixed probability distribution on finite
integer offsets is tight, so it assigns vanishing mass to those gaps.  A
weak boundary coupling at infinite offset is `mu^2` and is not supported on
the orbit relation.  Independent scenery coordinates therefore have the
correct marginal but do not retain the conditional anchor which stores
`||q||_2^2`.

### 7.5 Mixing of the clock base

Palm averaging proves invariance only.  Periodic random origins, odometer
markers, and the hypercycle of Lemma 6.1 show that the resulting base can
fail even ergodicity.  Since the base is a factor of a skew product, this
failure cannot be repaired by the scenery.  When the base is genuinely
mixing, R-296 supplies the rigidity absent from stationary recurrence
alone.  When the final order drop needs order `s`, the base must have that
order as well.

### 7.6 Signed and arbitrary separated configurations

The cocycle identities used in (2.10)--(2.12) are two-sided.  The only
growth input is

```text
|n_i(m)-n_(i_*)(m)|->infinity,
```

which follows from full pairwise separation and treats negative or
interlaced times without change.  No arithmetic-progression restriction is
introduced.

---

## 8. Exact surviving gap

Theorem 2.3 is an implication with a concrete premise:

```text
the full conditional-square defect of the stationary construction
equals a fixed positive c_0 root-hull detector of its residual table.   (8.1)
```

For a construction which literally retains a root translate of the
canonical `zeta` fiber, (8.1) is automatic from Section 1.  Empirical
random origins, marker suspensions, and standard integer cocycle hulls then
fall under Sections 2--5.  A standard ultraproduct factor falls under the
same theorem if the finite integer displacement and the fixed detector
descend.

The original R-272 data do not yet give (8.1).  They give a triangular
sequence of finite graph measures with changing exponent tables.  Taking a
weak limit gives `zeta`, while taking a stationary random origin either
forgets the finite offsets or introduces a new clock whose mixing must be
proved.  Exchanging those operations would be exactly the unproved
graph-stage/replica-limit interchange.

Accordingly the remaining mechanism, if any, must do more than select,
translate, suspend, or empirically average the canonical replica fiber.  It
must produce a new fixed origin-sensitive operation for which both of the
following are proved:

```text
(i)  the order-s auxiliary system really inherits mixing;
(ii) its fixed full correlation is the nonzero canonical square.       (8.2)
```

Without (i), a Palm or ultraproduct hull may simply be nonmixing.  Without
(ii), a positive cell or internal selector does not identify the required
correlation.  The results above show that every stationary finite-offset
root-hull realization satisfying both conditions collapses to the affine
case already handled by R-277.
