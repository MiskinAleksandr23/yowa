# R-296 — Persistent atoms of mixing integer cocycles and affine clock rigidity

## 0. Outcome

Let `(Omega,F,P,sigma)` be an invertible mixing probability system and let

```text
D:Omega -> Z^q
```

be an arbitrary measurable increment.  No integrability, moment, boundedness,
aperiodicity, or quantitative mixing assumption is made.  Write `A(n)` for
the associated two-sided additive cocycle.  The main result of this note is
the following sharp concentration dichotomy.

> If, along `|n_m|->infinity`, a translate of one fixed finite subset of
> `Z^q` captures a uniformly positive amount of the law of `A(n_m)`, then
> `D` is cohomologous to a constant:
>
> ```text
> D=c+b o sigma-b.                                      (0.1)
> ```
>
> Conversely, (0.1) produces a persistent atom at the deterministic drift
> `n c`.

Equivalently, exactly one of the following alternatives holds:

```text
D=c+b o sigma-b for some c in Z^q and measurable b:Omega->Z^q;

or

for every finite K subset Z^q,
sup_(t in Z^q) P{A(n)-t in K} -> 0 as |n|->infinity.   (0.2)
```

The proof is self-contained.  It uses a finite invariant submeasure of a
graph-cocycle limit, a translation-equivariant maximal-atom selector, and a
triple-product coboundary descent.  The finite submeasure step is important:
the graph-cocycle limit can put most of its fiber mass at infinity, and one
may not normalize before proving that the surviving finite part projects to
a positive multiple of `P times P`.

For finitely many clock reads, a positive simultaneous target cell forces,
after a subsequence, an affine target table

```text
t_i(m)=n_i(m)c+k_i,                                   (0.3)
```

with fixed corrections `k_i`.  In the two-scenery proposal for the R-272
conditional square, (0.3) is exactly the fixed row shape handled by R-277:
the scenery transformation is `T^(c_1) times T^(c_2)` and the `k_i` are fixed
role pre-shifts.  In fact the entire cocycle skew product is measurably
conjugate to the product of this deterministic power system with the clock
base.  To use the whole auxiliary system for an order-`s` descent, the chosen
clock base must itself mix of order `s` (as it does in the proposed Bernoulli
clock models); twofold mixing of an arbitrary clock base would not suffice.

This is an exact rigidity theorem for a **fixed stationary clock**.  It does
not complete the order drop.  The canonical pair of R-272 graph replicas is
a triangular array whose desired clock cell changes with the graph stage.
No fixed auxiliary system, no uniformly positive stationary target cell, and
no fixed observable selecting that cell have been obtained.  Even if a
positive cell were available, its contribution could be cancelled by the
other cells.  The common-anchor/fixed-read obstruction of R-283 remains: a
fixed pair of local reads has a stationary relative displacement, whose mass
on every escaping target tends to zero.  Thus the theorem closes the proposed
stationary-cocycle concentration loophole without asserting that the
conditional-square joining `zeta` has been realized.

All statements below include negative times.

---

## 1. The signed cocycle and its covariance identity

Let `G=Z^q`.  For `n in Z`, define

```text
A(n,x)= sum_(j=0)^(n-1) D(sigma^j x),                  n>0,
A(0,x)=0,
A(n,x)=-sum_(j=n)^(-1) D(sigma^j x),                  n<0.  (1.1)
```

Then for all signed `n,k`, outside one common invariant null set,

```text
A(n+k,x)=A(n,x)+A(k,sigma^n x).                       (1.2)
```

Taking `k=1` in the two possible orders in (1.2) gives the covariance
identity

```text
A(n,sigma x)-A(n,x)=D(sigma^n x)-D(x)                 (1.3)
```

for every `n in Z`.  Explicitly, for `n>0` this follows by cancelling the
middle terms in the two forward sums.  For `n<0`, writing `n=-h`,

```text
A(-h,sigma x)-A(-h,x)
 =-sum_(j=-h)^(-1)D(sigma^(j+1)x)
   +sum_(j=-h)^(-1)D(sigma^j x)
 =D(sigma^(-h)x)-D(x).
```

Thus no sign convention is hidden in the limiting argument.

---

## 2. A compact model retaining the increment coordinate

The weak-limit argument must retain `D` as a continuous coordinate at every
point carrying limiting mass.  This can be arranged without assuming that
`D` or `sigma` is continuous in an initially given model.

Let

```text
G_infinity=G union {infinity}
```

be the one-point compactification of the countable discrete group `G`.
Choose a Borel injection `phi:Omega->[0,1]` and define

```text
Psi(x)=((phi(sigma^j x),D(sigma^j x)))_(j in Z)
```

as a map into the compact metrizable shift space

```text
Y=([0,1] times G_infinity)^Z.                          (2.1)
```

The map is Borel and injective.  Hence its image is Borel and `Psi` is a
Borel isomorphism onto that image.  After pushing `P` forward, the original
system is isomorphic modulo null sets to `(Y,P,S)`, where `S` is the bilateral
shift.  We henceforth use this model.  Put

```text
d(x)=the G_infinity-coordinate at site 0.              (2.2)
```

Then `d(x) in G` for `P`-almost every `x`, `d=D` under the isomorphism, and
the shift `S` is continuous.  Mixing is unchanged.

Translations by elements of `G` extend to homeomorphisms of `G_infinity`
by fixing `infinity`.  On the set where `d(x),d(y) in G`, the map

```text
R(x,y,g)=(Sx,Sy,g+d(y)-d(x))                           (2.3)
```

is continuous.  Indeed, every finite point of `G_infinity` is isolated, so
`d(y)-d(x)` is locally constant there, and finite translations are continuous
also at `infinity`.  Define `R` arbitrarily on the complementary base set;
for definiteness, define it there to be the identity.  This gives a Borel map,
and the exceptional base set is null for every measure used below.

---

## 3. Graph-cocycle limits and the finite invariant component

We first isolate the exact compactness lemma.

### Lemma 3.1 (finite invariant component)

Let `|n_m|->infinity`, let `t_m in G`, and suppose that for a fixed finite
set `K subset G` and a number `delta>0`,

```text
P{A(n_m)-t_m in K} >= delta.                           (3.1)
```

Then there is an `R`-invariant probability measure `rho` on
`Y times Y times G` whose projection to `Y times Y` is `P times P`.

#### Proof

Define a probability measure `J_m` on the compact space
`Y times Y times G_infinity` by

```text
J_m=Law(x,S^(n_m)x,A(n_m,x)-t_m).                     (3.2)
```

Equation (1.3) and invariance of `P` give

```text
R_*J_m=J_m.                                           (3.3)
```

Indeed, the image of the triple in (3.2) under `R` is

```text
(Sx,S^(n_m)(Sx),A(n_m,Sx)-t_m),
```

which has the same law after replacing `x` by `Sx`.

Pass to a weakly convergent subsequence, still denoted by `J_m`, and write
its limit as `J`.  The projection of `J_m` to the first two coordinates is
the graph law

```text
Law(x,S^(n_m)x).
```

Mixing and `|n_m|->infinity` imply that this law converges weakly to
`P times P`.  For product continuous functions this is the usual mixing
identity; finite sums of product functions are uniformly dense in
`C(Y times Y)`.  Consequently

```text
(pi_(1,2))_*J=P times P.                              (3.4)
```

The map `R` is continuous at `J`-almost every point, because (3.4) puts its
base in `{d in G} times {d in G}`.  The bounded a.e.-continuous form of the
portmanteau theorem therefore lets (3.3) pass to the limit:

```text
R_*J=J.                                               (3.5)
```

The finite set `K` is clopen in `G_infinity`, so (3.1) gives

```text
J(Y times Y times K)>=delta.                          (3.6)
```

Let `J^fin` be the restriction of `J` to the invariant Borel set
`Y times Y times G`, and put

```text
a=J^fin(Y times Y times G)>=delta.                    (3.7)
```

Its base projection

```text
nu=(pi_(1,2))_*J^fin
```

is an `(S times S)`-invariant finite measure and satisfies

```text
0<=nu<=P times P.                                    (3.8)
```

The product system `(Y times Y,P times P,S times S)` is ergodic.  For
example, `S` is mixing, hence weakly mixing, and weak mixing is equivalent to
ergodicity of the Cartesian square.  Taking the Radon--Nikodym derivative in
(3.8), its invariance and ergodicity imply

```text
nu=a(P times P).                                     (3.9)
```

Therefore

```text
rho=a^(-1)J^fin                                      (3.10)
```

is the required invariant probability measure with product base.  QED.

The domination in (3.8) is what licenses (3.9).  Merely observing that a
positive amount of mass survives in finite fibers would not by itself show
that its base is the whole product rather than a singular invariant joining.

---

## 4. A measurable translation-equivariant atom selector

Disintegrate the measure from Lemma 3.1 over its product base:

```text
rho(dx,dy,dg)=P(dx)P(dy) kappa_(x,y)(dg),             (4.1)
```

where each `kappa_(x,y)` is a probability on the countable group `G`.
Invariance and uniqueness of disintegration give, for `P times P`-almost
every `(x,y)`,

```text
kappa_(Sx,Sy)=tau_(d(y)-d(x)) kappa_(x,y),            (4.2)
```

where `tau_h` sends `g` to `g+h`.  Since the fiber sigma-algebra is
countable, versions may be chosen so that (4.2) holds simultaneously when
tested on every singleton of `G`.

Every probability `kappa` on a countable set has a largest atom.  To see
this, put `u=sup_g kappa({g})>0`.  If the supremum were not achieved, there
would be infinitely many distinct atoms larger than `u/2`, contradicting
summability.  The set of atoms attaining the maximum is finite and nonempty.

Equip `Z^q` with lexicographic order.  This is a translation-invariant total
order.  Define

```text
F(x,y)=the lexicographically least atom of maximal
       kappa_(x,y)-mass.                              (4.3)
```

The selector is measurable.  Indeed,

```text
M(x,y)=sup_(g in G) kappa_(x,y)({g})
```

is a countable supremum of measurable functions, and for fixed `g` the event
`{F=g}` is the intersection of `{kappa({g})=M}` with the countably many
events `{kappa({h})<M}` for `h<g`.  Translation invariance of lexicographic
order and (4.2) now give the exact equivariance

```text
F(Sx,Sy)=F(x,y)+d(y)-d(x)                             (4.4)
```

for `P times P`-almost every `(x,y)`.

There is no moment or integrability issue in this step: `F` is merely a
measurable `Z^q`-valued function.

---

## 5. Triple descent from a pair coboundary to a one-point transfer

### Lemma 5.1 (pair selector descent)

Suppose `S` is mixing and measurable `F:Y times Y->Z^q` satisfies (4.4).
Then there are a measurable `b:Y->Z^q` and `c in Z^q` such that

```text
d(x)=c+b(Sx)-b(x)                                    (5.1)
```

almost surely.

#### Proof

On `Y^3`, define

```text
H(x,y,z)=F(x,y)+F(y,z)-F(x,z).                        (5.2)
```

The three increments in (4.4) cancel:

```text
[d(y)-d(x)]+[d(z)-d(y)]-[d(z)-d(x)]=0.
```

Hence `H` is invariant under `S times S times S`.  This Cartesian cube is
ergodic.  One can see this without any multiple-mixing assumption: `S` is
weakly mixing, and every finite Cartesian power of a weakly mixing
transformation is ergodic.  Alternatively, the Cartesian cube itself is
twofold mixing on rectangles because its two-point rectangle correlation is
the product of three two-point correlations for `S`.

Thus

```text
H(x,y,z)=h                                             (5.3)
```

almost surely for one fixed `h in Z^q`.  Put

```text
F_0=F-h.
```

Then (5.3) becomes the pair-groupoid identity

```text
F_0(x,y)+F_0(y,z)=F_0(x,z)                            (5.4)
```

for almost every triple.  By Fubini, choose an anchor `a in Y` such that

```text
F_0(a,x)+F_0(x,y)=F_0(a,y)                            (5.5)
```

for almost every `(x,y)`.  Defining

```text
b(x)=F_0(a,x)                                         (5.6)
```

gives

```text
F_0(x,y)=b(y)-b(x).                                   (5.7)
```

Subtracting the version of (5.7) at `(x,y)` from that at `(Sx,Sy)` and
using (4.4),

```text
b(Sy)-b(y)-d(y)=b(Sx)-b(x)-d(x)                      (5.8)
```

for almost every `(x,y)`.  A measurable function whose values agree at two
independent points is almost surely constant.  Write the common value in
(5.8) as `-c`.  Rearrangement gives (5.1).  QED.

The use of the triple product in this proof is only an ergodicity use.  It
does not assume threefold mixing of the original system and is therefore not
circular.

---

## 6. The atom-rigidity theorem and the complete dissipation dichotomy

### Theorem 6.1 (persistent finite-window atom rigidity)

Let `(Omega,F,P,sigma)` be an invertible mixing probability system, let
`D:Omega->Z^q` be measurable, and let `A` be (1.1).  Suppose that there are
integers `n_m` with `|n_m|->infinity`, targets `t_m in Z^q`, a fixed finite
set `K subset Z^q`, and `delta>0` such that

```text
P{A(n_m)-t_m in K}>=delta                             (6.1)
```

for all `m`.  Then there are `c in Z^q` and measurable
`b:Omega->Z^q` such that

```text
D=c+b o sigma-b,                                     (6.2)
A(n)=n c+b o sigma^n-b for every n in Z.              (6.3)
```

#### Proof

Lemma 3.1 constructs the invariant probability `rho`; Section 4 constructs
the selector `F`; Lemma 5.1 proves (6.2).  Equation (6.3) follows by
telescoping for positive and negative `n`.  QED.

### Corollary 6.2 (sharp concentration/dissipation dichotomy)

Exactly one of the following holds.

1. `D` is cohomologous to a constant as in (6.2).
2. For every finite `K subset Z^q`,

   ```text
   sup_(t in Z^q) P{A(n)-t in K}->0 as |n|->infinity. (6.4)
   ```

Moreover, in case 1 there is an exact persistent atom:

```text
liminf_(|n|->infinity) P{A(n)=n c}>0.                 (6.5)
```

#### Proof

If (6.4) fails, choose `|n_m|->infinity`, targets `t_m`, and `delta>0`
satisfying (6.1), and apply Theorem 6.1.

Conversely, suppose (6.2) holds.  Since `b` is countable-valued, some
`u in Z^q` has

```text
p=P{b=u}>0.
```

By mixing,

```text
P{b=u,b o sigma^n=u}->p^2
```

as `|n|->infinity`.  On this event (6.3) gives `A(n)=nc`, proving (6.5).
The two alternatives cannot both hold, already with `K={0}`.  QED.

The assertion is stronger than a variance or local-limit statement and has
no integrability hypothesis.  It also identifies the only possible failure
of complete dissipation: a deterministic drift plus a measurable endpoint
coboundary.

### Corollary 6.3 (rigidity of the target corrections)

Under (6.1), after choosing `b,c` as in Theorem 6.1, there is one fixed finite
set `L subset Z^q` such that

```text
t_m-n_m c in L                                        (6.6)
```

for every `m`.  Hence a subsequence has

```text
t_m=n_m c+k                                           (6.7)
```

with one fixed `k in Z^q`.

#### Proof

Choose a finite `B subset Z^q` with

```text
P{b in B}>1-epsilon,             2 epsilon<delta.
```

By invariance, with probability at least `1-2epsilon`, both `b(x)` and
`b(sigma^(n_m)x)` lie in `B`.  On this event,

```text
A(n_m)-n_m c in B-B.
```

If the event in (6.1) also occurs, then

```text
t_m-n_m c in (B-B)-K.                                 (6.8)
```

If (6.8) failed, (6.1) would be contained in the exceptional endpoint event
of probability at most `2epsilon<delta`, a contradiction.  Take
`L=(B-B)-K`, and pass to a constant subsequence.  QED.

### Corollary 6.4 (a persistent fixed `c_0` detector forces the same rigidity)

Let `H:Y times Y times G->C` be bounded and uniformly vanish in its fiber
coordinate, in the sense that

```text
sup_(x,y in Y)|H(x,y,g)| -> 0 as |g|->infinity.       (6.9)
```

If `|n_m|->infinity`, `t_m in G`, and

```text
limsup_m |int H(x,S^(n_m)x,A(n_m,x)-t_m)dP(x)|>0,    (6.10)
```

then `D` is cohomologous to a constant.  The same conclusion holds for a
fixed scalar detector `phi in c_0(G)`, and remains true after multiplying the
integrand by any uniformly bounded base weight.

#### Proof

Pass to a subsequence on which the modulus in (6.10) is at least
`epsilon>0`, and put `M=||H||_infinity`.  Choose finite `K subset G` so that
the left side of (6.9) is at most `epsilon/2` off `K`.  Then

```text
epsilon
 <=int |H(x,S^(n_m)x,A(n_m,x)-t_m)|dP(x)
 <=M P{A(n_m)-t_m in K}+epsilon/2.                   (6.11)
```

Thus the probability in (6.11) is at least `epsilon/(2M)` (with the zero
case trivial), and Theorem 6.1 applies.  A bounded base multiplier only
changes `M`.  QED.

This formulation removes the need to identify one favorable cell.  If the
**full** stationary sampler defect is a fixed `c_0` function of its physical
displacement, cancellation among cells cannot conceal diffusion: persistence
of the summed defect already forces finite-window mass and hence the affine
cohomology (6.2).  R-275 supplies exactly such fixed `c_0` detectors for a
fixed nonproduct graphical cluster.  What is still absent for the R-272
triangular replicas is a representation of their full conditional-square
defect by one fixed stationary clock and one fixed detector.

### Corollary 6.5 (arbitrary stationary endpoint decorations do not help)

Let `u,v:Omega->Z^q` be arbitrary measurable functions and put

```text
B(n,x)=A(n,x)+u(sigma^n x)-v(x).                     (6.12)
```

If, for `|n_m|->infinity`, a translate of one fixed finite set captures
uniformly positive mass of `B(n_m)`, then `D` is cohomologous to a constant.
The same is true for finitely many fixed endpoint decorations and for a
persistent fixed `c_0` detector of (6.12).

#### Proof

Suppose

```text
P{B(n_m)-t_m in K}>=delta.                            (6.13)
```

Choose finite sets `U,V subset Z^q` carrying all but `epsilon` of the laws of
`u` and `v`, where `2epsilon<delta`.  Invariance gives

```text
P{u o sigma^(n_m) in U, v in V}>=1-2epsilon.          (6.14)
```

On the intersection of (6.13) and (6.14),

```text
A(n_m)-t_m in K-U+V.                                  (6.15)
```

This intersection has probability at least `delta-2epsilon>0`, and the set
on the right of (6.15) is fixed and finite.  Theorem 6.1 applies.  A finite
family is handled by one common choice of finite endpoint ranges.  For a
`c_0` detector, first use the estimate of Corollary 6.4 to obtain (6.13),
then repeat the same restriction.  QED.

Thus allowing a fixed role observable to read the scenery at an unbounded
stationary random offset does not create a loophole.  The offset law is tight
even when the offset is nonintegrable, and its endpoint contribution can be
discarded at a fixed positive probability cost.  Only an `m`-dependent read
or a genuinely nonstationary triangular construction escapes this theorem;
either loses the fixed-observable hypothesis needed for a mixing argument.

---

## 7. Simultaneous atoms and affine rank-one target tables

### Theorem 7.1 (finite simultaneous target rigidity)

Fix `s<infinity`.  For each `m` let `n_i(m) in Z`, `t_i(m) in Z^q`, and let
`K_i subset Z^q` be fixed finite sets, `1<=i<=s`.  Suppose

```text
P{A(n_i(m))-t_i(m) in K_i for every i}>=delta>0.       (7.1)
```

Assume that at least one `|n_i(m)|` tends to infinity.  Then `D` is
cohomologous to a constant `c`.  For every `i` for which
`|n_i(m)|->infinity`, the corrections

```text
t_i(m)-n_i(m)c                                        (7.2)
```

range in a fixed finite set.  After a common subsequence, all such
corrections are constant.

If the `n_i(m)` are pairwise separated, then after a subsequence at most one
of them is bounded.  A bounded one may be made constant; for that index the
set of targets compatible with (7.1) is also finite.  Consequently there are
fixed `k_i` such that, on a common subsequence,

```text
t_i(m)=n_i(m)c+k_i,             1<=i<=s.              (7.3)
```

#### Proof

The simultaneous event is contained in each individual event, so (7.1)
implies the individual lower bound `delta`.  Apply Theorem 6.1 to any
escaping index and Corollary 6.3 to every escaping index.

Under pairwise separation, two bounded time sequences cannot coexist; pass
to a subsequence on which the remaining bounded time is a fixed integer
`n`.  For fixed `n`, if

```text
P{A(n)-t in K_i}>=delta,
```

then only finitely many `t` are possible.  Indeed, summing this probability
over distinct `t` counts every value of `A(n)` at most `|K_i|` times, so the
number of such targets is at most `|K_i|/delta` after choosing a disjoint
subfamily, or directly one may first restrict `A(n)` to a finite set carrying
mass greater than `1-delta`.  A final finite diagonal subsequence proves
(7.3).  QED.

For clarity, the easiest direct proof of the bounded-time sentence is this.
Choose finite `C subset G` with `P{A(n) in C}>1-delta/2`.  Any target cell of
mass at least `delta` intersects `C`, hence `t in C-K_i`, a finite set.

Equation (7.3) is an affine rank-one table: every target vector lies on the
same one-parameter subgroup `n -> nc`, up to a fixed role correction.

---

## 8. Consequence for vector scenery clocks

Let `T` be an invertible probability automorphism and consider the vector
skew product

```text
S((x_a)_(a=1)^q,omega)
 =((T^(D_a(omega))x_a)_(a=1)^q,sigma omega).          (8.1)
```

If Theorem 6.1 applies, write `D_a=c_a+b_a o sigma-b_a`.  The coordinate
change

```text
Phi((x_a)_a,omega)=((T^(-b_a(omega))x_a)_a,omega)     (8.2)
```

conjugates (8.1) to

```text
S_0((z_a)_a,omega)=((T^(c_a)z_a)_a,sigma omega).      (8.3)
```

Indeed,

```text
T^(-b_a(sigma omega)) T^(D_a(omega))x_a
 =T^(c_a-b_a(omega))x_a
 =T^(c_a)z_a.                                        (8.4)
```

Thus persistent clock atoms do not leave a nonlinear random sampler: after
conjugacy, they leave only fixed powers of `T` and the independent clock
base.  The transfer functions `b_a` merely alter fixed observables under the
isomorphism.

For the R-272 pair of scenery replicas take `q=2` and target vectors

```text
t_i(m)=(p_i(a_m),p_i(b_m)).                           (8.5)
```

If a fixed mixing clock supplied a simultaneous positive-mass event of the
form (7.1), Theorem 7.1 would give

```text
p_i(a_m)=c_1 n_i(m)+k_(i,1),
p_i(b_m)=c_2 n_i(m)+k_(i,2).                          (8.6)
```

If both physical rows are pairwise separated, then `c_1,c_2` are nonzero;
otherwise one row difference in (8.6) would be fixed.  Equation (8.6) then
also forces the auxiliary role times to be pairwise separated.  R-277 proves
that

```text
T^(c_1) times T^(c_2)                                 (8.7)
```

inherits order-`s` mixing from `T`, and the fixed `k_(i,a)` are harmless
role pre-shifts.  If, as required in the stationary-clock construction, the
clock base `sigma` also mixes of order `s` (for example it is Bernoulli), then
the product system (8.3) mixes of order `s` as well.  Hence an **honest
fixed-observable realization** of the conditional square through such a
positive stationary cell in such a base would reduce its correlation to the
already controlled order.  If `sigma` is assumed only twofold mixing, no
higher-order inheritance is asserted: `sigma` is a factor of (8.3).

The emphasized hypothesis is not supplied by the graph hierarchy.

---

## 9. Why the theorem does not yet realize the R-272 conditional square

Let

```text
zeta(d(y_i^1,y_i^2)_(i=1)^s)
 =int kappa_x(dy^1) kappa_x(dy^2) dmu(x)              (9.1)
```

be the R-272 conditional-replica square.  Its physical exponent table is

```text
(p_i(a_m),p_i(b_m))_(i=1)^s.                          (9.2)
```

There are four separate provenance issues.

### 9.1 A triangular graph family is not a fixed stationary cocycle

For every `m`, (9.2) is a deterministic table chosen at a new pair of graph
stages.  A fixed cocycle representation would require one system
`(Omega,sigma,D)`, fixed role observables, and auxiliary times `n_i(m)` for
which the desired table is selected with a mass bounded below independently
of `m`.  Neither conditional replication nor weak compactness constructs
these data.  Packaging the stages in a probability mixture assigns masses
tending to zero to escaping stages.  Theorem 6.1 applies only after the
uniform positive lower bound has actually been proved.

### 9.2 A moving cell indicator is not a fixed mixing observable

Even in a proposed clock, the cell

```text
E_m={A(n_i(m))-t_i(m) in K_i for every i}             (9.3)
```

depends on `m`.  Ordinary mixing controls correlations of fixed measurable
sets; it does not license inserting `1_(E_m)` as a new test at every stage.
The affine classification of cells does not by itself turn (9.3) into a
fixed role observable.

### 9.3 Positive mass is necessary for this sampler, not sufficient

A clock correlation is a mixture over all cocycle cells.  A selected cell
can have a nonproduct contribution which is cancelled by other cells.  A
lower bound on its mass supplies neither a signed lower bound for the full
correlation nor an equality identifying the full limit with (9.1).  One
needs a fixed projection, positivity square, or disjoint carrier which
isolates it.  No such isolation follows from Theorem 6.1.

### 9.4 The fixed-read common-anchor obstruction remains

In a fixed auxiliary probability system, two local reads of role `i` from
one source orbit have relative displacement

```text
R_i o S^(n_i(m))
```

for one fixed integer-valued random variable `R_i`.  Stationarity gives

```text
P{R_i o S^(n_i(m))=Delta_i(m)}=P{R_i=Delta_i(m)}.     (9.4)
```

If `|Delta_i(m)|->infinity`, the right side tends to zero, also with every
fixed finite error window.  This is R-283, Theorem 3.1.  Using independent
scenery coordinates avoids (9.4), but then loses the literal common source
anchor whose conditional square stores

```text
int product_i G(y_i^1)G(y_i^2) dzeta=||q||_2^2.       (9.5)
```

Thus the two requirements fail in opposite directions: a common-anchor
fixed read cannot track an escaping replica gap, while independent vector
sceneries do not encode (9.5).  The cohomology conclusion makes the latter
loss explicit through the deterministic conjugacy (8.2)--(8.3).

Consequently Theorem 6.1 is a complete answer to the persistent-atom
question but not an implicit proof that `zeta` is an off-diagonal limit.

---

## 10. Adversarial examples and sharpness checks

### 10.1 Nonmixing odometers show that mixing is essential

R-283 constructs, over the dyadic odometer, a stationary ergodic cocycle
with

```text
P{A(2^m)=t_m}=1/2                                    (10.1)
```

for an arbitrary prescribed target sequence.  Such a cocycle need not be
cohomologous to a constant.  The proof above fails exactly at (3.9): the
base product is not ergodic and the finite component may project to a proper
invariant submeasure.  This verifies that recurrence or ergodicity alone
cannot replace mixing.

### 10.2 Coboundaries attain the conclusion sharply

If `D=c+b o sigma-b` and `P{b=u}=p>0`, then

```text
P{A(n)=nc}>=P{b=u,b o sigma^n=u}->p^2.                (10.2)
```

The persistent atom need not have probability one, and the transfer `b` may
be unbounded and nonintegrable.  Therefore the conclusion cannot in general
be strengthened to `D=c` almost surely.

### 10.3 Independent increments lie in the dissipative branch

For a Bernoulli base and a genuinely random lattice increment which is not
cohomologous to a constant, (6.4) follows even when no local central-limit
theorem is available.  This includes unbounded and nonintegrable increments.
The statement is qualitative and uses no rate.

### 10.4 An abstract XOR joining is irrelevant to the selector theorem

The finite fiber joining `rho` is not assumed to be product in all three
coordinates, nor is pairwise independence promoted to joint independence.
Only its **base** projection is product.  The fiber distribution may be
arbitrary; its maximal atom creates a measurable equivariant section.  Thus
the proof does not invoke the false general principle that every
pairwise-independent joining is product, and an XOR joining does not refute
any step.

---

## 11. Quantifier and circularity audit

1. **Signed times.**  Equations (1.1)--(1.3) hold for every integer `n`, and
   mixing is used only through `|n_m|->infinity`.
2. **No hidden rate.**  The argument uses sequential weak convergence and
   one finite-set tightness lower bound.  No rate of mixing or cocycle moment
   is invoked.
3. **The finite component is not assumed to have product base.**  It first
   gives an invariant submeasure `nu<=P^2`; ergodicity forces
   `nu=aP^2`.
4. **The atom selector is measurable and equivariant.**  Maximal atoms exist
   for every probability on the countable fiber, lexicographic order is
   translation invariant, and all defining comparisons are countable.
5. **Only twofold mixing is used.**  Ergodicity of `S^3` follows from weak
   mixing, itself a consequence of twofold mixing.  No higher-order limit is
   used in Lemma 5.1.
6. **No pairwise-independent-implies-product assertion occurs.**  Product
   structure is proved only for the two-coordinate base projection by
   ordinary mixing.
7. **Simultaneous atoms retain fixed finite arity.**  The common subsequence
   in Theorem 7.1 is a finite diagonal subsequence, not a density-one or
   Cesaro replacement.
8. **The clock theorem is not applied to the triangular replicas.**  Such an
   application would require the missing fixed stationary realization and
   uniform positive cell mass.
9. **Fixed observables are not silently replaced by cell indicators.**  The
   dependence of (9.3) on `m` is recorded explicitly.
10. **The order drop remains conditional on provenance.**  R-277 licenses
    products of fixed nonzero powers once (8.6) is realized; it does not
    create (8.6) or identify the resulting limit with `zeta`.

The exact surviving problem is therefore not concentration of a mixing
integer cocycle.  It is to construct, from the genuine same-sequence graph
hierarchy, a fixed origin-sensitive auxiliary system or operation which
retains the conditional-square common anchor while placing both replica rows
under one lower-order family of fixed observables.  A stationary clock with a
positive moving atom cannot provide a more general row shape than the affine
case already covered by R-277.
