# R-686 — Yosida--Hewitt extraction from escaping certificate laws

## 0. Verdict, strongest lemma, and first unsupported step

This branch does **not** prove an order drop.  Its sharp conclusion is
negative, but exact.

Let `S` be a countable discrete address/complexity space with a finite
exhaustion `K_N`, let `theta_m` be uniformly bounded signed certificate laws,
and take either a free-ultrafilter limit or a shift-invariant Banach limit.
The countably additive part of the resulting finitely additive charge is
exactly its atomic part:

```text
a_s = generalized-lim_m theta_m({s}),
theta_ca(A) = sum_(s in A) a_s.                            (0.1)
```

For positive laws `p_m`,

```text
p_ca(S) = sup_N generalized-lim_m p_m(K_N).                (0.2)
```

For signed laws the coefficients in (0.1), not generalized limits of total
variation, are decisive.  A free ultrafilter commutes with the absolute value
of each scalar coordinate; a shift-invariant Banach limit can cancel an
alternating sign at one fixed atom.

Every purely finitely additive charge on `S` annihilates `c_0(S)`.
Consequently a nonzero response to a fixed profile `h` forces a
response-bearing countably additive component only when `h` vanishes at
infinity (or when an equivalent finite-complexity localization is proved).
A bounded response which is `+1` on every accepting escaping certificate is
not such a profile.

The actual graph defect gives the cleanest counteraudit.  On the normalized
shape space, the minimum gap

```text
delta_m = min_(i != j)|n_i(m)-n_j(m)| -> infinity          (0.3)
```

makes the Dirac laws at the moving shapes purely finitely additive, while the
fixed correlation field still has generalized-limit value `rho != 0`.
Thus the fixed graph response alone forces **no** nonzero countably additive
component.

Nor does the pure component yield a fixed two-point obstruction.  A centered
two-point correlation profile of a mixing transformation belongs to
`c_0(Z)`.  Its pullback belongs to `c_0(S)` precisely when the fixed address
map `S -> Z` is proper.  Hence every pure charge pairs with it as zero.
Dropping properness collapses infinitely many escaping certificates to a
bounded lag; allowing the map or the readers to depend on `m` is exactly the
moving-reader error.

The first unsupported step is therefore the following response-localization
assertion:

> From literal one-`T` graph origin, force a nonzero part of the proper-role
> response into one fixed finite-complexity set `K_N` (equivalently, force a
> response-bearing countably additive/ uniformly-integrable component).

At a least failed order, every fixed proper-role atom already tends ordinarily
to zero.  Proving the quoted assertion would freeze a fixed lower-order
witness and close the induction.  Yosida--Hewitt, Komlos, biting compactness,
and Dunford--Pettis do not supply it.

## 1. Least failed signed row and fixed-name laws

Let `T` be an invertible mixing probability-preserving transformation.  If a
finite mixing order fails, let `r >= 3` be the least failed order.  After
passing to an ordinary subsequence, there are fixed bounded centered
functions `f_0,...,f_(r-1)` and signed integer rows

```text
n(m)=(n_0(m),...,n_(r-1)(m))
```

such that

```text
c_m = integral product_(i<r) f_i o T^(n_i(m)) dmu -> rho != 0,
delta_m = min_(i != j)|n_i(m)-n_j(m)| -> infinity.         (1.1)
```

No time is assumed positive and no chronological ordering is used.  A common
translation permits `n_0(m)=0`.  If an ordering is useful, one first passes
to one of the finitely many role permutations and carries the readers with
their roles.

Choose one fixed finite partition `P` which detects the bad cluster, and let
`A` be its finite alphabet.  Write

```text
Y_(i,u)^(m)(x)=P(T^(n_i(m)+u)x).                            (1.2)
```

Let `P_m` be the common-source law of all these role names and let `Q` be the
law of `r` independent copies of the stationary name process.  Least-order
mixing says that for every proper role set `I` and every fixed radius `R`,

```text
d_TV((P_m)_(I,[-R,R]), Q_(I,[-R,R])) -> 0                 (1.3)
```

in the ordinary limit.  Indeed, each role block is one fixed observable;
different role blocks are separated by at least `delta_m-2R`, and there are
at most `r-1` of them.

Equation (1.3) is the fixed-atom input below.  It says nothing about a radius
`R_m -> infinity`.

## 2. An explicit countable address/complexity space

It is important not to hide compactness in the coding.  Fix `r` and `A` and
define four tagged countable sectors.

1. The normalized shape sector is

   ```text
   G_r={a in Z^r:a_0=0 and a_i != a_j for i != j}.         (2.1)
   ```

2. A root address is `(i,v) in [r] x Z`.

3. A finite transcript is

   ```text
   w=(I,alpha,((i_1,u_1,x_1),...,(i_l,u_l,x_l)),b),       (2.2)
   ```

   where `I subseteq [r]` is the declared available role set,
   `alpha in [r] union {star}` is its root label, every `i_j in I`, every
   `u_j in Z`, every `x_j in A`, and the terminal output
   `b in {-1,0,+1}`.  Repeated queries are allowed.  A randomized bounded
   output in `[-1,1]` can be represented exactly by one final external coin
   with conditional mean equal to that output, so a finite output alphabet
   loses no response information.

4. The proper sector consists of the transcripts in (2.2) with
   `I != [r]`.

Put

```text
S_(r,A)=({shape} x G_r)
 disjoint_union ({root} x [r] x Z)
 disjoint_union ({reader} x C_(r,A))
 disjoint_union ({proper} x C_(r,A)^proper).              (2.3)
```

For a transcript set `rad(w)=max_j|u_j|`, with value zero for an empty word,
and define

```text
kappa(shape,a)=max_i|a_i|,
kappa(root,i,v)=|v|,
kappa(reader/proper,w)=length(w)+rad(w).                  (2.4)
```

Then

```text
K_N={s in S_(r,A):kappa(s)<=N}                            (2.5)
```

is finite and increases to `S_(r,A)`.  A deterministic moving root or reader
is a Dirac law in its sector.  An almost-surely finite randomized algorithm
induces a genuine countably additive transcript law.  The difference of its
laws under `P_m` and `Q` is a signed charge of total variation at most two.

The output response is the fixed function

```text
b(s)=terminal output in the reader/proper sectors,
b(s)=0 in the other sectors.                             (2.6)
```

It is bounded but not in `c_0(S_(r,A))`: there are accepting transcripts of
arbitrarily large address and complexity.

The sectors must not be conflated.  Attaching the whole moving shape to every
reader would make every law escape tautologically.  Conversely, quotienting
all physical offsets out of a reader would make every law artificially tight.
The exhaustion (2.4) records exactly the offsets which must be frozen to
obtain fixed observables.

### Lemma 2.1 (every fixed proper transcript coordinate vanishes)

Let `theta_m` be the difference between the `P_m` and `Q` transcript laws of
any common-seed family of algorithms supported on the proper sector.  For
every fixed transcript `s`,

```text
theta_m({s}) -> 0.                                        (2.7)
```

#### Proof

A fixed `s` contains finitely many fixed offsets and omits at least one role.
For a deterministic seed branch, the event of producing `s` is a cylinder in
one fixed proper-role block.  Its probability difference is bounded by the
corresponding term in (1.3).  Integrating over the common external seed does
not change that bound.  This remains true when the decision rule varies with
`m`: once the transcript and its values are fixed, the set of seeds following
that branch is the same under the two experiments.  QED.

Thus a nonzero generalized-limit proper response, if one exists, is already
forced into the non-atomic finitely additive sector.  The theorem below makes
that statement exact.

## 3. Exact Yosida--Hewitt and atomic projection lemmas

Write `ba(Sigma)` for bounded finitely additive real charges with total
variation norm and `ca(Sigma)` for its countably additive subspace.

### Theorem 3.1 (Yosida--Hewitt decomposition)

Let `(Omega,Sigma)` be a measurable space.

* Every positive `nu in ba(Sigma)` has a unique decomposition

  ```text
  nu=nu_ca+nu_pfa,                                        (3.1)
  ```

  where both summands are positive, `nu_ca` is countably additive, and
  `nu_pfa` is pure: if `0<=lambda<=nu_pfa` and `lambda` is countably
  additive, then `lambda=0`.

* The countably additive charges form a projection band in `ba(Sigma)`.
  Hence every signed `theta in ba(Sigma)` has a unique band decomposition
  `theta=theta_ca+theta_pfa`; `|theta_pfa|` is pure.

No topology, tightness, or invariance hypothesis is part of this theorem.

### Theorem 3.2 (countable signed atomic formula)

Let `S` be countable and use its full power set.  For every signed
`theta in ba(S)`, put

```text
a_s=theta({s}).                                           (3.2)
```

Then `sum_s|a_s|<=||theta||`, and

```text
theta_ca(A)=sum_(s in A)a_s,
theta_pfa=theta-theta_ca.                                (3.3)
```

In particular,

```text
theta is pure  iff  theta({s})=0 for every s in S.        (3.4)
```

#### Proof

For every finite `F`, the singleton partition gives
`sum_(s in F)|a_s|<=||theta||`; monotone exhaustion proves absolute
summability.  The series in (3.3) therefore defines a countably additive
signed measure.  The remainder `gamma` has zero value, and hence zero
variation, on every singleton.  If a positive countably additive measure
`lambda` satisfies `lambda<=|gamma|`, then
`lambda({s})=0` for every `s`, so countable additivity gives
`lambda(S)=sum_s lambda({s})=0`.  Thus `|gamma|` is pure.  Uniqueness in
Theorem 3.1 proves (3.3).  QED.

### Corollary 3.3 (`c_0` is exactly the visible countably additive sector)

Every pure `theta` on a countable `S` annihilates `c_0(S)`.  More generally,

```text
theta(h)=theta_ca(h)             for every h in c_0(S).   (3.5)
```

Consequently, if `h in c_0(S)` and `|theta(h)|>=epsilon`, then

```text
||theta_ca|| >= epsilon/||h||_infinity.                  (3.6)
```

Indeed, a pure charge vanishes on finite-support functions by (3.4), and
those functions are uniformly dense in `c_0(S)`.  Conversely, a charge which
annihilates `c_0(S)` has zero singleton coefficients and is pure.

This is the strongest exact lemma of the branch.  It gives a complete answer
to what kind of response can detect tight mass.

## 4. Free ultrafilters are not shift-invariant Banach limits

Let `theta_m in l^1(S)` with `sup_m||theta_m||_1<infinity`.

### 4.1 Free-ultrafilter functional

For a free ultrafilter `U` on `N`, define

```text
L_U(h)=lim_(m->U) sum_s h(s)theta_m(s),
theta_U(A)=L_U(1_A).                                     (4.1)
```

The scalar ultralimit is positive, norm one, multiplicative, and extends
ordinary limits.  It is generally **not** shift invariant.  For example it
takes the indicator of the even integers to either zero or one, while its
shift is the complementary indicator.

### 4.2 Shift-invariant Banach limit

A Banach limit `B:l^infinity(N)->R` is positive, has `B(1)=1`, extends
ordinary limits, and satisfies

```text
B((x_(m+1))_m)=B((x_m)_m).                               (4.2)
```

It need not be multiplicative.  In particular it assigns `1/2` to the even
indicator and zero to the alternating sign.  Define `L_B` and `theta_B` by
replacing the ultralimit in (4.1) by `B`.

Both constructions give bounded finitely additive charges, and in both cases

```text
a_s=L(theta_m({s})),
theta_L^ca(A)=sum_(s in A)a_s.                            (4.3)
```

For a free ultrafilter, continuity of absolute value and finite summation give

```text
||theta_U^ca||
 =sup_N lim_(m->U)|theta_m|(K_N).                        (4.4)
```

For a Banach limit only

```text
||theta_B^ca||
 <=sup_N B(m -> |theta_m|(K_N))                          (4.5)
```

is valid.  The alternating fixed-atom example makes (4.5) strict.  This is
why signed tightness must not be inferred from averaged variation when the
generalized limit is a Banach limit.

For positive laws `p_m`, cancellation disappears and either generalized
limit satisfies the exact formula

```text
p_L^ca(S)
 =sum_s L(p_m({s}))
 =sup_N L(p_m(K_N)).                                     (4.6)
```

Thus `p_L` is pure exactly when every fixed `K_N` has generalized-limit mass
zero.  It is entirely countably additive exactly when the right side of
(4.6) equals `L(p_m(S))`.

For probabilities, ordinary uniform tightness,

```text
lim_(N->infinity) sup_m p_m(S\K_N)=0,                    (4.7)
```

implies that every generalized-limit law is countably additive.  Conversely,
if (4.7) fails, a diagonal subsequence and a free ultrafilter on it produce a
limit with a nonzero pure part.  This is the exact Prokhorov statement on the
discrete certificate space; no generic compactness theorem proves (4.7).

Finally, because the original response `c_m` in (1.1) converges ordinarily,
every free ultrafilter and every Banach limit returns the same `rho`.  The
choice of generalized limit cannot repair a missing localization.

## 5. The sharp delta-at-infinity stress

Let `s_m^+` and `s_m^-` be distinct codes with `kappa(s_m^+)=kappa(s_m^-)=m`
and terminal outputs `+1` and `-1`.  Put

```text
theta_m=(delta_(s_m^+)-delta_(s_m^-))/2.                  (5.1)
```

Then, exactly,

```text
theta_m(S)=0,        ||theta_m||=1,
theta_m(b)=1,
theta_m(K_N)=0 and |theta_m|(K_N)=0 whenever m>N.         (5.2)
```

Every free-ultrafilter or Banach-limit charge is pure, yet its pairing with
the single fixed bounded output `b` is one.  This refutes the implication

```text
fixed nonzero bounded response => nonzero countably additive component.   (5.3)
```

The actual row is the same mechanism without invented codes.  Put

```text
a(m)=(0,n_1(m)-n_0(m),...,n_(r-1)(m)-n_0(m)) in G_r,
p_m=delta_(a(m)),
C_f(a)=integral product_i f_i o T^(a_i) dmu.              (5.4)
```

Equation (0.3) makes `a(m)` leave every finite subset of `G_r`, hence every
generalized-limit `p` is pure.  Nevertheless

```text
p(C_f)=generalized-lim_m C_f(a(m))=rho.                  (5.5)
```

For `r=2`, mixing makes every centered `C_f` a `c_0` profile, and (5.5) is
impossible by Corollary 3.3.  At the least failed `r`, proving the analogous
vanishing on every fully separated tail is precisely the desired
multiple-mixing conclusion.  Calling (5.5) tight would assume the target.

### Exact marked-redirection escape

If a radius-`R` query `(k,u)` is redirected through a distinct role `j != k`,
its new offset
is

```text
u+n_k(m)-n_j(m).                                         (5.6)
```

For `|u|<=R`,

```text
|u+n_k(m)-n_j(m)| >= delta_m-R.                          (5.7)
```

Thus any law supported on such redirected bounded-native-radius readers
escapes every `K_N`.  Equation (5.7) is valid for positive, negative, and
interlaced times.  Marked graph origin gives an exact proper-role compiler,
but its Yosida--Hewitt law is pure unless some different operation returns a
positive fraction of the response to bounded physical offsets.

## 6. Exact uniform-integrability, Komlos, and biting statements

Enumerate `S={s_0,s_1,...}` and fix any full-support probability `q`, for
example `q({s_j})=2^(-j-1)`.  A probability `p_m` has density

```text
F_m(s)=p_m({s})/q({s}) in L^1(q),       ||F_m||_1=1.      (6.1)

```

### Theorem 6.1 (Dunford--Pettis on a probability space)

For a bounded family `H subset L^1(q)`, the following are equivalent:

1. `H` is relatively weakly compact in `L^1(q)`;
2. `H` is uniformly integrable:

   ```text
   lim_(M->infinity) sup_(F in H)
       integral_(|F|>M)|F|dq=0.                          (6.2)
   ```

On a general finite measure space one may equivalently use uniform absolute
continuity of the integrals together with bounded `L^1` norms.

### Lemma 6.2 (discrete UI is exactly uniform tightness)

For the densities in (6.1), uniform integrability is equivalent to

```text
lim_(N->infinity) sup_m p_m(S\K_N)=0.                    (6.3)
```

The same statement holds for a uniformly total-variation-bounded family of
signed laws after replacing `p_m` by total variation and `F_m` by its
absolute density.

#### Proof

If the densities are UI, choose `eta` so that `q(E)<eta` makes all integrals
over `E` small, then choose finite `K_N` with `q(S\K_N)<eta`.  Conversely,
first make all variation outside one finite `K_N` small.  On that finite set
`|F_m(s)|<=1/q({s})` for probabilities; a sufficiently high truncation level
therefore leaves only the small tail.  QED.

### Theorem 6.3 (Komlos)

Let `(Omega,Sigma,q)` be a probability space and let `(F_m)` satisfy

```text
sup_m integral |F_m|dq<infinity.                          (6.4)
```

There are a subsequence `(F_(m_k))` and `F in L^1(q)` such that for **every**
further subsequence `(F_(m_(k_j)))`,

```text
(1/J)sum_(j=1)^J F_(m_(k_j)) -> F     q-almost surely.    (6.5)
```

No uniform integrability is assumed, so (6.5) need not preserve integrals.
If the original family is UI, its Cesaro averages are UI; (6.5), Vitali's
theorem, and uniform integrability then give `L^1` convergence and preserve
the integral.

### Theorem 6.4 (scalar Brooks--Chacon biting lemma)

Let `(Omega,Sigma,q)` be a finite measure space and let `(F_m)` be bounded in
`L^1(q)`.  There are a subsequence, a function `F in L^1(q)`, and measurable
sets `E_j` increasing to full measure (`q(Omega\E_j)->0`) such that, for each
fixed `j`,

```text
F_(m_k)|E_j  ->  F|E_j weakly in L^1(E_j) as k->infinity. (6.6)
```

Equivalently, after removing arbitrarily small decreasing bites, the selected
sequence is uniformly integrable and weakly compact.  The lemma permits all
mass to live in the bites.

### The escaping spike audits all three statements

Take `p_m=delta_(s_m)` at distinct atoms.  Then

```text
F_m(s_m)=1/q({s_m}),       F_m(s)=0 otherwise.            (6.7)
```

The family has unit `L^1` norm but is not UI.  At every fixed atom, every
Cesaro average of every distinct further subsequence tends to zero, so the
Komlos limit is zero while all integrals remain one.  Taking
`E_j=K_j` makes every sufficiently late restriction identically zero; all
mass is in the bite `S\K_j`.  Thus neither theorem produces a nonzero tight
component.  This is the `L^1` density version of the pure Yosida--Hewitt law.

## 7. Why a pure law cannot become a fixed two-point obstruction

### Lemma 7.1 (proper pullback criterion)

For countable discrete spaces `S` and `Zeta`, a map `pi:S->Zeta` satisfies

```text
q o pi in c_0(S) for every q in c_0(Zeta)                (7.1)
```

if and only if `pi` is proper, meaning that `pi^(-1)(F)` is finite for every
finite `F subset Zeta`.  When `Zeta=Z` is the integer lag space, this is
equivalent to finiteness of the inverse image of every bounded integer
interval.

#### Proof

For `q in c_0(Zeta)`, every epsilon-superlevel set of `q` is finite; properness
makes its inverse image finite.  Conversely, apply (7.1) to the indicator of
one singleton of `Zeta`.  QED.

### Corollary 7.2 (pure escape is invisible to fixed pair mixing)

Let `T` be mixing and `f,g in L^2_0(mu)`.  Then

```text
q(k)=<f,U^k g> belongs to c_0(Z).                         (7.2)
```

If `theta` is pure on `S` and `pi:S->Z` is a fixed proper address map, then

```text
theta(s -> <f,U^(pi(s))g>)=0.                            (7.3)
```

This is Corollary 3.3 applied after Lemma 7.1.

The properness qualifier is essential.  A constant map sends an escaping
pure law to a Dirac mass at one lag and pulls `q` back to a constant.  That
produces no mixing contradiction: correlations at one bounded lag may be
nonzero.  Likewise, the coordinate-difference map on the **whole** shape
space `G_r` is not proper, because other coordinates may escape while one
difference stays fixed.  It becomes proper only after restriction to a row
spine (or another support) on which that difference tends to infinity.
Equation (0.3) gives this restricted properness for every pair of roles.

Therefore a pure certificate law cannot, by a fixed proper projection,
produce fixed `f,g` and escaping lags with nonzero correlation.  A proposed
descent must fail one of the hypotheses:

* it finds a response-bearing countably additive component;
* it uses a nonproper collision map, yielding a bounded lag rather than a
  two-point mixing obstruction;
* it lets `pi`, `f`, or `g` move with `m`, in which case qualitative mixing
  is inapplicable.

This is stronger than saying only that mass escapes: it proves that the pure
alternative is orthogonal to every legal fixed two-point test obtainable by
a proper address map.

## 8. Mandatory hard/soft parity stresses

For `x in {-1,+1}^r` and `|rho|<=1`, put

```text
lambda_rho(x)=2^(-r)(1+rho product_i x_i).                (8.1)
```

Every proper role marginal is the fair product law and

```text
E_(lambda_rho) product_i X_i=rho.                         (8.2)
```

At `rho=+/-1` this is hard parity.  At `0<|rho|<1` it is soft parity with full
support.

Take independent copies over stationary sites `ell`.  For hard parity, the
event

```text
A_L={product_i X_(i,ell)=sign(rho) for 0<=ell<L}          (8.3)
```

has parity-law mass one and product-law mass `2^(-L)`, yet every proper role
process has exactly its product law.  Any accepting truth-table certificate
must inspect all `rL` bits.  The code `A_L` therefore escapes in complexity,
and its hardened response may be carried by a pure limit law.

For soft parity, the empirical top-product test distinguishes the `L`-site
law from product with error exponentially small in `L`, while every complete
proper role process remains product.  Biting away the top-likelihood spikes
does not create a proper-role witness.

There is also an important representation warning.  The one-site top product
in (8.2) is a fixed, tight **full-role** response.  Yosida--Hewitt does not
turn it into a proper response.  Choosing the growing likelihood classifier
produces a pure complexity law; choosing the one-site top observable produces
a countably additive full-role law.  The decomposition depends on the
physical certificate encoding, and neither encoding lowers arity.

These stationary parity tails are abstract joinings, not claimed to be
off-diagonal clusters of their coordinate shifts.  They block any inference
using only proper marginals, stationary likelihoods, singularity, or biting
compactness.

## 9. Superlacunary moving readers and one-shape compilers

### 9.1 A fixed Bernoulli system with moving-reader catalogue

Let `Q_m=2^(2^m)` and, for example,

```text
n_0(m)=0,
n_i(m)=(-1)^i Q_m^i,              1<=i<r.                (9.1)
```

Then `delta_m>=Q_m`; the row is signed and superlacunary.  In a product over
layers `m` of stationary iid site vectors `V_k^(m)` with law `lambda_rho`,
let the Bernoulli shift move the site index `k` and define

```text
f_(i,m)(x)=V^m_(-n_i(m),i)(x).                            (9.2)
```

Exactly,

```text
(f_(i,m) o T^(n_i(m)))_(i<r)=(V^m_(0,i))_(i<r)
                             has law lambda_rho.           (9.3)
```

The transformation is Bernoulli and mixes of all orders.  The maximum radius
of the joint reader catalogue grows at least as fast as the row diameter
(the role-zero reader itself has radius zero), so the full certificate laws
escape and may have pure generalized limits.

This is explicitly a **moving-reader/finite-catalogue stress**, not a
fixed-reader bad row.  Any finite catalogue uses finitely many layers; the
countable product packages all finite stages into one ambient Bernoulli
system, but the observable label and its cylinder offset still depend on
`m`.  It shows only that finite graph-stage realizability and even one fixed
all-orders-mixing ambient action do not imply certificate tightness.

### 9.2 Exact Bernoulli Walsh one-shape compiler

For one chosen distinct shape `d_0,...,d_(r-1)`, take an iid Rademacher shift.
Use singleton Walsh support `{0}` for the first `r-1` readers and support

```text
{d_i-d_(r-1):i<r-1}                                     (9.4)
```

for the final reader.  After translating by the chosen shape, every address
`d_i`, `i<r-1`, occurs twice.  The full symmetric difference is empty, while
the symmetric difference of every nonempty proper role family is nonempty.
Thus the full product is one and every proper moment is zero.

Place the same readers on a later shape whose gaps exceed the support
diameter.  All translated supports are disjoint and the full moment is zero.
The compiler is literal iid Bernoulli (hence primitive and all-orders mixing)
but is one-shape, not persistent.

### 9.3 Homogeneous primitive Markov one-shape compiler

Normalize a finite shape to

```text
D={0=d_1<...<d_r=K}.                                     (9.5)
```

On the state `x=(x_0,...,x_(K-1)) in {-1,+1}^K`, append `z` with

```text
p_rho(z|x)
 =1/2(1+rho z product_(d in D\{K})x_d),    |rho|<1.       (9.6)
```

Both transitions are at least `(1-|rho|)/2`.  The uniform `K`-block law is
stationary because summing over the predecessor symbol `x_0` cancels the
interaction.  Every target word can be appended in `K` steps, so the `K`th
transition matrix power is strictly positive.  The stationary Markov shift
is mixing of all orders, and its selected coordinates have exactly the law
(8.1).

Again the memory `K` grows with the chosen shape.  Primitive positivity gives
one-shape realizability, not a fixed chain or fixed-reader persistent row.
This blocks any attempt to infer uniform integrability from finite-stage
primitive compilation.

## 10. Ordinary limits versus generalized-limit bookkeeping

Several limit notions must remain separated.

1. The graph correlation and graph joining are first passed to an **ordinary**
   subsequential limit.  This is legitimate on a fixed countable generating
   algebra of `X^r` and retains countably additive probability laws.

2. On the noncompact discrete certificate space, `delta_(s_m)` converges to
   zero on each fixed singleton but has no ordinary setwise limit on all of
   `P(S)`: the set of even-indexed `s_m` makes the values oscillate.

3. A free ultrafilter selects one side of such oscillation and produces a
   `0`--`1` pure charge.  A shift-invariant Banach limit averages the even and
   odd sides and produces a different pure charge.  Neither is an ordinary
   probability limit on `S`.

4. Because the original response converges ordinarily to `rho`, every such
   generalized limit pairs with the response as `rho`.  Conclusions about an
   ultrafilter-selected infinite set are not automatically ordinary
   conclusions.  A nonzero fixed atom would permit an ordinary subsequence
   extraction, but pure escape provides no atom to freeze.

5. Ordinary coordinatewise convergence of densities or Komlos almost-sure
   convergence can lose total mass.  Uniform integrability is exactly the
   hypothesis which prevents that loss; it is not a consequence of bounded
   `L^1` norm.

## 11. Comparison with the compactness registry (performed after derivation)

The independent derivation above was completed before consulting the
compactness entries.  The comparison shows that the mechanism is compatible
with, rather than a replacement for, the registered frontier.

* **R-669.**  Its maximal-shell mass can escape every fixed filtration level.
  Theorem 3.2 identifies the corresponding generalized-limit shell law as
  pure whenever every fixed shell coefficient vanishes.  Yosida--Hewitt adds
  no returning shell.

* **R-670 / R-624.**  Norm-precompact reader hulls uniformize qualitative
  mixing, while superlacunary Bernoulli monomials are weak-null and
  norm-diffuse.  Uniform integrability of transcript densities is a different,
  `l^1` compactness hypothesis; neither compactness notion follows from graph
  origin, and both freeze a fixed reader if assumed.

* **R-660 / R-675.**  Fixed finite presentation or bounded reader complexity
  permits descent, while primitive one-shape compilers and entropy/reader
  complexity may grow with the shape.  Sections 6 and 9 express the same
  escape as failure of UI, without asserting a new complexity bound.

* **R-680 / R-681.**  Uniformly tight proper-stop radius yields a fixed
  lower-order atom, while marked role redirection costs one moving row gap.
  Lemma 2.1 and formulas (4.3)--(5.7) are the Yosida--Hewitt translation of
  that exact dichotomy: every fixed signed proper atom vanishes, and the
  redirected response is pure.  This report does not re-prove or strengthen
  the stopped-transcript inequality.

* **R-682 / R-683.**  Stationary allocation intensity can dilute across late
  types, and common-tail posterior compactness supplies no cross-row order.
  A Banach limit of those moving types/posteriors is allowed to be pure;
  biting compactness does not create the missing cross-row UI.

The genuinely separate increment here is the signed countable atomic formula,
the free-ultrafilter/Banach-limit distinction, and the proper-pullback
two-point annihilation lemma.  They close the proposed finitely additive
shortcut negatively; they do not promote the Rokhlin target.

## 12. Exact remaining assertion and strength classification

Let `theta_m` be a signed proper-transcript law difference with

```text
theta_m(b) -> rho != 0.                                  (12.1)
```

Lemma 2.1 and Theorem 3.2 imply that every generalized-limit `theta` is pure.
Thus none of the following assertions is a consequence of the compactness
ledger; if literal graph origin forced any one of them under the assumed bad
row, it would immediately contradict Lemma 2.1 and close the induction:

```text
theta_ca(b) != 0;                                         (12.2)

there exist N and epsilon>0 with
 limsup_m |sum_(s in K_N)b(s)theta_m({s})|>=epsilon;       (12.3)

for one full-support probability q, the densities
 s -> b(s)theta_m({s})/q({s}) are uniformly integrable;         (12.4)

there is h in c_0(S) with theta(h) != 0.                  (12.5)
```

For (12.4), uniform integrability first makes the response outside one
`K_N` uniformly small, so it implies (12.3).  Any one of the other forms
also freezes finitely many proper role blocks.  One atom then retains a
nonzero ordinary subsequential probability difference, contradicting (1.3).
Thus a universal proof of (12.2)--(12.5) from literal graph origin is already
solution-strength.  None follows from fixed response, finite additivity,
stationarity, positivity, bounded variation, Komlos averaging, biting
compactness, primitive compilation, or `delta_m -> infinity`.

**Strongest proved lemma.**  Theorems 3.2 and Corollary 3.3, sharpened by
Lemma 7.1: on an explicit countable physical certificate space, the signed
countably additive component is exactly the surviving atom series, the pure
component is exactly the annihilator of `c_0`, and every fixed two-point
profile pulled back through a proper address map lies in that annihilated
class.

**First unsupported step.**  Prove that a nonzero literal graph response has
a response-bearing finite-complexity proper-role component.  The layered
Bernoulli and primitive models show why finite-catalogue realizability cannot
prove it; they are moving-reader/one-shape stresses and are not fixed-reader
bad rows.

## 13. Classical theorem references and checker

The decomposition used in Theorem 3.1 is the classical result of K. Yosida
and E. Hewitt, *Finitely additive measures*, Transactions of the AMS 72
(1952), 46--66.  The subsequence theorem is J. Komlos, *A generalization of a
problem of Steinhaus*, Acta Math. Acad. Sci. Hungar. 18 (1967), 217--229,
DOI `10.1007/BF02020976`.  The biting formulation is the scalar finite-measure
form of J. K. Brooks and R. V. Chacon, *Continuity and compactness of measures*,
Advances in Mathematics 37 (1980), 16--26,
DOI `10.1016/0001-8708(80)90023-7`.

Run

```text
python3 verify_r686_yosida_hewitt_escape.py
```

The checker uses exact integer and rational arithmetic for:

* hard and soft pure-top laws and all proper marginals;
* the signed delta-at-infinity response and finite truncations;
* signed atomic projection and Banach-limit cancellation;
* arbitrary signed superlacunary shapes and the redirection bound;
* the discrete UI/Komlos/biting spike;
* the Walsh and homogeneous primitive Markov one-shape compilers;
* the proper versus constant pullback distinction.
