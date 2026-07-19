# Universal one-parameter dilation attempt

This round asks whether an arbitrary `r`-point correlation of a mixing
automorphism `T` can be turned into an ordinary two-point correlation of
two **fixed** observables of one auxiliary mixing automorphism `S`.  The
candidate mechanisms are Gaussian/Poisson/Fock functors, finite and
countable products, coinduction, deterministic and Bernoulli clocks, skew
products, graph-field multiplexers, and operator-valued shifts.

Several of these mechanisms do preserve mixing, and the relevant direction
is proved below.  None supplies the required universal dilation.  A
deterministic one-parameter orbit sees only an affine rank-one family of
time configurations.  A probability clock which tries to enumerate all
configurations either creates a nonmixing factor or averages over random
states.  An infinite dissipative clock can be Poissonized into a genuinely
mixing probability automorphism, but fixed `L^2` observables then attach
vanishing `l^2` weights to the infinitely many configuration tags.  Dividing
those weights out would require tuple-dependent observables or a quantitative
mixing rate.  Gaussian and Fock functors preserve only Hilbert/spectral
pairings and do not preserve the multiplication operation which defines the
original higher correlation.

Thus the round gives precise no-go statements for the proposed dilation
families, not a proof of multiple mixing.

## 1. Exact target and quantifiers

Write `U f=f o T` and, after a common time translation, put

```text
n_0=0,       d=(n_1,...,n_(r-1)) in Z^(r-1).          (1)
```

For one tuple, permuting the observables together with their times and
subtracting the minimum time handles arbitrary negative entries.  Along a
sequence the ordering permutation may vary; split into the finitely many
permutation classes (or pass to a fixed-permutation subsequence) and prove
the limit on each class.  The separated region is

```text
min_(i<j)|n_i-n_j| -> infinity.                       (2)
```

For bounded `f_0,...,f_(r-1)`, set

```text
C_f(d)= integral f_0 product_(i=1)^(r-1) U^(n_i)f_i dmu
        -product_(i=0)^(r-1) integral f_i dmu.         (3)
```

A useful universal dilation would have to provide, for each fixed choice of
`T,r,f_i`, the following:

1. a probability-preserving automorphism `S` such that **twofold mixing of
   `T` alone** proves mixing of `S`;
2. fixed centered `F,G in L^2(S)`, independent of `d`;
3. a code `kappa:Z^(r-1)->Z` proper on every separated sequence, meaning
   (2) implies `|kappa(d)|->infinity`; and
4. an identity

```text
C_f(d)=<F, V^(kappa(d))G>,                            (4)
```

or an approximation whose error tends to zero uniformly on (2).  Here `V`
is the Koopman operator of `S`.  A scalar-weighted identity

```text
w_d C_f(d)=<F,V^(kappa(d))G>                          (5)
```

is useful without a mixing rate only if `w_d` stays bounded away from zero
on separated configurations.  If `w_d->0`, mixing of `S` says only that a
bounded quantity multiplied by an already vanishing weight tends to zero.

Conditions 1--4 immediately prove the requested order-`r` limit.  Therefore
an argument which merely asserts such a dilation, without constructing it
and proving condition 1 independently of higher mixing, has restated the
problem.

There is no set-theoretic obstruction to a proper code: any injection of the
countable set `Z^(r-1)` into `Z` is proper in this sense.  The obstruction is
dynamical and Hilbertian.  A fixed two-point sequence is a Fourier--Stieltjes
coefficient

```text
<F,V^nG>= integral z^n dsigma_(F,G)(z),               (6)
```

and, when `S` is mixing and `F,G` are centered, it belongs to `c_0(Z)`.
Interleaving the values (3) along an arbitrary injection neither constructs
the measure in (6) nor proves its Rajchman property.  Proving the latter from
twofold mixing of `T` is already the desired conclusion.

## 2. Rank-one homomorphism obstruction

The first obstruction applies whenever the auxiliary time literally moves
the original time configuration.

**Lemma 2.1 (rank of a deterministic clock).**  Suppose
`q:Z->Z^(r-1)` satisfies the iteration covariance

```text
q(m+n)=q(m)+q(n).                                     (7)
```

Then there is `a in Z^(r-1)` such that

```text
q(n)=n a.                                             (8)
```

With fixed initial offsets, the most general family is `b+n a`.

**Proof.**  Put `a=q(1)`.  Induction gives (8) for positive integers, (7)
gives `q(0)=0`, and `q(-n)=-q(n)`.  QED.

Thus one power of one automorphism can literally realize only an affine
rank-one subset of the `(r-1)`-parameter configuration space.  For `r>=3`,
the separated configurations

```text
(0,m,m^2,...,m^(r-1)),       m->infinity,             (9)
```

do not lie on any fixed affine ray.  All their pairwise differences tend to
infinity.  Negative powers do not enlarge (8); they merely reverse the ray.

The lemma does not rule out a nonlinear set-theoretic code `kappa`.  It
does rule out every construction in which iteration of `S` is claimed to
realize the encoded tuple while the clock state is deterministic and
state-independent.  A nonlinear code must be stored in an additional state,
which leads to Sections 6--8.

## 3. Finite products, coinduction, and fixed clusters

### 3.1 The direction `T mixing => product mixing`

For nonzero integers `a_1,...,a_q`, let

```text
S=T^(a_1) x ... x T^(a_q) on (X^q,mu^q).             (10)
```

If `T` is mixing, then `S` is mixing.  Indeed, on rectangles,

```text
mu^q(A intersect S^(-n)B)
 =product_j mu(A_j intersect T^(-a_j n)B_j)
 ->product_j mu(A_j)mu(B_j),                          (11)
```

because `|a_j n|->infinity`; finite linear combinations of rectangles are
dense.  If some `a_j=0`, that coordinate is a nontrivial invariant factor,
so this construction is not mixing in general.

### 3.2 Why the product loses the diagonal correlation

For pure tensors, (11) is a product of two-point correlations.  The desired
quantity (3), by contrast, evaluates all functions at transforms of the
same point `x`.  On a nonatomic space the diagonal measure on `X^q` is
singular with respect to `mu^q`, so it cannot be inserted as a fixed
`L^2(mu^q)` density.  Moreover, the unequal-speed map in (10) sends

```text
(x,...,x) |-> (T^(a_1)x,...,T^(a_q)x),                (12)
```

which stays on the diagonal only when all speeds are equal (apart from the
trivial one-point system).  Equal speeds restore the diagonal but give only
one common shift and hence the affine family (8).

The same issue appears for fixed product observables on one copy of `X`.
If

```text
F=product_(i in I) U^(p_i)f_i,
G=product_(j in J) U^(q_j)f_j,                        (13)
```

then

```text
<F,U^n G>
 =integral product_(i in I)U^(p_i)f_i
           product_(j in J)U^(q_j+n)f_j dmu.          (14)
```

The internal differences in each of the two clusters are fixed.  If all
`r>2` displayed sites are required to become pairwise separated, at least
one of the two clusters contains two sites and retains a fixed difference.
Thus (14) covers restricted two-cluster configurations, not arbitrary (2).

Embedding the construction in a larger `Z^(r-1)` action does not change the
rank calculation: powers of one selected group element remain in its cyclic
subgroup.  Allowing a different group element for every tuple abandons the
claim that ordinary mixing of one automorphism `S` supplies the limit.

## 4. Gaussian and bosonic Fock functors

Let `H_R=L^2_0(X,mu;R)` and let `U` be the real Koopman operator.  The
Gaussian functor gives a probability automorphism `G(U)` with

```text
L^2(G(U)) = direct_sum_(q=0)^infinity H_R^(symmetric tensor q),
Gamma(U)  = direct_sum_(q=0)^infinity U^(symmetric tensor q).   (15)
```

Because the original probability space is standard, `H_R` is separable and
the Gaussian realization may be taken on a standard probability space.

### 4.1 Mixing is preserved

Twofold mixing of `T` says

```text
<h,U^n k> -> 0,       h,k in H_R.                     (16)
```

On simple tensors in every chaos `q>=1`, a matrix coefficient of
`(U^n)^(tensor q)` is a product of `q` coefficients from (16), hence tends
to zero.  Symmetrization does not change this conclusion.  Density in each
chaos, followed by approximation by finitely many chaoses in the Hilbert
direct sum, proves

```text
Gamma(U)^n -> projection_onto_constants weakly.       (17)
```

Therefore the Gaussian automorphism is mixing.  The same proof applies to
the bosonic second-quantization/Fock representation.

### 4.2 Wick moments do not preserve base multiplication

For Gaussian first-chaos variables `W(h)`, Wick's formula gives

```text
E product_i W(U^(n_i)h_i)
 = sum_over_pairings product_{{i,j}} <U^(n_i)h_i,U^(n_j)h_j>    (18)
```

when `r` is even, and zero when `r` is odd.  Formula (18) knows only the
Hilbert pairings.  It is not the base moment

```text
integral product_i U^(n_i)h_i dmu.                   (19)
```

An explicit test uses the two-bit Bernoulli shift
`X=({-1,1}^2)^Z`.  At one site let `A,B` be the two independent signs and
put `C=AB`.  Choose any three pairwise-separated integers `n_0,n_1,n_2` and
set

```text
f_0=U^(-n_0)A,   f_1=U^(-n_1)B,   f_2=U^(-n_2)C.     (20)
```

At that tuple,

```text
integral product_i U^(n_i)f_i dmu=E[A B (AB)]=1,      (21)
```

while the three aligned Hilbert vectors are pairwise orthogonal and their
Gaussian third moment is zero.  This falsifies the direct first-chaos/Wick
replacement even on a Bernoulli system.

Trying to restore (19) by a diagonal contraction encounters an analytic
obstruction.  Pointwise multiplication is not a bounded map

```text
L^2(X) tensor_2 L^2(X) -> L^2(X).                     (22)
```

If `mu(A)=1/N` and `f=g=sqrt(N)1_A`, then
`||f tensor g||_2=1` but `||fg||_2=sqrt(N)`.  Hence the missing diagonal
operation cannot be inserted as a bounded Fock intertwiner.  A specially
constructed nonlinear Gaussian observable might encode selected data, but
showing that two fixed such observables encode every tuple would be a new
dilation theorem of the full strength of (4), not a consequence of the
Gaussian functor.

## 5. Poisson functors: one failure and one genuine mixing clock

### 5.1 Poissonizing the probability base is not mixing

Put a Poisson point process of intensity `lambda mu` directly on the
probability space `X`.  The total number of points `N` is finite almost
surely and is invariant under the induced transformation.  Since, for
example,

```text
P(N=0)=exp(-lambda) in (0,1),                          (23)
```

the full Poisson system is not even ergodic.  Conditioning on `N=q` gives
the symmetric factor of the Cartesian power `T^(x q)`; it is mixing when
`T` is mixing because that Cartesian power is mixing by (11) and factors of
mixing systems are mixing.  But this
conditional system has the same product-versus-diagonal and one-lag
limitations as Section 3.

### 5.2 An infinite clock can be Poissonized and really is mixing

There is a less trivial construction.  On the infinite-measure space

```text
Y=X x Z,       nu=mu x counting,                      (24)
```

choose arbitrary integers `a_k` and define

```text
R(x,k)=(T^(a_k)x,k+1).                                (25)
```

This is invertible and preserves `nu`.  Its Koopman operator `W` is mixing
in the zero-type Hilbert sense:

```text
<h,W^n g> ->0,       h,g in L^2(Y).                   (26)
```

For functions supported on finitely many `Z`-layers, the coefficient is
exactly zero for all sufficiently large `|n|`; such functions are dense, so
(26) follows.  Notice that this proof does not require a rate of mixing, or
even mixing, of `T`.

The Poisson suspension of `(Y,nu,R)` has the chaos decomposition

```text
L^2(Poisson(Y))=direct_sum_(q=0)^infinity L^2(Y)^(symmetric tensor q).
                                                                  (27)
```

Here `Y` is standard sigma-finite, so its Poisson configuration space is a
standard classical probability space.  Its total intensity is infinite, so
there is no finite total-point-count random variable analogous to (23); the
finite-intensity nonergodicity argument does not apply.

The tensor argument from Section 4 applied to (26) proves that this Poisson
suspension is a mixing probability automorphism.  Thus an infinite
enumerating clock can indeed be placed inside a mixing probability system.

### 5.3 The fixed-observable tag weight vanishes

This construction still does not yield (4).  Write `h_k,g_k in L^2(X)` for
the layer components of fixed `h,g in L^2(Y)`.  For `n>0`, put

```text
A(k,n)=a_k+...+a_(k+n-1).
```

Then

```text
<h,W^n g>
 =sum_k <h_k, U^(A(k,n)) g_(k+n)>,                    (28)
```

and therefore

```text
|<h,W^n g>|
 <=w_n:=sum_k ||h_k||_2 ||g_(k+n)||_2 ->0.            (29)
```

The last limit is elementary: the two norm sequences lie in `l^2(Z)`, and
`w_n` is a matrix coefficient of the bilateral shift on `l^2`; approximate
both sequences by finite-support sequences.

The cocycle sums `A(k,n)` can store complicated prescribed exponents.  But
in a single-tag or layerwise factorized decoding, every term assigned to a
remote layer pair is multiplied by its layer amplitudes, and (29) forces
the total available amplitude to zero.  Thus such a tagged formula has the
form (5) with `w_d->0`.  Dividing by this weight needs
tuple-dependent rescaling or a quantitative comparison between the mixing
error and `w_d`, neither of which is available.  For the channel-by-channel
encoding under consideration, the full Poisson chaos decomposition does not
remove the issue: every finite-chaos tagged term has the analogous tensor
weight, and fixed observables can be approximated by finitely many chaoses.
This is not a claim that no conceivable nonlinear identity in the Poisson
system exists.  An identity which couples all tags nonlocally and nevertheless
gives the unweighted quantity (3) would itself be a new instance of the
theorem-strength dilation (4).

This is a strict no-go for single-layer and channelwise-factorized
infinite-clock Poisson enumeration.  The resulting `S` is genuinely mixing,
but its mixing is caused by the tag escaping to infinity and is therefore
silent about the unweighted higher correlation of `T`.  Estimate (29) alone
does not classify every coherent sum or cancellation across many layers.

## 6. Bernoulli random clocks and skew products

Random clocks avoid nonmixing deterministic clock factors.  They also lose
deterministic tuple selection.

Let `(Omega,P,sigma)` be a Bernoulli shift, let `c:Omega->Z` depend on the
zero coordinate, and define

```text
S(omega,x)=(sigma omega,T^(c(omega))x).                (30)
```

For `n>0`, write

```text
C_n(omega)=sum_(j=0)^(n-1)c(sigma^j omega).            (31)
```

**Lemma 6.1.**  If `|C_n|->infinity` in probability as `|n|->infinity` and
`T` is mixing, then `S` is mixing.

**Proof.**  Begin with bounded Bernoulli cylinder functions `F,G` and fiber
functions `f,g`; their finite linear span is dense in the product `L^2`.
Split `f,g` into constants and centered parts.  The
constant-constant term mixes by the Bernoulli base, and mixed
constant-centered terms integrate to zero in the fiber.  For centered
`f,g`, the absolute fiber coefficient is uniformly small whenever
`|C_n|>=K`, by ordinary mixing of `T`, and is bounded by
`||f||_2||g||_2` on the exceptional event.  The latter contribution is at
most
`||F||_infinity||G||_infinity||f||_2||g||_2
 P(|C_n|<K)`.  First choose `K`, then use escape in probability.  `L^2`
density completes the proof.  QED.

For example, iid increments in `{1,2}` give `|C_n|>=|n|`, so this is an
explicit mixing random-clock extension of every mixing `T`.

Nevertheless, a fixed correlation in (30) averages the fiber coefficient
over the distribution of `C_n`; it does not evaluate it at a prescribed
tuple.  More generally, if a stationary clock observable `D` satisfied

```text
D(sigma^n omega)=d_n almost surely                    (32)
```

for a deterministic enumeration `d_n`, invariance would make the law of
the left side independent of `n`.  Hence all `d_n` would have to be equal.
Conditioning on a code event `E_d` instead makes the observable depend on
`d`.  Combining all events into one fixed observable attaches probabilities
`p_d=P(E_d)`; for disjoint codes, `p_d->0`, and cancelling them by amplitude
`1/p_d` violates `L^2` summability.

There is an additional diagonal obstruction for vector clocks.  On
`X^r`, relative cocycles act by

```text
(x_0,...,x_(r-1)) |->
(T^(c_0(omega))x_0,...,T^(c_(r-1)(omega))x_(r-1)).    (33)
```

Product measure is invariant, but it makes the fibers independent and loses
(3).  The diagonal measure needed for (3) is invariant under (33) only if
all `c_i(omega)` are equal almost surely.  Indeed, diagonal invariance would
give `T^(c_i-c_j)x=x` almost surely; a nontrivial mixing automorphism has no
nonzero a.e. period.  Equal cocycles again move every coordinate by one
common time and cannot generate arbitrary relative gaps.

## 7. Deterministic state clocks and graph-field multiplexers

The basic probability obstruction is already visible on a countable clock.
If a bijection `P` has one infinite orbit and a probability vector `p` is
`P`-invariant, then `p_i=p_(Pi)` along the orbit.  A positive common value
has infinite sum and value zero gives no mass.  Thus there is no invariant
probability which uniformly follows an infinite deterministic enumeration.
Finite cyclic clocks and compact rotation/odometer clocks do carry invariant
probabilities, but they are nonmixing factors; an extension containing one
cannot be mixing because factors of mixing systems are mixing.

A coordinate multiplexer makes the same point more algebraically.  Let
`phi_k in Z` and place on `X^Z` the graph field

```text
J_phi(x)_k=T^(phi_k)x.                                 (34)
```

Consider a weighted coordinate shift

```text
(S y)_k=T^(a_k)y_(k+1).                               (35)
```

For the graph law `J_(phi)*mu` to be invariant with induced base action
`x|->T^c x`, one must have

```text
a_k+phi_(k+1)=phi_k+c       for every k.              (36)
```

Under (36), iteration gives

```text
(S^n J_phi(x))_k=T^(phi_k+n c)x.                      (37)
```

The apparently arbitrary enumeration `phi_k` cancels, leaving the affine
rank-one motion from Lemma 2.1.  If (36) is dropped, the graph law is not
invariant (the Bernoulli shift gives an explicit free test system).  In fact,
for the power-valued shift (35), a common `c` follows from invariance rather
than being an extra assumption: if
`S J_phi(x)=J_phi(x')`, then every coordinate gives

```text
x'=T^(a_k+phi_(k+1)-phi_k)x.                          (36a)
```

All powers on the right must agree almost everywhere.  A nontrivial mixing
`T` has faithful powers, so the exponents equal one integer `c`.  This
derivation is specific to (35); an arbitrary graph automorphism not written
in powers of `T` is outside this lemma.  If the
graph law is replaced by product measure, (35) may be mixing but the
coordinates are independent and no longer encode the diagonal higher
moment.

One can instead let the transformation move among the different graph laws
indexed by tuples.  Invariance then requires an invariant measure on that
state orbit: an infinite deterministic orbit has no invariant probability,
a compact rotation gives a nonmixing factor, and a random state gives the
averaging problem of Section 6.

## 8. Operator-valued shifts and the orthogonal-tag lemma

Operator-valued shifts package the preceding clock constructions in Hilbert
space.  Let

```text
K=direct_sum_(j in J) H_j                              (38)
```

and let a unitary shift the summands while applying fiber unitaries.  A
finite number of channels covers only finitely many affine rays.  Infinitely
many orthogonal channels encounter the following elementary fact.

**Lemma 8.1 (vanishing tag amplitude).**  If `F,G in K` and distinct remote
configurations are read from summand pairs whose indices escape every finite
set, then the available component products tend to zero.  In the bilateral
shift model the exact aggregate bound is

```text
sum_j ||F_j|| ||G_(j+n)|| ->0.                         (39)
```

**Proof.**  The component norm sequences are in `l^2(J)`.  For a single
escaping pair, at least one component norm tends to zero.  Formula (39) is
the `l^2` convolution estimate proved after (29).  QED.

Consequently, storing every tuple in a separate orthogonal channel yields
only the weighted identity (5) with vanishing weights.  Choosing coefficients
large enough to cancel those weights makes at least one of `F,G` leave
`L^2`; choosing a different rescaled vector for each tuple violates the
fixed-observable requirement.  This remains true for bounded observables,
which are a fortiori in `L^2` on a probability space.

Nonorthogonal storage does not automatically solve the problem.  If it is
implemented by a fixed mixing unitary, every centered matrix coefficient is
already `c_0`; proving that the unweighted values (3) equal such a coefficient
is precisely the missing theorem.  General unitary dilation theorems for
contractions do not preserve the nonlinear multiplication map (22), and a
free/full Fock construction is noncommutative rather than the required
classical probability automorphism.

## 9. Audit for all orders and arbitrary tuples

The obstructions are not confined to order three.

- For `r=2` no dilation is needed: take `S=T`, the two centered input
  observables, and `kappa(n)=n`.  The obstruction begins at `r=3`.
- After normalization, order `r` has `r-1` independent integer parameters.
  One literal state-independent clock satisfying iteration covariance has
  rank one, for every `r>=3`; nonlinear set-theoretic codes are instead
  subject to the state/tag issues of Sections 6--8.
- The polynomial family (9) is pairwise separated for every finite `r` and
  avoids every fixed affine ray.
- Splitting `r` fixed base factors between two fixed observables leaves a
  fixed internal difference in one cluster whenever `r>2`.
- A finite collection of product speeds or channels covers only finitely
  many rays.  Countably many tagged channels have vanishing `l^2` weights.
- Common translation and the finitely many fixed-permutation subsequences
  handle configurations containing negative times; allowing `S^{-n}` merely
  replaces a ray by its reverse.
- Gaussian Wick formulas and Fock tensor coefficients work at every chaos
  order but retain only pair contractions and one common auxiliary lag.
- Random or Poisson clocks can be genuinely mixing, but fixed observables
  average or down-weight the encoded configurations at every order.

Thus none of these routes establishes even the unrestricted order-three
case, and no induction to higher orders is available from them.

## 10. Outcome

The strongest positive facts from the round are exact preservation results:

1. Gaussian/bosonic Fock second quantization of the centered Koopman
   representation of a mixing `T` is mixing.
2. Every finite nonzero-speed Cartesian product of a mixing `T` is mixing.
3. A Bernoulli skew clock whose cocycle escapes in probability is mixing.
4. An arbitrary cocycle over the dissipative counting clock (25) has a
   zero-type Koopman operator, and its Poisson suspension is a mixing
   probability automorphism.

The first unresolved assertion is to couple one of these mixing extensions
to the diagonal multiplication law of `T` with two fixed, non-decaying
observables while representing every separated `(r-1)`-parameter tuple.
The rank lemma rules this out for deterministic homomorphic clocks; diagonal
invariance rules it out for unequal product/skew speeds; Wick's formula and
unbounded multiplication rule it out for the natural Gaussian/Fock map; and
the tag lemma rules it out for orthogonal infinite multiplexing.

A wholly new nonlinear dilation not covered by these mechanisms is not
logically impossible here.  But asserting that it produces (4), that its
observables are fixed, and that `T` mixing makes `S` mixing would be at least
the full theorem-strength step.  No universal dilation has been constructed.

## 11. Independent audit record

Two independent audits checked the round.  The configuration-compatibility
audit confirmed the product and Gaussian mixing proofs, the Wick/Bernoulli
test, the distinction between finite-intensity and infinite-measure Poisson
suspensions, and the `l^2` layer estimate (29).  It required the conclusion
from (29) to be restricted to single-tag or channelwise-factorized decoding:
the bound does not classify every coherent nonlinear sum across layers.
Sections 5.3 and 8 now state that exact scope.

The cube/exchangeability audit confirmed diagonal cocycle invariance and the
orthogonal-tag lemma.  It required three quantifier repairs now incorporated
above: Lemma 6.1 starts with bounded clock cylinders before using `L^2`
density; graph invariance explicitly derives the common base power in
(36a); and negative-time normalization uses finitely many fixed-permutation
subsequences rather than silently fixing one ordering for an arbitrary
sequence.  Neither audit found an error in the surviving no-go lemmas after
these qualifications.
