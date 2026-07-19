# Nonlinear common-core dilations by probability kernels

## 1. Question and verdict

Let `T` be a mixing probability-preserving `Z`-automorphism and suppose that
an `r`-fold separated off-diagonal sequence has a nonproduct cluster joining.
R-083 rules out a large class of attempts to put all moving graph schedules
into one fixed skew product: a one-point graph field has an exact scalar
gauge, and every apparent endpoint schedule telescopes.

The remaining question is whether one can evade that theorem by replacing
the point graph over the common core by a probability kernel.  The short
answer is a sharp dichotomy.

1. A coherent probability-kernel bundle satisfies an exact Markov
   intertwining equation.  On every coordinate whose marginal carries
   nonconstant information about the common core, if the fiber motion is by
   the same coordinate powers and permutations as in R-083, the scalar gauge
   equation is still forced.  This conclusion uses no conditional
   independence of the coordinates and no PID hypothesis.
2. A genuinely nonlinear joint kernel can evade the marginal gauge by
   storing the core only in a highest-order interaction.  A stationary noisy
   secret-sharing kernel does this explicitly: every proper collection of
   fiber coordinates is independent of the core, while their full product is
   a full-rank noisy observation of it.  Such a dilation preserves an
   `r`-point defect at order `r`; it does not turn it into forbidden
   two-point correlation.
3. A Markov-left-invertible kernel is not genuinely anchorless.  It has a
   measurable decoder, so its fibers are disjoint over the decoded core and
   the construction reduces to a graph anchor plus dispensable noise.
4. Relative squaring of an anchor kernel always gives a positive invariant
   two-point channel.  It need not give a separated off-diagonal limit.
   Mixing allows nontrivial invariant Markov self-joinings, so positivity by
   itself is not a contradiction.  Compact transmitted channels would be
   killed by mixing, but the defect-preserving parity and memoryless-noise
   examples are necessarily noncompact.

Thus measure-valued dilation enlarges the class of exact fixed actions, but
the extra generality is too large to force order reduction.  The first
missing assertion is an origin theorem saying that a kernel which is a limit
of the *same separated graph rows* must either expose a nonconstant marginal
anchor or have a nonzero compact transmitted component.  The abstract
kernel equations do not imply either alternative.

Throughout, all spaces are standard probability spaces, all identities of
kernels are modulo the relevant null sets, and arbitrary signed integer
powers are allowed.

## 2. Kernel notation

For standard Borel spaces `X,Y`, write

```text
K : X ~> Y
```

for a probability kernel.  Kernels are composed from left to right:

```text
(K L)(x,C) = int_Y K(x,dy) L(y,C).
```

The associated Markov operator is

```text
V_K : L^infty(Y) -> L^infty(X),
V_K f(x) = int_Y f(y) K(x,dy),
```

so `V_(K L)=V_K V_L`.  If `A` is a measurable map, the same letter denotes
its deterministic kernel.  For a law `mu` on `X`, `mu K` is the pushed law
on `Y`.

Let `(Omega,P,sigma)` be an invertible probability-preserving clock.  A
kernel common-core bundle consists of

```text
K_omega : X ~> Y,        encoder,
R_omega : Y ~> Y,        fiber update,
B_omega : X ~> X.        core update
```

The exact coherence equation is

```text
K_omega R_omega = B_omega K_(sigma omega).                 (2.1)
```

Equivalently, for every bounded measurable `F` on `Y`,

```text
int K_omega(x,dy) int R_omega(y,dy') F(y')
 = int B_omega(x,dx') int K_(sigma omega)(x',dy') F(y').   (2.2)
```

This is the fully quantified replacement for the pointwise graph equation
in R-083.  It says that updating an encoded core point has the same
conditional law as updating the core and then encoding it at the next clock
state.

In Markov-operator notation the same identity is

```text
V_(K_omega) V_(R_omega)
 = V_(B_omega) V_(K_(sigma omega)).                        (2.2a)
```

Assume `mu B_omega=mu` almost surely.  Then

```text
nu(domega,dy)=P(domega) (mu K_omega)(dy)                   (2.3)
```

is stationary for the Markov skew product

```text
(omega,y) ~> (sigma omega, R_omega(y,dy')).                (2.4)
```

Iteration of (2.1) gives, for every `n>=1`,

```text
K_omega R_omega R_(sigma omega) ... R_(sigma^(n-1) omega)
 = B_omega B_(sigma omega) ... B_(sigma^(n-1) omega)
   K_(sigma^n omega).                                      (2.5)
```

There is no endpoint schedule in (2.5) unless it is present in the core
cocycle itself.

It is important not to confuse coherence with mere stationarity.  The
weaker equation

```text
mu K_omega R_omega = mu K_(sigma omega)                    (2.6)
```

only says that the averaged fiber law is invariant.  It need not admit any
core kernel `B_omega` satisfying (2.1).  Consequently an invariant
measure-valued superposition is not automatically a common-core dilation.

If every `R_omega` is implemented by a random map using a fresh uniform
variable, (2.4) can be dilated to a deterministic skew endomorphism and then
to its natural extension.  This standard random-map dilation adds an iid
noise path; it does not strengthen (2.1), preserve a hidden anchor, or
produce a separated two-point graph correlation.

## 3. Recoverable kernels contain an ordinary anchor

The strongest natural notion of a lossless common-core encoder is a Markov
left inverse.  Suppose that for almost every `omega` there is a kernel

```text
D_omega : Y ~> X,
K_omega D_omega = Id_X.                                   (3.1)
```

Then (2.1) determines the core cocycle exactly:

```text
B_omega = K_omega R_omega D_(sigma omega).                 (3.2)
```

More importantly, (3.1) already supplies a measurable anchor.

### Decoder lemma

If `K:X~>Y` and `D:Y~>X` satisfy `K D=Id_X`, then for `mu`-almost every
`x`,

```text
D(y,.)=delta_x for K(x,dy)-almost every y.                 (3.3)
```

On standard Borel spaces there is therefore a measurable map `d:Y->X`, on
the support of `mu K`, such that

```text
d(y)=x for K(x,dy)-almost every y.                         (3.4)
```

Proof.  For fixed `x`, (3.1) says

```text
delta_x = int K(x,dy) D(y,.).
```

The Dirac mass is an extreme point of the convex set of probability
measures, so almost every measure in the barycenter equals `delta_x`.
Applying this on a countable generating algebra and using standardness gives
(3.3)--(3.4).

Thus a Markov-left-invertible encoder may randomize inside the disjoint
fiber `d^(-1){x}`, but it is measurably a point anchor with relative noise.
If the decoded core update is `T^(b(omega))`, all coordinate power schedules
on that decoded factor are subject to the R-083 scalar gauge.  Noise can
carry an additional cocycle, but it cannot turn the decoded endpoint into a
different hyperpower schedule.

This conclusion is stronger than a linear rank condition.  A finite
stochastic matrix can have a signed linear inverse without a stochastic
inverse.  Such a channel reflects correlations algebraically, as in R-082,
but it need not make the input a measurable factor of one output symbol.

## 4. Marginal gauge collapse without conditional independence

This section gives the main positive classification.  Let `C` be finite or
countable, let `(E,eta,S)` be a standard `Z`-system, and let

```text
Q : X ~> E
```

be a `T`--`S` equivariant observation channel:

```text
Q(Tx,.) = S_* Q(x,.).                                     (4.1)
```

For each clock state choose an integer potential

```text
p(omega,c),  c in C,
```

and let `K_omega:X~>E^C` be an *arbitrary joint kernel* whose coordinate
`c` marginal is

```text
(pr_c)_* K_omega(x,.) = Q(T^(p(omega,c))x,.).              (4.2)
```

No product formula, conditional independence, or restriction on the higher
interactions of `K_omega` is imposed.

Let the deterministic fiber update be

```text
(R_omega y)_c
 = S^(a(omega,c)) y_(rho_omega(c)),                        (4.3)
```

where `rho_omega` is a permutation of `C`.  Suppose that the core update is
`B_omega=T^(b(omega))` and that the fiberwise coherence equation holds:

```text
(R_omega)_* K_omega(x,.)
 = K_(sigma omega)(T^(b(omega))x,.)                        (4.4)
```

for almost every `(omega,x)`.

Taking only the `c` marginal in (4.4) gives the exact equation

```text
Q(T^(a(omega,c)+p(omega,rho_omega(c)))x,.)
 = Q(T^(b(omega)+p(sigma omega,c))x,.).                    (4.5)
```

The following elementary fact makes (4.5) rigid.

### Power-separation lemma

Let `T^h` be ergodic for every nonzero integer `h`.  If a probability kernel
`Q:X~>E` satisfies

```text
Q(T^u x,.)=Q(T^v x,.)                                    (4.6)
```

almost surely for distinct integers `u,v`, then `Q(x,.)` is almost surely
constant.  In other words, every nonconstant observation kernel separates
all powers of a totally ergodic transformation.

Proof.  For every set `A` in a countable generating algebra of `E`, the
function `x -> Q(x,A)` is invariant under `T^(u-v)`, hence is constant.
The constants determine one probability measure on `E`.

Since mixing implies total ergodicity, (4.5) yields the scalar gauge

```text
a(omega,c)+p(omega,rho_omega(c))
 = b(omega)+p(sigma omega,c)                              (4.7)
```

for every coordinate whose marginal channel `Q` is nonconstant.  Equation
(4.7) is exactly the graph-bundle equation of R-083.  Its iterates telescope:

```text
rho_omega^(n)
 = rho_omega o rho_(sigma omega) o ... o rho_(sigma^(n-1) omega),
B_n(omega)=sum_(j=0)^(n-1) b(sigma^j omega),
A_n(omega,c)
 = sum_(j=0)^(n-1)
     a(sigma^j omega,
       (rho_(sigma^(j+1) omega) o ... o
        rho_(sigma^(n-1) omega))(c)),
```

where the empty permutation composition is the identity.  Then

```text
A_n(omega,c)+p(omega,rho_omega^(n)(c))
 = B_n(omega)+p(sigma^n omega,c).                          (4.8)
```

The proof used only equality of joint conditional laws and then projected
to one marginal.  It remains valid when the fiber coordinates have
arbitrary conditional dependence, including singular dependence.

For a merely ergodic core the exact residual ambiguity is the channel
stabilizer

```text
H_Q={h in Z : Q(T^h x,.)=Q(x,.) almost surely}.            (4.8a)
```

Equation (4.5) determines the two exponents modulo `H_Q`.  Total ergodicity
makes `H_Q={0}` for every nonconstant `Q` and `H_Q=Z` for a constant `Q`, so
there is no intermediate schedule quotient in the mixing case.

There are only three ways around this argument within the displayed model.

1. The coordinate marginal is constant and the core is stored entirely in
   higher-order interactions.
2. The fiber update at a coordinate is an arbitrary Markov postchannel,
   rather than the prescribed power of one fixed action, and it erases or
   changes the observed information.
3. Only averaged stationarity (2.6), not common-core coherence (4.4), is
   available.

All three exceptions are real.  None supplies order reduction by itself.

### General Markov marginal equation

For completeness, suppose coordinate `c` after the permutation is passed
through a kernel `A_(omega,c):E~>E`, with no assumption that it is an action
power.  Then (4.5) is replaced by

```text
Q(T^(p(omega,rho_omega(c)))x,.) A_(omega,c)
 = int B_omega(x,dx')
       Q(T^(p(sigma omega,c))x',.).                        (4.9)
```

This is the full classification available in the Markov category.  Unless
`A_(omega,c)` is invertible on the transmitted statistical experiment, it
can delete precisely the component on which the two schedules differ.
There is no scalar conclusion from (4.9) in general.

### Higher-interaction cocycle

The information missed by all marginals is still governed by (2.1), but its
equation no longer splits coordinatewise.  For a finite set `A subset C`
and bounded tests `phi_c` on `E`, put

```text
F_A(y)=product_(c in A) phi_c(y_c).
```

Under (4.3), coherence says exactly

```text
int K_omega(x,dy)
    product_(c in A) phi_c(S^(a(omega,c))y_(rho_omega(c)))
 = int B_omega(x,dx') int K_(sigma omega)(x',dy) F_A(y).
                                                                    (4.10)
```

For `|A|=1` this is the marginal equation.  If all proper conditional
moments vanish, the first nonzero constraint may occur only at `A=C`; then
(4.10) constrains one tensor interaction and does not imply any of the
individual exponent equations (4.7).  This is the precise algebraic room in
which secret-sharing kernels evade scalar gauge collapse.

## 5. Finite stochastic matrices

Finite matrices show exactly where positivity, rank, and recoverability
separate.  Use row-stochastic matrices.  Let

```text
K : {1,...,n} ~> {1,...,m},
R : {1,...,m} ~> {1,...,m},
C : {1,...,n} ~> {1,...,n}.
```

The coherence equation is simply

```text
K R = C K.                                                 (5.1)
```

If `D` is stochastic and `K D=I_n`, then

```text
C=K R D.                                                   (5.2)
```

Moreover the rows of `K` have disjoint decoding supports.  Indeed, for
`i!=j`,

```text
0=(K D)_(ij)=sum_y K_(iy)D_(yj),
```

so every `y` with `K_(iy)>0` has `D_(yj)=0`.  The diagonal equality forces
`D_(yi)=1` on the same support.  The output therefore determines `i`
exactly; the remaining randomness is within disjoint fibers.

If `K` merely has full row rank, it has a possibly signed right inverse
`L`, and (5.1) still determines `C=K R L`.  Likewise, for a permutation
matrix `P`,

```text
P^a K=P^b K and rank(K)=n  ==>  P^a=P^b.                  (5.3)
```

This is algebraic reflection, not a measurable decoder.  It explains why a
full-rank noisy channel can preserve every finite mixing defect without
having a positive one-symbol inverse.

If `K` is rank deficient, schedule motion in the invisible subspace is
unconstrained.  The constant-row matrix erases the input and satisfies
`P^aK=P^bK` for every `a,b`.  Deterministic lumping matrices retain only a
quotient, and (5.3) constrains powers only on that quotient.  For an actual
mixing transformation, the power-separation lemma says that a nontrivial
probability-kernel quotient cannot identify two distinct powers pointwise;
an exactly periodic observed quotient would have to be trivial.

Finite-dimensional exact covariance also has a useful no-go consequence.
Let `U` be a weakly mixing Koopman unitary on a centered Hilbert space, let
`V` be any unitary, and let `A` be a compact operator with

```text
U A=A V.                                                   (5.4)
```

Then `A=0`.  Indeed `AA^*` is compact and

```text
U AA^* U^* = A VV^* A^* = AA^*.
```

If `A` were nonzero, a nonzero eigenspace of `AA^*` would be a
finite-dimensional `U`-invariant subspace, forbidden by weak mixing.  In
particular, a fixed finite-output or Hilbert--Schmidt kernel cannot carry a
nonconstant exactly equivariant component into a mixing core action.

This does not rule out a finite-alphabet *process* channel.  Its output space
is the whole bi-infinite process, its Markov operator has infinite rank, and
the memoryless channels below are noncompact on centered process space.

## 6. Compact-group convolution kernels

Let `G` be a compact abelian group with Haar measure and let

```text
K_eta(x,dy)=eta(d(y-x))                                   (6.1)
```

be additive noise.  On a character `chi`,

```text
V_(K_eta) chi = hat(eta)(chi) chi.                         (6.2)
```

Thus the exact visible frequency set is

```text
M_eta={chi : hat(eta)(chi) != 0}.                          (6.3)
```

If all characters in a generating family lie in `M_eta`, the channel is
power-separating: equality of two scheduled input laws forces equality of
the corresponding powers on the generated group factor.  If `eta` is Haar,
every nontrivial coefficient vanishes and all schedule information is
erased.  If `eta` is Haar on a closed invariant subgroup `H`, the channel is
exactly projection to the quotient `G/H`; the scalar gauge is forced on that
quotient and nothing is constrained inside `H`.

When the fixed group action is an automorphism `T`, equivariance of (6.1)
requires `T_*eta=eta`; in particular the visible frequency set is
invariant under the dual action.  This condition is assumed in the scheduled
statements above.

For a mixing algebraic automorphism, every nontrivial invariant quotient is
again totally ergodic, so it cannot identify two distinct powers.  Hence
subgroup convolution gives only the same dichotomy: an informative quotient
forces the gauge, while the erased directions cannot carry a decoded
endpoint.

On a compact group process `G^Z`, coordinatewise noise `eta^Z` is
shift-equivariant.  When every one-site Fourier coefficient is nonzero, all
finite-cylinder characters survive, so the global process channel is
injective on the cylinder algebra and reflects finite mixing defects.  It is
not compact.  If it were compact on the centered space and commuted with the
mixing shift, (5.4) would force it to vanish.  This spectral calculation is
the group version of the full-rank memoryless-channel audit in R-082.

## 7. A genuinely nonlinear noisy-parity dilation

The marginal exception in Section 4 is not pathological.  It has a simple
stationary realization with every proper subfamily completely innocuous.

Let `(X,mu,T)` be mixing and let

```text
H_n(x)=H(T^n x) in {-1,1}
```

be a binary process.  Fix `d>=2` and `0<|rho|<1`.  Conditional on `x`, take
independent fair signs

```text
A_(1,n),...,A_(d-1,n)
```

and independent noise signs `N_n` with `E N_n=rho`, independently over all
times.  Define the last share by

```text
A_(d,n)=H_n(x) N_n product_(j<d) A_(j,n).                 (7.1)
```

Then

```text
product_(j=1)^d A_(j,n)=H_n(x)N_n.                        (7.2)
```

The conditional law of the `d` output processes is a shift-equivariant
kernel from `(X,T)` to the fixed `d`-track shift.  It has the following
properties.

1. Every proper collection of the `d` share processes is iid fair
   Bernoulli and independent of the entire core process.  In particular,
   every one-coordinate marginal in (4.2) is constant, so the marginal
   gauge theorem is deliberately silent.
2. The full `d`-fold interaction is a binary symmetric noisy observation of
   `H`: conditional expectation sends the product character in (7.2) to
   `rho H_n`.
3. The joint extension is a factor of `T` times a Bernoulli shift and is
   mixing whenever `T` is mixing.
4. If a separated `s`-point correlation of the sign process `H` has a
   nonzero cluster, the corresponding correlation of the centered
   full-share product has exactly the factor `rho^s`.  More precisely, if
   `m=E H_0` and `G_n=product_j A_(j,n)-rho m`, then at distinct times
   `n_1,...,n_s`,

   ```text
   E product_i G_(n_i)
    =rho^s E product_i (H_(n_i)-m).
   ```

   The defect remains at order `s`; no two-point defect is created.

At one time the kernel has the density

```text
K_h(a_1,...,a_d)
 = 2^(-d) (1+rho h product_j a_j).                         (7.3)
```

Every proper Fourier character is killed and the top character is sent to
`rho h`.  Across the whole orbit, however, all finite time sets give
multipliers `rho^|F|`; the process Markov operator has infinite rank and is
noncompact.  This is why the compact-intertwiner obstruction does not apply.

For a mixing zero-entropy singular-spectrum source with a binary generator,
R-082 gives an even sharper audit.  The full-share product process is the
usual full-rank noisy observation, and its singular spectral component can
recover the source/Pinsker factor.  The noisy output may have positive
entropy while retaining exactly the bad zero-entropy core.  Thus adding
genuine kernel noise and hiding the core from every proper coalition does
not improve the multiple-mixing order.

This example also explains why conditional iid or pairwise-independent
joining assumptions would be illegitimate here.  The entire signal lives in
a joint top interaction which all proper marginals miss.

## 8. The limiting joining is already a fixed Markov channel

Let a bad `r`-fold cluster be written as

```text
lambda(dx,dz)=mu^(r-1)(dz) K_z(dx),                        (8.1)
```

where `z` denotes the other `r-1` roles.  Diagonal invariance gives

```text
T_remote=T x ... x T  (r-1 factors),
K_(T_remote z)=T_* K_z.                                   (8.2)
```

Therefore its conditional expectation operator

```text
J f(z)=int f(x)K_z(dx)                                    (8.3)
```

is already an exact intertwiner:

```text
U_(T_remote) J = J U_T.                                   (8.4)
```

So at the level of abstract probability kernels, the desired passage from
moving graphs to one fixed action has already occurred when the off-diagonal
joinings converge.  The issue is not existence of a fixed Markov dilation;
it is preservation of graph origin strongly enough to invoke lower-order
mixing.

Relative squaring gives the positive Markov operator

```text
P=J^*J                                                       (8.5)
```

and the corresponding invariant twofold self-joining of the anchor.  If the
cluster is nonproduct then `P` is nonzero on a centered observable.  But
`P` merely commutes with `U_T`.  Mixing transformations can have many
nontrivial commuting Markov operators and invariant self-joinings, including
factor-relative joinings and the positive Markov operator
`(2I+U_T^n+U_T^(-n))/4`.  Twofold mixing only says that
the *off-diagonal graph powers* converge weakly to the product; it does not
say that every invariant self-joining is product.

If `P` were compact on `L^2_0`, the compact commutant argument would force
`P=0`.  Hence every nonproduct bad channel has a noncompact relative square.
Finite-partition approximants `J^*E_QJ` are finite rank, as in R-085, but
they do not commute exactly with `T`; their orbital realizations carry the
moving full-row matching weights.  Passing to the exact commuting operator
loses compactness, while keeping compactness loses exact covariance.  This
is the same boundary in kernel language.

## 9. Can a kernel turn the defect into forbidden two-point correlation?

There are three natural compositions, and none closes the gap.

### 9.1 Decode and compare

If the kernel has a Markov decoder, Section 3 recovers a measurable anchor.
The scalar gauge then telescopes exactly, so the moving hyperpower schedule
does not survive into an internal endpoint difference.

### 9.2 Square the channel

The square `J^*J` detects the defect positively, but gives an arbitrary
invariant two-joining rather than a separated off-diagonal joining.  To
contradict twofold mixing one would have to prove

```text
J^*J is a weak limit of U_T^(k_m),  |k_m|->infinity,        (9.1)
```

or at least produce one unweighted separated graph coefficient converging
to its nonzero quadratic form.  Neither follows from the Markov equations.
R-085 realizes finite squares only with a bounded moving density depending
on two complete rows.

### 9.3 Compare two noisy copies

Two conditionally independent outputs over the same hidden core have
positive common information, but sampling them requires a common-core
selector.  In the parity example all proper-coordinate comparisons are
product; the comparison that sees the core uses both complete share rows.
Its graph realization therefore has the same `2r`-site/full-row cost as the
finite relative-square construction.  Calling the comparison a Markov
kernel changes no site count.

The only general two-point obstruction found here is compactness: an exact
nonzero compact intertwiner between mixing actions is impossible.  Thus a
successful dilation would follow if the persistent defect forced a nonzero
finite-rank or Hilbert--Schmidt transmitted component.  The parity and
full-rank memoryless examples show that arbitrary measure-valued common-core
kernels need not have one.

## 10. Fully quantified theorem package

The useful statements can be summarized as follows.

### Theorem A: kernel cocycle equation

For standard kernel bundles, fiberwise common-core coherence is exactly
(2.1), its `n`-step form is (2.5), and it implies stationary law (2.3).
Stationarity alone is only (2.6) and is strictly weaker.

### Theorem B: recoverability collapse

If `K_omega` has a Markov left inverse, it admits an almost-sure measurable
decoder of the core, (3.2) determines the core update, and the bundle is a
graph-anchor extension with relative noise.  It is not a genuinely
anchorless dilation.

### Theorem C: marginal scalar gauge

Assume `T` is mixing, (4.1)--(4.4) hold, and the common coordinate channel
`Q` is nonconstant.  Then (4.7) holds for every coordinate.  No independence
among coordinates is required.  Consequently all path schedules telescope
as in (4.8), exactly as in R-083.

If only some marginals are nonconstant, the gauge holds on those coordinates
and no marginal equation constrains the constant-marginal coordinates.  Any
schedule freedom on those coordinates can be detected, if at all, only by
higher joint interactions.

### Theorem D: compact-channel obstruction

An exact compact intertwiner into the centered Koopman representation of a
weakly mixing invertible action is zero.  Hence every exact defect-preserving
kernel dilation between mixing actions is noncompact on its transmitted
centered component.

### Proposition E: nonlinear escape is real

The stationary kernel (7.1) is coherent and mixing, every proper share
subsystem is independent of the core, and the full interaction transmits
each `s`-point core correlation with factor `rho^s`.  It evades Theorem C
without lowering correlation order.

## 11. Off-diagonal provenance and limit-order audit

The arguments above do not use a fixed sign convention on a separated row.
A common translate orders any finite signed tuple, and equivariance
identities hold for all `n in Z`.  The statements apply to every finite
`r>=3` and to arbitrary subsequences of separated off-diagonal joinings.

The necessary order of operations is crucial.

1. At each graph stage, the encoder is a Dirac graph and is perfectly
   anchored.
2. Weak convergence of graph laws can turn these Dirac conditionals into a
   diffuse kernel and destroy every measurable decoder.
3. Squaring before the weak limit keeps a diagonal/common graph anchor;
   squaring after the weak limit gives `J^*J`.  These operations do not
   commute.
4. Finite conditioning restores continuity but introduces a moving matching
   density involving two complete graph rows.

Thus a weak limit may be an anchorless nonlinear channel even though every
approximant was a point graph.  What is missing is a uniform property of the
*whole approximating sequence*, not another disintegration of its limit.

## 12. First unresolved assertion and strength

A kernel-dilation proof would need an assertion of the following form.

> **Graph-origin compact-or-marginal alternative.**  If a nonzero channel
> `J` is obtained from one pairwise-separated off-diagonal graph sequence at
> the least failed mixing order, then either (i) some coherent fixed-action
> dilation of `J` has a nonconstant coordinate marginal, or (ii) `J` has a
> nonzero compact equivariant component which is realizable by an unweighted
> separated two-point graph sequence.

Case (i) scalar-gauge collapses by Theorem C and therefore needs an additional
endpoint argument; case (ii) contradicts mixing by Theorem D.  No such
alternative follows from invariance, pairwise independence, positivity,
zero entropy, or standard disintegration.  The stationary parity channel
refutes it for arbitrary equivariant kernels, and the R-082 zero-entropy
noise example refutes any claim that positive noise makes the hidden core
compact or trivial.

The closest more concrete missing statement is (9.1) for a nonzero part of
`J^*J`, or removal of the moving full-row matching weights from the
finite-rank approximants `J^*E_QJ`.  Either would turn the persistent defect
into forbidden two-point correlation and is therefore theorem-strength,
not a routine dilation lemma.

## 13. Status

The probability-kernel cocycle equations, decoder classification, marginal
gauge theorem, compact-intertwiner obstruction, finite-matrix audit,
compact-group audit, and stationary noisy-parity adversary are complete.
They close the direct measure-valued extension of R-083 whenever any
coordinate marginal remains informative.  General joint kernels can evade
that closure by hiding the core in top-order synergy, but the evasion merely
repackages the original high-order defect and supplies no unweighted
two-point correlation.  Reopen this route only with a new theorem specific
to separated graph origin that controls noncompact, purely synergistic
kernels.
