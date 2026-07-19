# R-611: spectral impulse descent and the exact spatialization wall

**Status:** completed/registered (2026-07-15 UTC).

## 0. Verdict

Let `r=s+1>=3` be the least failed mixing order of an invertible
probability automorphism.  Start with one ordinary cluster of arbitrary
signed, pairwise-separated powers.  The branch gives four exact positive
outputs and one sharp no-go boundary.

1. The cluster has a nonzero top Markov cochannel

   ```text
   C:L2_0(mu)->L2_0(mu)^(tensor s),
   C U=(U^(tensor s))C.                                (0.1)
   ```

   Its Gram `A=C* C` is a positive self-adjoint Markov contraction
   commuting with `U`.  If the retained top coefficient is `a`, then for
   the same fixed anchor `f_0`

   ```text
   <f_0,A f_0>=||C f_0||_2^2
      >=|a|^2/||f_1 tensor ... tensor f_s||_2^2.       (0.2)
   ```

   Thus the top defect really does produce a fixed two-point sequence,

   ```text
   c(n)=<f_0,U^n A f_0>=<C f_0,(U^n)^(tensor s)C f_0>.
                                                               (0.3)
   ```

   It is nonzero at `n=0` and tends to zero as `|n|->infinity`.  This is
   the strongest unconditional pair reduction: the graph scale has not
   become the lag `n`.
2. There is a fixed nonzero measure `rho` dominated both by an anchor
   spectral measure and by the exact remote convolution.  It gives a
   literal cyclic partial-unitary Koopman intertwiner between the two
   common bands.  Since the anchor is mixing, `rho` is Rajchman; every one
   of its signed Fourier tails vanishes.
3. If the particular response has an absolutely continuous part, then on
   a simple Lebesgue column it has the vector-valued multiplier form

   ```text
   (D f)(z)=a(z)f(z),       ess sup_z ||a(z)||<infinity.          (0.4)
   ```

   Fourier transform turns (0.4) into convolution by an `ell^2`
   vector-valued impulse.  Finite Laurent truncations converge only for
   fixed bounded inputs in `L2`; neither operator-norm nor Markov/complete-
   bounded convergence follows.  Every fixed output pairing is an `L1`
   Fourier coefficient and therefore decays.
4. The full `C` is already a normal Markov channel.  Positivity of the
   graph states does **not** imply that the spectral compression
   `C P_ac` is Markov or a factor channel.  The exact band invariant is the
   cb norm of its unital extension.  A separate finite-Laurent theorem
   proves that positive unital Laurent polynomials cannot strongly
   approximate a nontrivial Lebesgue spectral projection.  On finite
   cycles the same obstruction is the negative Dirichlet kernel and its
   `ell^1`/cb norm.
5. Even granting a Markov, or at the hard endpoint a factor,
   spatialization of a nonzero AC intertwiner does not force a remote
   two-point tail.  Stationary noisy parity realizes the soft Markov case;
   hard parity realizes the factor case.  Both have a simple Lebesgue
   first-chaos intertwiner and zero nonzero-lag pair coefficients.

The exact extra property which would kill the response is **joint normality
relative to the anchor-by-remote product measure**, not positivity or cb
norm one of the two marginal channel.  A finite-partition likelihood
martingale defines a spatial uniform-integrability loss `u(lambda)`.  For
an invariant cluster,

```text
u(lambda)=mass of the product-singular part,
u(lambda)>=|a|/product_i ||f_i||_infinity.             (0.5)
```

Every finite graph state and every finite coarse channel still has cb norm
one.  Hence complete positivity alone is blind to (0.5).  If
`u(lambda)=0`, Cartesian ergodicity makes the joining product and kills
`C`; if `u(lambda)>0`, the surviving AC **spectral** column lives in a
jointly singular correspondence and supplies no fixed escaping pair.

The time-one horocycle, Gaussian/Wiener chaos, noisy parity, singular graph
states, and moving finite cyclic spectral kernels test mutually different
parts of this boundary.  None is called a counterexample to Rokhlin's
conjecture.

## 1. Signed least-order setup and the top channel

Let `T` be mixing and suppose it is mixing through order `s=r-1` but not
at order `r`.  After choosing bounded centered real tests, a common
translation of every row, and a subsequence, write

```text
d_(0,m)=0,
min_(0<=i<j<=s)|d_(i,m)-d_(j,m)| -> infinity,          (1.1)

a_m=integral f_0 product_(i=1)^s U^(d_(i,m))f_i dmu
      ->a!=0.                                         (1.2)
```

No `d_(i,m)` is assumed positive or ordered.  A fixed coordinate
permutation can be selected on a subsequence if desired, but none of the
operator formulas needs it.

Let

```text
lambda_m=(Id,T^(d_(1,m)),...,T^(d_(s,m)))_*mu
       ->lambda                                         (1.3)
```

ordinarily on a fixed separable compact model, equivalently on every fixed
finite measurable test.  Minimality says that every proper marginal of
`lambda` is product.  In particular the remote marginal is `mu^s`.

Disintegrate in both directions and put

```text
Q:L2(mu^s)->L2(mu),
  QF(x_0)=E_lambda(F(X_1,...,X_s)|X_0=x_0),

C=Q*:L2(mu)->L2(mu^s).
                                                               (1.4)
```

Both `Q` and `C` are positive unital contractions on every `L^p`, and are
normal Markov maps on `L-infinity`.  Diagonal invariance gives

```text
Q(U^(tensor s))=UQ,             CU=(U^(tensor s))C.    (1.5)
```

Put `H=L2_0(mu)` and `V=U^(tensor s)`.  Proper-product marginals imply

```text
C H subset H^(tensor s).                               (1.6)
```

Indeed, conditional expectation of `Cf` onto any proper set of remote
roles is zero.  For

```text
F=f_1 tensor ... tensor f_s                            (1.7)
```

the retained coefficient is

```text
<C f_0,F>=a                                           (1.8)
```

up to the fixed harmless conjugation convention.  Thus `C|H!=0`.

### 1.1 The exact fixed two-point Gram output

Define

```text
A=C* C=QC:H->H.                                      (1.9)
```

It is positive and self-adjoint as a Hilbert operator, is a Markov
contraction as a composition of Markov maps, and satisfies

```text
AU=UA.                                               (1.10)
```

Cauchy--Schwarz in (1.8) gives (0.2).  Intertwining gives, for every signed
integer `n`,

```text
<C f_0,V^n C f_0>
  =<f_0,C* C U^n f_0>
  =<f_0,U^n A f_0>.                                  (1.11)
```

The two functions `f_0` and `Af_0` are fixed and centered.  Therefore
twofold mixing says

```text
<f_0,U^n A f_0> ->0       as |n|->infinity.           (1.12)
```

Equation (1.11) is important: the failure is not that no pair coefficient
exists.  A quantitative fixed pair exists, but its positive mass is at
lag zero.  To contradict mixing one would have to prove, additionally,
that some graph-dependent escaping number `k_m` can be inserted into
(1.11) while retaining a fixed lower bound.  Nothing in (1.3)--(1.10)
identifies `m` with `n`.

### 1.2 Polar intertwiner

The polar decomposition has the equivariant form

```text
C=J A^(1/2),
J*J=support(A),
J U=V J                 on support(A).                (1.13)
```

The last equation follows from (1.5), (1.10), and uniqueness of polar
decomposition.  Thus a nonzero partial-isometric Koopman intertwiner is
already present.  `J` need not preserve order, constants, products, or
bounded functions.  These are precisely the properties at issue below.

## 2. The fixed common spectral submeasure

Let `K_F` be the reducing cyclic subspace of `V` generated by `F`, and let
`P_F` be its projection.  Put

```text
q_F=P_F C f_0.                                       (2.1)
```

By (1.8), `<q_F,F>=a`, so `q_F!=0`.  The spectral measure of `F` is

```text
tau=sigma_(f_1)*...*sigma_(f_s).                      (2.2)
```

In the cyclic representation `K_F=L2(tau)`, with `F` represented by `1`,
write `q_F=g`.  Then

```text
sigma_(q_F)=|g|^2 tau.                               (2.3)
```

For every Borel set `E subset T`, spectral intertwining gives

```text
sigma_(q_F)(E)
 <=||E_V(E)C f_0||_2^2
 = ||C E_U(E)f_0||_2^2
 <=sigma_(f_0)(E).                                  (2.4)
```

Define

```text
d rho=min(1,|g|^2)d tau.                             (2.5)
```

Then

```text
0!=rho<=sigma_(f_0),              rho<=tau.           (2.6)
```

This is domination, not merely nonsingularity of two types.

There is also a literal common-band unitary.  Set

```text
x=(d rho/d sigma_(f_0))^(1/2)(U)f_0,
y=(d rho/d tau)^(1/2)(V)F.                           (2.7)
```

Both vectors have spectral measure `rho`.  Therefore

```text
R_rho:p(U)x |->p(V)y                                 (2.8)
```

extends from Laurent polynomials to a unitary between their cyclic
subspaces and

```text
R_rho U=V R_rho.                                     (2.9)
```

This is the exact anchor-to-tensor-remote Koopman intertwiner requested by
the spectral route.  It is a Hilbert partial unitary; (2.8) contains no
order or multiplication assertion.

Because `T` is mixing, `sigma_(f_0)` is Rajchman.  Absolute continuity of
`rho` with respect to that measure gives

```text
hat rho(n)->0             as |n|->infinity.           (2.10)
```

In particular `rho` is atomless.  Wiener averaging, convolution powers,
or replacing `R_rho` by its polar partial isometry cannot turn (2.10) into
a nondecaying coefficient.

### 2.1 Exact Host input

Use Host's pairwise-independent-joining theorem only in the following
form.  If weakly mixing probability systems have purely singular centered
maximal spectral types, every pairwise-independent joining is product.  A
mixing system is weakly mixing, and `lambda` has pairwise-product
marginals.  Hence

```text
lambda!=mu^r  =>  the centered maximal type sigma of U
                   is not purely singular to Haar.              (2.11)
```

Equivalently, the ambient centered space has a nonzero AC band.  Equation
(2.11) does **not** imply

```text
rho_ac!=0,                 C P_ac!=0.                 (2.12)
```

The common measure in (2.6) can lie entirely in a singular summand of a
mixed maximal type.  In the rest of the report, every assertion about an
AC response is explicitly conditional on `C P_ac!=0` (or on
`rho_ac!=0`), never inferred from (2.11).

## 3. AC columns and the Fourier/L2 impulse

Let `D` be a nonzero AC compression of `C`.  Direct-integral spectral
theory gives, over one common scalar measure `xi`,

```text
H=integral^direct H_z dxi(z),
K=integral^direct K_z dxi(z),
(Uf)(z)=z f(z),        (VF)(z)=zF(z),
(Df)(z)=D(z)f(z).                                    (3.1)
```

The field is measurable and

```text
ess sup_z ||D(z)||=||D||.                            (3.2)
```

This is all that covariance supplies in arbitrary multiplicity.

On a simple Haar source column, after restricting to a positive-density
level set if necessary, the source fiber is one-dimensional.  Trivialize
the target total-frequency fiber as a separable Hilbert space `K_0`.  Then

```text
(Df)(z)=a(z)f(z),
a in L-infinity(T;K_0),
||D||=ess sup_z ||a(z)||.                             (3.3)
```

For `V=U^(tensor s)`, the spectral variable `z` in (3.3) is the **total**
frequency `z_1...z_s`.  It does not put each remote role in an AC factor.

### 3.1 Exact impulse formula

Choose an orthonormal basis `(e_j)` of `K_0` and write

```text
a(z)=sum_j a_j(z)e_j,
h_(k,j)=integral_T a_j(z)z^(-k)dm(z).                 (3.4)
```

Plancherel gives the `L2` impulse ledger

```text
sum_(k,j)|h_(k,j)|^2
 =integral_T ||a(z)||^2dm(z)
 <=||D||^2.                                          (3.5)
```

For a finite Fourier input `f`, Fourier transform of (3.3) is

```text
widehat((Df)_j)(n)=sum_q h_(n-q,j) hat f(q).          (3.6)
```

Thus an AC intertwiner is exactly a vector-valued time-invariant impulse
operator.  The required boundedness is the multiplier condition
`a in L-infinity(T;K_0)`, not an `ell^1` bound on `h`.

For fixed `f in L2(T)` and fixed measurable `b(z) in K_0` in `L2`,

```text
<Df,V^n b>
 = Fourier_n of [f(z)<a(z),b(z)>],                   (3.7)
```

up to conjugation convention.  The bracketed function is `L1`.  Hence

```text
<Df,V^n b>->0              as |n|->infinity.          (3.8)
```

Taking `b=Dg` gives the scalar density
`alpha(z) conjugate(f(z))g(z)`, where

```text
alpha(z)=||a(z)||^2,             0<=alpha<=||D||^2.   (3.9)
```

This is the AC version of the Gram pair (1.11).  It makes the decay more,
not less, explicit.

### 3.2 What finite Laurent approximation actually proves

Truncate (3.4) in both indices and obtain a vector Laurent polynomial
`a_N`.  Then

```text
a_N->a in L2(T;K_0),
a_N f->a f in L2           for every fixed bounded f. (3.10)
```

The convergence in (3.10) is not uniform over the `L2` unit ball.  Such
uniformity would require

```text
ess sup_z ||a_N(z)-a(z)||->0,                         (3.11)
```

which does not follow from the impulse ledger (3.5).  Nor does truncation
preserve positivity of an ambient `L-infinity` channel.  The elementary
bound for a scalar Laurent polynomial is

```text
||sum_k c_k U^k||_(L-infinity->L-infinity)
 <=sum_k|c_k|,                                       (3.12)
```

and the right side is uncontrolled by `ell^2` convergence.

For a fixed `N`, (3.10) rewrites the response as a finite combination of
fixed-lag pair coefficients.  Every one of those lags is allowed by
mixing.  Choosing `N=N(m)` to follow the inverse graph row replaces a fixed
test by a moving test and is not licensed by ordinary convergence in
(1.3).  Sections 4.2--4.3 prove that demanding Markov control of those
moving Laurent kernels makes a nontrivial band impossible.

## 4. The band Markov/cb invariant

Let `D:L2_0(X,mu)->L2_0(Y,nu)` commute with conjugation.  On bounded
functions define formally

```text
Phi_D f=(integral f dmu)1
       +D(f-integral f dmu).                          (4.1)
```

Define the **normal Markov cb gauge**

```text
s_cb(D)=||Phi_D||_cb                                  (4.2)
```

when (4.1) extends to a normal map
`L-infinity(X)->L-infinity(Y)`, and put `s_cb(D)=infinity` otherwise.

### Proposition 4.1 (exact spatialization criterion)

`D` is the centered restriction of a normal state-preserving Markov
channel if and only if

```text
s_cb(D)=1.                                            (4.3)
```

Indeed, a normal Markov map out of a commutative von Neumann algebra is
unital positive, hence completely positive and completely contractive.
Conversely, (4.1) is unital, and a unital complete contraction between
C-star algebras is completely positive.  Centered range makes it
state-preserving.

When (4.3) holds, define the integrated Kadison defect

```text
kappa(D)=sup_(||f||_infinity<=1)
 integral [Phi_D(|f|^2)-|Phi_D(f)|^2]dnu.             (4.4)
```

Then

```text
kappa(D)=0  <=>  Phi_D is a factor pullback
                       (a unital star homomorphism).  (4.5)
```

The forward implication follows from faithfulness of `nu`: zero integrated
defect puts every bounded `f` in the multiplicative domain.  The reverse
implication is immediate.

For the cluster channel `C`,

```text
s_cb(C|H)=1.                                          (4.6)
```

For a spectral band `E`, however, the relevant map is

```text
D_E=C P_E.                                            (4.7)
```

There is no inequality `s_cb(D_E)<=s_cb(C)`.  The Hilbert projection `P_E`
need not preserve bounded functions, order, or matrix order.  The graph
sequence proves (4.6), not a bound for (4.7).

### 4.2 Positive Laurent projections are trivial

The following exact theorem rules out the most direct attempt to repair
(4.7) by finite positive impulse kernels.

### Theorem 4.2 (Markov--Laurent band no-go)

Let `T` be aperiodic.  If a finite Laurent operator

```text
L=sum_(k in F)c_k U^k                              (4.8)
```

is positive and unital on `L-infinity(X)`, then

```text
c_k>=0,                 sum_k c_k=1.                  (4.9)
```

Suppose `U` has a simple Lebesgue cyclic subspace and positive unital
finite Laurent operators `L_j` converge strongly on that subspace to the
spectral projection `P_E` for a measurable `E subset T`.  Then

```text
m(E)=0  or  m(T\E)=0.                                 (4.10)
```

#### Proof

For (4.9), choose a Rokhlin base whose translates by the finite difference
set `F-F` are disjoint.  Testing `L 1_(T^k B)` on `B` isolates `c_k`.
Positivity makes it real and nonnegative; unitality gives the sum.

On the Lebesgue cyclic subspace write

```text
p_j(z)=sum_k c_(j,k)z^k.                              (4.11)
```

Strong convergence gives `p_j->1_E` in `L2(m)`.  Therefore every Fourier
coefficient

```text
b_k=widehat(1_E)(k)=lim_j c_(j,k)                     (4.12)
```

is nonnegative.  For `0<r<1`, the Poisson integral at `1` gives

```text
sum_k b_k r^|k| <=1.                                  (4.13)
```

Monotone convergence yields `sum_k b_k<=1`.  Hence the Fourier series of
`1_E` is absolutely convergent and represents a continuous function
`phi`.  Since `phi=1_E` almost everywhere, `phi^2=phi` everywhere.  The
circle is connected, so `phi` is constant.  This proves (4.10).  QED.

Signed times are fully included in (4.8).  Negative powers do not create a
second positive cone.

### 4.3 Moving finite cyclic kernels

There is a finite exact version.  On `G=Z/NZ`, let `P_E` be the orthogonal
Fourier projection with multiplier `1_E` on the dual group.  Its convolution
kernel is

```text
k_E(t)=N^(-1)sum_(j in E)exp(2 pi i jt/N).             (4.14)
```

Then

```text
P_E is Markov
 <=> k_E is an idempotent probability
 <=> k_E is uniform on a subgroup H
 <=> E=H^perp.                                       (4.15)
```

For completeness, if `k*k=k` and `M=max_t k(t)`, equality at a point of
maximum in

```text
k(x)=sum_y k(y)k(x-y)<=M sum_y k(y)=M
```

forces every translate by a support point to preserve the maximum set.
The support is therefore a subgroup and `k` is constant on it; total mass
one makes it Haar-uniform.  Fourier transform gives the annihilator mask,
and the converse is immediate.

For prime `N`, the only unital Markov spectral projections are the
constant projection and the identity.  A low-frequency band has Hilbert
norm one but has negative kernel entries, and

```text
||P_E||_cb,L-infinity->L-infinity
 =sum_t |k_E(t)|>1.                                  (4.16)
```

As `N` moves, these finite kernels approximate a genuine AC band in
Hilbert geometry while failing order at every stage.  Restricting to
annihilator masks preserves positivity but approximates subgroup factors,
not an arbitrary Lebesgue band.  This is the moving-finite-kernel wall in
an exactly checkable form.

## 5. What graph positivity does retain: singular mass

Positivity is not lost.  It lives at a different tensor norm.

At finite stage the graph pullback

```text
M_m(f_1 tensor ... tensor f_s)
  =product_i U^(d_(i,m))f_i                          (5.1)
```

is a star homomorphism on a fixed continuous/algebraic tensor model.  It
is completely positive and completely contractive for the uniform norm.
It is generally not a well-defined normal map on
`L-infinity(mu^s)` modulo product-null sets, and it is unbounded from
`L2(mu^s)` to `L2(mu)`.  In the limit, the product remote marginal makes
`C` a normal marginal Markov map, but joint anchor-by-remote multiplication
may remain singular.

### 5.1 Product-normal part theorem

Let `Pi=mu^r`.  The Lebesgue decomposition of the invariant joining is

```text
lambda=c Pi+(1-c)lambda_s,
0<=c<=1,              lambda_s perpendicular Pi.     (5.2)
```

Indeed, the absolutely continuous density is invariant under
`T^(times r)`.  Mixing implies weak mixing, so every finite Cartesian
power is ergodic; the density is therefore constant.

For centered tests, the product component contributes zero.  Hence

```text
a=(1-c)integral product_i f_i dlambda_s,              (5.3)

1-c>=|a|/product_i||f_i||_infinity.                   (5.4)
```

Thus a retained top coefficient quantitatively forces a jointly singular
correspondence.  This does not contradict normality of the one-sided
conditional channel `C`.

### 5.2 A spatial uniform-integrability invariant

Choose increasing finite product partitions `F_N` generating the product
sigma algebra.  On every atom `B in F_N` define the coarse likelihood

```text
w_N|B=lambda(B)/Pi(B).                                (5.5)
```

The `w_N` form a nonnegative `Pi`-martingale with mean one.  The martingale
limit is the density of the absolutely continuous part, hence by (5.2)

```text
w_N->c                 Pi-a.e.                        (5.6)
```

Define the **spatial UI loss**

```text
u(lambda)=1-integral lim_N w_N dPi.                   (5.7)
```

It is independent of the chosen generating filtration and satisfies

```text
u(lambda)=1-c.                                        (5.8)
```

Equivalently it is the mass escaping to arbitrarily high likelihood
levels; `u(lambda)=0` exactly when the likelihood martingale is uniformly
integrable, or equivalently `lambda<<Pi`.

Combining (5.4) and (5.8) proves (0.5).  Every finite coarse joining state
is nevertheless positive with cb norm one.  Consequently

```text
sup_N ||omega_(lambda,F_N)||_cb=1                     (5.9)
```

for product, noisy, and singular graph laws alike.  The pair

```text
(s_cb(C),u(lambda))                                   (5.10)
```

is therefore the useful complete-order invariant: the first coordinate
tests marginal Markov spatialization, while the second tests joint normal
spatialization.  Positivity supplies the first and does not control the
second.

If `u(lambda)=0`, (5.2) makes `lambda=Pi`, so `C|H=0`.  If a response is
nonzero, (5.4) forces `u(lambda)>0`; any AC spectral column is then carried
by a product-singular joining correspondence.  This is the exact no-go
boundary.

### 5.3 Finite graph likelihood ledger

For an equal `N`-atom partition and an `r`-coordinate permutation graph,
the coarse density equals `N^(r-1)` on `N` graph atoms and zero elsewhere.
Thus

```text
integral w_N dPi=1,
||w_N||_2^2=N^(r-1),
(integral sqrt(w_N)dPi)^2=N^(1-r).                    (5.11)
```

The state remains positive/cb-one while its likelihood loses uniform
integrability and its Hellinger vector becomes orthogonal to the product
vector.  Refining a graph correspondence therefore moves in exactly the
opposite direction from the spatial normality needed to kill the defect.

## 6. Gaussian, Fock, and Wiener-chaos linearization

There are two inequivalent Gaussian constructions, and separating them
removes the apparent order descent.

### 6.1 Block-as-first-chaos construction

Let `D:H_R->K_R` be a real contraction intertwining orthogonal
representations.  Gaussian second quantization gives a Markov operator

```text
Gamma(D):Gamma(H_R)->Gamma(K_R),
Gamma(D)|_(chaos n)=D^(symmetric tensor n).           (6.1)
```

If the whole remote block `K_R=H_R^(tensor s)` is declared to be a new
first-chaos space, then

```text
E[G(Df)G(V^nF)]=<Df,V^nF>.                            (6.2)
```

This is an exact external Gaussian spatialization of the Hilbert
intertwiner.  Since the right side tends to zero for fixed `f,F`, it creates
no forbidden tail.  More importantly, the new Gaussian letter indexed by
`F` is not the pointwise product of `s` role observables in the original
system.

### 6.2 Role-preserving Gaussian construction

If the `s` remote roles are Gaussianized separately, their Wick product is
in homogeneous Wiener chaos `s`.  Conditional expectation of a Gaussian
first-chaos variable in any jointly Gaussian coupling lies in remote first
chaos.  Orthogonality of Wiener grades gives, for `s>=2`,

```text
<remote first chaos, remote chaos s>=0.               (6.3)
```

Thus a nonzero map from anchor first chaos to the role product cannot be a
role-preserving jointly Gaussian conditional expectation.  More strongly,
a jointly Gaussian proper-product role joining is product: proper
marginals give zero cross-covariance, and covariance determines the whole
Gaussian law.

Full, symmetric, and free Fock second quantizations have the same grading
equation as (6.1).  They do not turn one first-chaos letter into an
`s`-letter role word.  Promoting the word to a new first chaos is legal but
external; keeping the role grading makes the desired channel zero.

An anchor observable could also be placed in chaos `s`.  Then the retained
quantity is an ordinary two-point coefficient between two fixed
`s`-chaos observables, whose tail again vanishes when the underlying
orthogonal representation is mixing.  No Gaussian choice changes the
lag-zero ledger (1.11) into an escaping lag.

## 7. Mandatory stresses

### 7.1 Stationary noisy parity: AC Markov spatialization

Let every role marginal be the fair Bernoulli shift.  Independently at
each time, put on the `r=s+1` signs the law

```text
2^(-r)(1+theta product_(i=0)^s x_i),       0<|theta|<=1. (7.1)
```

Every proper role-process marginal is product.  For a finite time set
`A`, let `chi_A` be the Walsh character of the anchor.  The top cochannel
satisfies

```text
C chi_A=theta^|A| chi_A^(tensor s),
A chi_A=theta^(2|A|)chi_A.                            (7.2)
```

On first chaos, `C=theta J` between simple Lebesgue representations.  The
full channel has `s_cb=1`.  For the one-site sign,

```text
C(e^2)-(Ce)^2=1-theta^2.                              (7.3)
```

At `|theta|=1`, the anchor is the product of the remote signs (up to one
fixed sign), so `C` is a factor pullback and `kappa(C)=0`.  Nevertheless

```text
<e,U^n A e>=theta^2 1_(n=0).                          (7.4)
```

Thus both the soft Markov and hard factor spatializations have the exact
AC impulse and no nonzero-lag pair coefficient.

For every `theta!=0`, the infinite process joining is singular relative to
the independent role product.  On an `L`-time window its likelihood has

```text
||w_L||_2^2=(1+theta^2)^L,                            (7.5)
```

and its Hellinger affinity is a constant strictly below one to the power
`L`.  Hence `u(lambda)=1`, consistently with Section 5.

This is a positive stationary mixing proper-product joining, not an
off-diagonal graph cluster of the Bernoulli shift, which mixes of all
orders.  It shows exactly what graph origin would still have to exclude.

### 7.2 Gaussian shift

Take the bilateral regular representation and the contraction
`D=theta I`.  Its Gaussian joining has cross-covariance

```text
E[X_0Y_n]=theta 1_(n=0).                              (7.6)
```

The two Gaussian shifts are mixing, and (7.6) is a nonzero AC intertwiner
with no tail.  Trying to split `Y_0` into `s` independent Gaussian roles
moves their product to chaos `s` and makes the first-chaos conditional
expectation orthogonal by (6.3).

### 7.3 Time-one horocycle

For the classical compact horocycle flow, the time-one map is mixing, has
zero entropy, has countable Lebesgue spectrum on the whole centered space,
and is mixing of all orders.  It has no nontrivial Bernoulli factor by
entropy monotonicity.  It has no nontrivial Gaussian factor: a nonzero AC
first Gaussian chaos gives infinite Gaussian entropy, again contradicting
zero entropy of the factor.

Thus even the strongest possible ambient version of Host's conclusion
does not spatialize a Gaussian or Bernoulli factor.  Since the horocycle is
mixing of all orders, all its separated graph clusters are product; it is
a stress for the inference, not a bad system.

### 7.4 Singular graph correspondences

Distinct graphs of powers of an essentially free nonatomic transformation
are product-singular correspondences.  On finite partitions they are
positive states of cb norm one, while (5.11) forces growing likelihood
spikes.  Their ordinary weak limit can have a normal one-sided Markov
channel because the remote marginal becomes product, without acquiring a
joint product density.  This is the precise tensor-norm change hidden by
the phrase “positivity passes to the limit.”

### 7.5 Moving finite-kernel approximations

Low-frequency projections on larger prime cycles have Hilbert norm one
and converge, after spectral rescaling, to an AC band.  Formula
(4.14) gives negative kernel values and (4.16) gives cb norm greater than
one.  Markov masks on those prime cycles are only constants or identity.
Consequently moving finite-dimensional positivity cannot be recovered by
choosing a finer kernel after seeing the graph row.

## 8. Exact endpoint and reopening conditions

Starting from a least failed order, the unconditional operator chain is

```text
nonzero top graph coefficient
 -> nonzero normal Markov intertwiner C
 -> nonzero Markov Gram A=C*C commuting with U
 -> fixed pair c(n)=<f_0,U^nAf_0>, c(0)>0, c(n)->0
 -> fixed Rajchman common submeasure rho
 -> cyclic Hilbert partial unitary R_rho.             (8.1)
```

Host adds only a possibly unrelated nonzero ambient AC band.  If the
response itself meets that band, the extra chain is

```text
C P_ac!=0
 -> vector L-infinity multiplier a(z)
 -> ell^2 Fourier impulse h
 -> fixed L1 pair densities with vanishing Fourier tails.       (8.2)
```

The following additional hypotheses would genuinely close their stated
subproblems, but none follows from the input.

1. An atom in `rho` contradicts mixing.  Equation (2.10) excludes it.
2. Compactness or any finite Schatten class for a nonzero centered
   intertwiner contradicts weak mixing, because translates of one vector
   are weakly null but their images keep constant norm.  The AC multiplier
   is instead maximally noncompact on every nonzero level set.
3. A jointly normal anchor-by-remote gluing has `u(lambda)=0`; Section 5
   then makes the joining product.  Marginal Markov cb norm one is weaker
   and holds in noisy parity.
4. A Markov Laurent approximation of a nontrivial AC band is impossible by
   Theorem 4.2.  Arbitrary Laurent `L2` approximation loses order/cb
   control.
5. A role-preserving Gaussian conditional channel from first chaos to the
   top word is zero by chaos grading.  The external block-first-chaos
   construction preserves the coefficient but not role multiplication.

Accordingly, to obtain a forbidden pair one still needs a same-power
identity producing **fixed** `g,h in L2_0(mu)` and signed
`k_m` with `|k_m|->infinity` such that

```text
limsup_m |<g,U^(k_m)h>|>0.                            (8.3)
```

Equations (1.11), (2.8), (3.6), Gaussian second quantization, and finite
Laurent approximation do not produce (8.3).  Coupling their kernel to
`m` loses exactly the cb/UI control isolated in Sections 4--5.  Proving
that the original one-generator graph sequence supplies such control would
be a new theorem at least as strong as the unresolved order-descent step;
it is not a consequence of spectral singularity, simplicity, a mixing
rate, or an unstated Gaussian factor.

## 9. Checker

The standalone checker `verify_r611_spectral_impulse.py` verifies:

1. noisy-parity proper marginals and the exact Walsh channel
   `C chi_A=theta^|A| chi_A^(tensor s)` with rational arithmetic;
2. the Markov/Kadison and Gram eigenvalue ledgers;
3. graph likelihood, `L2`, and Hellinger formulas (5.11);
4. the finite cyclic classification (4.15), including prime-cycle
   triviality and negative low-pass kernels;
5. equality of convolution cb norm with `ell^1` kernel norm in the tested
   masks;
6. the finite Fourier version of the impulse convolution equation (3.6);
7. Wiener-grade orthogonality `E[X H_s(X)]=0` for `s>=2`.

It prints

```text
R-611 spectral impulse/cb/UI ledgers: PASS.            (9.1)
```

The checker verifies finite algebra only.  It is not represented as a
proof of Host's theorem, horocycle mixing, direct-integral theory, or an
infinite graph-cluster realization.

## 10. Quantifier and provenance audit

1. All time differences are signed; escape always means absolute-value
   escape.  Only a common row translation is used.
2. Every limit from the graph sequence is ordinary and testwise.  Laurent
   truncation is fixed before that limit; moving truncations are used only
   as a stress.
3. Mixing through order `s` is charged exactly for proper marginals.
   Twofold mixing alone is used for the final pair decay (1.12).
4. Host is used only under weak mixing, probability, pairwise independence,
   and purely singular centered maximal types.  Its contrapositive yields
   (2.11), not (2.12).
5. `C` is a normal marginal Markov map.  The full joining need not be a
   normal state relative to `mu^r`; these statements are not conflated.
6. The AC variable is total tensor frequency.  No individual remote AC
   factor, bounded generator, spectral simplicity, or rate is assumed.
7. Gaussian second quantization is labeled external unless its probability
   algebra is proved to be a factor of the source.  Wiener grades are not
   identified.
8. Noisy parity and Gaussian joinings are origin-blind stationary stresses;
   finite cyclic kernels are approximation stresses; horocycle is an
   all-orders-mixing structural stress.  None is claimed to be a bad
   off-diagonal cluster.

## 11. Registry summary

**Mechanism.**  Extract the exact top Koopman cochannel and common cyclic
spectral band, express any response AC column as a vector-valued Fourier
impulse, and test whether graph positivity spatializes the band through
Markov, factor, Gaussian/Fock, or jointly normal channels.

**Strongest exact lemmas.**  Equations (0.2)--(0.3) give the quantitative
fixed Gram pair; (2.5)--(2.9) give a dominated common submeasure and cyclic
partial unitary; Theorem 4.2 excludes nontrivial positive Laurent band
approximations; and (5.4)--(5.8) identify the exact spatial UI loss forced
by a top coefficient.

**First unavailable assertion.**  No retained structure turns the graph
index into an escaping lag of two fixed observables.  Doing so requires
uniform same-index control across a singular graph-to-product boundary;
marginal CP/cb norm one, an AC multiplier, `ell^2` impulse approximation,
or Gaussian grading does not supply it.

**Strength classification.**  Joint product-normality, compact response,
or a Markov approximation of a nontrivial band would each kill the
response, but each is strictly stronger than the derived hypotheses.
The report proves an exact no-go boundary for this spectral-spatialization
mechanism, not multiple mixing.
