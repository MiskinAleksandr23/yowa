# R-387 — Koopman microlocal defects, CP subordination, and the missing div--curl constraint

## 0. Outcome

At a least failed order three, after a common time translation and passage
to a subsequence, there are fixed **real** bounded centered functions
`f,g,h`, signed integers `a_m,b_m`, and `c!=0` such that

```text
|a_m|, |b_m|, |a_m-b_m| ->infinity,
u_m=U^(a_m)g weakly ->0,
v_m=U^(b_m)h weakly ->0,
int f u_m v_m dmu ->c.                                 (0.1)
```

Three canonical defect objects can be constructed without extra
assumptions.

1. A Young kernel `nu_x` on the value pair `(u,v)`.  For almost every `x`,
   its marginals are the fixed laws of `g` and `h`, its spatial average is
   the product of those laws, but

   ```text
   w(x)=int uv dnu_x(u,v),       int f w dmu=c.          (0.2)
   ```

   Thus the defect is an `x`-dependent coupling invisible to every
   one-wave and unconditional two-wave law.  This is exactly the
   pairwise-independent joining defect; noisy parity realizes it
   abstractly.
2. A one-sided spectral defect measure

   ```text
   gamma_m(B)=<f v_m,E(B)u_m>.                          (0.3)
   ```

   After a subsequence `gamma_m->gamma=q sigma_g`, with
   `q in L2(sigma_g)`, and

   ```text
   gamma_hat(k)=lim_m int f U^(a_m+k)g U^(b_m)h dmu,
   gamma(T)=c.                                         (0.4)
   ```

   Since `sigma_g` is Rajchman, `gamma` is a nonzero Rajchman measure.
   Quadratic spectral defect measures contain less: the individual
   spectral energies are exactly constant and the cross quadratic measure
   is zero.
3. A nonzero WOT operator defect

   ```text
   A_m=U^(-a_m)M_fU^(b_m) ->A,
   <g,Ah>=c.                                           (0.5)
   ```

   Unlike the first two descriptions, this produces an actual fixed
   operator constraint peculiar to both waves being powers of one `U`.
   Define the fixed completely positive Fourier multiplier on `C*(U)` by

   ```text
   Phi_f(U^k)=<f,U^k f>U^k.                            (0.6)
   ```

   Then both maps

   ```text
   Phi_f(B)-A*BA,             Phi_f(B)-ABA*             (0.7)
   ```

   are completely positive.  Equivalently, `A` is a two-sided single
   Kraus suboperator of the fixed convolution channel `Phi_f`.  Its
   Stinespring dilation gives a nonzero contraction intertwining
   `U tensor U` with `U`, and for every `xi`

   ```text
   sigma_(Axi)<=sigma_f*sigma_xi,
   sigma_(A*xi)<=sigma_f*sigma_xi.                     (0.8)
   ```

   In particular a bad triple forces the observable-specific overlap

   ```text
   sigma_g not perpendicular sigma_f*sigma_h,          (0.9)
   ```

   and its two cyclic analogues.  This yields an honest compensated-
   compactness criterion: singularity in (0.9) forces the triple
   correlation to vanish along every such row.

The fixed CP constraint is the strongest surviving lemma.  It does not
close the unrestricted problem.  Regular/Lebesgue spectrum admits nonzero
operators satisfying (0.7); an explicit bilateral-shift Stinespring model
does so.  Bernoulli systems have precisely this spectral freedom while
their actual separated multiplication defects vanish.  Noisy-XOR Markov
intertwiners satisfy the corresponding positivity/equivariance package.
Thus (0.7) is necessary finite-origin information but is not a
classification of WOT limits of the sandwiched multiplication operators
in (0.5).

Two further exact audits explain why standard compensated compactness does
not add the missing classification.

* Spectral powers do not move energy to new spectral cells:
  `||E(B)u_m||=||E(B)g||`.  If a fixed spectral multiplier `P(U)` makes
  `P(U)u_m` norm-precompact, then `P(U)g=0`.  Hence the only fixed compact
  spectral constraint is literal annihilation.
* The basic pseudolocal commutator already fails:

  ```text
  [U,M_phi]=M_(Uphi-phi)U,                              (0.10)
  ```

  which is compact on a nonatomic mixing space only when `phi` is
  constant.  The spectral and multiplication algebras therefore do not
  form the compact-commutator calculus used by H-measures or div--curl.

For any fixed finite martingale filtration, both low-frequency projections
of `u_m,v_m` tend to zero.  Nevertheless a diagonal resolution
`N=N_m->infinity` recovers (0.1).  The two iterated limits are unequal; this
is a precise high--high diagonal defect, but the moving resolution is not a
fixed constraint.

At higher least failed orders the joining/Young kernel and the standard
`U`--`U^(tensor(r-1))` Markov intertwiner generalize.  The CP sandwich
argument does not honestly induct: grouping two or more moving waves makes
its quadratic channel contain correlations of order at least the
uncontrolled order.  No all-order descent is claimed.

---

## 1. Least-order normalization and the raw weak-product defect

Suppose order three is the first possible failure.  Center the three fixed
indicator/simple functions.  Translate all times by the negative of the
first time.  After taking a real sign and a subsequence, obtain (0.1).  The
mixing definition extends from indicators to bounded functions by fixed
simple-function approximation, and treats both signs.  Therefore

```text
U^(a_m)g weakly ->0,       U^(b_m)h weakly ->0.         (1.1)
```

Moreover

```text
int u_m v_m dmu
 =<g,U^(b_m-a_m)h> ->0.                                (1.2)
```

The products are bounded in `L2`, so after a further subsequence

```text
u_m v_m weakly ->w in L2.                              (1.3)
```

Equations (0.1)--(1.2) say

```text
int w dmu=0,              <f,w>=c!=0.                  (1.4)
```

Calling `w` the defect is correct but tautological.  The question is
whether the separate orbit origins of `u_m` and `v_m` impose a fixed
operator constraint which forces `w=0`.

The Hilbert tensor does not solve this.  Since both factors are weakly
null,

```text
u_m tensor v_m weakly ->0 in L2(mu) tensor_2 L2(mu).   (1.5)
```

Pointwise multiplication is not a bounded, or even closable, diagonal
trace from this Hilbert tensor to `L2(mu)`.  If
`P_N={A_(N,1),...,A_(N,N)}` is an equal-mass partition and

```text
F_N(x,y)=sum_(j=1)^N 1_(A_(N,j))(x)1_(A_(N,j))(y),     (1.6)
```

then `||F_N||_(L2(mu^2))=N^(-1/2)->0`, while its diagonal restriction is
identically one.  Any tensor argument must therefore supply genuine trace
regularity; the common Koopman generator does not supply it automatically.

---

## 2. The value-space Young defect kernel

Put `K_g=[-||g||_infinity,||g||_infinity]` and define `K_h` similarly.
Realize the standard probability space on a Polish model.  The measures

```text
eta_m=(x |-> (x,u_m(x),v_m(x)))_*mu                   (2.1)
```

are tight, have fixed first marginal `mu`, and take values in the compact
space `K_g times K_h`.  Extract a weak limit and disintegrate it as

```text
deta(x,u,v)=dmu(x)dnu_x(u,v).                          (2.2)
```

Bounded continuous functions of `x` are dense in `L1(mu)`.  Because every
`eta_m` has the same first marginal, the approximation error is uniform in
`m`; hence the limiting identities below extend from continuous tests to
every bounded measurable `p(x)`.

### Proposition 2.1 (complete Young-kernel ledger)

Let `alpha=g_*mu` and `beta=h_*mu`.  Then, for almost every `x`,

```text
(pr_u)_*nu_x=alpha,              (pr_v)_*nu_x=beta,     (2.3)
```

while

```text
int_X nu_x dmu(x)=alpha tensor beta.                   (2.4)
```

The weak product defect is

```text
w(x)=int uv dnu_x(u,v),                                (2.5)
```

and satisfies (1.4).

#### Proof

For bounded `p` and continuous `Phi` on `K_g`, mixing gives

```text
int p(x)Phi(u_m(x))dmu
 =int p U^(a_m)(Phi o g)dmu
 ->int p dmu int Phi(g)dmu.                            (2.6)
```

Passing to (2.2), then varying `p` and `Phi`, proves the first marginal in
(2.3); the second is identical.  For continuous `Phi,Psi`,

```text
int Phi(u_m)Psi(v_m)dmu
 =int Phi(g)U^(b_m-a_m)Psi(h)dmu
 ->int Phi d(alpha) int Psi d(beta),                   (2.7)
```

which proves (2.4).  Finally test (2.1) against `p(x)uv`.  The limit is both
`int p w dmu` by (1.3) and
`int p(x)int uv dnu_x dmu(x)`, proving (2.5).  QED.

Thus every conditional value coupling has the correct fixed marginals and
the average coupling is product.  The defect is solely the dependence of
the coupling on the anchor `x`.  This is not a div--curl conclusion; it is
the value-level form of the limiting pairwise-independent joining.

There is a canonical dynamical lift.  If
`Gamma_(0,a_m,b_m)->lambda`, disintegrate

```text
dlambda(x,y,z)=dmu(x)dkappa_x(y,z).                    (2.8)
```

Pairwise product marginals say that each `kappa_x` has both marginals `mu`
almost everywhere and that `int kappa_xdmu=mu times mu`.  Diagonal
invariance gives the fixed equivariance

```text
kappa_(Tx)=(T times T)_*kappa_x.                        (2.9)
```

The Young kernel is the pushforward of `kappa_x` by `(g,h)`.  Conversely,
`int f(x)g(y)h(z)dlambda=<f,w>`.  Hence this kernel plus its dynamical lift
is an exact reformulation of the joining defect, not a proof that it
vanishes.

---

## 3. Spectral defect measures

Let `E` be the projection-valued spectral measure of `U` on the
complexification of `L2(mu)`, and let

```text
sigma_g(B)=||E(B)g||_2^2.                              (3.1)
```

### Proposition 3.1 (one-sided `L2` spectral defect measure)

For every `m`, the formula

```text
gamma_m(B)=<f v_m,E(B)u_m>                             (3.2)
```

defines a finite complex measure.  It has a density `q_m in L2(sigma_g)`
with

```text
||q_m||_(L2(sigma_g))<=||f||_infinity||h||_2.          (3.3)
```

After a subsequence, `q_m` converges weakly in `L2(sigma_g)` to `q`, and
`gamma=q sigma_g` satisfies (0.4).  In particular `gamma!=0`.

#### Proof

For a bounded Borel `phi`, put

```text
L_m(phi)=<f v_m,phi(U)u_m>.                            (3.4)
```

Since the spectral measure of `u_m=U^(a_m)g` is exactly `sigma_g`,

```text
|L_m(phi)|
 <=||f v_m||_2||phi(U)u_m||_2
 <=||f||_infinity||h||_2
       (int|phi|^2 dsigma_g)^(1/2).                    (3.5)
```

Riesz representation on `L2(sigma_g)` gives `q_m` and (3.3).  Weak
compactness gives `q`.  For the character `z^k`,

```text
L_m(z^k)=int f U^(a_m+k)g U^(b_m)h dmu.                (3.6)
```

The case `k=0` tends to `c`, proving all assertions.  QED.

Mixing makes every scalar spectral measure on `L2_0` Rajchman.  The
Rajchman measures form a band: if `r in L1(sigma_g)`, approximate `r` in
`L1` by trigonometric polynomials and use decay of the finitely many shifted
Fourier coefficients of `sigma_g`.  Since `q in L2 subset L1`, `gamma` is
Rajchman:

```text
gamma_hat(k)->0                as |k|->infinity.        (3.7)
```

So the defect measure is nonzero but all of its remote fixed-shift
coefficients decay.  This is compatible with an arbitrarily slow Rajchman
rate.

### 3.1 What ordinary quadratic spectral defects see

For every Borel `B,C`,

```text
||E(B)u_m||_2^2=sigma_g(B),
||E(C)v_m||_2^2=sigma_h(C),                            (3.8)

<E(B)u_m,E(C)v_m>
 =<E(B)g,U^(b_m-a_m)E(C)h> ->0.                        (3.9)
```

Thus the separate quadratic spectral measures do not move at all and the
cross quadratic measure vanishes.  The nonzero defect first appears only
after the singular physical multiplication operation.

One can retain both spectral variables as the bounded bimeasures

```text
beta_m(phi,psi)
 =int f [phi(U)u_m][psi(U)v_m]dmu.                     (3.10)
```

Their bilinear norms on `C(T) times C(T)` are at most
`||f||_infinity||g||_2||h||_2`, so a subsequential bimeasure limit exists
and has value `c` at `(1,1)`.  Its Fourier entries are precisely all fixed
local shifts of the original triple array.  A bounded bimeasure need not
extend to a finite measure on `T^2`; the unbounded diagonal trace in (1.6)
is the corresponding physical obstruction.  Consequently `beta` is a
faithful repackaging of the full local correlation profile, not an added
regularity theorem.

---

## 4. The fixed completely positive defect constraint

The preceding measures do not yet use a fixed constraint peculiar to the
one-generator origin.  The following sandwiched-operator construction does.

### Theorem 4.1 (two-sided CP subordination)

Let `T` be mixing, let `f in L^infinity(mu)` be real, and let
`|a_m|,|b_m|->infinity`.  Define

```text
A_m=U^(-a_m)M_fU^(b_m).                                (4.1)
```

After a subsequence let `A_m->A` in WOT.  On `C*(U)`, define

```text
Phi_f(U^k)=c_f(k)U^k,
c_f(k)=<f,U^k f>.                                      (4.2)
```

Then `Phi_f` is completely positive and both

```text
B |->Phi_f(B)-A*BA,
B |->Phi_f(B)-ABA*                                     (4.3)
```

are completely positive maps from `C*(U)` to `B(L2(mu))`.

#### Proof

The exact products are

```text
A_m*U^kA_m
 =M_(U^(-b_m)(f U^k f))U^k,                           (4.4)

A_mU^kA_m*
 =M_(U^(-a_m)(f U^k f))U^k.                           (4.5)
```

For every fixed bounded `phi`, mixing gives

```text
M_(U^n phi) ->(int phi dmu)I             in WOT        (4.6)
```

as `|n|->infinity`; first test bounded vectors and then use `L2` density.
Thus both (4.4) and (4.5) converge to `c_f(k)U^k`.  Uniform approximation
extends this point-WOT convergence from Laurent polynomials to `C*(U)`.
Each map `B |->A_m*BA_m` and `B |->A_mBA_m*` is completely positive, so
their common limit `Phi_f` is completely positive.

Write `R_m=A_m-A`.  It tends WOT to zero.  For fixed `B`, the two cross
terms in

```text
A_m*BA_m=A*BA+A*BR_m+R_m*BA+R_m*BR_m                  (4.7)
```

tend WOT to zero.  Hence

```text
R_m*BR_m ->Phi_f(B)-A*BA.                              (4.8)
```

The same matrix-level calculation holds in every amplification, proving
the first complete positivity assertion.  Expanding
`A_mBA_m*` proves the second.  QED.

For the bad triple in (0.1),

```text
<g,A_mh>=int f U^(a_m)g U^(b_m)h dmu ->c,             (4.9)
```

so every WOT cluster chosen along that subsequence is nonzero.

### 4.1 Stinespring factorization and spectral domination

Let

```text
pi(U)=U tensor U        on H tensor_2 H,
V_f xi=f tensor xi.                                    (4.10)
```

Then

```text
V_f^* pi(B)V_f=Phi_f(B).                               (4.11)
```

On the cyclic Stinespring space

```text
K_f=closure span{pi(B)V_fxi:B in C*(U), xi in H},      (4.12)
```

define initially

```text
R(sum_i pi(B_i)V_fxi_i)=sum_i B_iAxi_i.                (4.13)
```

Complete positivity of `Phi_f-A*(.)A` says exactly that the norm of the
right side is at most the norm of the left side.  Thus `R` is a contraction
and

```text
R pi(U)=UR,             RV_f=A.                        (4.14)
```

Its adjoint is a fixed contraction intertwining `U` with the restriction
of `U tensor U` to `K_f`.  Spectral projections in (4.14) give, for every
`xi` and Borel `B`,

```text
||E_U(B)Axi||_2^2
 <=||E_(U tensor U)(B)(f tensor xi)||_2^2
 =(sigma_f*sigma_xi)(B).                               (4.15)
```

This proves the first half of (0.8); the second CP subordination in (4.3)
gives the assertion for `A*`.

### Corollary 4.2 (observable-specific div--curl criterion)

For fixed real bounded centered `f,g,h`, if

```text
sigma_g perpendicular sigma_f*sigma_h,                (4.16)
```

then

```text
int f U^a g U^b h dmu ->0                              (4.17)
```

along every sequence with `|a|,|b|->infinity`.  In particular it holds
along every fully separated triple row.

#### Proof

If (4.17) failed, extract a WOT cluster `A` with `<g,Ah>!=0`.  But (4.15)
makes `sigma_(Ah)` absolutely continuous with respect to
`sigma_f*sigma_h`.  Vectors with mutually singular scalar spectral
measures are orthogonal, contradicting `<g,Ah>!=0`.  QED.

Permuting the three roles and rerooting the signed row gives the analogous
necessary overlap at every role.  The maximal-type condition
`sigma perpendicular sigma*sigma` is a sufficient special case.  No such
singularity is available for a general mixing automorphism.

### 4.2 The CP constraint alone permits nonzero defects

This can be seen without any probabilistic ambiguity.  Let `S` be the
bilateral shift on `ell2(Z)` with basis `e_n`.  Put

```text
Vxi=e_0 tensor xi,
pi(S)=S tensor S.                                      (4.18)
```

Decompose `ell2(Z^2)` into the diagonal-difference subspaces
`H_d=span{e_n tensor e_(n+d):n in Z}`.  Define a contraction `R` by

```text
R(e_n tensor e_n)=e_n,
R|_(H_d)=0                    for d!=0.                (4.19)
```

Then `R(S tensor S)=SR`, while

```text
A=RV=|e_0><e_0| !=0.                                  (4.20)
```

The channel `Phi(B)=V^*pi(B)V` satisfies

```text
Phi(S^k)=1_(k=0)S^k,
Phi-A*(.)A  is completely positive.                   (4.21)
```

Indeed, if `tau(B)=<e_0,Be_0>`, then
`Phi(B)=tau(B)I`, `A*BA=tau(B)A`, and the difference is the positive map
`B |->tau(B)(I-A)`.  The same holds on the other side because `A=A*`.
Thus a mixing regular
unitary representation, a `c_0` channel symbol, two-sided CP subordination,
and the exact diagonal-tensor intertwiner all coexist with `A!=0`.
This is a spectral/operator stress model, not a claimed sandwiched
multiplication limit of a Koopman automorphism.  It proves that (4.3) alone
cannot be the final rigidity lemma.

### 4.3 Root-transience and the first uncomputable physical cutoff

The limiting joining gives one additional fixed constraint.  With
`lambda=lim Gamma_(0,a_m,b_m)`, equation (4.9) extends to

```text
<xi,Aeta>
 =int f(x_0)overline(xi(x_1))eta(x_2)dlambda.           (4.22)
```

All proper marginals of `lambda` are product.  Translating the two remote
coordinates and using the all-direction escape argument therefore gives

```text
U^(-p)AU^q ->0 in WOT
       as (p,q) leaves finite subsets of Z^2.           (4.23)
```

Indeed every matrix coefficient in (4.23) is a fixed rectangle coefficient
of the root translate `A_(0,p,q)lambda`; split bounded and escaping
coordinate groups and apply twofold mixing to the escaping product
marginal.  The rank-one operator in (4.20) satisfies (4.23), so even this
root-transience does not eliminate the abstract CP stress.

The spectral algebra in Theorem 4.1 is also the largest algebra on which
the channel is computable from twofold mixing by this argument.  For one
fixed real physical cutoff `phi`, direct multiplication gives

```text
A_m*M_phi A_m
 =M_[U^(-b_m)(f^2 U^(a_m)phi)]
 =M_[(U^(-b_m)f^2)(U^(a_m-b_m)phi)].                   (4.24)
```

Testing (4.24) against fixed vectors produces a correlation at the three
times

```text
0,          -b_m,          a_m-b_m,                   (4.25)
```

whose three pairwise differences escape.  Computing its WOT limit as the
product of means is exactly the order-three assertion.  Hence extending
`Phi_f` from `C*(U)` to even one nonconstant multiplication cutoff already
asks for the missing theorem.  Lemma 5.2 below explains why no compact
commutator transfers the known spectral calculation to this physical
cutoff.

---

## 5. Why the standard fixed div--curl hypotheses are absent

### Lemma 5.1 (fixed spectral compactness is annihilation)

Let `P(U)` be any bounded spectral multiplier and let
`u_m=U^(a_m)g`, where `g in L2_0` and `|a_m|->infinity`.  If
`(P(U)u_m)` is norm-precompact, then

```text
P(U)g=0.                                               (5.1)
```

#### Proof

Put `z=P(U)g in L2_0`.  Since `P(U)` commutes with `U`,
`P(U)u_m=U^(a_m)z`.  Choose a subsequence whose pairwise exponent
differences tend to infinity.  Mixing gives

```text
<U^(a_j)z,U^(a_k)z> ->0             as j<k->infinity. (5.2)
```

If `z!=0`, the squared distances tend to `2||z||_2^2`, so this subsequence
has no Cauchy subsequence.  QED.

Thus a fixed spectral constraint can only put `g` in a fixed spectral
kernel.  When the corresponding kernels have convolution-disjoint wave
cones, Corollary 4.2 applies; without that disjointness, no compensation has
been proved.

### Lemma 5.2 (no compact-commutator microlocal calculus)

On a nonatomic probability space, multiplication by `q in L^infinity` is
compact on `L2` only when `q=0`.  Consequently

```text
[U,M_phi]=M_(Uphi-phi)U                                (5.3)
```

is compact only when `Uphi=phi`.  If `T` is mixing, this means `phi` is
constant.

#### Proof

If `|q|>=epsilon` on a set of positive measure, split that set into
infinitely many disjoint positive-measure pieces.  Their normalized
indicators form an orthonormal sequence whose images under `M_q` are
orthogonal and have norms at least `epsilon`; hence `M_q` is not compact.
Formula (5.3) follows from `UM_phi=M_(Uphi)U`.  Mixing implies ergodicity,
so the invariant bounded functions are constant.  QED.

H-measure and div--curl localization normally use compact commutators
between fixed physical cutoffs and fixed frequency multipliers.  Lemma 5.2
shows that the most basic generator of the Koopman spectral algebra already
fails this property for every nonconstant physical cutoff.  Replacing the
constraint by a compact operator is vacuous: compact operators send each
weak-null wave to zero in norm but do not control the unbounded diagonal
multiplication trace from (1.5)--(1.6).

---

## 6. Finite-partition martingale frequencies

Let `(F_N)` be any increasing sequence of finite sigma algebras generating
`B`, and let

```text
P_N=E(.|F_N).                                          (6.1)
```

Every `P_N` has finite-dimensional range.  Hence for fixed `N`,

```text
||P_Nu_m||_2+||P_Nv_m||_2 ->0.                         (6.2)
```

Define the resolved product coefficient

```text
D_(m,N)=int f(P_Nu_m)(P_Nv_m)dmu.                      (6.3)
```

### Proposition 6.1 (noncommuting resolution limits)

Under (0.1),

```text
lim_m lim_N D_(m,N)=c,
lim_N lim_m D_(m,N)=0.                                 (6.4)
```

There are necessarily unbounded `N_m` such that

```text
D_(m,N_m)->c.                                          (6.5)
```

#### Proof

For fixed `m`, martingale convergence gives `P_Nu_m->u_m` and
`P_Nv_m->v_m` in `L2`.  The products converge in `L1` by Cauchy--Schwarz,
so `D_(m,N)->int f u_mv_m`.  This proves the first iterated limit.  For
fixed `N`, (6.2) and

```text
|D_(m,N)|
 <=||f||_infinity||P_Nu_m||_2||P_Nv_m||_2             (6.6)
```

give the second.  Choose `N_m` making the fixed-`m` martingale error below
`1/m`.  If `(N_m)` had a bounded subsequence, (6.2) would contradict
`c!=0`; pass to an increasing subdiagonal.  QED.

Thus every fixed finite frequency block sees zero, and the full defect is a
joint high--high corner escaping through a row-dependent resolution.  The
statement is independent of the chosen generating filtration, but the
escaping scales `N_m` are not canonical and are not fixed operators.  A
martingale paraproduct decomposition only redistributes (6.5); without a
fixed relation between the two martingale difference arrays it supplies no
div--curl cancellation.

For a finite name partition containing `f,g,h`, one may instead take the
symmetric orbit-window algebras

```text
F_N=sigma(T^j P:|j|<=N).                               (6.7)
```

The translated waves become measurable once the window reaches their
moving times, while every fixed window projection still vanishes by
mixing.  Slow conditional memory and rank-one towers can spread the energy
transition over arbitrarily many scales; no uniform window selected from
the tuple gap is available.

---

## 7. Mandatory stress models

### 7.1 Bernoulli Rademacher reanchoring

Let `(r_n)` be the coordinate signs of a Bernoulli shift.  The abstract
weak-null pair

```text
x_m=r_m,             y_m=r_0r_m                       (7.1)
```

satisfies `x_m weakly ->0`, `y_m weakly ->0`, but
`x_my_m=r_0`.  Thus no lemma about bounded weak-null sequences alone can
work.  The second sequence is not `U^(b_m)h` for one fixed `h` along a
separated row: its two-coordinate shape grows with `m`.  Reanchoring it as
if it were a fixed orbit wave is precisely a moving-operator error.

For genuine fixed Bernoulli cylinder functions and fully separated
`a_m,b_m`, the three coordinate supports are eventually disjoint and the
coefficient in (0.1) is exactly zero; fixed approximation handles arbitrary
bounded observables.  The CP channel may have full Lebesgue convolution
overlap, but the actual sandwiched WOT limit is still zero.  Hence spectral
overlap and CP admissibility are not sufficient origin classifiers.

### 7.2 Conditional noisy parity

For fair signs with law

```text
P(X=x,Y=y,Z=z)=2^(-3)(1+rho xyz),       |rho|<1,        (7.2)
```

every pair is independent, while

```text
P((Y,Z)=(y,z)|X=x)=1/4(1+rho xyz),
E(YZ|X=x)=rho x.                                       (7.3)
```

This is exactly Proposition 2.1 with constant one-wave marginals, product
average coupling, and `w(x)=rho x`.  Its stationary iid-in-time lift gives
a positive equivariant Markov kernel and all proper role marginals product.
It is not a separated off-diagonal cluster of the Bernoulli shift.  It
shows that positivity, conditional marginals, equivariance, and the Young
defect ledger do not force `nu_x` to be product.

### 7.3 Singular and arbitrarily slow Rajchman Gaussian systems

Mixing Gaussian automorphisms can have singular Rajchman maximal type and
Fourier decay slower than any prescribed rate.  They mix of all orders, so
their actual defect `A` is zero.  Nevertheless the spectral energies in
(3.8) never move, and the only general conclusion for an absolutely
continuous defect measure is the qualitative Rajchman property (3.7).
No quantitative microlocal scale or absolute-continuity hypothesis may be
inserted.

### 7.4 Rank-one Rokhlin towers

On a height-`H` tower, translated fixed names can be made weakly remote
while their finite-stage products are prescribed on the tower interior.
The martingale resolution which detects that painting moves with `H`,
exactly as in (6.5).  Boundary mass tends to zero, but the painted
observables change with the stage unless an additional cross-scale
construction is supplied.  Thus tower painting stresses the moving-scale
defect and is not a fixed-observable counterexample.

### 7.5 Ledrappier's `Z^2` field

For the Ledrappier field character `chi`,

```text
chi · S^((2^k,0))chi · S^((0,2^k))chi=1               (7.4)
```

while all nontrivial two-point coefficients vanish.  Its two remote waves
are weakly null, their quadratic spectral data are flat, and their product
has the maximal fixed defect.  They are powers of two different commuting
directions, not powers of one marked unitary.  Thus any generic
commutative-Koopman or Young-measure div--curl lemma is false.  The one-`U`
CP channel (4.2)--(4.5) is the exact point not shared by this analogy.

---

## 8. Higher orders and quantifier audit

At a least failed order `r`, an off-diagonal cluster still disintegrates as

```text
dlambda(x_0,...,x_(r-1))
 =dmu(x_0)dkappa_(x_0)(x_1,...,x_(r-1)),               (8.1)
```

where every proper marginal is product, the kernel is equivariant, and the
top conditional moment is nonzero.  This is the higher Young defect.  The
conditional expectation operator gives the fixed positive Markov
intertwiner

```text
Q U=U^(tensor(r-1))Q.                                  (8.2)
```

As a description, (8.1)--(8.2) is exact.  Declaring every such `Q` zero is
the multiple-mixing assertion itself; noisy parity satisfies the abstract
proper-product version.

The more specific CP proof at order three does **not** iterate.  If several
moving waves are grouped into one sandwiched operator, the analogues of
`A_m*U^kA_m` contain squared products of those waves.  At order `r>=4`
their expansions involve correlations of order at least `r`, not only the
inductively controlled proper orders.  Alternatively putting the moving
product in the input vector destroys the fixed-vector WOT limit.  Therefore
no unjustified `r=3`-to-all-`r` induction is made.

All formulas above use only

```text
|a_m|, |b_m|, |a_m-b_m|->infinity.                    (8.3)
```

Negative times are handled by the two-sided mixing limit.  No arithmetic
progression, Cesaro average, density-one subsequence, rate of mixing,
finite entropy, rank, spectral type, or smooth model is assumed.  Every
subsequence extraction is used to describe a hypothetical ordinary bad
row; proving all its defect clusters zero would imply ordinary convergence.

---

## 9. Exact frontier

The route produces the implication

```text
bad separated triple
 => nonzero Young coupling defect
 => nonzero Rajchman one-sided defect measure
 => nonzero WOT sandwich A with two-sided fixed CP subordination
 => observable-specific convolution overlap.           (9.1)
```

The first two arrows mainly repackage the top correlation.  The third is a
genuine fixed one-generator constraint, and Corollary 4.2 is a valid
special spectral div--curl lemma.  The bilateral-shift model proves that
the fixed CP constraint still admits nonzero operators.  To finish the
unrestricted problem one would have to prove that a nonzero CP-subordinate
operator such as (0.5) cannot be a WOT limit of the **specific** double
orbit

```text
{U^(-a)M_fU^b: |a|,|b|,|a-b| large}.                  (9.2)
```

But the assertion that every matrix coefficient of (9.2) tends to zero is
exactly threefold mixing for the fixed middle multiplier, after conjugating
the endpoint vectors.  Replacing it by compact commutators, fixed spectral
compactness, quadratic defect measures, or fixed martingale scales is
rigorously unavailable by Sections 3, 5, and 6.

**Status.**  Completed Young-kernel, one- and two-frequency spectral,
quadratic-energy, WOT sandwich, complete-positivity, Stinespring,
observable-overlap, compactness, commutator, martingale-resolution,
Bernoulli, noisy-parity, Gaussian, rank-one, Ledrappier, signed-time, and
higher-order induction audits.  A genuine fixed CP constraint survives and
gives a special convolution-singularity criterion, but no unrestricted
order descent is claimed.
