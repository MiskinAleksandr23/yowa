# R-259: polarized count cubes, exact diagonal projection, and the Hilbert-cost barrier

## 0. Question and verdict

Fix a centered fair sign `G` in one mixing `Z`-system and a row of distinct
times

```text
p=(p_0,...,p_(r-1)),
rho_p=int product_i U^(p_i)G dmu.                            (0.1)
```

R-203 expanded a product of independently smoothed copies of `G`.  The
matched random-walk sums contribute `kappa_(p,d) rho_p`, but the same
expansion contains an uncontrolled hybrid remainder.  The first result of
this note is that the hybrid remainder can be removed **exactly**.  A
minimal family of `r-1` torus phases, or a real Rademacher circuit, is an
exact projector onto

```text
t_0=t_1=...=t_(r-1).                                       (0.2)
```

The fixed-observable smoothing theorem R-177 remains uniform after all the
needed phase twists.  Thus, with no rate of mixing,

```text
kappa_(p,d)|rho_p| <= epsilon_r(d)^r,                       (0.3)
epsilon_r(d)->0                                             (0.4)
```

uniformly over all distinct rows.  This is a strict improvement on R-203:
there is no hybrid term in (0.3).

The improvement does not close the argument.  There is a sharp
coefficient-level obstruction.  If `nu` is the smoothing law, put

```text
beta_2(nu)=sum_t nu(t)^2,
kappa_r(nu)=sum_t nu(t)^r.
```

Every factorized unimodular exact phase projection has the unavoidable Hilbert scale
`beta_2(nu)^(1/2)`, whereas

```text
kappa_r(nu)<=beta_2(nu)^(r/2).                              (0.5)
```

For the torus projector this is literal: the phase average of the squared
`L2` norm is `beta_2(nu)`.  Consequently the supremum/Hölder bound on the
right of (0.3) is never `o(kappa_r(nu))`.  This is sharp even when the
largest atom of `nu` tends to zero: a one-small-spike plus very diffuse
smoother makes the ratio tend to one.  Arbitrarily slow Rajchman examples
and the primitive noisy-row Markov models of R-203 independently saturate
the same boundary.

Thus polarization solves the algebraic hybrid problem, but not the
normalization problem.  The latter is not merely a missing rate in the
proof of R-177: it is the exact tensor/Hilbert cost of an equality
projector.

## 1. The minimal torus projector

Let `nu` be any finitely supported probability on `Z`.  For `phi in T`
define the phase-twisted fixed-observable smoother

```text
P_(nu,phi)G=sum_t nu(t) exp(i phi t) U^t G.                 (1.1)
```

For `theta=(theta_1,...,theta_(r-1)) in T^(r-1)`, set

```text
phi_0(theta)=theta_1+...+theta_(r-1),
phi_i(theta)=-theta_i,                  1<=i<r.             (1.2)
```

All Haar measures below are normalized.

### Theorem 1.1 (exact physical-time diagonal projection)

For every row `p`, every bounded `G`, and every finite probability `nu`,

```text
int_(T^(r-1)) int_X product_(i<r)
   U^(p_i) P_(nu,phi_i(theta))G dmu dtheta
 =kappa_r(nu) int_X product_(i<r)U^(p_i)G dmu,              (1.3)

kappa_r(nu)=sum_t nu(t)^r.                                 (1.4)
```

#### Proof

Expand the left side.  The phase attached to a tuple
`(t_0,...,t_(r-1))` is

```text
exp(i sum_(j=1)^(r-1) theta_j(t_0-t_j)).                   (1.5)
```

Its Haar integral is one exactly when `t_0=t_j` for every `j`, and is zero
otherwise.  A surviving tuple has weight `nu(t)^r`; stationarity changes

```text
int product_i U^(p_i+t)G dmu
```

to the original row moment.  Summing over `t` proves (1.3).  QED.

This uses the fewest possible scalar torus parameters among linear
character constructions.  Indeed, if columns `l_i in Z^k` are used and
Haar integration is to impose precisely

```text
sum_i l_i t_i=0 iff (t_0,...,t_(r-1)) is in Z(1,...,1),     (1.6)
```

then the rational kernel of the `k by r` matrix has dimension one.  Its
rank is `r-1`, so `k>=r-1`.  The columns in (1.2) attain this rank.

### 1.1 Real Rademacher projector

The same projection can be made with real signs.  In `F_2^(r-1)` let

```text
v_0=e_1,...,v_(r-2)=e_(r-1),
v_(r-1)=e_1+...+e_(r-1).                                  (1.7)
```

The only subsets of these `r` vectors whose sum is zero are the empty set
and the full set.  For each `t in supp(nu)`, take an independent uniform
`E_t in {+-1}^(r-1)` and put

```text
chi_i(t)=product_k E_(t,k)^(v_(i,k)).                       (1.8)
```

For a tuple `(t_i)`, independence over `t` gives

```text
E product_i chi_i(t_i)=1_{t_0=...=t_(r-1)}.                (1.9)
```

To see this, group the roles according to their value of `t`.  A group
survives expectation exactly when the corresponding subset of the circuit
in (1.7) sums to zero.  No nonempty proper group can survive.  Formula
(1.9) therefore gives a completely real version of Theorem 1.1.

One may alternatively attach one Steinhaus variable `z_t` to every `t`
and use integer exponents

```text
c_0=...=c_(r-2)=1,       c_(r-1)=-(r-1).                   (1.10)
```

No nonempty proper sub-sum of the `c_i` is zero.  Exponent size has no
norm cost because every nonzero power of a Haar Steinhaus variable is
again Haar.  Thus changing exponents cannot improve the analytic scale
found below.

## 2. R-177 is uniform under all required twists

For a distinct row `p`, let `mu_(p,d)` be the law of

```text
S_d=P_1+...+P_d,
P_j uniform on {p_0,...,p_(r-1)}.                           (2.1)
```

Then

```text
P_(mu_(p,d),phi)G
 =[(1/r)sum_j exp(i phi p_j)U^(p_j)]^d G.                  (2.2)
```

### Theorem 2.1 (phase-uniform R-177)

If `G in L2(mu)` is centered and `T` is mixing, then

```text
sup_(p distinct) sup_(phi in T)
 ||P_(mu_(p,d),phi)G||_2 ->0.                              (2.3)
```

If `G in L-infinity`, then for every finite `q>=2`,

```text
epsilon_q(d):=sup_(p distinct) sup_phi
 ||P_(mu_(p,d),phi)G||_q ->0.                              (2.4)
```

The result also holds if each coefficient `mu_(p,d)(t)` is multiplied by
an arbitrary unit complex number depending on `t`.

#### Proof

Let `sigma_G` be the spectral measure of `G`, and write

```text
eta_G(K)=sup_(|n|>K)|sigmahat_G(n)|.                        (2.5)
```

Mixing gives `eta_G(K)->0`.  If `S'_d` is independent of `S_d`, spectral
calculus and the triangle inequality give

```text
||P_(mu,phi)G||_2^2
 <=||G||_2^2 P(|S_d-S'_d|<=K)+eta_G(K).                    (2.6)
```

The harmless normalization of the last term is suppressed when
`||G||_2=1`.  The phase of a pair is
`exp(i phi(S_d-S'_d))`, so it has modulus one.  If arbitrary unit phases
are attached after equal physical sums have been collected, the same
absolute-value estimate applies.

Every atom of one symmetrized increment `P-P'` has mass at most `1/r<=1/2`.
Kolmogorov--Rogozin therefore gives an absolute `C` such that

```text
sup_h P(S_d-S'_d=h)<=C/sqrt(d),                             (2.7)
```

uniformly in the row.  Hence

```text
||P_(mu,phi)G||_2^2
 <=C(2K+1)||G||_2^2/sqrt(d)+eta_G(K).                       (2.8)
```

First choose `K`, then `d`.  This proves (2.3).  Interpolation with
`||P_(mu,phi)G||_infinity<=||G||_infinity` proves (2.4).

For phases attached to multinomial count vectors before physical
collisions are collected, expand in pairs of count vectors.  The total
variation of the coefficient ledger is still one, and its central part is
bounded by the same probability in (2.6).  This proves the last assertion
in that form as well.  QED.

No phase is incorporated into the dynamical system.  The torus and
Rademacher variables are auxiliary finite integrations, and (2.3) is a
statement about the one fixed Koopman operator and the one fixed `G`.

## 3. The exact hybrid-free inequality

Apply Theorem 1.1 with `nu=mu_(p,d)`.  Put

```text
kappa_(p,d)=sum_t mu_(p,d)(t)^r.                            (3.1)
```

Hölder in `X`, followed by Theorem 2.1, gives

```text
kappa_(p,d)|rho_p|
 <=int_(T^(r-1)) product_i
       ||P_(mu_(p,d),phi_i(theta))G||_r dtheta
 <=epsilon_r(d)^r.                                         (3.2)
```

There is no hybrid remainder in (3.2).  For a separated row sequence
`p(m)`, R-203's multinomial lower bound

```text
alpha_(r,d):=sum_(|a|=d)[d!/(a_0!...a_(r-1)!) r^(-d)]^r
 <=kappa_(p(m),d)                                          (3.3)
```

therefore yields the fully uniform statement

```text
limsup_m |rho_(p(m))|
 <=epsilon_r(d)^r/alpha_(r,d)             for every d.     (3.4)
```

An exact count-vector version is also available.  Put an independent phase
on every degree-`d` count vector and use the circuit (1.7) across roles.
The phase expectation forces equality of the count vectors, even when two
different count vectors have the same physical time.  Its surviving mass
is exactly `alpha_(r,d)`, and Theorem 2.1 still applies.  The physical-time
projector is at least as strong because its mass is `kappa>=alpha`.

Formula (3.4) resolves the first gap in R-203, namely the uncontrolled
average of nonmatched `r`-point correlations.  It leaves only the ratio in
(3.4).  The next section shows that the needed normalized estimate cannot
come from the phase-smoothed norm itself.

## 4. Sharp Hilbert and tensor obstruction

For an arbitrary finite probability `nu`, put

```text
beta=beta_2(nu)=sum_t nu(t)^2,
kappa=kappa_r(nu)=sum_t nu(t)^r.                            (4.1)
```

First note that the orthogonality used below is forced by exact diagonal
projection; it is not a peculiarity of the torus construction.

### Lemma 4.1 (an exact unimodular projector forces rolewise orthogonality)

Let `I` be finite and suppose `chi_i(t,omega)` are unit-modulus masks on one
auxiliary probability space such that

```text
E_omega product_(i<r)chi_i(t_i,omega)
 =1_{t_0=...=t_(r-1)}.                                    (4.2)
```

Then, for every role `i`,

```text
E chi_i(s) conjugate(chi_i(t))=1_{s=t}.                    (4.3)
```

Consequently, for arbitrary coefficients `a_i(t)`, arbitrary shifts
`tau_t`, and `||G||_2=1`,

```text
E_omega ||sum_t a_i(t)chi_i(t,omega)U^(tau_t)G||_2^2
 =sum_t |a_i(t)|^2.                                       (4.4)
```

#### Proof

At a diagonal tuple, (4.2) says that a unit-modulus random variable has
expectation one.  Hence

```text
product_j chi_j(t,omega)=1                                 (4.5)
```

almost surely.  Therefore
`conjugate(chi_i(t))=product_(j!=i)chi_j(t)`.  Apply (4.2) to
the tuple having `s` in role `i` and `t` in every other role.  This gives
(4.3).  Expanding the squared norm and using (4.3) kills every cross term,
which proves (4.4).  QED.

Thus an alternative choice of unimodular phase family cannot lower the
individual Hilbert energies while preserving an exact equality projector.

### Theorem 4.2 (unavoidable phase energy)

If `||G||_2=1`, then

```text
int_T ||P_(nu,phi)G||_2^2 dphi=beta.                        (4.6)
```

Consequently, on a probability space and for `r>=2`,

```text
sup_phi ||P_(nu,phi)G||_r^r
 >=beta^(r/2)
 >=kappa.                                                   (4.7)
```

#### Proof

Expanding the square in (4.6), Haar integration kills every pair `s!=t`;
the diagonal pairs contribute `sum_t nu(t)^2||G||_2^2`.  Also
`||F||_r>=||F||_2`.  Finally monotonicity of finite-dimensional sequence
norms gives

```text
(sum_t nu(t)^r)^(1/r)<= (sum_t nu(t)^2)^(1/2),              (4.8)
```

which is (4.7).  QED.

Thus the last supremum in (3.2), divided by its diagonal mass, is always at
least one for a fair sign.  No rate of Rajchman decay can alter (4.6),
because Lemma 4.1 shows that this is forced phase orthogonality before any
dynamical estimate.

The same fact is the tensor norm of the diagonal.  For arbitrary role
weights `a_i(t)`, the coefficient retained by any exact equality projector
is

```text
D=sum_t product_i a_i(t),                                  (4.9)
```

and generalized Holder gives

```text
|D|<=product_i ||a_i||_r<=product_i ||a_i||_2.              (4.10)
```

Lemma 4.1 makes `||a_i||_2^2` exactly the phase-averaged Hilbert energy of
role `i` for every factorized unimodular exact projector.  Different
depths, different role weights, signed weights, or larger integer phase
exponents do not improve (4.10).

Nor does optimizing the spatial Holder exponents extract extra powers of
the R-177 `L2` decay.  If `2<=q_i<=infinity` and
`sum_i1/q_i=1`, interpolation gives, for `||F_i||_infinity<=M`,

```text
product_i||F_i||_(q_i)
 <=M^(r-2) product_i||F_i||_2^(2/q_i).                     (4.11)
```

For a common `L2` bound `delta`, the right side is always
`M^(r-2)delta^2`, because `sum_i2/q_i=2`.  Taking two exponents equal to
two and all others infinity gives exactly the same power as taking all
exponents equal to `r`.  Allowing an exponent below two replaces its `L2`
power `2/q_i` by at most one and cannot improve the total.  Thus Holder
optimization never turns qualitative two-point spectral decay into an
`r`th power decay.

For independent Steinhaus masks at each physical time, the complex
Khintchine inequality gives, for a bounded sign `G`,

```text
E_z ||sum_t nu(t)z_t U^tG||_r^r <=C_r beta^(r/2).           (4.12)
```

The scale in (4.12) is therefore the smallest rate-free Hilbert scale one
could hope to obtain from full phase randomization, and (4.7) says it is
never `o(kappa)`.

### 4.1 A sharp vanishing-atom optimizer inside one fixed system

The preceding comparison is not an artifact of a fixed atom of positive
mass.  Let `T` be any mixing system and `G` any centered fair sign.  Choose
`h_j downarrow 0`.  By Theorem 2.1 and the uniform concentration estimate,
one can choose `d_j->infinity` so fast that

```text
epsilon_r(d_j)=o(h_j),
sup_p sum_t mu_(p,d_j)(t)^2=o(h_j^2),
sup_p sum_t mu_(p,d_j)(t)^r=o(h_j^r).                       (4.13)
```

For each row choose an integer `L` translating the finite support of
`mu_(p,d_j)` away from zero and define

```text
nu_(p,j)=h_j delta_0+(1-h_j) tau_L mu_(p,d_j).              (4.14)
```

Then, uniformly in `p`,

```text
beta_2(nu_(p,j))=h_j^2+o(h_j^2),
kappa_r(nu_(p,j))=h_j^r+o(h_j^r),                          (4.15)

sup_phi ||P_(nu_(p,j),phi)G||_r
 <=h_j+(1-h_j)epsilon_r(d_j)=h_j+o(h_j).                   (4.16)
```

Theorem 4.2 supplies the matching lower bound.  Therefore

```text
sup_phi ||P_(nu_(p,j),phi)G||_r^r
 /kappa_r(nu_(p,j)) ->1.                                  (4.17)
```

Every atom of `nu_(p,j)` tends to zero: the distinguished atom is `h_j`,
and the diffuse part has maximal atom `O(d_j^(-1/2))=o(h_j)`.  Hence (4.17)
is a sharp optimizer among genuine vanishing smoothing laws.  Adding more
spread, changing depths, or choosing weights after seeing the qualitative
R-177 modulus cannot turn the right side of (3.2) into
`o(kappa_r(nu))`.

## 5. Arbitrarily slow Rajchman stress test

The phase-energy identity already proves the structural boundary.  A
separate example shows why the unphased Rajchman part of R-177 cannot
supply the missing normalized rate either.

Fix the row `p=(0,1,...,r-1)` and

```text
Q(z)=(1/r)sum_(j=0)^(r-1)z^j.                              (5.1)
```

Near zero there is `C_r` such that

```text
|Q(exp(i theta))|^(2d)>=exp(-C_r d theta^2).                (5.2)
```

### Proposition 5.1 (arbitrarily slow fixed-observable smoothing)

For every prescribed sequence `q(d)>0` with `q(d)->0`, there is a symmetric
absolutely continuous probability measure `sigma` on `T` and integers
`d_k->infinity` such that

```text
int |Q(z)|^(2d_k) dsigma(z) / q(d_k) ->infinity.            (5.3)
```

#### Proof

Choose `d_k` increasing so fast that

```text
q(d_k)<=2^(-2k).                                           (5.4)
```

Put `delta_k=min(theta_0/2,d_k^(-1/2))`, making the sequence decreasing,
and let `sigma_k` be normalized Lebesgue measure on
`[-delta_k,delta_k]`.  Define

```text
sigma=sum_(j>=1)2^(-j)sigma_j.                              (5.5)
```

This has an `L1` density, hence is Rajchman.  At depth `d_k`, every component
with `j>=k` lies in an arc on which (5.2) is bounded below by a fixed
positive constant.  Its total weight is `2^(1-k)`.  Thus the numerator in
(5.3) is at least `c_r2^(-k)`, whereas (5.4) makes the denominator at most
`2^(-2k)`.  QED.

This spectral example is realized by a standard invertible mixing Gaussian
shift.  To keep the homogeneous fair-sign setup, let `(X_n)` be the
stationary centered Gaussian process with spectral measure `sigma` and put
`G=sgn(X_0)`.  The Gaussian shift is mixing because `sigmahat(n)->0`.
Moreover

```text
E[G G o T^n]=(2/pi)arcsin(sigmahat(n)),                     (5.6)
```

so the spectral measure of `G` is the positive sum of odd convolution
powers of `sigma` and contains `(2/pi)sigma` as its first term.  Hence the
lower bound (5.3) persists for the bounded centered sign `G`.

Taking, for example,

```text
q(d)=kappa_(p,d)^(2/r)                                     (5.7)
```

shows along a subsequence that

```text
||A_p^dG||_r^r/kappa_(p,d)
 >=||A_p^dG||_2^r/kappa_(p,d)
```

can be arbitrarily large.  Thus qualitative Rajchman convergence has no
hidden coefficient-uniform normalization by the diagonal mass.

## 6. Primitive Markov noisy-row stress test

Fix one row

```text
0=p_0<...<p_(r-1)=D
```

and `|rho|<1`.  The finite-state process with `D`-block state and transition

```text
P(X_D=z | X_0=x_0,...,X_(D-1)=x_(D-1))
 =(1/2)(1+rho z product_(i<r-1)x_(p_i))                     (6.1)
```

has the uniform stationary state law.  Both appended signs have positive
probability, so the de Bruijn state chain is irreducible and aperiodic.  Its
two-sided shift is therefore mixing of all orders.  Its selected row law is

```text
P((X_(p_i))_i=x)=2^(-r)(1+rho product_i x_i),               (6.2)
```

and in particular its row coefficient is exactly `rho` while every proper
row marginal is product.

For this primitive all-order-mixing model, Theorem 1.1 says at every depth

```text
int_(T^(r-1)) int_X product_i
 U^(p_i)P_(mu_(p,d),phi_i(theta))G dmu dtheta
 =kappa_(p,d)rho.                                          (6.3)
```

Consequently

```text
int_(T^(r-1)) product_i
 ||P_(mu_(p,d),phi_i(theta))G||_r dtheta
 >=kappa_(p,d)|rho|.                                       (6.4)
```

Since `rho` may be arbitrarily close to one while the Markov chain remains
primitive, there is no `o(kappa)` phase-envelope estimate uniform over
mixing systems, even over finite-state systems mixing of all orders.  The
row is fixed here, so this is not a counterexample to multiple mixing.  It
is the mandatory test showing that an estimate based only on the polarized
one-row smoothing package cannot be the missing induction theorem.  Letting
the row escape while changing its memory `D` merely makes the mixing modulus
escape; it does not create one fixed-system counterexample.

## 7. Quantifier and configuration audit

1. A common translation of the `p_i` changes neither `rho_p` nor any
   pairwise gap.  Negative and interlaced times are allowed throughout;
   only distinctness is used in Theorem 2.1.
2. The torus integration is exact at each finite row and depth.  No limit,
   exceptional phase set, Cesaro average in time, or subsequence is used to
   cancel the hybrid terms.  For fixed `p,d` every phase-smoothed vector is
   a finite trigonometric polynomial with values in `Lq`, hence is strongly
   measurable.  The bound (2.8) is independent of every phase in the full
   continuum `T`; integration therefore uses one uniform bound and never a
   row threshold or subsequence depending on `theta`.
3. For a bad separated sequence, (3.4) has the correct order of limits:
   fix `d`, take `limsup_m`, and only then ask whether `d->infinity` closes
   the estimate.  The obstruction is precisely that the displayed ratio is
   not forced to vanish.
4. All smoothed vectors are made from the one fixed `G`.  The moving line
   secret `product_i U^(p_i)G` is never inserted into R-177.
5. The count-vector projector treats arithmetic collisions correctly.  The
   physical-time projector keeps them and has mass `kappa`; the count
   projector separates them and has mass `alpha`.
6. The Gaussian and Markov models are stress tests of intermediate norm
   claims.  Neither is asserted to give one mixing transformation with an
   escaping nonzero bad row sequence.
7. No parity of `r` is used in (3.2).  The smoothed functions may be
   complex and `r` may be odd: after the exact complex identity (1.3), one
   takes the modulus, uses
   `|int_X product_iF_i|<=int_X product_i|F_i|`, and applies ordinary
   Holder with all exponents equal to `r`.  The Khintchine estimate (4.12)
   is only an auxiliary stress estimate and is valid for every finite real
   `r>=2`; it is not used to prove the hybrid-free identity.

## 8. Exact frontier

The new surviving theorem is the hybrid-free identity and inequality

```text
kappa_(p,d)rho_p
 =int_theta int_X product_i U^(p_i)
       P_(mu_(p,d),phi_i(theta))G,

kappa_(p,d)|rho_p|<=epsilon_r(d)^r.                         (8.1)
```

It is strictly stronger than R-203's expansion.  The remaining desired
statement

```text
epsilon_r(d)^r=o(alpha_(r,d))                              (8.2)
```

is false as a general phase-smoothed norm estimate: Theorem 4.2 gives the
opposite coefficient-scale lower bound, (4.17) is a sharp vanishing-atom
optimizer, Proposition 5.1 defeats every prescribed Rajchman rate, and
(6.4) defeats an `o(kappa)` averaged-envelope claim in primitive Markov
systems.

Reopening this route therefore requires an origin-specific cancellation
among the phase-indexed **correlations themselves** which is invisible to
their individual norms and which uses one fixed system across the escaping
rows.  More phase variables, alternate exponent circuits, different role
depths, or optimized scalar weights do not supply such a cancellation.
