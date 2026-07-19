# R-263: phase-projected positive capacity and the diagonal condition number

## 0. Question and verdict

Let `r>=3` be the least possibly failed order and let the full finite-partition
Hoeffding defect of R-257 be

```text
D(n)=int_Y product_(i<r) V^(n_i)H_i dnu >=0,
Y=X x X,                 V=U x U.                          (0.1)
```

On

```text
G=Z^r/Z(1,...,1),   rho_i=[e_i],   sum_i rho_i=0,
P=product_i(I-tau_(rho_i)),                                  (0.2)
```

R-257 proves that `D=0` as soon as `D` has `P`-potentials with

```text
epsilon ||A||_infinity^(r-1) ->0,
epsilon=||D-P A||_infinity.                                  (0.3)
```

This note tests whether the exact equality projector of R-259 supplies those
potentials.  It does remove the whole hybrid ledger, literally and at every
finite stage.  The resulting potential estimate is, however, never better
than the unpolarized estimate of R-257.

For role laws `nu_i`, put

```text
kappa=sum_t product_i nu_i(t),
beta_i=sum_t nu_i(t)^2,
Gamma=(product_i beta_i^(1/2))/kappa.                         (0.4)
```

The exact phase-projected potential constructed below satisfies

```text
||D-P A||_infinity
 <=C_r Gamma sum_j ||e_j||_2 product_(i!=j)L_i,

||A||_infinity
 <=C_r Gamma product_i ||g_i||_r,                            (0.5)
```

whenever

```text
H_i=(I-V)g_i+e_i                                             (0.6)
```

and `L_i` bounds the indicated nonerror factors.  There is no hybrid
correlation in (0.5).  Nevertheless

```text
Gamma>=1.                                                     (0.7)
```

Thus the capacity bound obtained from (0.5) is the R-257 bound multiplied
by `Gamma^r>=1`.  For the Cesaro potentials it is

```text
||D-P A|| ||A||^(r-1)
 <=C_r Gamma^r [sum_i e_i(N)] N^(r(r-1)),                    (0.8)
```

and for Abel/resolvent potentials it has the same form with
`e_i(N)` replaced by the Abel residual and `N` by the inverse resolvent
scale.  Ordinary mixing gives no rate capable of making either expression
vanish.  R-257's slow Gaussian example rules out recovering such a rate by
choosing a more clever individual potential.

The condition number is sharp.  `Gamma->1` forces the normalized `l2`
profiles of all role laws to concentrate on one common coordinate, but this
coordinate may have mass tending to zero while the remaining probability is
arbitrarily diffuse.  This is exactly R-259's small-spike optimizer.  It
creates no fixed eigenfunction or compact factor.

There is also an exact positive, unphased inequality

```text
kappa D(n)
 <=sum_(t_0,...,t_(r-1)) product_i nu_i(t_i)
       D(n+sum_i t_i rho_i)
 =int_Y product_i V^(n_i)P_(nu_i)H_i dnu.                   (0.9)
```

The difference is the sum of the nonmatched defects and is nonnegative.
It cannot provide a strict origin gain.  A hierarchical translate law makes
the nonmatched sum arbitrarily small at every fixed noisy-parity graph row;
the same statement holds along a hypothetical least-order bad row after its
proper faces have mixed.  The R-257 WAP marker saturates (0.9) exactly at far
spikes.

Finally, equality in the spatial Holder step gives a common magnitude
density and alignment only of the **product** of the phases.  It does not
make the individual factors proportional.  Near extremizers therefore split
into a pairwise-locked branch, which would contradict mixing if its normalized
packets were precompact, and an `r`-way secret-phase branch, realized locally
by the primitive noisy recurrence.  Even the first branch may escape through
moving spectral packets, as the slow Rajchman Gaussian example demonstrates.

Consequently R-259 closes the algebraic hybrid gap but not R-257's capacity
gap.  The still missing assertion is an across-row, same-`T`, off-diagonal
origin theorem forcing either cancellation in the actual phase-averaged
potential beyond (0.5), or a fixed/precompact equality profile.  No such
assertion is proved here.

## 1. Setup: the positive graph defect

The kernels `H_i` are the centered finite-rank partition kernels of R-257.
Only the following facts will be used:

```text
int_Y H_i dnu=0,       H_i in L_infinity(nu),
D(n)=int_Y product_i V^(n_i)H_i dnu >=0.                    (1.1)
```

For a binary partition, `H_i=phi_i tensor phi_i` and

```text
D(n)=|int_X product_i U^(n_i)phi_i dmu|^2.                  (1.2)
```

Translation of one role by one physical time is translation by `rho_i` on
`G`.  Therefore, if `B_i=(I-V)g_i` and

```text
A(n)=int_Y product_i V^(n_i)g_i dnu,                         (1.3)
```

then

```text
int_Y product_i V^(n_i)B_i dnu=P A(n).                      (1.4)
```

No ordering or positivity is used in (1.4).

## 2. Two exact diagonal identities

Let `I` be a finite subset of `Z`, let each `nu_i` be a probability on `I`,
and define `kappa` as in (0.4).  Different finite supports can be replaced by
their union.

### 2.1 The positive unphased mean

Put

```text
bar H_i=sum_t nu_i(t)V^tH_i.                                (2.1)
```

Expansion gives

```text
K_nu D(n):=int_Y product_i V^(n_i)bar H_i dnu
 =sum_(t in I^r) product_i nu_i(t_i)
      D(n+sum_i t_i rho_i).                                 (2.2)
```

Every summand is nonnegative.  When all `t_i=t`, the argument in (2.2) is
`n`, because `sum_i rho_i=0`.  Hence

```text
K_nu D(n)>=kappa D(n),                                      (2.3)

K_nu D(n)-kappa D(n)
 =sum_(t not all equal) product_i nu_i(t_i)
      D(n+sum_i t_i rho_i)>=0.                              (2.4)
```

This observation is unavailable for a signed top correlation but is exact
for the full Hoeffding defect.

### 2.2 Exact phase deletion of every hybrid

Use the real equality circuit from R-259.  For every `t in I`, take an
independent uniform vector `E_t in {+-1}^(r-1)`.  Let

```text
v_0=e_1,...,v_(r-2)=e_(r-1),
v_(r-1)=e_1+...+e_(r-1),
chi_i(t)=product_k E_(t,k)^(v_(i,k)).                        (2.5)
```

Then

```text
E_omega product_i chi_i(t_i)=1_(t_0=...=t_(r-1)).           (2.6)
```

For each fixed role, the random variables `chi_i(t)`, `t in I`, are
independent Rademacher signs.  Define

```text
H_i^omega=sum_t nu_i(t)chi_i(t,omega)V^tH_i.                (2.7)
```

Expansion and (2.6) give the literal identity

```text
E_omega int_Y product_i V^(n_i)H_i^omega dnu
 =kappa D(n).                                                (2.8)
```

All `|I|^r-|I|` nonmatched `r`-correlations have disappeared.  There is no
absolute-value estimate, limiting argument, or mixing input in (2.8).

The torus masks of R-259 give the same identity.  The Rademacher circuit is
used below because its one-role marginals also have the optimal Khintchine
bound.  R-259's orthogonality lemma shows that every factorized unimodular
exact equality projector has the same one-role Hilbert energy.

## 3. The exact phase-projected mixed-root potential

### Theorem 3.1 (hybrid-free potential and error)

This theorem is purely algebraic/analytic: `V` may be any invertible
measure-preserving transformation, `I` is any finite set, and the `nu_i` are
any probability laws on `I`.  Mixing enters only later when the residuals
are sent to zero.

Suppose, for every role,

```text
H_i=B_i+e_i,              B_i=(I-V)g_i.                     (3.1)
```

Let `q=2(r-1)` and put

```text
L_i=max(||H_i||_q,||B_i||_q),
eta_i=||e_i||_2,          G_i=||g_i||_r.                    (3.2)
```

Randomize `B_i,e_i,g_i` by exactly the same formula as (2.7), and define

```text
A_nu(n)=kappa^(-1) E_omega
          int_Y product_i V^(n_i)g_i^omega dnu.             (3.3)
```

Let `K_s` be the upper real Khintchine constant; one may use
`K_s<=sqrt(s-1)` for `s>=2`.  Then

```text
||A_nu||_infinity
 <=K_r^r Gamma product_i G_i,                               (3.4)

||D-P A_nu||_infinity
 <=K_(2(r-1))^(r-1) Gamma
       sum_j eta_j product_(i!=j)L_i.                       (3.5)
```

In particular,

```text
||D-P A_nu|| ||A_nu||^(r-1)
 <=C_r Gamma^r
   (sum_j eta_j product_(i!=j)L_i)
   (product_i G_i)^(r-1).                                  (3.6)
```

Here one may take

```text
C_r=K_(2(r-1))^(r-1) (K_r^r)^(r-1),                        (3.6a)
```

so the constant depends only on `r`.

#### Proof

Randomization commutes with `V`, so

```text
B_i^omega=(I-V)g_i^omega.                                  (3.7)
```

Consequently (1.4), (2.8), and (3.3) give the exact error identity

```text
D-P A_nu
 =kappa^(-1)E_omega[
     C(H_0^omega,...,H_(r-1)^omega)
    -C(B_0^omega,...,B_(r-1)^omega)],                       (3.8)
```

where `C` denotes the translated correlation.  This is the point at which
R-259 is essential: (3.8) contains no hybrid remainder.

For any `F in L^s`, scalar Khintchine followed by Minkowski gives

```text
(E_omega||sum_t nu_i(t)chi_i(t)V^tF||_s^s)^(1/s)
 <=K_s beta_i^(1/2)||F||_s,             2<=s<infinity.      (3.9)
```

Using spatial Holder with all exponents `r`, then probability-space Holder
with the same exponents, proves

```text
|A_nu(n)|
 <=kappa^(-1) product_i
    (E||g_i^omega||_r^r)^(1/r)
 <=K_r^r Gamma product_iG_i.                                (3.10)
```

For the error, telescope the difference in (3.8).  In the term whose first
error is in role `j`, use exponent `2` for that role and exponent
`2(r-1)` for every other role, both in `Y` and in `omega`.  Orthogonality is
exact in the error role:

```text
(E||e_j^omega||_2^2)^(1/2)=beta_j^(1/2)||e_j||_2.           (3.11)
```

Apply (3.9) to all remaining factors.  Each telescoping term is at most

```text
K_(2(r-1))^(r-1) product_i beta_i^(1/2)
       eta_j product_(i!=j)L_i.                             (3.12)
```

Divide by `kappa` and sum over `j`.  This proves (3.4)--(3.6).  QED.

### 3.1 The unavoidable condition number

Generalized Holder on the coefficient sequences gives

```text
kappa=sum_t product_i nu_i(t)
 <=product_i ||nu_i||_r
 <=product_i ||nu_i||_2
 =product_i beta_i^(1/2).                                  (3.13)
```

Thus `Gamma>=1`.  This is the diagonal tensor inequality of R-259.  The
orthogonality forced by every exact unimodular projector makes the numerator
of `Gamma` its unavoidable Hilbert scale.  Changing the phase circuit,
using more phases, changing spatial Holder exponents, or using different
laws in the roles cannot make `Gamma<1`.

The exponent choice in the proof is already optimized for a small `L2`
residual.  Giving the error role exponent two spends one full unit of the
available Holder budget; spreading the remaining half-budget equally keeps
all other exponents finite and lets Khintchine extract `beta_i^(1/2)` from
every role.  Taking two `L2` roles and the others in `L-infinity` changes the
coefficient cost to `sqrt(beta_i beta_j)/kappa`, which is again at least one
and is usually larger.  Taking all spatial exponents equal to `r` weakens
the residual from `eta_j` to `eta_j^(2/r)`.  No tensor allocation produces
a coefficient factor below one.

### 3.2 Sharp equality and near equality

Let

```text
u_i(t)=nu_i(t)/beta_i^(1/2),       ||u_i||_2=1.              (3.14)
```

If `Gamma=1`, then

```text
sum_t product_i u_i(t)=1.                                   (3.15)
```

For `r>=3`, equality forces all `u_i` to be the same point mass.  More
generally, if `Gamma_m->1`, there are coordinates `t_m` such that

```text
u_(i,m)(t_m)->1              for every i.                   (3.16)
```

Indeed,

```text
sum_t product_i u_i(t)
 <=[sup_t product_(i>=2)u_i(t)] sum_tu_0(t)u_1(t)
 <=sup_t product_(i>=2)u_i(t)<=1.                           (3.17)
```

Near equality first gives one `t_m` on which every `u_i`, `i>=2`, tends to
one.  Their `l2` mass off `t_m` tends to zero, so the off-`t_m` part of
(3.15) vanishes; the same conclusion then follows for `u_0,u_1`.

In terms of the probabilities, (3.16) says only

```text
sum_(t!=t_m)nu_i(t)^2=o(nu_i(t_m)^2).                        (3.18)
```

It does **not** say that `nu_i(t_m)->1`.  One may take a common atom of mass
`h_m->0` and put the remaining mass on an increasingly diffuse disjoint
set whose `l2` and `lr` masses are `o(h_m^2)` and `o(h_m^r)`.  Then

```text
beta_i=h_m^2+o(h_m^2),       kappa=h_m^r+o(h_m^r),
Gamma->1.                                                      (3.19)
```

Thus the sharp boundary is a common `l2` spike, not a fixed spectral atom.
It is exactly the vanishing-atom optimizer in R-259 and supplies no compact
factor.

This near equality occurs inside one fixed mixing system, not merely across
a sequence of systems.  Fix any one mixing `T` and fixed bounded centered
role kernels.  Given `h_m downarrow0`, choose in that same system an
increasingly deep, far-translated R-177 smoother `lambda_m` whose randomized
`L^q` norm and coefficient `l2,lr` masses are `o(h_m)`, `o(h_m^2)`, and
`o(h_m^r)`, respectively.  The law

```text
nu_m=h_m delta_0+(1-h_m)lambda_m                            (3.20)
```

has `Gamma_m->1`, while its role-`i` phase-smoothed vector is the common-time
spike `h_m chi_i(0)H_i` plus `o(h_m)` in the required norm.  Every atom of
`nu_m` can tend to zero.  The normalized extremizer is coefficient
localization; no nonzero vector is converging to a `V`-eigenvector.

## 4. Cesaro, Abel, convolution, and exponent optimization

### 4.1 Cesaro potentials

Use R-257's decomposition

```text
E_NH_i=N^(-1)sum_(k=0)^(N-1)V^kH_i,
g_(i,N)=sum_(k=0)^(N-2)((N-1-k)/N)V^kH_i,
H_i=(I-V)g_(i,N)+E_NH_i.                                    (4.1)
```

Put `e_i(N)=||E_NH_i||_2`.  Mean ergodicity gives `e_i(N)->0`, while

```text
||g_(i,N)||_r<=N||H_i||_r,
||(I-V)g_(i,N)||_(2(r-1))<=2||H_i||_(2(r-1)).                (4.2)
```

Theorem 3.1 therefore gives

```text
epsilon_(nu,N)<=C_(r,H)Gamma sum_i e_i(N),
M_(nu,N)<=C_(r,H)Gamma N^r,                                 (4.3)

epsilon_(nu,N)M_(nu,N)^(r-1)
 <=C_(r,H)Gamma^r[sum_i e_i(N)]N^(r(r-1)).                  (4.4)
```

The same calculation without phase smoothing is exactly the R-257 bound
with `Gamma` absent.  Since `Gamma>=1`, exact hybrid deletion has not bought
any capacity.  A point-mass law has `Gamma=1` and simply returns the
unpolarized construction.

### 4.2 Abel and resolvent potentials

Let `a=1-h in (0,1)` and define

```text
g_(i,a)=sum_(k>=0)a^kV^kH_i,
R_(i,a)=(1-a)sum_(k>=0)a^kV^kH_i.                            (4.5)
```

Then

```text
H_i=(I-V)g_(i,a)+V R_(i,a),
||g_(i,a)||_r<=h^(-1)||H_i||_r,
||R_(i,a)||_2->0.                                           (4.6)
```

Consequently

```text
epsilon M^(r-1)
 <=C_(r,H)Gamma^r
   [sum_i||R_(i,a)||_2] h^(-r(r-1)).                        (4.7)
```

Mixing or ergodicity gives only the unnormalized convergence in (4.6).
R-257's slow Gaussian dual estimate gives, for one fixed mixing binary
partition and every potential of norm `M`, a residual at least
`c/log^2(M+2)`.  Thus neither Cesaro, Abel, nor an optimized resolvent has a
rate-free route to (0.3).  The phase factor cannot compensate: it is at
least one.

### 4.3 Smoothing-law ledger

For a common law `nu`, write

```text
beta=sum_tnu(t)^2,       kappa=sum_tnu(t)^r,
Gamma=beta^(r/2)/kappa.                                    (4.8)
```

Some exact scales are:

```text
nu uniform on L points:
 beta=L^(-1),     kappa=L^(1-r),
 Gamma=L^(r/2-1);                                           (4.9)

nu_h(t)=h(1-h)^t, t>=0:
 beta=h/(2-h),
 kappa=h^r/[1-(1-h)^r],
 Gamma~r 2^(-r/2)h^(1-r/2).                               (4.10)
```

Both diffuse laws make `Gamma` diverge for `r>2`.  Convolution, unequal
depths, and role-dependent laws may change its size but can never cross the
lower bound one.  The only sharp regime is the common `l2` spike described
in (3.18), where the retained diagonal and every randomized norm are carried
by the same unsmoothed coefficient.  This is why optimizing the law cannot
replace a mixing rate.

## 5. Torus root boxes and the resolvent conservation law

There is a second, superficially stronger way to combine the two notes.  It
also stops at an exact conservation law.

For the torus circuit

```text
phi_0=theta_1+...+theta_(r-1),       phi_j=-theta_j,          (5.1)
```

put

```text
S_(N,i,theta)=sum_(k=0)^(N-1)e^(ik phi_i)tau_(k rho_i),
P_theta=product_i(I-e^(i phi_i)tau_(rho_i)).                 (5.2)
```

Haar orthogonality and `sum_i rho_i=0` give

```text
int_theta product_i S_(N,i,theta)D dtheta=N D.               (5.3)
```

Also

```text
product_iS_(N,i,theta)P_theta A_theta
 =product_i(I-e^(iN phi_i)tau_(N rho_i))A_theta.             (5.4)
```

Hence a uniformly bounded exact family `D=P_theta A_theta` would imply
`D=0`, even without nonnegativity.  This is a valid phase maximum principle.
It does not furnish such a family.

The obstruction is already coefficient-theoretic.  Let

```text
f_i(t,omega)=nu_i(t)chi_i(t,omega)                           (5.5)
```

be an exact equality projector, and replace it in each role by a finite
coefficient coboundary `b_i`, so `sum_t b_i(t,omega)=0`.  For the residual
`c_i=f_i-b_i`,

```text
E_omega product_i[sum_t c_i(t,omega)]
 =E_omega product_i[sum_t f_i(t,omega)]
 =kappa.                                                     (5.6)
```

Thus the all-residual diagonal has exactly the mass one was trying to
retain.  Abel regularization only spreads this mass.  For example,

```text
g_(a,phi)=sum_(m>=0)a^m e^(im phi)V^mH,
H=(I-e^(i phi)V)g_(a,phi)
  +(1-a)e^(i phi)Vg_(a,phi).                                (5.7)
```

In the product of all residuals, phase equality forces all `m` to agree and
retains mass

```text
(1-a)^r sum_(m>=0)a^(rm)
 =(1-a)^r/(1-a^r).                                          (5.8)
```

Making the resolvent potential small at the box boundary requires a box
longer than the inverse Abel scale; on that regime the residual sum has
already recovered the invariant scalar model.  The two requirements cannot
be separated without a dynamical rate.  An absolutely continuous Rajchman
spectrum concentrated on successively narrower arcs approximates that scalar
model at any prescribed sequence of scales, while still having no atom.

The twisted operators in (5.2) are character conjugates of `P`, but the
conjugating character depends on `theta`.  It cannot be pulled through the
phase integral to produce one untwisted bounded potential.  Formulas
(5.3)--(5.8) are therefore an exact reformulation of the same capacity gap,
not a bypass.

## 6. Positivity supplies no strict diagonal gain

The surplus in (2.4) looks like extra information because it has a sign.
It can nevertheless vanish at the normalized diagonal scale in both the
abstract and genuine graph tests.

### 6.1 Hierarchical translate saturation

Fix one row `p` and suppose its proper face correlations vanish:

```text
int_Y product_(i in J)V^(p_i)H_i dnu=0
       for every nonempty proper J subset [r].              (6.1)
```

For every fixed `q` and every `delta>0`, one can choose integers
`L_1,...,L_q` successively far apart so that, for the uniform law on these
integers,

```text
K_nu D(p)=q^(1-r)D(p)+O(delta).                              (6.2)
```

To prove this, expand (2.2) and group a label tuple according to the equality
partition of its labels.  The constant label tuples give exactly the first
term in (6.2).  A nonconstant tuple gives

```text
int_Y product_(blocks B) V^(L_B)
       [product_(i in B)V^(p_i)H_i] dnu.                     (6.3)
```

Choose the finitely many `L_j` in an iterated order.  Ordinary twofold
mixing makes (6.3) arbitrarily close to the product of the block means.
Every block is a proper nonempty subset, so (6.1) makes that product zero.

For the primitive noisy-parity row of R-257, (6.1) is exact.  Hence (6.2)
is saturation inside an honest primitive system mixing of all orders, at a
fixed nonzero graph row.  Along a hypothetical least-order bad separated
row, every proper face mean tends to zero by the induction hypothesis.
For fixed `q`, first take the row far enough and then choose its hierarchical
translate support; the surplus in (2.4) is again `o(kappa)`.

This does not construct an escaping bad sequence in a known system: in the
primitive model the row is fixed, while in the hypothetical statement its
existence was assumed.  It does prove that graph origin plus lower-face
mixing gives no local strict improvement in (2.3).

### 6.2 The WAP marker

Let `D=1_S` be R-257's superlacunary WAP marker.  For every fixed finite
support of the `nu_i` and all sufficiently far spikes `x in S`, the bounded
set

```text
x+{sum_i t_i rho_i:t_i in supp(nu_i)}                       (6.4)
```

meets `S` only at `x`.  The relation `sum_i t_i rho_i=0` holds exactly when
all `t_i` agree.  Therefore

```text
K_nu D(x)=kappa D(x)=kappa                                  (6.5)
```

exactly.  The marker also has WAP, every root boundary limit, the
two-escaping-cluster annihilation law, and uniform `P`-range closure, yet
R-257 proves that every accurate potential has positive capacity.  What it
lacks is realization by the off-diagonal graphs of one fixed mixing
automorphism.

### 6.3 Slow Gaussian and primitive recurrence

The slow Gaussian example is one fixed mixing automorphism and one fixed
binary partition.  Its spectral mass lies on narrowing Rajchman arcs, so
normalized smoothed vectors can be almost invariant at arbitrarily bad
scales without producing an eigenvalue.  The dual estimate

```text
||H-(I-V)g||_2>=c/log^2(||g||_2+2)                           (6.6)
```

holds for every potential, not just Cesaro potentials.  It is not an
escaping bad `r`-graph: Gaussian higher moments have the usual lower-order
factorization.  Its role is to disprove every attempt to infer a capacity
rate or a fixed spectral atom from moving approximate invariance.

The primitive noisy recurrence is an actual fixed mixing graph process at
one shape `S`, with

```text
D(S)=rho^2,             D(2S)=rho^(2r).                     (6.7)
```

Taking `|rho|` close to one makes the local Holder/phase envelope as close
to equality as desired while the chain remains primitive.  Its proper row
marginals are product, so it also gives (6.2).  Again it is not one system
with a nonzero escaping bad sequence.  It rules out a universal local
strictness or Harnack principle; it does not rule out an across-row origin
theorem.

## 7. What near Holder equality actually says

Let `1<q_i<infinity`, `sum_i1/q_i=1`, and normalize
`||F_i||_(q_i)=1`.  Equality in

```text
|int product_iF_i|<=product_i||F_i||_(q_i)                  (7.1)
```

holds exactly when there is a probability density `W` and constants of
unit modulus such that

```text
|F_i|^(q_i)=W                 for every i,                  (7.2)
```

and the phase of `product_iF_i` is constant on `{W>0}`.  If the ratio in
(7.1) tends to one, the weighted arithmetic-geometric-mean deficit and
uniform convexity give the corresponding approximate statements:

```text
|| |F_i|^(q_i)-|F_j|^(q_j) ||_1->0,                         (7.3)
```

after normalization, and the product phase aligns in the measure
`|product_iF_i|dnu`.

Crucially, (7.2) does not align the individual phases.  For equal exponents
it gives common magnitudes, but signs may satisfy an `r`-way parity relation
while every proper subproduct remains centered.  This is precisely the
secret-phase extremizer realized approximately by the primitive noisy
recurrence.  Lower-order mixing does not eliminate it at one row.

There is a genuine contradiction in the more restrictive pairwise-locked
branch.  Suppose two normalized factors have the form

```text
F_(i,m)=V^(p_(i,m))k_(i,m),
F_(j,m)=V^(p_(j,m))k_(j,m),                                 (7.4)
```

where the centered unit vectors `k_(i,m),k_(j,m)` range in fixed precompact
subsets of `L2`, `|p_(i,m)-p_(j,m)|->infinity`, and

```text
|<F_(i,m),F_(j,m)>| not ->0.                                (7.5)
```

This contradicts mixing.  Indeed, matrix coefficients tend to zero
uniformly on two compact sets by a finite-net argument.  In particular,
pairwise proportional near extremizers with precompact unshifted packets
would force a compact/eigenfactor and are impossible.

Neither hypothesis in that last sentence follows from (7.3).  The phase
may be genuinely `r`-way, and even a pairwise-locked normalized packet may
move through narrower spectral windows and have no strongly convergent
subsequence.  The slow Gaussian construction realizes the latter escape
with an absolutely continuous Rajchman spectrum.  A common limiting spectral
**location** is not enough: normalized mass on shrinking arcs can converge
weakly to zero and create no atom.

Thus the hoped-for equality dichotomy stops one step short of a fixed compact
factor.  What is missing is a theorem that the same-`T` off-diagonal origin
of an escaping bad graph makes the equality profiles coherent and
precompact, or destroys the secret-phase branch.  Proving that is not a
consequence of Holder stability; it is the remaining multiple-mixing
content.

## 8. Exact frontier

The strongest unconditional cross-pollinated statements are:

1. the positive unphased sandwich (2.3)--(2.4);
2. the exact phase identity (2.8), which deletes every hybrid
   `r`-correlation;
3. the hybrid-free potential construction (3.3)--(3.6);
4. the sharp coefficient obstruction `Gamma>=1`, with the complete
   near-equality description (3.16)--(3.19);
5. the torus phase-root maximum principle (5.3)--(5.4), whose Abel residual
   conserves the retained diagonal mass;
6. the graph-level saturation (6.2), showing that positivity gives no local
   strict surplus.

If an origin-specific argument improved the **actual** quantities in
(3.4)--(3.5), beyond their marginal norm envelopes, so that

```text
||D-P A_j|| ||A_j||^(r-1)->0,                               (8.1)
```

then R-257's positive maximum principle would immediately give `D=0` and
close the least-order argument.  No Abel law, convolution law, phase
family, or tensor exponent proves (8.1) from ordinary mixing.  The WAP
marker blocks a scalar/WAP promotion; the slow Gaussian blocks a rate or
moving-spectral-packet promotion; and the primitive recurrence blocks a
local strict-Hölder or dilation promotion.

None of those is a counterexample with the required same-`T`, escaping
off-diagonal graph origin.  That provenance is therefore the exact remaining
gap, not a proved impossibility of the desired theorem itself.
