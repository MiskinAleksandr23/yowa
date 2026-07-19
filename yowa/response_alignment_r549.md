# R-549: positive response transport, the exact sibling channel, and the common-to-independent boundary

## 0. Scope and outcome

Let `lambda` be a marked proper-product joining of arity

```text
R=s+1>=3,
```

and disintegrate it over the marked coordinate,

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),       y in X^s.       (0.1)
```

This report separates two positive-transport questions which had been
conflated.

1. **Complete-sibling transport has a witness lower bound.**  Let
   `Qh(x)=int h(y)kappa_x(dy)`.  For normalized centered two-valued
   rectangle tests `f_0,...,f_s`, put

   ```text
   F=f_1 tensor ... tensor f_s,       t=|<f_0,QF>|>0. (0.2)
   ```

   On the anchor-deleted conditional square, the Markov channel from one
   complete sibling arm to the other is `Q^*Q`.  Conditional expectation
   onto the binary rectangle factors gives a state-preserving positive
   unital contraction `P_sib` satisfying exactly

   ```text
   P_sib F=aF,       a=||QF||_2^2>=t^2.               (0.3)
   ```

   The unprojected channel `Q^*Q` is the Markov operator of the genuine
   R-425 one-`T` off-diagonal joining.  Formula (0.3) is consequently an
   exact lawful positive transport after a target-factor conditional
   expectation; only the unprojected channel itself retains the literal
   off-diagonal-joining provenance.  At every completed
   physical depth the corresponding sibling channel also has the exact
   intertwining `M_dB_dF=B_dQ^*QF`, and hence Rayleigh coefficient at
   least `t^2`; the scalar binary projection itself does not lift
   positively through `B_d`.

2. **It transports a complete arm, not independently rematched roles.**
   Tensoring (0.3) over address copies leaves the common address common.
   Passing from the common statistic to the statistic with independently
   chosen role addresses is a second operation.  In the sign/XOR stress
   its optimal positive coefficient is exactly

   ```text
   N^((1-s)/2),                                      (0.4)
   ```

   independently of whether the inherited response is hard or arbitrarily
   soft.  Hence (0.3) does not supply the missing arrow in R-546.

3. **All origin-blind positive alignments have an exact scalar
   characterization.**  For real centered observables `U,V` on standard
   probability spaces, a normal bistochastic Markov map with

   ```text
   PU=cV                                                   (0.5)
   ```

   exists if and only if the law of `cV` is below the law of `U` in convex
   order.  Thus the problem is an exact martingale-transport problem, not
   merely an `L2` angle problem.

4. **The Gaussian Mehler/rotation coefficient is computed exactly.**  On
   an iid Gaussian `s by N` array, let

   ```text
   B_N=N^(-1/2)sum_w product_j X_(j,w),
   D_N=product_j[N^(-1/2)sum_w X_(j,w)].              (0.6)
   ```

   An orthogonal rotation in every role followed by conditional
   expectation is a positive state-preserving map and gives

   ```text
   P_NB_N=N^(-1/2)D_N.                                (0.7)
   ```

   This coefficient is optimal among all bistochastic Markov maps.  An
   Ornstein--Uhlenbeck/Mehler thinning with parameter `rho` changes it to
   `rho^sN^(-1/2)` and therefore cannot improve it.  At the limiting laws
   `g` and `product_j g_j`, every nonzero positive alignment is impossible.

5. **Hard and noisy XOR give the sharper Bernoulli boundary.**  On iid
   signs the optimal coefficient in (0.5), with `(U,V)=(B_N,D_N)`, is
   exactly (0.4).  Independent coordinate permutations attain it and the
   `L-infinity` contraction inequality proves optimality.  Multiplying the
   source and target responses simultaneously by the same nonzero
   noisy-parity coefficient `theta` does not change the normalized
   optimum.  After R-425 iteration, `theta_n=theta_0^(2^n)`, but at every
   fixed stage the optimal coefficient still tends to zero with physical
   depth.

The positive result (0.3) is therefore genuine but typed in the wrong
channel for order descent.  Martingale transport, Bernoulli thinning, and
Gaussian Mehler kernels produce exact positive maps, but none has a
common-to-independent coefficient bounded below by the inherited witness
uniformly in physical depth.  The Gaussian rotation and abstract
martingale couplings also lack ordinary one-`T` graph provenance in an
arbitrary system.  No WOT products or grouped/interleaved limits are
exchanged below.

---

## 1. The exact complete-sibling alignment

Assume that every proper coordinate marginal of `lambda` is product.  Let

```text
Q:L2(mu^s)->L2(mu),
(Qh)(x)=int h(y)kappa_x(dy),                         (1.1)
```

and let `C=Q^*`.  Both are Markov contractions between the corresponding
probability algebras.  Proper productness gives, on one common conull set,

```text
(kappa_x)^I=mu^I       for every proper I subset [s]. (1.2)
```

Choose measurable sets detecting `lambda-mu^(s+1)`, center and normalize
their indicators, and obtain real two-valued functions

```text
int f_i dmu=0,       ||f_i||_2=1,                    (1.3)

F=product_(j=1)^s f_j,       g=QF,
t=|<f_0,g>|>0.                                          (1.4)
```

All functions are bounded.  Let `G_j=sigma(f_j)` and

```text
G=G_1 join ... join G_s.                              (1.5)
```

Since `f_j` is nonconstant and two-valued, the centered part of
`L2(G_j)` is one dimensional, spanned by `f_j`.  Consequently the
Hoeffding-top part of `L2(G)` is the one-dimensional space spanned by
`F`.

Form the deleted conditional square

```text
rho(dy^0,dy^1)
 =int kappa_x(dy^0)kappa_x(dy^1)dmu(x).              (1.6)
```

Its complete-arm Markov operator is

```text
M=Q^*Q,                                               (1.7)
```

with the convention

```text
(Mh)(y^1)=E_rho[h(Y^0)|Y^1=y^1].                    (1.8)
```

### Theorem 1.1 (binary-factor sibling transport)

The operator

```text
P_sib=E_mu^s(.|G) M                                  (1.9)
```

is positive, unital, state preserving, and contractive on every `L^p`,
`1<=p<=infinity`.  Moreover

```text
P_sib F=aF,
a=||QF||_2^2,
t^2<=a<=1.                                           (1.10)
```

Equivalently, on the probability space (1.6),

```text
P_sib h=E[h(Y^0)|G(Y^1)].                            (1.11)
```

#### Proof

The composition in (1.9) has all the stated Markov properties.  Since
`g=QF` is centered, `Q^*g` belongs to the full remote Hoeffding sector.
Indeed, for a proper `I subset [s]`,

```text
E[Q^*g(Y)|Y_I]
 =E_lambda[g(X)|Y_I]=int g dmu=0,                    (1.12)
```

because the `(X,Y_I)` marginal is product.  Conditional expectation onto
the product factor `G` commutes with every coordinate integration, so
`P_sib F` is still Hoeffding-top.  The binary top sector is `span{F}`;
therefore `P_sibF=aF` for some scalar `a`.  Since `||F||_2=1`,

```text
a=<F,Q^*QF>=||QF||_2^2.                              (1.13)
```

It is nonnegative and at most one.  Cauchy--Schwarz and (1.4) give

```text
t=|<f_0,QF>|<=||QF||_2,
```

which proves `a>=t^2`.  Formula (1.11) is the tower property.  QED.

The same scalar is exactly the inherited full rectangle in the deleted
square:

```text
E_rho[F(Y^0)F(Y^1)]=||QF||_2^2=a.                   (1.13a)
```

Thus the R-425 witness amplification and the sibling Markov eigenvalue
after binary projection are literally the same number, not merely two
quantities satisfying the same lower bound.

### Corollary 1.2 (the projected response itself)

The binary-factor projection of the target-to-remote response is

```text
y^flat=E[Q^*f_0|G]=<f_0,QF>F.                       (1.14)
```

Hence the same map obeys

```text
P_sib y^flat=a y^flat,       a>=t^2.                 (1.15)
```

This is the requested inherited-witness lower bound, but only for the
complete-sibling channel.

### 1.1 Ordinary one-`T` provenance

R-425 realizes (1.6) as an ordinary pairwise-separated `2s`-coordinate
off-diagonal cluster of the same invertible transformation.  The
unprojected `M=Q^*Q` is therefore the complete-arm Markov operator of a
genuine one-`T` limiting joining.

The provenance of `P_sib` is narrower.  For every `G`-measurable target
test, its coefficient is a coefficient of that same fixed limiting law,
because (1.9) merely inserts conditional expectation on the target side.
If one insists on viewing `P_sib` as a full-to-full Markov operator, its
coupling is obtained by coarsening the target to `G` and then relatively
independently re-extending over `G`.  That post-limit coupling need not be
the original off-diagonal joining and is not thereby another off-diagonal
cluster.

In particular, this does not say that `P_sib` is a weak limit of one
Koopman power on the complete-arm product system.  Nor is the generally
non-invariant sigma-algebra `G` a dynamical factor.  The literal one-`T`
provenance belongs to `M`; the scalar identity for `P_sib` is a lawful
finite-observable consequence of `M`.

Theorem 1.1 applies at every finite R-425 stage.  If `t_n` is the chosen
normalized rectangle witness at stage `n`, then that stage has a lawful
complete-sibling scalar alignment `a_n>=t_n^2`.  No compactness, finite
alphabet, or density hypothesis is used.

### 1.2 An exact all-depth physical Rayleigh transport

There is also a statement which survives at every depth of one completed
physical hierarchy without lifting the binary factor projection.  Let
`C_d` be the full Markov cochannel from the target slab of `eta_(d+1)` to
its `s` remote slabs, and let the same letter denote its centered
pure-top restriction.  The persistent-word identities give, for every
top payload `z`,

```text
C_d^*B_dz=A_dQz,
C_dA_dh=B_dQ^*h.                                     (1.16)
```

Consequently the completed-sibling Markov operator

```text
M_d=C_dC_d^*                                           (1.17)
```

satisfies the exact intertwining

```text
M_dB_dz=B_dQ^*Qz.                                    (1.18)
```

In particular, for the unit rectangle payload `F`,

```text
<B_dF,M_dB_dF>=||QF||_2^2=a>=t^2.                   (1.19)
```

Since `M_d` is a positive self-adjoint contraction, `M_d^2<=M_d`, and

```text
||M_dB_dF-aB_dF||_2^2<=a-a^2.                       (1.20)
```

Thus the inherited witness gives a nonattenuating positive *Rayleigh
coefficient* in the common channel at every physical depth.  Formula
(1.18) does not make `B_dF` an eigenvector unless `Q^*QF=aF`.  The
binary projection which makes this true at depth zero cannot be lifted
through `B_d` by declaring the Hilbert isometry `B_d` positive.  Moreover
`M_d` is the relative square formed after `eta_(d+1)` is completed; it is
not thereby the interleaved hierarchy of the R-425 amplified row.

---

## 2. Why sibling transport is not address rematching

Take `N` copies of a remote arm and write, for the same top payload `F`,

```text
B_NF=N^(-1/2)sum_(w=1)^N F(Y_w),                     (2.1)

D_NF=N^(-s/2)sum_(w_1,...,w_s)
       product_(j=1)^s f_j(Y_(j,w_j)).               (2.2)
```

The first statistic retains one complete arm label `w`; the second chooses
the role labels independently.  Applying Theorem 1.1 copywise gives

```text
P_sib^(tensor N) B_NF=aB_NF.                         (2.3)
```

It does not produce (2.2).  If one then applies the independent-role
selector, the exact coefficient is

```text
beta_(N,s)=N^((1-s)/2),                              (2.4)

H_N P_sib^(tensor N)B_NF=a beta_(N,s)D_NF.           (2.5)
```

Thus the witness lower bound and the selector loss multiply; the former
does not replace the latter.

This distinction persists in the physical notation.  The source-to-common
cochannel identity and Theorem 1.1 preserve one common word.  The map
required in R-546 must send that common word to all `N^s` independently
rematched role words.  Conditional-square siblings duplicate a complete
arm and hence preserve the common role bundle.  They do not split its
address into `s` independent addresses.

For `N>=3`, the anchor-deleted `N`-star is not proper-product: a proper
marginal can retain two complete arms.  Consequently an arbitrarily large
fixed-anchor replica cloud cannot be substituted into the R-425 induction
to amplify (1.10).

---

## 3. Exact martingale-transport characterization

Write `Law(U)<=_cx Law(V)` when

```text
E phi(U)<=E phi(V)                                    (3.1)
```

for every convex `phi` for which the expectations exist.  Equal means are
part of this relation.

### Theorem 3.1 (Markov alignment if and only if convex order)

Let `U in L1(Omega,mu)` and `V in L1(Omega',nu)` be real centered
observables on standard probability spaces.  For a real number `c`, the
following are equivalent.

1. There is a normal positive unital state-preserving map

   ```text
   P:L-infinity(Omega,mu)->L-infinity(Omega',nu)       (3.2)
   ```

   whose natural `L1` extension satisfies `PU=cV`.
2. One has

   ```text
   Law(cV)<=_cx Law(U).                               (3.3)
   ```

Consequently the optimal origin-blind positive coefficient is exactly

```text
c_*(U,V)=sup{c>=0: Law(cV)<=_cx Law(U)}.              (3.4)
```

#### Proof

Represent `P` by a bistochastic Markov kernel and let `(X,Y)` have the
corresponding coupling of `mu` and `nu`.  Then

```text
E[U(X)|Y]=cV(Y).                                      (3.5)
```

Conditional Jensen proves (3.3).

Conversely, Strassen's martingale theorem applied to (3.3) gives a coupling
`(Z,W)` with

```text
Z=_law cV,       W=_law U,       E[W|Z]=Z.            (3.6)
```

Disintegrate `mu` over `U` and `nu` over `cV`.  Given `(Z,W)`, sample
`Y` from the conditional law of `nu` over `cV=Z`, and independently sample
`X` from the conditional law of `mu` over `U=W`.  Then the marginals are
`nu` and `mu`, while

```text
E[U(X)|Y]=E[W|Z]=Z=cV(Y).                             (3.7)
```

The resulting regular conditional kernel defines (3.2).  QED.

For bounded centered `U,V` with `||U||_2=||V||_2=1`, a completely
explicit, although usually weak, lower construction is the kernel

```text
d pi(x,y)/d(mu tensor nu)
 =1+epsilon U(x)V(y),
0<=epsilon<=1/(||U||_infinity||V||_infinity).         (3.8)
```

It is bistochastic and gives `PU=epsilon V`.  Thus positive alignment is
not an existence problem for bounded variables; the issue is a coefficient
which survives the hierarchy depth and has the required origin.

Theorem 3.1 also shows why an arbitrary martingale coupling is insufficient
dynamically.  Convex order uses only the two scalar laws.  The coupling
constructed by Strassen has no reason to be an unweighted off-diagonal
graph limit of the original transformation.

---

## 4. The exact Gaussian Mehler coefficient

Let `(X_(j,w))`, `1<=j<=s`, `1<=w<=N`, be iid standard Gaussians and
define `B_N,D_N` by (0.6).  Both are centered and have variance one.

### Theorem 4.1 (optimal Gaussian positive alignment)

For every `s>=2` and `N>=1`,

```text
c_*(B_N,D_N)=N^(-1/2).                                (4.1)
```

There is an explicit positive unital state-preserving map attaining it.

#### Proof: construction

Put

```text
S_j=N^(-1/2)sum_w X_(j,w).                            (4.2)
```

Choose `O in O(N)` whose first row is
`N^(-1/2)(1,...,1)` and apply it separately in every role.  Write
`Z_j=OX_j`, so that

```text
Z_(j,1)=S_j                                           (4.3)
```

and all the `Z_(j,w)` remain iid standard Gaussians.  Let `U_O` be the
associated measure-preserving Koopman automorphism and let `E_S` be
conditional expectation onto `sigma(S_1,...,S_s)`.  Define

```text
P_N=E_S U_O.                                          (4.4)
```

Then

```text
U_OB_N=N^(-1/2)sum_w product_j Z_(j,w).               (4.5)
```

The term `w=1` is `D_N=product_jS_j`; every term with `w>1` has zero
conditional expectation given the first coordinates.  Therefore

```text
P_NB_N=N^(-1/2)D_N.                                  (4.6)
```

#### Proof: optimality

Let

```text
R_w=product_(j=1)^s X_(j,w),
m_(2k)=E g^(2k)=(2k-1)!!.                            (4.7)
```

Since `D_N` has the law of a product of `s` independent standard
Gaussians,

```text
E D_N^(2k)=m_(2k)^s.                                 (4.8)
```

Expanding the even moment of the sum of the symmetric independent `R_w`
gives the exact identity

```text
E(sum_w R_w)^(2k)/m_(2k)^s
 =sum_(k_1+...+k_N=k)
   Mult(k;k_1,...,k_N)^s
   /Mult(2k;2k_1,...,2k_N)^(s-1).                    (4.9)
```

The generalized Vandermonde identity implies

```text
Mult(2k;2k_1,...,2k_N)
 >=Mult(k;k_1,...,k_N)^2.                            (4.10)
```

Indeed, split the `2k` labeled positions into two blocks of size `k` and
retain the single allocation in which both blocks have category counts
`(k_1,...,k_N)`.

For `s>=2`, every summand in (4.9) is therefore at most one.  The `N`
terms having one `k_i=k` equal one, while the total number of weak
compositions is `binom(k+N-1,N-1)`.  Hence

```text
N <= E(sum_wR_w)^(2k)/m_(2k)^s
   <=binom(k+N-1,N-1).                               (4.11)
```

Taking `2k`th roots yields

```text
lim_(k->infinity) ||B_N||_(2k)/||D_N||_(2k)=N^(-1/2). (4.12)
```

Every bistochastic Markov map is an `L^(2k)` contraction.  Thus
`PB_N=cD_N` implies

```text
|c|<=||B_N||_(2k)/||D_N||_(2k)                      (4.13)
```

for every `k`; (4.12) proves the upper bound in (4.1), while (4.6)
attains it.  QED.

### Corollary 4.2 (Mehler thinning cannot improve the coefficient)

Let `T_rho` be the Ornstein--Uhlenbeck Markov operator on the Gaussian
coordinates `S_1,...,S_s`.  Since `D_N` is homogeneous chaos of degree
`s`,

```text
T_rho D_N=rho^sD_N.                                  (4.14)
```

Therefore

```text
T_rho P_NB_N=rho^sN^(-1/2)D_N.                       (4.15)
```

Every `0<=rho<=1` only attenuates the optimum.  More general Gaussian
martingale transports remain subject to Theorem 4.1.

### Corollary 4.3 (the limiting Gaussian/chaos no-go)

Let `g,g_1,...,g_s` be independent standard Gaussians.  If a bistochastic
Markov map satisfies

```text
Pg=c product_(j=1)^s g_j,                            (4.16)
```

then `c=0` for every `s>=2`.

Indeed, `L^p` contractivity gives

```text
|c|<=||g||_p^(1-s),                                  (4.17)
```

and the right side tends to zero as `p->infinity`.

The construction (4.4) is special to the orthogonal invariance of a
Gaussian product array.  It does not define an automorphism of the cell
algebra of an arbitrary measure-preserving transformation.

---

## 5. Hard XOR, noisy parity, and Bernoulli thinning

Now let all `X_(j,w)` be iid fair signs and retain (0.6).  The essential
suprema are attained with positive probability and equal

```text
||B_N||_infinity=sqrt(N),
||D_N||_infinity=N^(s/2).                             (5.1)
```

### Theorem 5.1 (optimal Bernoulli selector)

For `s>=2`,

```text
c_*(B_N,D_N)=N^((1-s)/2).                            (5.2)
```

#### Proof

If `PB_N=cD_N`, `L-infinity` contractivity and (5.1) give

```text
|c|<=N^((1-s)/2).                                    (5.3)
```

For the reverse inequality, independently choose uniform permutations
`pi_1,...,pi_s` of `[N]` and average the measure-preserving coordinate
permutations.  Applying this Markov average to `B_N`, every role-address
tuple occurs with the same weight, and direct counting gives

```text
E_pi U_pi B_N=N^((1-s)/2)D_N.                        (5.4)
```

Thus the bound is attained.  QED.

Bonami--Beckner Bernoulli thinning is diagonal on Walsh supports.  After
the selector in (5.4), a noise parameter `rho` multiplies every degree-`s`
word by `rho^s`; it changes (5.2) to

```text
rho^sN^((1-s)/2)                                     (5.5)
```

and cannot improve the optimum.  Applying noise before the selector gives
the same conclusion because both statistics are homogeneous of degree
`s` in the sign coordinates.

### 5.1 Conditional-square parity tower

For the proper-product noisy-parity law

```text
2^(-R)[1+theta product_(i=0)^(R-1)x_i],
0<|theta|<=1,                                        (5.6)
```

the normalized remote parity `F` satisfies

```text
QF=theta f_0,
t=|theta|,
P_sibF=theta^2F.                                     (5.7)
```

Thus Theorem 1.1 is sharp, including at hard XOR `|theta|=1` and at every
strict-soft value.  R-425 iteration gives

```text
R_n=2^n(R_0-2)+2,
theta_n=theta_0^(2^n).                               (5.8)
```

At stage `n`, with `s_n=R_n-1` and `N=R_n^d`, the optimal
common-to-independent Bernoulli coefficient is nevertheless

```text
c_(n,d)^*=N^((1-s_n)/2)
 =R_n^(-d(R_n-2)/2),                                 (5.9)
```

independently of `theta_n!=0`, in the precise sense that multiplying both
the common-address source statistic and the independently rematched target
statistic by the same scalar `theta_n` cancels from the equation defining
the optimal coefficient.  This is not a claim that scaling only one side
leaves the optimum unchanged.  Therefore, for every fixed finite stage,

```text
c_(n,d)^*/|theta_n| ->0       as d->infinity.         (5.10)
```

The hard endpoint does not repair the address loss, and softness does not
explain it.  This is an exact abstract PI/Markov stress.  It is not claimed
that hard or noisy parity is an off-diagonal cluster of one mixing
automorphism.

---

## 6. Physical depth, chronology, and WOT-product audit

The preceding exact positive maps have three different provenance tags.

1. `Q^*Q` in Theorem 1.1 is the complete-arm channel of the R-425 deleted
   square.  Its probability law is obtained from two successively chosen
   ordinary separated rows of the same transformation.
2. The factor projection in (1.9) is a lawful conditional expectation of
   that completed joining.  It gives exact scalar transport for the fixed
   rectangle factor, but it is not asserted to be a Koopman weak limit or
   to commute with the transformation.  As a full-to-full coupling it is a
   post-limit relatively independent re-extension, and only its
   `G`-measurable target coefficients are literally coefficients of the
   original off-diagonal limit.
3. The Gaussian rotation, the Strassen coupling, and the independent
   permutation selector are external Markov operations.  The Gaussian
   rotation in particular requires an orthogonally invariant Gaussian
   coordinate algebra.  None is an unweighted graph joining of an
   arbitrary original `T` merely because its input joining has one-`T`
   origin.

There is a simple generic same-space operator analogy behind the
chronology.  If unitaries `U_m` on one Hilbert space converge weakly to a
contraction `Q`, one cannot multiply that limit:

```text
U_m^*U_m=I
```

for every `m`, whereas generally `Q^*Q!=I`.  In the joining construction
the actual `Q` is typed between different coordinate Hilbert spaces, so
the display is an analogy, not a literal identification of those graph
operators with that cochannel.  R-425 realizes the correctly typed
`Q^*Q` by two independently escaping rows and an ordered diagonal
argument; it does not identify it with any same-index unitary product.

At positive physical depth, forming the relative square after completing
the hierarchy groups whole depth-`d` grids.  The amplified literal
hierarchy instead interleaves the two replica choices at each digit.
Identifying the two exchanges moving nested WOT limits.  Neither Theorem
1.1 nor the Gaussian rotation supplies that exchange.

Finally, the finite-window limit order in R-546 is

```text
fix n and p; then d->infinity.                        (6.1)
```

Both exact independent-address optima obtained here tend to zero in that
limit: `R_n^(-d/2)` in the Gaussian face and the sharper (5.9) in the
Bernoulli face.  Choosing `d=d_n` while `n->infinity` would require a
uniform moment-convergence rate and a grouped/interleaved compatibility
which are not available.  No diagonal choice is licensed by qualitative
mixing alone.

### 6.1 A valid improvement of the late exact-kernel constant

There is a genuine cross-arity improvement which should not be hidden by
the preceding negative verdict.  In the late pair-target flattening, the
partition-lattice bound `v!` for the exact suffix kernel is unnecessarily
large.

Fix a suffix partition `pi` with `v` quotient blocks.  Classify its blocks
as

```text
R_0 = blocks wholly on the two-occurrence target side,
C_0 = blocks wholly on the remote side,
X_0 = blocks crossing the cut.                       (6.2)
```

Put `a=|R_0|`, `b=|C_0|`.  Since the target has two occurrences,

```text
a<=2.                                                (6.3)
```

On the base support `pi<=ker psi`, exact injectivity of the quotient words
factorizes as follows:

1. a row diagonal projection makes the labels of `R_0 union X_0`
   pairwise distinct;
2. a column diagonal projection makes the labels of `C_0 union X_0`
   pairwise distinct;
3. for every `(A,B) in R_0 times C_0`, impose the remaining inequality
   `psi_A!=psi_B`.

The equality mask `1_(psi_A=psi_B)` is a common-label rectangle Schur
multiplier of completely bounded norm one.  Hence its complement has norm
at most two.  All these Schur multipliers commute, and the row and column
projections have norm one.  Therefore the exact-kernel multiplier has the
improved operator and trace-class bound

```text
||M_exact(pi)||_cb, ||M_exact(pi)||_(S1->S1)
 <=2^(ab)<=2^(2v)<=4^v.                               (6.4)
```

This is an exact factorization, not an asymptotic estimate.  It replaces
`v!` whenever the chosen cut has two target occurrences.

R-552 sharpens (6.4) by grouping, for each target-only block, all matches
against the already-injective remote-only tuple.  The corresponding
incidence multiplier has Haagerup norm at most `sqrt(b)`, so the no-match
filter costs at most `1+sqrt(b)`.  Thus the pair-target bound is in fact

```text
(1+sqrt(b))^a<=(1+sqrt(v))^2=O(v).                  (6.4a)
```

The weaker (6.4) is retained because its direct pairwise factorization
makes the cross-inequality geometry transparent.  For the full
degree-near-`3r` window one must still use the number `p` of available
pair roles in the target choice; replacing it by `r` is licensed only in
the all-pair degree-`2r` setting.

Combining the sharper polynomial factor with the safe full-window bound
`q-c_a>=ceil(q/3)` replaces (6.8) by, up to fixed payload factors,

```text
O(r^2) sum_(q>=1)
 [n^2 r^(-(ell-1)/6)]^q.                            (6.4b)
```

Thus even a sufficiently large *fixed* numerical suffix length (for
example `ell>=26` in this crude ledger) makes the complete late partition
sum decay as `r->infinity`.  This sharpens the diagnosis further: the
late exact-kernel chamber is not the fundamental obstruction to the
shallow-arity proposal.  The missing positive alignment and the remaining
uniform early/cumulant ledgers are.

The raw early gap also has the correct cross-arity exponential scale.  To
see this without finite computation, write `n=lambda r`, `2<=lambda<=3`,
and use

```text
A_(r,n)=n![z^n](exp(z)-1-z)^r.                       (6.4c)
```

Taking `z=lambda` and the elementary Stirling upper bound gives

```text
A_(r,n)/r^n
 <=e sqrt(n) exp{r h(lambda)},
h(lambda)=-lambda+log(exp(lambda)-1-lambda).         (6.4d)
```

Now

```text
h'(lambda)=lambda/(exp(lambda)-1-lambda)>0,
h(3)=log(exp(3)-4)-3=-gamma<0.                       (6.4e)
```

After multiplying by `r^2`, this bounds the `A` contribution relative to
`r^(n-2)` by `poly(r)exp(-gamma r)`.  The heavy, proper-two-image, and
constant classes are bounded respectively by

```text
r^3(3e/r)^r,
(r^4/2)(2/r)^n,
r^(3-n),                                             (6.4f)
```

and are smaller.  Hence, uniformly for `2r<=n<=3r-3`,

```text
delta_(r,n)=log(r^(n-2)/L_(r,n))>=c r                (6.4g)
```

for all sufficiently large `r` and one absolute `c>0`.  Thus the raw
alphabet does not force depth of order `r`; a quantitative proof may use
a shallow or even fixed-depth split.  What remains unaudited is the
uniform propagation of all Wick, synthesis, payload, and cumulant
constants, not the entropy sign itself.

Retaining the partition deficit also removes the apparent Bell-number
loss in the late chamber.  Let

```text
q=n-v>=1.                                            (6.5)
```

If there are at least three physical pair roles, the target choice in the
late proof gives

```text
q-c_a(pi)>=ceil(q/3).                                (6.6)
```

Thus a common suffix of length `ell-1` contributes at most

```text
r^(-(ell-1)ceil(q/3)/2).                             (6.7)
```

apart from the separator and (6.4).  The number of partitions of an
`n`-set with deficit `q` is at most `n^(2q)`: perform `q` successive
merges, with at most `n^2` ordered choices at each merge.  Consequently,
for `n<=3r`, the complete late partition sum is bounded, up to polynomial
separator factors, by

```text
4^n sum_(q>=1)
 [n^2 r^(-(ell-1)/6)]^q.                             (6.8)
```

For example, if

```text
ell>=K r/log r,
```

then (6.8) tends to zero exponentially in `r` for every fixed
`K>18 log 4`.  This proves that the old factorial exact-kernel constant is
not by itself an obstruction to a shallow cross-arity estimate.

It does not yet prove a cross-arity moment theorem.  One must still audit
the early raw gap uniformly in `r`, quantitative propagation through all
lower moment/cumulant layers, payload norms, and the chronology of the
amplified rows.  The existing moment theorems fix `r` before sending `d`
to infinity and do not contain those uniform estimates.

### 6.2 Verdict on the shallow amplified-arity loophole

There is a tempting formal scale crossing.  At arity `R=s+1`, take the
largest even audited moment `p=3R-4`.  If a physical positive map had the
Gaussian rotation coefficient

```text
c_(R,d)=N^(-1/2)=R^(-d/2),                           (6.9)
```

and the common and rematched `L^p` norms were sufficiently close to their
Gaussian comparators, contractivity would give

```text
c_(R,d) <= ||g||_p^(2-R)
 <=(2e/(3R-4))^((R-2)/2).                            (6.10)
```

For `d=K R/log R`, the left side is `exp(-KR/2)`, whereas the logarithm
of the right side is `-(R/2)log R+O(R)`.  Thus (6.9) would contradict
(6.10) for every fixed `K` and all sufficiently large `R`.

This comparison is not realized even by the iid Gaussian array from which
(6.9) came.  For even `p`, the multinomial expansion of its common
statistic has nonnegative terms.  Retaining only the `N` terms in which
all `p` occurrences use one address gives exactly

```text
E|B_N|^p
 >=N^(1-p/2)(E|g|^p)^s,

||B_N||_p
 >=N^(1/p-1/2)||g||_p^s.                             (6.10a)
```

For `||B_N||_p` to be even within a fixed factor of the first-Gaussian
norm `||g||_p`, it is necessary that

```text
N^(1/2-1/p) >=C^(-1)||g||_p^(s-1).                  (6.10b)
```

At `p=3R+O(1)`, `s=R-1`, and `N=R^d`, this forces

```text
d>=(1-o(1))R.                                        (6.10c)
```

Thus at `d=K R/log R` the one-address high-chaos spike already destroys
the triangular Gaussian moment regime.  When `d` reaches the scale `R`
needed to suppress it, `N^(-1/2)` has fallen to the same
`exp[-(1/2+o(1))R log R]` scale as the finite-window bound.  The apparent
contradiction disappears before any provenance question is reached.

For an approximate map the required error scale is equally explicit.  If

```text
||B||_p<=2||g||_p,
||D||_p>=(1/2)||g||_p^s,
||PB-cD||_p<=epsilon,                                (6.11)
```

then

```text
c<=4||g||_p^(1-s)+2epsilon/||g||_p^s.                (6.12)
```

Hence one would need `epsilon=o(c||g||_p^s)`, not merely convergence of a
fixed collection of low moments.

For a general physical hierarchy there is a second, independent failure:
the cell law is not an iid Gaussian array and is not invariant under the
orthogonal rotation in Theorem 4.1.  A finite Gaussian moment window does
not imply the convex-order inequality needed by Theorem 3.1, even
approximately on the scale (6.11).

There is a sharp finite-moment stress.  Let `nu_q` be the `q`-node
Gauss--Hermite quadrature law, so its moments through `2q-1` equal the
standard Gaussian moments exactly.  Put

```text
U~nu_q,
V=product_(j=1)^s U_j                               (6.13)
```

with independent copies.  Then `(U,V)` has exactly the Gaussian and
product-chaos moments in every total degree at most `2q-1`.  If `M_q` is
the largest absolute quadrature node, `L-infinity` contractivity gives

```text
PU=cV  =>  |c|<=M_q^(1-s).                           (6.14)
```

The roots of the probabilists' degree-`q` Hermite polynomial satisfy
`sum_i x_i^2=q(q-1)`, so `M_q>=sqrt(q-1)`.  Therefore the right side of
(6.14) is at most

```text
(q-1)^((1-s)/2),                                     (6.15)
```

despite exact agreement of the entire finite moment window.  This is the
same per-role scale seen in R-546, not the Gaussian rotation scale.

The hard tensor hierarchy gives a second, structurally closer stress: it
has the certified proper slabs, cochannels, and moment conclusions, while
its sign common/rematched observables retain the `L-infinity` selector
bound (5.2).  It lacks the same-sequence one-`T` graph identity.  Thus the
current static physical axioms plus even a quantitative shallow moment
window cannot create (6.9).  It remains logically possible that a new
same-sequence origin theorem forces an alignment in actual one-`T`
hierarchies; no such theorem is proved here.

The precise verdict is therefore:

```text
factored late kernel:                         genuine improvement;
Gaussian shallow-depth norm arithmetic:       killed by (6.10a);
moment window => convex-order/rotation map:    false;
one-T origin => such a map:                    unresolved;
current route to order descent:                not closed.             (6.16)
```

---

## 7. Mechanism registry

- **Family.** Positive response alignment by conditional-square channels,
  martingale transport, Bernoulli thinning, and Gaussian Mehler kernels.
- **Precise proposed mechanism.** Use the R-425 sibling channel to retain
  the inherited response with a coefficient controlled by the rectangle
  witness, then transport the common-address response to the independently
  rematched statistic by a positive state-preserving map.
- **Strongest rigorously proved lemma.** Theorem 1.1 constructs the lawful
  sibling map `P_sibF=||QF||_2^2F` with coefficient at least `t^2` and
  ordinary one-`T` provenance for the unprojected sibling joining.
  Theorem 3.1 exactly characterizes every origin-blind scalar Markov
  alignment by convex order.  Theorems 4.1 and 5.1 compute the sharp
  independent-address coefficients `N^(-1/2)` for Gaussian arrays and
  `N^((1-s)/2)` for sign arrays.
- **Exact unresolved step.** Produce, inside the literal physical
  hierarchy of an arbitrary one-`T` cluster, a positive
  common-address-to-independent-address map whose coefficient has a
  positive lower bound controlled by the inherited witness after the
  physical depth limit.  Complete-sibling transport preserves the address
  bundle; every certified role-rematching operation still has a vanishing
  coefficient.
- **Strength classification.** The complete-sibling step is strictly
  weaker than the conjecture and is proved.  An origin-blind uniform
  independent-address lower bound is false by hard/noisy XOR and by the
  Gaussian optimum.  A lower bound special to actual off-diagonal limits
  of one mixing automorphism would require new origin-sensitive structure
  not contained in convex order or conditional square.
- **Concrete tests.** Hard XOR, arbitrary noisy parity and its exact R-425
  tower, iid sign selectors, iid Gaussian arrays, exact all-even moment
  asymptotics, Ornstein--Uhlenbeck and Bonami thinning, and the scalar
  Strassen martingale characterization.
- **Adversarial objections remaining.** The XOR and Gaussian arrays are
  implication stresses, not claimed one-`T` counterexamples.  The
  scalarizing binary factor need not be invariant.  Cartesian replication,
  Gaussian rotation, and selector averaging change the dynamical origin.
  Grouped conditional squares cannot be interleaved with the physical
  hierarchy without an unproved WOT-limit exchange.

**Status.** Completed/registered exact complete-sibling positive alignment,
convex-order characterization, sharp Gaussian and Bernoulli coefficients,
and chronology audit.  The report does not prove order descent or mixing
of all orders.
