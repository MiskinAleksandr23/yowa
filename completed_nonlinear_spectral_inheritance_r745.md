# R-745: Completed nonlinear spectral inheritance and the residual gate

## 0. Scope and outcome

This note starts from the material correction in the hostile audit of R-741.
For the completed common-word vector

```text
Y_d=B_[d]y=I_dy,
```

the map `I_d` is an isometric intertwiner.  If `V` is the Koopman unitary
on the fixed base payload and `W_d` is the coordinatewise unitary in the
completed depth-`d` hierarchy, then

```text
W_dI_d=I_dV,
<W_d^hY_d,Y_d>=<V^hy,y>.                              (0.1)
```

Thus `Y_d` has one common Rajchman autocorrelation tail.  It does **not**
have the finite-prelimit Riesz multiplier from R-741/R-743.

Let `H_d=H_(d,L)` be the fixed-clipping nonlinear regression from R-445,
and put

```text
tau=||y||_2>0,
a_d=<H_d,Y_d>/tau^2.
```

The exact conclusions are as follows.

1. `a_dY_d` is a positive-coefficient, full-role-top, uniformly Rajchman
   `L2` component.  It need not be uniformly bounded or cell-local, and its
   Hilbert projection is not a physical address rematching operator.
2. `T_d=Pi_top H_d` is uniformly bounded, full-role-top, and has the same
   positive coefficient along `Y_d`.  A second extraction

   ```text
   Q_(d,K)=Pi_top q_K(a_dY_d)
   ```

   is also uniformly bounded, full-role-top, and has positive pairings with
   both `Y_d` and the actual full remote response for one fixed sufficiently
   large `K`.  It is uniformly close to `a_dY_d`, so it has an arbitrarily
   small common spectral/word-average defect.  What remains absent is an
   exact Rajchman tail and, more importantly, a bounded
   pair-flat/complete-injective address decomposition.
3. The exact spectral statement for `T_d` is entirely in the completed
   nonlinear residual.  A two-by-two uniform cross-spectral tail for
   `(Y_d,T_d-a_dY_d)` closes it immediately.  For a quantitative
   contradiction separated from zero, the bounded extraction in point 2 can
   bypass exact residual decay; one chooses `K` so that its spectral defect is
   below the required gap.  R-741 and R-743 do not supply the still-missing
   physical address compiler.
4. There are two exact fixed-representation stresses.  In one mixing Bernoulli
   system there is one bounded full-top scalar `Y` with Rajchman spectrum
   which generates a perfect-secret parity sigma-field, and uniformly
   bounded full-top functions `H_d=g_d(Y)` such that

   ```text
   <H_d,Y>=||Y||_2^2,
   <U^(h_d)H_d,H_d> -> b^2>0,
   h_d->infinity.                                    (0.2)
   ```

   Hence boundedness, full-top typing, measurability with respect to the
   common statistic, and an exact positive linear coefficient do not transfer
   the spectral tail when the response maps move.  A second `Z/3` construction
   gives every `Y_n` exactly Haar autocorrelation and uses the **same fixed
   pointwise clipping** at every `n`, yet creates a moving nonlinear spike.
   A finite proper-product kernel realizes the first obstruction as a fixed
   clipping regression.

The stresses in this note are implication tests.  They are not completed
R-438 hierarchies from one off-diagonal graph cluster, not bad rows of one
mixing transformation, and not counterexamples to multiple mixing.  The
direct R-730 canonical-flat route and the R-738 P0/P1 pair-rematching route
remain separate.

---

## 1. The exact completed linear component

Let

```text
M=sqrt(3)||f||_4^2,
delta=M/(L tau).
```

R-445 (2.5)--(2.7) gives, for one fixed `L` with `delta<=1/2`,

```text
|a_d-1|<=delta,
a_-:=1-delta<=a_d<=1+delta=:A,
a_->=1/2.                                            (1.1)
```

The base cochannel `y=Cf` is in the full Hoeffding-top sector of the `s`
remote roles.  Indeed, integrating any missing remote role and using the
corresponding proper product marginal gives zero.  The rolewise completed
cell maps preserve this cancellation, so

```text
Pi_top Y_d=Y_d.                                      (1.2)
```

Define the orthogonal linear extraction

```text
L_d=a_dY_d.                                          (1.3)
```

Equations (0.1) and (1.1) imply

```text
sup_d |<W_d^hL_d,L_d>|
 <=A^2 |<V^hy,y>| ->0             as |h|->infinity. (1.4)
```

Thus there is no longer a spectral problem for the marked completed linear
direction itself.  This conclusion uses the completed intertwiner, not the
finite polynomial `P_d(V)y`.

There are two binding limitations.

* The estimate inherited from the normalized cell sum is only

  ```text
  ||Y_d||_infinity<=r^(d/2)||y||_infinity,            (1.5)
  ```

  and no registered result improves it uniformly.  Normalized independent
  sign sums, which satisfy the same `L2` normalization and uniform `L4`
  bound, have essential supremum `sqrt(r^d)`.  Therefore uniform
  `L-infinity` control cannot be inferred from the existing moment ledger.
* Orthogonal projection onto `span{Y_d}` is a Hilbert-space operation.  It
  supplies neither a bounded cell-local factorization nor the canonical-flat
  complete-injective address provenance required by R-730/R-733.

---

## 2. What can be extracted while retaining boundedness and full topness

Let

```text
T_d=Pi_top H_d.                                      (2.1)
```

The role-top projection commutes with `W_d`.  Since the centered clipping is
bounded by `2L`, conditional expectation is an `L-infinity` contraction and
`||Pi_top||_(infinity->infinity)<=2^s`,

```text
||T_d||_infinity<=2^(s+1)L.                          (2.2)
```

Using (1.2) and self-adjointness of `Pi_top`,

```text
<T_d,Y_d>=<H_d,Y_d>=a_d tau^2,
||T_d||_2>=a_- tau.                                  (2.3)
```

Thus the actual completed hierarchy already contains a uniformly bounded,
nonvanishing, full-role-top response.  Role-top typing, however, is not cell
degree, pair incidence, a complete-injective address restriction, or a
bounded projective dictionary.

There is also a bounded extraction built only from the marked linear
direction.  Let `q_K(t)=max(-K,min(t,K))` and put

```text
Q_(d,K)=Pi_top q_K(L_d).                              (2.4)
```

Put

```text
C_0=sqrt(3)||y||_4^2,
delta_K=A^2C_0/K.                                    (2.5)
```

R-438 gives `||Y_d||_4<=3^(1/4)||y||_4`.  Hence

```text
||L_d-q_K(L_d)||_2<=a_d^2C_0/K<=delta_K.             (2.6)
```

Consequently

```text
<Q_(d,K),Y_d>
 =<q_K(L_d),Y_d>
 >=a_d tau(tau-a_d C_0/K).                           (2.7)
```

For the one fixed choice

```text
K>=2AC_0/tau,                                        (2.8)
```

one has

```text
<Q_(d,K),Y_d> >=a_- tau^2/2,
||Q_(d,K)||_2>=a_-tau/2,
||Q_(d,K)||_infinity<=2^sK.                          (2.9)
```

This extraction has two further properties which retain actual response
provenance.

Because `Pi_top L_d=L_d` and `Pi_top` is an orthogonal contraction on `L2`,

```text
||Q_(d,K)-L_d||_2
 <=a_d^2C_0/K<=delta_K.                              (2.10)
```

Let `Z_d` be the actual full remote response before projection onto
`sigma(Y_d)`.  Then `Pi_top Z_d=Z_d`, `H_d=E(Z_d|Y_d)`, and
`||H_d||_2,||T_d||_2<=||Z_d||_2<=sigma`.  Hence

```text
<Z_d,T_d>=||H_d||_2^2>=a_d^2tau^2,                   (2.11)

<Z_d,Q_(d,K)>=<H_d,q_K(L_d)>,
<T_d,Q_(d,K)>=<T_d,q_K(L_d)>,                        (2.12)
```

and both pairings in (2.12) are at least

```text
a_d^2(tau^2-sigma C_0/K).                            (2.13)
```

Thus, if the fixed `K` also satisfies

```text
K>=max{2AC_0/tau, 2sigma C_0/tau^2},                 (2.14)
```

then (2.9) holds and

```text
<Z_d,Q_(d,K)>, <T_d,Q_(d,K)>
 >=a_-^2tau^2/2>=tau^2/8.                            (2.15)
```

Moreover, uniformly in `d,h`,

```text
|<W_d^hQ_(d,K),Q_(d,K)>-a_d^2<V^hy,y>|
 <=delta_K(2Atau+delta_K).                           (2.16)
```

For the normalized word-time Koopman averages from R-736, contraction and
(1.4) consequently give

```text
limsup_d ||mathcal A_d Q_(d,K)||_2<=delta_K.          (2.17)
```

The right side can be made arbitrarily small with one fixed bounded
extraction before sending `d` to infinity.  It need not be zero for any
fixed `K`.

Finally, for every `eta>0`, bounded finite top tensors are dense in the base
top sector.  Choose one `y^(eta)` with `||y-y^(eta)||_2<=eta`.  Isometry of
the completed common-word embedding gives

```text
||Q_(d,K)-a_dB_[d]y^(eta)||_2
 <=delta_K+A eta                                    (2.18)
```

uniformly in `d`.  Thus growing payload rank is not the essential remaining
defect for this extraction: it is close to one fixed finite-complexity
**common-word** diagonal.  That diagonal repeats one address across all
roles.  It is not a symmetric pure two-cell pair payload, the R-519
`pi_pair` flat, a `2R`-occurrence CI rectangle, or the exact `N^(-R)`
canonical-flat normalization required by R-730/R-733.

Equations (2.10)--(2.18) are a quantitative **approximate** spectral theorem,
but not an address-localization theorem.  Nonlinear scalar clipping is not
Koopman functional calculus, and `Pi_top` is not an address-rematching
operator.

---

## 3. The exact nonlinear residual ledger and the approximate bypass

Write

```text
R_d=T_d-a_dY_d,
<R_d,Y_d>=0.                                         (3.1)
```

For every integer `h`,

```text
<W_d^hT_d,T_d>
 =a_d^2<V^hy,y>
  +a_d<W_d^hY_d,R_d>
  +a_d<W_d^hR_d,Y_d>
  +<W_d^hR_d,R_d>.                                   (3.2)
```

The first term has a common tail by (0.1).  A clean cancellation-free
sufficient input is therefore

```text
lim_(H->infinity) sup_d sup_(|h|>H)
 [ |<W_d^hR_d,R_d>|
  +|<W_d^hY_d,R_d>|
  +|<W_d^hR_d,Y_d>| ]=0.                             (NR)
```

Under `(NR)`, the family `(T_d)` is uniformly Rajchman.  A stronger but
more structural sufficient hypothesis is an equivariant embedding into one
fixed mixing representation in which the embedded residuals are norm
precompact and the embedded `Y_d` are the same fixed vector.  R-736 then
gives `(NR)` by finite-net uniformity.

The literally minimal exact analytic target is the uniform tail of `T_d`
itself; `(NR)` is the weakest decomposition-level input here that controls
every unidentified term without assuming cancellation.  Positive overlap at
`h=0` controls none of the last three terms in (3.2).  On the other hand,
(2.16)--(2.17) show that exact control of `T_d` is stronger than necessary
for any later quantitative contradiction with a fixed positive margin: the
bounded physical test `Q_(d,K)` has an error which can be chosen first and
made arbitrarily small.

Even exact `(NR)` would close only the collective spectral-average gate.  The
direct endpoint still needs a physical pair-flat/CI lower frame with the
correct normalization, or the pair route needs P0 and P1.  Equations
(2.15)--(2.18) sharpen this boundary: the missing lemma must convert the
positive actual-response pairing with a common-word test into the R-730
canonical pair-flat arm, or implement P0+P1.  Another role-top or abstract
compactness lemma does not change the address partition.

---

## 4. Fixed-representation perfect-secret stress

This section proves that the data before `(NR)` do not imply it.

### 4.1 A bounded full-top Rajchman generator

On the product of `s>=2` two-sided Bernoulli sign shifts, write the role
coordinates as `R_(j,n)` and put

```text
S_n=product_(j=1)^s R_(j,n).                          (4.1)
```

The process `(S_n)_(n in Z)` is iid fair.  It is independent of every proper
coalition of complete role processes: a missing fair role randomizes every
parity coordinate.  Hence every centered function of the full parity process
is in the remote full Hoeffding-top sector.

Fix an enumeration `e:N_{>=1}->Z` and define

```text
c_(e(k))=sqrt(8) 3^(-k),
Y=sum_(n in Z)c_nS_n.                                 (4.2)
```

Then

```text
EY=0,
||Y||_2=1,
||Y||_infinity<=sqrt(2).                              (4.3)
```

The map from the parity sequence to `Y` is injective.  At the first differing
digit `k`, the leading difference has magnitude `2sqrt(8)3^(-k)`, while the
largest possible tail difference is only `sqrt(8)3^(-k)`.  Compactness then
makes the inverse on the image Borel.  Therefore

```text
sigma(Y)=sigma(S_n:n in Z).                           (4.4)
```

The autocorrelation is

```text
gamma_Y(h)=<U^hY,Y>=sum_n c_(n-h)c_n.                 (4.5)
```

Since `c` belongs to `ell^1(Z)` and `ell^2(Z)`, this convolution tends to
zero.  Thus `Y` is a bounded full-top generator with Rajchman spectrum in one
fixed mixing representation.

### 4.2 Bounded functions with a moving spike

Choose integers `h_d->infinity`, put

```text
ell_d=2h_d^4+1,
B_(d,1)={1,...,ell_d},
B_(d,2)={3ell_d+1,...,4ell_d},                        (4.6)
```

and for an odd-cardinality block `B` write

```text
m_B=sign(sum_(n in B)S_n).
```

Define

```text
F_d=m_(B_(d,1))m_(B_(d,2)).                          (4.7)
```

The two majority signs are independent, centered signs.  Thus `F_d` is a
centered unit sign.  It is orthogonal to the entire first Rademacher chaos:
if `S_n` lies in one block, the other centered majority factor has mean zero,
and if it lies outside both blocks independence gives zero.  The same holds
for every shift of `F_d`.

Let

```text
kappa_(ell,h)=E[m_{1,...,ell}m_{1+h,...,ell+h}].      (4.8)
```

If the two majorities disagree, the sum on their `ell-h` shared signs has
absolute value at most `h`.  The maximal atom of a length-`m` Rademacher sum
is `O(m^(-1/2))`, so

```text
1-kappa_(ell,h)
 <=2 P(|sum_(1)^(ell-h) S_n|<=h)
 =O(h/sqrt(ell-h)).                                  (4.9)
```

The two enlarged block pairs remain disjoint.  Therefore

```text
<U^(h_d)F_d,F_d>=kappa_(ell_d,h_d)^2 ->1.             (4.10)
```

For any fixed `b>0`, put

```text
H_d=Y+bF_d.                                          (4.11)
```

By (4.4), `H_d=g_d(Y)` for a Borel function `g_d`.  It is centered,
full-top and uniformly bounded, and first-chaos orthogonality gives

```text
<H_d,Y>=1,
<U^(h_d)H_d,H_d>
 =gamma_Y(h_d)+b^2 kappa_(ell_d,h_d)^2 ->b^2.         (4.12)
```

This proves (0.2).  Notice that the stress uses the same action, the same
scalar `Y`, and the same linear spectrum at every depth.  The only moving
object is the Borel response `g_d`, exactly the freedom not controlled for
the completed R-445 regression.

---

## 5. Fixed clipping can create a moving spike from exact Haar inputs

The previous stress lets `g_d` move.  The following finite-alphabet
construction fixes the scalar nonlinearity and gives every input vector the
same exact spectral measure.

### 5.1 The `Z/3` matrix ledger

Let the complete remote role paths be

```text
R_(j,t) in Z/3,       1<=j<=s, t in Z,
```

all iid Haar, and put

```text
A_t=sum_(j=1)^s R_(j,t) mod 3.                       (5.1)
```

The entire `A`-path is iid Haar and is independent of every proper coalition
of complete role paths.  Consequently every centered function of that path
is full role-top.

For `n>=1`, with rows indexed by the current value and columns by the past
value, let

```text
M=[[-4,-4,-4],
   [ 0, 0, 1],
   [ 4, 4, 3]],

Y_n=M(A_0,A_(-n)).                                   (5.2)
```

The row and column means are

```text
r_M=(-4,1/3,11/3),
c_M=(0,0,0).                                         (5.3)
```

Direct averaging gives

```text
E Y_n=0,
E Y_n^2=10.                                          (5.4)
```

If `h` is not in `{0,n,-n}`, the coordinate pairs defining `Y_n` and
`U^hY_n` are disjoint and the covariance is zero.  At `h=n`, conditioning
on the shared coordinate `A_0` gives

```text
<U^nY_n,Y_n>=(1/3)sum_(v in Z/3)r_M(v)c_M(v)=0,       (5.5)
```

and the same argument applies at `-n`.  Therefore

```text
sigma_(Y_n)=10 m_Haar                                (5.6)
```

for every `n`, with no merely asymptotic statement.

Now apply the same pointwise clipping at every `n`.  Its value matrix and
centered value matrix are

```text
C=clip_1(M)
 =[[-1,-1,-1],
   [ 0, 0, 1],
   [ 1, 1, 1]],

Q=C-1/9
 =[[-10/9,-10/9,-10/9],
   [ -1/9, -1/9,  8/9],
   [  8/9,  8/9,  8/9]].                             (5.7)
```

Its row and column means are

```text
r_Q=(-10/9,2/9,8/9),
c_Q=(-1/9,-1/9,2/9).                                 (5.8)
```

Writing `Q_n=Q(A_0,A_(-n))`, exact averaging gives

```text
E Q_n^2=62/81,
<Q_n,Y_n>=8/3,
<U^(+/-n)Q_n,Q_n>
 =(1/3)sum_v r_Q(v)c_Q(v)=8/81,                      (5.9)
```

and its covariance is zero at every other nonzero lag.  In particular,

```text
H_n=(15/4)Q_n                                       (5.10)
```

is centered, full role-top, satisfies

```text
||H_n||_infinity<=25/6,
<H_n,Y_n>=10=||Y_n||_2^2,
||H_n||_2^2=775/72,
<U^(+/-n)H_n,H_n>=25/18.                             (5.11)
```

Thus the linear projection coefficient is exactly one, yet a fixed bounded
pointwise nonlinearity creates a uniform moving spike from a family whose
linear spectral measures are all exactly Haar.

### 5.2 Fixed scalar and fixed nonlinearity under depth-varying actions

The construction can be put even closer to the abstract completed-spectrum
ledger.  Fix

```text
Y=M(A_0,A_(-1)),
Q=clip_1(Y)-1/9,
H=(15/4)Q.                                           (5.12)
```

For each `n`, choose a coordinate bijection `pi_n:Z->Z` with
`pi_n(0)=0`, `pi_n(-1)=-n`, and let `J_n` simultaneously relabel every role
path by `pi_n`.  With the convention `J_nY=Y_n`, put

```text
W_n=J_n^(-1) U J_n.                                  (5.13)
```

Every `W_n` is a mixing Koopman action conjugate to the Bernoulli shift,
`J_n` commutes with all proper-role conditional expectations, and

```text
sigma_Y^(W_n)=10m_Haar,
<W_n^nQ,Q>=8/81,
<W_n^nH,H>=25/18.                                   (5.14)
```

If `(V,y_0)` is any fixed cyclic Lebesgue representation with
`||y_0||_2^2=10`, then

```text
I_n(V^k y_0)=W_n^kY                                 (5.15)
```

extends by (5.14) to an isometric intertwiner satisfying

```text
W_nI_n=I_nV,
I_ny_0=Y.                                           (5.16)
```

Hence the bare corrected R-741 data—an exact isometric intertwiner, a fixed
linear spectrum, a fixed bounded full-top scalar, and even a fixed clipping
function—do not imply a uniform nonlinear tail.  The maps `I_n` are abstract
cyclic intertwiners, not the canonical completed cell maps `B_[d]`; the
actions do not come from one marked off-diagonal graph hierarchy.  This is a
spectral-typing stress, not a dynamical counterexample.

---

## 6. A finite proper-product clipping realization

The preceding spectral stress can also be realized as a bounded nonlinear
regression in a finite proper-product kernel.  This strengthens its role as
an implication test but does not give graph origin.

Let a target variable `W` be uniform on `{-3,-1,1,3}`, put `f(W)=W`, and
let

```text
q(W)=q_2(f(W)) in {-2,-1,1,2}.
```

Define

```text
a(W)=f(W)/5,
v(W)=q(W)-(7/10)f(W),
b_0(W)=20v(W).                                       (6.1)
```

Direct calculation gives

```text
Ea=Eb_0=0,
E[fa]=1,       E[fb_0]=0,
E[qa]=7/10,    E[qb_0]=1.                            (6.2)
```

On the product of this target and the `s` remote Bernoulli role spaces, use
the density

```text
D_d=1+epsilon[a(W)Y+b b_0(W)F_d],                    (6.3)
```

where `epsilon>0` is fixed small enough that `D_d>=0` for every `d`.
Integrating the target kills both perturbations.  Integrating any missing
remote role also kills them because `Y` and `F_d` are full-top.  Hence every
proper role marginal is product.  Equations (6.2) give

```text
C_df=epsilon Y,
C_dq=epsilon[(7/10)Y+bF_d].                          (6.4)
```

Because `F_d` is measurable with respect to `Y`, conditioning the clipped
response on `C_df` changes nothing.  Its coefficient along `C_df` is exactly
`7/10`, while its moving correlation has limit `epsilon^2b^2`.

The kernels `(D_d)` vary with `d`; they are not levels of one completed
hierarchy, invariant graph self-joinings, or a one-`T` counterexample.  They
show exactly that proper marginals, positivity, a nonzero cochannel, fixed
clipping, full-top typing and positive linear response still do not imply a
uniform nonlinear spectral tail without completed origin information.

---

## 7. Interface with the two terminal routes

The audited ledger after R-745 is

```text
completed Y_d=B_[d]y has sigma_(Y_d)=sigma_y;                  PROVED
positive-coefficient uniformly Rajchman L2 component a_dY_d;  PROVED
bounded nonzero full-top completed component Pi_top H_d;       PROVED
bounded nonzero full-top extraction Pi_top q_K(a_dY_d);        PROVED
positive pairing of Q_(d,K) with the actual response;          PROVED
arbitrarily small uniform spectral/word-average defect of Q;   PROVED

positive overlap -> exact uniform nonlinear spectral tail;    FALSE abstractly
fixed clipping + fixed linear spectrum -> nonlinear tail;      FALSE abstractly
completed graph origin -> residual condition (NR);             OPEN
positive common-word pairing -> pair-flat/CI compiler;          OPEN
full-top boundedness -> pair-flat/CI address complexity;        NOT PROVED
origin -> R742 matched reverse-polynomial structured class;     OPEN
origin -> R730 canonical-flat lower frame OA;                   OPEN
origin -> R738 P0 and chronology -> P1;                         OPEN
```

R-741's finite-prelimit Riesz family and R-743's stationary noisy-parity
family remain correctly typed stresses only.  R-742 proves decay for its
matched reverse-polynomial bounded-density class, but no arrow places
`T_d` in that class.  On the pair route, neither the positive coefficient in
(2.3), the response pairing (2.15), nor `(NR)` splits a protected pair or
pays the `sqrt(M)` normalization cost.  The sharp next input is a genuine
completed-origin compiler from that positive common-word pairing to R-730
(4.9), or the P0+P1 alternative.  No full proof and no counterexample is
claimed.
