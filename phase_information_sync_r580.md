# R-580 — Phase information, synchronized shifts, and the independent-label wall

## 0. Outcome

This branch combines the invariant root phase of R-575 with the all-cut
information identity of R-577.  It finds a stronger scalar obstruction and a
licensed limit-side alignment with internal support differences, but it does
not obtain the same-stage identity needed for order descent.

Let `r=s+1`, let

```text
P_m=1+Q_m=sum_(i=0)^s u^(a_i(m)),   a_0(m)=0,          (0.1)
```

have fixed weight `r` and pairwise escaping support, and let

```text
gamma_m=(Id,Phi_(Q_m))_*nu -> gamma                 (0.2)
```

along a homogeneous least-order row of one stationary fair-sign source.
Write

```text
N(x,y)=x_0y_0,
G=E_gamma(N|I_gamma),
rho=EG,
beta=Var(G).                                             (0.3)
```

The exact conclusions are as follows.

1. In the lifted `r`-role joining, `I_gamma` is independent of every proper
   collection of complete role processes.  Conditional on `I_gamma`, the
   one-time role law is therefore

   ```text
   P(X_0=e_0,...,X_s=e_s | I_gamma)
      =2^(-r)[1+G product_i e_i].                       (0.4)
   ```

   If

   ```text
   Delta(t)=1/2[(1+t)log(1+t)+(1-t)log(1-t)],           (0.5)
   ```

   then every all-cut conditional mutual information equals `E Delta(G)`,
   while the unconditioned value is `Delta(rho)`.  The phase information is

   ```text
   I(I_gamma;X_[r])=I(I_gamma;N)
      =E Delta(G)-Delta(rho)>=beta/2.                   (0.6)
   ```

   Thus a soft phase has a dimension-free information footprint, but the
   footprint remains pure top order at every cut.

2. The phase variable `G` is measurable from the root process alone: it is
   the `L2` limit of the root Fejer averages.  A threshold phase bit `B` may
   be chosen with

   ```text
   |Cov(B,N)|>=beta/2.                                  (0.7)
   ```

   Hence a one-bit root detector already carries quantitative phase
   information.  Finite root-window decoders exist, and every role has a
   positive **block** influence on any accurate decoder.  Nevertheless the
   formal Walsh expansion of every root-window decoder consists only of
   complete-role characters

   ```text
   chi_A(N)=product_(i=0)^s chi_A(X_i).                 (0.8)
   ```

   Influences select another complete row, not a proper face.  Majority
   decoders can spread their coordinate influences to zero.

3. Fejer syndeticity does align a good **limit** shift near every internal
   difference.  For a fixed pair of support roles, after a subsequence there
   is one bounded integer `e` such that

   ```text
   Cov_gamma(N,N o D^(a_i(m)-a_j(m)+e))>=beta/2        (0.9)
   ```

   for all retained `m`.  But the licensed source statement is the
   two-index limit

   ```text
   (0.9)=lim_(n->infinity)
     [nu_hat((1+u^(a_i(m)-a_j(m)+e))P_n)-rho_n^2],     (0.10)
   ```

   with `m` fixed before `n`.  It does not give the diagonal coefficient
   with `P_m`.  Even if that diagonal transfer were granted, `e=0` leaves
   weight generically `2r-2`, and `e!=0` leaves `2r` sites with one bounded
   pair, i.e. `2r-1` macroscopic blocks.  Neither is below order `r`.

4. Disintegrating over the phase reveals a potentially decisive fixed point.
   In an independently labelled convolution of `s` copies of `gamma`, the
   conditional root parameter is

   ```text
   H_ind=product_(j=1)^s G_j,       G_j iid copies of G.       (0.11)
   ```

   In a shared-label relative product the corresponding parameter is
   `H_sh=G^s`.  If a one-source cellular theorem identified the next phase
   with the original phase and with the independent convolution, it would
   give

   ```text
   G =_law product_(j=1)^s G_j.                              (0.12)
   ```

   For nonzero `EG`, even the second-moment consequence of (0.12) forces
   `|G|=1` almost surely.  Equality in conditional expectation then makes
   the literal root `N` invariant, contradicting R-575's hard-root exclusion.
   This would be an actual order descent.

5. No scalar phase equality needed in step 4 is licensed.  The fixed-first
   cellular rectangle creates independent copies before the invariant phase
   appears and converges to `gamma^(*s)`.  The reverse moving cellular map
   acts on one limiting sample and retains a shared component label, but its
   limit is precisely the unproved moving-map interchange.  Invariant
   projections and Jensen functionals are not weakly continuous.  At every
   finite graph stage the source graph is mixing and has trivial invariant
   sigma-algebra, although the weak graph limit may have `beta>0`.

The R-575 majority-multiplexer graph makes this failure quantitative while
using one fixed Bernoulli source for every stage.  Its limit has
`G in {0,1}` with equal probabilities and `beta=1/4`, yet at the masking
distance `R_m` and every bounded perturbation `e`, the same-stage root
covariance is

```text
(1/4) binom(2m,m)/2^(2m) ->0,                          (0.13)
```

whereas every fixed-shift limiting covariance is `1/4`.  The example lacks
only the homogeneous fixed-weight parity form.  Conversely, the primitive
noisy recurrence has that parity form for one prescribed shape and keeps
all all-cut CMI, but its root syndromes are iid and `beta=0`; it refutes any
attempt to manufacture phase synchronization from one row's CMI alone.

The surviving proof target is now very narrow: prove, from one fixed source
and the homogeneous fixed-weight parity maps, either the diagonal transfer
in (0.10) with enough exact cancellations to reach weight below `r`, or the
phase-law fixed point (0.12), or merely its second-moment identity.  Each is
strictly stronger than the available ordered limits.  No such theorem is
proved here.

All logarithms are natural.

---

## 1. Lifted graph setup and proper-role independence

Let `K={-1,1}^Z`, with shift `S`, and let `nu` be a stationary fair-sign
process which mixes through order `s=r-1`.  Normalize the support of `P_m`
as in (0.1) and assume

```text
min_i |a_i(m)| -> infinity                  (i>0),
min_(i!=j)|a_i(m)-a_j(m)| -> infinity,
rho_m=nu_hat(P_m)->rho>0.                              (1.1)
```

The Fourier-square normal form additionally permits

```text
nu_hat(R)>=0                   for every finite Laurent R.    (1.2)
```

Pass to a subsequence on which the complete row processes converge:

```text
Lambda_m=Law((S^(a_i(m))X)_(i=0)^s) ->Lambda.          (1.3)
```

Every proper process marginal of `Lambda` is the corresponding product
`nu^J`.  Define

```text
pi(x_0,...,x_s)=(x_0, product_(i=1)^s x_i).            (1.4)
```

Then `pi_*Lambda=gamma`, the graph limit in (0.2), and

```text
Z_t:=product_(i=0)^s (x_i)_t=N o D^t                  (1.5)
```

is its root process.

### Lemma 1.1 (an invariant phase is independent of every proper row)

Let `I` be any invariant sigma-algebra of `Lambda` which is measurable
through `gamma`; in particular take the pullback of `I_gamma`.  For every
proper `J subsetneq {0,...,s}`,

```text
Law((x_j)_(j in J) | I)=nu^J                         (1.6)
```

almost surely.

#### Proof

Let `H` be bounded and `I`-measurable.  The conditional expectation

```text
E(H | (x_j)_(j in J))                                  (1.7)
```

is invariant under the product shift on the `J` rows.  Its marginal system
is the product of `|J|` copies of the mixing process `nu`, hence is mixing
and ergodic.  The conditional expectation is constant and equals `EH`.
Thus `I` and the proper row collection are independent.  Testing against
all bounded `H` and all proper-row cylinders proves (1.6).  QED.

This statement concerns complete process rows, not only their time-zero
symbols.  The invariant phase is a perfect full-coalition secret.

---

## 2. Conditional top parameter and all-cut phase information

Put

```text
G=E(Z_0|I),       rho=EG,       beta=E(G-rho)^2.        (2.1)
```

### Lemma 2.1 (conditional pure-parity law)

For every `epsilon=(epsilon_0,...,epsilon_s) in {-1,1}^r`,

```text
P((x_i)_0=epsilon_i, i<=s | I)
 =2^(-r)[1+G product_i epsilon_i].                     (2.2)
```

#### Proof

The Walsh coefficient of a nonempty proper set of time-zero roles,
conditioned on `I`, is zero by Lemma 1.1 and fairness.  The empty coefficient
is one, and the complete coefficient is `G` by definition.  Fourier
inversion on the binary cube gives (2.2).  QED.

In particular, conditioned on the parity sign `Z_0`, the point within the
corresponding parity class is uniform and independent of `I`.  Thus

```text
I(I;(x_0)_0,...,(x_s)_0)=I(I;Z_0).                    (2.3)
```

### Lemma 2.2 (all-cut CMI and the Jensen gain)

Define `Delta` by (0.5), continuously at `t=+/-1`.  If `A,B,C` partition
the roles and `A,B` are nonempty, then

```text
I(X_A;X_B | X_C)=Delta(rho),                           (2.4)
I(X_A;X_B | X_C,I)=E Delta(G).                        (2.5)
```

Moreover,

```text
I(I;X_[r])=E Delta(G)-Delta(rho)>=beta/2.              (2.6)
```

#### Proof

For a pure-parity law with parameter `t`, every proper marginal is fair
product and its total correlation, across any cut and after conditioning on
the remaining roles, is

```text
r log2-[(r-1)log2+h_2((1+t)/2)]
 =Delta(t).                                             (2.7)
```

Apply this first to the unconditional parameter `rho` and then fiberwise to
(2.2).  Equation (2.3) or the entropy difference gives the equality in
(2.6).  Finally

```text
Delta''(t)=1/(1-t^2)>=1                                 (2.8)
```

on `(-1,1)`.  The one-strong convexity inequality

```text
Delta(t)>=Delta(rho)+Delta'(rho)(t-rho)+(t-rho)^2/2    (2.9)
```

and expectation prove the lower bound.  Endpoint cases follow by monotone
approximation.  QED.

The excess in (2.6) is the same at every ordered cut.  It is not a sum of
adjacent pair informations: every proper role set, even as a complete
process, has zero information about `I`.

### Lemma 2.3 (a binary phase threshold seen by one root bit)

If `beta>0`, there is `t in (-1,1)` such that the invariant bit

```text
B=1_{G>t}                                                (2.10)
```

satisfies

```text
|Cov(B,Z_k)|=|Cov(B,Z_0)|>=beta/2          for every k. (2.11)
```

#### Proof

Conditional expectation gives

```text
Cov(G,Z_0)=E(GZ_0)-rho^2=EG^2-rho^2=beta.              (2.12)
```

The layer-cake identity on `[-1,1]` gives

```text
G=-1+integral_(-1)^1 1_{G>t} dt.                       (2.13)
```

Taking covariance with `Z_0`, the integral of
`Cov(1_{G>t},Z_0)` is `beta`; an interval of length two therefore contains a
threshold with absolute covariance at least `beta/2`.  Since `B` is
invariant and `Z_k=Z_0 o D^k`, the covariance is independent of `k`.  QED.

This is a bounded detector in the information sense.  It does not put the
invariant bit inside the finite-stage source sigma-algebra.

### 2.1 The phase is a root-process invariant

The mean ergodic theorem gives

```text
A_L Z:=L^(-1)sum_(k=0)^(L-1)Z_k ->G in L2(gamma).      (2.14)
```

Hence `G`, and therefore every threshold in Lemma 2.3 up to null level sets,
is measurable in the invariant sigma-algebra of the root process alone.  It
is common to every choice of anchor/complement role cut.  This is stronger
than merely knowing that each rerooted pair joining has some invariant
phase.

The choice order remains

```text
first choose L in the limiting root process,
then pull the fixed L-window back through gamma_m.       (2.15)
```

Nothing permits `L=L_m` to dominate the moving diameter of `P_m` while
retaining the nonzero norm in (2.14).

---

## 3. Bounded decoders and influence do not lower the role order

### 3.1 Exact Walsh form of a root-window decoder

Let `K subset Z` be finite and let `F:{-1,1}^K ->R`.  Its formal Walsh
expansion is

```text
F(z_K)=sum_(A subset K) Fhat(A) product_(k in A)z_k.   (3.1)
```

In the lifted row,

```text
product_(k in A)Z_k
 =product_(i=0)^s chi_A(x_i).                          (3.2)
```

At graph stage `m`, the same term pulls back to the one-source character

```text
chi_(A P_m)(X).                                        (3.3)
```

If `gap(supp(P_m))>diam(A)`, the polynomial `A P_m` consists of `r`
separated translates of the one fixed block `A`.  Every nonconstant Walsh
term therefore uses **all `r` roles**.  Selecting a large coefficient or a
large derivative does not expose a proper-role statistic.

This remains true for a Boolean decoder of a threshold phase bit.  Cylinder
martingales and (2.14) give such decoders with error tending to zero, but
their window and Walsh complexity may grow without a bound determined by
`r` and `beta`.

### Lemma 3.1 (every role has block influence)

Let `B` be a nonconstant invariant bit, let
`v=Var(B)>0`, and let `F` be any square-integrable full-row statistic with

```text
||F-B||_2<=epsilon.                                     (3.4)
```

For each role `i`, writing `X_(-i)` for all other complete role processes,

```text
||F-E(F|X_(-i))||_2>=sqrt(v)-epsilon.                  (3.5)
```

#### Proof

Put `b=B-EB`.  Lemma 1.1 gives `E(b|X_(-i))=0`.  Therefore

```text
E[bF]=E[b(F-E(F|X_(-i)))].                             (3.6)
```

On the other hand,

```text
E[bF]=E[bB]+E[b(F-B)]
      >=v-sqrt(v)epsilon.                              (3.7)
```

Cauchy--Schwarz in (3.6) gives (3.5).  QED.

This is a quantitative full-coalition influence statement.  It is influence
of an entire moving role block.  No product resampling of individual time
coordinates is licensed for a general stationary role process, and (3.5)
does not provide a bounded physical coordinate.

### 3.2 Why standard Boolean influence is insufficient even formally

For a Boolean function under the uniform product cube,

```text
Inf_k(F)=sum_(A contains k) Fhat(A)^2.                  (3.8)
```

A derivative or influential-coordinate selection retains only terms in
(3.2) with `k in A`; every such term is still complete in the role index.
KKL, hypercontractivity, and Friedgut junta theorems would additionally
require a product/noise structure for the root coordinates which has not
been proved.  Even in the product cube, majority on `2L+1` bits has

```text
max_k Inf_k(Maj_(2L+1))=binom(2L,L)/2^(2L)
  asymptotic to 1/sqrt(pi L).                           (3.9)
```

Thus a phase decoder may be diffuse over a growing time window.  Influence
does not choose a same-stage internal difference of `P_m`.

---

## 4. Fejer syndeticity near internal differences

Put

```text
c(k)=Cov_gamma(Z_0,Z_k).                               (4.1)
```

The uniform Fejer argument of R-575 says

```text
lim_(L->infinity) sup_(a in Z)
 |L^(-1)sum_(j=0)^(L-1)c(a+j)-beta|=0.                (4.2)
```

### Lemma 4.1 (limit-side bounded-error alignment)

Assume `beta>0`.  There is `L_0<infinity` such that, for every integer `d`,
some `e in {0,...,L_0-1}` obeys

```text
c(d+e)>=beta/2.                                        (4.3)
```

Fix a pair of role indices `p!=q` and put

```text
d_m=a_p(m)-a_q(m).                                     (4.4)
```

After a subsequence, one fixed `e in {0,...,L_0-1}` satisfies

```text
c(d_m+e)>=beta/2                                       (4.5)
```

for every retained `m`.

#### Proof

Choose `L_0` so that every interval average in (4.2) is at least `beta/2`.
One term in the interval is at least its average, proving (4.3).  Apply this
to every `d_m`, then use the finite pigeonhole principle on the errors `e`.
QED.

This is a genuine synchronization statement in the limiting root process.
Its pullback quantifiers are the obstruction.

### Proposition 4.2 (the exact two-index source statement)

For fixed `m`, regard `k_m=d_m+e` as one fixed integer.  Graph convergence
gives

```text
c(k_m)=lim_(n->infinity)
 [nu_hat((1+u^k_m)P_n)-rho_n^2].                       (4.6)
```

Therefore one can choose `n_m` sufficiently late that

```text
nu_hat((1+u^k_m)P_(n_m))-rho_(n_m)^2>=beta/3.          (4.7)
```

But `k_m` is near an internal difference of `P_m`, not of `P_(n_m)`.
Neither (4.6) nor (4.7) implies

```text
nu_hat((1+u^k_m)P_m)-rho_m^2>=beta/3.                  (4.8)
```

#### Proof

For every fixed `k`, the root two-time cylinder is a fixed test on `gamma`,
so (0.2) gives

```text
E_gamma Z_0Z_k
 =lim_n nu_hat((1+u^k)P_n).                            (4.9)
```

Use this with the integer `k=k_m` only after `m` has been fixed.  Equation
(4.7) is an ordinary diagonal choice of `n_m` after that fixed test.  Taking
`n=m` would reverse the choice order.  QED.

Superlacunary support differences can ensure that no internal difference of
`P_(n_m)` lies within any bounded distance of `k_m`.  Thus the two-index
statement contains no hidden cancellation.

### 4.1 What diagonal cancellation would and would not buy

Let `d=a_p-a_q`.  Over `F_2`,

```text
(1+u^d)P_m=P_m+u^dP_m.                                (4.10)
```

The original monomial `u^(a_p)` and the shifted monomial
`u^(d+a_q)` cancel.  In generic position this leaves `2r-2` monomials.  If
the good shift is `d+e` with fixed nonzero `e`, no exact cancellation occurs;
instead `u^(a_p)` and `u^(a_p+e)` form one fixed-diameter pair while every
other site separates.  There are `2r` physical sites and `2r-1`
macroscopic block roles.

For every `r>=3`,

```text
2r-2>=r,       2r-1>r.                                (4.11)
```

Thus even the unproved diagonal transfer (4.8) is not by itself an order
descent.  One would need a bounded sequence of exact cancellations or a
new factorization turning the residual character into fewer than `r` fixed
macroscopic observables.  Fejer syndeticity supplies neither.

---

## 5. Independent-label convolution versus a shared phase

This section records the scalar fixed-point route and the precise reason it
is not yet licensed.

### 5.1 Two abstract phase products

The one-time pair `(x_0,y_0)` under `gamma`, conditioned on `I_gamma`, has
fair marginals and correlation `G`:

```text
P(x_0=a,y_0=b | I_gamma)=1/4(1+Gab).                   (5.1)
```

Take `s` independent labelled copies, with iid parameters
`G_1,...,G_s`, and multiply both coordinates.  Conditional on the labels,
the output pair is again fair with root parameter

```text
H_ind=product_(j=1)^s G_j.                              (5.2)
```

Its mean and labelled phase-information functional are

```text
E H_ind=rho^s,
J_ind=E Delta(H_ind)-Delta(rho^s)
 >=1/2[(E G^2)^s-rho^(2s)].                            (5.3)
```

The inequality is Lemma 2.2 applied to `H_ind`.

There is a different abstract construction: condition `s` independent
copies on one shared value of `I_gamma`, then multiply.  Its one-time root
parameter is

```text
H_sh=G^s.                                               (5.4)
```

Equations (5.2) and (5.4) are generally different.  They agree for a
constant `G`, and their magnitudes agree when `|G|` is constant, but neither
construction is automatically the physical reverse cellular limit.

### Proposition 5.1 (the decisive distributional fixed point)

Let `s>=2`, let `G in [-1,1]`, and let `G_1,...,G_s` be iid copies.  If

```text
G =_law product_(j=1)^s G_j                             (5.5)
```

and `EG!=0`, then `|G|=1` almost surely.  If additionally `EG>0`, equality
of the means gives `EG=1`, so `G=1` almost surely.

#### Proof

Let `a=EG^2`.  Equation (5.5) gives

```text
a=a^s.                                                  (5.6)
```

The nonzero mean implies `a>0`, so `a=1`.  Since `|G|<=1`, this means
`|G|=1` almost surely.  Also

```text
EG=(EG)^s.                                              (5.7)
```

For a positive mean and `s>=2`, the nonzero solutions in `[0,1]` reduce to
one.  QED.

Even the scalar identity

```text
EG^2=(EG^2)^s                                           (5.8)
```

would be enough for the hard endpoint.  Since `G=E(N|I_gamma)` and `N` is
a unit sign, `||G||_2=1=||N||_2` makes conditional-expectation contraction
an equality and hence `N=G` is invariant.  R-575 excludes this literal hard
root under the proper-row hypotheses.  Therefore a licensed derivation of
(5.5), or merely (5.8), would complete this phase branch by contradiction.

### 5.2 What the fixed-first cellular rectangle actually says

For fixed `m`, order-`s` mixing of the one fixed graph factor gives

```text
(Phi_(Q_n) x Phi_(Q_n))_*gamma_m ->gamma_m^(*s)
                                          (n->infinity).      (5.9)
```

Only afterward may `m->infinity`, giving `gamma^(*s)`.  This is the
independent-copy construction at the level of measures.  At every finite
stage `gamma_m` is isomorphic to the mixing source and has trivial invariant
sigma-algebra.  Its root invariant projection is the constant `rho_m`; it
does not carry an approximation to the later random variable `G`.

The reverse order first forms `gamma`, disintegrates it over a nontrivial
phase, and then asks for the moving pushforwards

```text
(Phi_(Q_n) x Phi_(Q_n))_*gamma.                         (5.10)
```

All `s` shifted factors in (5.10) come from one sample and therefore share
its invariant label.  But neither relative order-`s` mixing inside the
components nor convergence of (5.10) is known.  On characters, convergence
to the independent convolution is exactly the unproved interchange

```text
gamma_hat(PQ_n,RQ_n) ->gamma_hat(P,R)^s.                (5.11)
```

The common cellular output at finite two-scale rectangles does not identify
the first coordinates and does not prove (5.11).

Even granting weak convergence of (5.10) would not automatically identify
ergodic-component labels or conditional expectations: invariant
disintegration is not continuous under weak convergence.  The only
continuous one-time scalar is the unconditional root mean, which the
independent convolution changes from `rho` to `rho^s`.  The Jensen functional

```text
J(g)=E Delta(g)-Delta(Eg)                              (5.12)
```

depends on the invariant projection and is not a fixed-cylinder statistic.
No licensed equality of `J(G)`, `J(H_ind)`, or their second moments follows
from (5.9).

Equality of Jensen functionals alone would in any event be weaker than
(5.8): a constant soft `G=rho in (0,1)` gives zero Jensen gap before and
after every convolution.  The useful scalar is the invariant second moment,
and that is exactly the discontinuous quantity.

### 5.3 Explicit noncommutation of the invariant projection

Let

```text
c_m(k)=Cov_(gamma_m)(N,N o D^k),
c(k)=Cov_gamma(N,N o D^k).                              (5.13)
```

For every fixed `m`, mixing gives

```text
lim_(L->infinity)L^(-1)sum_(k<L)c_m(k)=0.              (5.14)
```

For the graph limit with `beta>0`, fixed-window convergence followed by the
mean ergodic theorem gives

```text
lim_(L->infinity) lim_(m->infinity)
 L^(-1)sum_(k<L)c_m(k)=beta.                            (5.15)
```

Thus

```text
lim_m lim_L average c_m =0,
lim_L lim_m average c_m =beta.                          (5.16)
```

The phase is created at precisely the forbidden exchange of limits.  Any
derivation of (5.8) which disintegrates first and then invokes the
fixed-first rectangle silently makes the same exchange.

---

## 6. One-source majority-multiplexer stress

Let one fair iid source `X=(X_t)` be used for every stage.  Choose
`R_m/m->infinity`, put

```text
M_(m,t)=sign(sum_(j=-m)^m X_(t+j)),                    (6.1)
Y_t^(m)=X_t                    if M_(m,t)=+1,
Y_t^(m)=X_t X_(t+R_m)         if M_(m,t)=-1,            (6.2)
Z_t^(m)=X_tY_t^(m).                                    (6.3)
```

Every graph law is isomorphic to this one Bernoulli source and hence mixing.
The graph laws converge to

```text
gamma_soft=(1/2)Delta_Id+(1/2)(nu tensor nu).           (6.4)
```

In the limit,

```text
G=1 on Delta_Id,       G=0 on nu tensor nu,
rho=1/2,               beta=1/4.                       (6.5)
```

Independent convolution labels have

```text
P(H_ind=1)=2^(-s),                                     (6.6)
```

while a shared label has `H_sh=G` and probability `1/2` of being one.  This
is an exact model of the independent-label/shared-label mismatch.

### Proposition 6.1 (same-stage failure at the masking distance)

Fix a bounded integer `e`.  For all large `m` with `|e|<=m` and
`R_m>2m+|e|`,

```text
Cov(Z_0^(m),Z_(R_m+e)^(m))
 =1/4 * binom(2m,m)/2^(2m) ->0.                        (6.7)
```

#### Proof

The majority windows at zero and `R_m+e` are disjoint.  Let
`B=X_(R_m)`, which is the coordinate at offset `-e` in the second majority
window, and let `C=X_(2R_m+e)`, independent of both windows.  Averaging first
over the fair first majority sign gives

```text
E(Z_0^(m) | B)=(1+B)/2.                                (6.8)
```

Averaging the second root over `C` gives

```text
E(Z_(R_m+e)^(m) | M_(m,R_m+e))
  =(1+M_(m,R_m+e))/2.                                  (6.9)
```

Therefore

```text
E Z_0^(m)Z_(R_m+e)^(m)
 =1/4[1+E(B M_(m,R_m+e))].                             (6.10)
```

Every coordinate has the same first-level Fourier coefficient in majority,
and that coefficient is the probability that the other `2m` signs tie:

```text
E(BM)=binom(2m,m)/2^(2m).                              (6.11)
```

Both root means are `1/2`, so subtracting `1/4` proves (6.7).  QED.

For every fixed `k`, by contrast, the two majority windows agree with
probability tending to one and

```text
Cov(Z_0^(m),Z_k^(m))->1/4.                              (6.12)
```

Thus the limit good-shift set is all of `Z`, but every bounded neighborhood
of the moving masking distance is bad at the corresponding stage.  This
directly refutes a general graph-theoretic passage from Lemma 4.1 to (4.8).

The stress preserves one fixed source, literal deterministic graph origin,
stationarity, mixing at every finite stage, nonnegative limiting Fourier
coefficients, and the exact phase-information profile.  Its missing property
is precisely

```text
Y^(m)=Phi_(Q_m)X with sup_m wt(Q_m)<infinity.           (6.13)
```

Hence it does not refute a theorem using homogeneous fixed-weight parity;
it proves that such a theorem must use that property essentially.

---

## 7. Primitive noisy-recurrence stress

Fix one finite support `P={0=p_0<...<p_(r-1)=D}` and one
`rho in (0,1)`.  On one stationary binary source impose

```text
chi_(u^tP)(X)=E_t,                                     (7.1)
```

where the sign syndromes `E_t` are iid with mean `rho`.  The `D`-block state
chain is primitive and the source is mixing of all orders.  Every translate
of `P` has the pure-parity row law with parameter `rho`, so its all-cut CMI
is exactly `Delta(rho)>0`.

For this same fixed source and all `k!=0`, however,

```text
E[chi_P(X) chi_(u^kP)(X)]=E(E_0E_k)=rho^2,
Cov(E_0,E_k)=0.                                         (7.2)
```

Equivalently, in the recurrence Fourier ledger,

```text
nu_hat(Pq)=rho^wt(q),
nu_hat((1+u^k)P)=rho^2.                                (7.3)
```

Thus top CMI, fixed weight, exact common translations, polynomial
cancellations, and one-source provenance at one shape do not create an
invariant phase or a good internal-difference covariance.

This is a stagewise stress for the moving-shape problem: changing `P`
changes the primitive source law.  It is not one process with infinitely
many bad separated shapes and therefore is not a Rokhlin counterexample.
Its scope is exactly the proposed local inference from one row.

---

## 8. What would constitute actual descent

The combination of Sections 2--5 leaves three concrete sufficient targets.

### Target A: phase fixed point

Prove, from the one-source cellular rectangles, even the scalar identity

```text
EG^2=(EG^2)^s.                                         (8.1)
```

Proposition 5.1 and hard-root exclusion then give a contradiction.  This is
weaker than equality of the phase laws, but it still requires continuity of
the invariant projection across the moving-map rectangle.

### Target B: synchronized cancellation with genuine order drop

Strengthen Proposition 4.2 to a diagonal coefficient and find a bounded
multiplier `R_m` whose exact collisions give

```text
wt(R_mP_m)<r                                            (8.2)
```

while retaining a fixed positive coefficient.  One near internal difference
only gives (4.11).  Scalar PID divisibility supplies a binomial multiplier
but with unbounded weight and exponentially attenuated primitive-recurrence
stress.

### Target C: a uniform phase decoder at the graph scale

Find `L=L(r,beta)` and a root decoder whose finite-stage pullbacks remain
phase-informative after translations comparable to every internal difference
of `P_m`.  Ordinary martingale and Fejer approximation choose `L` before the
graph stage and therefore give `L=o(gap(P_m))`, the opposite comparison.
Majority multiplexing shows that no such statement follows from general
graph origin.

Each target would use a property absent from the neutral stresses and would
make genuine progress toward order descent.  None follows from all-cut CMI,
influence, Fejer syndeticity, Fourier nonnegativity, or the licensed
fixed-first convolution identity alone.

---

## 9. Quantifier audit

- **One fixed source.**  The homogeneous setup and every desired diagonal
  statement use one fixed `nu`.  The majority stress uses one fixed iid
  source for all graph stages.  The recurrence uses one fixed source for all
  translations of one prescribed shape and is explicitly not promoted to a
  moving-shape source.
- **Ordinary versus Cesaro.**  Graph coefficients use ordinary fixed-cylinder
  limits.  Fejer averages are used only inside the already formed limiting
  process.  No Cesaro conclusion is substituted for the original ordinary
  bad-row limit.
- **Choice order.**  In (4.6), the internal difference from stage `m` is fixed
  before the later graph stage `n` is chosen.  It is never relabelled as an
  internal difference of `P_n`.
- **Same versus independent labels.**  Convolution samples independent graph
  copies.  A reverse cellular map uses shifts of one graph sample.  Their
  invariant labels are not identified.
- **Conditional mixing.**  Ergodic components of `gamma` are not assumed
  mixing, relatively mixing, or mixing of order `s`.  The heuristic
  `H_sh=G^s` belongs to an explicitly constructed relative product, not to
  the physical moving map.
- **Polynomial cancellation.**  Only equality of Laurent exponents gives a
  cancellation.  A bounded offset gives a bounded cluster, not an exact
  deletion.
- **Influence.**  Role-block influence is proved from proper-role
  independence.  Coordinate KKL or product resampling is not applied to a
  dependent stationary root process.
- **APs and arbitrary rows.**  No AP geometry is assumed; internal
  differences are signed and may be superlacunary.

---

## 10. Registry summary

**Mechanism.** Disintegrate a homogeneous graph limit over its invariant
root phase, use pure-top all-cut CMI to quantify the phase, approximate it by
root-process Boolean/Walsh detectors, align Fejer-good shifts with internal
support differences, and compare shared-label cellular action with
independent-label convolution.

**Strongest proved lemmas.** Conditional pure-parity law (2.2); exact all-cut
and phase-information identity with `beta/2` Jensen gain (2.4)-(2.6);
threshold detector (2.11); full-role block-influence bound (3.5);
limit-side bounded-error internal-difference alignment (4.5); independent
and shared phase-parameter formulas (5.2)/(5.4); and the decisive conditional
fixed-point theorem (5.5)-(5.8).

**First unresolved assertion.** Derive either invariant-second-moment
continuity (8.1) across the cellular rectangle or a same-stage diagonal
coefficient with enough exact cancellations to reach weight below `r`.

**Strength relative to the target.** The scalar identity (8.1) plus the
already proved hard-root exclusion would give an actual contradiction, so it
is a genuine sufficient descent criterion.  The majority formula (6.7) and
the limit-order identity (5.16) show that it is false for general graph
clusters and cannot be obtained by exchanging the existing limits.

**Stress models.** One-source majority-multiplexer graph with exact
near-mask covariance; one-source primitive noisy recurrence for a fixed
parity shape; finite pure-parity phase mixtures; and independent-label versus
shared-label convolution.

**Status.** The phase fixed point is isolated but not proved.  No Rokhlin
counterexample and no unrestricted order descent are claimed.
