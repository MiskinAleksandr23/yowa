# R-085: finite-partition relative squares and bounded matching weights

## 0. Verdict

Finite partitions do repair one precise discontinuity, but they do not lower
the mixing order.

Let a least-order bad off-diagonal sequence converge to

```text
lambda(dx,dz)=mu^(r-1)(dz) K_z(dx),                    (0.1)
```

where `x` is one anchor coordinate and `z` is the block of the other `r-1`
coordinates.  For a fixed finite partition `Q` of the remote space, define
the finite relative square by first conditioning only on the `Q`-atom and
then taking two independent anchor copies.  This operation is a rational
function of finitely many cell probabilities, is continuous wherever the
`Q`-atom masses stay positive, and has a uniformly bounded density for that
fixed `Q`.  Its endpoint covariance is exactly

```text
sum_(B in Q) |int f(x)1_B(z) dlambda|^2/mu^(r-1)(B)
 = ||E_Q Jf||_2^2,                                    (0.2)
```

where `Jf(z)=int f dK_z`.  Refining `Q` recovers `||Jf||_2^2`, so a
nonproduct limiting joining is already detected by one fixed finite `Q`.

There is also an exact orbital realization.  At graph stage `m`, pull `Q`
back by the remote row map `pi_m`.  Two copies of that whole row become
independent after sending an auxiliary shift `s` to infinity.  Weighting the
graph pair `(x,T^s x)` by the inverse-frequency atom-matching kernel realizes
the finite relative square.  If `Q` has equal limiting atom masses, ordinary
conditioning on the two remote rows having the same `Q`-atom gives the same
limit.  For fixed `Q`, all densities are bounded by a constant depending only
on its smallest atom.

The obstruction is exact: the weight is an `m`-dependent observable of both
complete remote blocks.  With the two fixed endpoint tests included, its
time support has `2r` separated sites.  Dropping the weight leaves the
ordinary two-point graph joining, which tends to product by mixing.  Keeping
the weight gives a graph supported on `(x,T^s x)` but changes the source
measure to a noninvariant conditional measure.  It is therefore a
**boundedly weighted separated graph limit**, not an off-diagonal joining of
`T` under `mu`.

Refinement does not repair this.  On an atomless space, the matching
probability tends to zero and the density bounds diverge.  Finite graph
stages become diagonal if one refines first, whereas taking the graph limit
first and refining afterward gives the relative square of `lambda`.  A
Bernoulli graph computes the two noncommuting limits explicitly.  Thus the
new finite-dimensional continuity identity is rigorous, but the desired
unweighted order reduction remains blocked.

## 1. Least-order setup

Let `r>=3`, put `d=r-1`, and normalize a separated bad time tuple by a common
shift:

```text
n_0(m)=0,
pi_m(x)=(T^(n_1(m))x,...,T^(n_d(m))x) in Z:=X^d.       (1.1)
```

There is no ordering or sign assumption on the `n_j(m)`.  Pairwise
separation means

```text
min_(0<=i<j<=d)|n_i(m)-n_j(m)| -> infinity.            (1.2)
```

Write

```text
lambda_m=(id,pi_m)_*mu on X x Z,
nu_m=(pi_m)_*mu.                                       (1.3)
```

After passage to a subsequence on a countable generating algebra,

```text
lambda_m -> lambda,       nu_m -> nu:=mu^d.            (1.4)
```

The second convergence is lower-order mixing.  At a least failed order,
every proper marginal of `lambda` is product, but `lambda` is not product.
Disintegrate as in (0.1), and define

```text
J:L^2(mu)->L^2(nu),       Jf(z)=int f(x)K_z(dx).        (1.5)
```

There is a centered bounded `f` with

```text
a:=||Jf||_2^2>0.                                       (1.6)
```

The exact relative square over all of `Z` is

```text
kappa(dx,dy)=int_Z K_z(dx)K_z(dy)dnu(z),               (1.7)
```

and

```text
int f(x)conjugate(f(y)) dkappa=||Jf||_2^2=a.           (1.8)
```

At each finite graph stage the full remote vector `pi_m(x)` determines `x`
because any one of its coordinates does.  Hence the exact relative square of
`lambda_m` is the diagonal joining.  Equations (1.7)--(1.8) cannot be
obtained by continuous relative squaring of the graph joinings.  The purpose
of the finite partition is to postpone exact conditioning.

## 2. The finite relative square

Let `Q={B_1,...,B_N}` be a finite measurable partition of `Z` with

```text
p_B:=nu(B)>0,       p_*:=min_(B in Q)p_B.              (2.1)
```

Define the anchor law conditional on the remote atom by

```text
mu_B(A)=lambda(A x B)/p_B.                             (2.2)
```

The `Q`-relative square is

```text
kappa_Q:=sum_(B in Q)p_B (mu_B tensor mu_B).           (2.3)
```

It is a probability coupling with both marginals `mu`.  For bounded `f,g`,

```text
int f(x)conjugate(g(y)) dkappa_Q
 =sum_B [int f(x)1_B(z)dlambda]
         conjugate([int g(x)1_B(z)dlambda])/p_B.       (2.4)
```

Let `E_Q` be conditional expectation onto the `Q`-measurable functions on
`Z`.  The Markov operator of (2.3) is

```text
P_Q=J^*E_QJ,
<P_Qf,g>=<E_QJf,E_QJg>.                               (2.5)
```

Thus `P_Q` is positive, selfadjoint, Markov, and has rank at most `N`.

There is an explicit density bound.  Put

```text
l_B(x)=E_lambda(1_B(Z)|X=x).                           (2.6)
```

Then `dmu_B/dmu=l_B/p_B`, and

```text
dkappa_Q/d(mu tensor mu)(x,y)
 =W_Q(x,y):=sum_B l_B(x)l_B(y)/p_B,
0<=W_Q<=1/p_*.                                         (2.7)
```

The last bound follows from `sum_B l_B(x)=1` and
`sum_B l_B(x)l_B(y)<=1`.

At graph stage `m`, put

```text
p_(m,B)=nu_m(B),
b_(m,B)(x)=1_B(pi_m(x)),
mu_(m,B)(A)=mu(A intersect {pi_m in B})/p_(m,B).       (2.8)
```

For all sufficiently large `m`, `p_(m,B)>=p_*/2`, and

```text
kappa_(m,Q)=sum_B p_(m,B)
                    (mu_(m,B) tensor mu_(m,B)),        (2.9)

dkappa_(m,Q)/d(mu tensor mu)(x,y)
 =W_(m,Q)(x,y)
 :=sum_B b_(m,B)(x)b_(m,B)(y)/p_(m,B)
 <=2/p_*.                                              (2.10)
```

Unlike the exact relative square of `lambda_m`, (2.9) is normally not
diagonal: it remembers only one finite remote label.

## 3. Exact finite-dimensional continuity

Fix also a finite anchor partition `R={A_1,...,A_L}` and write

```text
q_m(u,B)=lambda_m(A_u x B),
q(u,B)=lambda(A_u x B).                                (3.1)
```

The `R x R` table of the finite square is exactly

```text
k_m(u,v)=sum_B q_m(u,B)q_m(v,B)/p_(m,B),
k(u,v)=sum_B q(u,B)q(v,B)/p_B.                         (3.2)
```

Consequently cellwise convergence of `lambda_m` implies

```text
kappa_(m,Q)|_(R x R) -> kappa_Q|_(R x R).              (3.3)
```

This is the finite-dimensional continuity absent for exact disintegration.
It is quantitative.  If

```text
max_(u,B)|q_m(u,B)-q(u,B)|<=epsilon,
max_B|p_(m,B)-p_B|<=epsilon,
p_(m,B),p_B>=p_*/2,                                   (3.4)
```

then, for every `u,v`, the elementary quotient estimate gives

```text
|k_m(u,v)-k(u,v)|
 <=N(4/p_*+4/p_*^2)epsilon.                            (3.5)
```

The deliberately crude constant is uniform in `m`; multiplying by
`L^2/2` gives a total-variation bound for the displayed finite table.
Sharper constants are possible, but every such bound necessarily depends on
the smallest `Q`-atom.

Now take increasing finite partitions `Q_l` which generate the remote sigma
algebra.  Martingale convergence in (2.5) gives

```text
E_(Q_l)Jf -> Jf in L^2(nu),
P_(Q_l)f -> J^*Jf in L^2(mu),                          (3.6)

c_l:=int f(x)conjugate(f(y))dkappa_(Q_l)
    =||E_(Q_l)Jf||_2^2 -> a>0.                         (3.7)
```

Thus one fixed finite partition already detects the square: for some `l_0`,

```text
c_(l_0)>=a/2.                                          (3.8)
```

This is the strongest genuine finite-dimensional gain.  Both endpoint
observables in (3.8) are the same fixed `f`; the issue will be the orbital
weight needed to realize their coupling.

## 4. Distant orbital realization

For fixed `m,Q` and an auxiliary integer `s`, define the matching kernel
along the orbit by

```text
W_(m,Q,s)(x)
 :=sum_B b_(m,B)(x)b_(m,B)(T^s x)/p_(m,B).             (4.1)
```

For bounded endpoint tests `f,g`, twofold mixing applied to the fixed block
functions

```text
F_(m,B)=f b_(m,B),       G_(m,B)=g b_(m,B)             (4.2)
```

gives the exact identity

```text
lim_(|s|->infinity)
 int f(x)conjugate(g(T^s x))W_(m,Q,s)(x)dmu(x)

 =sum_B [int f b_(m,B)dmu]
         conjugate([int g b_(m,B)dmu])/p_(m,B)
 =int f(x)conjugate(g(y))dkappa_(m,Q).                 (4.3)
```

Taking `f=g=1` shows

```text
Z_(m,Q,s):=int W_(m,Q,s)dmu ->1.                       (4.4)
```

Hence the probability measures

```text
eta_(m,Q,s)
 :=(id,T^s)_*[(W_(m,Q,s)/Z_(m,Q,s))mu]                 (4.5)
```

converge, as `|s|->infinity` for fixed `m,Q`, to
`kappa_(m,Q)` on every prescribed finite anchor table.  Once
`|Z_(m,Q,s)-1|<=1/2`, their source densities are bounded by

```text
0<=W_(m,Q,s)/Z_(m,Q,s)<=4/p_*.                         (4.6)
```

This is a graph realization with a bounded changing source density.  It is
not the graph joining `(id,T^s)_*mu`.

Combining (4.3), (3.3), and (3.7) gives the exact order of limits

```text
lim_(l->infinity) lim_(m->infinity) lim_(|s|->infinity)
 int f(x)conjugate(f(T^s x))W_(m,Q_l,s)(x)dmu
 =||Jf||_2^2>0.                                        (4.7)
```

For each fixed `l`, no rate uniform in `m` is asserted.  One first freezes
`m`, lets mixing choose `s`, and only then advances `m`.  A diagonal
`s=s_m` can be chosen after the stage so that (4.3) has any prescribed error.

## 5. Literal conditioning on an equal atom

The inverse-frequency kernel (4.1) is unnecessary when the limiting remote
partition has equal atom masses.  Since a nontrivial mixing standard system
is nonatomic, choose nested equal-mass partitions `P_l` of `X` which generate
`B`, and put

```text
Q_l=P_l^(tensor d),
K_l=|P_l|,       N_l=|Q_l|=K_l^d,
nu(B)=1/N_l for B in Q_l.                              (5.1)
```

For fixed `l,m,s`, let

```text
M_(m,l,s)={x: pi_m(x) and pi_m(T^s x)
                    lie in the same Q_l atom}.         (5.2)
```

Put

```text
D_(m,l,s)=mu(M_(m,l,s)),
D_(m,l)=sum_(B in Q_l)p_(m,B)^2.                       (5.3)
```

For fixed `m,l`, mixing gives

```text
D_(m,l,s)->D_(m,l),                                    (5.4)

Law((x,T^s x)|M_(m,l,s))
 -> bar(kappa)_(m,l)
 :=sum_B [p_(m,B)^2/D_(m,l)]
             (mu_(m,B) tensor mu_(m,B)).               (5.5)
```

Since `sum_Bp_(m,B)=1`, Cauchy--Schwarz gives

```text
D_(m,l)>=1/N_l.                                        (5.6)
```

Choose `s` far enough that `D_(m,l,s)>=1/(2N_l)`.  Then the literal
conditional source density satisfies the fixed-partition bound

```text
dmu(.|M_(m,l,s))/dmu <=2N_l.                           (5.7)
```

As `m->infinity`, lower-order mixing gives
`p_(m,B)->1/N_l`; hence

```text
p_(m,B)^2/D_(m,l) ->1/N_l,
bar(kappa)_(m,l) ->kappa_(Q_l).                        (5.8)
```

Thus the prescribed order

```text
s->infinity first, then m->infinity, then l->infinity (5.9)
```

does recover the dependent relative square as a limit of conditioned
two-coordinate graph measures.

For a quantitative conditioning statement, if two finite block-pair laws
are within total variation `delta`, the comparison law gives the match event
mass `D`, and `delta<=D/2`, then their conditional laws on the match event
are within

```text
4 delta/D                                                (5.10)
```

in total variation.  With (5.6), the amplification is at most
`4N_l delta`.  Again, the constant is uniform in `m` only after `l` is fixed.

## 6. Exact cluster count and the surviving top mode

Take one equal `K`-atom partition `P` and an orthonormal basis

```text
psi_0=1,psi_1,...,psi_(K-1)
```

of `L^2(P)`.  Its reproducing kernel is

```text
sum_(a=0)^(K-1)psi_a(x)conjugate(psi_a(y))
 =K 1_{P(x)=P(y)}.                                     (6.1)
```

For `Q=P^(tensor d)`, the balanced matching kernel is

```text
W_Q(z,z')
 =product_(j=1)^d K 1_{P(z_j)=P(z'_j)}
 =sum_(alpha in {0,...,K-1}^d)
      Psi_alpha(z)conjugate(Psi_alpha(z')),             (6.2)

Psi_alpha(z)=product_j psi_(alpha_j)(z_j).              (6.3)
```

Because every proper marginal of `lambda` is product and `f` is centered,

```text
int f(x)Psi_alpha(z)dlambda=0
whenever some alpha_j=0.                               (6.4)
```

Therefore the entire finite-square signal is the full top mode:

```text
||E_QJf||_2^2
 =sum_(alpha_1,...,alpha_d all nonzero)
    |int f(x)product_j psi_(alpha_j)(z_j)dlambda|^2.    (6.5)
```

At graph stage `m`, one squared coefficient in (6.5) is realized by

```text
lim_(|s|->infinity) int
 f(x)conjugate(f(T^s x))
 product_(j=1)^d [psi_(alpha_j)(T^(n_j(m))x)
 conjugate(psi_(alpha_j)(T^(s+n_j(m))x))] dmu.          (6.6)
```

The literal time set is

```text
{0,n_1(m),...,n_d(m)}
 union
{s,s+n_1(m),...,s+n_d(m)}.                             (6.7)
```

If `s=s_m` is chosen after stage `m` larger than the diameter of the first
row and the mixing threshold, all `2r` sites in (6.7) are pairwise
separated.  The matching event alone uses `2r-2` remote sites; the two fixed
endpoint tests bring the count to `2r`.

If `s` is held fixed while `m->infinity`, (6.7) has `r` clusters, each a
fixed two-site block, and the resulting order-`r` correlation is precisely
uncontrolled.  If `s_m->infinity`, each paired block splits and there are
`2r` clusters.  There is no regime with two clusters in which the matching
weight remains a fixed observable.

Equation (6.4) also rules out a hidden lower-face contribution: every term
omitting one remote role vanishes.  The finite regularization preserves the
whole `r`-way synergy and then takes its positive Gram square; it does not
compress it to a proper subrow.

## 7. Why the weighted limit is not an off-diagonal joining

Fix one `Q` satisfying (3.8).  Choose `s_m` so that the two rows in (6.7) are
separated and (4.3) is within `o(1)`.  Then the measures

```text
eta_m=(id,T^(s_m))_*(w_m mu),
0<=w_m<=4/p_*,       int w_m dmu=1,                    (7.1)
```

have asymptotically `mu` marginals and a nonproduct two-coordinate limit.
This is a genuine compactness statement for boundedly weighted graphs.

It gives no ordinary off-diagonal limit.  The unweighted graph measures are

```text
(id,T^(s_m))_*mu ->mu tensor mu                        (7.2)
```

by twofold mixing.  Although `w_m` may converge weak-star to `1`, the test
`f(x)conjugate(f(T^(s_m)x))` moves with `m`, so weak-star convergence cannot
remove the weight.  A uniform `L^infinity` bound does not imply
`||w_m-1||_1->0`.

The source `w_m mu` is not `T`-invariant.  Averaging it to make it invariant
erases the selection: by ergodicity, an invariant density is constant, and
an invariant joining supported on the graph of `T^s` is the ordinary graph
joining.  Adding an independent rejection mark merely records the same
conditioning in an extension; projecting after conditioning still changes
the source law.

Thus (7.1) is the exact frontier.  Calling it a separated graph joining while
omitting the changing density would be the invalid order-reduction step.

## 8. Refinement and the noncommuting limits

For the limiting joining, (3.6) proves

```text
kappa_(Q_l) ->kappa                                    (8.1)
```

on all rectangle tests.  But for every finite graph stage,

```text
kappa_(m,Q_l) ->Delta_mu as l->infinity,               (8.2)
```

because the full remote coordinate determines the anchor.  Hence the two
orders are

```text
lim_(l->infinity) lim_(m->infinity) kappa_(m,Q_l)
 =kappa,

lim_(m->infinity) lim_(l->infinity) kappa_(m,Q_l)
 =Delta_mu.                                             (8.3)
```

They disagree whenever the limiting conditional channel is not
deterministic diagonal.  The constants explain why: for `N_l` equal atoms,

```text
||W_(m,Q_l)||_infinity approximately N_l,
P(two independent labels match) approximately1/N_l.   (8.4)
```

Thus no uniform absolute continuity survives refinement.  Taking one fixed
detecting `Q` avoids the blowup but still leaves the moving block weight of
Section 7.

## 9. Adversarial tests

### 9.1 Noisy parity

Let `Z_1,...,Z_d` be independent fair signs and give `(X,Z)` the law

```text
P(X=x,Z=z)=2^(-(d+1))(1+rho x product_j z_j),
0<|rho|<=1.                                             (9.1)
```

Every proper marginal is product and

```text
JX(z)=rho product_j z_j.                               (9.2)
```

For the singleton partition of the full remote vector,

```text
kappa_Q(X=x,Y=y)=(1/4)(1+rho^2xy),
E_(kappa_Q)XY=rho^2.                                   (9.3)
```

If `Q` sees any proper subset of the `d` shares, then `E_QJX=0` and the
finite square is product on the endpoint signs.  Hence the nonproduct square
requires every remote role, and its orbital Gram realization has exactly
the `2r` sites in (6.7).  Noisy parity is not asserted to be an off-diagonal
cluster of a Bernoulli shift; it tests every finite conditional and
top-Hoeffding inference used above.

### 9.2 Bernoulli graph and limit-order reversal

Let `T` be the fair two-shift and

```text
rho_n=(id,T^n)_*mu ->mu tensor mu.                     (9.4)
```

Let `Q_l` be the equal-atom partition of the remote copy by its coordinates
in `[-l,l]`.  For fixed `l`, finite continuity and mixing give

```text
lim_(n->infinity)(rho_n)_(Q_l)^square=mu tensor mu.    (9.5)
```

For fixed `n`, the partitions generate the complete remote copy, which
determines the anchor, so

```text
lim_(l->infinity)(rho_n)_(Q_l)^square=Delta_mu.        (9.6)
```

Thus

```text
lim_l lim_n =mu tensor mu,
lim_n lim_l =Delta_mu.                                 (9.7)
```

This is the graph discontinuity with every finite-dimensional step made
continuous.

There is also a sharp bounded-density warning inside the same Bernoulli
system.  For a fair sign coordinate `e_0`, put

```text
w_s=2 1_{e_0=e_s}.                                     (9.8)
```

Then `0<=w_s<=2`, `int w_s=1`, and `w_s->1` weak-star on every fixed
cylinder, while

```text
int e_0 e_s w_s dmu=1                                  (9.9)
```

for every `s!=0`; the unweighted correlation is zero.  The conditioned
source is not invariant.  Therefore even a uniform density bound and
asymptotically correct marginals cannot justify deleting a moving matching
weight.

### 9.3 The nonatomic diagonal

Let `lambda(dx,dz)=mu(dx)delta_x(dz)` on a nonatomic space and let `Q_l`
have `N_l` equal atoms.  Then

```text
dkappa_(Q_l)/d(mu tensor mu)
 =N_l 1_{x,y in the same Q_l atom},                    (9.10)

||d kappa_(Q_l)/d(mu tensor mu)||_infinity=N_l,
||d kappa_(Q_l)/d(mu tensor mu)||_2=sqrt(N_l),          (9.11)
```

while `kappa_(Q_l)->Delta_mu`.  The matching event has product probability
`1/N_l`.  This proves that singular diagonal mass is recovered precisely by
loss of uniform integrability; fixed-partition boundedness cannot survive the
refinement needed for exact conditioning.

## 10. Quantifier, sign, and uniformity audit

1. **Order of limits.**  Formula (4.7) means `s` first, `m` second, and
   partition refinement last.  Mixing is never applied to a block while its
   internal times vary.

2. **No uniform mixing rate.**  The threshold for `s` depends on `m,Q` and
   the finite endpoint tests.  A diagonal is selected only after all those
   objects are frozen.

3. **Normalization and negative times.**  The common shift making
   `n_0=0` is harmless.  The remote `n_j` may have either sign.  Choose `s_m`
   beyond the diameter of their finite set to make the two rows disjoint and
   pairwise separated.

4. **All `r`.**  The formulas hold for every finite `r>=3`.  The remote
   partition has `d=r-1` coordinate factors and the Gram realization has
   `2r` sites.  Nothing uses parity except the explicit test in Section 9.1.

5. **Zero atoms.**  Remove null `Q`-atoms.  Lower-order mixing makes all
   positive limiting atom masses uniformly positive at sufficiently late
   graph stages.

6. **Conditioning versus balanced weighting.**  For arbitrary atom masses,
   literal matching weights atom `B` by `p_B^2`; the relative square needs
   weight `p_B`.  The inverse-frequency kernel (4.1) corrects this.  Equal
   limiting atom masses make the two constructions agree after `m->infinity`.

7. **Marginals.**  The balanced finite square has exact `mu` marginals.
   Literal collision conditioning may not at finite `m`, but its marginals
   converge to `mu` in the equal-atom limit.  Neither construction gives an
   invariant source measure at finite orbital stage.

8. **Fixed endpoint observable.**  The endpoints in (3.8) and (4.7) really
   are one fixed `f`.  The nonstandard object is the matching weight, whose
   pullback uses all moving remote times.

9. **Finite continuity is not relative-product continuity.**  Equation
   (3.2) proves continuity after one fixed finite conditioning.  Equations
   (8.2)--(8.4) show exactly why this cannot be made uniform over a generating
   refinement.

10. **No hidden two-coordinate joining.**  Projecting (4.5) to its endpoints
    produces a two-coordinate probability law, but its graph source is
    `w_m mu`, not `mu`.  Off-diagonal provenance includes the source measure
    and is lost under this projection.

11. **Continuity sets.**  The finite partitions are chosen from the fixed
    countable convergence algebra (or with null boundaries in a compact
    metric model).  Thus every cell limit used in (3.1)--(3.3) is an actual
    consequence of `lambda_m->lambda`; no setwise convergence over an
    uncountable family is assumed.

## 11. Exact frontier

The branch proves a useful finite identity:

```text
nonzero limiting channel
 => one fixed finite Q with nonzero P_Q=J^*E_QJ
 => a uniformly bounded, Q-matched, distantly shifted graph realization
    using one complete pair of bad rows.                (11.1)
```

It also proves two independent obstructions to order reduction:

```text
fixed Q:       bounded density, but a moving 2r-site selector;
Q refining:    exact relative square, but density bounds diverge.        (11.2)
```

A reopening would need an origin-sensitive theorem which replaces the
matching density by `1` in `L^1`, or transfers its positive endpoint
covariance to an unweighted graph joining, while using at most `r-1`
separated clusters.  The Bernoulli weight (9.8) refutes such a statement for
arbitrary bounded moving densities.  Requiring it for the special complete
row-matching kernel would eliminate a least-order bad sequence and is
therefore theorem-strength.

Accordingly finite-partition relative-square continuity is a genuine new
identity, not a solution of B-005.  The proposed order-reduction route is
blocked at removal of the moving conditional weight.
