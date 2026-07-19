# R-461: ergodic components, invariant representatives, and graph origin

## 0. Outcome

Let `T` be an invertible mixing probability automorphism, let `r>=3`, and
suppose that ordinary separated graph joinings

```text
Delta_m=(Phi_m)_*mu,
Phi_m(x)=(T^(n_0(m))x,...,T^(n_(r-1)(m))x),
delta_m=min_(i!=j)|n_i(m)-n_j(m)|->infinity                 (0.1)
```

converge to `lambda`.  Assume that every proper marginal of `lambda` is
the corresponding product marginal; at a least failed order this follows
from the already known lower mixing orders.  Put

```text
S=T^(times r).                                               (0.2)
```

This note audits whether diagonal ergodic decomposition retains any
additional one-generator graph provenance.  The exact conclusions are as
follows.

1. If

   ```text
   lambda=int lambda_omega dtheta(omega)                      (0.3)
   ```

   is the `S`-ergodic decomposition, then, on one conull set and for every
   proper `J subset[r]`,

   ```text
   (pi_J)_*lambda_omega=mu^J.                                 (0.4)
   ```

   Equivalently the entire invariant sigma-algebra of `lambda` is
   independent of every proper coordinate coalition.  This is the complete
   canonical component statement.

2. Invariant-set representatives have **no** canonical finite graph
   pullback.  After normalizing distinct rows, let `G_m` be their invariant
   graph supports.  In every nontrivial mixing system,

   ```text
   lambda(G_m)=0,
   Delta_k(G_m)=1_(k=m)             modulo null sets.          (0.5)
   ```

   Hence, for any invariant `lambda`-event class `E` and every arbitrary
   set `A subset N`, there is an exactly `S`-invariant Borel representative
   `E_A=E mod lambda` satisfying

   ```text
   Delta_m(E_A)=1_(m in A).                                  (0.6)
   ```

   Thus inserting an invariant representative into a singular finite graph
   law can make its pullback all of `X` or none of `X` at will.

3. There is an exact fixed-rectangle criterion.  For bounded rectangular
   `h`, let `H_m=h o Phi_m-Delta_m(h)` and

   ```text
   A_L=L^(-1)sum_(k=0)^(L-1)U_T^k.                            (0.7)
   ```

   If `P_I` is projection onto the `S`-invariant functions in
   `L2(lambda)`, then

   ```text
   lim_(L->infinity) lim_(m->infinity)||A_LH_m||_2^2
    =||P_I(h-lambda(h))||_2^2,                                (0.8)

   lim_(m->infinity) lim_(L->infinity)||A_LH_m||_2^2=0.       (0.9)
   ```

   Consequently `lambda` is ergodic iff the tail mean-ergodic convergence
   in (0.8) is zero for every member of one countable rectangular algebra.
   A rate-free tower lemma uniform over the moving rows is therefore
   exactly an ergodicity theorem for the limiting cluster, not a consequence
   of ordinary mixing.

4. Almost every chosen ergodic component does have a precise finite-stage
   recovery.  There are almost invariant sets `B_j subset X` and graph
   stages `m_j` such that

   ```text
   (Phi_(m_j))_*(mu(.|B_j))->lambda_omega.                    (0.10)
   ```

   The selectors are thresholds of finite rectangular common-orbit
   averages, and their role windows may be kept disjoint relative to
   `delta_(m_j)`.  If `omega` is nonatomic in the component distribution,
   necessarily `mu(B_j)->0` for the canonical shrinking construction; the
   normalized densities blow up.  Formula (0.10) is conditioned provenance,
   not an unweighted off-diagonal cluster.

5. Weighted selection can retain a nonzero top observable in an ordinary
   unweighted construction, but only after doubling the whole row.  If the
   invariant factor is nontrivial, there are one fixed centered top tensor,
   `d_j->infinity`, and rows `m_j` such that all `2r` times

   ```text
   n_i(m_j), n_i(m_j)+d_j                                    (0.11)
   ```

   are pairwise separated and the two complete-row covariance stays
   nonzero.  Each complete `r`-row is already a proper marginal of this
   `2r`-joining, so this does not select a component or lower the failed
   order.

6. A Rokhlin-tower or orbit rearrangement of the source cannot remove the
   conditioning.  For every measure-preserving source map `R_m`,

   ```text
   (Phi_m o R_m)_*mu=Delta_m.                                (0.12)
   ```

   A common variable orbit shift is only such a rearrangement.  Rolewise
   variable shifts cease to be a tuple of fixed powers of `T`.

Thus ergodic decomposition preserves all proper products but no further
unweighted origin property presently follows.  The exact missing theorem
is a cyclic deconditioning or uniform mean-ergodic result for fixed
rectangular pullbacks.  It would rule out nonergodic bad clusters, but it
would not address an ergodic nonproduct cluster.

---

## 1. Setup, atomic case, and component marginals

Common translation normalizes

```text
n_0(m)=0.                                                   (1.1)
```

All remaining integers may be positive, negative, or interlaced.  Only
absolute separation is used.

There is one harmless atomic boundary.  A nontrivial mixing probability
automorphism is nonatomic.  Indeed an atom has an orbit of atoms of the
same positive mass, hence a finite periodic orbit.  Along multiples of its
period the self-correlation of that atom equals its mass, whereas mixing
would make it the square of its mass.  The atom must therefore have mass
one.  In that one-point case every joining is product and all statements
below are vacuous.  We henceforth work in the nonatomic case.

Let

```text
lambda=int_Omega lambda_omega theta(domega)                   (1.2)
```

be a standard ergodic decomposition for `S`.

### Theorem 1.1 (all proper products survive componentwise)

For `theta`-almost every `omega`, simultaneously for all proper
`J subset[r]`,

```text
(pi_J)_*lambda_omega=mu^J.                                  (1.3)
```

If `lambda!=mu^r`, a positive set of components is nonproduct.

#### Proof

Fix `J`.  The probabilities

```text
nu_omega=(pi_J)_*lambda_omega                               (1.4)
```

are invariant under `T^(times J)` and have barycenter `mu^J`.  The product
action on `(X^J,mu^J)` is mixing and hence ergodic.  Therefore `mu^J` is an
extreme invariant probability.

For completeness, choose a countable determining family `(f_l)`.  If
`nu_omega!=mu^J` on a positive set, then for some `l`, rational
`epsilon>0`, and one sign, a set `C` of component parameters of measure
strictly between zero and one satisfies

```text
int f_l dnu_omega>int f_l dmu^J+epsilon       on C            (1.5)
```

or the reversed inequality.  Conditional barycenters over `C` and `C^c`
are invariant and give a nontrivial convex decomposition of `mu^J`; the
first differs from `mu^J` by (1.5), contradicting extremality.  Thus (1.3)
holds for fixed `J`.  There are finitely many proper `J`, so their conull
sets may be intersected.  If almost every component were product, their
barycenter would be product.  QED.

Let `I` be the completed invariant sigma-algebra of `(X^r,lambda,S)`.

### Corollary 1.2 (the invariant algebra is coalition-private)

For every proper `J`, every `f in L1(mu^J)`, and every bounded
`I`-measurable `F`,

```text
E_lambda(f|I)=int f dmu^J,
int F f dlambda=int F dlambda int f dmu^J.                     (1.6)
```

#### Proof

On component `omega`, the conditional expectation in (1.6) is
`int f d(pi_J)_*lambda_omega`, which is the displayed constant by
Theorem 1.1.  The second identity is the defining property of conditional
expectation.  QED.

There is also a direct invariant-vector proof which locates why no higher
threshold is crossed.  If `F` is `S`-invariant and `f` is centered and
proper-coordinate measurable, then

```text
<F,f>=<F,A_L^S f>.                                           (1.7)
```

The `J`-marginal is `mu^J`, so the mean ergodic theorem for the ergodic
product action `T^J` gives `A_L^Sf->0` in `L2(lambda)`.  Hence the left
side is zero.  This works for every proper coalition because only that
proper block is averaged.  Attempting instead to average a second complete
`r`-row reaches the paired-row correlation in Section 6 and is not
controlled by a lower mixing order.

## 2. Invariant representatives are arbitrary on finite graph supports

Choose a Borel model on which `T` is an invertible Borel automorphism.
After discarding finitely many terms, assume the normalized time tuples are
distinct.  Define the exact invariant Borel graph

```text
G_m={(x_0,...,x_(r-1)):
       x_i=T^(n_i(m))x_0 for every i}.                        (2.1)
```

Then

```text
S^(-1)G_m=G_m,
Delta_m(G_m)=1.                                              (2.2)
```

### Lemma 2.1 (mutually singular graph supports)

For every `m` and `k!=m`,

```text
lambda(G_m)=0,
Delta_k(G_m)=0.                                              (2.3)
```

#### Proof

Choose `i>0`.  The `(0,i)` marginal of `lambda` is `mu tensor mu`.
The projection of `G_m` to these coordinates lies in the graph of the
measurable map `T^(n_i(m))`.  A graph has zero `mu^2` measure when `mu` is
nonatomic, proving the first assertion.

For the second, distinct normalized tuples give an `i` with
`n_i(k)!=n_i(m)`.  Membership of `Phi_k(x)` in `G_m` forces

```text
T^(n_i(k)-n_i(m))x=x.                                       (2.4)
```

The fixed-point set of a nonzero power is `T`-invariant modulo null sets.
Ergodicity makes its measure zero or one; measure one would make a nonzero
power of `T` the identity, impossible for a nontrivial mixing system.
Thus it has measure zero.  QED.

### Theorem 2.2 (representative arbitrariness)

Let `[E]` be any `S`-invariant event in the completed measure algebra of
`lambda`.  For every subset `A subset N`, there is an exactly invariant
Borel representative `E_A` of `[E]` such that

```text
Delta_m(E_A)=1_(m in A).                                    (2.5)
```

#### Proof

Start with a Borel representative `E_0`.  Since its class is invariant,

```text
E^inv=intersection_(j in Z) S^jE_0                           (2.6)
```

is exactly invariant and equals `E_0` modulo `lambda`.
Put `N=union_m G_m`.  Lemma 2.1 gives `lambda(N)=0`, while `N` is exactly
invariant.  Define

```text
E_A=(E^inv setminus N) union union_(m in A)G_m.               (2.7)
```

This is an exactly invariant Borel set and is `lambda`-equivalent to
`E`.  Each `Delta_k` is carried by `G_k`, and Lemma 2.1 says it gives zero
mass to all other `G_m`.  Equation (2.5) follows.  QED.

Consequently

```text
Phi_m^(-1)E_A=X mod mu       or       emptyset mod mu          (2.8)
```

according only to the arbitrarily prescribed membership of `m` in `A`.
This is stronger than saying that weak convergence does not control a
singular invariant set: its values on all finite graph stages can be
changed independently without changing the limiting event class at all.

## 3. Rectangle pullbacks and the exact mean-ergodic criterion

Let `h` be a bounded finite linear combination of rectangles on `X^r`.
Put

```text
a_m=int h dDelta_m,
a=int h dlambda,
H_m=h o Phi_m-a_m.                                           (3.1)
```

Equivariance gives, for every `L`,

```text
A_L^T(h o Phi_m)=(A_L^S h) o Phi_m.                          (3.2)
```

### Theorem 3.1 (the two mean-ergodic orders)

For every such `h`,

```text
lim_(L->infinity)lim_(m->infinity)||A_L^T H_m||_2^2
 =||P_I(h-a)||_(L2(lambda))^2,                               (3.3)

lim_(m->infinity)lim_(L->infinity)||A_L^T H_m||_2^2=0.       (3.4)
```

#### Proof

For fixed `L`, expanding the squared norm in (3.2) gives a finite sum of
fixed rectangular joining tests.  Graph convergence and `a_m->a` give

```text
lim_m ||A_L^T H_m||_2^2
 =||A_L^S(h-a)||_(L2(lambda))^2.                              (3.5)
```

The mean ergodic theorem on `(X^r,lambda,S)` sends the right side to the
squared norm of the invariant projection, proving (3.3).

For fixed `m`, `H_m` is one fixed centered `L2(mu)` function.  Ergodicity
of `T` gives `A_L^T H_m->0` strongly, proving (3.4).  QED.

### Corollary 3.2 (uniform tail convergence is exactly ergodicity)

Let `A` be one countable rectangular algebra dense in every joining
`L2` space.  The following are equivalent.

1. `lambda` is `S`-ergodic.
2. For every `h in A`,

   ```text
   lim_(L->infinity)limsup_(m->infinity)||A_L^TH_m||_2=0.    (3.6)
   ```

#### Proof

For fixed `L` the limit in `m` exists by (3.5), so the limsup is that
limit.  Equations (3.3) and (3.6) say exactly that the invariant projection
of every centered `h in A` vanishes.  Density makes this equivalent to the
invariant algebra being trivial.  QED.

Thus a proposed rate-free estimate uniform in the moving graph row is not
an auxiliary analytic fact: on the given cluster it is equivalent to the
desired conclusion that this cluster is ergodic.

### 3.1 What pulled-back approximate invariant vectors prove

Let `F in L2(lambda)` be invariant.  Choose bounded rectangular `h_j->F`
in `L2(lambda)`.  Choose graph stages `m_j` after `h_j` so that all norms,
means, and the first `j` invariance defects of the pullbacks are accurate.
Then

```text
K_j=h_j o Phi_(m_j),
||U_T^kK_j-K_j||_2->0              for every fixed k.          (3.7)
```

Every weak cluster point of `K_j` is `T`-invariant and hence constant.
After normalizing one graph coordinate to time zero, pairing with any fixed
source observable proves

```text
int F f(x_i)dlambda=int Fdlambda int fdmu.                    (3.8)
```

This is the one-coordinate case of Corollary 1.2.  The full proper-
coalition statement follows safely from (1.7), not by pairing two moving
pullbacks.  Strong convergence of `K_j` to the constant is false whenever
`F` is nonconstant: their missing norm escapes into spectral mass near the
eigenvalue one.  That is precisely the positive value in (3.3), not a
compactness defect which weak convergence repairs.

## 4. Conditioned recovery of almost every individual component

The invariant representative from Section 2 cannot be evaluated on the
finite graphs.  Finite rectangular approximants can be evaluated, and they
give the following exact substitute.

### Theorem 4.1 (individual-component conditioned recovery)

For `theta`-almost every `omega`, there are row indices `m_j`, measurable
sets `B_j subset X`, and integers `L_j->infinity` such that

```text
delta_(m_j)>jL_j,
mu(B_j triangle T^(-k)B_j)->0        for every fixed k,       (4.1)

(Phi_(m_j))_*(mu(.|B_j))->lambda_omega.                      (4.2)
```

The pre-threshold selectors are common-orbit averages of finite rectangular
tests on the row.  If `a_j` is the component-parameter mass of the shrinking
cell used at stage `j`, then

```text
mu(B_j)/a_j->1.                                              (4.3)
```

One may take `a_j->theta({omega})`.  In particular `a_j->0` for almost
every component in the nonatomic part of `theta`.

#### Proof

Choose increasing finite partitions `P_j` generating the standard
component space `Omega`.  For a typical `omega`, let `C_j(omega)` be its
partition cell and `a_j=theta(C_j)>0`.  For every bounded member `f_l` of a
countable determining family, put

```text
b_l(omega')=int f_l dlambda_(omega').                         (4.4)
```

Martingale convergence on `Omega` gives, simultaneously in `l`,

```text
a_j^(-1)int_(C_j)b_l dtheta ->b_l(omega).                     (4.5)
```

Thus the invariant conditional barycenters

```text
sigma_j=a_j^(-1)int_(C_j)lambda_(omega')dtheta(omega')        (4.6)
```

converge weakly to `lambda_omega`.

For fixed `j`, the invariant event `E_j={component in C_j}` separates
`sigma_j` from its invariant complement.  Approximate `1_(E_j)` in
`L1(lambda)` by a finite rectangular simple function `q_j`, then average
`q_j` over a common orbit window of length `L_j`.  Invariance of `E_j`
makes this average remain as close to `1_(E_j)` as `q_j`, uniformly in the
chosen finite `L_j`.  Take `L_j` large enough to make the one-step
invariance defect `o(1/j)`.

Now take the graph index `m_j` sufficiently late that graph convergence
controls the selector, its Boolean defect, and the first `j` determining
tests to error `o(a_j/j)`, and also so that `delta_(m_j)>jL_j`.
Threshold the selector at `1/2`.  The inequality

```text
|1_(u>1/2)-u|<=2u(1-u),       0<=u<=1,                       (4.7)
```

gives a set `B_j` with (4.1), (4.3), and

```text
(Phi_(m_j))_*(mu(.|B_j))-sigma_j ->0                          (4.8)
```

on the first `j` tests.  The relative `o(a_j/j)` accuracy is possible
because `a_j>0` is fixed before `m_j` is chosen.  Combine (4.5)--(4.8) to
obtain (4.2).

Finally, the martingale convergence of the indicators of the nested cells
gives `a_j->theta({omega})` after choosing a nested generating sequence.
QED.

The normalization in (4.2) is essential.  In the nonatomic component
branch the densities `1_(B_j)/mu(B_j)` have unbounded `L-infinity` norm.
Even for an atomic component of positive mass, they do not tend to one.
The finite measures in (4.2) need not have marginal `mu` and are not
self-joinings before the limit.

## 5. Tower rearrangements do not decondition

### Proposition 5.1 (source rearrangement invariance)

For every measurable probability-preserving map `R_m:X->X`,

```text
(Phi_m o R_m)_*mu=Delta_m.                                 (5.1)
```

In particular a measure-preserving permutation of levels of a Rokhlin
tower, or a measure-preserving variable common orbit shift
`R_mx=T^(tau_m(x))x`, cannot change the graph law.

#### Proof

Since `(R_m)_*mu=mu`,

```text
(Phi_m o R_m)_*mu=(Phi_m)_*(R_m)_*mu=(Phi_m)_*mu.             (5.2)
```

QED.

An induced return map on `B_j` preserves the conditional law
`mu(.|B_j)`, not `mu`, and therefore retains rather than removes the
conditioning.  Applying different variable tower shifts to different
roles can alter the output law, but the coordinate maps are then not fixed
powers of `T`.  Proposition 5.1 exhausts the source-rearrangement use of a
single common tower.

There are two legitimate mean-ergodic diagonals.  Choosing `m` first and a
very high tower afterward makes (3.4) small, but its height has no bound
relative to `delta_m`, so the translated role windows may overlap.  Choosing
`L_j` first and then a row with `delta_m>>L_j` retains the invariant energy
in (3.3).  Qualitative mixing supplies no rate that identifies the two
choices.

## 6. The unweighted residue is two complete rows

Assume the invariant algebra is nontrivial.  By Corollary 1.2 and density
of rectangles, there are centered bounded `f_i` for which

```text
g(x_0,...,x_(r-1))=product_i f_i(x_i),
q=P_I(g-lambda(g)),
beta=||q||_2^2>0.                                           (6.1)
```

### Proposition 6.1 (ordinary separated paired-row witness)

There are `d_j->infinity` and graph stages `m_j` such that

```text
d_j/delta_(m_j)->0                                          (6.2)
```

and, with

```text
G_m=g o Phi_m-Delta_m(g),                                  (6.3)
```

one has

```text
Re <G_(m_j),U_T^(d_j)G_(m_j)> >=beta/4.                     (6.4)
```

All `2r` times in (0.11) are pairwise separated.

#### Proof

Put

```text
C(d)=<g-lambda(g),(g-lambda(g)) o S^d>_(L2(lambda)).          (6.5)
```

The mean ergodic theorem gives

```text
N^(-1)sum_(d<N)C(d)->beta.                                  (6.6)
```

Hence there are arbitrarily large `d_j` with
`Re C(d_j)>=beta/2`.  For each fixed `d_j`, graph convergence applies to
the fixed two-row rectangular test, so choose `m_j` sufficiently late that
its pulled-back covariance differs by at most `beta/4` and
`delta_(m_j)>j d_j`.  This proves (6.2)--(6.4).  The minimum distance in
the doubled time set is at least

```text
min(d_j,delta_(m_j)-d_j)->infinity.                           (6.7)
```

QED.

This is an ordinary unweighted same-`T` consequence, not a convex average.
It still contains two complete `r`-rows.  In any `2r`-cluster limit, either
complete row is a proper marginal equal to the original nonproduct
`lambda`; hence the doubled law does not have all proper marginals product.
No ergodic component has been selected.

## 7. Quantifier and provenance audit

1. Product marginals pass to components because `mu^J` is ergodic and
   therefore extreme, not merely because marginals commute with integrals.
2. The point-mass mixing system is separated before graph supports are
   declared null.  In every nontrivial case the base is nonatomic.
3. Exact invariant representatives are never inserted into graph
   convergence.  Theorem 2.2 proves why doing so is representative-
   dependent in the strongest possible sense.
4. All finite rectangular approximants are fixed before the corresponding
   graph index is chosen.  When component-cell masses tend to zero, graph
   errors are chosen relative to those already fixed masses.
5. Theorem 4.1 gives conditioned graph measures.  It does not claim that
   their finite marginals are `mu`, that the source is invariant, or that
   a component belongs to the ordinary graph-cluster class.
6. The mean-ergodic criterion uses ordinary limits in the displayed order.
   No Cesaro conclusion is substituted for an off-diagonal cluster limit.
7. Proposition 6.1 has arbitrary signed base rows; a common normalization
   and the absolute inequalities in (6.2), (6.7) handle negative and
   interlaced times.
8. Weak compactness of approximate invariant pullbacks gives only constant
   weak limits.  Their nonvanishing norm may escape at frequency one, so no
   strong compactness or fixed two-point witness is inferred.
9. An unweighted graph subsequence of the original convergent sequence
   still converges to `lambda`, never to one selected component.  A new
   time construction would be required.

**Status.**  Completed the componentwise proper-marginal theorem, exact
arbitrariness of invariant representatives on all finite graph supports,
the fixed-rectangle uniform mean-ergodic criterion, conditioned recovery of
almost every individual component, the source-tower no-go, and the ordinary
paired-row residue.  Ergodic decomposition preserves no proved unweighted
graph-origin property beyond proper products.  The remaining cyclic
deconditioning/uniformity lemma is exactly the assertion that nonergodic
off-diagonal clusters of this one generator cannot occur; even that lemma
would leave ergodic nonproduct clusters untreated.
