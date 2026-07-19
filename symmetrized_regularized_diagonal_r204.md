# R-204: symmetrized graph blocks, regularized diagonals, and selector noncommutation

## 0. Verdict

At a hypothetical least failed order `r=3`, homogeneous-sign reduction and
coordinate symmetrization give a symmetric pairwise-independent joining and
a bounded nonzero channel

```text
Q:H_0 -> H_0 tensor H_0.                                (0.1)
```

Finite partitions do permit a genuine strong-convergence argument.  For one
fixed partition, the graph tables live in one finite-dimensional Hilbert
space.  Convex blocks of sufficiently late tables converge in norm to the
compressed channel, and the Gram operators converge to the compressed
`Q^*Q`.

The proposed annihilation fails at the next sentence.  When the convex
weights are diffuse, the formal diagonal part of the Gram expansion does
vanish, but the off-diagonal aggregate converges to `Q_P^*Q_P`; it is not
killed by mixing.  Its summands are finite-kernel matchings of two independent
graph rows, not unweighted cross graph compositions.

There is an exact measure-theoretic reason.  Before finite regularization,
different graph components have mutually singular remote supports.  The
remote pair therefore recovers the component selector.  Relative squaring is
then affine in the convex weights,

```text
RS(sum_j alpha_j gamma_j)=sum_j alpha_j RS(gamma_j),    (0.2)
```

not quadratic with weights `alpha_i alpha_j`.  A finite partition forgets
the selector and manufactures the cross terms.  Refinement recovers the
selector, but its matching kernels concentrate on events whose probabilities
tend to zero; their `L^infinity` and every `L^p`, `p>1`, bound diverges.

A fair Bernoulli shift with symmetrized graph rows at

```text
(0,L_m,3L_m),       L_m=10^m,                           (0.3)
```

is an explicit off-diagonal-origin stress.  Every finite convex block has
exact relative square equal to the diagonal joining, although the sum of
the squared `6N` component weights is `1/(6N)`.  On every fixed cylinder
partition, sufficiently late graph tables are exactly product and their
finite relative square is product.  Thus refinement-first and graph-first
give respectively diagonal and product, with all three limits explicit.

Consequently the route does not prove `Q=0`.  The missing assertion is a
uniformly dominated identification of regularized cross terms with
unweighted graph compositions.  Such domination is impossible for generic
diagonal approximations on a nonatomic space.

## 1. Symmetric PI joining and its channel

After the homogeneous reduction, let `(X,B,mu,T)` be mixing and let
`G:X->{-1,1}` be centered.  Normalize the bad rows as

```text
gamma_m=(id,T^(a_m),T^(b_m))_*mu,
min(|a_m|,|b_m|,|a_m-b_m|)->infinity,                  (1.1)
```

and, after a subsequence, suppose

```text
gamma_m ->lambda,
int G(x_0)G(x_1)G(x_2)dlambda=rho!=0.                  (1.2)
```

At the least failed order every two-coordinate marginal of `lambda` is
`mu tensor mu`.

For `sigma in S_3`, permute the three coordinates of `gamma_m` and then use
one common time translation to put its first coordinate back at time zero.
The result is again one ordinary graph joining of two powers of `T`.  Put

```text
bar gamma_m=(1/6)sum_(sigma in S_3)sigma_*gamma_m,
bar lambda=(1/6)sum_sigma sigma_*lambda.                (1.3)
```

Then `bar gamma_m->bar lambda`; `bar lambda` is symmetric and PI.  Because
the test `G tensor G tensor G` is itself symmetric,

```text
int G(x_0)G(x_1)G(x_2)d bar lambda=rho.                (1.4)
```

The symmetrized joining is a convex limit of graph joinings, not necessarily
an ordinary cluster point of one graph sequence.  Every finite approximant
in (1.3), however, consists of six explicit graph joinings, so no graph
component is hidden.

Let `H=L^2(mu)` and `H_0=1^perp`.  Disintegrate `bar lambda` over its last
two coordinates and define

```text
(Qf)(x_1,x_2)=E_(bar lambda)(f(x_0)|x_1,x_2).           (1.5)
```

The remote marginal is `mu^2`, hence `Q:H->H tensor H` is a positive unital
contraction.  Pairwise independence gives, for `f in H_0`,

```text
Qf perpendicular (H tensor 1)+(1 tensor H),
Q(H_0) subset H_0 tensor H_0.                          (1.6)
```

Moreover,

```text
<QG,G tensor G>=rho,
||QG||_2>=|rho|,
<Q^*QG,G>=||QG||_2^2>=rho^2.                           (1.7)
```

Thus any valid limiting argument which yielded `Q^*Q=0` would close the
order-three step.

## 2. Raw graph channels do not share the product Hilbert space

Consider one normalized graph component

```text
gamma_(u,v)=(id,T^u,T^v)_*mu.                          (2.1)
```

Its remote marginal is supported on

```text
Gamma_(v-u)={(y,T^(v-u)y):y in X}.                     (2.2)
```

If `T` is mixing and nontrivial, it is aperiodic.  For distinct integers
`d,e`, the graph measures on `Gamma_d` and `Gamma_e` are mutually singular:
their intersection consists of points whose first coordinate is fixed by
`T^(d-e)`, a null set.

The conditional map of (2.1) is a contraction

```text
V_(u,v):L^2(mu)->L^2(Gamma_(v-u),nu_(v-u)),             (2.3)
```

and in fact the remote pair determines the anchor.  It is not a bounded map
into `L^2(mu^2)`, because `nu_(v-u)` is singular to `mu^2`.

For a finite or countable convex mixture with distinct remote gaps,

```text
eta=sum_j alpha_j gamma_(u_j,v_j),                     (2.4)
```

the correct common codomain is the orthogonal direct sum

```text
direct_sum_j L^2(alpha_j nu_(v_j-u_j)).                (2.5)
```

The component label `j` is measurable from the remote pair.  Therefore

```text
V_eta^*V_eta=sum_j alpha_j V_j^*V_j=I,                 (2.6)
```

not

```text
(sum_j alpha_j V_j)^*(sum_j alpha_j V_j).              (2.7)
```

Expression (2.7) has no type before one identifies the mutually singular
codomains.  It is exactly that identification which a finite partition will
provide, at the price of inserting a matching kernel.

This also rules out a direct use of Mazur's lemma on the joining measures.
Every finite convex block has remote marginal supported on a finite union of
`mu^2`-null graphs.  Hence, with total variation normalized as a supremum
over events,

```text
d_TV(remote(eta),mu^2)=1.                              (2.8)
```

Weak-* convergence of graph measures to a PI joining is not weak convergence
in a common `L^1` or `L^2` space.  Convexification cannot change (2.8) at any
finite block length.

## 3. Finite partitions: the valid strong convergence

Let `P_l={A_1,...,A_k}` be a finite partition, put

```text
p_*:=min_a mu(A_a)>0,
e_a=1_(A_a)/sqrt(mu(A_a)),
H_l=L^2(P_l),                                          (3.1)
```

and let `E_l` be conditional expectation onto `H_l`.  Include
`sigma(G)` in every `P_l` and choose the partitions increasing and
generating.

For one graph component `gamma_(m,sigma)` of (1.3), define its finite table
operator

```text
Q_(m,sigma,l):H_l->H_l tensor H_l                     (3.2)
```

by the matrix coefficients

```text
<Q_(m,sigma,l)e_a,e_b tensor e_c>
 =gamma_(m,sigma)(A_a x A_b x A_c)
    /sqrt(mu(A_a)mu(A_b)mu(A_c)).                      (3.3)
```

The fixed product inner product in (3.3) makes all finite tables comparable.
At a finite graph stage this operator need not be Markov, because the remote
finite marginal is not exactly product.  It is nevertheless a positive
finite matrix.  For the limiting permuted joining let `Q_(sigma,l)` be the
same compression, and put

```text
Q_l=(1/6)sum_sigma Q_(sigma,l)
    =(E_l tensor E_l)Q E_l.                            (3.4)
```

Finite-table convergence is operator-norm convergence.  If

```text
tau_(m,sigma,l)
 =max_(a,b,c)|gamma_(m,sigma)(A_a x A_b x A_c)
                 -(sigma_*lambda)(A_a x A_b x A_c)|,  (3.5)
```

then the Hilbert--Schmidt estimate gives

```text
||Q_(m,sigma,l)-Q_(sigma,l)||
 <=k^(3/2)p_*^(-3/2) tau_(m,sigma,l).                  (3.6)
```

Define the late-tail error

```text
epsilon_l(M)
 =max_sigma sup_(m>=M)||Q_(m,sigma,l)-Q_(sigma,l)||.   (3.7)
```

For every fixed `l`,

```text
epsilon_l(M)->0       as M->infinity.                  (3.8)
```

There is no assertion uniform in `l`.  For equal `k`-atom partitions the
coefficient in (3.6) is already `k^3`, before any mixing threshold is used.

The limiting compressions have the genuine strong limits

```text
Q_l ->Q strongly,
Q_l^*->Q^* strongly,
Q_l^*Q_l ->Q^*Q strongly.                              (3.9)
```

Indeed `E_l->I` strongly and all projections and `Q` are contractions.  By
(1.7),

```text
<Q_l^*Q_lG,G>=||Q_lG||_2^2>=rho^2                    (3.10)
```

for every `l`, because `G` and `G tensor G` belong to the displayed finite
spaces.

Thus finite regularization does not merely retain some unspecified signal;
it retains a fixed positive lower bound.

## 4. Convex blocks: the off-diagonal aggregate survives

Choose probability weights `alpha_m` on a finite set `I subset {m>=M}` and
write

```text
s(alpha)=sum_(m in I)alpha_m^2.                        (4.1)
```

Flatten the six graph components by setting

```text
beta_(m,sigma)=alpha_m/6,
A_(I,l)=sum_(m,sigma)beta_(m,sigma)Q_(m,sigma,l).      (4.2)
```

Equations (3.7)--(3.8) give

```text
||A_(I,l)-Q_l||<=epsilon_l(M).                         (4.3)
```

For `M` large enough that `epsilon_l(M)<=epsilon`, every component in the
block has norm at most `1+epsilon`.  Expand

```text
A_(I,l)^*A_(I,l)=D_(I,l)+O_(I,l),                     (4.4)

D_(I,l)=sum_(m,sigma)beta_(m,sigma)^2
                     Q_(m,sigma,l)^*Q_(m,sigma,l),    (4.5)

O_(I,l)=sum_((m,sigma)!=(n,tau))beta_(m,sigma)beta_(n,tau)
                     Q_(m,sigma,l)^*Q_(n,tau,l).      (4.6)
```

The formal diagonal part satisfies

```text
||D_(I,l)||
 <=(1+epsilon)^2 sum_(m,sigma)beta_(m,sigma)^2
 =(1+epsilon)^2 s(alpha)/6.                            (4.7)
```

On the other hand,

```text
||A_(I,l)^*A_(I,l)-Q_l^*Q_l||
 <=epsilon_l(M)(2+epsilon_l(M)).                       (4.8)
```

Combining (4.7)--(4.8),

```text
||O_(I,l)-Q_l^*Q_l||
 <=epsilon_l(M)(2+epsilon_l(M))
   +(1+epsilon_l(M))^2 s(alpha)/6.                     (4.9)
```

Therefore, for every fixed finite partition,

```text
M->infinity,       s(alpha)->0
       implies O_(I,l)->Q_l^*Q_l in operator norm.     (4.10)
```

The squared component weights do vanish, exactly as proposed.  The
conclusion is the opposite of the proposed one: all of the nonzero Gram
mass moves into the off-diagonal aggregate.  In particular, by (3.10),

```text
liminf <O_(I,l)G,G> >=rho^2.                           (4.11)
```

One can diagonalize the construction.  Choose `M_l` and diffuse weights so
that

```text
epsilon_l(M_l)<=2^(-l),       s(alpha^(l))<=2^(-l).    (4.12)
```

Then the regularized convex maps and their adjoints converge strongly,

```text
A_(I_l,l)->Q,       A_(I_l,l)^*->Q^*,                 (4.13)
```

and

```text
D_(I_l,l)->0 in norm,
O_(I_l,l)->Q^*Q strongly.                              (4.14)
```

Thus the strong convergence sought by the mechanism is legitimate **after
regularization**.  What is false is the identification of the terms in
`O_(I,l)` with unweighted cross graph compositions.

## 5. What a regularized cross term actually is

For a finite partition `P_l`, its reproducing kernel is

```text
K_l(x,y)=sum_a e_a(x)conjugate(e_a(y))
        =sum_(A in P_l)1_A(x)1_A(y)/mu(A).             (5.1)
```

For two unsymmetrized graph components `(u_i,v_i)` and `(u_j,v_j)`, direct
expansion of (3.3) gives

```text
<Q_(i,l)f,Q_(j,l)g>
 =int_(X x X) f(x)conjugate(g(y))
    K_l(T^(u_i)x,T^(u_j)y)
    K_l(T^(v_i)x,T^(v_j)y)dmu(x)dmu(y).                (5.2)
```

Equation (5.2) uses two independent source points.  A cross graph
composition would instead put `y=T^d x` and integrate against one copy of
`mu`.  Replacing `mu tensor mu` by that graph measure is a singular change
of coupling, not an algebraic simplification.

For an equal `k`-atom partition,

```text
K_l(x,y)=k 1_(P_l(x)=P_l(y)),
0<=K_l tensor K_l<=k^2.                                (5.3)
```

The two kernels in (5.2) are moving complete-row matching tests.  Ordinary
mixing controls an unweighted coefficient of fixed observables.  It does not
permit deletion of these moving kernels, even when `k` is fixed.  Section 8
gives an exact Bernoulli calculation with bound `4`.

## 6. Exact relative squares remember the convex selector

Let `RS(eta)` denote the relative independent square of a threefold joining
over its last two coordinates, projected to the two anchor copies.

### Lemma 6.1 (affinity over mutually singular remote sectors)

Suppose

```text
eta=sum_j alpha_j eta_j                               (6.1)
```

and the remote marginals of the `eta_j` are pairwise mutually singular.
Then

```text
RS(eta)=sum_j alpha_j RS(eta_j).                       (6.2)
```

#### Proof

The remote point measurably determines `j`.  Conditional on that remote
point, the anchor kernel is therefore the kernel of `eta_j`, not the convex
average of all component kernels.  Integrating its relative square over the
disjoint remote sectors gives (6.2).  QED.

Thin the original rows so that the finite sets

```text
D_m={+-a_m,+-b_m,+-(b_m-a_m)}                          (6.3)
```

are disjoint for different `m`; this is possible because all three absolute
gaps escape.  The remote marginal of `bar gamma_m` is supported on the union
of `Gamma_d`, `d in D_m`.  Hence these remote marginals are mutually singular
across `m`, and Lemma 6.1 gives

```text
RS(sum_m alpha_m bar gamma_m)
 =sum_m alpha_m RS(bar gamma_m).                       (6.4)
```

There is no `alpha_m^2` in (6.4).

Even possible overlaps among the six permutation components at one fixed
`m` cannot make the diagonal disappear.  Given the remote pair, the
conditional anchor is a mixture of at most six deterministic anchors.  If
their posterior weights are `p_1,...,p_s`, `s<=6`, two conditionally
independent samples choose the same component with probability

```text
sum_(j<=s)p_j^2>=1/s>=1/6.                             (6.5)
```

On that event the two anchors are equal.  Therefore

```text
RS(bar gamma_m)(Delta_X)>=1/6,
RS(sum_m alpha_m bar gamma_m)(Delta_X)>=1/6.           (6.6)
```

The notation in (6.6) means the probability assigned to the anchor
diagonal.  Diffuse convex weights do not reduce it.

A finite remote partition merges the mutually singular sectors and forgets
`m`.  Its conditional square then contains quadratic cross terms.  As the
partition generates the full remote algebra, the sector label becomes
measurable again and martingale convergence restores (6.4).  Thus

```text
finite quotient, then square     !=
exact square, then finite quotient.                    (6.7)
```

This is the probabilistic content behind the failure of the cross-graph
expansion.

The cancellation of one convex weight can be seen directly.  For a finite
remote partition `R={B}`, let

```text
p_(j,B)=remote(eta_j)(B),
p_B=sum_j alpha_j p_(j,B).                              (6.8)
```

The part of the finite conditional square in which two posterior selector
draws choose the same `j` has total mass

```text
c_R=sum_B sum_j alpha_j^2 p_(j,B)^2/p_B.               (6.9)
```

If a coarse atom sees every component with the same asymptotic frequency,
then `c_R` is of order `sum_j alpha_j^2`.  If `R` separates the mutually
singular supports, every nonnull atom belongs to one `j`, so

```text
p_B=alpha_j p_(j,B),
c_R=sum_j alpha_j=1.                                   (6.10)
```

The inverse atom mass in (6.9) is precisely where the apparently quadratic
weight becomes linear.  Uniform control of that denominator is lost as the
selector sectors are resolved.

## 7. The three limits and their only valid order

There are three independent parameters:

```text
M = first graph index in a convex block,
N = block length or, generally, s(alpha)^(-1),
l = partition refinement.                              (7.1)
```

For fixed `l`, finite-table convergence supplies `epsilon_l(M)->0`.  After
that, diffuse blocking supplies `s(alpha)->0`.  Finally, (3.9) permits
refinement.  The valid regularized Gram order is

```text
l outermost:
lim_(l->infinity) lim_(M->infinity, s(alpha)->0)
       A_(I,l)^*A_(I,l)=Q^*Q                         (7.2)
```

in the strong operator topology.  In this order, (4.9) says that the entire
limit comes from regularized off-diagonal terms.

For each fixed finite graph block, refinement first recovers its mutually
singular remote sectors and hence its exact relative square (6.4).  The
weights are then linear and its diagonal mass is at least `1/6`.  There is
no uniform estimate which exchanges this refinement with `M,N`.

The constants show both failures of uniformity:

```text
finite-table error amplification:
    k^(3/2)p_*^(-3/2) tau,                             (7.3)

two-remote-coordinate matching kernel:
    ||K_l tensor K_l||_infinity=p_*^(-2)               (7.4)
```

for an equal partition, with the evident `<=p_*^(-2)` form in general.
The graph threshold `M_l` in (4.12) may therefore grow arbitrarily with
`l`, and the kernel bound diverges on every nonatomic generating refinement.

Taking refinement first in order to expose literal graph compositions and
then importing the diffuse squared weights from (7.2) combines two
incompatible orders of limits.

## 8. Explicit off-diagonal-origin stress with all three parameters

Let `T` be the fair two-sided Bernoulli shift and put

```text
L_m=10^m,
gamma_m=(id,T^(L_m),T^(3L_m))_*mu,
bar gamma_m=(1/6)sum_sigma sigma_*gamma_m.             (8.1)
```

Every row is pairwise separated.  The six oriented remote gaps are

```text
+-L_m,       +-2L_m,       +-3L_m.                    (8.2)
```

They are distinct within one `m` and disjoint across different `m`.
Consequently the remote pair of any graph component identifies both `m`
and the permutation.  It then determines the anchor.  For every finite set
`I` and every probability weights,

```text
RS(sum_(m in I)alpha_m bar gamma_m)=Delta_mu.           (8.3)
```

In particular, for a uniform block of `N` symmetrized stages, the flattened
`6N` graph weights satisfy

```text
sum_(m,sigma)(1/(6N))^2=1/(6N)->0,                    (8.4)
```

while the exact relative square in (8.3) remains fully diagonal.

Now let `P_l` be the Bernoulli cylinder partition generated by coordinates
`[-l,l]`.  It has

```text
k_l=2^(2l+1)                                           (8.5)
```

equal atoms.  If `L_m>2l`, the three translated coordinate windows in
`(0,L_m,3L_m)` are disjoint.  Hence the `P_l^3` table of every permutation
component is **exactly product**, not merely asymptotically product.  The
finite relative square, tested on `P_l` endpoint functions, is therefore
product for every convex block supported on such `m`.

For a fixed finite block, however, `P_l` generates the full path algebra as
`l->infinity`, and (8.3) gives the diagonal.  On endpoint cylinder tests,

```text
lim_(l->infinity)
  lim_(M->infinity, N->infinity)
     RS_(P_l)(uniform block [M+1,M+N])
       =mu tensor mu,                                  (8.6)

lim_(M->infinity, N->infinity)
  lim_(l->infinity)
     RS_(P_l)(uniform block [M+1,M+N])
       =Delta_mu.                                      (8.7)
```

The `N` limit is harmless in both displays: in (8.6), once
`10^(M+1)>2l`, every summand has the exact product table uniformly in `N`;
in (8.7), every finite block already has exact square `Delta_mu`.

This example is mixing of all orders, so it is not a bad joining.  It is an
exact countermodel to the proposed interchange using literal off-diagonal
graphs of one fixed mixing automorphism.  No static joining surrogate is
involved.

## 9. Fixed bounded kernels already defeat deletion by mixing

The obstruction is visible before refinement.  In a Bernoulli shift take
two independent fair sign tracks `A_n,B_n` and choose pairs of orbit sites
`(a_i,b_i)` so that all displayed sites are distinct.  Put

```text
H_i=A_(a_i)B_(b_i),
K(s,t)=1+st=2 1_(s=t),
W_(ij)=K(A_(a_i),A_(a_j))K(B_(b_i),B_(b_j)).           (9.1)
```

For `i!=j`, independence gives

```text
0<=W_(ij)<=4,
E W_(ij)=1,
E H_iH_j=0,
E H_iH_j W_(ij)=1.                                    (9.2)
```

The last equality factors into two copies of

```text
E[ST(1+ST)]=1                                          (9.3)
```

for independent fair signs `S,T`.  With uniform weights on `1<=i<=N`,

```text
(1/N^2)sum_(i!=j)E H_iH_j W_(ij)=(N-1)/N->1,          (9.4)
```

while the unweighted off-diagonal average is zero and the diagonal weight is
`1/N`.  The kernel in (9.1) is exactly the product of the reproducing kernels
of two fixed two-atom partitions, pulled back along two orbit rows.

Thus even a uniform bound `4`, correct normalization, exact unweighted
mixing, pairwise-separated orbit sites, and vanishing diagonal weights do
not allow a moving regularized kernel to be replaced by `1`.

## 10. Why no uniformly bounded diagonal regularization exists

For an equal `k`-atom partition, the product matching density for two remote
coordinates is

```text
W_k=k^2 1_(both atom labels match).                    (10.1)
```

Under the independent product law,

```text
P(W_k!=0)=k^(-2),
E W_k=1,
||W_k||_infinity=k^2,
||W_k||_p=k^(2-2/p)       (1<p<infinity).              (10.2)
```

The family is not uniformly integrable: for every fixed `R`, once
`k^2>R`,

```text
E[W_k 1_(W_k>R)]=1.                                   (10.3)
```

This divergence is unavoidable, not an artefact of partitions.

### Lemma 10.1 (singular limits force loss of uniform integrability)

Let `D_l>=0`, `int D_l d(mu tensor mu)=1`, and suppose

```text
D_l(mu tensor mu) ->Delta_mu                           (10.4)
```

weakly on a nonatomic standard space.  Then `{D_l}` is not uniformly
integrable.  In particular it has no uniform `L^p` bound for any `p>1` and
no uniform `L^infinity` bound.

#### Proof

Uniform integrability would give a weakly compact subset of `L^1` by the
Dunford--Pettis theorem.  A subsequence would converge weakly in `L^1` to a
density `D`, and its measures would converge to `D(mu tensor mu)`, which is
absolutely continuous.  This contradicts the singularity of the diagonal
measure in (10.4).  QED.

The same proof applies to bounded positive-kernel approximations of graph
or relative diagonals.  A bound may be finite at every stage, but it cannot
be uniform in the refinement parameter needed to recover exact composition.

## 11. Strongest theorem and exact frontier

The strongest valid statement of the mechanism is the combination of
(4.9), (4.14), and Lemma 6.1:

> After any fixed finite regularization, diffuse convex blocks of the graph
> tables can be chosen to converge *-strongly to the joining channel.  Their
> formal diagonal Gram part tends to zero, while their regularized
> off-diagonal part converges to `Q^*Q`.  Before regularization, the same
> convex graph components occupy mutually singular remote sectors, so the
> exact relative square is affine in their weights and retains a positive
> diagonal component.

Hence strong convergence is available, but it proves no annihilation.  The
cross terms which survive are precisely the cost of forgetting the graph
selector at finite resolution.

To obtain `Q=0`, one would need a new origin-sensitive theorem providing all
of the following simultaneously:

```text
(i)   one common Hilbert realization of the raw graph channels;
(ii)  cross adjoint products equal to unweighted graph powers;
(iii) uniform control through a generating diagonal refinement;
(iv)  enough diffuse convexity to remove the literal diagonal.          (11.1)
```

Raw graph channels have (ii) only in their singular componentwise sectors,
where (i) and the quadratic weights fail.  Finite partitions give (i) and
diffuse quadratic weights, but replace (ii) by the matching formula (5.2),
and Lemma 10.1 rules out (iii) for generic diagonal kernels.  Asserting the
whole package would be a new order-three theorem, not a consequence of
mixing, symmetrization, Mazur convexification, or positivity.

## 12. Quantifier and provenance audit

1. **Homogeneous witness.**  Symmetrization preserves the coefficient only
   because the same fixed centered sign occurs in all three roles.  A typed
   alternating top tensor could cancel under symmetrization.
2. **Ordinary graph components.**  Every permutation of a finite row is
   normalized by one common translation and remains one graph joining of
   powers of the same `T`.
3. **Graph index.**  For each fixed partition, `M->infinity` is taken only
   after the finite table is frozen.  No rate is uniform in refinement.
4. **Block length.**  Diffuseness is exactly `sum alpha_m^2->0`.  Equation
   (4.9) shows that it removes only the formal diagonal part.
5. **Refinement.**  It is outermost in the valid strong limit (7.2).
   Refining first recovers the graph selector and changes quadratic weights
   to the affine law (6.4).
6. **Negative times.**  Only the three absolute differences in (1.1) and
   their signed permutations occur.  Every support and thinning statement
   is invariant under common translation and allows arbitrary signs.
7. **Uniform domination.**  A fixed partition has a finite kernel bound;
   Section 9 shows that this alone does not remove a moving kernel.  Across
   refinement, Section 10 proves that uniform integrability is impossible.
8. **Stress scope.**  The Bernoulli example is an actual family of separated
   off-diagonal graph joinings of one mixing action and tests the three limit
   interchange.  It is not presented as a counterexample to multiple
   mixing.
