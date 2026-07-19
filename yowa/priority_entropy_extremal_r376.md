# R-376 — Priority entropy extremization, the Jensen-gap obstruction, and graph provenance

## 0. Result

Fix a least failed order `r>=3`, an extreme nonproduct line cluster
`lambda in C_r(T) intersection Ext(K_r(T))`, and the ordered cube laws

```text
eta_(d,pi) in C_([r]^d)(T),             pi in S_d,
bar eta_d=1/d! sum_(pi in S_d) eta_(d,pi).             (0.1)
```

The construction and all limits in this note are those of R-361 and
R-365.  In particular, every `eta_(d,pi)` has an ordinary, unweighted,
pairwise-separated signed power-row realization at fixed `d`.  The main
conclusions of the entropy test are the following.

1. Put

   ```text
   P_d=conv{eta_(d,pi):pi in S_d}.                       (0.2)
   ```

   This is a finite-dimensional convex subset of the actual higher graph
   hull and of the common-line face `F_d(lambda)`.  Its only
   axis-permutation-invariant point is `bar eta_d`.  Thus there is no new
   symmetric choice inside the priority hull: the uniform priority
   average is forced before entropy is considered.
2. For every finite continuity partition `alpha` of `X`, let `Z_d` be the
   `alpha`-name of all `r^d` cells and let `Theta_d` be the uniform order.
   Then

   ```text
   H_(bar eta_d)(Z_d)
      =1/d! sum_pi H_(eta_(d,pi))(Z_d)
       +I(Theta_d;Z_d),                                  (0.3)

   1/d! sum_pi D(p_(d,pi)||q_d)
      =D(bar p_d||q_d)+I(Theta_d;Z_d),                   (0.4)
   ```

   where `q_d=(mu_alpha)^(tensor [r]^d)`.  The order laws are related by
   cell permutations, so their entropies and their relative entropies to
   `q_d` are equal.  Consequently `bar eta_d` maximizes finite-name
   entropy and minimizes finite-name relative entropy on `P_d`.  Strict
   concavity does **not** erase the priority: its gain is exactly the
   information by which the cells reveal it.  Equality in (0.3), or in
   (0.4), holds exactly when all the `alpha`-name chamber laws coincide.
3. A countable weighted sum of such finite-name entropies is continuous
   and strictly concave on `P_d`.  Its unique maximizer is again
   `bar eta_d`.  If a generating sequence is used, vanishing of all the
   Jensen gaps is equivalent to

   ```text
   eta_(d,pi)=eta_(d,sigma) for all pi,sigma.             (0.5)
   ```

   Thus the exact entropy statement which would erase the order is (0.5),
   i.e. equality of the different nested limits.  Extremization supplies
   the opposite inequality and gives no reason for equality.
4. The marked priority hierarchy is projectively consistent and retains
   every flag-correct forward and adjoint R-151 identity in its tested
   linear form.  The unmarked law retains all those identities in every
   orientation if (0.5) holds.  Without (0.5), a fixed-orientation
   residual receives the uncertified wrong-order chambers.  Entropy
   maximization does not make those residuals vanish.
5. Even (0.5) would only remove the posterior-priority problem.  It would
   not prove adjacent-face conditional independence, because that
   identity has not been proved in a marked ordered chamber.  At depth
   three, for adjacent planes `F,G` meeting in a line `E`, the exact
   obstruction is

   ```text
   I(F\E;G\E|E)
    =average_pi I_pi(F\E;G\E|E)
      +J_F+J_G-J_E-J_(F union G),                        (0.6)
   ```

   where the variables off `E` are finite partition names, the full
   intersection variable `X_E` is retained in the conditioning, and the
   `J`'s are the corresponding informations about `Theta_3`.  The unique ambient
   maximum-entropy gluing of fixed face laws is their relatively
   independent product over `E`, but that gluing is not known to remain
   in the actual power-graph hull.  This is a graph-fiber obstruction
   strictly narrower than a general appeal to missing face conditional
   independence.
6. Finite-name entropy, Kolmogorov--Sinai entropy, and relative entropy
   must not be conflated.  KS entropy is affine under the finite chamber
   mixture: the priority information is bounded by `log(d!)` on every
   orbit block and disappears after division by block length.  Hence KS
   entropy equality is automatic and says nothing about (0.5).
7. The entropy-selected point `bar eta_d` is licensed only in
   `K_([r]^d)(T)`, not in the unweighted cluster set
   `C_([r]^d)(T)`.  If two chambers differ, (0.1) explicitly makes it
   nonextreme in the graph-hull face, so Milman's theorem cannot restore
   unweighted provenance.  Deterministically alternating chamber
   approximants gives different subsequential limits, not their ordinary
   average.  Producing a deterministic selector whose graph laws converge
   to `bar eta_d` is exactly the additional assertion
   `bar eta_d in C_([r]^d)(T)` and is not a consequence of entropy.

The full-support two-chamber law of R-361 makes the direction of the
entropy effect exact: its uniform, unique entropy-maximizing mixture has
the **largest** commuting-square defect in the one-parameter priority
hull.  The cube-symmetric stress is likewise an entropy-maximizing orbit
average and still fails the square.  The R-365 Bernoulli projection shows
rigorously that these stresses, even after imposing the same extreme line
law, are outside the actual higher graph hull.  They therefore test the
entropy inference without pretending to settle the remaining
origin-specific possibility.

---

## 1. Topology and the three different entropy notions

### 1.1 Continuity of finite partition laws

Use a compact metrizable model of the standard probability space.  Choose
a finite partition

```text
alpha={A_1,...,A_k},       mu(partial A_j)=0,             (1.1)
```

and discard zero-measure atoms.  Such finite continuity partitions can be
chosen in a countable generating sequence.  For a finite cell set `V`,
write

```text
p_rho(a)=rho(product_(v in V) A_(a_v)),
a in [k]^V.                                               (1.2)
```

Every measure in the joining and graph hulls considered here has
one-coordinate marginal `mu`.  The boundary of the cylinder in (1.2) is
contained in the union of the coordinate pullbacks of the boundaries in
(1.1), and hence has zero mass under every such joining.  Portmanteau
therefore gives

```text
rho_n -> rho weakly  =>  p_(rho_n)(a)->p_rho(a)            (1.3)
```

for every `a`.  On the finite simplex,

```text
H(p)=-sum_a p(a)log p(a)                                 (1.4)
```

is continuous and strictly concave.  Thus finite-name entropy is both
upper and lower semicontinuous in the topology actually used below.

Let

```text
q(a)=product_(v in V) mu(A_(a_v)).                        (1.5)
```

All entries of `q` are positive.  Hence

```text
D(p||q)=sum_a p(a)log(p(a)/q(a))                         (1.6)
```

is continuous and strictly convex on the same simplex.  No semicontinuity
claim is made for a discontinuous arbitrary measurable partition; the
generating continuity partitions suffice.

For a countable generating sequence `(alpha_n)`, choose positive weights
`c_n` with

```text
sum_n c_n |V| log|alpha_n| < infinity.                   (1.7)
```

Then

```text
mathcal H_V(rho)=sum_n c_n H_(alpha_n^V)(rho)             (1.8)
```

converges uniformly, is continuous, and is strictly concave on any convex
set of measures: two different measures differ on a cylinder from the
generating algebra, hence on one of the finite laws in (1.8).

### 1.2 This is not KS entropy

All chamber laws are invariant for the diagonal action.  Let `beta` be a
finite partition of the cell process and let

```text
beta^[0,N)=join_(j=0)^(N-1) (T^V)^(-j) beta.             (1.9)
```

For a finite invariant mixture `rho=sum_theta w_theta rho_theta`, introduce
the invariant component label `Theta`.  The same chain rule as (0.3) gives

```text
H_rho(beta^[0,N))
 =sum_theta w_theta H_(rho_theta)(beta^[0,N))
   +I(Theta;beta^[0,N)),

0<=I(Theta;beta^[0,N))<=H(w).                           (1.10)
```

After division by `N`, the last term vanishes.  Thus the entropy rate of
every fixed `beta`, and consequently KS entropy under a finite invariant
decomposition, is affine.  Equality of KS entropies is automatic even when
the chamber measures are mutually singular.  We do not use upper
semicontinuity of KS entropy (which is unavailable for arbitrary systems).

For completeness, the passage from fixed partitions to KS entropy does
not exchange a supremum incorrectly.  The upper bound follows from
`h_rho(beta)=sum_theta w_theta h_(rho_theta)(beta)` for every `beta`.  For
the reverse bound, choose one near-maximizing finite partition
`beta_theta` for each of the finitely many components and use their common
refinement.  This proves

```text
h_rho(T^V)=sum_theta w_theta h_(rho_theta)(T^V)           (1.11)
```

with the usual extended-value interpretation.

The same warning applies to relative entropy **rates**: a finite hidden
label changes an `N`-block relative entropy by at most `H(w)`, so the gap
vanishes per unit time.  Equations (0.3)--(0.4) concern one finite
partition law on a finite cube, not a dynamical entropy rate.

---

## 2. Entropy on the actual finite priority hull

Fix `d` and put `V_d=[r]^d`.  Axis permutations act on `V_d`, on the
joining hull, and transitively on the total orders.  R-361 gives

```text
sigma_* eta_(d,pi)=eta_(d,sigma pi).                    (2.1)
```

R-365 gives

```text
eta_(d,pi) in C_(V_d)(T),
P_d subset F_d(lambda) subset K_(V_d)(T).                (2.2)
```

If `h` is the line functional exposing the nonproduct maximizing face
used to choose `lambda`, then

```text
A_d(rho)=sum_(complete lines ell) h(L_ell rho)           (2.3)
```

has its same maximal value on every point of `P_d`.  Thus priority
averaging does not lose the fixed exposed top **value**.  The exact line
fiber uses `L_ell rho=lambda`; it does not require `lambda` itself to be an
exposed point.

### Proposition 2.1 (the unique symmetric point)

`bar eta_d` is the only axis-permutation-invariant point of `P_d`.

#### Proof

For any `rho in P_d`, average its orbit over `S_d`.  By transitivity on
the vertices and affinity,

```text
1/d! sum_(sigma in S_d) sigma_*rho=bar eta_d.            (2.4)
```

If `rho` is invariant, the left side is `rho`.  QED.

### Proposition 2.2 (entropy chooses the barycenter, not equality)

For every continuity partition `alpha`, `bar eta_d` maximizes
`H_(alpha^V_d)` and minimizes `D(.||q_d)` on `P_d`.  More precisely, if
`rho in P_d`, then

```text
H(bar p_d)>=H(p_rho),          D(bar p_d||q_d)<=D(p_rho||q_d). (2.5)
```

Equality in the first or second inequality holds exactly when every
axis-permuted finite law of `rho` is the same.  The aggregate functional
`mathcal H_(V_d)` has `bar eta_d` as its unique maximizer on `P_d`.

#### Proof

Apply concavity of `H` and convexity of `D` to (2.4).  Both functionals
are invariant under cell relabeling, and `q_d` is invariant.  Their strict
equality cases on the finite simplex give the first assertion.  For
`mathcal H_(V_d)`, equality at every summand forces equality of the
measures by the generating property, and Proposition 2.1 identifies the
maximizer.  QED.

Now use the particular decomposition (0.1).  On the marked space let
`Theta_d` be uniform on `S_d` and

```text
Law(Z_d|Theta_d=pi)=p_(d,pi).                            (2.6)
```

The chain rule gives

```text
H(bar p_d)=1/d! sum_pi H(p_(d,pi))+J_(d,alpha),

J_(d,alpha)=I(Theta_d;Z_d)
 =1/d! sum_pi D(p_(d,pi)||bar p_d).                      (2.7)
```

The relative-entropy chain rule gives

```text
1/d! sum_pi D(p_(d,pi)||q_d)
 =D(bar p_d||q_d)+J_(d,alpha).                           (2.8)
```

This `J_(d,alpha)` is the **priority Jensen gap**.  It is zero exactly
when all chamber `alpha`-laws coincide.  It is positive precisely when
the finite cell array statistically reveals which order of nested limits
was used.  Thus entropy maximization makes the symmetric point favorable
by adding `J`; it does not prove `J=0`.

### 2.1 Convex-hull membership is not unweighted provenance

Every vertex of `P_d` is in the unweighted cluster set `C_(V_d)(T)`, but
only

```text
bar eta_d in K_(V_d)(T)                                 (2.9)
```

is licensed.  If two vertices differ, (0.1) is a nontrivial decomposition
inside the common-line face.  Hence `bar eta_d` is not extreme there and
Milman's inclusion `Ext(K_(V_d)(T)) subset C_(V_d)(T)` does not apply.

The choices which favor unweighted provenance point the wrong way.
Minimizing a concave entropy, or maximizing the convex functional
`D(.||q_d)`, admits an extreme maximizer and can therefore select a graph
vertex.  But strictness says that a nontrivial orbit barycenter has lower
relative entropy and higher entropy than its vertices; no symmetry or
projective compatibility of the selected extreme point follows.

Nor is there a deterministic priority selector hidden in (0.1).  If one
chooses scale tuples successively close to two different chamber limits
and uses both choices infinitely often, the resulting graph laws have the
two chamber laws as distinct subsequential limits and do not converge.
Frequencies would produce a Cesaro barycenter, not an ordinary one.  A
random selector fixed across all cells is an invariant label and destroys
mixing on the selector extension; independent Bernoulli coordinates do
not provide one common label.  Allowing the exponent to depend on the
source point would no longer be a power graph.  Any successful different
deterministic diagonal whose laws tend to `bar eta_d` would prove the new
origin statement `bar eta_d in C_(V_d)(T)`; finite entropy and compactness
do not provide it.

This is also a finite-group fixed-point obstruction.  The compact set

```text
C_(V_d)(T) intersection F_d(lambda)                      (2.10)
```

is axis-permutation invariant but need not be convex.  At depth two its
known part may consist, as far as the available theorems say, of two
points `eta_12,eta_21` interchanged freely by the axis swap.  A compact
nonconvex `S_2`-space need not have a fixed point.  Convexification creates
the fixed point `bar eta_2`, but at exactly the cost of unweighted
provenance.  A symmetric entropy objective has the same value on a free
orbit and cannot select one orbit point uniquely.  A deterministic
priority selector therefore requires new structure of the unweighted
cluster set, such as an origin-specific fixed-point theorem; it is not a
refinement of strict concavity.

---

## 3. The `3 by 3` square and depth three

Take `r=3` and use the same finite continuity partition `alpha` at every
cell.

### 3.1 Two orders on the square

At depth two there are

```text
eta_12, eta_21 on X^[3]^2,
bar eta_2=(eta_12+eta_21)/2.                            (3.1)
```

Let `Z_2` be the nine-cell name.  Since the two laws are axis swaps,

```text
H_(eta_12)(Z_2)=H_(eta_21)(Z_2)=:h_2,

H_(bar eta_2)(Z_2)=h_2+J_2,
J_2=I(Theta_2;Z_2)
   =1/2 D(p_12||bar p_2)+1/2 D(p_21||bar p_2).           (3.2)
```

For every complete row or column `ell`,

```text
Law(Z_ell|Theta_2=12)=Law(Z_ell|Theta_2=21)=lambda_alpha,
I(Theta_2;Z_ell)=0.                                    (3.3)
```

Thus the exposed line constraints see none of `J_2`: the priority can be
encoded only in a genuinely two-dimensional interaction.

There is one positive conditional-entropy equality on the square.  A
complete row and column through the same cell have the order-independent
R-235 star law and are conditionally independent over the **full** center
variable.  If `U_1,U_2` are finite names of the two remote arms and `X_c`
is the full common cell, then

```text
H(U_1,U_2|X_c)=H(U_1|X_c)+H(U_2|X_c),
I(U_1;U_2|X_c)=0.                                      (3.4)
```

The entire marked star law is independent of `Theta_2`, so (3.4) does not
control the other four cells of the square and does not force `J_2=0`.
It would be invalid to replace `X_c` by the coarse name `alpha(X_c)`:
coarsening a conditioning variable can create dependence.

### 3.2 Six orders at depth three

At depth three,

```text
bar eta_3=1/6 sum_(pi in S_3) eta_(3,pi),
H_(bar eta_3)(Z_3)=h_3+J_3,                            (3.5)
```

where all six component entropies equal `h_3` and
`J_3=I(Theta_3;Z_3)`.  Restrict to a literal `3 by 3` face `F`.  The
conditional face law depends on `Theta_3` only through the induced order
`Theta_F` of its two remaining axes.  Hence

```text
Theta_3 -> Theta_F -> Z_F,
I(Theta_3;Z_F)=I(Theta_F;Z_F)=J_2.                      (3.6)
```

Since `Z_F` is a function of `Z_3`, the chain rule gives the exact
projective monotonicity

```text
J_3=J_2+I(Theta_3;Z_3|Z_F)>=J_2.                       (3.7)
```

Projective inverse limits therefore do not wash out hidden order.  They
can accumulate additional information about ranks which was not visible
on a smaller face.

Now let `F` and `G` be adjacent coordinate planes and let `E=F intersection
G`, a complete three-cell line.  Let `A` and `B` be arbitrary finite
partition names of the exclusive cells in the two faces, but retain the
full intersection array as the conditioning variable:

```text
A=phi(X_(F\E)),       B=psi(X_(G\E)),       C=X_E.       (3.8)
```

For any law,

```text
H(A,B|C)=H(A|C)+H(B|C)-I(A;B|C).                       (3.9)
```

Thus the relatively independent product is the unique ambient coupling
of fixed full `F`- and `G`-face marginals which attains equality in (3.9)
simultaneously for all finite `phi,psi`:

```text
rho_F tensor_(rho_E) rho_G,                             (3.10)
```

and simultaneous equality is exactly adjacent-face conditional
independence over the full intersection sigma-algebra.

Apply the entropy chain rule separately to the four terms of the
conditional mutual information.  With

```text
J_F=I(Theta_3;A,C),       J_G=I(Theta_3;B,C),
J_E=I(Theta_3;C),         J_(F union G)=I(Theta_3;A,B,C), (3.11)
```

one obtains

```text
I_(bar eta_3)(A;B|C)
 =1/6 sum_pi I_(eta_(3,pi))(A;B|C)
   +J_F+J_G-J_E-J_(F union G).                         (3.12)
```

Here `J_E=0` because every chamber has the same full line law.  The face
law depends only on its induced two-axis order, so `J_F` and `J_G` are the
corresponding depth-two priority informations.  When `phi` and `psi` are
chosen symmetrically, axis symmetry makes them equal; call their common
value `tilde J_2`.  Therefore

```text
I_(bar eta_3)(A;B|C)
 =average_pi I_pi(A;B|C)+2 tilde J_2-J_(F union G).     (3.13)
```

If chamberwise adjacent-face conditional independence were available,
the remaining term would be exactly the redundancy of the two face
signals about the hidden priority.  It need not vanish merely because the
average face marginals match.  In the actual ordered hierarchy even the
first term in (3.13) has not been proved zero.

The graph-specific entropy obstruction is now precise.  Formula (3.10)
is an allowed probability gluing, but relative independent gluing is not
known to map the restrictions of `K_([3]^3)(T)` back into that graph hull.
Maximizing the conditional entropy in (3.9) over the smaller graph-hull
fiber need not attain the ambient upper bound.  Proving attainment for all
finite `phi,psi` would be an origin-preserving relative-product closure
theorem, not a consequence of strict concavity.  This use of the full
`X_E` also prevents the common error of inferring a full commuting square
from conditional independence over only a coarse finite name of `E`.

---

## 4. The forward/adjoint identities and the marked priority

The operator notation in R-151 depends nonlinearly on the underlying
measure, but every forward or adjoint identity can be tested against
bounded cylinder functions and written as equality of two integrals at
successive depths.  For a fixed flag `pi` and a test `u`, denote its
affine residual by

```text
L_(pi,u)(rho_d,rho_(d-1)).                              (4.1)
```

The ordered construction gives

```text
L_(pi,u)(eta_(d,pi),eta_(d-1,pi|[d-1]))=0.              (4.2)
```

On the marked law this remains a valid linear identity after multiplication
by `1_{Theta_d=pi}`.  Axis deletion restricts the priority order, so these
marked identities form a projectively consistent symmetric package.

After deleting the mark, only linear averaging is licensed.  At depth two,
for the orientation `12`,

```text
L_(12,u)(bar eta_2,lambda)
 =1/2 L_(12,u)(eta_21,lambda),                          (4.3)
```

because only the `eta_12` term is known to vanish.  The swap gives the
analogous formula in the other orientation; it gives no cancellation.  At
depth three a full-flag residual of `bar eta_3` is the average of six
residuals, only the correctly ordered summand being certified by (4.2).

If all the Jensen gaps vanish on a generating sequence, (0.5) holds.
Then the common unmarked law satisfies (4.2) for every flag, and all the
linear forward/adjoint identities descend.  This is a valid sufficient
theorem.  It does not prove adjacent-face conditional independence: that
projection identity is nonlinear in the law and is not among the known
flag identities.  If chamberwise face conditional independence were also
proved, (0.5) would make it survive deletion of the priority by the R-361
posterior-covariance lemma.

Thus the entropy route has two logically separate equality requirements:

```text
(E1) J_(d,alpha_n)=0 for every d,n       (order erasure),
(E2) I_(eta_(d,pi))(F\E;G\E|E)=0         (marked face square). (4.4)
```

Neither follows from maximizing finite entropy.  KS entropy cannot even
detect (E1).

---

## 5. Exact finite stresses

### 5.1 The two-chamber law: entropy maximizes the defect

For fair signs `A,B,C`, `0<t<1`, and `theta in {+1,-1}`, recall

```text
P_theta(a,b,c)
 =1/8(1+t theta ac)(1-t theta bc).                      (5.1)
```

Let `h_b(p)=-p log p-(1-p)log(1-p)`.  Conditional on `(C,Theta)`, the
signs `A,B` are independent, each with bias of absolute value `t`, so

```text
H(P_theta)=log 2+2h_b((1+t)/2).                         (5.2)
```

The fair mixture is

```text
bar P(a,b,c)=1/8(1-t^2ab),                              (5.3)
```

and hence

```text
H(bar P)=2log 2+h_b((1-t^2)/2),                         (5.4)

I(Theta;A,B,C)
 =log 2+h_b((1-t^2)/2)-2h_b((1+t)/2)>0.                 (5.5)
```

Positivity in (5.5) also follows immediately from `P_+!=P_-`.

More generally give `P_+` weight `q` and put `m=2q-1`.  The mixture is

```text
P_q(a,b,c)=1/8[1-t^2ab+tm c(a-b)].                      (5.6)
```

It satisfies

```text
E(A|C)=tmC,       E(B|C)=-tmC,
E(AB|C)=-t^2,

Cov(A,B|C)=-t^2(1-m^2)=-4t^2q(1-q).                    (5.7)
```

The map `q -> H(P_q)` is strictly concave and symmetric about `1/2`, so
its unique maximum is `q=1/2`.  At the two extreme chambers the
conditional-independence defect is zero; at the entropy-maximizing
barycenter its magnitude is the maximum `t^2`.  Relative entropy to the
uniform law is uniquely minimized at the same defective barycenter.

The padded three-cube law of R-361 has the same calculation with `A,B,C`
equal to edge parities.  Every component is full support and has the marked
adjacent-face square, while the entropy-maximizing unmarked law has

```text
I(F\E;G\E|E)
 =1/2[(1+t^2)log(1+t^2)+(1-t^2)log(1-t^2)]>0.           (5.8)
```

### 5.2 The fully cube-symmetric stress

Let `chi_(ij,b)` be the six diagonal-plane characters from R-361 and

```text
dQ_epsilon/dm=1+epsilon sum_(i<j,b) chi_(ij,b),
0<|epsilon|<1/6.                                       (5.9)
```

This law is the uniform cube-automorphism orbit average of the one-plane
law `1+6epsilon chi_(12,1)`.  Consequently it is the entropy-maximizing
symmetric point of that finite orbit hull.  It has every proper
coordinate face product, yet for the adjacent faces detected by the
parities `f,g`,

```text
I(f;g|E)
 =1/2[(1+epsilon)log(1+epsilon)
      +(1-epsilon)log(1-epsilon)]>0.                    (5.10)
```

So priority symmetry and entropy maximality do not imply a cubic-coupling
square even in a full-support finite law.

### 5.3 Exact graph-hull check

The laws in Sections 5.1--5.2 are static probability stresses and are not
points of the genuine priority graph hull supplied by R-365.  The stronger
stationary R-365 stress makes this failure rigorous while retaining the
line condition.  Tensor the genuine ordered carrier with a Bernoulli shift
and the process version of (5.1).  Every complete line in both chambers is

```text
Lambda=lambda tensor beta^r,                            (5.11)
```

an extreme point of the actual line graph hull (and exposed if `lambda`
is exposed).  Thus all the ambient common-line and exposed-fiber
constraints are met.  Nevertheless the Bernoulli cube marginal is
nonproduct.  Every separated power-graph cluster of the Bernoulli factor,
and every convex combination of such clusters, has product cube marginal.
Therefore the stress lies outside `K_([r]^3)(T times sigma)`.

The same argument applies to the cube-symmetric stress: on a Bernoulli
base the higher graph hull has product Bernoulli marginal, whereas (5.9)
has a nonzero diagonal-plane character.  These models do not refute a
new origin-specific theorem.  They prove that entropy, exposed line
constraints, full support, symmetry, and even componentwise face
conditional independence do not supply that theorem.

### 5.4 Relation to the earlier mechanisms

The entropy calculation sharpens, rather than bypasses, the earlier
boundaries.

* R-152's common-order covariance is the second-moment version of the same
  hidden-label phenomenon.  Independent priorities on different slabs
  remove the covariance but destroy the one common sum-grid; finite
  entropy records the common label as `J_(d,alpha)`.
* R-273 identifies the Hessian of relative entropy with the posterior
  contraction `C^*C` and shows that strict soft spectral values persist.
  Equations (2.7)--(2.8) likewise have no endpoint quantization: a positive
  Jensen gap is compatible with strict softness.
* R-323 licenses convexification inside the closed graph hull but not
  relative-independent gluing or conditional squaring inside the
  unweighted cluster class.  Entropy maximization (equivalently, relative-
  entropy minimization with fixed one-cell marginals) selects the convex
  barycenter, whereas Choquet/extreme selection can recover unweighted
  provenance; the two selections point in opposite directions.
* R-361 supplies the posterior covariance and finite stresses; (3.12) is
  its conditional-mutual-information chain rule.  R-365 supplies actual
  graph-hull membership of every chamber and shows why the average has
  only convex provenance.
* R-372's finite-name entropy capacity permits exponentially many
  replicated strict-soft blocks.  Its full forward/adjoint package belongs
  to a distinguished ordered hierarchy and cannot be transferred to the
  symmetric barycenter until the Jensen gaps vanish.

---

## 6. Projective and signed-time audit

1. The family `(bar eta_d)` is projectively consistent because every order
   on `d-1` axes has exactly `d` extensions to an order on `d` axes.  It is
   the unique symmetric family inside the finite priority hulls.
2. Each chamber is first obtained as its own ordinary fixed-depth diagonal.
   Entropy and the finite average are applied only afterward.  No two
   nested limits are exchanged, and no convex average is called an
   ordinary graph cluster.
3. A depthwise entropy maximizer in the larger face `F_d(lambda)` need not
   project to an entropy maximizer at depth `d-1`: the conditional entropy
   of the deleted cells depends on the extension.  One may maximize a
   weighted strictly concave functional on the compact inverse-limit set
   to obtain a unique compatible symmetric point, but the result depends
   on the weights and does not create the R-151 identities or relative
   product closure.  Inside the priority hull that construction simply
   returns `(bar eta_d)`.
4. The exposed top functional is retained linearly throughout, but the
   entropy-selected barycenter generally has only convex-hull provenance.
   The ordered vertices retain unweighted provenance but not simultaneous
   symmetry.  No deterministic priority selector bridging those two
   properties has been obtained.
5. All original time rows may be negative and interlaced.  The entropy
   argument only sees the already-constructed chamber measures; its
   provenance uses exactly the pairwise absolute separation proved in
   R-365.  It introduces no positive-time order and no rate of mixing.
6. The priority Jensen gaps

   ```text
   J_(d,alpha)=I(Theta_d;Z_d)                            (6.1)
   ```

   are the exact narrower obstruction left by this route.  Proving their
   vanishing from unweighted cyclic graph origin would prove equality of
   all finite ordered nested limits.  Even then a separate marked
   adjacent-face identity, or an origin-preserving relative-product
   theorem, is needed for a cubic coupling.

**Status.**  Completed entropy/fiber and provenance audit.  Strict finite
entropy gives a canonical projectively compatible symmetric barycenter,
but it favors rather than removes statistically visible priority.  KS
entropy is blind to the issue, relative entropy gives the same Jensen gap
with the opposite sign, and the selected point lacks unweighted
off-diagonal provenance unless a new deterministic selector theorem is
proved.  No unrestricted order descent is claimed.
