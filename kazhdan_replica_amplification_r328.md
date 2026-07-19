# R-328 — Kazhdan amplification on conditional replicas, typed-rematching rigidity, and the monomial boundary

## 0. Scope and verdict

Let `r=s+1>=3` be a least failed mixing order, and let

```text
x |-> eta_x in Prob(Y_1 times ... times Y_s)                 (0.1)
```

be the equivariant proper-product row kernel supplied by the audited
fixed-anchor replica theorem of R-108.  This note tests a nonamenable
amplification which is different from the affine lattice-shear proposal
audited in R-168.  We index the conditionally iid replicas by the property-
`(T)` group `Gamma=SL_3(Z)` itself.  Left translation of replica labels is
then an honest probability-preserving `Gamma`-action, all group relations
hold literally, and the elementary matrices give one fixed Kazhdan set.

There is a complete exact answer for this action.

1. Its invariant sigma-algebra is exactly the fixed anchor algebra.  If
   `kappa>0` is a Kazhdan constant, then

   ```text
   dist_2(F,L2(X))
      <= kappa^(-1) max_(a in Q)||F o R_(a^(-1))-F||_2.       (0.2)
   ```

   Finite-replica decoders of the directing kernel are uniformly almost
   invariant, but their invariant limits are precisely the already known
   anchor secrets.  The property-`(T)` projection is conditional
   expectation onto the anchor; it does not put the secret in a proper role
   coalition.
2. The centered one-row residuals form an exact copy of the left regular
   representation.  After their invariant conditional mean is removed,
   there are no almost invariant vectors.  Averaging many rows becomes
   almost invariant only because its noninvariant norm tends to zero.
3. A type-preserving permutation of the individual role/replica cells
   preserves the conditional-replica law only if the same permutation is
   used in every role.  Thus every honest group action obtained from
   rolewise label permutations collapses to the diagonal replica action.
   Any generator which rematches one role has a fixed nonzero anchored
   moment defect and is not measure preserving.
4. Adding deterministic powers of the original transformation does not
   move the invariant anchor.  For the natural monomial class, invariance
   forces every row exponent to equal the one common anchor exponent.  The
   common exponent is a homomorphism `Gamma->Z`, hence is zero for a
   property-`(T)` group.  On independent regular tracks, every integer
   monomial cocycle is instead a coboundary and is conjugate to the pure
   replica-label shift; the common secret has then been lost.
5. In the noisy XOR kernel, swapping one role between two replicas changes
   the Hellinger square-root vector by exactly `|theta|`.  At the hard
   tensor-parity endpoint the squared displacement is one.  At the
   independent-track endpoint it is zero, but so is the top defect.

Consequently the property-`(T)` premise can be obtained, and its Kazhdan
projection can be computed exactly, but the projection retains rather than
descends the full-role secret.  The generator needed for descent is a
non-diagonal typed rematching; its failure is not a missing Steinberg
calculation but a proved failure of measure preservation.  This route gives
no order reduction.

All statements below are static consequences of the ordinary R-108
replica limit.  They neither replace ordinary convergence by Cesaro
convergence nor assert that an abstract stress kernel is an off-diagonal
cluster.

---

## 1. Audited input and a pure top witness

Let `(X,B,mu,T)` be a nontrivial mixing probability automorphism.  For
`i=1,...,s`, let `(Y_i,C_i,nu_i,S_i)` be standard probability systems, put

```text
Y=product_(i=1)^s Y_i,       nu=product_i nu_i,
S=product_i S_i,                                           (1.1)
```

and suppose that the measurable kernel (0.1) satisfies

```text
eta_(Tx)=S_*eta_x,                                         (1.2)
(eta_x)_I=product_(i in I)nu_i       for every proper I,   (1.3)
integral_X eta_x dmu(x)=nu.                                (1.4)
```

For a least-order bad off-diagonal cluster these are exactly the R-108
identities, after passing to a fixed finite symbolic coding and then to the
full name algebra.  The ordinary conditionally iid finite-replica limits
are

```text
mu(dx) product_(a=1)^N eta_x(dy^a).                        (1.5)
```

Nonproductness and the Hoeffding decomposition give bounded centered
functions

```text
f_i in L-infinity(nu_i),       integral f_i dnu_i=0,
H(y)=product_(i=1)^s f_i(y_i),
q(x)=integral_Y H(y)deta_x(y),                             (1.6)
```

such that `q!=0` in `L2(mu)`.  We normalize `||f_i||_infinity<=1`.
Equations (1.3)--(1.4) imply

```text
integral q dmu=0.                                          (1.7)
```

In particular, the kernel-valued map `x|->eta_x` is nonconstant.

Let `I` be any countably infinite replica-label set.  The infinite
conditional-replica law is

```text
rho_I(dx,d(y_g)_(g in I))
 =mu(dx) product_(g in I)eta_x(dy_g).                       (1.8)
```

For every proper role set `J proper subset [s]`, (1.3) gives the exact
processwise secrecy identity

```text
Law_(rho_I)(x,(y_(g,J))_(g in I))
 =mu tensor (nu_J)^(tensor I).                             (1.9)
```

Thus the anchor is independent of all replicas of every proper role
coalition.

---

## 2. An honest property-`(T)` action on the replica hierarchy

Take

```text
Gamma=SL_3(Z),
Q={E_ij(1),E_ij(-1):1<=i!=j<=3}.                            (2.1)
```

The elementary matrices in `Q` generate `Gamma`.  Kazhdan's theorem says
that `SL_3(Z)` has property `(T)`; therefore there is a constant
`kappa=kappa(Q)>0` such that, for every unitary representation `pi` of
`Gamma` and every vector `v` orthogonal to its invariant vectors,

```text
max_(a in Q)||pi(a)v-v|| >= kappa||v||.                     (2.2)
```

No numerical value of `kappa` is used.

Index (1.8) by `I=Gamma`.  For every `a in Gamma`, define

```text
R_a(x,(y_g)_g)=(x,(y_(a^(-1)g))_g).                         (2.3)
```

### Proposition 2.1 (relations and measure preservation)

The transformations `(R_a)_(a in Gamma)` form a probability-preserving
action of `Gamma` on `(X times Y^Gamma,rho_Gamma)`:

```text
R_a R_b=R_(ab),          R_e=Id,        (R_a)_*rho_Gamma=rho_Gamma.
                                                                  (2.4)
```

#### Proof

At output label `g`, the composition reads the input label

```text
b^(-1)a^(-1)g=(ab)^(-1)g,
```

which proves the group relations.  Conditional on `x`, all coordinates
`y_g` have the same law `eta_x` and are independent.  The map
`g|->a^(-1)g` is a bijection, so it preserves the conditional product in
(1.8), and it fixes the `mu`-distributed anchor.  This proves (2.4).  QED.

Let `pi(a)F=F o R_(a^(-1))` be the Koopman representation.

### Proposition 2.2 (the invariant algebra is the anchor)

One has

```text
L2(rho_Gamma)^Gamma=L2(X,mu).                              (2.5)
```

Equivalently, the invariant sigma-algebra of (2.3) is the completed anchor
sigma-algebra.

#### Proof

Every anchor function is fixed.  Conversely, let `F` be invariant and put

```text
F_0=F-E(F|x).                                             (2.6)
```

Then `F_0` is invariant and has conditional mean zero.  It suffices by
truncation to treat bounded `F_0`.  Given `epsilon>0`, choose a bounded
cylinder `C`, depending on `x` and the rows in a finite set
`K subset Gamma`, such that

```text
||F_0-C||_2<epsilon.                                      (2.7)
```

Replace `C` by `C-E(C|x)`; this at most doubles the error and gives
`E(C|x)=0`.  Since `Gamma` is infinite, choose `a in Gamma` with

```text
aK intersection K=empty.                                 (2.8)
```

Indeed, the forbidden set is the finite set `KK^(-1)`.  Conditional on
`x`, the cylinders `C` and `pi(a)C` depend on disjoint iid row sets and
have conditional mean zero.  Hence

```text
<C,pi(a)C>=0.                                             (2.9)
```

Invariance of `F_0` and (2.7) imply

```text
||F_0||_2^2=<F_0,pi(a)F_0>
```

differs from the right side of (2.9) by at most
`2||F_0||_2(2epsilon)+(2epsilon)^2`.  Letting `epsilon` tend to zero gives
`F_0=0`.  QED.

Combining (2.2) and (2.5) gives the promised exact Kazhdan estimate.

### Corollary 2.3 (relative Kazhdan inequality)

For every `F in L2(rho_Gamma)`,

```text
||F-E(F|x)||_2
 <=kappa^(-1) max_(a in Q)||pi(a)F-F||_2.               (2.10)
```

This is an honest fixed-group, fixed-Kazhdan-set statement.  It does not
use any affine invariance of an off-diagonal graph law.

---

## 3. What Kazhdan projection does to finite replica decoders

Let

```text
K(x)=eta_x                                                 (3.1)
```

be the directing kernel.  By the conditional strong law, `K(x)` is
measurable from the countable row family.  In particular, if
`Z=zeta(K(x))` is a sign-valued finite kernel factor, there are sign-valued
decoders `D_n`, each depending on finitely many rows, for which

```text
epsilon_n=rho_Gamma{D_n!=Z}->0.                            (3.2)
```

The choice of the finite row sets is immaterial.

### Proposition 3.1 (uniform generator defect)

For every `a in Gamma`, and hence uniformly for `a in Q`,

```text
||pi(a)D_n-D_n||_2<=4 sqrt(epsilon_n).                     (3.3)
```

Moreover,

```text
||D_n-E(D_n|x)||_2
 <=4 kappa^(-1)sqrt(epsilon_n),                            (3.4)
E(D_n|x)->Z in L2(mu).                                     (3.5)
```

#### Proof

The anchor function `Z` is fixed by every `pi(a)`.  Since two signs differ
by two,

```text
||D_n-Z||_2=2 sqrt(epsilon_n).                             (3.6)
```

The triangle inequality and unitarity give

```text
||pi(a)D_n-D_n||_2
 <=||pi(a)(D_n-Z)||_2+||D_n-Z||_2,
```

which is (3.3).  Equation (3.4) follows from Corollary 2.3.  Conditional
expectation is an `L2` contraction, so (3.6) also gives (3.5).  QED.

Thus property `(T)` does produce an invariant vector from the decoder, but
the vector is exactly the already known secret `Z(K(x))`.  Formula (1.9)
shows that a nonconstant such `Z` cannot be measurable with respect to all
replicas of a proper role coalition: it is independent of that coalition.
The Kazhdan projection therefore goes in the wrong direction for an order
drop.  It returns the full-role secret to the anchor instead of placing it
in fewer than `s` roles.

The estimate does not improve if the decoder is symmetrized over a large
set of labels.  Its almost invariance under a generator whose translate is
nearly disjoint is explained by (3.6): both decoders estimate the same
fixed invariant anchor variable.  No Følner property of the label set is
being obtained.

---

## 4. The centered replica sector is exactly regular

For `g in Gamma`, write

```text
H_g=H(y_g),                 zeta_g=H_g-q(x),
sigma^2=integral_X Var_(eta_x)(H)dmu(x).                 (4.1)
```

If `sigma=0`, one complete row already determines the top statistic
`q(x)`; this is the hard one-row endpoint.  The calculation below includes
that degenerate case.

### Proposition 4.1 (regular-representation embedding)

For every finitely supported scalar family `(c_g)`,

```text
||sum_g c_g zeta_g||_2^2=sigma^2 sum_g|c_g|^2,            (4.2)
pi(a)(sum_g c_g zeta_g)=sum_g c_g zeta_(ag).              (4.3)
```

Consequently, when `sigma>0`, the closed span of the `zeta_g` is a copy of
the left regular representation of `Gamma`.  In particular,

```text
max_(a in Q)||pi(a)F-F||_2>=kappa||F||_2                 (4.4)
```

on this span, and for every `a!=e`,

```text
||zeta_(ag)-zeta_g||_2=sqrt(2)sigma.                       (4.5)
```

#### Proof

Conditional on `x`, distinct complete rows are independent and each
`zeta_g` has conditional mean zero.  All cross terms in (4.2) therefore
vanish; integrating the diagonal conditional variances gives (4.2).
Equation (4.3) follows directly from the label action.  The Kazhdan
inequality gives (4.4).  Formula (4.5) is the two-term case of (4.2).  QED.

For a finite set `F subset Gamma`, the unnormalized empirical average has

```text
||(1/|F|)sum_(g in F)H_g-q||_2=sigma/sqrt(|F|).           (4.6)
```

Its displacement under every fixed generator is at most
`2sigma/sqrt(|F|)`, even if the symmetric difference of `F` and `aF` has
positive density.  This is not an almost invariant unit vector in the
regular sector: after normalization by its norm, (4.4) applies.  The
unnormalized average is almost invariant only because it converges to the
anchor invariant `q`.

---

## 5. Typed role rematching is not a symmetry

Let `I` be any infinite set and let

```text
sigma_i:I->I,              i=1,...,s,                    (5.1)
```

be bijections.  Define the type-preserving cell permutation

```text
C_sigma(x,(y_g)_g)=(x,(z_g)_g),
(z_g)_i=(y_(sigma_i(g)))_i.                              (5.2)
```

The map is a measurable bijection of the underlying standard product
space.  It need not preserve `rho_I`.

### Theorem 5.1 (typed-rematching rigidity)

Under (1.2)--(1.7),

```text
(C_sigma)_*rho_I=rho_I
       if and only if
sigma_1=...=sigma_s.                                    (5.3)
```

#### Proof

The reverse implication is conditional iid exchangeability.  For the
forward implication, fix `g in I`.  Under `rho_I`,

```text
E(H_g|x)=q(x),
E[conjugate(q(x))H_g]=||q||_2^2>0.                      (5.4)
```

After (5.2), the same output test becomes

```text
product_(i=1)^s f_i((y_(sigma_i(g)))_i).                (5.5)
```

If the labels `sigma_i(g)` are not all equal, partition the role set by
equality of those labels.  Every nonempty block is a proper role set.
Conditional independence of distinct rows and (1.3), together with the
centering of every `f_i`, makes the conditional expectation of (5.5)
equal to zero.  Hence its anchored moment against `conjugate(q)` is zero,
contradicting preservation of (5.4).  Therefore

```text
sigma_1(g)=...=sigma_s(g)
```

for every `g`.  Since `g` was arbitrary, all the bijections coincide.
QED.

### Corollary 5.2 (classification of permutation group actions)

Let `G` be any group, and for each role let

```text
phi_i:G->Sym(I)                                           (5.6)
```

be a permutation representation.  The induced typed coordinate action on
`rho_I` is probability preserving if and only if

```text
phi_1(g)=...=phi_s(g)       for every g in G.             (5.7)
```

Thus this conclusion is not special to property `(T)`: every honest
typed-permutation action is the diagonal replica action.  In particular,
assigning different root subgroups of a property-`(T)` group to different
roles fails before the Kazhdan inequality can be invoked.  Even if the
permutations satisfy all abstract Steinberg relations on the ambient cell
set, a non-diagonal generator is not a measure-preserving transformation
of the replica law.

The anchored moment discrepancy is uniform.  If (5.5) is nonmatched, the
difference between its old and new anchored moments is exactly
`||q||_2^2`; it does not tend to zero with the number of unused replicas.

---

## 6. Deterministic powers of the original transformation

One might try to make the property-`(T)` action move the anchor by adding
powers of the one original transformation.  The natural monomial class can
also be classified exactly.

Let `G` be a group acting on `I` by permutations `sigma_g`.  Consider maps

```text
M_g(x,(y_j)_j)
 = (T^(a(g))x,
    (S^(c(g,j)) y_(sigma_(g^(-1))j))_(j in I)),          (6.1)
```

where `a(g)` and all `c(g,j)` are fixed integers.  Suppose the maps form an
action and preserve `rho_I`.

### Proposition 6.1 (common-exponent collapse)

If the kernel is nonconstant, then

```text
c(g,j)=a(g)       for every g in G and j in I.           (6.2)
```

Moreover `a:G->Z` is a homomorphism.  If `G` has property `(T)`, then

```text
a=0.                                                     (6.3)
```

#### Proof

Condition on an old anchor value `x`.  The output anchor in (6.1) is
`T^(a(g))x`.  By equivariance (1.2), the conditional law of output row `j`
is

```text
(S^(c(g,j)))_*eta_x=eta_(T^(c(g,j))x).                   (6.4)
```

Preservation of (1.8) requires this to equal
`eta_(T^(a(g))x)` almost everywhere.  Hence the kernel-valued map satisfies

```text
eta_(T^(c(g,j)-a(g))x)=eta_x                         a.e. (6.5)
```

after a change of variable.  If the integer in (6.5) were nonzero, the
kernel map would be invariant under a nonzero power of `T`.  Every nonzero
power of a mixing automorphism is ergodic, so the kernel would be constant,
contrary to (1.6)--(1.7).  This proves (6.2).

The group relation on the anchor gives

```text
T^(a(gh))=T^(a(g)+a(h))                                  (6.6)
```

modulo null sets.  A nontrivial mixing transformation has no nonzero
period, so `a(gh)=a(g)+a(h)`.  A property-`(T)` group has finite
abelianization, while `Z` is torsion free.  Thus every homomorphism
`G->Z` is zero, proving (6.3).  QED.

Therefore the only property-`(T)` monomial actions on the shared-anchor
replica hierarchy are the replica-label permutations already analyzed in
Sections 2--5.  They fix the anchor pointwise.

There is a complementary calculation for independent tracks.  On the
ordinary product `(X^Gamma,mu^Gamma)`, let

```text
(A_a x)_g=T^(d(a,g))x_(a^(-1)g),                         (6.7)
```

where the integer function satisfies the exact cocycle relation

```text
d(ab,g)=d(a,g)+d(b,a^(-1)g).                             (6.8)
```

### Proposition 6.2 (regular monomial cocycles gauge away)

Every cocycle (6.8) has the form

```text
d(a,g)=b(a^(-1)g)-b(g)                                  (6.9)
```

for an integer function `b:Gamma->Z`.  Consequently (6.7) is conjugate to
the pure Bernoulli label shift by the coordinatewise map

```text
(Bx)_g=T^(b(g))x_g.                                     (6.10)
```

#### Proof

Put

```text
b(g)=-d(g,g).                                           (6.11)
```

In (6.8), write `g=a(a^(-1)g)`.  Then

```text
d(g,g)=d(a,g)+d(a^(-1)g,a^(-1)g),                       (6.12)
```

which is exactly (6.9).  If `P_a x` denotes the pure shift
`(P_a x)_g=x_(a^(-1)g)`, direct substitution gives

```text
A_a=B^(-1)P_aB.                                         (6.13)
```

All maps preserve the product measure because every coordinate power of
`T` does.  QED.

Independent tracks therefore admit many apparent `T`-decorated group
actions, but on regular labels the decoration is only a gauge.  More
importantly, independent tracks have different anchors at different
labels; the full-role coefficient tied to one common anchor is no longer
present.  The shared-anchor and independent-track constructions occupy the
two incompatible sides of Propositions 6.1 and 6.2.

---

## 7. Exact noisy-XOR and hard tensor stresses

The failure of typed rematching is already sharp in the smallest
proper-product kernel.  Let `Z` be a fair sign and, conditionally on `Z=z`,
let one `s`-role row have law

```text
eta_z(y_1,...,y_s)
 =2^(-s)(1+theta z product_(i=1)^s y_i),
-1<=theta<=1.                                           (7.1)
```

Every proper role marginal is fair product, and the row barycenter over
`Z` is full product.  The top response is

```text
q(z)=theta z.                                            (7.2)
```

Take two replica labels `u,v`.  Let `C` exchange the role-1 cells between
these two rows and fix every other cell.  With respect to the uniform law
on the `2s` cells, write

```text
A=product_i y_(i,u),
B=product_i y_(i,v),
D=y_(1,u)y_(1,v).                                        (7.3)
```

For `s>=2`, `A,B,D` are independent fair signs.  Conditional on `Z=z`, the
old and rematched densities are

```text
p=(1+tA)(1+tB),
p'=(1+tAD)(1+tBD),             t=theta z.               (7.4)
```

### Proposition 7.1 (exact Hellinger displacement)

The Hellinger affinity and square-root displacement are

```text
Aff(p,p')=1-theta^2/2,
||sqrt(p)-sqrt(p')||_2^2=theta^2.                        (7.5)
```

The anchored top moment at one output row changes from `theta` to zero.

#### Proof

When `D=1`, the two densities in (7.4) are equal and their square-root
product has expectation one.  When `D=-1`,

```text
sqrt(pp')=sqrt((1-t^2 A^2)(1-t^2 B^2))=1-t^2.           (7.6)
```

Averaging the two values of `D` gives affinity
`(1+(1-t^2))/2=1-theta^2/2`.  Since both densities integrate to one,
the squared distance of their square roots is `2-2 Aff=theta^2`.
Finally, `E[Z product_i y_(i,u)]=theta` under the matched law.  After the
swap the output uses proper pieces of two conditionally independent rows,
so the same expectation is zero.  QED.

At `|theta|=1`, (7.1) is the hard tensor-parity code

```text
product_i y_i=Z.                                         (7.7)
```

The two constraint supports have Hellinger affinity `1/2`, and the squared
displacement is one.  Thus a hard secret does not make the rematching
generator approximately measure preserving.  For `theta=0`, the full cell
array is independent and every rolewise rematching is a symmetry, but the
top response (7.2) is zero.  The complete soft-to-hard interval has no
regime with both a fixed nonzero top defect and a vanishing generator
displacement.

The property-`(T)` row-label action of Section 2 is perfectly valid in
this model.  Its invariant algebra is `sigma(Z)`, and majority decoding of
many complete rows gives almost invariant functions converging to `Z`.
This concrete example realizes the exact endpoint of Proposition 3.1: the
Kazhdan invariant is the private full-coalition secret itself.

---

## 8. The precise blocked implication

The argument establishes all of the following with fixed objects:

```text
one fixed property-(T) group Gamma=SL_3(Z);
one fixed finite Kazhdan generating set Q;
an honest p.m.p. Gamma-action on all conditional replicas;
literal verification of every group relation;
a uniform generator-defect estimate for every finite decoder;
an exact computation of the invariant projection;
an exact classification of all typed permutation symmetries;
an exact classification of the natural deterministic-T monomial actions.
                                                                  (8.1)
```

What property `(T)` yields from the proved almost invariance is

```text
finite complete-row decoder
       -> invariant anchor/directing-kernel function.             (8.2)
```

The conclusion needed for an order drop would instead be

```text
finite complete-row decoder
       -> function of a proper role coalition.                    (8.3)
```

Identity (1.9) shows that a nonconstant secret in (8.2) cannot satisfy
(8.3).  To change the invariant algebra, at least one generator must alter
the incidence relation which binds all `s` roles to one replica label.
Theorem 5.1 proves that such a generator is not measure preserving; in the
canonical noisy-XOR stress its Hellinger displacement is bounded below by
the top-channel magnitude itself.  Adding common powers of `T` is trivial
by Proposition 6.1, and using independent tracks gauges the powers away and
loses the common anchor by Proposition 6.2.

Thus the missing premise is not elementary-shear invariance, approximate
Steinberg compatibility, or a quantitative Kazhdan constant.  It would
have to be a new non-monomial, non-rematching probability-preserving action
which both retains the same-index off-diagonal defect and has invariant
algebra contained in a proper role coalition.  None of the R-108/R-115
replica identities supplies such an action.  The noisy-XOR/hard-tensor
calculation disproves that conclusion for the abstract replica data.

This classifies the present nonamenable amplification family as blocked at
a step weaker in wording but equivalent in effect to destroying the
full-role secret.  No implication between mixing orders has been obtained.

