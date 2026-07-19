# R-375 — Conditional-kernel FZ return: Hellinger escape, Dirac microstates, and the missing cyclic tag

## 0. Scope and outcome

Let `r=s+1>=3`, let `(X,mu,T)` be mixing, and suppose that a separated
off-diagonal row has an ordinary cluster

```text
lambda_m=(id,F_m)_*mu -> lambda,
F_m(x)=(T^(p_1(m))x,...,T^(p_s(m))x),                    (0.1)
min_(0<=i<j<=s)|p_i(m)-p_j(m)|->infinity,
p_0(m)=0.                                                (0.2)
```

At a least failed order every proper role marginal of `lambda` is product.
Disintegrate

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),
nu=mu^s,       y in Y=X^s,       S=T^(times s),          (0.3)
```

and assume, after the threshold-minimal response reduction when desired,
that `x |-> kappa_x` generates the retained source factor.  The finite
kernels are the Dirac kernels

```text
kappa_x^(m)=delta_(F_m(x)).                               (0.4)
```

This note tests whether the orbit of the law-valued map, weak or Hellinger
returns, the relative Furstenberg--Zimmer product, and zero entropy can turn
a nonzero response into a finite relative module or a one-row
multiplicative-domain factor.  The conclusions are as follows.

1. There is a new exact orbit formula.  Write the canonical R-117 split

   ```text
   kappa_x=c nu+(1-c)zeta_x,       0<=c<=1.              (0.5)
   ```

   For every fixed `n`, both

   ```text
   H(kappa_x,kappa_(T^n x)),
   d_TV(kappa_x,kappa_(T^n x))                            (0.6)
   ```

   are constants almost everywhere, and

   ```text
   H(kappa_x,kappa_(T^n x))->c,
   d_TV(kappa_x,kappa_(T^n x))->1-c
                                      as |n|->infinity.  (0.7)
   ```

   Thus a nonconstant response becomes maximally separated relative to its
   common product component.  Weak recurrence takes place inside sets whose
   positive-mass portions are nonseparable in Hellinger distance.  It gives
   Hellinger **escape**, not a compact return.
2. Ordinary graph convergence in (0.1) is only affine convergence of the
   kernels.  In fact

   ```text
   Law(kappa_X^(m))=(y |->delta_y)_*(F_m)_*mu
                    ->(y |->delta_y)_*nu,               (0.8)
   ```

   not `Law(kappa_X)` in general.  Same-stage duplication converges to one
   repeated sample, not to the relative product.  Distinct ordered graph
   stages are needed to obtain conditionally iid replicas.  Consequently
   neither weak kernel metrics nor FZ modules pass continuously from (0.4)
   to (0.3).
3. The exact FZ equations are recorded below.  A rank-`d` relative compact
   module is an invariant finite-rank field in `L2_0(kappa_x)`; equivalently
   its projection kernel is a nonconstant invariant function in the
   relative self-product.  A nonzero response is a base conditional mean
   and supplies no such field.  If the extension is relatively weak mixing,
   the desired field is absent by definition.  Zero entropy says only that
   every fixed finite partition has sublinear name complexity; it does not
   change this module equation.
4. There is a sharp arbitrary-order stress.  A proper-product noisy-parity
   joining of an infinite-track Bernoulli shift is response-minimal,
   relatively Bernoulli over the anchor, has scalar one-row MD, and is an
   ordinary limit of **Dirac graphs of commuting automorphisms**.  Moreover
   all its finite conditional-iid forward stars are simultaneous ordinary
   limits of distinct rows of the same graph sequence.  The maps are not
   powers of the shift.
5. There is an independent total-zero-entropy stress.  A countable-
   multiplicity mixing zero-entropy Gaussian system has a response-minimal
   soft Gaussian self-joining with scalar MD and relatively weak-mixing
   fiber.  It and every finite forward star are ordinary limits of Dirac
   graphs of commuting Gaussian automorphisms.  This time the whole joining,
   the marginal, and the relative fiber all have zero entropy.  It lacks the
   proper-product faces and, again, the graph maps are not powers of the
   distinguished `T`.
6. All rerootings of one finite power row form an exact pair groupoid:
   the edge `i->j` is `T^(n_j-n_i)`, edge kernels compose transitively, and
   every same-index cycle is the identity.  On `L2_0` every nontrivial edge
   nevertheless tends weakly to zero.  In the proper-product limit each
   reroot edge is the product kernel, while the full rerooted kernels retain
   only the Bayesian consistency shared by arbitrary joinings.  FZ relative
   products resample the hidden row and therefore lose the cycle.
7. The two microstate packages separate the remaining indispensable tags.
   Hellinger, weak-kernel, FZ, entropy, Dirac-microstate, reroot-groupoid, and
   finite-forward-star data do not distinguish them from the proposed return
   mechanism.  What they omit is the simultaneous equation

   ```text
   F_(m,i) F_(l,i)^(-1)=T^(p_i(m)-p_i(l))                (0.9)
   ```

   inside one cyclic subgroup, together with all proper product faces in
   the zero-entropy least-order case.  Recovering a compact module or a
   one-line MD from those remaining data is an origin-sensitive order-
   reduction theorem, not a consequence of standard FZ return.

No compact module or one-line decoder is derived.  The strongest new lemma
is (0.7), and it points in the opposite metric direction.

---

## 1. The kernel factor and the exact discontinuity of Dirac graphs

Choose Polish models for `X` and `Y`; all conclusions are modulo completion.
Put

```text
Theta:X->Prob(Y),       Theta(x)=kappa_x,
rho=Theta_*mu.                                             (1.1)
```

Disintegration invariance gives

```text
kappa_(Tx)=S_*kappa_x,       rho=(S_*)_*rho.             (1.2)
```

Thus `(Prob(Y),rho,S_*)` is a factor of `(X,mu,T)`.  It is mixing, and it
has zero entropy if `T` has zero entropy.  Under response minimality,

```text
sigma(Theta)=B(X)                                         (1.3)
```

and this factor is the retained source itself.  In particular a nonconstant
response factor is mixing, hence has no nontrivial compact factor.  Zero
entropy does not reverse that implication: nontrivial mixing zero-entropy
systems are precisely noncompact examples.

For a bounded measurable `g` on `Y`, graph convergence says

```text
int a(x)[int g d kappa_x^(m)]dmu
  ->int a(x)[int g d kappa_x]dmu                          (1.4)
```

for every fixed bounded `a`.  This tests only affine functions of the
probability measure.  It is not convergence of the random measures
`kappa_X^(m)`.

### Proposition 1.1 (the random Dirac law has the wrong limit)

Let `D:Y->Prob(Y)` be `D(y)=delta_y`.  Then

```text
Law(kappa_X^(m))=D_*nu_m,       nu_m=(F_m)_*mu,          (1.5)
D_*nu_m ->D_*nu.                                           (1.6)
```

At a least failed order `nu_m->nu=mu^s`, because the remote face has order
`s<r`.  Unless `kappa_x` is almost surely a Dirac mass with the exceptional
law `D_*nu`, (1.6) is different from `rho=Law(kappa_X)`.

#### Proof

The equality in (1.5) is immediate from (0.4).  The Dirac embedding is
continuous for the weak topologies, so the continuous mapping theorem gives
(1.6).  QED.

There is an even more visible failure at the relative square.  The
same-stage duplicate has law

```text
mu(dx)delta_(F_mx)(dy)delta_(F_mx)(dy').                 (1.7)
```

Every cluster of (1.7) is supported on `y=y'`.  The desired FZ relative
product is instead

```text
lambda tensor_X lambda
 =mu(dx)kappa_x(dy)kappa_x(dy').                         (1.8)
```

When `kappa_x` is diffuse these measures are mutually different.  The
forward-star theorem uses **distinct ordered stages**:

```text
(x,F_(m_1)x,...,F_(m_N)x)
 ->mu(dx) product_(a=1)^N kappa_x(dy^a),                 (1.9)
```

with each index sent out after the preceding choices.  Thus a nonlinear
kernel statistic can be recovered from graph rows only by a second limit in
the replica number.  For example the empirical kernel

```text
E_N=N^(-1)sum_(a=1)^N delta_(y^a)                        (1.10)
```

converges to `kappa_x` only after first obtaining (1.9) for fixed `N` and
then sending `N->infinity`.  This is not a compactness statement uniform in
the original graph stage.

---

## 2. Exact Hellinger and weak-metric orbit laws

R-117 gives the unique decomposition

```text
kappa_x=c nu+(1-c)zeta_x,                                (2.1)
zeta_x perpendicular nu,
zeta_x perpendicular zeta_x'       for mu^2-a.e. (x,x'),
integral zeta_x dmu(x)=nu.                               (2.2)
```

The term with `zeta` is omitted if `c=1`.  A nonzero centered response
forces `c<1`.

### Theorem 2.1 (diagonal-orbit affinity converges to the common mass)

For every integer `n` there are constants `a_n,b_n` such that

```text
H(kappa_x,kappa_(T^n x))=a_n,
d_TV(kappa_x,kappa_(T^n x))=b_n                       (2.3)
```

for almost every `x`, and

```text
a_n->c,       b_n->1-c              as |n|->infinity.   (2.4)
```

#### Proof

Pushforward by the invertible `S` preserves both distances.  Hence

```text
H(kappa_(Tx),kappa_(T^(n+1)x))
 =H(S_*kappa_x,S_*kappa_(T^n x))
 =H(kappa_x,kappa_(T^n x)),                              (2.5)
```

and the analogous identity holds for total variation.  Ergodicity of `T`
makes the two functions constants, proving (2.3).

Because `nu` is singular to both residual measures, (2.1) gives

```text
a_n=c+(1-c)H(zeta_x,zeta_(T^n x))>=c,
b_n=(1-c)d_TV(zeta_x,zeta_(T^n x))<=1-c.                (2.6)
```

The kernel factor is mixing.  Therefore

```text
Law(kappa_X,kappa_(T^n X))->rho tensor rho.             (2.7)
```

Hellinger affinity is bounded and upper semicontinuous for weak convergence
of probabilities on a Polish space.  One proof uses the variational formula

```text
H(p,q)=inf_(h>0) 1/2[int h dp+int h^(-1)dq],             (2.8)
```

where bounded continuous `h`, bounded away from zero, suffice by regular
approximation.  Portmanteau, (2.2), and R-117 then give

```text
limsup a_n<=int H(p,q)d rho(p)d rho(q)=c.                (2.9)
```

Together with (2.6), this proves `a_n->c`.  Total variation is bounded and
lower semicontinuous, since it is the supremum of continuous bounded test
differences.  Thus

```text
liminf b_n>=int d_TV(p,q)d rho(p)d rho(q)=1-c,           (2.10)
```

and (2.6) proves the second limit.  QED.

### Corollary 2.2 (weak returns are Hellinger-separated)

If `c<1`, every Borel subset `A subset Prob(Y)` with `rho(A)>0` is
nonseparable for the Hellinger metric after removal of a null set.  More
precisely, two independent `rho(.|A)` points have affinity `c` almost surely,
so Hellinger balls of radius less than half the corresponding positive
distance have `rho`-measure zero.

#### Proof

The pairwise statement (2.2) remains conull after restriction to
`A times A`.  A countable union of balls each containing at most one point
of an almost-sure equidistant pair cannot have positive measure.  QED.

For any bounded compatible weak metric `d_w` on `Prob(Y)` and every
continuity radius `epsilon`, mixing gives only

```text
mu{d_w(kappa_X,kappa_(T^nX))<epsilon}
 ->(rho tensor rho){d_w(p,q)<epsilon}.                  (2.11)
```

Poincare recurrence applied to a positive weak ball also gives repeated
visits to that ball.  Corollary 2.2 says that these weakly close visits may
remain at the full Hellinger separation in (2.4).  Therefore a weak return
does not produce a norm-returning likelihood vector, a finite module, or a
decoder.

---

## 3. The relative FZ module equations

Let

```text
Omega=(X times Y,lambda,T times S),       pi:Omega->X.   (3.1)
```

The relative centered Hilbert bundle is

```text
H_x=L2_0(Y,kappa_x).                                    (3.2)
```

Covariance (1.2) gives a unitary bundle cocycle

```text
V_x:H_x->H_(Tx),
(V_x f)(Sy)=f(y).                                       (3.3)
```

A rank-`d` invariant `L-infinity(X)` module has a conditional orthonormal
basis `f_1,...,f_d` and a measurable `M(x) in U(d)` satisfying, in column
notation,

```text
f(Tx,Sy)=M(x)f(x,y).                                    (3.4)
```

Its conditional projection kernel is

```text
P_x(y,y')=sum_(j=1)^d f_j(x,y)conjugate(f_j(x,y')),     (3.5)
P_(Tx)(Sy,Sy')=P_x(y,y'),                               (3.6)
int |P_x|^2 d kappa_x d kappa_x=d.                      (3.7)
```

Conversely a measurable invariant finite-rank orthogonal-projection kernel
of the form (3.5) gives such a module after measurable diagonalization.
The kernel lives on the relative self-product (1.8).  Thus the extension is
relatively weak mixing exactly when the only invariant functions in
`L2(lambda tensor_X lambda)` are base functions; in that case (3.5) has no
nonzero centered solution.

The response channel is a different object:

```text
Q:L2(nu)->L2(mu),
Qg(x)=int g(y)d kappa_x(y),                              (3.8)
Q U_S=U_T Q.                                             (3.9)
```

Nonzero response means `Qg` is nonconstant for some fixed `g`, and
response minimality means the collection `{Qg}` generates the base.  It
does not put `g-Qg` in a finite-dimensional bundle satisfying (3.4).
Indeed

```text
g(y)=Qg(x)+[g(y)-Qg(x)]                                  (3.10)
```

only decomposes a remote observable into base and fiber parts.  The second
term can lie entirely in the relatively weak-mixing complement.

At every Dirac stage (0.4), `H_x^(m)={0}`.  Hence its relative compact and
relative weak-mixing fibers are both trivial.  A diffuse limit can acquire
a nonzero relatively weak-mixing fiber, while (3.5) remains absent.  This is
not paradoxical because (1.7), not (1.8), is the same-stage weak limit.

If `h(T)=0`, then every system in (3.1), (1.8), and every fixed finite
forward star has zero entropy: each is a joining of finitely many zero-
entropy marginals.  The relative Pinsker algebra may therefore be the whole
extension even when (3.5) has no solution.  Entropy gives

```text
H(alpha^[0,N)|pi^(-1)B(X))=o(N)                         (3.11)
```

for every fixed finite partition `alpha`; it gives no bound on the
one-time conditional variance and no compactness in the Hellinger metric.
The latter metric is not separable on any positive part of the kernel law
by Corollary 2.2.

---

## 4. Proper-product Dirac microstates with all forward stars

This construction strengthens the abstract noisy-parity stress by giving
one ordinary sequence of genuine deterministic graph kernels and every
finite ordered replica limit.

Fix `s>=2` and put

```text
X={-1,1}^(Z times N),       mu=fair product,
(Tx)_(t,j)=x_(t+1,j).                                     (4.1)
```

For a sign pair `(a,b)`, set

```text
n(a,b)=-1 iff a=b=-1,
rho=E n(A,B)=1/2.                                         (4.2)
```

Given an anchor `x`, independently for every cell `(t,j)` sample fair signs
`U_1,...,U_(s-1),A,B`, put `N=n(A,B)`, and define

```text
Y_i=U_i                         (i<s),
Y_s=x N product_(i<s)U_i.                                  (4.3)
```

Let `kappa_x` be the law of `(Y_1,...,Y_s)`.

### Proposition 4.1 (the limiting kernel package)

The joining `lambda=mu(dx)kappa_x(dy)` has the following properties.

1. It is invariant, mixing and ergodic.  Every proper family among the
   `s+1` roles has product law.
2. The extension over the anchor is relatively Bernoulli, hence relatively
   weak mixing.
3. The response is minimal.  If `chi_A(z)=product_(c in A)z_c` for a finite
   nonempty cell set `A`, then

   ```text
   int product_(i=1)^s chi_A(y_i)d kappa_x
      =rho^|A| chi_A(x).                                  (4.4)
   ```

4. Its one-row deterministic common factor is trivial.  For the posterior
   operator `K=QQ*` on anchor Walsh characters,

   ```text
   K chi_A=rho^(2|A|)chi_A,                               (4.5)
   Fix(K)=C1,       ||K|L2_0||=rho^2<1.                  (4.6)
   ```

5. Typical conditional laws are mutually singular; their Hellinger
   affinity is zero.

#### Proof

Omitting `Y_s` leaves independent fair roles.  If `Y_s` is retained while
some `Y_i`, `i<s`, is omitted, that missing fair sign is a one-time pad.  If
the anchor is omitted, its fair sign is the pad.  This proves every proper
product marginal.  The full system is isomorphic over `X` to the product
with the iid fiber `(U_1,...,U_(s-1),N)`: from `(x,y)` one recovers

```text
U_i=Y_i,       N=x product_(i=1)^sY_i.                   (4.7)
```

This proves mixing and relative Bernoullicity.  Equation (4.4) follows
cellwise and shows that the conditional law determines every Walsh
character of `x`.  Applying the channel twice gives (4.5), hence (4.6) and
the scalar MD by the equality case for conditional expectation.  Finally,
two typical anchors differ in infinitely many cells.  At every differing
cell the two parity-biased laws have a fixed Hellinger affinity strictly
below one, so Kakutani's product criterion gives affinity zero.  QED.

### Proposition 4.2 (one centralizer graph sequence realizes the kernel and all stars)

There are automorphisms

```text
C_(m,i) in Cent(T),       1<=i<=s,                       (4.8)
```

such that

```text
(id,C_(m,1),...,C_(m,s))_*mu ->lambda.                   (4.9)
```

More strongly, for every fixed `N`, any distinct stages
`m_1,...,m_N` whose minimum tends to infinity satisfy

```text
(x,(C_(m_a,1)x,...,C_(m_a,s)x)_(a=1)^N)_*mu
 ->mu(dx)product_(a=1)^N kappa_x(dy^a).                 (4.10)
```

Every finite conditional kernel in (4.9) is Dirac.

#### Construction and proof

For every pair `(m,j)` with `1<=j<=m`, allocate globally distinct track
indices

```text
u_(m,i,j)   (1<=i<s),       a_(m,j),b_(m,j),             (4.11)
```

all larger than `m`.  For `i<s`, extend the finite injection

```text
j |->u_(m,i,j),       1<=j<=m,                           (4.12)
```

to a permutation of `N`; let `C_(m,i)` be the induced track permutation.
For the last role define the coordinatewise involution which, for `j<=m`,
replaces

```text
x_(t,j) by
x_(t,j)n(x_(t,a_(m,j)),x_(t,b_(m,j)))
       product_(i<s)x_(t,u_(m,i,j)),                    (4.13)
```

and leaves every auxiliary track and every other track fixed.  The blocks
in (4.11) are disjoint.  Conditional on the auxiliary coordinates, (4.13)
is a flip of the fair target bit, so it is a measure-preserving involution.
All the maps commute with the time shift.

On the first `m` output tracks, (4.13) and the permutations (4.12) give
exactly (4.3).  For finitely many distinct stages, the auxiliary blocks are
also disjoint across stages and lie beyond every fixed anchor cylinder once
the minimum stage is large.  Therefore every fixed joint cylinder has,
eventually, exactly the law on the right side of (4.10).  Cylinder
approximation proves (4.9)--(4.10).  QED.

None of the `C_(m,i)` is a nonzero power of the distinguished time shift:
it moves track labels at the same time, whereas `T^p` moves time at a fixed
track.  This stress retains diagonal invariance, same marginals, every
proper product face, response minimality, relative RWM, scalar MD, Dirac
graph stages, ordinary convergence, and all finite forward stars.  It omits
two things available after the Pinsker reduction of a hypothetical failure:
total zero entropy and membership of every graph map in the one cyclic
group `{T^p}`.

---

## 5. A total-zero-entropy Gaussian Dirac-microstate package

The next construction shows that zero entropy does not repair the FZ
inference, even when Dirac graphs and all forward stars are retained.

Take a nontrivial mixing zero-entropy Gaussian automorphism `(G,gamma,R)`.
Such systems arise from continuous singular Rajchman spectral measures:
Rajchman decay gives mixing and singularity gives zero Gaussian entropy.
Give it countable even multiplicity

```text
M=l2(Z) direct_sum l2(Z),
(X,mu,T)=Gaussian(U_R tensor I_M).                       (5.1)
```

This is still mixing and has entropy zero.  Let `S` denote the bilateral
shift on `l2(Z)`, fix `0<rho<1`, and put `a=sqrt(1-rho^2)`.  For `L>=1`
define the orthogonal operator on `M`

```text
O_L=[ rho I       a S^L
     -a S^(-L)    rho I ].                              (5.2)
```

Then

```text
O_L O_L^*=I,
O_L->_WOT rho I                    as L->infinity.       (5.3)
```

Let `A_L` be the Gaussian automorphism induced by `I tensor O_L`.  It
commutes with `T`.

On two independent copies `X,Z`, define the stationary Gaussian channel

```text
Y=rho X+a Z.                                             (5.4)
```

This notation means the corresponding identity for every first-chaos
Gaussian variable.  Let `lambda_rho` be the law of `(X,Y)` and
`lambda_rho(dx,dy)=mu(dx)kappa_x(dy)`.

### Proposition 5.1 (soft zero-entropy response with no compact or MD part)

1. `lambda_rho` is a mixing zero-entropy self-joining.
2. The projection to `X` is isomorphic over `X` to the product extension
   `X times Z ->X`.  It is relatively weak mixing and has no nontrivial
   finite relative module.
3. `x |->kappa_x` generates `B(X)`: conditional first-chaos means satisfy

   ```text
   E[Y(h)|X]=rho X(h).                                    (5.5)
   ```

4. The one-row common factor is trivial.  On the `q`th homogeneous Wiener
   chaos the posterior `K=QQ*` is multiplication by

   ```text
   rho^(2q),       q>=1.                                  (5.6)
   ```

   Hence `Fix(K)=C1` and `||K|L2_0||=rho^2<1`.
5. Typical `kappa_x,kappa_x'` are mutually singular, although their weak
   kernel law is a mixing zero-entropy factor.

#### Proof

The map `(X,Z)|->(X,rho X+aZ)` is invertible at the generated Gaussian
sigma-algebra, with `Z=(Y-rho X)/a`.  Hence the joining is the product of
two mixing zero-entropy Gaussian systems and the extension is a product
with mixing fiber.  Equation (5.5) makes the kernel map generating.  The
Mehler/Wiener-chaos calculation gives (5.6), so the equality case for
conditional expectation gives scalar MD.  Finally two Gaussian translates
with the same covariance are equivalent only when their mean difference is
in the Cameron--Martin space.  The difference of two typical anchors is
outside that space, giving singularity.  QED.

### Proposition 5.2 (ordinary Dirac graphs and conditional iid stars)

Let `L_m=m^2`.  Then

```text
(id,A_(L_m))_*mu ->lambda_rho.                            (5.7)
```

For every fixed `N` and distinct late indices `m_1,...,m_N`,

```text
(id,A_(L_(m_1)),...,A_(L_(m_N)))_*mu
 ->mu(dx)product_(j=1)^N kappa_x(dy^j).                 (5.8)
```

#### Proof

Graph Gaussian laws are determined by their covariance on the first chaos.
Equation (5.3) makes the anchor-output covariance tend to `rho I`, proving
(5.7).  If `L!=L'`, direct multiplication in (5.2) shows that
`O_L O_(L')^*` has diagonal terms

```text
rho^2 I+a^2 S^(L-L')                                    (5.9)
```

and off-diagonal terms which are linear combinations of `S^L` and
`S^(L')` (with the analogous inverse shifts in the other blocks).  For
distinct `m,m'` tending to infinity,

```text
L_m,L_(m'),|L_m-L_(m')|->infinity,                      (5.10)
```

so all shift terms vanish weakly and

```text
O_(L_m)O_(L_(m'))^*->_WOT rho^2 I.                      (5.11)
```

These are exactly the covariances of conditionally iid variables
`Y_j=rho X+aZ_j`, proving (5.8).  QED.

Every stage in (5.7) has a Dirac conditional kernel, and the convergence is
ordinary along one sequence.  The automorphisms `A_(L_m)` lie in the
centralizer but are not powers of `T`: on first chaos they act as
`I tensor O_(L_m)`, whereas `T^p` acts as `U_R^p tensor I`.

This package has the exact zero-entropy, response-minimal, relatively-RWM,
Hellinger-singular, scalar-MD, Dirac-microstate, and all-forward-star data.
It is a two-role soft joining, so it does not have the proper product faces
of a least-order `r>=3` cluster.  Combining those faces with total zero
entropy and a nonzero top response is already the zero-entropy PID frontier;
it is not supplied by FZ theory.

---

## 6. All rerootings of one row and the same-index cycle

The finite origin has a more symmetric formulation than (0.9).  Restore
the unnormalized times

```text
n_0(m),...,n_s(m),       d_(ij)(m)=n_j(m)-n_i(m).       (6.1)
```

For root `i`, the full rerooted graph kernel is

```text
Kappa_(m,i)(x_i,d x_(-i))
 =delta_((T^(d_(ij)(m))x_i)_(j!=i))(d x_(-i)).          (6.2)
```

Its one-coordinate transition from root `i` to root `j` is

```text
D_(m,ij)(x,dz)=delta_(T^(d_(ij)(m))x)(dz).              (6.3)
```

These transitions form an exact same-index pair groupoid:

```text
D_(m,ii)=I,
D_(m,ji)=D_(m,ij)^(-1),
D_(m,jk)D_(m,ij)=D_(m,ik),                              (6.4)
```

and hence, for every directed cycle `i_0,...,i_q=i_0`,

```text
D_(m,i_(q-1)i_q)...D_(m,i_0i_1)=I.                     (6.5)
```

The convention in (6.4) is composition of Markov kernels from right to
left.  At the exponent level this is just the coboundary identity

```text
d_(ij)+d_(jk)=d_(ik),
sum_(a<q)d_(i_a i_(a+1))=0.                             (6.6)
```

Equations (6.2)--(6.6) are the exact joint-rerooting formula peculiar to a
single finite row.  They include inverse pairs, every triangular cycle, and
all longer cycles; no further finite same-index word is hidden.

### Proposition 6.1 (the complete cycle collapses in the regular limit)

On `L2(mu)`, let `V_(m,ij)=U_T^(d_(ij)(m))`.  Pairwise separation gives,
for `i!=j`,

```text
V_(m,ij)->Pi                    WOT,                     (6.7)
V_(m,jk)V_(m,ij)=V_(m,ik),                              (6.8)
product_cycle V_(m,ij)=I.                               (6.9)
```

On `L2_0(mu)`, (6.7) is weak convergence to zero while (6.9) remains the
identity.  Passing to the weak limits in the factors of (6.9) would give
zero, not identity.

#### Proof

Equation (6.7) is twofold mixing and
`|d_(ij)(m)|->infinity`.  Equations (6.8)--(6.9) are (6.6) under the
Koopman representation.  QED.

This ledger is already realized by every separated row of every mixing
transformation, including Bernoulli transformations which mix of all
orders.  It therefore cannot by itself force a compact module or a defect.
It is the familiar unitary phenomenon

```text
W_m->_WOT0,       W_m^*->_WOT0,       W_m^*W_m=I.       (6.10)
```

The cancellation in (6.9) matches moving vectors at the same index; it is
not a return of one fixed vector.

Now disintegrate the limiting joining around every root:

```text
lambda(d x_0...d x_s)
 =mu(d x_i)kappa^[i]_(x_i)(d x_(-i)).                   (6.11)
```

All these kernels obey the exact Bayesian/parastrophe consistency

```text
mu(d x_i)kappa^[i]_(x_i)(d x_(-i))
 =mu(d x_j)kappa^[j]_(x_j)(d x_(-j))=lambda.            (6.12)
```

But (6.12) is true for every joining.  Because every two-role marginal is
product, the one-coordinate marginal of every rerooting is

```text
(pr_j)_*kappa^[i]_x=mu             for i!=j.             (6.13)
```

Thus every limiting root-to-root transition is the product kernel `Pi`, and
its Markov cycle is `Pi`, not `I`.  To retain (6.5) one must keep all roots
on the **same singular finite graph row**.  Composing the limiting
disintegrations resamples the hidden coalition and destroys that match.

The multilinear response does retain all rerooted currying identities.  If

```text
Lambda(f_0,...,f_s)=int product_i f_i(x_i)d lambda,      (6.14)
```

then for every root `i`

```text
Q_i((f_j)_(j!=i))(x_i)
 =int product_(j!=i)f_j(x_j)d kappa^[i]_(x_i),
Lambda=int f_i Q_i dmu.                                 (6.15)
```

These are again identities of an arbitrary joining.  No composition of the
`Q_i` is the finite same-row cycle (6.5), because each conditional
composition uses a fresh relative sample.

The Bernoulli and Gaussian microstates above also have an exact abstract
same-index groupoid: for graph maps `C_(m,i)` put

```text
C_(m,0)=Id,
D_(m,ij)=C_(m,j)C_(m,i)^(-1).                           (6.16)
```

Then (6.4)--(6.5) hold literally, as do all rerooted kernels.  What they do
not have is the stronger scalar-potential statement

```text
D_(m,ij)=T^(d_(ij)(m)),       d_(ij)=n_j-n_i in Z       (6.17)
```

for the distinguished generator.  Even (6.17), viewed only on the regular
`L2` space, gives the escaping ledger (6.7)--(6.10), not FZ compactness.
The still-missing step is therefore sharply localized: couple the
same-index cycle (6.5) to one **fixed nonzero top-response vector** before
the graph support becomes singular.  Doing so requires a multiplication or
posterior operation continuous on the moving graph rows.  Standard FZ
relative products instead resample the row and lose the cycle.

---

## 7. The exact surviving cyclic equation across graph stages

For genuine power rows, two finite stages satisfy, coordinate by coordinate,

```text
F_(m,i)x=T^(p_i(m)-p_i(l))F_(l,i)x.                     (7.1)
```

Equivalently the cross-stage map on role `i` belongs to the one marked
cyclic group and its exponent is part of one simultaneous integer table.
The centralizer stresses satisfy only

```text
F_(m,i)x=[C_(m,i)C_(l,i)^(-1)]F_(l,i)x,                 (7.2)
```

or the Gaussian analogue, with an unconstrained centralizer element.

The limiting kernel, its Hellinger orbit law, the relative product, every
finite FZ module equation, entropy, and even all finite forward-star laws
forget the distinction between (7.1) and (7.2).  Recovering it requires
keeping the finite exponent table through the singular weak limit.  Matching
two complete remote rows would require the simultaneous equations

```text
x'=T^(p_i(m)-p_i(l))x          for every i,              (7.3)
```

which reduce to one unweighted two-anchor graph only when all displayed
differences agree.  This is the affine-rank-one obstruction from R-272 and
the reverse-posterior discontinuity from R-370.

Accordingly, a valid return theorem would need a new statement of one of
the following forms.

```text
(A) the cyclic equations (7.1), plus all proper product faces and zero
    entropy, force a nonzero solution of the module equation (3.4);
(B) they force Fix(QQ*)!=C1, hence a one-line MD;
(C) they realize a nonzero part of the reverse relative square as an
    unweighted separated two-anchor power graph.                       (7.4)
```

The Bernoulli package refutes (A)--(B) after replacing cyclic powers by
commuting automorphisms while retaining every proper face.  The Gaussian
package refutes them after the same replacement while retaining total zero
entropy and all forward stars.  Statement (C) is precisely the missing
reverse-origin theorem.  Within a response-minimal least-order obstruction,
any of (A)--(C) is order-reduction strength; none is a standard FZ compact-
return lemma.

---

## 8. Comparison with the predecessor routes

1. **R-117/R-133.**  The canonical product-plus-singular split and the
   nonseparable Hellinger geometry are retained.  The new content is the
   exact same-orbit limit (2.4), which shows escape to the typical
   independent affinity rather than return.  No pairwise singularity is
   promoted to a composite one-row decoder.
2. **R-202.**  Response minimality is used only as (1.3).  Global recovery
   under external BSC/erasure channels is not transferred to the cluster
   row.  The strict posterior spectra (4.5) and (5.6) show why.
3. **R-253.**  Infinite forward replicas recover the kernel parameter, but
   Section 1 keeps the two limits separate.  Finite Dirac stages and their
   same-stage duplicates do not converge to the posterior square.
4. **R-292.**  Internal response circuits generate the base but do not
   solve the external bundle equation (3.4).  The two stress packages are
   response-minimal with scalar external MD.
5. **R-338.**  Singular graph support is discontinuous.  Proposition 1.1
   gives the kernel-valued version: random Dirac laws converge to random
   Diracs, while only their affine barycenter sees `kappa_x`.
6. **R-359.**  Its finite-module cancellation is consistent with (3.4):
   sharp information may live wholly in the relatively weak-mixing side.
   Sections 4--5 give explicit product-fiber realizations where this happens.
7. **R-366.**  Kernel weak returns mirror the transient joining orbit.
   Hellinger and posterior norms remain noncompact as the fixed weak tests
   mix away.
8. **R-370.**  Equations (4.5) and (5.6) are strict-radius versions of the
   posterior stress.  Dirac graph stages have exact inverses, but their
   moving domains do not make `QQ*=I` in the limit.

---

## 9. Quantifier, entropy, and circularity audit

1. The times in (0.1)--(0.2) are arbitrary signed integers.  The argument
   normalizes one anchor by a common shift only.
2. Theorem 2.1 takes `n->+infinity` or `n->-infinity`; invertibility and
   mixing handle both directions.
3. Hellinger upper semicontinuity is used after the kernel limit exists.  It
   is not used to pass Hellinger data through the Dirac stages.
4. Weak kernel recurrence is never upgraded to Hellinger recurrence.  Every
   positive weak cell retains nonseparable Hellinger geometry.
5. Same-stage graph duplication (1.7) is not called a relative product.
   Replica number is fixed before each ordered graph limit.
6. A response conditional mean is not called a relative compact vector.
   The exact module and projection-kernel equations are (3.4)--(3.7).
7. Zero entropy is used only for fixed finite joins.  No one-time
   conditional entropy is divided by block length, and no entropy rate is
   turned into an MD equality.
8. The Bernoulli construction has every proper product face but positive
   entropy.  The Gaussian construction has total zero entropy but not the
   proper-product top-only geometry.  Neither is claimed as a counterexample
   to multiple mixing.
9. Both graph sequences use commuting automorphisms, not powers of the
   distinguished `T`.  This missing cyclic tag is stated explicitly.
10. Asserting that the scalar-power groupoid (6.17), together with the
    cross-stage equations (7.1), forces (3.4), `Fix(QQ*)!=C1`, or an unweighted
    reverse square would supply the unresolved order-reduction theorem and
    is not imported as standard FZ theory.

## 10. Status and reopen criterion

The completed new result is the exact orbit limit (2.4), together with the
kernel-valued Dirac discontinuity (1.6).  Both rule out the proposed naive
return: weak recurrence coexists with asymptotic Hellinger separation, and
finite Dirac fibers do not approximate the limiting FZ fiber.

The two explicit microstate packages show that no theorem based only on
mixing, zero entropy, response minimality, relative weak mixing, scalar MD,
Hellinger singularity, Dirac graph approximants, ordinary convergence, and
all finite forward stars can work after the fixed cyclic-power equation is
removed.  Reopen this family only with a mechanism that uses the complete
integer groupoid (6.17) and equations (7.1) across at least two graph stages
and converts them
into a fixed, unweighted module or posterior test.  More weak-kernel
compactness, Hellinger recurrence, relative products, Pinsker membership, or
finite replica recovery does not address that equation.
