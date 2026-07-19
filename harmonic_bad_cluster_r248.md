# R-248: recurrent harmonicization of a bad triple cluster

## 0. Verdict

Let `(X,mu,T)` be an invertible mixing probability-preserving system.  For
`v=(a,b) in Z^2` and a diagonally invariant threefold joining `lambda`, put

```text
R_v lambda=(Id,T^a,T^b)_*lambda.                     (0.1)
```

Suppose `lambda` is a nonproduct off-diagonal cluster obtained from a fully
separated sequence and hence has all pair marginals equal to `mu^2`.  The
group `Z^2` admits recurrent symmetric random walks.  This note tests
whether averaging the orbit `(R_v lambda)` can turn the transient bad
cluster into a nonproduct harmonic or stationary joining.

It cannot.  The strongest statement is more direct than a potential
inequality.

> **Random-walk annihilation theorem.**  Let `p` be the simple symmetric
> nearest-neighbor law on `Z^2`, or a lazy adapted symmetric law of finite
> support, and let
> `P lambda=sum_v p(v)R_v lambda`.  If `lambda` has product pair
> marginals, then
>
> ```text
> P^n lambda -> mu^3                                  (0.2)
> ```
>
> weakly.  The Cesaro occupation averages and Abel averages converge to
> `mu^3` as well.

The proof is the exact conditional-operator identity

```text
C_(P^n lambda)=C_lambda Q^n,
Q=sum_(a,b)p(a,b)(U^a tensor U^b)                    (0.3)
```

on `L^2_0(mu) tensor L^2_0(mu)`.  Mixing makes `Q^n` converge strongly to
zero.  Thus recurrence does not retain the response; it repeatedly revisits
each group point but spends asymptotically zero proportion of time there.

There is also no nonproduct harmonic endpoint.  If `P lambda=lambda`, then
every continuous affine orbit coefficient is a bounded harmonic function
on recurrent `Z^2`, hence constant.  Thus `lambda` is invariant under
`R_(1,0)` and `R_(0,1)`, and ergodicity of `T` forces `lambda=mu^3`.

The candidate defect functionals fail in two complementary ways.

1. Fixed correlations and fixed conditional-response energies are not
   subharmonic.  Pointwise noisy parity gives an exact delta spike for the
   scalar defect and an exact diagonal-line spike for the response energy.
2. Intrinsic quantities such as total variation, singular mass, Hellinger
   distance, relative entropy, and maximal correlation are invariant or
   convex along each translated joining, but have the wrong semicontinuity.
   They can stay positive on every finite or countable random-walk mixture
   and then drop at its weak product limit.  A surviving operator norm may
   use a witness which moves with the averaging scale and gives no fixed
   correlation.

For the simple walk, if `G_N(0)=sum_(n<=N)p^n(0)`, then

```text
G_N(0) asymptotic (1/pi)log N,
G_N(0)/(N+1) ->0.                                    (0.4)
```

Normalizing by the total mass gives the vanishing occupation proportion.
Normalizing instead by `G_N(0)` keeps the origin weight one but produces
total mass `(N+1)/G_N(0)->infinity`, not a joining.  This is the exact
potential-theoretic obstruction.

Conditioning the walk on bad levels also does not repair provenance.  A
Doob transform is either trivial, because every positive global harmonic
function is constant, or is defined using a killed boundary and is no
longer the translation-invariant convolution in (0.3).  Its output is a
weighted convex mixture of graph translates, not an unweighted
off-diagonal cluster along one sequence.

Accordingly recurrence gives no contradiction to R-236's idempotent
annihilation.  R-236 says a fixed-height separated bad set is IP-free.
R-248 adds that recurrent occupation, Green potentials, convex energies,
and harmonic conditioning do not turn an arbitrary sparse bad sequence
into the missing bad idempotent.

---

## 1. The joining hull and what averaging changes

Let `J_3(T)` be the compact space of diagonally `T`-invariant self-joinings
of `mu`.  The maps `R_v` in (0.1) are commuting affine homeomorphisms and

```text
R_vR_w=R_(v+w).                                      (1.1)
```

If

```text
lambda=lim_m R_(v_m)Delta_3,                         (1.2)
```

then for each fixed `w`,

```text
R_w lambda=lim_m R_(v_m+w)Delta_3.                   (1.3)
```

Thus every individual point in the `Z^2`-orbit of `lambda` retains literal
unweighted graph-cluster provenance.  By contrast,

```text
P lambda=sum_w p(w)R_w lambda                        (1.4)
```

is a convex mixture with an external random displacement.  It belongs to
the closed convex hull of the orbit, not necessarily to the orbit closure
of `Delta_3`.  Neither (1.2) nor compactness provides a deterministic row
whose graph joining converges to (1.4).

This distinction persists for every averaging scheme below.  Put

```text
P^n lambda=sum_v p^(*n)(v)R_v lambda,                (1.5)
A_N lambda=(N+1)^(-1)sum_(n=0)^N P^n lambda,         (1.6)
A_t lambda=(1-t)sum_(n=0)^infinity t^nP^n lambda.    (1.7)
```

All three are joinings, but (1.5)--(1.7) are barycentric constructions.
An extreme point selected after taking their convex closure need not retain
the averaging identity which made it stationary.

For a least-order bad triple cluster, every pair marginal of `lambda` is
`mu^2`.  This property is preserved by every `R_v` and every convex average,
so the relevant state space is

```text
J_3^(2)(T)={nu in J_3(T): every pair marginal is mu^2}. (1.8)
```

---

## 2. Exact harmonic and random-walk annihilation

### 2.1 A harmonic joining is product

Let `p` be an irreducible recurrent symmetric law on `Z^2`.  Suppose

```text
P lambda=lambda.                                      (2.1)
```

For a continuous affine functional `F` on `J_3(T)`, define

```text
h_F(v)=F(R_v lambda).                                 (2.2)
```

Commutativity and (2.1) give

```text
sum_s p(s)h_F(v+s)
 =F(R_vP lambda)=h_F(v).                              (2.3)
```

The function `h_F` is bounded.  Recurrence of the irreducible walk implies
the bounded Liouville theorem, so `h_F` is constant.  Continuous affine
functionals separate probability measures; hence

```text
R_v lambda=lambda                 for every v in Z^2. (2.4)
```

Invariance under `R_(1,0)` makes the second coordinate relatively
independent of the other two because the invariant algebra of the ergodic
map `T` is trivial.  Invariance under `R_(0,1)` then removes the third
coordinate.  Therefore

```text
lambda=mu^3.                                          (2.5)
```

This argument uses recurrence exactly once, to pass from `P`-harmonicity
to invariance.  For adapted walks on abelian groups the broader
Choquet--Deny theorem often gives the same conclusion without recurrence.
Thus the harmonic fixed-point calculation is not a special source of
order-three rigidity; it identifies only the product endpoint.

If `M` is a `p`-stationary probability measure on a joining hull, its
barycenter

```text
bar lambda=int nu dM(nu)                             (2.6)
```

satisfies `P bar lambda=bar lambda` and is consequently `mu^3`.  The
distribution `M` may still encode moving nonproduct components whose affine
defects cancel.  Such a random joining is not a nonproduct harmonic joining:
its actual joining barycenter is product.

### 2.2 Conditional-operator factorization

Put `H=L^2_0(mu)`.  For `lambda in J_3^(2)(T)`, define the contraction

```text
C_lambda:H tensor H -> H                             (2.7)
```

by

```text
<f_0,C_lambda(f_1 tensor f_2)>
 =int conjugate(f_0(x_0))f_1(x_1)f_2(x_2)dlambda.    (2.8)
```

The remote marginal is `mu^2`, so (2.7) is well-defined on the Hilbert
tensor product.  If `U` is the Koopman unitary, then directly from (0.1),

```text
C_(R_(a,b)lambda)
 =C_lambda(U^a tensor U^b).                           (2.9)
```

Let

```text
Q=sum_(a,b)p(a,b)(U^a tensor U^b).                   (2.10)
```

Equations (1.1) and (2.9) give the exact identity

```text
C_(P^n lambda)=C_lambda Q^n.                         (2.11)
```

No limit or Fubini exchange occurs in (2.11).

### Theorem 2.1 (strong annihilation for the recurrent walk)

For the simple symmetric nearest-neighbor walk on `Z^2`, or a lazy adapted
symmetric finite-support walk,

```text
Q^n ->0 strongly on H tensor H.                      (2.12)
```

Consequently (0.2) holds for every `lambda in J_3^(2)(T)`.

#### Proof

Use the joint spectral representation of the commuting unitaries
`U tensor I` and `I tensor U`.  For an elementary tensor `f tensor g`, the
squared norm of `Q^n(f tensor g)` is

```text
int_(T^2)|p_hat(z,w)|^(2n) dsigma_f(z)dsigma_g(w).    (2.13)
```

For a lazy adapted law, `|p_hat|=1` only at `(1,1)`.  For the nonlazy simple
walk,

```text
p_hat(z,w)=(Re z+Re w)/2,                             (2.14)
```

and equality in modulus occurs only at `(1,1)` and `(-1,-1)`.  Mixing makes
every centered spectral measure atomless, so the product measure in (2.13)
charges neither exceptional point.  Dominated convergence proves (2.12)
on elementary tensors, and density plus `||Q||<=1` proves it on all of
`H tensor H`.

For centered bounded `f_i`, (2.8), (2.11), and (2.12) give

```text
int product_(i=0)^2 f_i(x_i)d(P^n lambda) ->0.       (2.15)
```

All terms involving fewer than three centered coordinates already vanish
because the pair marginals are product.  Tensor tests determine the weak
topology, so `P^n lambda->mu^3`.  QED.

The same proof yields

```text
C_(A_N lambda)=C_lambda[(N+1)^(-1)sum_(n<=N)Q^n],
C_(A_t lambda)=C_lambda[(1-t)sum_(n>=0)t^nQ^n],       (2.16)
```

and both bracketed operators converge strongly to zero, respectively as
`N->infinity` and `t->1`.  Thus Cesaro and Abel harmonicizations also
converge to product.

Theorem 2.1 pinpoints the fixed-witness issue.  For every fixed remote
observable `psi`,

```text
||C_(P^n lambda)psi||_2
 <=||Q^n psi||_2 ->0.                                 (2.17)
```

An operator norm `||C_lambda Q^n||` need not converge to zero without a
spectral gap: approximate invariant vectors may move with `n`.  Such moving
witnesses do not give one fixed correlation contradicting mixing.

---

## 3. What recurrence and the Green kernel actually say

Let `(S_n)` be simple symmetric random walk on `Z^2`, starting at zero, and

```text
G_N(v)=sum_(n=0)^N P(S_n=v).                          (3.1)
```

The local central limit theorem gives

```text
P(S_(2n)=0) asymptotic 1/(pi n),
G_N(0) asymptotic (1/pi)log N.                        (3.2)
```

The divergence in (3.2) is recurrence.  But

```text
sum_v G_N(v)=N+1,                                    (3.3)
```

so the probability occupation kernel is

```text
omega_N(v)=G_N(v)/(N+1),
omega_N(0) asymptotic log N/(pi N) ->0.               (3.4)
```

If instead one divides by `G_N(0)`, the origin coefficient stays one but

```text
sum_v G_N(v)/G_N(0)
 =(N+1)/G_N(0) asymptotic pi N/log N ->infinity.      (3.5)
```

Applying (3.5) to joinings produces a positive measure of diverging total
mass, not a probability joining.  The potential kernel
`G_N(0)-G_N(v)` uses signed differences and has mass zero; it is not a
convex averaging device either.

This separates three statements which are easily conflated:

```text
every fixed point is revisited infinitely often almost surely;
P(S_n=v)->0 for every fixed v;
the time proportion spent at v is zero.               (3.6)
```

All three hold simultaneously.  A sparse bad sequence can therefore be
hit infinitely often without contributing positive mass to any normalized
harmonic average.

### 3.1 Root separation versus signed recurrence

For `v=(a,b)` put

```text
delta(v)=min(|a|,|b|,|a-b|).                          (3.7)
```

The one-dimensional local limit bound and a union bound give, for every
fixed `R`,

```text
P(delta(S_n)<=R)=O_R(n^(-1/2)).                       (3.8)
```

Thus the random row is root-separated **in probability**, even though the
sample path returns to each collision line infinitely often.  Formula
(3.8) is fully signed: no assumption `0<a<b` is made.  Passing to one of
the six ordering cones destroys the translation-invariant walk at its
boundary; conditioning the walk to remain in a cone is a killed/Doob
process, not the convolution in (2.10).

Negative powers cause no analytic change.  The walk is symmetric, (2.10)
contains both `U^k` and `U^(-k)`, and the spectral multiplier calculation
handles all signed configurations at once.

---

## 4. Convexity and subharmonicity ledger

Let `pi=mu^3`.  For a nonnegative functional `D` on joinings, write

```text
(cal P D)(nu)=sum_s p(s)D(R_snu).                     (4.1)
```

If `D` is convex, then only

```text
D(Pnu)<=cal P D(nu)                                   (4.2)
```

is automatic.  A recurrent maximum principle would need a statement about
`D(nu)` versus `cal P D(nu)`, or a scalar orbit function already known to
be subharmonic.  Equation (4.2) gives neither.  If `D` is invariant under
every `R_s`, then `cal P D=D` trivially, but `D(Pnu)` may be much smaller
because `Pnu` is a barycenter.

### 4.1 Fixed affine and response defects

For a fixed bounded tensor `F`, put

```text
D_F(nu)=|nu(F)-pi(F)|^2.                              (4.3)
```

This is continuous and convex.  It has no universal subharmonicity along
the orbit; Section 5.1 gives `D_F(R_vnu)` equal to a delta spike.

For fixed `psi in H tensor H`, put

```text
E_psi(nu)=||C_nu psi||_2^2.                           (4.4)
```

The map `nu->C_nu psi` is affine and weak-to-weak continuous, so `E_psi`
is convex and lower semicontinuous.  It is not subharmonic; noisy parity
gives an exact line spike.  More importantly, (2.17) proves that every
fixed `E_psi` is annihilated by the random-walk average.

The intrinsic response norm

```text
M(nu)=||C_nu||^2                                     (4.5)
```

is convex up to the harmless square of a convex norm, invariant under
`R_v`, and lower semicontinuous for weak-operator convergence.  These are
the wrong properties for persistence at a weak cluster: a sequence of
operators may converge weakly to zero while all norms stay positive.  Any
survival in (4.5) can be carried by scale-dependent approximate invariant
vectors, whereas the original mixing obstruction requires fixed
observables.

The ledger can be summarized as follows.

| quantity | behavior under `R_v` | behavior under a convex average | compactness defect |
|---|---|---|---|
| fixed correlation square | can be a sparse spike | convex, usually decreases | continuous, so the spike average vanishes |
| fixed response energy | not invariant; can be a line spike | convex and killed by (2.17) | one weakly moving vector has lower-semicontinuous norm |
| maximal response norm | invariant on the orbit | convex, with no lower bound after mixing | moving near-maximizers can keep the norm large |
| TV/Hellinger/information | invariant on singular orbit mixtures | convex distance can decrease | singular mixtures can converge weakly to product |

### 4.2 Hellinger, singular mass, and information

There is an exact common-component decomposition relevant to the joining
hull.  Suppose

```text
nu=c pi+(1-c)nu_perp,       nu_perp perpendicular pi. (4.6)
```

Every translate has the same form with `R_vnu_perp perpendicular pi`.
For any countable probability weights `q(v)`, the union of the null supports
of `R_vnu_perp` is still null.  Hence

```text
sum_v q(v)R_vnu
 =c pi+(1-c)sigma_q,       sigma_q perpendicular pi. (4.7)
```

Consequently every finite-time, occupation, and Abel mixture has exactly
the same singular mass `1-c`.  With Hellinger affinity

```text
A(nu,pi)=int sqrt(dnu_ac/dpi)dpi,                     (4.8)
```

one has

```text
A(nu,pi)=sqrt(c)=A(sum_vq(v)R_vnu,pi).                (4.9)
```

Total-variation distance is likewise `1-c` (with the probability-distance
normalization), and relative entropy is infinite when `c<1` and a singular
part is present.

Nevertheless such countable mixtures may converge weakly to `pi` by
Theorem 2.1.  At the limit their singular mass and total variation drop to
zero and their Hellinger affinity jumps from `sqrt(c)` to one.  Thus these
quantities have no upper-semicontinuity in the direction the rigidity
argument needs.  Their exact invariance at every finite stage is not a
compactness theorem.

The same diagnosis applies to chi-square information, mutual information,
and maximal correlation.  They are convex or lower semicontinuous under
the relevant weak topology and can decrease under barycentric mixing.
Data processing supplies upper bounds, never the lower bound needed to
keep a transient defect at a harmonic limit.

---

## 5. Mandatory countertests

### 5.1 Delta WAP and pointwise noisy parity

Let each coordinate system be the fair Bernoulli shift and let `nu_rho` be
the iid temporal lift of

```text
P(X_n=x,Y_n=y,Z_n=z)=1/8(1+rho xyz),
0<|rho|<1.                                             (5.1)
```

It has product pair marginals and is nonproduct.  For the fixed cylinder
tensor `F=X_0Y_0Z_0`,

```text
int F d(R_(a,b)nu_rho)=rho 1_((a,b)=(0,0)).           (5.2)
```

Thus an actual stationary joining realizes the positive-definite/WAP
kernel `rho delta_0`.  At the origin its value is nonzero and all four
nearest-neighbor values vanish, so neither its modulus nor its square is
subharmonic.

For `psi(Y,Z)=Y_0Z_0`, conditioning on the entire anchor process gives

```text
C_(R_(a,b)nu_rho)psi
 =rho X_a 1_(a=b),
E_psi(R_(a,b)nu_rho)=rho^2 1_(a=b).                  (5.3)
```

The fixed response energy is a diagonal-line spike and also violates
subharmonicity at every point of that line.

Random-walk averaging makes the scalar defect

```text
int F d(P^nnu_rho)=rho p^n(0),                        (5.4)
```

which tends to zero.  Its occupation average is asymptotic to
`rho log N/(pi N)`.  Recurrence is visible only in the divergent
**unnormalized** sum.

The process measures `R_vnu_rho` are singular to `pi`: the empirical
threefold parity correlation distinguishes them almost surely.  Every
finite random-walk mixture is still singular, yet Theorem 2.1 gives

```text
P^nnu_rho ->pi.                                       (5.5)
```

This is the promised simultaneous stress on fixed witnesses, singular
mass, Hellinger distance, and weak compactness.  The joining `nu_rho` is
not an off-diagonal cluster of its Bernoulli marginal, which is mixing of
all orders; it is a countertest to the proposed functional inequalities,
not a counterexample to multiple mixing.

### 5.2 Powers of two and dissociated Riesz spikes

The R-236 dissociated positive-definite function uses

```text
v_j=(4^j,2*4^j),
phi(v_j)=alpha,
phi(sum_(j in F)v_j)=alpha^|F|,
0<alpha<1/2.                                          (5.6)
```

The bad generators are fully separated and sparse.  A two-dimensional heat
kernel bound gives

```text
P(S_n in {+-v_j:j>=1})=O(log n/n)+o(1).               (5.7)
```

Indeed only `O(log n)` spikes lie in a diffusive ball enlarged by a
`sqrt(log n)` factor, each point has mass `O(1/n)`, and the Gaussian tail
handles the remainder.  Thus recurrence of every individual lattice point
does not give positive occupation density to the spike family.  The same
argument applies to the explicit powers-of-two AP set

```text
B_pow={(2^j,2^(j+1)):j>=1}.                           (5.8)
```

Every point of `B_pow` is recurrently revisited, while the normalized
occupation of the whole set still tends to zero.

There is also an exact spectral statement.  If `phi=nu_hat` for the Riesz
product measure `nu`, then for a lazy adapted walk

```text
sum_v p^(*n)(v)phi(v)=int p_hat(z)^n dnu(z) ->0.       (5.9)
```

The Riesz product is nonatomic and `|p_hat(z)|<1` away from the trivial
character.  Dominated convergence proves (5.9).  Positive definiteness,
WAP, and recurrence therefore do not manufacture an invariant atom from
dissociated transient spikes.

### 5.3 Primitive Markov recurrence

R-236 gives a genuine primitive mixing sign chain with one fixed filter
`0<a<b`:

```text
X_(n+b)=X_nX_(n+a)epsilon_n,
E epsilon_n=rho,
c(a,b)=rho,
c(2a,2b)=rho^3.                                      (5.10)
```

Thus even within one mixing `Z`-process, composition can attenuate a defect
from `rho` to `rho^3`; there is no scale-free subharmonic lower bound under
addition or doubling.

A local version targets the random-walk neighbors themselves.  For any
finite list of non-translation-equivalent triple shapes, the finite-range
Walsh Gibbs moment map has identity derivative at the fair iid law:

```text
sum_n E_0[chi_A chi_(B+n)]
 =1_(A is a translate of B).                          (5.11)
```

After including the singleton shape with target mean zero, the inverse
function theorem therefore gives a primitive finite-state mixing chain
with a sufficiently small prescribed centered coefficient at one shape and
zero coefficients at its four neighboring parameter shapes.
Hence no universal nearest-neighbor subharmonicity of `|c|`, `|c|^2`, or a
fixed finite response witness follows from stationarity, positivity, or
one-generator origin.  Translating all indices handles negative and
interlaced configurations; (5.11) depends only on shape classes.

This is a finite local obstruction, not an escaping fixed-height bad
sequence.  It is exactly what is needed to rule out a formal convexity or
Markov recurrence identity.

### 5.4 Nonergodic selector

Ergodicity in (2.5) is indispensable.  Let

```text
X={+-1} times B,
T(z,b)=(z,Sb),                                        (5.12)
```

where `B` is a Bernoulli shift and the first sign is invariant.  Couple the
three invariant signs by the noisy-parity law (5.1), and take the three
Bernoulli fibers independently.  The resulting joining has every pair
marginal product and is nonproduct, but

```text
R_vlambda=lambda                    for every v in Z^2. (5.13)
```

It is a nonproduct harmonic joining for every walk.  Its defect lives
entirely in the invariant selector.  A mixing transformation has no such
selector, which is exactly why the harmonic fixed point in Section 2 is
product.

---

## 6. Doob transforms, bad-level conditioning, and extremality

Let

```text
B_eta={v:|c(v)|>=eta}.                                (6.1)
```

After splitting into finitely many complex phases, a hitting distribution
`omega` supported on one phase sector of `B_eta` gives a mixture

```text
Lambda_omega=sum_v omega(v)R_vlambda                 (6.2)
```

whose chosen affine coefficient may remain nonzero.  This observation does
not produce a harmonic joining.

1. An irreducible recurrent walk on `Z^2` has no stationary probability on
   its location space.  It is null recurrent.  Hitting weights solve a
   boundary-value equation with a source or killing term, not
   `omega=omega*p`.
2. A positive `p`-harmonic function on all of `Z^2` is constant.  Its Doob
   transform is the original walk and Theorem 2.1 applies.
3. A nonconstant Doob function must be harmonic only on a killed domain,
   such as the complement of `B_eta` or one ordering cone.  Then

   ```text
   p^h(x,y)=p(y-x)h(y)/h(x)                           (6.3)
   ```

   depends on the current location and is no longer group convolution.
   The operator factorization (2.11), the translation symmetry, and the
   unweighted graph-row tag are lost.
4. Conditioning on a return `S_tau=0` merely returns `R_0lambda=lambda`.
   It supplies no new stationary point.  Conditioning on a distant bad hit
   gives (6.2), an external random-index mixture rather than a limit of one
   deterministic graph joining.

Extremality does not restore what conditioning removed.  Taking an extreme
point of a convex set subject to a positive defect can return an orbit
cluster, but the set cut out by that defect is not `P`-invariant.  Taking an
ergodic component of a stationary measure on the hull preserves
stationarity of the **distribution**, while its joining barycenter remains
`mu^3`; conditioning on a correlation phase destroys that stationarity.

Even when an extreme point of a closed convex orbit hull lies in the orbit
closure, selecting it only recovers another transient cluster like the one
with which we started.  There is no implication that it is harmonic, and
no mechanism turns its weighted displacement law into an unweighted
separated sequence.  This is the precise failure of the proposed
extremal/Doob promotion.

---

## 7. Relation to R-236 and extension to higher orders

R-236 proves that a fixed-height root-proper bad set contains no IP family.
Its idempotent calculation uses iterated addition of independently chosen
rows.  Recurrent averaging uses instead a probability distribution whose
mass diffuses over all sums, returns, and cancellations.  Equations (3.2)
--(3.5) show why repeated visits do not keep a fixed threshold, while
Theorem 2.1 shows directly that every fixed response is annihilated.

There is therefore no conflict:

```text
bad transient cluster
  --finite translate--> bad orbit point with graph provenance;

bad transient cluster
  --convex random-walk averaging--> product harmonic barycenter;

bad IP family
  --idempotent limit--> impossible by R-236.           (7.1)
```

The harmonic-operator calculation has an all-order analogue.  For an
`r`-fold joining with every proper marginal product, put

```text
C_lambda:H^(tensor r-1)->H,
Q=sum_(v in Z^(r-1))p(v)
       (U^(v_1) tensor ... tensor U^(v_(r-1))).        (7.2)
```

Then exactly

```text
C_(P^nlambda)=C_lambda Q^n.                           (7.3)
```

For a lazy adapted finite-support walk, mixing and the product spectral
measure again give `Q^n->0` strongly.  Thus the **negative** conclusion
that harmonic averaging loses every fixed top-order response extends to
all finite orders.

Recurrence does not extend: the simple walk on `Z^(r-1)` is transient for
`r>=4`.  Nor may an order-three rigidity statement be promoted by taking
triple marginals.  At a least failure of order `r>3`, every proper marginal,
including every triple marginal, is already product and contains no defect.
Any genuine all-orders theorem must work in the full `Z^(r-1)` root lattice
or prove a separate reduction; none is supplied by potential theory here.

---

## 8. Exact frontier

The potential-theoretic route yields two useful theorems and one definitive
obstruction.

* Every recurrent-walk harmonic threefold joining of a mixing system is
  product.
* More strongly, random-walk, occupation, and Abel averages of every
  pairwise-product joining converge weakly to product, with the exact
  conditional-channel factorization (2.11).
* Recurrence cannot be used to infer that a transient nonzero defect
  survives this averaging.  Fixed witnesses vanish; intrinsic norms have
  moving witnesses or the wrong semicontinuity; Green normalization either
  gives vanishing probability mass or ceases to be a joining; and Doob
  conditioning loses convolution and unweighted graph provenance.

A continuation would require an origin-specific **upper-semicontinuous**
nonproduct quantity `D`, together with a genuine inequality preventing
`D(Pnu)` from dropping under barycentric averaging, or a theorem converting
weighted hitting mixtures back into one unweighted separated graph row.
No candidate audited here has either property, and noisy parity already
rules out the natural fixed-witness subharmonic inequalities.

Status: completed obstruction audit.  No multiple-mixing theorem and no
counterexample are claimed.
