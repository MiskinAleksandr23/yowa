# R-599 — Continuous spectral packets, replica collisions, and the escaping-diagonal wall

## 0. Verdict

Let `r=s+1>=3` be a least failed order, let

```text
lambda_m=(T^(p_0(m)),...,T^(p_s(m)))_*mu ->lambda,
min_(i!=j)|p_i(m)-p_j(m)| ->infinity,                  (0.1)
```

and let `0!=rho` be the fixed common spectral submeasure supplied by
R-160.  Since `T` is mixing, `rho` is Rajchman and purely continuous.
R-591 shows that a genuine atom in the limiting joining can nevertheless
be singular to the product law and can pull back only as an escaping
source approximate eigenvector.  This report tests whether shrinking
copies of `rho`, Cartesian replication, conjugate tensor powers, or
bounded symmetric collision detectors close that gap.

They do not.  The exact conclusions are:

1. If `I_n` shrinks to `zeta` and `alpha_n=rho(I_n)`, then an unnormalized
   `d`-fold packet tensor has squared norm and total spectral mass

   ```text
   alpha_n^d ->0.                                      (0.2)
   ```

   Unit normalization costs `alpha_n^(-d/2)`.  Its spectral law is a
   normalized convolution of packet restrictions and can converge to
   `delta_(zeta^(a-b))`, but it is atomless at every finite `n`.

2. For two independent spectral labels, the exact diagonal has zero
   product measure.  Same-bin collision mass for a fine partition is

   ```text
   c_d(P)=sum_(B in P)rho(B)^d ->0,       d>=2.         (0.3)
   ```

   Conditioning on the collision and dividing by `sqrt(c_d(P))` produces
   a norm-one approximate eigenvector.  It converges weakly to zero.  The
   point mass appears only in the weak limit of its **spectral measures**,
   not as a vector in the Hilbert space.

3. A bounded Fejer packet `b_L=A_(L,zeta)h` retains
   `||b_L||_infinity<=||h||_infinity`, but its mass
   `beta_L=||b_L||_2^2` tends to zero.  Normalization loses the inherited
   bound, and the normalized eigen-defect is only

   ```text
   ||(U-zeta)b_L||_2/sqrt(beta_L)
       <=2||h||_2/(L sqrt(beta_L)).                    (0.4)
   ```

   Rajchman continuity supplies no lower rate for `beta_L`.

4. Growing Cartesian replicas and a bounded nonlinear statistic can
   restore a nondegenerate bounded law.  It can even give uniformly
   bounded approximate invariant/eigen vectors.  In one fixed countable
   Cartesian power these vectors may be placed on fresh coordinate blocks,
   where they converge weakly to zero exactly.  Approximate invariance is
   not an eigenvector.

5. Every fixed Cartesian power preserves the literal separated row and
   every proper role marginal.  The countable power

   ```text
   T_infinity=T^(tensor Natural),
   lambda_infinity=lambda^(tensor Natural)             (0.5)
   ```

   is itself the cluster of the same row.  Thus the escape example uses
   one fixed mixing transformation, not moving centralizers.  What moves
   is the packet scale, replica block, Fejer window, and detector.

6. Decoupled replica tensors are spectrally classified and cannot create
   an atom from a continuous measure.  A repeated-index self-collision such
   as `|h|^2` is different: its spectrum is not determined by `sigma_h`.
   A bounded vector can have Haar spectrum while its centered square is an
   exact period-two eigenvector.  Such a detector reveals a compact factor
   already present in the ambient action; it does not manufacture one from
   continuous spectral mass.  Excluding this inside a genuine cluster is
   precisely the unresolved compact-secret problem, not a consequence of
   R-160.

7. Haar/Lebesgue packets attain all normalization losses explicitly.
   Singular Rajchman packets have no usable uniform small-ball rate.
   Gaussian packets give bounded nontrivial approximate-invariant radial
   detectors while the Gaussian action remains weakly mixing.  Noisy
   parity recovers a compact phase exactly when its spectral atom was
   already nonzero; its pure-Haar endpoint reproduces packet escape only.

Therefore same-packet collision is a sharp stress, but it supplies no
nonzero compact/eigen component of the given genuine off-diagonal cluster.
It can create an eigenfunction in an additional distributional or
ultrapower limit, or amplify an eigencomponent already present in a
self-collision.  Neither conclusion lowers the original order.

---

## 1. The common submeasure has no physical frequency tag

Use the convention

```text
hat(sigma_h)(k)=<h,U^k h>.                             (1.1)
```

R-160 gives

```text
0!=rho<=sigma_(f_0),
rho<=sigma_(f_1)*...*sigma_(f_s).                      (1.2)
```

After rescaling, take `rho` to be a probability measure.  In the cyclic
spectral models on the two sides of (1.2), multiplication by the square
root of the appropriate Radon--Nikodym derivative produces vectors `a`
and `b` with

```text
sigma_a=rho=sigma_b.                                  (1.3)
```

This gives a unitary spectral identification between their cyclic
subspaces.  It does **not** give a positive Markov map, an `L-infinity`
map, a samplewise frequency label, or a rolewise measurable equality.
Treating the common spectral parameter as a random observable is an
extra diagonal coupling not contained in (1.2).

Mixing makes every centered spectral measure Rajchman.  The Rajchman band
lemma of R-160 therefore gives

```text
rho({z})=0 for every z,
hat rho(k)->0 as |k|->infinity.                        (1.4)
```

Fix `zeta` in the support of `rho` and arcs `I_n` decreasing to `{zeta}`.
Put

```text
alpha_n=rho(I_n)>0,       a_n=E_U(I_n)a.               (1.5)
```

Continuity from above gives

```text
alpha_n->rho({zeta})=0,
||a_n||_2=sqrt(alpha_n).                               (1.6)
```

The normalized packet `e_n=a_n/sqrt(alpha_n)` has unit norm and spectrum
`rho|I_n/alpha_n`.  If the angular diameter of `I_n` is `epsilon_n`, then

```text
||(U-zeta)e_n||_2<=epsilon_n.                          (1.7)
```

Moreover `e_n->0` weakly.  Indeed, for every fixed `g`,

```text
|<g,e_n>|<=||E_U(I_n)g||_2 ->||E_U({zeta})g||_2=0.    (1.8)
```

The last equality uses absence of a source eigenvalue.  Equations
(1.6)--(1.8) are the elementary packet form of the R-591 escaping-vector
wall.

---

## 2. Conjugate tensor packets and the exact collision mass

Let `a,b>=0`, `d=a+b>=1`, and use distinct independent Cartesian copies.
On the corresponding tensor/conjugate-tensor space define

```text
w_n=a_n^(tensor a) tensor conjugate(a_n)^(tensor b),
e_(n,a,b)=alpha_n^(-d/2) w_n.                         (2.1)
```

Then

```text
||w_n||_2^2=alpha_n^d,
||e_(n,a,b)||_2=1.                                    (2.2)
```

The normalized spectral law is

```text
(rho|I_n/alpha_n)^(*a)
  * (check(rho|I_n/alpha_n))^(*b),                    (2.3)
```

where `check rho(A)=rho(conjugate A)`.  It is supported within
`O(d epsilon_n)` of `zeta^(a-b)`.  Hence

```text
||(U^(tensor a) tensor conjugate(U)^(tensor b)
       -zeta^(a-b))e_(n,a,b)||_2=O(d epsilon_n).       (2.4)
```

### Lemma 2.1 (finite decoupled powers remain atomless)

If `nu` is atomless and `eta` is any finite measure on the circle, then
`nu*eta` is atomless.  Consequently every measure in (2.3) is atomless.

#### Proof

For every `z`,

```text
(nu*eta)({z})=integral nu({z conjugate(w)}) deta(w)=0. (2.5)
```

Iterate.  QED.

Thus (2.3) may converge weakly to a point mass, but no finite packet tensor
has an eigenatom.  The total unnormalized mass (2.2) vanishes.

### 2.1 Fine-partition collision theorem

The same fact has an exact birthday-collision form.  Let `P_n` be nested
finite Borel partitions with mesh tending to zero and `rho`-null
boundaries.  Write

```text
alpha_(n,B)=rho(B),
c_(d,n)=sum_(B in P_n)alpha_(n,B)^d.                  (2.6)
```

For `d>=2`,

```text
c_(d,n)
 <=(max_(B in P_n)alpha_(n,B))^(d-1)->0.             (2.7)
```

In the cyclic representation `a=1 in L2(rho)`, put

```text
K_(d,n)=c_(d,n)^(-1/2)
  sum_(B in P_n) 1_B^(tensor d).                      (2.8)
```

For a balanced conjugate tensor, take half the factors in the conjugate
space.  Orthogonality of distinct cells gives

```text
||K_(d,n)||_2=1.                                      (2.9)
```

Its support is the event that all `d` independent spectral labels fall in
the same cell, whose product mass is exactly `c_(d,n)`.  In the balanced
case the spectral phase is within `O(d mesh(P_n))` of `1`, so `K_(d,n)` is
an approximate invariant vector.

It is nevertheless weakly null.  The same-cell neighborhoods decrease to
the exact diagonal, and the diagonal has `rho^d`-measure zero.  For any
fixed `G in L2(rho^d)`, absolute continuity of the integral gives

```text
|<G,K_(d,n)>|
 <=||G 1_(same-cell(P_n))||_2 ->0.                    (2.10)
```

The normalization in (2.8) is exactly the missing diagonal singularity.
The true diagonal coupling would put positive mass on equal frequencies
and would push forward to `delta_1`; independent Cartesian replicas put
zero mass there.

For `N` iid frequency labels, the expected number of `d`-tuples in one
cell is

```text
binom(N,d)c_(d,n).                                    (2.11)
```

Choosing `N^d c_(d,n)` of order one makes a birthday statistic
nondegenerate, but both `N` and the statistic then move with `n`.  More
importantly, the spectral parameter in a cyclic representation is not a
measurable frequency label in the original probability system.  A
physical realization requires time filters or another singular coupling.

---

## 3. Fejer packets: exact mass, defect, and lost bounds

For bounded centered `h`, define

```text
A_(L,zeta)=1/L sum_(k=0)^(L-1) conjugate(zeta)^k U^k,
b_L=A_(L,zeta)h,
beta_L=||b_L||_2^2.                                   (3.1)
```

The spectral multiplier is

```text
a_(L,zeta)(z)=1/L sum_(k=0)^(L-1)(conjugate(zeta)z)^k,
beta_L=integral |a_(L,zeta)|^2 d sigma_h.             (3.2)
```

If `sigma_h({zeta})=0`, the modulated mean ergodic theorem gives

```text
beta_L->0.                                            (3.3)
```

The raw average is bounded and has an exact boundary defect:

```text
||b_L||_infinity<=||h||_infinity,
||(U-zeta)b_L||_2<=2||h||_2/L.                        (3.4)
```

After unit normalization `q_L=b_L/sqrt(beta_L)`,

```text
||q_L||_2=1,
||q_L||_infinity<=||h||_infinity/sqrt(beta_L),
||(U-zeta)q_L||_2<=2||h||_2/(L sqrt(beta_L)).         (3.5)
```

The `L-infinity` line is the only inherited bound; it need not be sharp in
every system, but it diverges sharply in the Haar example below.  For a
`d`-fold normalized tensor the inherited bound deteriorates as
`beta_L^(-d/2)`.

Rajchman decay does not imply `L sqrt(beta_L)->infinity`.  A singular
Rajchman measure may have arbitrarily irregular small-ball mass.  Thus
Fejer normalization does not even give a universal approximate-eigenvector
rate.  Exact spectral projections give (1.7), at the cost of having no
physical `L-infinity` control.

---

## 4. Cartesian sums and bounded symmetric detectors

Take `N` independent copies of a centered packet `q` with

```text
E|q|^2=1,
E q^2=0,
kappa=E|q|^4<infinity.                                (4.1)
```

The circularity assumption is only for a clean ledger.  Put

```text
Z_N=N^(-1/2)sum_(j=1)^N q_j.                          (4.2)
```

Then `E|Z_N|^2=1` and

```text
E|Z_N|^4=2+(kappa-2)/N.                               (4.3)
```

The centered collision statistic decomposes exactly as

```text
|Z_N|^2-1=D_N+C_N,
D_N=1/N sum_j(|q_j|^2-1),
C_N=1/N sum_(j!=k)q_j conjugate(q_k).                 (4.4)
```

The two terms are orthogonal and

```text
||D_N||_2^2=(kappa-1)/N,
||C_N||_2^2=(N-1)/N.                                  (4.5)
```

Thus repeated-index collisions vanish when the packet kurtosis is
uniformly bounded.  They can survive only when `kappa` grows on the scale
of `N`.  If `q=b/sqrt(beta)` with `|b|<=B`, then

```text
kappa<=B^2/beta,                                      (4.6)
```

so the collision scale is `N` of order `1/beta`.  This is again a growing
replica count tied to the shrinking packet mass.  The off-diagonal term
`C_N` already has stable norm, but it is a decoupled conjugate tensor and
has continuous spectrum at every fixed scale by Lemma 2.1.

### 4.1 Bounded radial hardening gives approximate invariance only

Suppose `||(U-zeta)q||_2<=epsilon`.  The same is true for `Z_N`.  Let
`psi:[0,infinity)->[-M,M]` be Lipschitz and put

```text
F_N=psi(|Z_N|^2)-E psi(|Z_N|^2).                      (4.7)
```

Since `||UZ_N||_2=||Z_N||_2=1`,

```text
E ||UZ_N|^2-|Z_N|^2|<=2epsilon.                       (4.8)
```

Using `|F_N o U-F_N|<=2M` gives

```text
||F_N o U-F_N||_2^2<=8 M Lip(psi) epsilon.            (4.9)
```

If the replica CLT makes `Z_N` approach a standard circular Gaussian and
`psi` is nonconstant, `||F_N||_2` stays bounded below.  After normalization
this is a uniformly bounded, nontrivial approximate invariant sequence.

For a nontrivial phase power use a bounded Lipschitz equivariant map such
as

```text
phi_d(z)=z^d/(1+|z|^d),
phi_d(zeta z)=zeta^d phi_d(z).                        (4.10)
```

after a harmless Lipschitz smoothing near zero when needed.  It gives the
same conclusion at phase `zeta^d`.

In an ergodic system with no `zeta^d` eigenvalue, every bounded normalized
sequence satisfying the approximate eigenrelation converges weakly to
zero: every weak cluster point would be an actual eigenvector.  Bounded
hardening therefore repairs distributional attenuation but not norm
escape.

---

## 5. Self-collisions are not determined by the linear spectrum

Lemma 2.1 applies only when the tensor factors live in distinct independent
Cartesian copies.  A repeated physical index replaces

```text
q(x_1)conjugate(q(x_2))
```

by `|q(x)|^2`.  The spectral measure of this nonlinear function is not
determined by `sigma_q`.

### Proposition 5.1 (Haar linear spectrum with a compact square)

Let `Theta` be uniform on `Z/2Z`, let `(xi_t)` be an iid fair-sign process,
and let

```text
S(Theta,(xi_t))=(Theta+1,(xi_(t+1))).                 (5.1)
```

Choose distinct positive numbers `a_0,a_1` and put

```text
h_t=a_(Theta+t) xi_t.                                 (5.2)
```

The product of a Bernoulli shift and the ergodic two-cycle is ergodic.  For
every `k!=0`, independence and centering of the signs give

```text
E conjugate(h_0)h_k=0.                                (5.3)
```

Thus `h_0` has normalized Haar spectral type.  But

```text
|h_t|^2=a_(Theta+t)^2,
|h_t|^2-E|h_t|^2=c(-1)^(Theta+t),       c!=0,          (5.4)
```

is an exact `-1` eigenvector.

This example is not mixing and is not claimed to be a genuine
off-diagonal cluster of powers of a mixing transformation.  It proves the
logical boundary: continuity, even Haar spectrum and boundedness of `h`,
does not control self-collision eigencomponents.  If the same phenomenon
occurs in a genuine limiting joining, the compact factor was already
present in that joining and the self-square merely detects it.  Proving or
excluding that possibility requires the origin-sensitive theorem left open
by R-591/R-595.

In a mixing source action, every centered `|h|^2` has Rajchman spectrum, so
Proposition 5.1 cannot occur before taking the off-diagonal cluster limit.
Interchanging the self-collision with that singular limit is exactly the
unsafe step.

---

## 6. One fixed countable product and the literal row ledger

Put

```text
X_infinity=X^Natural,
mu_infinity=mu^Natural,
T_infinity=T^(tensor Natural).                        (6.1)
```

As in R-434, `T_infinity` is mixing.  Its graph joining along the literal
same row is

```text
Lambda_m=(Id,T_infinity^(p_1(m)),...,T_infinity^(p_s(m)))_*mu_infinity
        =lambda_m^(tensor Natural).                   (6.2)
```

Cylinder convergence gives

```text
Lambda_m->lambda_infinity=lambda^(tensor Natural).    (6.3)
```

For every proper role set `J`,

```text
(lambda_infinity)_J
  =(lambda_J)^(tensor Natural)
  =(mu^J)^(tensor Natural)
  =(mu_infinity)^J.                                   (6.4)
```

Thus countable Cartesian replication loses neither genuine graph origin
nor proper marginals.

All packet tensors and replica statistics above can be placed on finite,
pairwise disjoint coordinate blocks of this one system.  If the centered
statistic at scale `n` uses a fresh block, then for every fixed cylinder
test `G`,

```text
<G,F_n>=0                                             (6.5)
```

eventually.  Hence `F_n->0` weakly without invoking any spectral theorem.

### 6.1 Legal limit order

A Fejer window of length `L` pulled back through (0.1) uses primitive time
blocks

```text
[p_i(m),p_i(m)+L),       0<=i<=s.                     (6.6)
```

The lawful order is:

1. fix packet/Fejer scale `L` and replica count `N`;
2. send `m->infinity`, using lower-order mixing for this fixed finite
   family;
3. only in the limiting Cartesian joining send `N` and/or `L` to infinity.

A slow diagonal may choose `L_n,N_n` first and then choose `m_n` with

```text
L_n=o(min_(i!=j)|p_i(m_n)-p_j(m_n)|),                 (6.7)

```

and with all required fixed finite tests accurate.  This preserves literal
separation, but its functions, dimensions, and tests move with `n`.
Ordinary lower-order mixing supplies no estimate uniform in `L_nN_n`.

### 6.2 Why the sequence cannot be frozen

If normalized packet vectors on independent coordinates have continuous
spectral laws `nu_n` and `sum|c_n|^2<infinity`, then the fixed vector

```text
F=sum_n c_n e_n^(n)                                   (6.8)
```

has spectral measure `sum_n|c_n|^2 nu_n`, which is still atomless.
Finite decoupled polynomial/tensor detectors give finite sums of
convolutions and remain atomless after constants are removed.  A fixed
centered bounded observable in the mixing source `T_infinity` is Rajchman.
Finally, a permutation-invariant tail statistic of independent Cartesian
copies is constant by the iid zero--one law.

Thus an atom can be seen only after an additional moving-observable or
distributional limit.  Such a limit belongs to an ultrapower/extension; it
is not an eigenfunction of the fixed cluster `lambda_infinity`.

---

## 7. Proper marginals versus secrecy of the detector

Equation (6.4) is exact and survives every Cartesian power.  Applying a
full-role detector does not change those coordinate marginals.  It does
not follow that the new detector label is independent of every proper role
block.

Linear top-sector degeneracy only says

```text
E(h|proper roles)=0.                                  (7.1)
```

It does not imply

```text
E(|h|^2|proper roles)=E|h|^2.                         (7.2)
```

For a product tensor `h=product_i f_i(x_i)`, the left side of (7.2) is in
general a nonconstant product of the observed squared amplitudes.  A
Gaussian or bounded radial collision detector can therefore leak proper
role information at every finite replica count.  Conditional laws may
self-average as `N->infinity` under additional moment hypotheses, but that
is again an outer growing-replica limit, not exact finite secrecy.

Hard parity/unit-modulus perfect secrets are different: the root phase is
already independent of every proper role block, so functions of independent
replicas of that root retain secrecy.  That extra property is not supplied
by the common submeasure (1.2).

---

## 8. Stress models

### 8.1 Haar/Lebesgue: every loss is sharp

Let `(X_t)` be an iid Haar-circle process and `h=X_0`.  Its spectral measure
is Haar measure.  At `zeta=1`,

```text
b_L=1/L sum_(t=0)^(L-1)X_t,
beta_L=E|b_L|^2=1/L.                                  (8.1)
```

The normalized packet `q_L=sqrt(L)b_L` satisfies

```text
||q_L||_2=1,
||q_L||_infinity=sqrt(L),
||(U-1)q_L||_2^2=2/L,
E|q_L|^4=2-1/L.                                       (8.2)
```

With `N` independent Cartesian replicas,

```text
Z_(L,N)=N^(-1/2)sum_(j=1)^N q_(L,j)
```

is the normalized sum of `LN` iid Haar phases, so

```text
E|Z_(L,N)|^4=2-1/(LN),
Var(|Z_(L,N)|^2)=1-1/(LN),
||(U-1)Z_(L,N)||_2^2=2/L.                             (8.3)
```

The unbounded collision retains norm, while its essential supremum grows
like `LN`.  For the bounded detector `psi(r)=min(r,1)`, the circular
Gaussian limit has

```text
Var(psi(|G|^2))=1-2/e-1/e^2>0.                        (8.4)
```

Equations (4.8)--(4.9) make the centered detector approximately invariant,
but it remains weakly null in the mixing Bernoulli product.

### 8.2 Singular Rajchman packets

Let `rho` be any singular Rajchman probability measure.  For every support
point `zeta`, exact restrictions to shrinking arcs still satisfy
(1.5)--(2.4).  No atom appears at finite scale.  Unlike Haar measure,
there is no universal law

```text
rho(I_epsilon(zeta)) asymptotic epsilon^d.             (8.5)
```

and no lower bound for the Fejer mass `beta_L` follows from Rajchman decay.
Replica counts needed for birthday or kurtosis balance can therefore grow
arbitrarily irregularly.  This destroys every proposed scale-free bounded
detector estimate.

### 8.3 Gaussian packets

In the stationary circular Gaussian system with atomless first-chaos
spectral measure `rho`, the normalized exact packet `e_n` is a standard
complex Gaussian for every `n`.  Hence a bounded nonconstant radial
function of `|e_n|^2` has a norm bounded away from zero independently of
the packet mass.  Equation (1.7) and the Lipschitz estimate (4.9) make it an
approximate invariant sequence.

If `rho` is Rajchman, the Gaussian action is mixing; if merely atomless, it
is weakly mixing.  In either case it has no nonconstant compact factor, and
the centered radial detectors converge weakly to zero.  Gaussianization
therefore demonstrates rather than repairs the approximate/eigen gap.

### 8.4 Hard and noisy parity

For the R-591 period-`q` root character, write

```text
sigma_R=A delta_zeta+(1-A)m_circle,
A=|E zeta^E|^2.                                      (8.6)
```

The modulated Fejer mass is exactly

```text
||A_(L,zeta)R||_2^2=A+(1-A)/L.                        (8.7)
```

If `A>0`, the bounded averages converge in `L2` to the already existing
compact phase; packet mass does not vanish.  At the hard endpoint `A=1`
the root is itself an eigenphase.  At the fully noisy endpoint `A=0`, the
root spectrum is Haar and (8.1)--(8.4) apply: collision detectors give only
escaping approximate invariance.  Thus noisy parity contains an eigenfactor
exactly when an atom was present before replication.

These parity joinings have exact proper role marginals.  As in R-591, the
abstract hard/noisy models are not asserted to be separated-power clusters
of one mixing generator.

---

## 9. Exact frontier and quantifier audit

The packet route would close the R-591 gap only if it supplied at least one
of the following genuinely new statements:

1. a fixed positive diagonal coupling of the two copies of `rho`, rather
   than conditioning on events of mass `c_(d,n)->0`;
2. a uniformly bounded positive/Markov realization of the normalized
   spectral packet identification;
3. one fixed replica count and one fixed bounded full-role detector whose
   compact projection is nonzero;
4. a uniform interchange of the row limit with `L,N->infinity` while the
   primitive blocks remain separated;
5. an origin-sensitive theorem excluding or factorizing nonlinear
   self-collision eigencomponents.

R-160 supplies none of these.  Its common submeasure is a Hilbert spectral
overlap.  R-591 explains why a true atom would require a singular diagonal
restriction.  The factors `alpha_n^(-d/2)` and `c_(d,n)^(-1/2)` computed
here are that singularity in packet coordinates.

The order of every legal argument is:

```text
fixed packet/filter and fixed finite replicas
  -> off-diagonal row limit
  -> optional replica/packet outer limit.             (9.1)
```

Reversing the arrows asks ordinary mixing to control moving tests.
Diagonalizing after choosing all finite data is legal but yields a moving
weakly-null sequence.  A weak limit of the associated spectral measures is
not the spectral measure of a weak limit vector: norms have escaped.

**Status.**  Continuous packet and same-cell collision amplification are
closed as a route from the R-160 common submeasure to a nonzero eigenvector.
The report neither excludes nor constructs a singular high-rank compact
secret in a genuine cluster.  It identifies nonlinear self-collision and
origin-sensitive limit interchange as the only places where that unresolved
sector can enter.

---

## 10. Registry summary

**Exact theorem.**  Fixed finite decoupled packet tensors of a continuous
spectral measure remain atomless.  Shrinking same-packet and same-cell
collisions have raw squared mass `alpha^d` and `sum_B alpha_B^d`; unit
normalization produces weakly-null approximate eigenvectors.

**Physical audit.**  Fejer filters retain boundedness only before their
vanishing `L2` mass is normalized.  Growing Cartesian replicas and bounded
symmetric detectors can retain variance and approximate invariance, but in
one fixed countable product with the literal same row they escape on fresh
coordinate blocks.  Proper role marginals remain exact; secrecy of the
nonlinear detector does not follow.

**Boundary.**  A self-square may reveal a compact factor invisible to the
linear continuous spectrum.  This is pre-existing nonlinear compact
structure, not an atom created by independent packet collision.  Haar,
singular Rajchman, Gaussian, and noisy-parity stresses attain all sides of
the ledger.
