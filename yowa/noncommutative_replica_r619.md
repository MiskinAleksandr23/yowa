# R-619 — Noncommutative replicas, standard-form sectors, and the fixed-detector boundary

## 0. Verdict

This route does **not** prove that twofold mixing implies mixing of all
finite orders.  It gives a fairly sharp reason why the most natural
operator/replica versions do not yet constitute such a proof.

Assume, for contradiction, that `r>=3` is the least failed order.  A bad
separated row has an off-diagonal graph cluster `lambda` on `X^r`.  All
proper marginals of `lambda` are product, but `lambda` is not product.
Grouping the zeroth role against the other `d=r-1` roles gives a nonzero
centered Markov intertwiner

```text
C : L2_0(X) -> L2_0(X^d),       C U = U^(tensor d) C.       (0.1)
```

The following conclusions are exact.

1. `C` is positive, unital before centering, trace preserving in the
   Markov sense, completely positive at the commutative algebra level,
   and satisfies every usual block-matrix positivity inequality.  If it
   is nonzero on the centered subspace, it is necessarily **noncompact**.
   In fact `C* C` has an infinite-dimensional spectral subspace bounded
   away from zero.  Thus no Schatten, determinant, finite-rank, or
   trace-Renyi sector contains the defect.

2. The product joining `pi=mu^r` is ergodic.  The invariant Lebesgue
   decomposition is

   ```text
   lambda = c pi + (1-c) eta,       eta perpendicular pi,   0<=c<1. (0.2)
   ```

   Every centered top correlation is carried by `eta`.  Standard-form
   support projections and Hellinger/Renyi powers see this singularity
   exactly, but every separating projection is a full-role observable.
   It cannot be measurable in any proper face because all proper
   marginals agree.

3. For `0<alpha<1`, independent `N`-replication and Poissonization give

   ```text
   H_alpha(lambda^N,pi^N)=c^(alpha N),
   H_alpha(Pois_t(lambda),Pois_t(pi))
       = exp(-t(1-c^alpha)).                              (0.3)
   ```

   These are discrimination identities, not order-descent identities.
   Their support tests still use all `r` roles.  Taking `N` or `t` to
   infinity is a moving sector unless a single finite sector is first
   converted into a fixed two-point orbit coefficient.

4. If `A_m` are contractions with `A_m -> 0` in WOT, then every fixed
   tensor, symmetric, exterior, full-Fock, or bosonic-Fock sector tends
   weakly to zero.  On Fock space,

   ```text
   Gamma(A_m) -> P_vacuum in WOT.                         (0.4)
   ```

   Nevertheless `A_m* A_m` can be identically `I`.  A moving orthogonal
   channel has exactly this property.  Recovering its dagger energy
   requires the detector `A_m h`, which moves with `m`.

5. Shared-anchor conditional replication is nonlinear and is not
   continuous in the graph limit.  On a Bernoulli shift, the genuine graph
   kernels `y=T^m x` converge to the independent kernel, while their
   relative squares have `y_1=y_2` identically.  Equivalently, on the
   centered Koopman space,

   ```text
   J_m -> 0 in WOT,       J_m*J_m=I,       0*0=0.          (0.5)
   ```

   This fails at the product limit of an all-orders-mixing system, so it
   cannot be repaired by an unproved interchange of conditional replicas
   and ordinary graph limits.

6. Fractional Hilbert-space powers do not in general remain Markov or CP.
   A four-cycle Markov operator `P=A* A` is positive, but `P^(1/2)` has the
   negative matrix entry `(1-sqrt(2))/4`.  Thus analytic continuation in
   replica number does not itself construct a probability joining.

No fixed bounded observables `F,G` and no mixing extension with an
unbounded lag have been obtained.  That is the required output: without
such fixed `F,G`, (0.1)--(0.5) do not contradict twofold mixing.  The exact
remaining assertion is a **same-generator, graph-origin, fixed-sector
selection theorem** which is not implied by positivity, standard form,
integer or fractional replicas, or qualitative WOT convergence.

---

## 1. Quantifiers and the conversion that would actually suffice

Let `(X,B,mu,T)` be an invertible probability-preserving automorphism and
write

```text
U f = f o T
```

for its Koopman unitary.  Suppose `T` is twofold mixing and that `r` is the
least integer for which `r`-fold mixing fails.  After translating one time
to zero and passing to a subsequence, there are fixed bounded centered
functions `f_0,...,f_d`, `d=r-1`, and integer rows

```text
n_0(m)=0,
min_(0<=i<j<=d) |n_i(m)-n_j(m)| -> infinity,           (1.1)

int f_0 product_(i=1)^d U^(n_i(m)) f_i dmu -> rho !=0. (1.2)
```

The centering uses minimality of `r`: every proper term in the expansion
mixes.  For `r=3`, twofold mixing alone supplies this.  For `r>3`, it is
the least-failed-order induction hypothesis, not a new consequence of
twofold mixing.

The only kind of linearization that would immediately finish the argument
is the following.  One would construct a probability automorphism `S`
whose twofold mixing follows from twofold mixing of `T`, fixed bounded
centered `F,G`, and `k_m -> infinity` such that

```text
limsup_m |<F,U_S^(k_m)G>| > 0.                         (1.3)
```

Then (1.3) contradicts mixing of `S`.  A family `G_m`, a particle number
`N_m`, a Poisson intensity `t_m`, a standard-form vector depending on the
row, or a different direct-sum sector for every `m` does not have the
quantifiers in (1.3).  This report uses (1.3) as the audit target.

### 1.1 The genuine graph cluster

Define the off-diagonal graph joinings

```text
lambda_m = (id,T^(n_1(m)),...,T^(n_d(m)))_* mu.        (1.4)
```

In the usual joining topology, pass to a cluster `lambda`.  Each
`lambda_m`, hence `lambda`, is invariant under the simultaneous diagonal
action `T^r`.  Minimality and (1.1) give

```text
(lambda)_J = mu^J                         for every proper J subset [r],
lambda != pi := mu^r.                                    (1.5)
```

The last assertion follows from (1.2).  Notice what is and is not retained:
`lambda` is an invariant, proper-product joining, and it is a limit of
graphs of powers of the **same** `T`.  The first two properties alone are
far weaker than the third; Sections 7.1 and 7.2 give mixing parity and
quasigroup joinings satisfying the first two but not the required graph
origin.

---

## 2. The anchor/remote Markov correspondence

Put `Y=X^d`, `nu=mu^d`, and let `V=U^(tensor d)` be the diagonal Koopman
unitary on `L2(Y,nu)`.  Define

```text
C : L2(X,mu) -> L2(Y,nu),
<Cf,g>_nu = int f(x_0) conjugate(g(y)) dlambda(x_0,y).
                                                               (2.1)
```

Thus `Cf=E_lambda[f(X_0)|Y]`.

### Proposition 2.1 (exact Markov identities)

The map `C` is a contraction, is positivity preserving, and satisfies

```text
C1=1,                    C*1=1,                       (2.2)
C U=V C,                                               (2.3)
C(L2_0(mu)) subset L2_0(nu).                          (2.4)
```

At the commutative von Neumann-algebra level it is a normal unital
positive, hence completely positive, Markov map.  Moreover

```text
lambda=pi  iff  C|_(L2_0(mu))=0.                      (2.5)
```

For any contraction between Hilbert spaces the exact two-by-two positivity
certificate is

```text
[ I   C* ]
[ C   I  ]  >=0.                                      (2.6)
```

Consequently all matrix amplifications of the commutative Markov channel
are positive.  In particular, the failure below is not a missing elementary
Gram inequality.

#### Proof

Conditional expectation gives positivity and the `L2` contraction.
The two marginal identities give (2.2), and diagonal invariance of
`lambda` gives (2.3).  Equations (2.2) imply (2.4).  Rectangles determine a
joining, so (2.5) follows from (2.1).  Finally, (2.6) is equivalent to
`||C||<=1` by the Schur complement, or directly by Cauchy--Schwarz. `□`

The top moment is a fixed coefficient of this *static* correspondence:

```text
rho = <C f_0, conjugate(f_1 tensor ... tensor f_d)>   (2.7)
```

up to the harmless inner-product convention.  Equation (2.7) is not a
two-point coefficient of `U` at an escaping lag.  The distinction between
a fixed joining coefficient and (1.3) is the first essential gap.

There is also a fixed bounded weak shadow, but it has the same limitation.
Put

```text
G_m=product_(i=1)^d U^(n_i(m))f_i,
h(x_0)=E_lambda[product_(i=1)^d f_i(Y_i) | X_0=x_0].   (2.8)
```

Then, along the chosen graph subsequence,

```text
G_m -> h weakly in L2,
||h||_infinity<=product_i||f_i||_infinity,
int h dmu=0,
<f_0,h>=rho.                                          (2.9)
```

This follows directly by testing the graph convergence against a fixed
anchor function.  The function `h` is fixed, but `G_m` is not an escaping
orbit `U^(k_m)h`.  Mixing does imply `<a,U^k h>->0` for fixed centered
`a`; it says nothing that replaces the arbitrary multitime product `G_m`
by such an orbit.  Strong/precompact replacement would be precisely an
additional uniformity theorem.

### Theorem 2.2 (a nonzero defect channel is noncompact)

If `T` is mixing and `C|L2_0(mu)` is nonzero, then that restriction is not
compact.

#### Proof

Let `H=L2_0(mu)`.  Mixing says `U^n h ->0` weakly as `|n|->infinity` for
every `h in H`.  If `C|H` were compact, then

```text
||C U^n h||_2 ->0.                                   (2.10)
```

But (2.3) and unitarity give

```text
||C U^n h||_2=||V^n Ch||_2=||Ch||_2.                 (2.11)
```

Thus `Ch=0` for every `h`, a contradiction. `□`

### Corollary 2.3 (no finite-energy spectral sector)

Let `P=C* C` on `L2_0(mu)`.  Then

```text
0<=P<=I,                  PU=UP.                     (2.12)
```

There is an `epsilon>0` for which the spectral projection

```text
1_[epsilon,1](P)                                     (2.13)
```

has infinite rank.  In particular, no nonzero defect channel can have
`P^alpha` trace class for any `alpha>0`, and `C` cannot be Hilbert--Schmidt,
Schatten, nuclear, or a norm limit of finite-rank channels.

#### Proof

If every projection (2.13) had finite rank, the positive operator `P`
would be compact by spectral truncation; then `C` would be compact because
`|C|=P^(1/2)` is compact.  This contradicts Theorem 2.2.  Trace class of a
positive power also implies compactness of `P`. `□`

This is an obstruction to a tempting argument, not a contradiction.  A
mixing unitary can occur with infinite multiplicity in its tensor powers,
and a noncompact Markov intertwiner between two mixing representations is
perfectly possible.  No eigenvector or compact coefficient follows from
(2.12).

---

## 3. Standard form and the singular graph component

The product action `T^r` is mixing and hence ergodic under `pi=mu^r`.
This makes the invariant Lebesgue decomposition particularly rigid.

### Proposition 3.1 (constant absolutely continuous part)

There is a unique `c in [0,1]` and, when `c<1`, an invariant probability
`eta perpendicular pi` such that

```text
lambda=c pi+(1-c)eta.                                 (3.1)
```

Since `lambda!=pi`, one has `c<1`.  For the centered tuple in (1.2),

```text
int product_i f_i dlambda
  =(1-c) int product_i f_i deta.                      (3.2)
```

#### Proof

Write `lambda=h pi+lambda_s` for the Lebesgue decomposition.  Invariance
and uniqueness of the decomposition make `h` invariant under `T^r`.
Ergodicity makes `h=c` almost everywhere.  Its mass is `c`, and normalizing
the singular part gives (3.1).  Product centering gives (3.2). `□`

### 3.1 What standard form does see

Let `A=L-infinity(X,mu)`.  The GNS Hilbert space `L2(lambda)` carries
commuting normal representations of each coordinate copy of `A`, and the
constant vector gives the joining state.  Thus the correspondence is
normal in every marginal algebra.  Its joint representation need not be
normal for the spatial product

```text
A bar_tensor ... bar_tensor A = L-infinity(X^r,pi).   (3.3)
```

Indeed, the singular summand in (3.1) is not a normal functional on (3.3).
If one instead takes the standard form of the GNS von Neumann completion
generated by `lambda`, the singular vector is present, but the comparison
map from (3.3) has become nonnormal.  Changing standard forms does not make
the singular multiplication spatial.

The support projections distinguish `eta` from `pi`: there is a measurable
full-role set `E` with

```text
eta(E)=1,                  pi(E)=0.                    (3.4)
```

But no such `E` can lie in a proper-role sigma algebra.  For every proper
`J` and every `E in sigma(x_j:j in J)`, (1.5) gives

```text
lambda(E)=pi(E).                                      (3.5)
```

Thus modular supports locate the defect precisely where order descent is
needed; they do not delete a role.

### Proposition 3.2 (exact Renyi replica laws)

For `0<alpha<1`, define the Hellinger--Renyi integral

```text
H_alpha(sigma,tau)
 = int (d sigma/d zeta)^alpha (d tau/d zeta)^(1-alpha) d zeta,
                                                               (3.6)
```

which is independent of the dominating `zeta`.  Then for every integer
`N>=1`,

```text
H_alpha(lambda^(tensor N),pi^(tensor N))=c^(alpha N). (3.7)
```

Put the `N`-fold laws on disjoint sectors with common Poisson weights
`p_t(N)=exp(-t)t^N/N!`.  Then

```text
H_alpha( direct_sum_N p_t(N) lambda^N,
         direct_sum_N p_t(N) pi^N )
   =exp(-t(1-c^alpha)).                               (3.8)
```

For `alpha=1/2`, (3.7) is the standard-form vector overlap `c^(N/2)`.

#### Proof

In (3.1), the density of the absolutely continuous part of `lambda` with
respect to `pi` is the constant `c`; the singular part contributes zero to
(3.6).  In `N` independent copies, the only component absolutely
continuous with respect to `pi^N` is the all-product component, of mass
`c^N`.  This proves (3.7).  Summing `p_t(N)c^(alpha N)` gives (3.8). `□`

Equations (3.7)--(3.8) give arbitrarily strong full-role discrimination as
`N` or `t` grows.  They do not produce (1.3).  A likelihood or support test
is an observable of all anchor and remote roles.  A fixed finite `N` still
contains the same `r` role types, while `N->infinity` or `t->infinity`
changes the sector/test.  A separate fixed-sector role-deletion theorem is
required.

---

## 4. Tensor, symmetric, exterior, and Fock amplification

Integer tensor replication of (2.1) is completely legitimate.  For fixed
`N`,

```text
C_N=C^(tensor N),
C_N U^(tensor N)=(V^(tensor N))C_N,                   (4.1)
(C_N)*C_N=(C*C)^(tensor N).                           (4.2)
```

For pure tensors the chosen coefficient is multiplied, not magnified:

```text
<C_N f^(tensor N),g^(tensor N)>=<Cf,g>^N.             (4.3)
```

Nonlinear likelihood tests can of course distinguish product laws better;
Proposition 3.2 quantifies that.  Equation (4.3) explains why this is not a
linear low-sector amplification.

### Theorem 4.1 (fixed Fock vectors cannot catch a moving WOT channel)

Let `A_m:H->K` be contractions and suppose `A_m->0` in WOT.  Then for every
fixed `N>=1`,

```text
A_m^(tensor N) ->0 in WOT.                            (4.4)
```

The same holds after restriction to symmetric or exterior powers.  On
full or bosonic Fock space,

```text
Gamma(A_m)=direct_sum_(N>=0) A_m^(tensor/symmetric N)
   -> P_vacuum                                         (4.5)
```

in WOT.

#### Proof

For elementary tensors, every matrix coefficient in (4.4) is a product
of `N` matrix coefficients of `A_m`, hence tends to zero.  Contraction and
density extend the result to all fixed vectors.  Symmetric and exterior
powers are invariant compressions.

For (4.5), fix Fock vectors `F=(F_N)` and `G=(G_N)`.  Choose `M` so their
tails beyond `M` have arbitrarily small norm.  The tail coefficient is
uniformly small because every sector map is a contraction.  The finitely
many nonvacuum coefficients up to `M` tend to zero by (4.4); the vacuum
coefficient is unchanged. `□`

For exponential vectors

```text
eps(h)=direct_sum_(N>=0) h^(symmetric N)/sqrt(N!),
```

the exact identity is

```text
<eps(k),Gamma(A)eps(h)>=exp(<k,Ah>),                  (4.6)
```

and therefore

```text
<eps(k)-Omega,Gamma(A_m)(eps(h)-Omega)>
   =exp(<k,A_m h>)-1 ->0.                             (4.7)
```

A fixed Poisson intensity merely replaces `h,k` by fixed scalar multiples.
Letting the intensity depend on `m` changes the observable and is not
(1.3).

### Example 4.2 (synchronized dagger energy survives maximally)

Let `S` be the bilateral shift on `ell2(Z)` and set `A_m=S^m`.  Then

```text
A_m ->0 WOT,               A_m* A_m=I.               (4.8)
```

More literally, take isometries `J_m:H->direct_sum_Z H` into mutually
orthogonal summands.  Again `J_m->0` WOT and `J_m*J_m=I`.  Theorem 4.1
shows that every fixed nonvacuum Fock detector vanishes, whereas the moving
detector `G_m=J_m h` gives

```text
<G_m,J_m h>=||h||^2.                                  (4.9)
```

Thus positivity of the same-index square is compatible with the complete
failure of a fixed detector.  Replacing WOT multiplication by
`lim A_m* A_m=(lim A_m)*(lim A_m)` would assert `I=0` in this example.

### Lemma 4.3 (countable sector tightness)

Let `Hcal=direct_sum_(sigma in Sigma) H_sigma`, with `Sigma` countable, and
let an evolution preserve each sector.  If the part of a proposed row
compiler which realizes row `m` lies outside every fixed finite set of
sectors, then its coefficient between any fixed `F,G in Hcal` tends to
zero.

#### Proof

For a finite `E subset Sigma`, the coefficient carried by `Sigma\E` is at
most

```text
||P_(Sigma\E)F|| ||P_(Sigma\E)G||.                   (4.10)
```

Both tails tend to zero as `E` increases to `Sigma`. `□`

This applies in particular to particle number, species, chaos, and direct
sum replica labels.  For a standard species construction

```text
W=direct_sum_(a in A) U^(c_a),                        (4.11)
```

a fixed `N`-particle species sector evolves at time `k` by

```text
U^(c_(a_1)k) tensor ... tensor U^(c_(a_N)k).          (4.12)
```

Fixed endpoint shifts only change these to `c_(a_i)k+b_i`.  Hence one
recurrent finite sector encodes one affine ray of exponent tuples.  An
arbitrary separated row which changes rays must escape through species
sectors, where Lemma 4.3 kills a fixed `L2`, and therefore every fixed
bounded, detector.  A construction which dynamically rematches species is
not covered by this lemma, but it must separately prove mixing and (1.3);
ordinary second quantization does neither automatically.

---

## 5. Why fractional replica powers are not CP automatically

Let `A` be the stochastic averaging operator on the four-cycle

```text
(Af)(j)=(f(j)+f(j+1))/2.                              (5.1)
```

With normalized counting measure, `A` is a classical unital
trace-preserving CP map.  The positive Markov operator

```text
P=A* A=(1/2)I+(1/4)(S+S*),                            (5.2)
```

has Fourier eigenvalues

```text
1, 1/2, 0, 1/2.                                      (5.3)
```

Its positive Hilbert-space square root is circulant with first row

```text
((1+sqrt(2))/4, 1/4, (1-sqrt(2))/4, 1/4).            (5.4)
```

The opposite-site entry is negative.  Therefore `P^(1/2)` is not even
positivity preserving on functions, let alone a Markov or completely
positive channel.  Integer composition powers of `P` are CP; fractional
spectral powers need not be.  Araki--Masuda, Petz, or commutative Renyi
numbers remain valid scalar quantities, but analytic continuation in the
replica number is not a probabilistic amplification functor without an
additional positivity theorem.  Formula (5.4) disproves such a theorem in
this generality.

---

## 6. The off-diagonal graph multiplication is singular

Let `A=L-infinity(X,mu)` and `alpha(f)=f o T`.  At row `m`, the graph map on
the algebraic tensor product is

```text
q_m(a_1 tensor ... tensor a_d)
   =product_(i=1)^d alpha^(n_i(m))(a_i).               (6.1)
```

Because `A` is commutative, (6.1) is a unital star homomorphism on the
minimal C-star tensor product and hence is CP.  The graph state is

```text
lambda_m(a_0 tensor b)=tau(a_0 q_m(b)).                (6.2)
```

But `q_m` is generally not a normal map from the spatial probability
tensor product `A bar_tensor ... bar_tensor A` to `A`: the graph marginal
is singular with respect to product measure.  The obstruction is already
the ordinary diagonal restriction.

### Lemma 6.1 (exact `L2` blow-up of diagonal multiplication)

Assume `mu` is atomless and let `E_1,...,E_N` be a partition with
`mu(E_j)=1/N`.  Put

```text
z_N=sum_(j=1)^N 1_(E_j) tensor 1_(E_j).               (6.3)
```

Then

```text
||z_N||_(L2(mu^2))=N^(-1/2),
||q_diag(z_N)||_(L2(mu))=1.                           (6.4)
```

Thus diagonal multiplication has no bounded extension from spatial
`L2(mu^2)` to `L2(mu)`.

For (6.1) with two remote roles, replace the two factors in (6.3) by
`alpha^(-n_1(m))1_(E_j)` and `alpha^(-n_2(m))1_(E_j)`.  The input norm is
still `N^(-1/2)` and its image is still `1`.  This witness depends on `m`,
exactly the nonuniformity which qualitative mixing does not control.

#### Proof

The rectangles in (6.3) are disjoint and each has product measure
`N^(-2)`, giving the first equality.  Their diagonal restrictions sum to
one, giving the second.  The shifted statement follows because
automorphisms preserve the partition masses. `□`

In standard-form language, the diagonal state

```text
delta(a tensor b^op)=tau(ab)                          (6.5)
```

is the vector state of the left/right representation on `L2(A)`, normal
in each leg, but singular relative to the spatial product standard form
when `A` is diffuse.  Off-diagonal graph states are shifted versions of
the same correspondence.  Noncommutative notation does not remove (6.4).

There are therefore two incompatible completions:

* before taking the graph limit, `q_m` is multiplicative but singular for
  the spatial product `L2` geometry;
* after taking the limit, the anchor/remote channel `C` is a spatial
  Markov contraction, but the finite graph multiplication and its
  same-index dagger products are no longer WOT-continuous data.

Tensor and Fock functors operate on the second completion.  The persistent
correlation in (1.2) uses the first.  Passing between them is the missing
theorem, not an operator identity.

---

## 7. Conditional replicas do not commute with graph limits

Let `lambda_m(dx,dy)=mu(dx)delta_(F_m(x))(dy)` be a deterministic graph
kernel.  Its `N`-fold relative product over the anchor is

```text
lambda_m^(tensor_X N)
 =mu(dx) product_(j=1)^N delta_(F_m(x))(dy_j).         (7.1)
```

All replicas in (7.1) are identical.  If `lambda_m -> lambda` and
`lambda(dx,dy)=mu(dx)K(x,dy)`, the conditionally iid replica law would be

```text
lambda^(tensor_X N)
 =mu(dx) product_(j=1)^N K(x,dy_j).                   (7.2)
```

There is no general implication `(7.1)->(7.2)`.

### Theorem 7.1 (maximal discontinuity on an all-orders-mixing system)

Let `X={-1,1}^Z` with fair product measure and let `T` be the Bernoulli
shift.  Put

```text
lambda_m=(id,T^m)_*mu.                                (7.3)
```

Then

```text
lambda_m -> mu tensor mu.                             (7.4)
```

But the relative squares over the first coordinate converge to

```text
mu(dx) Delta_mu(dy_1,dy_2),                           (7.5)
```

not to `mu tensor mu tensor mu`.  For every centered unit vector `g`, in
particular for `g(y)=y_0`,

```text
E_(7.5)[g(y_1) conjugate(g(y_2))]=1,
E_(mu^3)[g(y_1) conjugate(g(y_2))]=0.                (7.6)
```

#### Proof

Equation (7.4) is exactly twofold mixing.  For fixed bounded `f,g,h`, the
relative-square integral is

```text
int f(x)g(T^m x)h(T^m x)dmu
  =int f U^m(gh)dmu -> (int f dmu)(int gh dmu),        (7.7)
```

again by twofold mixing.  This is (7.5), and (7.6) follows. `□`

Operatorially, `J_m=U^m` on `L2_0(X)`.  Then

```text
J_m ->0 WOT,                  J_m*J_m=I.              (7.8)
```

The limit independent channel is zero on centered functions, so its dagger
square is zero.  Prelimit relative replication uses the synchronized
products `J_m*J_m=I`; conditional iid replication of the limit uses
`(WOT-lim J_m)*(WOT-lim J_m)=0`.  This is exactly the forbidden
WOT/product interchange.

For an actual off-diagonal graph (1.4), the entire remote tuple is likewise
deterministic given the entire anchor `x`.  Independent Cartesian copies
make the remote tuples independent only by also making the anchors
independent.  Keeping one common anchor makes the prelimit replicas
identical.  Creating (7.2) after the limit is a legitimate abstract joining,
but it has not inherited the synchronized graph origin needed to return to
(1.2).

This remains true if shared-anchor replicas statistically harden a noisy
secret.  The decoder acts on (7.2); one must first prove that the relevant
finite decoder has a same-generator graph realization.  Theorem 7.1 shows
that weak convergence and twofold mixing do not supply it.

---

## 8. Adversarial channel models

### 8.1 Noisy parity

Fix `d>=2`.  Let `Y_1,...,Y_d` be independent fair signs, let `Z` be an
independent sign with `E Z=rho`, and put

```text
X=Z product_(i=1)^d Y_i.                              (8.1)
```

Equivalently, relative to the uniform law on `d+1` signs, the density is

```text
1+rho X product_i Y_i.                                (8.2)
```

Every proper role marginal is product, while

```text
E[X product_i Y_i]=rho.                               (8.3)
```

The anchor/remote channel satisfies

```text
C1=1,             C(X)=rho product_i Y_i,
C*C(X)=rho^2 X.                                       (8.4)
```

Thus all CP and Gram constraints allow every `|rho|<=1`.

Make independent copies of (8.1) at every `t in Z`.  Every role is a
Bernoulli shift, every proper collection of role processes is independent,
and the simultaneous shift on the full joining is itself Bernoulli and
mixing.  For a finite Walsh set `F subset Z`,

```text
C chi_F(X)=rho^|F| product_(i=1)^d chi_F(Y_i),
C*C chi_F(X)=rho^(2|F|) chi_F(X).                     (8.5)
```

For every `k>=1`, the eigenvalue `rho^(2k)` has infinite multiplicity.
When `rho!=0`, `C` is noncompact exactly as Theorem 2.2 requires.  When
`|rho|=1`, it is an isometry on the Walsh basis.  Independent tensor
replicas send the displayed coefficient to `rho^N`; shared-anchor nonlinear
decoding can harden it only through the discontinuous operation in Section
7.

This invariant joining is not asserted to be an off-diagonal graph cluster
of one mixing `Z`-automorphism.  If it were along separated rows, it would
be a counterexample to the target problem.  Its purpose is exact: all
origin-free CP, modular, positivity, replica, and diagonal-mixing axioms
listed above permit it.

### 8.2 Quasigroup and nonabelian-group hard secrets

Let `Q` be a finite group, not necessarily abelian.  Choose
`Y_1,...,Y_d` independently and uniformly and set

```text
X=Y_1 Y_2 ... Y_d.                                   (8.6)
```

Every `d` of the `d+1` variables are independent uniform: if one input is
missing it is uniquely recovered from the output and the other inputs.
The channel

```text
(Cf)(y_1,...,y_d)=f(y_1...y_d)                        (8.7)
```

is a unital star homomorphism and an `L2` isometry, so

```text
C*C=I.                                                (8.8)
```

The same construction works for any `d`-ary quasigroup operation.  Taking
coordinatewise products of Bernoulli `Q`-shifts produces a diagonally
mixing invariant joining with all proper process marginals product and a
perfect full-coalition secret.  It passes matrix positivity, every integer
tensor power, standard-form positivity, and synchronized dagger squaring.
Again, the missing axiom is literal separated off-diagonal origin from one
generator.

### 8.3 Moving orthogonal reads inside an ordinary Bernoulli system

Let `h(x)=x_0` in a fair Bernoulli shift.  The vectors `U^n h=x_n` are
orthonormal.  Therefore for every fixed `g`,

```text
<g,U^n h> ->0.                                        (8.9)
```

But the tuple-dependent read `g_n=U^n h` gives

```text
<g_n,U^n h>=1.                                        (8.10)
```

Likewise, for arbitrary distinct times `n_1(m),...,n_d(m)`, the moving
Walsh observable

```text
g_m=product_i x_(n_i(m))                              (8.11)
```

has unit correlation with the same moving product.  The Bernoulli shift is
mixing of all orders.  Hence any proposed proof which permits `g_m`, a
sector label encoding `m`, or a standard-form support vector chosen after
the row will manufacture a false positive even in the safest test system.

For actual fixed cylinder observables, separated Bernoulli graph joinings
are eventually exactly product; approximation extends this to all bounded
observables.  Thus Bernoulli simultaneously verifies the target conclusion
and realizes the maximal graph-replica discontinuity of Theorem 7.1.

---

## 9. Exact frontier

The operator-algebraic data established here stop at the following square:

```text
      multiplicative graph maps q_m  --ordinary limit-->  joining lambda
                 |                                      |
     same-anchor replica / dagger              Markov channel C
                 |                                      |
      synchronized energy survives       fixed Fock sectors are WOT-null.
                                                               (9.1)
```

The top horizontal arrow is legal on every fixed algebraic test.  The left
vertical operation is nonlinear and does not commute with it (Theorem
7.1).  The right vertical operation is spatial and CP, but loses the
singular graph multiplication (Lemma 6.1).  Closing (9.1) by continuity is
false.

A successful continuation must prove, from the one-generator provenance of
the whole family `q_m` and not merely from the cluster `lambda`, at least
one genuinely new statement of the following strength.

1. **Fixed graph sector.**  Produce one finite/countably tight sector and
   fixed bounded endpoints which realize a positive part of (1.2) at
   escaping lags.  Lemma 4.3 forbids an escaping orthogonal-sector choice.

2. **Role-deleting normality.**  Turn a full-role modular support or
   likelihood test into an anchor/one-orbit rectangle while retaining a
   uniform coefficient.  Proper-marginal equality forbids any origin-free
   version.

3. **Synchronized replica continuity with extra provenance.**  Prove a
   continuity theorem special to graphs of powers of one `T` strong enough
   to overcome Theorem 7.1.  Twofold mixing and ordinary weak joining
   convergence are insufficient, even for Bernoulli.

4. **A positive fractional functor with a physical clock.**  Construct an
   actual Markov/CP dilation whose fixed time or fixed sector implements the
   needed fractional power.  Spectral functional calculus alone fails by
   (5.4), and a time/intensity tending with `m` changes the detector.

Any one of these, together with a proof that the resulting extension is
mixing from twofold mixing of `T`, would be substantive progress.  None is
proved here.  In particular, this report does not rename the original
`r`-point coefficient as a tensor coefficient and call it two-point, and it
does not interchange `m->infinity` with replica number, conditional
product, particle tail, or modular support.

## 10. Checker coverage

`verify_r619_noncommutative_replica.py` checks finite exact instances of:

* every proper marginal and the top moment of noisy parity;
* the noisy-parity channel and its `C*C` coefficient;
* quasigroup proper marginals and the isometry identity;
* the factorization `P=A* A` and the negative entry of `P^(1/2)` on the
  four-cycle;
* tensor/Poisson Renyi formulas;
* moving orthogonal dagger energy and fixed-detector decay;
* the Bernoulli/Walsh relative-square discontinuity;
* the exact diagonal-multiplication `L2` blow-up.

The checker is a finite audit of formulas, not a computational proof of a
mixing theorem.
