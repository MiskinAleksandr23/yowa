# R-447 — symmetric-power and Poisson functors for a pure top interaction

**Status:** completed/registered attenuation audit (2026-07-15 UTC).

## 0. Outcome

Let `r=s+1>=3`.  Let `lambda` be a nonproduct `r`-fold off-diagonal
cluster of one probability automorphism `T`, and suppose every proper role
marginal of `lambda` is product.  After the usual bounded homogeneous-sign
lift, one may test a nonzero pure top coefficient with centered unit signs

```text
f_0,...,f_s in {-1,1},
rho=int product_(i=0)^s f_i d lambda !=0.             (0.1)
```

Every proper sign subfamily is iid fair, so its complete one-particle law
is

```text
2^(-r)[1+rho product_(i=0)^s x_i].                   (0.2)
```

The fixed `N` symmetric-power functor is completely legitimate.  Put

```text
X^(symmetric N)=X^N/S_N,
T^(symmetric N)=[T^(tensor N)],                       (0.3)
```

and push `lambda^(tensor N)` to the rolewise symmetric quotients.  The
resulting joining `Lambda_N` is the off-diagonal cluster of the same row
for the genuine `Z`-action `T^(symmetric N)`.  It has product proper role
marginals.  If `T` is mixing at every order below `r`, so is every
`T^(symmetric N)`.  The quotient is a standard probability space.

On one role define the normalized degree-`k` elementary/factorial
statistic

```text
U_(N,k)(f)
 =binom(N,k)^(-1/2)
   sum_(I subset [N], |I|=k) product_(a in I)f(x_a). (0.4)
```

It is a centered unit vector.  The full symmetric-power correlation is
exactly

```text
int product_(i=0)^s U_(N,k)(f_i)d Lambda_N
 =rho^k binom(N,k)^(1-r/2).                           (0.5)
```

For `k=1`, this is the Cartesian coefficient

```text
rho N^(1-r/2).                                        (0.6)
```

Formula (0.5) is not a Gaussian or moment-limit argument.  In the
particle-index expansion, every label used by a nonempty proper set of
roles vanishes; the only surviving configurations use the same `k`-set
in all roles.

There is an exact positive-map interpretation.  On the labelled remote
product, average independently over the `N` particle permutations in
each remote role.  This is the state-preserving conditional expectation
`H_N` onto the rolewise symmetric quotient.  In the rank-one noisy-parity
channel, its degree-`k` identity is

```text
H_N B_(N,k)
 =alpha_(N,k) D_(N,k),
alpha_(N,k)=binom(N,k)^((1-s)/2),                     (0.7)
```

where `B_(N,k)` retains one common `k`-subset and `D_(N,k)` chooses the
`k`-subset independently in every remote role.  The coefficient is the
Hellinger affinity of the diagonal and product laws on the catalogue of
`k`-subsets.  The single-particle cochannel contributes `rho^k`, so the
retained normalized physical signal is

```text
c_(N,k)=rho^k binom(N,k)^(-(r-2)/2).                  (0.8)
```

This gives a sharp soft/hard dichotomy.

```text
|rho|<1  ==>  max_(1<=k<=N)|c_(N,k)| ->0;            (0.9)

|rho|=1  ==>  c_(N,N)=rho^N.                         (0.10)
```

Thus no factorial degree, even one moving with `N`, gives a coefficient
bounded below for a fixed soft top interaction.  The only escape is the
all-particle degree `k=N` of an already deterministic hard parity channel.
There the matching is irrelevant, but the unattenuated relation was
present in one particle before applying the symmetric functor.

Multiplicative and exponential observables do not combine the degrees to
beat (0.9).  Put

```text
G_(N,i)(t)=product_(a=1)^N(1+t f_i(x_a))-1.           (0.11)
```

Then

```text
||G_(N,i)(t)||_2^2=(1+|t|^2)^N-1,                    (0.12)

int product_i G_(N,i)(t_i)d Lambda_N
 =(1+rho product_i t_i)^N-1.                         (0.13)
```

After `L2` normalization, (0.13) is bounded in absolute value by

```text
max_(1<=k<=N)|c_(N,k)|.                               (0.14)
```

The proof is the orthogonal factorial expansion and Holder on its degree
weights.  It is uniform in `N`-dependent parameters `t_i`.  For the sign
model, replacing each affine factor by `exp(i theta_i f_i)` makes every
observable unit-modulus and gives the same degree bound.  Hence the no-go
does not rely on unbounded Gaussian limits or a hidden failure of uniform
integrability.

Finite-intensity Poissonization gives a different, and inadmissible,
picture.  Let `K~Poisson(tau)` and, conditionally on `K`, take `K` iid
`lambda`-particles.  The configuration lift is a genuine off-diagonal
cluster of the Poisson action, and its normalized factorial degree has

```text
m_(tau,k)=E binom(K,k)=tau^k/k!,

int product_i V_(tau,k)(f_i)
 =rho^k m_(tau,k)^(1-r/2).                            (0.15)
```

For the compensated first sums `S_i`,

```text
cum(S_0,...,S_s)=tau rho,
cum(S_0/sqrt(tau),...,S_s/sqrt(tau))
 =rho tau^(1-r/2).                                    (0.16)
```

Factorial cumulants therefore reproduce, rather than remove, the
normalization loss.

More seriously, the common Poisson count is identical in every role.
It is a nonconstant invariant of the Poisson `Z`-action, so that action is
not even ergodic.  Proper role marginals of the lifted joining are not
product: they already share `K`.  Conditioning on `K=N` restores both the
mixing symmetric action and proper role products, but returns exactly to
(0.5).  Giving the roles independent Poisson clocks restores their count
product only by destroying the common atoms carrying `rho`.

Bounded Poisson characters do not repair this.  The logarithm of a
Poisson characteristic/Laplace functional has mixed derivative
`tau rho`, but taking a logarithm, a Boolean Mobius difference, or a
factorial derivative is a signed nonlinear coefficient extraction, not a
positive Markov alignment.  Polynomial Poisson stochastic exponentials
are unbounded in the invariant count.  Clipping them makes the clipping
event a function of `K`; any apparent high-degree persistence is then
localized on invariant rare-count sectors.  Unit-modulus characteristic
functions are bounded but expose the same common-count lower-order
dependence.

The bare symmetric quotient does not furnish a canonical factor map back
to the original `T`; it forgets which particle was the original one.  A
distinguished Palm particle restores a literal `T` factor, but also breaks
the unmarked symmetry and makes the unattenuated original channel
available trivially.  The finite Poisson lift contains the `K=1` copy of
`T` only as a positive-measure invariant component, not as evidence that
the whole lift is mixing.

The conclusion is exact.  Fixed-particle symmetric powers preserve the
one-`T` graph origin and all lower mixing hypotheses, but their positive
matching-forgetting channel attenuates every soft factorial or exponential
signal.  Common-count Poissonization can display an unweighted factorial
cumulant only by introducing an invariant lower-order carrier.  No
positive common-to-independent alignment bounded below is obtained, and
no unrestricted order descent is claimed.

---

## 1. The pure-top input and the homogeneous sign lift

Normalize the separated row by one common time and write

```text
lambda_m=(Id,T^(p_1(m)),...,T^(p_s(m)))_*mu
   ->lambda.                                          (1.1)
```

Assume `T` is mixing at every order below `r` and `lambda` is a least-order
nonproduct cluster.  Then every proper role marginal of `lambda` is the
corresponding product measure.

Choose bounded centered functions whose full correlation is nonzero.  If
one wants literal unit signs, use the standard homogeneous lift: on an
independent Bernoulli auxiliary coordinate, randomize a sign so that its
conditional mean is a fixed nonzero scalar multiple of the chosen bounded
function.  At separated times the auxiliary coordinates are independent.
The resulting extension is still mixing at all previously known orders,
the original `T` is a factor of the extension, and the selected full
correlation is only multiplied by a fixed nonzero scalar.  Thus it is
legitimate to use (0.1).

Because every proper sign marginal is iid fair, Walsh inversion gives
the exact law (0.2).  In particular, for every `J subset [r]`,

```text
E_lambda product_(i in J)f_i
 ={1,    J=empty,
   rho, J=[r],
   0,   otherwise.}                                  (1.2)
```

The factorial calculation below actually needs only bounded centered
unit `L2` functions satisfying (1.2).  The sign form is used for the
unit-modulus exponential audit and for the transparent hard boundary
`|rho|=1`.

Distinguish role zero.  Its cochannel is

```text
Cf=E_lambda(f(X_0)|X_1,...,X_s).                     (1.3)
```

The selected coefficient is

```text
rho=<Cf_0,f_1 tensor ... tensor f_s>.                (1.4)
```

In the pure noisy-parity sign law itself,

```text
Cf_0=rho f_1 tensor ... tensor f_s.                  (1.5)
```

Equation (1.5) will be used when an exact scalar positive-map identity is
claimed.  For an arbitrary `lambda`, the universal assertions are the
correlation formulas; its response can have additional components
orthogonal to the selected rank-one tensor.

---

## 2. Fixed symmetric powers preserve the dynamical provenance

Let

```text
q_N:X^N->X^(symmetric N)=X^N/S_N                     (2.1)
```

be the quotient by coordinate permutations, let

```text
nu_N=(q_N)_*mu^N,
S_N=T^(symmetric N),                                 (2.2)
```

and define

```text
Lambda_N=(q_N,...,q_N)_*lambda^(tensor N).            (2.3)
```

The quotient by a finite group of a standard probability space is
standard.  The diagonal Cartesian action commutes with the group, so
`S_N` is a genuine invertible probability-preserving `Z`-action.

### Proposition 2.1 (proper marginals)

For every proper `J subsetneq[r]`,

```text
(Lambda_N)_J=nu_N^(tensor J).                         (2.4)
```

#### Proof

The `J`-role marginal of `lambda` is `mu^(tensor J)`.  Hence before
quotienting,

```text
(lambda_J)^(tensor N)
 =tensor_(j in J)mu^N                                (2.5)
```

after the harmless rearrangement of particle and role coordinates.
Applying `q_N` separately in every role preserves that product, which is
(2.4).  QED.

### Proposition 2.2 (same-row graph origin)

`Lambda_N` is the off-diagonal cluster of the row `(0,p_1(m),...,p_s(m))`
for `S_N`.

#### Proof

The finite graph joining of `S_N` is the rolewise quotient of

```text
(lambda_m)^(tensor N).                               (2.6)
```

Finite products preserve weak convergence on standard probability
spaces, and pushforward by the fixed quotient map preserves it.  Thus
(2.6) converges to (2.3).  QED.

### Proposition 2.3 (lower-order mixing inheritance)

If `T` is mixing of order `q`, then `S_N` is mixing of order `q`.

#### Proof

First test the `q+1` separated blocks of `T^(tensor N)` on Cartesian
rectangles.  The correlation is a finite product of correlations for `T`,
each of which factors by the assumed order-`q` mixing.  Approximation by
finite linear combinations of rectangles gives the assertion on all
bounded functions.  Mixing of a fixed order passes to factors, hence to
the symmetric quotient.  QED.

Consequently the hypothetical least failed order is inherited by every
fixed symmetric power: lower orders still mix, while Section 3 exhibits a
nonzero order-`r` correlation for every fixed `N`.

### 2.4 Factor direction

There is a factor map

```text
T^(tensor N) -> T^(symmetric N),                     (2.7)
```

not a functorial factor map in the reverse direction.  The quotient has
forgotten every distinguished particle.  For a special transformation an
isomorphic copy of `T` might occur as some unrelated factor, but the
symmetric-power construction does not certify one and no coordinate
projection descends through `q_N`.

If a literal original factor is required, one can adjoin it:

```text
T times T^(symmetric N).                              (2.8)
```

This remains mixing at every inherited order.  It also retains the
original bad joining on the first coordinate, so an unattenuated response
there is tautological and says nothing about the symmetric-power bridge.

---

## 3. Exact degree-one response after forgetting labels

For centered `h in L2(mu)`, define the symmetric additive statistic

```text
A_Nh=N^(-1/2)sum_(a=1)^N h(x_a).                     (3.1)
```

It is invariant under `S_N` and descends to `X^(symmetric N)`.  Expanding
the product of the `r` selected role statistics gives

```text
int product_(i=0)^s A_Nf_i d Lambda_N
 =N^(-r/2)sum_(a_0,...,a_s in [N])
   E product_i f_i(X_(i,a_i)).                        (3.2)
```

Partition the roles according to equal particle labels.  Different
particles are independent.  If the partition has more than one block,
every nonempty block is a proper role set and its centered moment is zero
by (1.2).  Only

```text
a_0=a_1=...=a_s                                      (3.3)
```

survives.  There are `N` such tuples, proving

```text
int product_i A_Nf_i d Lambda_N
 =rho N^(1-r/2).                                     (3.4)
```

### 3.1 The symmetric cochannel is forced to rematch

On the labelled Cartesian remote space use the notation of R-434:

```text
B_Ny=N^(-1/2)sum_(a=1)^N
       y(X_(1,a),...,X_(s,a)),                       (3.5)

D_Ny=N^(-s/2)sum_(a_1,...,a_s in [N])
       y(X_(1,a_1),...,X_(s,a_s)).                   (3.6)
```

The labelled product cochannel satisfies

```text
C^(tensor N)A_Nf=B_NCf.                              (3.7)
```

Let `H_N` average independently over the particle permutations in the
`s` remote roles.  It is the conditional expectation to the separately
symmetric sigma algebra, and R-434's counting identity is

```text
H_NB_Ny=N^((1-s)/2)D_Ny.                             (3.8)
```

The target statistic in (3.7) is already symmetric.  Passing from the
labelled joining to `Lambda_N` conditions the response to the rolewise
symmetric remote algebra.  Therefore the **actual symmetric-power
cochannel** obeys

```text
C_N^(symmetric) A_Nf
 =N^((1-s)/2)D_NCf.                                  (3.9)
```

Thus the Hellinger loss is not merely one optional centralizer average on
the symmetric quotient.  Forgetting the particle labels forces it.

The symmetric functor has consequently turned the common particle label
into a latent matching.  It preserves the off-diagonal graph origin but
does not preserve the labelled response at coefficient one.

---

## 4. All factorial degrees and their exact Hellinger coefficients

For `1<=k<=N`, define `U_(N,k)` by (0.4).  For bounded `f` this is a
bounded function at each fixed `N`, with

```text
||U_(N,k)(f)||_infinity
 <=binom(N,k)^(1/2)||f||_infinity^k.                 (4.1)
```

If `f` is centered and has `L2` norm one, distinct subset monomials are
orthogonal: a label in their symmetric difference occurs only once.
Hence

```text
||U_(N,k)(f)||_2=1.                                  (4.2)
```

### Theorem 4.1 (exact factorial top coefficient)

Under (1.2),

```text
int product_(i=0)^s U_(N,k)(f_i)d Lambda_N
 =rho^k binom(N,k)^(1-r/2).                          (4.3)
```

#### Proof

Expand over `r` subsets `I_0,...,I_s`, each of size `k`.  For a particle
label `a`, let

```text
J_a={i:a in I_i}.                                    (4.4)
```

Independence between particles makes the expectation the product, over
used labels, of

```text
E_lambda product_(i in J_a)f_i.                     (4.5)
```

By (1.2), (4.5) vanishes unless `J_a=[r]`.  Therefore a term survives iff

```text
I_0=I_1=...=I_s=I.                                   (4.6)
```

There are `binom(N,k)` choices of `I`, and each contributes `rho^k`.
Multiplying by the `r` normalizations proves (4.3).  QED.

The formula is a finite incidence count.  No central limit theorem,
asymptotic moment comparison, or tensor-rank approximation occurs.

### 4.2 Positive matching-forgetting on a pure rank-one channel

Assume now the exact noisy-parity response (1.5).  On the labelled remote
space put

```text
B_(N,k)
 =binom(N,k)^(-1/2)
   sum_(|I|=k) product_(a in I)product_(j=1)^s f_j(X_(j,a)), (4.7)

D_(N,k)=product_(j=1)^s U_(N,k)(f_j).                (4.8)
```

Both are unit vectors under the remote product marginal.  For one fixed
common subset `I`, independent uniform role permutations send it to a
uniform tuple `(I_1,...,I_s)` of `k`-subsets.  Summing gives

```text
H_NB_(N,k)
 =binom(N,k)^((1-s)/2)D_(N,k).                       (4.9)
```

The labelled cochannel sends

```text
C^(tensor N)U_(N,k)(f_0)=rho^k B_(N,k).              (4.10)
```

Consequently the symmetric quotient cochannel has the exact diagonal
action

```text
C_N^(symmetric)U_(N,k)(f_0)
 =c_(N,k)D_(N,k),                                    (4.11)

c_(N,k)=rho^k binom(N,k)^((1-s)/2).                  (4.12)
```

The geometric factor in (4.9) is

```text
sum_(I_1,...,I_s)
 sqrt[binom(N,k)^(-1)1_(I_1=...=I_s)
      binom(N,k)^(-s)]
 =binom(N,k)^((1-s)/2),                              (4.13)
```

the Hellinger affinity of the diagonal and product subset laws.

The families

```text
(U_(N,k)(f_0))_(k=1)^N,
(D_(N,k))_(k=1)^N                                   (4.14)
```

are orthonormal.  Hence (4.11) diagonalizes the symmetric cochannel on
this entire factorial cyclic sector.  Any positive scalar alignment
obtained merely by mixing these degrees has norm at most

```text
max_(1<=k<=N)|c_(N,k)|.                              (4.15)
```

### Theorem 4.2 (soft all-degree attenuation)

If `|rho|<1`, then

```text
max_(1<=k<=N)
 |rho|^k binom(N,k)^(-(r-2)/2) ->0.                  (4.16)
```

#### Proof

Put `a=(r-2)/2>0`.  If `1<=k<=sqrt(N)`, then for all large `N`,

```text
binom(N,k)
 >=[(N-k+1)/k]^k
 >=(sqrt(N)/2)^k.                                    (4.17)
```

Therefore

```text
|c_(N,k)|
 <=[|rho|(2/sqrt(N))^a]^k
 <=(2/sqrt(N))^a                                    (4.18)
```

for large `N`.  If `k>sqrt(N)`, simply use

```text
|c_(N,k)|<=|rho|^k<=|rho|^(sqrt(N)).                 (4.19)
```

The maximum of the two displayed bounds tends to zero.  QED.

### 4.3 The hard endpoint

If `|rho|=1`, the pure parity relation is deterministic:

```text
product_(i=0)^s f_i=rho              lambda-a.s.     (4.20)
```

At `k=N`, every role has only one `N`-subset.  Matching is irrelevant and

```text
c_(N,N)=rho^N.                                       (4.21)
```

Thus the symmetric functor preserves an all-particle hard character at
coefficient one.  This is not a soft factorial-cumulant improvement.  It
is the `N`th tensor power of a norm-one one-particle response.  For every
fixed `l>=1`, the near-top degree `k=N-l` still pays

```text
binom(N,l)^(-(r-2)/2),                               (4.22)
```

which tends to zero.  Only the literal all-particle degree escapes.

This does not conflict with R-445's hard-parity calculation for the
first-degree independently rematched statistic `D_Ny`.  Orthogonal
factorial degrees do not mix: the `k=N` survivor has zero projection onto
the `k=1` statistic.  R-445's coefficient for that original rematching
target remains `N^((1-s)/2)` even when `|rho|=1`.

---

## 5. Multiplicative and characteristic observables

The factorial diagonalization controls exponential generating functions
without using Gaussian limits.

For complex `t`, put

```text
G_(N,i)(t)=product_(a=1)^N(1+t f_i(X_(i,a)))-1.      (5.1)
```

It is bounded for every fixed `N`, and its orthogonal expansion is

```text
G_(N,i)(t)
 =sum_(k=1)^N t^k binom(N,k)^(1/2)U_(N,k)(f_i).      (5.2)
```

Therefore

```text
||G_(N,i)(t)||_2^2
 =sum_(k=1)^N binom(N,k)|t|^(2k)
 =(1+|t|^2)^N-1.                                     (5.3)
```

The same particle-label classification as Theorem 4.1 gives

```text
int product_(i=0)^s G_(N,i)(t_i)d Lambda_N
 =sum_(k=1)^N binom(N,k)rho^k product_i t_i^k
 =(1+rho product_i t_i)^N-1.                         (5.4)
```

### Proposition 5.1 (uniform exponential no-go)

Whenever every denominator is nonzero,

```text
absolute value of
 {int product_iG_(N,i)(t_i)d Lambda_N}
 /{product_i||G_(N,i)(t_i)||_2}

 <=max_(1<=k<=N)|c_(N,k)|.                           (5.5)
```

#### Proof

Let

```text
a_(i,k)=binom(N,k)^(1/2)|t_i|^k/||G_(N,i)(t_i)||_2. (5.6)
```

For each `i`, `(a_(i,k))_k` has `ell_2` norm one.  Divide the degree-`k`
term in (5.4) by the denominator in (5.5).  Its absolute value is

```text
|c_(N,k)| product_i a_(i,k).                         (5.7)
```

Generalized Holder with `r` equal exponents gives

```text
sum_k product_i a_(i,k)
 <=product_i ||a_i||_(ell_r)
 <=product_i ||a_i||_(ell_2)=1,                      (5.8)
```

because `r>=2`.  Summing (5.7) proves (5.5).  QED.

Thus (4.16) controls every choice of parameters, even `t_i=t_i(N)`.
Mixing many factorial degrees cannot hide a nonattenuating soft component.

### 5.2 Uniformly bounded characteristic reads

For the sign model,

```text
exp(i theta f)=cos(theta)+i sin(theta)f.              (5.9)
```

Hence the unit-modulus statistic

```text
W_(N,i)(theta)=product_(a=1)^N exp(i theta f_i(X_(i,a))) (5.10)
```

has the same factorial expansion as (5.2), with coefficients

```text
cos(theta)^(N-k)[i sin(theta)]^k.                    (5.11)
```

After subtracting its mean `cos(theta)^N`, its degree weights again have
`ell_2` norm equal to its `L2` norm.  Proposition 5.1 therefore applies
verbatim:

```text
normalized full top interaction of the centered W_(N,i)
 <=max_k|c_(N,k)|.                                   (5.12)
```

This supplies a uniformly `L_infinity`-bounded audit.  In the soft case,
even arbitrary moving characteristic parameters cannot retain a normalized
top interaction.

### 5.3 Positive-map interpretation

In the pure rank-one channel, (4.11) says that the actual symmetric
cochannel is diagonal on the factorial basis with singular values
`c_(N,k)`.  Applying it to (5.2) produces an orthogonal sum of independent-
role equal-degree statistics.  Therefore its norm on the whole centered
multiplicative cyclic subspace is exactly

```text
max_k|c_(N,k)|.                                       (5.13)
```

This is an exact positive common-to-independent no-go, not merely a small
correlation estimate.  For an arbitrary joining the selected rank-one
matrix coefficients still obey (4.3), while extra response components may
remain.  No claim is made that a general infinite-rank cochannel is
diagonal in this one cyclic basis.

R-436 rules out a nonattenuating exact positive alignment for the full
first-particle response by all fixed even moments.  The present statement
is distinct: it computes every factorial degree at finite `N` and shows
that nonlinear multiplicative mixtures do not evade attenuation on the
rank-one pure-top sector.

---

## 6. One fixed mixing system containing all symmetric powers

If a single ambient system is desired, put

```text
S_infinity=product_(N=1)^infinity T^(symmetric N).    (6.1)
```

Countable products of standard probability spaces are standard.  If `T`
is mixing of a fixed order `q`, then `S_infinity` is mixing of order `q`:
verify it on cylinder functions, where only finitely many factors occur,
and then approximate arbitrary bounded functions.

The countable product joining

```text
Lambda_infinity=product_(N=1)^infinity Lambda_N      (6.2)
```

is the off-diagonal cluster of the same row on cylinders and hence on the
whole product.  Every statistic above may be placed in its corresponding
`N` factor.  This makes the `N->infinity` attenuation a moving-observable
statement inside one fixed standard mixing action.

The bare product (6.1) still supplies no functorial factor map onto `T`.
One may include a separate `T` coordinate if that factor is required, but
then the original defect remains available independently of the symmetric
statistics.  It cannot be credited to a factorial or Poisson alignment.

---

## 7. The finite Poisson configuration lift

Fix `tau>0`.  The finite Poisson configuration space is

```text
Gamma_tau(X)=disjoint_union_(N>=0)X^(symmetric N),
nu_tau(N)=e^(-tau)tau^N/N!.                          (7.1)
```

It is a countable disjoint union of standard spaces and hence standard.
The Poisson action is

```text
Gamma_tau(T)|{K=N}=T^(symmetric N).                  (7.2)
```

The total particle number `K` is invariant.  Since its Poisson law is
nondegenerate,

```text
Gamma_tau(T) is not ergodic and therefore not mixing. (7.3)
```

This is true even when `T` is Bernoulli.

### 7.1 The natural Poisson joining

Let `K~Poisson(tau)` and, conditionally on `K`, take iid particles

```text
(X_(0,a),...,X_(s,a))_(a=1)^K
```

with law `lambda`.  Forget labels separately in every role and call the
resulting joining `Lambda_tau^P`.

At the finite graph stage the same construction uses `lambda_m`.  The
Poisson law depends continuously on a finite intensity measure through
its Laplace functional, so

```text
Poisson(tau lambda_m)->Poisson(tau lambda).           (7.4)
```

Thus `Lambda_tau^P` is the genuine off-diagonal cluster of the same row
for `Gamma_tau(T)`.

However, every role sees exactly the same count:

```text
K_0=K_1=...=K_s             Lambda_tau^P-a.s.        (7.5)
```

Therefore even a two-role marginal is not the product
`nu_tau tensor nu_tau`.  The natural Poisson functor has not preserved
the proper-product hypothesis.  Zero covariance of selected centered
spatial sums does not remove the complete count dependence.

Conditioning on `{K=N}` gives precisely `Lambda_N`, which is proper-wise
product and whose action is mixing at all inherited orders.  Hence the
only admissible fixed-count repair returns to Sections 2--5.

Giving each role an independent Poisson count makes their configuration
marginals product, but there is then no common catalogue of particles on
which to place iid `lambda`-jumps.  A nonnegative common-jump component
would again create positive common count mass in every pair.  This is the
finite-count version of the marking obstruction in R-414.

### 7.2 Relative mixing is not new

On every sector `K=N`, lower-order mixing is inherited from `T`.  Relative
mixing over `sigma(K)` is therefore obtained sector by sector.  Conversely,
the positive-probability sector `{K=1}` is literally `(X,mu,T)`.  Relative
order-`r` mixing of the Poisson lift would imply order-`r` mixing of `T` on
that sector.  Thus relative mixing of the Poisson lift is equivalent to
the original theorem, as recorded in R-414; it is not an independent
amplification.

---

## 8. Poisson factorial degrees and cumulants

Retain the common-count joining of Section 7 only to compute its exact
coefficients.  These coefficients do not form an admissible least-order
joining because of (7.5).

For one role define

```text
W_(tau,k)(f)
 =sum_(I subset [K], |I|=k) product_(a in I)f(X_a),  (8.1)

m_(tau,k)=E binom(K,k)=tau^k/k!.                     (8.2)
```

The same symmetric-difference argument as at fixed `N` gives

```text
||W_(tau,k)(f)||_2^2=m_(tau,k).                      (8.3)
```

Put `V_(tau,k)=m_(tau,k)^(-1/2)W_(tau,k)`.  Expanding
over the random common particle labels gives

```text
int product_(i=0)^s V_(tau,k)(f_i)d Lambda_tau^P
 =rho^k m_(tau,k)^(1-r/2).                           (8.4)
```

For every fixed `k`, (8.4) tends to zero as `tau->infinity` at the exact
rate

```text
rho^k (tau^k/k!)^(-(r-2)/2).                         (8.5)
```

Choosing `k` in a far Poisson tail can make the normalization in (8.4)
large.  That is not a positive alignment improvement: the variable is
then supported on the rare invariant event `{K>=k}`, the role marginals
are not product, and its `L_infinity` norm is unbounded.

### 8.1 First-chaos factorial cumulant

Let

```text
S_i=sum_(a=1)^K f_i(X_(i,a)).                         (8.6)
```

The compound-Poisson cumulant-generating function is

```text
log E exp(sum_i t_iS_i)
 =tau[E_lambda exp(sum_i t_if_i)-1].                 (8.7)
```

Taking one derivative in every role at zero gives

```text
cum(S_0,...,S_s)=tau rho.                            (8.8)
```

Since `Var(S_i)=tau`, standardizing every role gives

```text
cum(S_0/sqrt(tau),...,S_s/sqrt(tau))
 =rho tau^(1-r/2).                                   (8.9)
```

This is exactly the degree-one symmetric coefficient with `N` replaced
by its Poisson mean.  The logarithm has removed disconnected particle
partitions, but it has not changed the `L2` normalization of the connected
jump.

Factorial cumulants are coefficients of the nonlinear logarithm in
(8.7).  Neither a logarithm nor differentiation is a positive unital map
between probability algebras.  Dividing (8.8) by a small intensity or a
small characteristic parameter is coefficient extraction, not a Markov
common-to-independent alignment.

### 8.2 Exact Poisson stochastic exponential

For bounded centered unit `f_i`, define formally

```text
Z_i(t_i)=product_(a=1)^K[1+t_if_i(X_(i,a))].          (8.10)
```

The Poisson exponential formula and (1.2) give

```text
E product_i Z_i(t_i)
 =exp(tau rho product_i t_i),                         (8.11)

EZ_i(t_i)=1,
E|Z_i(t_i)|^2=exp(tau|t_i|^2).                       (8.12)
```

Every proper subfamily moment in (8.11) is one, so

```text
E product_i[Z_i(t_i)-1]
 =exp(tau rho product_i t_i)-1.                      (8.13)
```

The series behind (8.13) is precisely the Poisson factorial expansion
with weights `m_(tau,k)`.  Thus exponential observables package the same
degrees; they do not manufacture a new positive coefficient.

Unless the affine factors have modulus at most one, `Z_i(t_i)` is
unbounded because `K` is unbounded.  Even with bounded single-particle
`f_i`, it need not belong to `L_infinity` of the configuration space.
Clipping at height `M`, or multiplying by `1_(K<=M)`, destroys the exact
logarithmic formula.  The latter truncation also makes the invariant count
carrier explicit.

There are bounded alternatives:

* unit-modulus characteristics `exp(i theta S_i)`;
* normalized void indicators and negative stochastic exponentials.

Their joint Laplace functions still have the common-count exponent (8.7).
For a proper subset of roles it is generally

```text
exp{tau[product_j phi_j(theta_j)-1]},                (8.14)
```

not the product of the marginal characteristic functions.  Formula
(8.14) exposes the lower-order dependence caused by `K`.  Boolean Mobius
differences of logarithms can isolate `tau rho`, as in R-414, but those
signed operations are not positive alignments.

---

## 9. Particle number, bounded truncation, and factor audits

### 9.1 Conserved number is the apparent norm-one sector

The full Poisson cochannel has a norm-one centered invariant subspace:
every centered function of `K` is copied identically to all roles.  Any
operator-norm statement made before deleting this subspace is therefore
about particle number, not about the spatial top interaction.

One may also concentrate a spatial observable on `{K=1}`.  On that event
the joining is the original `lambda`, so its coefficient is unattenuated.
But `{K=1}` is invariant and has probability `tau e^(-tau)`.  As
`tau->infinity`, `L2` normalization of an observable supported there
requires an amplitude of order `e^(tau/2)/sqrt(tau)`, incompatible with a
uniform bounded-observable argument.

### 9.2 Conditioning and clipping

Conditioning on `K=N` gives a standard mixing system and bounded
factorial statistics, but exactly recovers `c_(N,k)`.  Truncating to
`K<=M` gives a finite direct sum of such sectors.  Every sector coefficient
is known, while the truncation event remains invariant.  Letting `M` move
with `tau` gives no uniform mixing statement because the observable and
its invariant support both move.

Clipping an unbounded stochastic integral at level `L` is allowed for a
positive-map test, but factorial cumulants do not commute with clipping.
Passing `L->infinity` would require uniform integrability of the full
`r`-fold product; the rare-sector normalizations which appear to beat
attenuation are designed precisely to violate such uniformity.

### 9.3 Is `T` a factor?

The sector `{K=1}` is an invariant component isomorphic to `T`.  This does
not provide a natural factor map from the whole Poisson action to `T`.
Selecting one particle equivariantly from an unlabeled configuration is
not part of the Poisson functor, and the empty sector already prevents a
literal selection everywhere.

A Palm or pointed configuration space distinguishes one particle.  Its
action has a literal `T` factor, but the remaining Poisson particle number
is still invariant.  If one instead fixes the total number and points one
particle, the action is a finite factor of `T^(tensor N)` and is mixing at
the inherited orders; the distinguished particle then carries the
original response directly.  That is a marked Cartesian construction,
not a common-to-independent consequence of unmarked symmetrization.

### 9.4 Infinite-intensity escape

One can obtain mixing Poisson suspensions from suitable infinite-measure
or dissipative base actions, for example by adding a translating marker
coordinate.  Such an action is no longer the finite random symmetric power
of `(X,mu,T)`.  The marker translation destroys the conserved finite count,
but it also removes the certified factor map to `T` and inserts a rare-tag
weight in any fixed local read.  R-414 audits that de-Poissonization
boundary.  It does not provide an unweighted positive alignment here.

---

## 10. Quantifier and provenance audit

1. **Fixed `N` first.**  Every symmetric quotient and every factorial
   statistic is formed at a fixed finite `N`.  Its off-diagonal cluster is
   an ordinary weak limit of the same row.  Only afterwards is `N` allowed
   to tend to infinity.
2. **All degrees at once.**  Theorem 4.2 takes the maximum over every
   `1<=k<=N`; it does not fix `k` before taking `N->infinity`.  Thus a
   moving factorial order cannot evade the soft conclusion.
3. **No Gaussian repetition.**  The proofs are exact particle-incidence
   counts, Hellinger affinities, and orthogonal Hoeffding expansions.
   Neither a central limit theorem nor high Gaussian moments are used.
4. **Positive map identified.**  `H_N` is the actual state-preserving
   conditional expectation induced by forgetting labels.  The attenuation
   in (4.9) is therefore a physical positive alignment, not only an inner
   product.
5. **General versus rank one.**  Formula (4.3) holds for every selected
   pure top coefficient.  Exact diagonal cochannel formulas (4.10)--(4.15)
   use the pure rank-one noisy-parity channel (1.5).  No diagonalization of
   an arbitrary infinite-rank response is asserted.
6. **Hard endpoint.**  Coefficient one at `k=N` is retained only when the
   one-particle sign response is already deterministic.  It is not called
   a soft amplification.
7. **Boundedness.**  Fixed-`N` factorial and affine multiplicative
   statistics are bounded.  Unit-modulus sign characteristics give a
   uniform bounded audit.  Poisson factorial integrals and affine
   stochastic exponentials are explicitly treated as unbounded unless
   clipped.
8. **Particle number.**  No ordinary mixing statement is made for the
   finite Poisson action.  Its count algebra is nonconstant and invariant,
   and the natural lifted joining fails proper-product marginals there.
9. **Standardness.**  Finite symmetric quotients, countable products of
   them, and finite-intensity configuration spaces are all standard
   probability spaces.
10. **Factor direction.**  The bare symmetric and Poisson functors do not
    certify `T` as a factor.  Pointing or adjoining `T` restores a factor
    only by adding a distinguished channel outside the unmarked functor.
11. **Signed times.**  All constructions commute with inverse powers.
    Only pairwise escape of the original row is used, so negative and
    interlaced times cause no change.
12. **Poisson scope.**  The common-count formulas are exact genuine graph
    clusters, but their action and lower marginals fail the hypotheses.
    They are not advertised as counterexamples to multiple mixing.

---

## 11. Exact frontier

The symmetric-power functor produces a valid family of new hypothetical
least-order counterrows:

```text
one proper-product graph cluster lambda
 -> fixed-N proper-product graph cluster Lambda_N
 -> exact factorial coefficient
    rho^k binom(N,k)^(-(r-2)/2).                      (11.1)
```

For a soft pure-top sign interaction, the right side tends to zero
uniformly over all factorial degrees.  Multiplicative and characteristic
observables are orthogonal mixtures of those degrees and satisfy the same
uniform bound.  The actual quotient conditional expectation realizes the
corresponding Hellinger attenuation positively.

The only fixed-`N` exception is the all-particle tensor power of an already
hard response.  The only Poisson exceptions are functions supported on
conserved particle-number sectors or unbounded rare-sector normalizations.
Neither is a new soft common-to-independent bridge.

Accordingly, factorial cumulants remove disconnected particle partitions
but do not remove the normalization cost of one connected `r`-jump.
Poisson exponentiation packages the same coefficients and introduces a
nonmixing count carrier.  A successful functor would have to preserve
proper role products and lower-order mixing while randomizing particle
number, retain the same-row graph origin, and avoid both the binomial
Hellinger loss and a distinguished hard particle.  The ordinary symmetric
and Poisson functors do not meet those requirements.

No unrestricted order descent is claimed.
