# R-303 — Rare-marker Poisson stationarization of the conditional replica square

## 0. Outcome

Let `r=s+1` be a least failed order and let the R-272 conditional-replica
construction provide bounded role blocks

```text
F_(i,k)(x)
 =G(T^(p_i(a_k))x)G(T^(p_i(b_k))x),       1<=i<=s,    (0.1)
```

such that

```text
c_k=int product_(i=1)^s F_(i,k)dmu -> ||q||_2^2>0.    (0.2)
```

This note gives an exact fixed-system stationarization of (0.2) when
`s>=3`.  Put a tag of intensity `w_k` at stage `k`, multiply each of the
`s` role kernels there by `w_k^(-1/s)`, and put the roles at marker levels

```text
tau_i(k)=(i-1)L_k,                                    (0.3)
```

where `L_k` are distinct and tend to infinity.  On the Poisson suspension
of the bilateral marker shift there are fixed centered observables

```text
Z_i=I_1(h_i) in L1 cap L2
```

for which

```text
E product_(i=1)^s Z_i o S^(tau_i(k)) -> ||q||_2^2.    (0.4)
```

The suspension is a Bernoulli shift and is therefore mixing of every
order.  There is no contradiction: the `Z_i` are unbounded and, in the
replica application, do not belong to `L^s`.  The signal is supported on
an event of probability `O(w_k)` and has height `w_k^(-1)` after taking
the `s`-fold product.  Every fixed bounded truncation, bounded Poisson
exponential, or event detector loses this signal.

There is a sharp arity threshold.  For `s=2`, a uniform contribution from
infinitely many disjoint marker cells forces a non-summable `L2` cost by
Cauchy--Schwarz.  Equivalently, twofold mixing already makes every fixed
`L2` covariance tend to zero.  Thus Poisson/Fock packaging does not evade
the two-block obstruction.

The construction is stronger than a moving-observable packaging: `S` and
all the `Z_i` are fixed, their kernels have finite-measure support, all
auxiliary time differences diverge, and the ordinary mixed moment in
(0.4), not merely a formal cumulant, exists.  Its precise failure is
uniform integrability.  Consequently R-303 does not give a set-level
order-`s` contradiction and does not prove multiple mixing.

All marker shifts are bilateral.  The physical times inside (0.1) may
have either sign.

---

## 1. Abstract triangular input

It is useful to separate the Poisson statement from its source in the
conditional square.

Let `(M,A,nu)` be a standard probability space.  Fix `s>=3`, and suppose
that

```text
F_(i,k) in L_infinity(nu),     1<=i<=s, k>=1,          (1.1)
sup_(i,k)||F_(i,k)||_infinity <=K,                     (1.2)
```

and

```text
c_k=int_M product_(i=1)^s F_(i,k)dnu ->c.             (1.3)
```

No stationarity or relation between different rows `k` is assumed.
Choose

```text
0<w_k<=1,       sum_k w_k<infinity,
sum_k w_k^(1-2/s)<infinity.                           (1.4)
```

For example, `w_k=2^(-k)` works.  Let `L_k` be pairwise distinct positive
integers with `L_k->infinity`, and define (0.3).

The elementary identity responsible for tag isolation is

```text
tau_i(k)-tau_i(m)=tau_j(k)-tau_j(m), i!=j
       iff (i-j)(L_k-L_m)=0
       iff k=m.                                       (1.5)
```

Thus any two distinct roles identify the stage.  This hereditary
two-role uniqueness is what removes nuisance contributions to all proper
cumulants.

---

## 2. The zero-type base and its Poisson suspension

Put

```text
D=disjoint_union_(k>=1) ({k} times M),
lambda=sum_(k>=1) w_k(delta_k times nu),
Y=D times Z,
Lambda=lambda times counting.                        (2.1)
```

Define the invertible measure-preserving transformation

```text
R(d,l)=(d,l+1).                                       (2.2)
```

It is dissipative and zero type.  Indeed, if `A,B subset Y` have finite
measure, approximate both in measure by sets supported on finitely many
levels.  Their translates are eventually disjoint, and hence

```text
Lambda(A intersect R^(-n)B)->0 as |n|->infinity.      (2.3)
```

Let `(Omega,P,S)` be the Poisson suspension of `(Y,Lambda,R)`: a point of
`Omega` is a Poisson random measure `N` of intensity `Lambda`, and `S`
pushes the configuration forward by `R`.

### Lemma 2.1 (the suspension is Bernoulli)

`S` is mixing of every finite order.

#### Proof

The intensity of one level is finite:

```text
lambda(D)=sum_k w_k<infinity.                         (2.4)
```

The restrictions `N|_(D times {l})`, `l in Z`, are independent and have
one common Poisson law.  Under this identification, `S` is the bilateral
Bernoulli shift of the sequence of level configurations.  Cylinder
events whose translated coordinate windows are pairwise disjoint are
exactly independent.  Approximation of arbitrary events in symmetric
difference by cylinder events proves mixing of every order for arbitrary
pairwise-separated integer tuples.  QED.

This proof also shows that no property of the physical transformation
encoded in the marks is being smuggled into the mixing assertion.

---

## 3. Fixed first-chaos kernels

For `1<=i<=s`, define the fixed kernel

```text
h_i(k,x,l)
 =w_k^(-1/s) F_(i,k)(x) 1_{l=tau_i(k)}.               (3.1)
```

Its support has finite measure `sum_k w_k`.  Moreover,

```text
||h_i||_1
 <=K sum_k w_k^(1-1/s)<infinity,                     (3.2)

||h_i||_2^2
 <=K^2 sum_k w_k^(1-2/s)<infinity.                   (3.3)
```

Let

```text
Z_i=I_1(h_i)=int_Y h_i d(N-Lambda).                   (3.4)
```

Then `Z_i` is a fixed centered `L1 cap L2` observable on the probability
system `(Omega,P,S)`.

With the convention in (2.2),

```text
Z_i o S^n=I_1(h_i o R^n).                             (3.5)
```

At the auxiliary row `tau_1(m),...,tau_s(m)`, the part of the shifted
kernel belonging to tag `k` is supported on level

```text
l=tau_i(k)-tau_i(m).                                  (3.6)
```

By (1.5), shifted kernels belonging to two distinct roles have common
support only on

```text
C_m={m} times M times {0}.                            (3.7)
```

On `C_m` the `i`-th kernel equals

```text
w_m^(-1/s)F_(i,m).                                   (3.8)
```

---

## 4. Exact cumulants and ordinary moments

For compensated Poisson integrals, whenever the displayed product is
integrable,

```text
cum(I_1(f_1),...,I_1(f_q))=int_Y product_(j=1)^q f_j dLambda,
q>=2.                                                 (4.1)
```

In the present construction integrability at the selected rows follows
directly from (3.7)--(3.8).

### Theorem 4.1 (rare-marker stationarization)

For every `I subset {1,...,s}` with `q=|I|>=2`, one has

```text
cum((Z_i o S^(tau_i(m)))_(i in I))
 =w_m^(1-q/s) int_M product_(i in I)F_(i,m)dnu.       (4.2)
```

In particular, the full `s`-cumulant is exactly `c_m`.

Every selected mixed moment is absolutely integrable.  If `q<s`, then

```text
E product_(i in I) Z_i o S^(tau_i(m))
 =O_(s,K)(w_m^(1-q/s))->0.                            (4.3)
```

For the full role set,

```text
E product_(i=1)^s Z_i o S^(tau_i(m))
 =c_m+O_(s,K)(w_m)->c.                                (4.4)
```

#### Proof

Formula (4.2) follows from (4.1), tag isolation (1.5), and (3.8):

```text
int_(C_m) product_(i in I)w_m^(-1/s)F_(i,m)dLambda
 =w_m^(1-q/s)int_M product_(i in I)F_(i,m)dnu.
```

For completeness, ordinary moments require a small integrability check.
Write

```text
Z_i o S^(tau_i(m))=A_(i,m)+B_(i,m),                  (4.5)
```

where `A_(i,m)` is the compensated integral over `C_m`.  The supports of
the `B_(i,m)` are pairwise disjoint as `i` varies, and are disjoint from
`C_m`.  Hence the `B_(i,m)` are mutually independent, independent of the
vector `(A_(i,m))_i`, centered, and in `L2`.  Each `A_(i,m)` is a bounded
integrand over a finite-intensity cell and has moments of every order.
Expansion of (4.5) therefore proves absolute integrability, and every term
containing a `B_(i,m)` has expectation zero.  Thus the mixed moment is the
moment of the common-cell vector alone.

The moment--cumulant formula now gives, for a role set `I`,

```text
E product_(i in I)A_(i,m)
 =sum_pi product_(B in pi)
     [w_m^(1-|B|/s) int_M product_(i in B)F_(i,m)dnu], (4.6)
```

where the sum is over partitions `pi` of `I` having no singleton block.
For `q<s`, a partition with `b` blocks contributes at most

```text
K^q w_m^(b-q/s)<=K^q w_m^(1-q/s),                    (4.7)
```

which proves (4.3).  For `q=s`, the one-block partition is exactly `c_m`.
Every other allowed partition has at least two blocks and contributes at
most `K^s w_m^(b-1)<=K^s w_m`.  There are at most the `s`-th Bell number
such partitions, proving (4.4).  QED.

The auxiliary times are genuinely separated:

```text
min_(i!=j)|tau_i(m)-tau_j(m)|>=L_m->infinity.         (4.8)
```

Adding one common signed integer to all the times changes no moment, and
the bilateral shift handles negative times without modification.

---

## 5. Application to the R-272 conditional square

At a least failed order `r=s+1`, R-272 gives a cluster disintegration

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),
q(x)=int product_(i=1)^sG(y_i)dkappa_x(y),            (5.1)
```

with bounded centered `G` and `||q||_2>0`.  Its conditional square is

```text
zeta(dy^1,dy^2)
 =int kappa_x(dy^1)kappa_x(dy^2)dmu(x),               (5.2)
```

and

```text
int product_(i=1)^s G(y_i^1)G(y_i^2)dzeta=||q||_2^2. (5.3)
```

The physical replica diagonalization supplies stage pairs `a_k,b_k` for
which all required sites are separated and, with (0.1),

```text
int product_(i=1)^sF_(i,k)dmu ->||q||_2^2.            (5.4)
```

Apply Theorem 4.1 with `M=X`.  For every `s>=3` it produces one fixed
all-orders-mixing Bernoulli system and fixed centered `L1 cap L2`
observables satisfying (0.4).  The arbitrary signed exponent table

```text
(p_i(a_k),p_i(b_k))_(1<=i<=s)                         (5.5)
```

is stored in the `k`-th mark through `F_(i,k)`; no affine rank-one
relation between its two rows is assumed.

This is exactly how the construction bypasses the stationary-clock
obstructions: the stationary mass of tag `k` is allowed to vanish, and an
unbounded amplitude compensates for it.  It is not a positive stationary
sampler of the conditional square.

In the replica application the failure of `L^s` is explicit.  Pairwise
separation gives

```text
int |F_(i,k)|^s dmu
 =int |G|^s o T^(p_i(a_k)) |G|^s o T^(p_i(b_k))dmu
 ->(int |G|^s dmu)^2>0.                               (5.6)
```

Consequently

```text
||h_i||_s^s
 =sum_k int |F_(i,k)|^s dmu=infinity.                 (5.7)
```

The same cancellation `w_k w_k^(-s/s)=1` which retains the full cumulant
forces (5.7).

---

## 6. Why this is not an order-drop contradiction

### Lemma 6.1 (`L^s` is the uniform-integrability threshold)

If a probability transformation is mixing of order `s`, then its
factorization limit extends from bounded functions to fixed functions
`f_1,...,f_s in L^s`.

#### Proof

Approximate each `f_i` in `L^s` by a bounded `g_i`.  Uniformly in all
integer times, the telescoping error is bounded by Holder's inequality:

```text
|int product_i f_i o S^(n_i)-int product_i g_i o S^(n_i)|
 <=sum_i ||f_i-g_i||_s product_(j!=i)max(||f_j||_s,||g_j||_s). (6.1)
```

First take the separated-time limit for the bounded `g_i`, then take the
approximations to zero.  QED.

The kernels in (5.7) lie exactly outside this theorem.  An `L2` bound does
not control an `s`-fold product when `s>=3`.

For a direct view, on the synchronized cell the product height is
`w_m^(-1)` and the cell intensity is `w_m`.  Clipping every factor at one
fixed level `H` leaves a common-cell contribution bounded by

```text
w_m H^s->0.                                           (6.2)
```

The threshold needed to see the original contribution grows like
`w_m^(-1/s)`.  Thus no fixed truncation or fixed level-set event retains a
uniform part of (0.4).

Since Lemma 2.1 already proves that `S` is mixing of all orders for sets,
any purported conversion of (0.4) to fixed bounded observables would
contradict a proved property of this explicit Bernoulli shift.  The lost
uniform integrability is therefore not a technical omission; it is the
complete location of the signal.

---

## 7. The sharp two-block obstruction

The preceding construction requires `s>=3` because

```text
sum_k w_k^(1-2/s)<infinity                            (7.1)
```

is impossible at `s=2`.  The obstruction is not an artifact of symmetric
amplitudes.

### Proposition 7.1 (disjoint-cell `L2` barrier)

Let `C_k` be pairwise disjoint measurable cells.  If `u,v in L2` and

```text
|int_(C_k)uv dLambda|>=delta>0                        (7.2)
```

for infinitely many `k`, then a contradiction follows.

#### Proof

Put `a_k=||u1_(C_k)||_2` and `b_k=||v1_(C_k)||_2`.
Cauchy--Schwarz gives `a_kb_k>=delta`.  On the other hand,

```text
sum_k a_kb_k
 <=(sum_k a_k^2)^(1/2)(sum_k b_k^2)^(1/2)
 <=||u||_2||v||_2<infinity,                           (7.3)
```

which is incompatible with infinitely many terms at least `delta`.  QED.

For two roles the target is a covariance, and there is also a system-free
form of the same conclusion: twofold mixing extends from bounded
observables to all fixed `L2` observables by Cauchy--Schwarz.  Hence no
mixing Poisson suspension can retain a nonzero fixed-`L2` covariance along
escaping lags.

For `s>=3`, Proposition 7.1 is unavailable because an `s`-fold product is
not bounded by the product of `L2` norms.  On tag `k`, each role pays only
`w_k^(1/2-1/s)` in `L2`, while their `s`-fold integral is one.  This is the
precise Hilbert-capacity threshold exploited by Theorem 4.1.

---

## 8. Bounded Poisson observables lose the rare tag

Let `C` be a Poisson cell of intensity `w`.  If bounded observables of
norm at most one have no shared randomness outside `C`, their joint law
differs from the law obtained by deleting the common cell only on the
event `N(C)>0`.  Therefore every joint interaction is bounded in absolute
value by a constant depending only on the number of roles times

```text
P{N(C)>0}=1-e^(-w)<=w.                                (8.1)
```

For the synchronized tag `C_m`, this is `O(w_m)->0`.

The same conclusion is visible from bounded Poisson exponentials.  For a
real integrand `g`,

```text
E exp(i int g dN)=exp(int (e^(ig)-1)dLambda).          (8.2)
```

Every mixed logarithmic interaction of finitely many unit-modulus
exponentials is an integral over their common support.  On `C_m` its
integrand is bounded by a constant depending only on `s`, so its absolute
value is `O(w_m)`.  Exponentiation does not restore the factor
`w_m^(-1)` carried by the unbounded product in (0.4).

Likewise, positive-density reuse cannot coexist with a fixed finite-energy
bounded marker in a mixing clock.  If a sigma-finite base transformation
has Poisson suspension mixing and `A,B` have finite base measure, mixing of
the bounded void events gives

```text
exp[-Lambda(A)-Lambda(B)+Lambda(A intersect R^(-n)B)]
 ->exp[-Lambda(A)-Lambda(B)],                          (8.3)
```

and hence

```text
Lambda(A intersect R^(-n)B)->0.                       (8.4)
```

Thus its base must be zero type.  A recurrent clock which assigns a
uniform positive finite-marker mass to infinitely many escaping target
cells cannot have a mixing Poisson suspension.  Infinite total intensity
does not alter this finite-marker statement; an `L2` first-chaos kernel
still pays its energy on its finite-energy level sets.

---

## 9. Comparison with the earlier stationarization boundaries

The corresponding Gaussian first-chaos package has no analogous
`s`-ary carrier.  All Gaussian cumulants of order at least three are zero,
and every centered joint moment is a sum of Wick pairings.  For fixed
first-chaos kernels on a zero-type base, every covariance belonging to a
pair of separated roles tends to zero, so every Wick term tends to zero.
More generally, each fixed finite Gaussian chaos belongs to every finite
`L^p` by hypercontractivity, and Lemma 6.1 applies.  Thus the retained
quantity in Theorem 4.1 uses the genuinely non-Gaussian higher cumulants
of Poisson noise.  This observation makes no assertion about arbitrary
infinite-chaos `L2` variables outside `L^s`; such variables would in any
case face the same bounded-observable boundary.

- R-065 encoded a general top correlation as an unbounded Poisson
  cumulant and isolated the two-block capacity barrier.  R-303 applies
  the rare-tag mechanism after the R-272 conditional order drop, proves
  hereditary tag isolation for all proper role subsets, and upgrades the
  surviving full cumulant to an ordinary absolutely integrable mixed
  moment of `s` fixed observables.  The new conclusion is still confined
  to the non-`L^s` boundary.
- R-283 showed that fixed stationary endpoint reads put vanishing mass on
  an escaping target displacement.  Here the mass indeed vanishes; it is
  compensated by `w_k^(-1/s)`.  Hence there is no positive stationary
  endpoint event to which R-283 could be applied.
- R-296 classifies persistent finite atoms of stationary integer
  cocycles.  The stage label here is a mark in a dissipative Bernoulli
  layer and has mass `w_k->0`; no persistent finite atom or affine target
  table is asserted.
- R-299 proves that bounded positive root-hull detectors are erased by
  stationary averaging.  Equations (6.2) and (8.1) show exactly the same
  erasure.  The retained quantity in R-303 is an unbounded signed
  first-chaos product, not the bounded root-hull detector.

Thus the Poisson construction exactly answers the fixed-`L2` question but
does not cross the fixed-bounded/set boundary needed for multiple mixing.

---

## 10. Quantifier and circularity audit

1. `S` and the observables `Z_i` are fixed before `m` varies.
2. The tuple `(tau_i(m))` is pairwise separated by (4.8); no arithmetic
   property of the original physical tuple is assumed.
3. Physical negative times are merely entries of the fixed marked
   functions (0.1); auxiliary negative times are allowed by the bilateral
   shift.
4. Equation (4.4) is an ordinary absolutely integrable moment, not a
   Cesaro, density-one, or subsequential formal cumulant statement.
5. Proper selected moments vanish by the explicit power
   `w_m^(1-q/s)`; they are not assumed to vanish from the desired theorem.
6. The only invocation of all-orders mixing concerns the explicit
   Bernoulli shift of Lemma 2.1 and bounded events.
7. No pairwise-independent-joining classification, quantitative mixing
   rate, entropy hypothesis, rank hypothesis, or affine row-shape
   hypothesis is used.
8. The construction is not a proof by contradiction: its fixed
   observables lie outside `L^s`, and Lemma 6.1 explains why this is
   essential.

Status: completed/registered.
