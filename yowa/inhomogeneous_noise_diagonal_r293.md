# R-293 — Inhomogeneous vanishing-noise diagonals and finite-total-information obstruction

## 0. Scope and outcome

Fix a least failed order `r=s+1>=3` and a nonzero binary top response

```text
q(x)=E(product_(i=1)^s G(Y_i) | X=x),
```

where `G` is a fair sign and every proper conditional role marginal is
product.  R-272 recovers `q` from infinitely many noisy graph arms when one
fixed nondegenerate process channel is used throughout the graph hierarchy.
This note asks whether one can put attenuation `alpha_a->0` on the `a`-th
new arm, make the total Fisher/KL/Kakutani information finite, retain the
all-depth channel identities, and force a contradiction by continuity at
complete noise.

There is an exact answer, but it does not close the multiple-mixing problem.

1. A noisy binary proper-product arm contains information about the center
   only through its parity.  If the attenuations in arm `a` are
   `alpha_(a,1),...,alpha_(a,s)`, its parity has conditional mean

   ```text
   b_a q,                    b_a=product_i alpha_(a,i).
   ```

   For a nonconstant center response, recovery from all arms holds if and
   only if

   ```text
   sum_a b_a^2=infinity.                                  (0.1)
   ```

   If the sum is finite, the joint center-output law is equivalent to the
   product of the center law and fair iid output law.  Consequently no
   nonconstant center function is output-measurable.  This is a sharp
   Kakutani theorem, not merely an estimator bound.
2. In particular, finite total one-letter information

   ```text
   sum_(a,i) alpha_(a,i)^2<infinity
   ```

   prevents recovery.  Conversely R-272's fixed-`alpha` bouquet has
   `b_a=alpha^s` and hence infinite total top-response information.  Its
   empirical decoder is on the correct side of (0.1).
3. The recursive channel functor used in R-218 is necessarily homogeneous.
   If every level-`d+1` slab carries a literal copy of the level-`d`
   observed channel, then every cube cell carries the same base channel.
   Assigning a new attenuation to a new axis breaks the observed
   self-joining and the observed R-151 face identity from which posterior
   no-leakage was derived.
4. Time-dependent attenuation does not repair this.  A stationary
   probability environment whose whole two-sided path has finite total
   Hellinger/Fisher strength is identically at complete noise.  This follows
   directly from Poincare recurrence.  More generally, if the product of
   the source and output marginals is ergodic, every stationary joining of
   finite whole-path KL divergence is the product joining.  Thus a
   nontrivial stationary hard-recovery channel necessarily has infinite
   total information over time.
5. There is an exact stationary mixing stress.  Take any nontrivial mixing
   zero-entropy binary process and countably many BSC output paths with
   `sum_d alpha_d^2<infinity`.  The joint and output systems are mixing (and
   inherit every already known lower mixing order), and every individual
   path with `alpha_d!=0` recovers the whole source.  Nevertheless each path
   repeats its positive signal at infinitely many times, so its total
   Kakutani information is infinite.  Finite information per time is not
   finite information on the whole process path.
6. Complete-noise convergence and decoder-window convergence do not
   commute.  For every fixed output window the posterior of a centered
   source function tends to zero as `alpha_d->0`; for every fixed
   `alpha_d!=0`, increasing the window to the whole path recovers the source
   exactly.  The two iterated limits are `0` and `||q||_2`.

Accordingly, a finite-information contradiction cannot simultaneously keep
stationarity, the recursive observed face identities, and exact response
recovery.  The exact failed clause is the proposed diagonal exchange between
the homogeneous-depth limit and the zero-channel limit.

All sigma-algebras below are completed only after regular conditional laws
have been chosen on standard Borel spaces.  All process shifts are
two-sided.

---

## 1. Binary proper-product arms reduce exactly to one parity bit

Let `Q` be a random variable with law `pi` on `[-1,1]`.  Conditional on
`Q=t`, let

```text
H^a=(H_(a,1),...,H_(a,s)) in {+-1}^s,       a>=1,
```

be independent over `a`, with

```text
P(H^a=h | Q=t)=2^(-s)(1+t chi(h)),
chi(h)=product_(i=1)^s h_i.                           (1.1)
```

This is exactly the conditional law of `s` fair signs whose every proper
subfamily is uniform product and whose top conditional moment is `t`.
Indeed, Fourier expansion on `{+-1}^s` leaves only the constant and full
parity characters.

In arm `a`, independently pass leg `i` through a BSC with attenuation
`alpha_(a,i) in (-1,1)`:

```text
Y_(a,i)=H_(a,i) E_(a,i),       E E_(a,i)=alpha_(a,i).
```

Put

```text
b_a=product_(i=1)^s alpha_(a,i),
Z_a=chi(Y^a).
```

### Lemma 1.1 (exact noisy-arm law)

Conditional on `Q=t`, the arms `Y^a` are independent and

```text
P(Y^a=y | Q=t)=2^(-s)(1+b_a t chi(y)).                (1.2)
```

Consequently

```text
P(Z_a=z | Q=t)=(1+b_a t z)/2,                         (1.3)
```

and, given `Z_a`, the vector `Y^a` is uniform on the corresponding parity
class, independently of `t`.  Thus `(Z_a)_a` is a sufficient statistic for
`Q` in the whole arm output.

#### Proof

The channel kernel is

```text
P(Y^a=y | H^a=h)
 =2^(-s) product_i (1+alpha_(a,i)h_i y_i).
```

Sum this expression against (1.1).  Orthogonality of the sign characters
kills every term except the empty character and the full character.  Their
coefficients are respectively `1` and
`t product_i alpha_(a,i) product_i y_i`, proving (1.2).  Summing over each
parity class proves (1.3) and the last assertion.  Conditional independence
over `a` is preserved by the independent channels.  QED.

The Fisher information about the scalar parameter `t` in arm `a` is

```text
I_a(t)=b_a^2/(1-b_a^2 t^2).                           (1.4)
```

If `|b_a|<=c<1`, it is comparable, uniformly in `t in [-1,1]`, to `b_a^2`.
Moreover, for two parameter values `t,u`, the one-arm relative entropy is
bounded by the chi-square divergence:

```text
D(P_(a,t) || P_(a,u))
 <= b_a^2(t-u)^2/(1-b_a^2u^2).                       (1.5)
```

Thus squared top attenuation is simultaneously the Fisher, KL, and
Kakutani scale.

---

## 2. Sharp Kakutani recovery dichotomy

Assume that `b_a->0`; allowing finitely many arbitrary full-rank arms does
not change either conclusion below.  Let `rho` be fair iid sign measure on
`{+-1}^N`.

### Theorem 2.1 (finite information forbids a hard response)

If

```text
sum_a b_a^2<infinity,                                 (2.1)
```

then, for every `t in [-1,1]`, the conditional parity law

```text
P_t=product_a [(1+b_at)/2 delta_(+1)
               +(1-b_at)/2 delta_(-1)]
```

is equivalent to `rho`.  The joint law

```text
M(dt,dz)=pi(dt)P_t(dz)                                (2.2)
```

is therefore equivalent to `pi times rho`.  If `Q=f((Z_a)_a)` almost
surely under `M` for a measurable `f`, then `Q` is almost surely constant.
The same conclusion holds if `Q` is assumed measurable from the full arm
vectors `(Y^a)_a`.

#### Proof

The one-coordinate Hellinger affinity between the law in (1.3) and a fair
sign is

```text
h_a(t)=[sqrt(1+b_at)+sqrt(1-b_at)]/2.                 (2.3)
```

On every compact subinterval of `(-1,1)`,

```text
1-h_a(t) <= C b_a^2t^2.                              (2.4)
```

All sufficiently late coordinates lie in such an interval, and every
finite initial coordinate has mutually positive probabilities.  Hence
Kakutani's product-measure theorem and (2.1) give `P_t equivalent rho`.
The likelihood products are jointly measurable in `(t,z)`, so Fubini gives

```text
M equivalent pi times rho.                           (2.5)
```

If `Q=f(Z)` under `M`, the same equality holds under the product law in
(2.5).  Under that law `Q` and `f(Z)` are independent and equal.  For every
Borel set `B` in a countable generating algebra,

```text
P(Q in B)=P(Q in B)^2,
```

so all these probabilities are `0` or `1`; hence `pi` is a point mass.
Lemma 1.1 shows that the parity sequence is sufficient, so adjoining the
within-parity uniforms cannot change the conclusion.  QED.

### Theorem 2.2 (infinite information gives an explicit decoder)

If

```text
V_N=sum_(a=1)^N b_a^2 ->infinity,                    (2.6)
```

then

```text
D_N=V_N^(-1) sum_(a=1)^N b_a Z_a                    (2.7)
```

satisfies

```text
E(D_N|Q)=Q,
||D_N-Q||_2^2
 =E[V_N^(-2)sum_(a=1)^N b_a^2(1-b_a^2Q^2)]
 <=V_N^(-1).                                         (2.8)
```

Thus `D_N->Q` in `L2`, and `Q` is measurable from the arm output.

#### Proof

Equation (1.3) gives `E(Z_a|Q)=b_aQ`.  Conditional independence gives the
variance identity in (2.8).  An `L2`-convergent subsequence converges almost
surely, proving measurability.  QED.

Together, Theorems 2.1 and 2.2 prove the exact dichotomy (0.1) for a
nonconstant `Q`.  In the same-attenuation case
`alpha_(a,i)=alpha_a`, it reads

```text
nonconstant Q recoverable iff
sum_a |alpha_a|^(2s)=infinity.                       (2.9)
```

Since `|product_i alpha_(a,i)|^2<=|alpha_(a,j)|^2` for every leg `j`,

```text
sum_(a,i)|alpha_(a,i)|^2<infinity
   =>sum_a b_a^2<infinity.                           (2.10)
```

Thus genuinely finite total one-letter channel information lies strictly
on the nonrecovery side.

For R-272, `b_a=alpha^s` for every arm.  Hence `V_N=N|alpha|^(2s)`, and
(2.7) is precisely the parity version of its empirical bouquet decoder.
The necessary number of arms is of order `|alpha|^(-2s)`, agreeing with
the independent top-noise-chaos lower bound in R-279.

---

## 3. The recursive channel functor cannot decay with graph depth

Let `V_0={empty}` and `V_(d+1)=[r] times V_d`.  At level `d`, apply an
independent one-cell channel `K_(d,u)` at each `u in V_d`.  The channel
functor used in R-218 has the following literal slab-copy property:

```text
K_(d+1,(i,u))=K_(d,u)
for every d, i in [r], and u in V_d.                 (3.1)
```

This is what makes every observed level-`d+1` slab a copy of the same
observed level-`d` system and licenses a single cochannel

```text
C_d^Y:H_d^Y -> (H_d^Y)^(tensor s).
```

### Proposition 3.1 (self-similarity forces homogeneity)

Under (3.1), every cell channel is the base channel:

```text
K_(d,u)=K_(0,empty)       for every d and u in V_d.  (3.2)
```

For labelled BSCs, every attenuation is therefore one fixed number.

#### Proof

Write `u=(i_1,...,i_d)` and apply (3.1) successively:

```text
K_(d,u)=K_(d-1,(i_2,...,i_d))=...=K_(0,empty).
```

QED.

One may preserve only the zero-face restriction while giving the new
remote slabs new attenuations.  Then the target slab and remote slabs are
outputs of different process channels.  The observed law is not a
self-joining of one observed system, and the line compression has the
typed form

```text
C_d^Y
 =(Q_(d,1)^* tensor...tensor Q_(d,s)^*) C_d^X Q_(d,0), (3.3)
```

not the single-operator formula

```text
C_d^Y=(Q_d^*)^(tensor s)C_d^XQ_d.                    (3.4)
```

The two expressions compared in the R-218 Frobenius-sector proof then
contain different channel operators.  Their difference has a channel-
mismatch term before any posterior-leakage term is isolated.  In
particular, the exact cancellation

```text
[(B_d+L_d)^(tensor s)-B_d^(tensor s)]
       C_(d-1)^XQ_(d-1)=0                            (3.5)
```

is no longer available.  Full one-letter rank does not remove this
mismatch.

The obstruction is already visible at one line.  If the target uses BSC
attenuation `alpha_0` and the remote roles use `alpha_1`, their whole-
process marginals are generally different.  In the zero-entropy
recoverable case the output entropy rates are

```text
h(Y^[alpha_j])=H_b((1-alpha_j)/2),                   (3.6)
```

so different absolute attenuations even give nonisomorphic output
systems when these entropy values differ.  They cannot be relabelled as
roles of one observed self-joining.

Thus depth decay and the observed recursive face identities are not two
simultaneously available assumptions.

---

## 4. Stationarity forbids finite total time-path signal

The preceding failure is not repaired by making attenuation a stationary
random environment.

### Proposition 4.1 (recurrence obstruction)

Let `(E,nu,S)` be a probability-preserving system and let
`Phi:E->[0,infinity]` be measurable.  If

```text
sum_(n in Z) Phi(S^n e)<infinity                       (4.1)
```

for almost every `e`, then `Phi=0` almost surely.  The same conclusion
holds with `n>=0`.

#### Proof

For `epsilon>0`, let `A_epsilon={Phi>=epsilon}`.  If
`nu(A_epsilon)>0`, Poincare recurrence says that almost every point of
`A_epsilon` returns to `A_epsilon` infinitely often in positive time.
For each such point the sum in (4.1) is infinite, a contradiction.  Hence
`nu(A_epsilon)=0` for every positive rational `epsilon`, and `Phi=0` almost
surely.  QED.

For a stationary environment carrying attenuations
`a_d(e), d>=1`, put

```text
Phi(e)=sum_d a_d(e)^2.                               (4.2)
```

If the total path strength

```text
sum_(n,d) a_d(S^n e)^2                               (4.3)
```

is finite almost surely, Proposition 4.1 gives `a_d=0` almost surely for
every `d`.  The same statement holds with any nonnegative Hellinger or
Fisher cost that vanishes exactly at the rank-zero channel.  Therefore a
nontrivial stationary probability channel necessarily accumulates
infinite total path information.

This is a probability-preserving obstruction.  A deterministic
square-summable time profile is nonstationary; randomizing its origin
would require an invariant probability distribution on a wandering
integer origin, which does not exist.  Nonsingular or infinite-measure
stationarizations are outside the present problem.

There is also a channel-independent version of the obstruction.

### Proposition 4.2 (finite whole-path KL is independence)

Let `(X,mu,T)` and `(Y,nu,S)` be probability-preserving systems such that
`T times S` is ergodic; in particular, this holds if both systems are
mixing.  Let `lambda` be a stationary joining of `mu` and `nu`.  If

```text
D(lambda || mu times nu)<infinity,                   (4.4)
```

then

```text
lambda=mu times nu.                                  (4.5)
```

Consequently, if a nonconstant `q(X)` is measurable from `Y`, the
whole-path mutual information is infinite.

#### Proof

Finite relative entropy implies `lambda<<mu times nu`; write its density
as `f`.  Invariance of `lambda` and `mu times nu` under `T times S` gives

```text
f composed with (T times S)=f                        (4.6)
```

almost surely.  Ergodicity of the product makes `f` constant, and its
integral is one, proving (4.5).  If `q(X)=h(Y)` under the product joining,
the two equal random variables are independent and hence constant.  Thus
a recovered nonconstant `q` makes the joining nonproduct; by the first
part it cannot have finite relative entropy.  QED.

Proposition 4.2 shows that the obstruction is not peculiar to BSCs or
coordinate channels.  A stationary non-coordinate observation could
avoid the recurrence calculation (4.2)--(4.3), but it still cannot combine
hard recovery, mixing marginals, and finite total KL information.

---

## 5. A stationary mixing multichannel stress

The distinction between finite information per time and finite information
on a whole path can be realized in one fixed system.

Let `X=(X_n)_(n in Z)` be a nontrivial stationary binary process of entropy
rate zero.  Assume its shift is mixing; one may take a binary generator of
the time-one horocycle map.  Let

```text
0<|alpha_d|<1,       alpha_d->0,
0<sum_d alpha_d^2<infinity.                          (5.1)
```

Independently of `X`, let the vectors

```text
E_n=(E_n^d)_(d>=1)
```

be iid over `n`, with independent coordinates and `E E_n^d=alpha_d`.
Define the observed array

```text
Y_n^d=X_nE_n^d.                                      (5.2)
```

### Proposition 5.1 (stationarity, mixing inheritance, and recovery)

The joint process `(X,E,Y)` and the observed array process `Y` are
stationary.  If the source shift is mixing of order `k`, then the joint
shift and the output factor are mixing of order `k`.  Moreover, for every
`d`, there is an equivariant measurable decoder

```text
d_d((Y_n^d)_(n in Z))=X                              (5.3)
```

almost surely.

#### Proof

The vectors `E_n` form a Bernoulli shift on the standard alphabet
`{+-1}^N` with its product law.  Hence the joint source-noise shift is the
direct product of the source shift and a Bernoulli shift, and (5.2) is an
equivariant factor map.  This proves stationarity.

For rectangles, an order-`k` correlation in the direct product factors
as the product of the corresponding source and Bernoulli correlations.
Both tend to the products of their marginals along every pairwise-
separated time tuple.  Approximation by finite linear combinations of
rectangles proves order-`k` mixing for all measurable sets.  A factor
inherits the same property by pulling its sets back.

Finally, the posterior-square recovery theorem for stationary binary
processes says: if `h(X)=0` and `alpha!=0`, then a BSC output of attenuation
`alpha` determines `X` equivariantly.  Its hypotheses apply separately to
every coordinate path in (5.2), proving (5.3).  QED.

For completeness, the recovery theorem uses two conditionally independent
posterior source samples `X,X'` given one output `Y`.  The difference
process `D=XX'` has zero entropy, while `E=XY` is iid Bernoulli.  Entropy
addition forces the joining of `D` and `E` to be product.  Since
`E'=X'Y=DE` has the same noise law as `E`,

```text
alpha=E E'_0=E(D_0E_0)=alpha E D_0.
```

For `alpha!=0`, `D_0=1` almost surely, and stationarity gives `X=X'`.
Thus the posterior is Dirac.  This proof imports no entropy, spectral, or
rank assumption beyond the stated zero entropy of the binary source.

### Proposition 5.2 (the whole-path Kakutani cost is infinite)

Let `rho` be fair product measure on the noise/output array
`{+-1}^{Z times N}`.  For every fixed source path `x`, the conditional law
of `Y` given `X=x` is singular to `rho`, despite (5.1).

#### Proof

For one sign of mean `a`, the Hellinger deficit from a fair sign is

```text
delta(a)=1-[sqrt(1+a)+sqrt(1-a)]/2,
```

and `delta(a)` is comparable to `a^2` near zero.  Kakutani's sum for the
array is

```text
sum_(n in Z)sum_d delta(alpha_d).                    (5.4)
```

The inner sum is finite but strictly positive by (5.1); summing the same
positive number over all times gives infinity.  Kakutani's theorem gives
singularity.  The signs `x_n` do not change the affinities.  QED.

Thus (5.1) is only a finite channel cost **per time coordinate**.  Each
whole channel path repeats a nonzero signal infinitely often and lies on
the singular, infinite-information side.  The example remains valid when
the source is known to be mixing of every lower order needed in a
minimal-failed-order argument, because Proposition 5.1 preserves that
order.

---

## 6. Decoder windows and the zero-signal endpoint do not commute

Let `q=q(X)` be bounded, centered, and nonzero.  For a finite window
`W subset Z`, let

```text
P_(d,W)q=E(q | sigma(Y_n^d:n in W)).                 (6.1)
```

### Proposition 6.1 (exact iterated-limit mismatch)

For an increasing sequence of finite windows `W_N` with union `Z`,

```text
lim_(d->infinity) lim_(N->infinity)||P_(d,W_N)q||_2
   =||q||_2,                                         (6.2)

lim_(N->infinity) lim_(d->infinity)||P_(d,W_N)q||_2
   =0.                                               (6.3)
```

#### Proof

For fixed `d`, (5.3) makes `q` measurable from the whole path `Y^d`.
The martingale convergence theorem therefore gives

```text
P_(d,W_N)q ->q in L2,
```

which proves (6.2).

For a fixed window of cardinality `L`, Bayes' formula gives the uniform
bound

```text
||P_(d,W)q||_2
 <=||q||_infinity
   [(1+|alpha_d|)^L-1]/(1-|alpha_d|)^L.              (6.4)
```

The right side tends to zero as `d->infinity`, proving (6.3).  QED.

No family of decoder windows is uniformly tight as the signal vanishes.
R-279 gives the sharper statement that a degree-`s` graph decoder requires
at least order `|alpha_d|^(-2s)` distinct monomials.  Choosing a moving
window after choosing `alpha_d` is therefore not a compactness argument
at the endpoint.

There is also no reverse-martingale collapse.  Couple the paths `Y^d`
conditionally independently over `X` and put

```text
F_D=join_(d>=D) sigma(Y^d).
```

Then `F_D` decreases with `D`, but every one of its constituent paths
decodes `X`, so

```text
sigma(X) subset intersection_D F_D.                 (6.5)
```

Conditional Kolmogorov zero-one gives the reverse inclusion modulo
completion: a tail event of the conditionally independent output paths
has conditional probability `0` or `1` given `X`, hence is
`X`-measurable.  Therefore

```text
intersection_D F_D=sigma(X).                         (6.6)
```

The reverse-martingale limit of `q` is `q`, not zero.  This is fully
compatible with `alpha_d->0`, because weak convergence of every fixed
finite output block is not convergence of the decreasing whole-path
sigma-algebras.

---

## 7. The homogeneous-row/vanishing-diagonal fallacy

The limit issue can be isolated without dynamics.  Let `Q` be nonconstant
and, conditional on `Q`, let the triangular array `(Z_(d,a))` be
independent with

```text
E(Z_(d,a)|Q)=b_dQ,        b_d!=0.                    (7.1)
```

For every fixed `d`,

```text
(Nb_d)^(-1)sum_(a=1)^N Z_(d,a) ->Q in L2             (7.2)
```

as `N->infinity`.  Thus every homogeneous row recovers the response.
On the diagonal `(Z_(a,a))`, however, Theorems 2.1--2.2 say

```text
Q is recoverable iff sum_a b_a^2=infinity            (7.3)
```

Choosing `sum_a b_a^2<infinity` gives an explicit probability model in
which all rowwise recovery statements hold and the proposed vanishing-
signal diagonal recovery fails.

More generally, if block `d` uses `N_d` arms of strength `b_d`, its total
top-response Fisher scale is `N_db_d^2`.  An empirical estimator whose
error tends to zero requires

```text
N_db_d^2 ->infinity.                                 (7.4)
```

It is impossible simultaneously to have (7.4) and finite total scale
`sum_d N_db_d^2`.  If one instead uses all blocks cumulatively and that
sum is finite, Theorem 2.1 again forbids exact recovery.

This is precisely the diagonal one would need in order to combine:

```text
for every fixed nonzero channel, depth -> infinity,
```

with

```text
channel strength ->0 fast enough for finite total information.
```

The two limits cannot be exchanged.

---

## 8. Application to the genuine graph hierarchy

For the R-272 hierarchy, a fixed nonzero full-rank stationary process
channel gives two compatible facts:

1. the R-218 recursive identities propagate posterior sufficiency down
   every literal zero face; and
2. infinitely many same-strength arms have divergent total top-response
   information and recover `q`.

Replacing the fixed channel by `alpha_a->0` has exactly two possible
interpretations.

* If `alpha_a` labels graph axes or cells, the arms can have finite total
  information, but Proposition 3.1 says the observed recursive
  self-joining identities are lost.  The R-218 no-leakage equation cannot
  be invoked.
* If `alpha_d` labels separate homogeneous stationary process channels,
  each hierarchy and every output path retains the identities and exact
  recovery, but Propositions 4.1 and 5.2 show that total path information
  is infinite.  Taking one vanishing-strength diagonal is the invalid
  exchange exposed in Section 7.

There is no third stationary finite-information interpretation: a
stationary coordinate environment with finite whole-path cost is the
rank-zero channel almost surely, and Proposition 4.2 rules out any
non-coordinate finite-KL hard-recovery joining with mixing marginals.

The result is compatible with the horocycle stress in R-279.  That example
is not exceptional; Proposition 5.1 works for every mixing zero-entropy
binary process.  Every fixed nonzero whole path supplies infinite
Kakutani information, while its information rate about the zero-entropy
source may be zero.  Finite entropy rate and finite total information are
different assertions.

---

## 9. Quantifier, stationarity, and circularity audit

1. The Kakutani theorem concerns one countable family of arms and ordinary
   measurability.  It does not replace recovery by Cesaro or subsequential
   convergence.
2. The attenuations may be signed.  Only `b_a^2` enters the criterion.
   Full rank means every finite-arm law has positive density; finitely many
   exceptional strengths do not affect equivalence.
3. The proper-product reduction uses all proper binary marginals, not only
   pairwise independence.  It is applied to the fair sign factor selected
   in R-272.
4. Proposition 3.1 records the exact self-similarity hypothesis needed by
   the observed cochannel.  It does not assume that arbitrary typed
   channels can be identified.
5. Proposition 4.1 uses probability preservation essentially.  Proposition
   4.2 assumes exactly ergodicity of the product marginal action.  No
   theorem about nonsingular or infinite-measure shifts is imported.
6. The mixing stress is a genuine single invertible probability-preserving
   shift.  Products and factors are used only in the direction in which
   order-`k` mixing is inherited, proved first on rectangles.
7. Recovery is separate for each fixed `alpha_d!=0`; no endpoint decoder
   is asserted.  Formulae (6.2)--(6.3) explicitly forbid interchanging the
   two limits.
8. Finite per-time capacity `sum_d C(alpha_d)<infinity` is not called
   finite whole-path information.  The latter diverges by (5.4).
9. No pairwise-independent joining is declared product, and no joining is
   relabelled as an off-diagonal limit.  The result neither proves nor
   assumes the missing common-shift realization from R-272.

## 10. Registry verdict

The strongest new lemma is the exact top-response channel dichotomy:

```text
recoverability of a nonconstant response from inhomogeneously noisy
proper-product arms
  iff sum_a |product_i alpha_(a,i)|^2=infinity.
```

Finite total Fisher/KL/Kakutani information therefore really would
contradict hard recovery.  What fails is compatibility with the genuine
dynamic construction: recursive observed face identities force one
homogeneous process channel, while stationarity forces every nonzero
time-path signal to accumulate infinite total information.  The
vanishing-noise diagonal has neither the R-218 identity nor a licensed
limit exchange.

This approach is blocked at a step strictly specific to the proposed
mechanism, not at a reformulation of multiple mixing: construct a
stationary probability-preserving, recursively self-similar channel which
is nonzero at every finite stage yet has finite whole-path information.
Propositions 3.1 and 4.1 prove that no such coordinatewise channel exists;
Proposition 4.2 rules out finite whole-path KL for any hard-recovery
joining with mixing marginals.  Reopen only if a new information quantity
both remains finite for a nonproduct stationary joining and still has a
proved continuity theorem strong enough to force loss of the recovered
response.
