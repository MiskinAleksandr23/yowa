# R-663: replica likelihood tilting, rolewise conditioning, and Kakutani inducing

## 0. Scope and verdict

Fix a finite arity `r>=3`.  This note tests one proposed route from a soft
least-order interaction to a hard norm-one endpoint: take independent
replicas, amplify their likelihood ratio, and then purify by one fixed
positive-measure conditioning event or induced transformation.

The first exact calculation already separates approximation from
purification.  For every fixed finite replica count the soft law and the
product law are equivalent.  Conditioning can give the hard parity law, but
only by selecting a full-coalition event.  If the conditioning event is a
positive rolewise rectangle, exact parity forces every participating role
sign to be deterministic; the apparent hard endpoint then has no centered
role observable.  These conclusions are recorded below before the dynamical
and inducing audits.

## 1. The finite soft-parity experiment

Let

```text
Omega_r={-1,+1}^r,        q_r(z)=2^(-r),
p(z)=product_(i=0)^(r-1) z_i,
lambda_rho(z)=q_r(z)(1+rho p(z)),       0<|rho|<1.       (1.1)
```

Every proper marginal of `lambda_rho` is the corresponding fair product
law: summing over any omitted sign cancels the parity term.  With

```text
H_s(z)=2 q_r(z) 1_{p(z)=s},       s in {-1,+1},        (1.2)
```

one has the exact mixture

```text
lambda_rho=((1+rho)/2)H_+ + ((1-rho)/2)H_-.           (1.3)
```

Thus `H_s=lambda_s` is the hard endpoint, while `lambda_rho` is strict soft
noise.  Under `H_s` every proper role set is still fair product, every
`z_i` is centered of `L2` norm one, and

```text
product_i z_i=s almost surely,       |E product_i z_i|=1.  (1.3a)
```

This is the binary norm-one endpoint meant throughout the note.  Under the
soft law the same top moment is exactly `rho`.

Take `N>=1` independent full-block replicas.  Write

```text
Q_N=q_r^(tensor N),       Lambda_N=lambda_rho^(tensor N),
P_a=product_i z_i^a,      1<=a<=N.                         (1.4)
```

### Proposition 1.1 (exact finite likelihood ratio)

The Radon--Nikodym derivative is

```text
dLambda_N/dQ_N=L_N=product_(a=1)^N(1+rho P_a).        (1.5)
```

In particular,

```text
(1-|rho|)^N <= L_N <= (1+|rho|)^N,                    (1.6)
```

so `Lambda_N` and `Q_N` are mutually absolutely continuous for every fixed
finite `N`.

**Proof.**  Tensorization of `dlambda_rho/dq_r=1+rho p` gives (1.5).
Every factor lies in the closed interval
`[1-|rho|,1+|rho|]` (and attains an endpoint according to the parity),
giving (1.6).
QED.

If `E` is any event with `Lambda_N(E)>0`, then

```text
d Lambda_N(.|E)/dQ_N = 1_E L_N/Lambda_N(E).           (1.7)
```

If also `Q_N(E)>0`, comparison with the product law conditioned on the same
event gives

```text
d Lambda_N(.|E)/d Q_N(.|E)
   = [Q_N(E)/Lambda_N(E)] L_N                 on E.   (1.8)
```

Both identities follow by integrating their right sides over a test event.
They will be used below without replacing a conditional law by an
unconditional one.

Let `s=sgn(rho)` (the same argument works for either prescribed sign).
Because `L_N>0` everywhere,

```text
Lambda_N(E intersect {P_1=-s})=0
 iff Q_N(E intersect {P_1=-s})=0
 iff E subset {P_1=s} mod Q_N.                         (1.9)
```

Consequently finite likelihood amplification by itself never creates an
exact endpoint.  Exact hardness after conditioning occurs only when the
conditioning event already excludes the wrong parity.

For example,

```text
E_N={P_a=s for every 1<=a<=N}                         (1.10)
```

has

```text
Q_N(E_N)=2^(-N),
Lambda_N(E_N)=((1+|rho|)/2)^N,                        (1.11)
Lambda_N(.|E_N)=H_s^(tensor N).                       (1.12)
```

This is an exact hardening identity, but `E_N` reads all `r` roles in every
replica.  It is a full-coalition event on an `r`-tuple, not an observable of
one role and not a section of a one-state transformation.

## 2. Positive rolewise rectangles cannot harden nontrivially

Regroup the sample as `r` role vectors

```text
Z_i=(z_i^1,...,z_i^N) in {-1,+1}^N.                  (2.1)
```

Under `Q_N` the `Z_i` are independent and uniform.  A rolewise conditioning
event is a rectangle

```text
E=intersection_i {Z_i in A_i},                       (2.2)
```

where every `A_i` is nonempty; equivalently `Q_N(E)>0`.

### Proposition 2.1 (one-replica rectangle obstruction)

Suppose `Q_N(E)>0` and, under either `Q_N(.|E)` or
`Lambda_N(.|E)`,

```text
P_1=product_i z_i^1=s       almost surely.            (2.3)
```

Then for every role `i` there is a sign `c_i` such that

```text
z_i^1=c_i on A_i,       and product_i c_i=s.          (2.4)
```

Thus each first-replica role sign has zero conditional variance.  The exact
parity relation is only a product of constants, not a nonconstant norm-one
coalition endpoint.

**Proof.**  By (1.9), hardness under `Lambda_N(.|E)` is equivalent to
hardness under `Q_N(.|E)`.  Under the latter law the role vectors remain
independent, with uniform conditional laws on `A_i`.  Fix a role `i` and
choose arbitrary allowed vectors `u,v in A_i`; choose one allowed vector in
each other `A_j`.  Both resulting points lie in `E`, so (2.3) applied to
them gives

```text
u_1 product_(j!=i) z_j^1=s=v_1 product_(j!=i) z_j^1.
```

The other product is a nonzero sign, hence `u_1=v_1`.  Therefore the first
coordinate is constant on `A_i`.  Multiplying the constants yields `s`.
QED.

The positivity assumption is essential only to exclude an empty role
event, for which conditional probability is undefined.  If one asks for a
centered role sign, the conclusion is decisive: every such sign is zero
after centering.  No assertion is made that an arbitrary nonrectangular
coalition event factors rolewise.

### Corollary 2.2 (all-replica hardness)

If a positive rolewise rectangle `E` is contained in `E_N` modulo `Q_N`,
then every `A_i` is a singleton.  Indeed Proposition 2.1 applied at each
replica coordinate makes every coordinate of `Z_i` constant on `A_i`.
Thus a rolewise rectangle can force the exact `N`-replica hard endpoint only
by fixing every role vector completely.

### 2.1 Factors, randomized rolewise maps, and likelihood powers

There are two useful extensions of Proposition 2.1.

First, if `P` and `Q` are equivalent and `K` is one fixed Markov kernel,
then `PK` and `QK` are equivalent.  Indeed, `QK(C)=0` implies
`K(x,C)=0` for `Q`-almost every `x`, hence for `P`-almost every `x`, and so
`PK(C)=0`; reverse the roles for the converse.

Apply this to a product of fixed rolewise kernels `K=tensor_i K_i`.  If
`gamma_i` is the output law of `K_i` under the fair input role, then the
proper-role marginals agree exactly:

```text
(Lambda_N K)_J=(Q_N K)_J=tensor_(i in J)gamma_i
                    for every proper J subset [r],
Q_N K=tensor_i gamma_i.                                  (2.5a)
```

This follows by applying the same kernels to the identical proper-role
input marginals.  Therefore a finite rolewise kernel preserves equivalence
of the full soft and product output laws and cannot produce a hard output
which is non-equivalent to the product of its output role marginals.  Notice
that finite hard parity `H_s` is absolutely continuous with respect to
`q_r`, with density `2 1_{p=s}`, but is not equivalent to `q_r`; the two
laws are not mutually singular.

In particular, if output signs `F_i(Z_i)` are nonconstant, independence
under `Q_N` gives

```text
Q_N{product_i F_i=s}<1,                                  (2.5)
```

whereas equivalence forbids this event from having `Lambda_N`-probability
one.  Allowing private rolewise tags only enlarges the kernels and changes
nothing.

Second, finite exponential likelihood tilting remains soft.  For real
`alpha`, define

```text
dPi_(N,alpha)/dQ_N=L_N^alpha/Z_(N,alpha),
Z_(N,alpha)=(( (1+rho)^alpha+(1-rho)^alpha )/2)^N.       (2.6)
```

The replica parities remain iid and have mean

```text
rho_alpha=
 ((1+rho)^alpha-(1-rho)^alpha)
 /((1+rho)^alpha+(1-rho)^alpha).                         (2.7)
```

For every finite `alpha`, `|rho_alpha|<1`.  For one fixed finite `N`, only
the support-losing boundary `alpha->+infinity` selects the parity favored by
`rho`.  Its limit is `H_(sgn rho)^(tensor N)`: it is absolutely continuous
with respect to `Q_N` but is no longer equivalent to `Q_N`, and it is not
mutually singular with `Q_N`.  It is not one fixed finite-`alpha`
probability measure.  Thus neither increasing a fixed finite likelihood
power nor any fixed finite replica experiment changes the support wall.

## 3. Information amplification and the countable-replica tail

The one-replica relative entropy and Hellinger affinity are

```text
d(rho)=D(lambda_rho||q_r)
 =((1+rho)/2)log(1+rho)+((1-rho)/2)log(1-rho)>0,

h(rho)=int sqrt(dlambda_rho/dq_r)dq_r
 =(sqrt(1+rho)+sqrt(1-rho))/2<1.                         (3.1)
```

Tensorization gives

```text
D(Lambda_N||Q_N)=N d(rho),       Hellinger affinity=h(rho)^N. (3.2)
```

Hence total variation tends to one as `N->infinity`, but it is strictly
less than one at every finite `N` by (1.6).  Pinsker's inequality is only an
upper bound on total variation in terms of relative entropy; a diverging
upper bound supplies no finite loss of equivalence.

The exact entropy cost of the coalition selector (1.10) is also transparent:

```text
D(H_s^(tensor N)||Q_N)=N log 2,
D(H_s^(tensor N)||Lambda_N)
 =N log(2/(1+|rho|)).                                    (3.3)
```

The hard law retains `(r-1)N` fair bits and removes exactly the `N` parity
bits.  By contrast, rolewise rectangular hardening fixes the participating
sign in every role and destroys the centered readers themselves.

### Proposition 3.1 (exact singular tail, but only for the coalition)

On the countable product, let

```text
Q_infty=q_r^(tensor mathbb N),
Lambda_infty=lambda_rho^(tensor mathbb N).
```

Then the event

```text
A_rho={lim_(N->infinity) N^(-1)sum_(a<=N)P_a=rho}         (3.4)
```

satisfies

```text
Lambda_infty(A_rho)=1,       Q_infty(A_rho)=0.            (3.5)
```

**Proof.**  Under `Lambda_infty`, the `P_a` are iid signs of mean `rho`;
under `Q_infty`, they are iid signs of mean zero.  Apply the strong law in
the replica index.  QED.

This gives an exact version of the Hellinger/Kakutani singularity.  It does
not give a rolewise factor.  The raw event in (3.4) reads every role in each
replica and is not in the raw sigma-field generated by any proper set of
roles.  Indeed, after fixing all signs in a proper role set, the signs in one
omitted role can be chosen to prescribe an arbitrary parity sequence; one
choice has empirical mean `rho` and another does not.

There is also no **single** proper-role event `B` which represents `A_rho`
simultaneously modulo both measures.  If there were, (3.5) would give
`Lambda_infty(B)=1` and `Q_infty(B)=0`, while equality of the two proper-role
marginals forces these probabilities to be equal.  This is a simultaneous
two-measure assertion only.  Modulo `Lambda_infty` alone, `A_rho` equals the
whole space, so no claim of completed-sigma-field nonmeasurability under that
one measure is intended.

For `epsilon<|rho|/2`, the finite coalition cylinders

```text
A_(N,epsilon)
 ={ |N^(-1)sum_(a<=N)P_a-rho|<epsilon }                    (3.6)
```

satisfy `Lambda_infty(A_(N,epsilon))->1` and
`Q_infty(A_(N,epsilon))->0`.  Every fixed one is nevertheless subject to
finite equivalence.  Taking the cylinder size to infinity after a graph
limit is an additional outer limit; choosing its size as a function of the
row index would create moving observables and is not ordinary mixing.

### Proposition 3.2 (even infinite rolewise decoders stay trivial)

Let
`F_i:{-1,+1}^(mathbb N)->{-1,+1}` be arbitrary measurable rolewise
functions on the countable replica product.
If

```text
product_i F_i(Z_i)=s       Lambda_infty-almost surely,      (3.7)
```

then every `F_i` is almost surely constant under its fair Bernoulli role
marginal.

**Proof.**  Flip one replica coordinate of one role.  The pushed law
`theta_*Lambda_infty` is equivalent to `Lambda_infty`,
because only one strictly positive soft factor changes and its density ratio
is bounded between positive constants.  Thus (3.7) holds both before and
after that flip on a common conull set.  All other `F_j` are unchanged, so
`F_i` is invariant
under the chosen coordinate flip.  Intersecting over the countably many
single-coordinate flips shows that `F_i` is invariant under every finite
change.  More explicitly, average `1_{F_i=1}` over the finite group of all
flips in the first `M` coordinates.  Flip invariance says this average equals
`1_{F_i=1}` almost surely, while the average is the conditional expectation
given the coordinates after `M`.  Thus `{F_i=1}` belongs, modulo null sets,
to every future-coordinate sigma-field and hence to the Bernoulli tail.
Kolmogorov's zero--one law makes its probability zero or one.  QED.

The same proof handles a decoder equation
`F_0=D(F_1,...,F_(r-1))`: flipping a coordinate of role zero forces `F_0`
to be constant.  Countably many replicas therefore create a coalition
separator, not nonconstant deterministic data separately available to the
roles.

## 4. What Cartesian products preserve

Write `T^[N]=T times ... times T` for the Cartesian product action on
`(X^N,mu^N)`; this notation avoids confusing a Cartesian power with the
iterate `T^N`.

### Proposition 4.1 (finite and countable product audit)

If `T` is twofold mixing, then `T^[N]` is twofold mixing for every finite
`N`, and `T^[infty]` is twofold mixing.  More generally, every already-known
finite mixing order is inherited by these products.  If `r` is a least
failed order for `T`, it is also a least failed order for each product.

**Proof.**  For finite `N` and product readers,

```text
int product_a F_a(x_a) G_a(T^n x_a)dmu^N
 =product_a int F_a G_a o T^n dmu,                         (4.1)
```

and every factor has its ordinary mixing limit as `|n|->infinity`.
Finite linear combinations of product readers are dense in `L2(mu^N)`.
The order-`k` identity is the same factorization, now with `k` time roles,
followed by bounded approximation.

For the countable product, first approximate each fixed reader by a cylinder
depending on the first `M` replica coordinates, fix `M`, and then take the
time limit using the finite result.  The `L2` approximation error is uniform
in time because Koopman operators are isometries.  No diagonal `M=M(n)` is
used.

Conversely, projection to the first replica is a factor map.  A bad
order-`r` correlation for `T`, tested by readers of the first replica,
remains bad for every Cartesian product, while all lower orders have just
been proved.  QED.

The same ledger applies to a product/tag extension `T times R` when `R` is
mixing of all orders: product readers factor into a `T` correlation and an
`R` correlation, and bounded approximation gives every lower order held by
`T`; the bad order-`r` witness persists by ignoring the tag.  Thus adjoining
independent tags is licensed at a least failed order.  Conditioning those
tags by a coalition event is the separate, non-product operation audited in
Section 5.

At the joining level, if the row graph laws `lambda_m` converge to `lambda`,
then the same row for `T^[N]` converges on product tests to
`lambda^(tensor N)`.  The countable product has the corresponding
projective limit on finite cylinders.  This is the licensed source of the
independent replicas in Section 1.  Replacing it by replicas sharing one
latent hard sign is a different joining: the shared-sign law has density

```text
2^N[(1+rho)/2 1_{P_1=...=P_N=+1}
    +(1-rho)/2 1_{P_1=...=P_N=-1}]                         (4.2)
```

with respect to `Q_N`, and vanishes on mixed parity patterns.  It is not
`L_N`, which is strictly positive everywhere.  Storing the shared sign as
an invariant tag would also give a nontrivial invariant factor and destroy
mixing.  Refreshing it by a Bernoulli tag, or by a tag known to mix in the
required finite order, loses sharing across the separated roles.  Twofold
mixing of the tag alone does not justify that higher-order assertion.

## 5. Fixed changes of measure and acceptance tags

Let `(Y,nu,S)` be any ergodic probability-preserving automorphism.  If
`nu_w=w nu`, where `w>=0` and `int w dnu=1`, then

```text
d(S_*nu_w)/dnu = w o S^(-1).                              (5.1)
```

Indeed, for every bounded `f`,

```text
int f d(S_*nu_w)=int f(Sx)w(x)dnu(x)
                 =int f(y)w(S^(-1)y)dnu(y).                (5.2)
```

Consequently `S` preserves `nu_w` exactly when `w o S^(-1)=w`.  Ergodicity
then makes `w` constant, so an absolutely continuous invariant probability
tilt is trivial.  The same applies to every mixing Cartesian product from
Section 4.

For comparison, a rolewise row tilt on the original system has the moving
density

```text
w_m(x)=Z_m^(-1) product_i w_i(S^(n_i(m))x).                (5.3)
```

Its pushed density is `w_m o S^(-1)`, with every address shifted by `-1`.
It is generally neither invariant nor independent of `m`.  Lower-order
mixing for `(Y,nu,S)` cannot be invoked under the changing laws `w_m nu`.

### 5.1 Acceptance--rejection is exact but remains coalitional

Put `M_N=(1+|rho|)^N` and adjoin one uniform tag `U`.  Under
`Q_N tensor Leb`, let

```text
C_N={0<=U<=L_N/M_N}.                                      (5.4)
```

Then

```text
(Q_N tensor Leb)(C_N)=1/M_N,
Law(Z|C_N)=Lambda_N.                                      (5.5)
```

For a test `f`, the unnormalized conditional integral is
`int f(z)L_N(z)M_N^(-1)dQ_N`; division by `1/M_N` proves the
identity.  This is a useful fixed finite compiler for the soft law, but the
acceptance probability reads `L_N`, hence all roles.  It is an event on a
row tuple, not on one role state.

A product of private rolewise acceptance probabilities instead uses the
normalized density

```text
dQ_N^a/dQ_N=Z_Q^(-1) product_i a_i(Z_i),
Z_Q=product_i int a_i dq_i,                                (5.5a)
```

where each nonnegative weight has positive finite mean under its fair role
law `q_i`.  These weights need not be uniform on their supports.  The law
`Q_N^a` keeps the roles independent, with individually reweighted
marginals.  Reweighting `Lambda_N` by
`Z_Lambda^(-1)product_i a_i(Z_i)`, where
`Z_Lambda=int product_i a_i dLambda_N` lies in `(0,infinity)`, gives an
equivalent law on the same support because `L_N>0` there.  Hence if
unit-valued role outputs satisfy
`product_i F_i=s` almost surely under the reweighted soft law, they do so
under the reweighted product law `Q_N^a`, and independence gives

```text
1=|E product_i F_i|=product_i |E F_i|.                    (5.5b)
```

Equality in `|E F_i|<=E|F_i|=1` forces every `F_i` to be constant under its
reweighted role marginal.  Thus nonuniform private acceptance still gives
only a trivial hard relation.  The top likelihood cannot be factorized
rolewise: already on one replica the rectangle identity would require

```text
(1+rho)^2=(1-rho)^2,                                      (5.6)
```

obtained by flipping two roles while holding the others fixed.  This is
false for `rho!=0`.

Finally, on the exact selector `E_N`, `L_N=(1+|rho|)^N` is constant.  Hence

```text
Lambda_N(.|E_N)=Q_N(.|E_N)=H_s^(tensor N).                (5.7)
```

The hard endpoint in (5.7) is supplied entirely by the coalition selector,
not by likelihood amplification.

### 5.2 Entropy and Pinsker bookkeeping

Finite Cartesian products multiply finite Kolmogorov--Sinai entropy;
countable products of zero-entropy actions remain zero entropy because each
finite partition is approximated by finite-coordinate partitions.  An
independent Bernoulli tag adds positive entropy.  It can make a marker
construction regenerative, but a hard relation carried by that tag does not
thereby become a factor of the original zero-entropy coordinate.

In particular, if a least-row detector has first been localized to a
zero-entropy/Pinsker coordinate, finite or countable spatial replication
does not turn the likelihood growth (3.2) into temporal entropy.  Conversely,
the Bernoulli marker used in Section 7 lies outside that zero-entropy
coordinate.  Projecting it away removes the regeneration randomness, while
retaining it does not prove that a tag-dependent hard reader belongs to the
original Pinsker factor.

Conditioning a noninvariant time-zero cylinder does not define a
probability-preserving action at all, so it has no legitimate Pinsker factor
until a new action is specified.  For an actual induced map Abramov's
entropy formula rescales entropy by the reciprocal section measure; it does
not assert mixing.  The separator `A_rho` is a tail in the spatial replica
index on an `r`-tuple joining, not a time-Pinsker event of one scalar system.

These distinctions prevent the linear information growth (3.2) from being
silently converted into a zero-entropy norm-one factor.

## 6. Conditioning versus genuine Kakutani inducing

Let `(Y,nu,S)` be an invertible ergodic probability system and let
`B subset Y` have measure `a>0`.  Write

```text
nu_B=a^(-1)nu|B,
tau(x)=min{n>=1:S^n x in B},
R x=S^(tau(x))x.                                           (6.1)
```

Here `B` is one fixed set, chosen independently of every bad-row index.
At this level the original map `S` is assumed only ergodic.  The return map
`R` will be proved probability preserving; no mixing assertion about `R`
is made without a separate hypothesis.

Recurrence makes `tau` finite almost surely on `B`.  If
`B_n={x in B:tau(x)=n}`, then the sets `S^nB_n` partition `B` modulo null
sets: each is the set whose preceding visit to `B` was exactly `n` steps
ago.  Therefore, for integrable `f` on `B`,

```text
int_B f(Rx)dnu(x)
 =sum_n int_(B_n)f(S^n x)dnu(x)
 =sum_n int_(S^nB_n)f(y)dnu(y)
 =int_B f(y)dnu(y).                                       (6.2)
```

This proves that `R` preserves `nu_B`; it is not a claim that `R` is
mixing.  The normalized restriction is not preserved by the original map:

```text
d(S_*nu_B)/dnu=1_(SB)/a.                                 (6.3)
```

Equation (6.3) follows from (5.2) with `w=1_B/a` and is the exact reason
that restriction and inducing must not be conflated.

The tower levels `S^j{tau>j}`, `j>=0`, partition the sweep of `B`, which is
conull by ergodicity.  Hence

```text
1=sum_(j>=0)nu{tau>j}=int_B tau dnu
  =a int_B tau dnu_B.                                    (6.4)
```

This is Kac's identity with the normalization displayed.

### 6.1 Signed return cocycle and exact correlation formula

Define, on one invariant conull set,

```text
b(k,x)= sum_(j=0)^(k-1)tau(R^j x),             k>0,
b(0,x)=0,
b(k,x)=-sum_(j=k)^(-1)tau(R^j x),              k<0.       (6.5)
```

Direct induction in both directions gives

```text
R^k x=S^(b(k,x))x,
b(k+l,x)=b(k,x)+b(l,R^k x)       for all k,l in Z.         (6.6)
```

For a signed tuple `k=(k_0,...,k_(r-1))`, set

```text
C(k,n)={x in B:b(k_i,x)=n_i for every i}.                  (6.7)
```

The sets `C(k,n)`, `n in Z^r`, form a countable partition of `B`.  Thus,
for bounded `f_i` on `B`, extended by zero to `Y`, Tonelli gives the exact
identity

```text
int_B product_i f_i(R^(k_i)x)dnu_B(x)
 =a^(-1) sum_(n in Z^r)
    int_B 1_(C(k,n))(x) product_i f_i(S^(n_i)x)dnu(x).     (6.8)
```

For `k>0` and `n>=k`, the return cell can equivalently be written

```text
{b(k,x)=n}
 ={sum_(u=1)^n 1_B(S^u x)=k and S^n x in B}.              (6.9)
```

The signed backward version, for `k<0` and `n=-d<0`, is

```text
{b(k,x)=-d}
 ={sum_(u=1)^d 1_B(S^(-u)x)=-k and S^(-d)x in B}.          (6.10)
```

These follow by listing successive visits to `B`.  The selector in (6.8)
therefore reads the whole return block between endpoints.  It changes with
`k` and `n`; ordinary mixing of `S` for fixed endpoint observables does not
permit deleting it.

### 6.2 A mixing map can have a nonmixing induced map

The required inheritance is false even for a section arbitrarily close to
full measure.  Take the original map `S` to be a **nontrivial** mixing
automorphism, for example a two-sided Bernoulli shift.  Such a map is
aperiodic (the one-point mixing system is explicitly excluded).  Fix
`q>=2`, and use the Rokhlin lemma to choose `D` such that

```text
D,SD,...,S^(q-1)D are disjoint,
B=union_(j=0)^(q-1)S^jD,       nu(B)>1-epsilon.            (6.11)
```

The first-return map advances `S^jD` to `S^(j+1)D` for `j<q-1` and advances
`S^(q-1)D` to `D`.  For the last claim, let `r_D(d)>=q` be the first return
of `d in D` to `D`; the point `S^(q-1)d` reaches `D` after
`r_D(d)-(q-1)` steps.  If an earlier time `n` landed in `S^jD`, applying
`S^(-j)` to the hit identity would give a return of `d` to `D` at the
positive time `q-1+n-j<r_D(d)`, a contradiction.  Put
`zeta=exp(2 pi i/q)` and

```text
phi(x)=zeta^j on S^jD.                                    (6.12)
```

Then `phi o R=zeta phi`.  The induced map has a nontrivial finite cyclic
factor and is not mixing.  The set `B` is fixed once `q,epsilon` are fixed
and does not depend on a bad row.  Thus this example has a mixing original
map, a fixed near-full section, and a probability-preserving but nonmixing
induced map.  Mixing of an ambient Cartesian or tagged action never licenses
mixing of an arbitrary likelihood-selected section.

### 6.3 Why a fixed single-state section does not select the top law

Suppose `B_i` is a positive single-role cylinder and `F_i` is its proposed
role sign.  In a product row, conditioning on `product_i B_i` leaves the
roles independent.  If `product_i F_i=s` almost surely, then

```text
1=|E product_i F_i|=product_i |E(F_i|B_i)|,                (6.13)
```

so every unit-valued `F_i` is constant on `B_i`.  Finite soft equivalence
transfers the same conclusion to `Lambda_N`.  This is Proposition 2.1 in a
general role space and applies to fixed private tags as well.

Inducing on such a `B` does not evade the calculation while preserving the
original roles.  The `r` induced iterates are `R^(k_i)`, whose physical
addresses are the random cocycles `b(k_i,x)`, not the prescribed
`n_i(m)`.  Demanding `b(k_i,x)=n_i(m)` inserts the moving bridge cells in
(6.8).  Conversely, the exact selector `E_N` is a subset of an `r`-role
tuple space, not a subset of the one-state space `Y`.  Inducing the diagonal
map on that tuple space changes the system: the `r` roles become simultaneous
coordinates advanced by one shared random return, rather than `r` powers of
one scalar state.

## 7. A materially revised fixed-measure implementation

There is a genuine fixed-section construction which repairs probability
preservation and mixing.  It also makes clear why those properties do not
purify the likelihood.

Fix `0<p<1`.  Adjoin an independent two-sided iid Bernoulli-`p` marker
shift `sigma` to `S`, and induce `S times sigma` on the fixed section

```text
B_0=Y times {omega:omega_0=1}.                            (7.1)
```

The number `p` and the section `B_0` are fixed independently of the bad
row.  When `S` is mixing, the original tagged map `S times sigma` is mixing.
The excluded value `p=0` gives a null section, while `p=1` makes every return
gap equal to one and provides no renewal smoothing.

Under the normalized section law, successive two-sided marker gaps
`(L_j)_(j in Z)` are iid geometric on `{1,2,...}`.  Coding a point by these
gaps identifies the return map with

```text
W(x,L)=(S^(L_0)x, shift L).                               (7.2)
```

For signed `k`, put

```text
Z_0=0,
Z_k=sum_(j=0)^(k-1)L_j,                 k>0,
Z_k=-sum_(j=k)^(-1)L_j,                 k<0.               (7.3)
```

Then

```text
W^k(x,L)=(S^(Z_k(L))x,shift^k L),
|Z_k-Z_l|>=|k-l|.                                         (7.4)
```

The first identity is (6.6) for this roof; the inequality follows because
every gap is at least one.

### Proposition 7.1 (the repaired induced map is mixing)

If `S` is mixing of order `d`, then `W` is mixing of order `d`, for every
fixed finite `d` and arbitrary signed pairwise-separated induced tuples.

**Proof.**  It suffices to use readers `f_i(x)h_i(L)` with `h_i` finite
cylinders.  Conditional on `L`, their `Y`-correlation is evaluated at the
physical tuple `(Z_(k_i)(L))`.  By (7.4) its minimum gap is at least the
minimum induced gap.  For fixed `f_i`, the definition of ordinary order-`d`
mixing is uniform over all tuples whose minimum gap is at least `K`: if not,
one could select a violating tuple for each `K`.  The conditional correlation
therefore tends to `product_i int f_i dnu` uniformly in `L`.  The remaining
gap-cylinder correlation tends to its product because the iid shift mixes
in all orders.  Bounded approximation finishes the proof.  QED.

This construction is one fixed probability space, one fixed section, and
two mixing probability-preserving `Z`-actions: both the original tagged map
and, by Proposition 7.1, its induced map are mixing (and inherit every fixed
order possessed by `S`).  Its defect is exact rather than technical: it
changes a physical tuple into the renewal-smoothed tuple `(Z_(k_i))`.  It
does not condition on the soft likelihood and does not preserve an arbitrary
sparse bad row.

Even at the scalar level renewal smoothing need not reflect ordinary
convergence.  If
`c_n=(-1)^n` and `L` is geometric-`p`, then

```text
E[(-1)^L]=-p/(2-p),
E[c_(Z_k)]=(-p/(2-p))^k ->0,                              (7.5)
```

although `c_n` has no ordinary limit.  Taking `p=p_m->1`, selecting a gap
cell depending on `m`, or choosing replica count `N=N(m)` would change the
fixed mechanism and is disallowed.

There is a complementary exact construction whose mixing can also be proved.
Let `A=S^[rN]` and put independent fair binary Bernoulli tags

```text
omega_t=(omega_(t,i)^a : 1<=a<=N, 0<=i<r),       t in Z,  (7.6)
```

on the product action `A times sigma`.  These are dynamic tag coordinates,
not static invariant bits.  For a prescribed sign `s`, use the fixed
coalition cylinder

```text
E_N={omega:product_i omega_(0,i)^a=s for every 1<=a<=N}.  (7.7)
```

It is fixed independently of the bad row and has tag probability
`p_E=2^(-N)`.  The indicators
`I_t=1_(E_N)(sigma^t omega)` are iid Bernoulli-`p_E`, independently of the
base `A`.  Under the normalized Palm section at `I_0=1`, let `t_j`, `j in Z`,
be the successive visit times with `t_0=0`, and set

```text
Xi_j=(omega_(t_j),...,omega_(t_(j+1)-1)),
L_j=t_(j+1)-t_j.                                         (7.8)
```

The two-sided excursion blocks `Xi_j` are iid.  Their lengths are geometric
on `{1,2,...}` with parameter `p_E`; conditional on a length, the initial
letter has the tag law conditioned on `E_N` and the remaining letters have
the tag law conditioned on its complement.  Cutting an iid tag sequence at
successive occurrences of the one-letter event `E_N` proves this product
description directly.

Consequently the induced map is measurably coded as

```text
R_E(x,Xi)=(A^(L_0(Xi))x, shift Xi).                       (7.9)
```

For signed `k`, define `Z_k` from the positive lengths `L_j` exactly as in
(7.3).  Then `R_E^k(x,Xi)=(A^(Z_k)x,shift^k Xi)` and
`|Z_k-Z_l|>=|k-l|`.  If `S` is mixing of order `d`, Proposition 4.1 gives
the same order for `A`.  For product readers `f_i(x)h_i(Xi)` and an arbitrary
signed induced tuple whose minimum pairwise gap tends to infinity,
conditioning on `Xi` evaluates the base correlation at `(Z_(k_i))`.  Its
physical minimum gap is at least the induced minimum gap.  The order-`d`
limit for the fixed `f_i` is uniform over all physical tuples beyond a fixed
minimum gap (otherwise one selects a violating sequence), so the conditional
base correlation converges uniformly in `Xi` to `product_i int f_i`.  The
iid excursion shift sends the finite-cylinder `h_i` correlation to its
product.  Bounded approximation proves that `R_E` inherits every finite
mixing order possessed by `S`, for arbitrary signed separated tuples.

By (5.7), the current **tag** letter on this section has the hard law
`H_s^(tensor N)`.  This does not harden or condition the independent base
coordinates carrying the original soft experiment.  More decisively, `A`
advances `rN` simultaneous stored coordinates, so its hard tag roles are not
the same `r` off-diagonal time roles of one scalar automorphism.  The two
special iid-section constructions therefore expose the incompatibility:

```text
coalition tag section: exact auxiliary hardness and fixed mixing pmp action,
                       but wrong role provenance and no purification of the original soft roles;
independent marker: fixed mixing pmp action, but no likelihood purification;
rolewise section: correct locality, but only trivial hard signs.           (7.10)
```

## 8. Signed rerooting, ordinary limits, and the least-order induction

Write `Mix(d)` for mixing along every integer `d`-tuple whose pairwise
distances tend to infinity.  At a least failed order `r>=3`, choose one bad
row `(n_(m,0),...,n_(m,r-1))`.  Rerooting at any fixed role `j` replaces it
by

```text
p_(m,i)=n_(m,i)-n_(m,j).                                 (8.1)
```

All signed differences are unchanged, so `|p_(m,i)-p_(m,l)|->infinity`;
in particular all nonroot addresses escape.  A finite permutation may put
the roles in chronological order after passing to a subsequence, but no
positivity or monotonicity is needed.  Invariance performs the common
translation.  Minimality makes every proper graph-joining face product.

Sections 1--3 are symmetric in the roles: rerooting the hard parity relation
just writes

```text
z_j=s product_(i!=j)z_i.                                 (8.2)
```

The rectangle and finite-equivalence obstructions apply in every
orientation.  Sections 4 and 7 show that fixed Cartesian products and both
iid-tag induced systems preserve all lower mixing orders already available
at the least order.  Only the Cartesian product is guaranteed to retain the
selected bad order-`r` row; neither renewal construction does so.

All limit orders in this note are ordinary and explicit:

1. fix `r`, the graph subsequence, `N`, every cylinder, and every change of
   measure before taking `m->infinity`;
2. a later `N->infinity` produces the coalition tail (3.4), not one finite
   norm-one reader;
3. finite-cylinder approximation in `T^[infty]` fixes the approximation
   before the time limit;
4. the replica strong law averages in the spatial replica index, not in
   time;
5. Kac's formula and the ergodic theorem for return counts do not replace
   the bridge-conditioned summands (6.8) by Cesaro limits of correlations.

For every finite `r`, the soft law (1.1) has all proper faces product and a
strict top moment `E product_i z_i=rho`.  It is therefore an exact adversary
to any purported measure-theoretic lemma which turns proper faces plus
finite independent replication into a nontrivial hard endpoint.  It is not
asserted here that every such static soft law is an off-diagonal cluster of
one mixing scalar automorphism; a theorem using additional one-orbit
provenance could in principle exclude it.

## 9. Final verdict and the first false inference

The first false inference is

```text
large finite likelihood separation
   => one exact norm-one hard endpoint on a fixed rolewise pmp system.     (9.1)
```

At every fixed `N`, (1.5)--(1.6) give equivalence.  Exact conditioning works
only because its selector already deletes the wrong parity under the product
law, as (1.9) and (5.7) show.  A rolewise selector makes the role signs
constant; a countable tail is coalitional; and a nontrivial invariant density
is impossible.  An arbitrary Kakutani section need not be mixing, as Section
6.2 shows.  The two iid-tag sections for which mixing inheritance is proved
instead replace the prescribed physical addresses by state-dependent renewal
cocycles, while the coalition section hardens only auxiliary simultaneous
tag roles.

The independent-marker construction is the strongest revised fixed-measure
implementation found: it is genuinely fixed, probability preserving,
mixing, signed, and valid at every finite lower order.  Its exact renewal
formula demonstrates that it averages rather than purifies the original bad
row.  Thus replica likelihood tilting plus conditioning/Kakutani inducing
does not supply the missing least-order induction step.  No proof or
counterexample to the unrestricted Rokhlin multiple-mixing problem is
claimed.
