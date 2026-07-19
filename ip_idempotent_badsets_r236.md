# R-236: IP localization, idempotent annihilation, and why bad generators select good block sums

## 0. Question and verdict

Let `(X,mu,T)` be an invertible mixing probability-preserving system and let
`f_0,f_1,f_2 in L^infinity(mu)` be fixed, centered functions.  Put

```text
c(a,b)=int f_0 (T^a f_1)(T^b f_2) dmu,       (a,b) in Z^2.      (1)
```

Suppose that a sequence `v_m=(a_m,b_m)` is fully separated,

```text
delta(v_m):=min(|a_m|,|b_m|,|a_m-b_m|) -> infinity,             (2)
```

and `|c(v_m)|>=eta>0`.  Can positivity, stationarity, and the fact that the
two coordinates are powers of one `T` force a block/IP family of
coordinatewise sums on which `c` remains nonzero?

The answer supplied by the exact IP calculation is **no**.  In fact the
rigorous theorem has the opposite sign.

> **No-bad-IP theorem.**  For every `eta>0`, the level set
> `B_eta={v:|c(v)|>=eta}` contains no proper fully separated IP set.

Consequently, after passing any separated sequence to one of the six fixed
ordering cones, its finite-sums hull has a block-IP subsystem on which

```text
|c(v)|<eta                                                        (3)
```

for every nonempty finite sum.  This holds even if every original generator
has `|c(v_m)|>=eta`.

The proof is exact.  An idempotent ultrafilter supported on separated bad
finite sums would give an idempotent off-diagonal cluster operator.  Mixing
makes its first graph cluster pairwise product, and a second application
makes it fully product.  Idempotency would identify the two, contradicting
the nonzero coefficient.  What is unavailable from the hypothesis is the
idempotent ultrafilter: an arbitrary infinite bad sequence need not be
IP-large.

There are three further boundaries.

* Under ordinary mixing, the full function `c` in (1) really is
  `WAP(Z^2)`.  A root-partition proof using Grothendieck's double-limit
  criterion is included below.  WAP was not assumed.
* The function `c` need not be positive definite, and it need not be a
  unitary/Hilbert matrix coefficient.  The naturally positive Gram kernel
  is not Toeplitz.  An actual Bernoulli correlation outside `B(Z^2)` rules
  out a universal Hilbert lift.
* Even if one grants a stronger positive-definite lift, a dissociated Riesz
  product can have value `alpha` on every superlacunary generator and value
  only `alpha^2` on every two-generator sum.  Thus positivity does not
  preserve a fixed threshold under finite sums.

No counterexample to multiple mixing is constructed.  A genuine mixing
process with the hypothesized infinite bad sequence would already decide the
order-three Rokhlin question negatively.

## 1. Root geometry and coordinatewise finite sums

For `v=(a,b)` use the three root forms

```text
ell_01(v)=a,       ell_02(v)=b,       ell_12(v)=b-a.             (4)
```

They are additive.  The complement of their three kernels has six ordering
cones, corresponding to the six orders of the times `0,a,b`.  From every
sequence satisfying (2), pass to one cone.  On a fixed cone the sign of each
root form is fixed.  Hence, for coordinatewise sums

```text
v_F=sum_(i in F)v_i=(sum_(i in F)a_i, sum_(i in F)b_i),         (5)
```

there is no cancellation in any root:

```text
|ell(v_F)|=sum_(i in F)|ell(v_i)|                               (6)
```

for all three roots.  In particular, if `min F->infinity`, then
`delta(v_F)->infinity` uniformly over all nonempty finite `F` in that tail.
This handles negative times as well as the cone `0<a<b`; no reflection or
unstated positivity assumption is needed.

Call a sequence `(v_i)` **root-proper** if

```text
for every R there is N such that
delta(v_F)>R for every nonempty finite F subset {N,N+1,...}.    (7)
```

Every separated sequence thinned to one ordering cone is root-proper.

## 2. Exact finite-sums statements and their quantifiers

For a sequence `(x_i)` in a commutative semigroup, write

```text
FS(x_i:i>=1)={sum_(i in F)x_i: empty != F subset N finite}.     (8)
```

For finite sets of indices, `F<G` means `max F<min G`.  A block sum
subsystem is

```text
y_k=sum_(i in F_k)x_i,       F_1<F_2<... .                      (9)
```

The precise Ramsey input is the following.

> **Infinite finite-sums theorem.**  For every positive integer `r`, every
> commutative semigroup `S`, every sequence `(x_i)` in `S`, and every map
> `chi:S->[r]`, there are nonempty blocks `F_1<F_2<...` such that
> `chi(sum_(k in K)y_k)` has one constant value for every nonempty finite
> `K`, where `y_k` is defined by (9).

The finite form has equally explicit quantifiers.

> **Finite finite-sums theorem.**  For every `r,k>=1` there is an integer
> `N=FU(r,k)` such that, for every commutative semigroup `S`, every
> `x_1,...,x_N in S`, and every `r`-coloring of `S`, there are nonempty
> blocks `F_1<...<F_k subset [N]` for which all `2^k-1` nonempty sums of the
> corresponding block sums have the same color.

This follows by coloring the nonempty finite subsets of `[N]` by the color
of their `x`-sum and applying the finite-unions theorem.  Collisions between
semigroup sums cause no problem because the coloring is pulled back from
`S`.

Neither theorem chooses a prescribed color.  In particular, knowing that
all singleton generators are red does not imply that the monochromatic
finite-sums subsystem is red.  Section 6 gives sharp examples where it must
be blue.

## 3. IP sets and idempotent ultrafilters

We use one standard equivalence, with the needed tail clause made explicit.

> **IP/idempotent lemma.**  If `FS(x_i) subset A` in a discrete commutative
> semigroup, then there is an idempotent ultrafilter `p` such that
> `FS(x_i:i>=N) in p` for every `N`, and hence `A in p`.  Conversely, if
> `A` belongs to an idempotent ultrafilter, then `A` contains an IP set.

Here is the forward proof.  Put `A_N=FS(x_i:i>=N)` and

```text
K=intersection_N closure(A_N) subset beta S.                    (10)
```

It is nonempty and compact.  It is a subsemigroup: if `p,q in K` and
`x in A_N` has last used index `m`, then

```text
A_(m+1) subset -x+A_N.                                         (11)
```

Since every tail belongs to `q`, the set of `x` for which
`-x+A_N in q` contains `A_N` and belongs to `p`.  Thus `A_N in p+q` for
every `N`.  Ellis's compact-semigroup lemma supplies an idempotent in `K`.

For the converse, if `p+p=p` and `A in p`, then

```text
A^*={x in A:-x+A in p} in p.                                   (12)
```

Idempotency also gives `-x+A^* in p` for every `x in A^*`: expand the
definition of `A^*` once more and use `p+p=p`.  Choose `x_1 in A^*` and
recursively choose `x_n` in the intersection of `A^*` and all
`-x_F+A^*` for previous finite sums `x_F`.  Every new finite sum remains in
`A`.

An arbitrary infinite set belongs to a nonprincipal ultrafilter, but it need
not belong to an idempotent.  That distinction is the whole issue here.

## 4. The exact two-step annihilation lemma

Let `J_3(T)` be the compact space of diagonally invariant threefold
self-couplings of `mu`.  For `v=(a,b)` define

```text
R_v lambda=(Id,T^a,T^b)_*lambda.                               (13)
```

Then `R_vR_w=R_(v+w)` exactly.  For an ultrafilter `p`, compactness defines

```text
R_p lambda = p-lim_v R_v lambda,                               (14)
```

and the definition of ultrafilter addition gives

```text
R_(p+q)=R_pR_q.                                                 (15)
```

### 4.1 First step: a separated graph cluster is pairwise product

Let `Delta` be the diagonal coupling and suppose `p` contains
`{v:delta(v)>R}` for every `R`.  Every two-coordinate marginal of
`lambda=R_pDelta` is product.  For example,

```text
int g(x_0)h(x_1) d(R_vDelta)=int g T^a h dmu -> int g int h,    (16)
```

and the other two marginals use `b` and `b-a`.  This uses exactly ordinary
mixing.

### 4.2 Second step: a pairwise-product coupling is killed

Let `lambda` have all pair marginals product.  For bounded `g_0,g_1,g_2`,
conditional expectation relative to coordinates `(1,2)` gives a contraction

```text
V_lambda:L^2(mu^2)->L^2(mu)                                    (17)
```

such that

```text
int g_0(x_0)g_1(T^a x_1)g_2(T^b x_2) dlambda
 = <conjugate(g_0),V_lambda(U^a g_1 tensor U^b g_2)>.           (18)
```

The `(1,2)` marginal is `mu^2`.  If `|a|,|b|->infinity`, then

```text
U^a g_1 tensor U^b g_2 -> (int g_1)(int g_2) 1 tensor 1        (19)
```

weakly in `L^2(mu^2)`: test on elementary tensors and apply mixing in each
factor.  Since the `(0,1)` and `(0,2)` marginals are also product and
`V_lambda 1=1`, (18) tends to the product of the three means.  Therefore

```text
R_p lambda=mu^3                                                   (20)
```

for every root-proper ultrafilter `p`.

The same proof handles an escaping configuration with a fixed internal
cluster.  Partition `{0,1,2}` by bounded time differences, let `A` be the
block containing coordinate zero and `B=A^c`, translate the common fixed
offsets in `A` to constants, and use the contraction
`L^2(mu^B)->L^2(mu^A)`.  Because every proper marginal of a pure coupling is
product, the tensor in the `B` coordinates converges weakly to its constant
mean.  This is the form used in the WAP proof below.

## 5. No separated bad IP set

We can now prove the main structural theorem.

> **Theorem 5.1.**  Let `T` be mixing and let the three `f_i` be centered and
> bounded.  For every `eta>0`, there is no root-proper sequence `(v_i)` such
> that
> ```text
> |c(v_F)|>=eta
> ```
> for every nonempty finite `F`.

**Proof.**  If such a sequence existed, the IP/idempotent lemma would give
an idempotent `p` containing every finite-sums tail.  Root properness makes
`p` separated in all three roots.  Put

```text
lambda=R_pDelta.                                                (21)
```

By Section 4.1, `lambda` is pairwise product.  Idempotency and (15) say

```text
R_p lambda=R_pR_pDelta=R_(p+p)Delta=R_pDelta=lambda.            (22)
```

Section 4.2 instead says `R_p lambda=mu^3`.  Hence `lambda=mu^3`, and

```text
p-lim_v c(v)=int f_0 int f_1 int f_2=0.                         (23)
```

But the closed set `{z:|z|>=eta}` contains every `c(v)` on a member of `p`,
so it must contain the ultrafilter limit in (23), a contradiction.  QED.

This proof does not use a phase choice.  The modulus condition passes
directly through an ultrafilter limit.

### 5.1 The strongest unconditional block conclusion

Apply the infinite finite-sums theorem to a root-proper sequence `(v_i)`,
coloring `v_F` red when `|c(v_F)|>=eta` and blue otherwise.  It produces a
block sequence whose whole FS set is monochromatic.  Theorem 5.1 excludes
red.  Therefore:

> **Theorem 5.2 (IP-small block subsystem).**  For every root-proper
> sequence `(v_i)` and every `eta>0`, there are finite nonempty blocks
> `F_1<F_2<...` such that, with `w_k=sum_(i in F_k)v_i`,
> ```text
> |c(sum_(k in K)w_k)|<eta
> ```
> for every nonempty finite `K`.

If all original `v_i` are bad, the selected `w_k` cannot be singleton
blocks.  The theorem supplies good **block sums**, not a good subsequence and
not a contradiction to the original bad values.

There is no universal finite-stage analogue with a quantitative `N` coming
from qualitative mixing.  Arbitrarily large finite patterns can lie below
the relevant mixing scale, and finite-range Markov/Gibbs models realize any
fixed finite collection of sufficiently small compatible Walsh moments.
Theorem 5.2 is an infinite compactness/Ramsey statement with no rate.

## 6. Why bad generators need not be IP-large

### 6.1 Red powers of two

Color a positive integer red exactly when it is a power of two.  The
sequence `x_i=2^i` consists entirely of red generators, but

```text
2^i+2^j
```

is blue whenever `i!=j`.  Thus the red set contains no two-generator FS
pattern.  The blue set explicitly contains an IP set: take

```text
y_k=3*2^(2k)=2^(2k)+2^(2k+1).                                  (24)
```

Distinct binary blocks never carry, so every nonempty finite sum of the
`y_k` has at least two `1` bits and is blue.

This coloring is the exact logical model of the failed inference

```text
all generators bad  =>  a bad finite-sums subsystem.            (25)
```

### 6.2 AP rows

Embed the same example into fully separated arithmetic-progression rows:

```text
v_i=(2^i,2^(i+1)).                                              (26)
```

The three times are `(0,2^i,2*2^i)`.  Coordinatewise sums remain on the AP
line `b=2a`, but a sum of two distinct rows is not one of the listed rows.
Closure of the **shape class** under addition says nothing about the color
or the value of `c` at the new row.

If, much more strongly, a bad level set contained every sufficiently large
point `(n,2n)`, then choosing a superincreasing sequence of `n` would put a
proper IP set inside the bad level set, and Theorem 5.1 would contradict it.
The distinction is tail largeness on the AP ray versus one arbitrary bad AP
subsequence.

### 6.3 Globally Sidon and superlacunary rows

Choose positive integers `h_j` with

```text
h_(j+1)>10 sum_(i<=j)h_i
```

and rows

```text
v_m=(h_(2m),h_(2m+1)).                                        (27)
```

Every root escapes, all signed finite sums have unique support, and in
particular the row set is globally Sidon and sum-free.  No coordinatewise
sum of two distinct listed rows is another listed row.  Superlacunarity
removes additive collisions; it does not manufacture information about
`c(v_i+v_j)`.

### 6.4 Negative times

The examples survive in every ordering cone.  For instance

```text
(-2^i,2^i),       (-2^(i+1),-2^i),       (2^(i+1),-2^i)        (28)
```

give three different sign/order types.  Within each fixed cone the three
root signs are constant and (6) holds, so finite sums remain separated.
Reflection or permutation does not turn an arbitrary bad sequence into an
IP-large set.

## 7. The correlation is WAP, but not for a formal Hilbert reason

The idempotent proof above did not need a global scalar WAP theorem.  Since
the proposed route often assumes one, we prove the exact statement and
record its limitations.

### 7.1 Root-partition proof of joint WAP

> **Theorem 7.1.**  If `T` is mixing, then the function `c` in (1) belongs
> to `WAP(Z^2)`.

**Proof.**  By Grothendieck's criterion, take two sequences `g_i,h_j in
Z^2` for which both iterated limits of

```text
c(g_i+h_j)                                                     (29)
```

exist.  Passing to subsequences preserves them.  For each sequence, pass
again until each of its three root differences is either eventually a fixed
integer or tends to infinity in modulus.  These relations partition the
three time labels `{0,1,2}` into blocks of bounded mutual difference.

There are only three partition types.

1. A one-block partition means the sequence is eventually fixed.  The two
   iterated limits are then tautologically equal.
2. A two-block partition has one singleton block.  For each fixed value of
   the other sequence, mixing factors the two remote fixed-shape blocks.
   The singleton contributes the mean of one centered `f_i`, so that inner
   limit is zero.  If the other sequence is fully separated, take its graph
   cluster first; all pair marginals are product, and the general pure
   version of Section 4.2 kills the remaining escaping two-block
   configuration.  If both have two blocks, the same direct factorization
   applies in either order.
3. If both partitions are discrete, take a cluster `lambda` of
   `R_(h_j)Delta`.  Mixing makes all of its pair marginals product.  For
   fixed `i`, the inner limit in (29) is evaluation on `R_(g_i)lambda`, and
   Section 4.2 makes the outer limit zero.  Reversing `g` and `h` gives zero
   as well.

These cases exhaust all possibilities, including arbitrary signs, and the
double limits agree.  QED.

For noncentered functions the same partition proof gives the same product of
the fixed within-block correlations in both orders.  Centering merely makes
the order-three statement transparent.

### 7.2 What the unconditional tensor coefficient really is

Let `H=L^2(mu)` and let

```text
E=H tensor_pi H                                                   (30)
```

be the projective tensor product.  The same generator gives an isometric
`Z^2` representation

```text
Pi(a,b)=U^a tensor U^b
```

on `E`.  The diagonal multiplication functional

```text
Lambda(g tensor h)=int f_0gh dmu                                (31)
```

is bounded because

```text
|Lambda(g tensor h)|<=||f_0||_infinity||g||_2||h||_2.
```

Thus

```text
c(a,b)=Lambda(Pi(a,b)(f_1 tensor f_2)).                         (32)
```

This is a Banach coefficient, but `H tensor_pi H` is trace-class geometry,
not a Hilbert tensor product and generally not reflexive.  The diagonal
functional (31) is not bounded on `H tensor_2 H` in an atomless system.
Hence (32) is not a Fourier--Stieltjes or WAP proof.  The WAP conclusion
uses mixing through Theorem 7.1.

### 7.3 The obvious Gram kernel is not Toeplitz

Put

```text
H_(a,b)=U^a f_1 U^b f_2,
K(v,w)=<H_v,H_w>.                                               (33)
```

Every finite matrix `(K(v_i,v_j))` is PSD.  But in general

```text
K(v+h,w+h) != K(v,w)                                           (34)
```

when `h=(p,q)` has `p!=q`: shifting the two factors by different powers is
not one common unitary on their pointwise product.  Only the diagonal shift
`h=(t,t)` is automatically unitary.  Therefore `K` is not of the form
`phi(w-v)` on `Z^2`, and it does not make `c` positive definite.

### 7.4 An actual Bernoulli correlation that is not positive definite

Let `(xi_n)` be iid fair signs and let `T` be their two-sided Bernoulli
shift.  Fix distinct nonzero integers `A,B` and take

```text
f_0=xi_Axi_B,       f_1=f_2=xi_0.                               (35)
```

All three are centered and bounded.  Walsh cancellation gives

```text
c(a,b)=1 if (a,b)=(A,B) or (B,A), and 0 otherwise.              (36)
```

In particular `c(0,0)=0` but `c(A,B)=1`.  A positive-definite function with
value zero at the identity is identically zero, by its `2 by 2` principal
minors.  Thus even genuine scalar Bernoulli origin does not make `c`
positive definite.  The example is finitely supported and hence WAP; it
separates the two notions cleanly.

### 7.5 No universal unitary matrix-coefficient lift

There is a stronger genuine Bernoulli audit (R-230): one fixed two-sided
Bernoulli shift and fixed centered bounded `F_0,F_1,F_2` have a correlation

```text
C in c_0(Z^2) but C notin B(Z^2).                               (37)
```

Its construction glues damped regenerative chirps

```text
q_k^(diam{0,n,m}) 1_(n-k=2m) e(alpha m^2)                      (38)
```

on disjoint oblique cosets.  Each damped piece is in `l^1`, while their
Fourier--Stieltjes norms are chosen to diverge after weighting; coset
restriction recovers those divergent norms.  Disjoint supports and weights
tending to zero give `C in c_0`.

Since a scalar entry of any fixed unitary/Hilbert coefficient is in
`B(Z^2)`, (37) rules out a universal Hilbert, finite-matrix, or fixed-entry
operator-valued lift of `c`.  It does not contradict Theorem 7.1:
`c_0(Z^2) subset WAP(Z^2)`.  It also has no fixed-height escaping bad
sequence, so it is an audit of the proposed lift, not of the Rokhlin
conjecture.

## 8. Positive definiteness still does not select a bad IP family

The next construction grants more positivity than (1) possesses.

Fix `0<alpha<1/2` and the AP frequency rows

```text
v_j=(4^j,2*4^j) in Z^2.                                       (39)
```

On the dual torus define the finite Riesz products

```text
P_N(z)=product_(j=1)^N
       (1+alpha chi_(v_j)(z)+alpha conjugate(chi_(v_j)(z))).   (40)
```

Every factor is nonnegative.  The frequencies are dissociated: if the
largest nonzero digit in a relation has index `J`, then

```text
4^J > 2 sum_(j<J)4^j,                                         (41)
```

so even a relation with digits in `{-2,-1,0,1,2}` is impossible.  Hence
`int P_N=1`, the Fourier coefficients stabilize, and a weak-star limit
probability measure `nu` has

```text
nuhat(sum_j epsilon_jv_j)=alpha^|{j:epsilon_j!=0}|
```

for every finite `epsilon_j in {-1,0,1}`, and coefficient zero elsewhere.
Thus

```text
phi(g)=nuhat(g)                                                 (42)
```

is a positive-definite, hence WAP, function on `Z^2` satisfying

```text
phi(v_j)=alpha,
phi(v_i+v_j)=alpha^2  (i!=j).                                  (43)
```

Choose a threshold `tau` with

```text
alpha^2<tau<alpha.                                              (44)
```

All generators are `tau`-bad and every two-generator sum is good.  In the
positive AP cone the `tau`-level set consists only of the individual
generators, so it contains no proper IP set.  More globally it is
`{0} union {+-v_j}` and contains no proper IP sequence of length three.

This example also satisfies the formal lower-order root tests.  Its Fourier
support lies on `b=2a`, so for every fixed coset of `a=0`, `b=0`, or `a=b`,
the coefficient is eventually exactly zero.  The spikes `(4^j,2*4^j)` are
fully separated.

If `q` is a nonprincipal ultrafilter on the positive generators, then

```text
phi(q)=alpha,       phi(q+q)=alpha^2,
phi(q+...+q)=alpha^k  (k summands).                             (45)
```

The iterated ultrafilter automatically avoids the finitely many repeated
indices.  The intersection of the closures of the power tails
`{q^k:k>=N}` is a compact subsemigroup and contains an idempotent.  Since
`alpha^k->0`, every cluster of those power tails has `phi`-value zero.  Thus
one may choose an idempotent at value zero; it does not retain `phi(q)`.
This is an explicit positive-definite model of the
transient-versus-idempotent gap.

The Riesz product is not asserted to be a scalar triple correlation of a
mixing `Z`-action.  Such a realization with the fixed-height separated
spikes would itself be a counterexample.  Its purpose is sharper: even a
global positive-definite lift plus exact root-direction vanishing does not
prove the finite-sums selection step.

## 9. Primitive scalar Markov audit

The fixed-filter model gives the corresponding genuine scalar warning.
Fix arbitrary `0<a<b` and `0<rho<1`.  Let the centered fair-sign process be
the stationary primitive chain

```text
X_(n+b)=X_nX_(n+a)epsilon_n,
E epsilon_n=rho,                                               (46)
```

where the checks `(epsilon_n)` are iid.  The uniform law on `b` consecutive
coordinates is invariant, both appended signs have positive probability,
and the state chain is irreducible and aperiodic.  It is therefore mixing of
all orders.  With `f_0=f_1=f_2=X_0`,

```text
c(a,b)=rho.                                                     (47)
```

Every sign sequence obeys the exact check identity

```text
C_(2a,2b)(n)
 =C_(a,b)(n)C_(a,b)(n+a)C_(a,b)(n+b).                          (48)
```

For (46), the right side is a product of three distinct iid check noises,
so

```text
c(2a,2b)=rho^3.                                                 (49)
```

Choosing `rho^3<tau<rho` makes the original filter bad and its coordinate
double good.  Thus genuine stationarity, scalar one-generator origin,
mixing, and positivity do not even give a scale-free inequality preserving
badness under `v->2v`.  The model has one fixed filter rather than an
infinite escaping family, so it is a local obstruction, not a
counterexample.

For any fixed finite list of distinct filters and finite sums, the
finite-range Walsh Gibbs moment map has identity derivative at fair iid:

```text
sum_n E_0[chi_A chi_(B+n)]
 =1 if A is a translate of B, and 0 otherwise.                 (50)
```

The inverse function theorem therefore realizes sufficiently small finite
target moments, including nonzero generator coefficients and zero listed
sum coefficients, in a genuine primitive finite-state chain.  The allowed
size may shrink with the list; this does not refute a hypothetical uniform
fixed-`eta` theorem, but it proves that no finite formal moment identity is
the missing selection principle.

## 10. Diagonal badness versus iterated addition

Let a separated bad sequence converge to a cluster point `q` in the WAP
compactification.  Theorem 7.1 ensures that `c(q)` is well defined and may
be nonzero.  The product `q^2` means the **iterated** limit

```text
lim_i lim_j c(v_i+v_j),                                       (51)
```

not the coupled diagonal `lim_i c(2v_i)` and not `lim_i c(v_i)`.  The
two-step annihilation calculation gives `c(q^2)=0` for centered functions.
This is perfectly compatible with `c(q)!=0`: `q` is a transient, not an
idempotent.

Ellis's theorem supplies an idempotent somewhere in a closed compact
subsemigroup, but it does not say that the idempotent remains in the original
bad level set.  The Riesz calculation (45) makes the loss quantitative.
Only if the bad set itself is IP-large can the IP/idempotent lemma choose an
idempotent that retains badness, and Theorem 5.1 then gives a contradiction.

This also explains why applying the finite-sums theorem to the red/blue
coloring of `FS(v_i)` cannot close the proof.  It produces a monochromatic
block subsystem; the analytic theorem forces that subsystem to be blue.
Nothing returns its block sums to the original red diagonal.

## 11. Exact status of the route

The rigorous implications are

```text
mixing
  => c is WAP
  => every separated cluster can be multiplied in iterated order;

separated bad IP family
  => bad idempotent cluster
  => pairwise-product and idempotent
  => product by a second mixing step
  => contradiction;

arbitrary separated bad generators
  => no bad IP conclusion
  => a good block-IP subsystem instead.
```

To turn the original bad sequence into a contradiction, a new theorem would
have to prove one of the following origin-sensitive assertions:

* the bad level set, not merely its ambient FS hull, belongs to an
  idempotent ultrafilter;
* badness survives a block-sum operation of unbounded length with a fixed
  threshold;
* the diagonal cluster `q` and an idempotent in its generated compact
  semigroup have the same nonzero evaluation; or
* a bounded Hilbert/positive-definite lift has an additional multiplicative
  law excluding the Riesz attenuation `alpha->alpha^2`.

None follows from positivity, stationarity, WAP, or the one-generator power
identity alone.  The first three are diagonal-to-iterated promotion
statements of the same strength as the unresolved mixing step; the fourth
requires structure that actual Bernoulli correlations need not possess.

## 12. Claims deliberately not made

* An arbitrary bad set is not assumed to be IP, central, piecewise
  syndetic, or a member of an idempotent.
* Hindman's theorem is not used to prescribe the bad color.
* The naturally PSD Gram kernel is not called a Toeplitz positive-definite
  function.
* The projective tensor coefficient is not called a Hilbert coefficient.
* Joint WAP is proved from mixing; it is not inferred from separate WAP.
* The Riesz product is a functional obstruction, not a scalar mixing
  counterexample.
* The primitive Markov recurrence realizes one fixed filter, not infinitely
  many escaping bad filters.
* Coupled diagonal limits are not replaced by Arens/ultrafilter iterated
  products.

These distinctions locate the exact gap: the existing bad diagonal may be
transient, while every idempotent direction is already annihilated by
twofold mixing.
