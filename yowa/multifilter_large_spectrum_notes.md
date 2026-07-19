# R-084: simultaneous Laurent spectra, pressure cycles, and the finite-family trap

## 0. Scope and verdict

Let

```text
Lambda=F_2[u,u^(-1)],
chi_p(x)=(-1)^((Phi_p x)_0),
muhat(p)=E_mu chi_p.
```

This branch asks whether one fixed stationary finite-alphabet process can
have a uniformly nonzero Fourier coefficient on many complete translation
orbits of moving Laurent filters.  It is deliberately a *multi-filter*
question: the one-filter pressure calculation is already sharp in R-064.

There are four exact conclusions.

1. A finite-volume entropy/Chang inequality says that `s` linearly
   independent characters of bias at least `rho` cost at least

   ```text
   s c(rho),  c(rho)=log 2-H_2((1+rho)/2),             (0.1)
   ```

   units of entropy.  For `K` complete Laurent translation orbits, however,
   their joint rank is only one source bit per site.  The result is exactly
   the one-filter entropy cap and does not grow with `K`.

2. The pressure of a sum of characters has an exact high-temperature
   expansion in the weight enumerator of the linear cycle code.  For
   Laurent rows this cycle code contains the Koszul relation

   ```text
   (p_j in row i)+(p_i in row j)=0                    (0.2)
   ```

   of row-coordinate weight at most `2r`, regardless of Sidon or
   hyperforest geometry of the original sites.  Thus the interactions are
   never a large independent family.

3. The strongest adversarial theorem is finite but fully simultaneous.  For
   every finite family `p_1,...,p_K` and every `lambda>0`, the one-dimensional
   Gibbs equilibrium for

   ```text
   lambda sum_(j<=K) chi_(p_j)                         (0.3)
   ```

   is a mixing finite-state process and satisfies

   ```text
   muhat(p_j)>=1-(log 2)/lambda  for every j.           (0.4)
   ```

   If `d=gcd(p_1,...,p_K)` is a nonunit, the same process is centered and in
   fact has `muhat(q)=0` for every `q` outside `(d)`.  Applied to finite
   prefixes of a Frobenius trinomial family, this gives exact vanishing of
   every proper subrow together with top bias arbitrarily close to one.
   The Gibbs measure depends on the finite family.  Consequently no theorem
   based on a fixed, however large, value of `K` can close the problem.

4. A bounded Laurent certificate does give a genuine quantitative
   conclusion.  If `C` translated biased checks multiply to a two-endpoint
   character whose gap tends to infinity, twofold mixing forces

   ```text
   |rho|<=1-1/C.                                      (0.5)
   ```

   For `1+u^N+u^(2N)` there is a two-check certificate, so persistent bias
   is at most `1/2`.  There is no scale-free bound on `C` for arbitrary
   separated filters; R-071's squarefree boundary construction gives the
   exact opposing algebraic ledger.

The first unresolved assertion is therefore an infinite-family compactness
principle which retains *mixing of one fixed measure* while turning the
pressure-cycle mass into a bounded proper or binomial character.  Finite
Gibbs measures, finite cyclic restrictions, entropy rate, and ordinary
Boolean large-spectrum estimates do not have this property.  This is a
precise gap, not an invocation of uniform mixing.

All logarithms are natural.  Put

```text
H_2(t)=-t log t-(1-t)log(1-t).                        (0.6)
```

Negative Laurent exponents are removed by a common monomial normalization;
none of the arguments depends on the absolute origin.

## 1. The exact entropy/large-spectrum inequality

We first isolate the only general entropy statement supplied by a large
Fourier spectrum.

### Lemma 1.1 (entropy-Chang bound on a finite cube)

Let `nu` be a probability measure on `F_2^L`.  Let
`a_1,...,a_s` be linearly independent nonzero characters and suppose

```text
|nuhat(a_i)|>=rho,  0<=rho<=1.                        (1.1)
```

Then

```text
L log 2-H(nu)>=s c(rho),
c(rho)=log 2-H_2((1+rho)/2).                          (1.2)
```

#### Proof

The map

```text
x |-> (<a_1,x>,...,<a_s,x>)                           (1.3)
```

is onto `F_2^s`, and each fiber has `2^(L-s)` elements.  If `Z_i` is the
corresponding sign, then

```text
H(nu)<=H(Z_1,...,Z_s)+(L-s)log 2
     <=sum_i H(Z_i)+(L-s)log 2
     <=s H_2((1+rho)/2)+(L-s)log 2.                  (1.4)
```

The last inequality uses the symmetry and monotonicity of binary entropy as
the absolute mean moves away from zero.  Rearranging gives (1.2).  QED.

This is an entropy form of the independent-spectrum part of Chang's lemma;
it needs neither an `L^infinity` density nor a support-density hypothesis.
It is also sharp for independent biased coordinates.

### Corollary 1.2 (many translated filters still cost one source)

Fix nonzero Laurent polynomials `p_1,...,p_K`, normalized into `[0,D]`, and
suppose a stationary sign process satisfies

```text
|muhat(p_j)|>=rho  for every j.                       (1.5)
```

For `0<=t<N`, regard the characters `u^t p_j` as linear forms on the input
block `[0,N+D)`.  If `s_N` is the rank of their union, then

```text
N<=s_N<=N+D                                           (1.6)
```

and

```text
H(X_[0,N+D))<=(N+D)log 2-s_N c(rho).                 (1.7)
```

In particular

```text
h(mu)<=log 2-c(rho)=H_2((1+rho)/2).                  (1.8)
```

#### Proof

The `N` shifts of any one nonzero `p_j` are linearly independent in the
Laurent domain, giving the lower rank bound; the ambient block dimension
gives the upper one.  Stationarity gives (1.1) for every displayed
translate, so Lemma 1.1 applied to a basis of their span gives (1.7).
Let `N` tend to infinity with the finite family, hence `D`, fixed.  QED.

There is no `K` in (1.8).  This is not a weakness of the proof.  Section 4
shows that all rows are deterministic finite-cellular transforms of a
single common source.  In particular, after the usual Pinsker localization
to entropy zero, (1.8) is vacuous.

### 1.3 Parseval and level inequalities do not repair the rank loss

For completeness, the unrestricted finite-cube Parseval ledger is

```text
sum_a |nuhat(a)|^2=2^L sum_x nu(x)^2.                (1.9)
```

Thus the number of coefficients at least `rho` is bounded by a Renyi-2
quantity which may be exponential in `L`.  A zero-entropy block law can
have the right side essentially `2^L`.  Standard fixed-level inequalities
also depend on a density or an `L^p` norm of the block density; in the
present setting its logarithm can be of order `L`.  They therefore allow
linearly many, and often polynomially many, fixed-weight large coefficients.

The simplest one-measure audit is iid biased input: if `EX_0=beta!=0`, then

```text
muhat(sum_(a in A)u^a)=beta^|A|                       (1.10)
```

for *every* finite set `A`, including infinitely many separated filters and
all translates.  This process is mixing.  It violates the centered proper-
subrow hypotheses, and precisely shows why a Boolean large-spectrum theorem
which ignores those hypotheses cannot help.

## 2. Exact pressure of a character family

Let `a_1,...,a_M` be nonzero characters on `F_2^L` and let

```text
C={c in F_2^M: sum_i c_i a_i=0}                       (2.1)
```

be their binary cycle code.

### Lemma 2.1 (cycle-enumerator formula)

For arbitrary real `lambda_i`,

```text
E_Haar exp(sum_i lambda_i chi_(a_i))
 =product_i cosh(lambda_i)
  sum_(c in C) product_(i:c_i=1)tanh(lambda_i).       (2.2)
```

In particular, for a common nonnegative `lambda`, with `t=tanh(lambda)`,

```text
log E_Haar exp(lambda sum_i chi_(a_i))
 =M log cosh(lambda)+log W_C(t),
W_C(t)=sum_(c in C)t^|c|.                             (2.3)
```

#### Proof

Expand each factor as

```text
exp(lambda_i chi_i)=cosh(lambda_i)(1+tanh(lambda_i)chi_i).  (2.4)
```

The Haar integral of a product of characters is zero unless their sum is
the zero character, when it is one.  The surviving subsets are exactly
`C`.  QED.

### Corollary 2.2 (bias forces weighted cycle mass)

If a probability `nu` on `F_2^L` satisfies

```text
E_nu chi_(a_i)>=rho>0  for all i,                     (2.5)
```

then

```text
D(nu||Haar)>=M c(rho)-log W_C(rho).                  (2.6)
```

Consequently

```text
log W_C(rho)>=M c(rho)-L log 2.                       (2.7)
```

#### Proof

The entropy variational inequality gives, for every `lambda>=0`,

```text
D(nu||Haar)
 >=lambda M rho-log E_Haar exp(lambda sum_i chi_i).   (2.8)
```

Use (2.3) and choose `lambda=atanh(rho)`.  Then
`lambda rho-log cosh(lambda)=c(rho)`.  Finally
`D(nu||Haar)<=L log 2`.  QED.

Thus a genuinely independent collection would impose a linear entropy cost.
For Laurent translation families, (2.7) instead detects a very large
algebraic cycle space.

### 2.3 Laurent cycles and the universal Koszul obstruction

Index the characters by `(j,t)` and set `a_(j,t)=u^t p_j`.  A cycle is a
tuple of finite Laurent selectors `(q_1,...,q_K)` satisfying

```text
sum_j q_j p_j=0.                                      (2.9)
```

For every pair `i!=j` and every translation `a`,

```text
q_i=u^a p_j,  q_j=u^a p_i,  q_l=0 otherwise          (2.10)
```

is a cycle because the two products `p_i p_j` cancel in characteristic
two.  If every `p_j` has weight `r`, (2.10) has row-coordinate weight at
most `2r`.  This remains true when the original supports are Sidon,
superlacunary, or form a hyperforest: those notions concern input vertices,
whereas (2.10) is a relation between the two output rows.

If all spans are at most `D`, translations of (2.10) spaced by more than
`D` have disjoint row-coordinate support.  In a cyclic window of length
`L`, this gives at least `floor(L/(D+1))` disjoint cycles and therefore

```text
W_C(t)>=(1+t^(2r))^floor(L/(D+1)),  0<=t<=1.          (2.11)
```

The bound is explicit but its per-site contribution is only order `1/D`.
It disappears along moving superlacunary spans.  At large `lambda`, where
`t` is close to one, high-weight cycles also contribute and girth estimates
cannot give a span-free pressure bound.

## 3. Finite cyclic rank and the wraparound audit

Let

```text
R_L=F_2[u]/(u^L-1)                                   (3.1)
```

and include all `L` cyclic translates of `p_1,...,p_K`.  Put

```text
g_L=gcd(u^L-1,p_1,...,p_K).                           (3.2)
```

### Lemma 3.1 (exact cyclic rank)

The span of all cyclic row characters is the ideal `(g_L)` in `R_L` and
has dimension

```text
rank_L=L-deg(g_L).                                    (3.3)
```

Hence the cycle-code dimension is

```text
K L-rank_L=(K-1)L+deg(g_L).                           (3.4)
```

#### Proof

The image of the convolution map
`R_L^K -> R_L`, `(q_j)|->sum_j q_jp_j`, is the ideal generated by the
displayed polynomials and `u^L-1`; its monic generator is `g_L`.  The
residues `g_L,u g_L,...,u^(L-deg g_L-1)g_L` form a basis of this ideal.
Rank-nullity gives (3.4).  QED.

For a fixed finite family of span at most `D`, `deg g_L<=D`, so the source
rank is `L-O(D)` and its density tends to one.  A positive-density cyclic
rank defect can occur only when the filter span is comparable with `L`.
But transferring a stationary line process to the cyclic quotient without
changing most displayed checks requires `L` much larger than that span.
Choosing `L` comparable to the moving span silently makes the wrap boundary
a positive fraction of the sample.  Thus cyclic roots do not yield a fixed
compact factor in the legitimate no-wrap limit.

## 4. Gcd normalization is a dependent-noise representation

Let `d=gcd(p_1,...,p_K)` and write `p_j=d s_j`, so
`gcd(s_1,...,s_K)=1`.  Choose Bezout polynomials `a_j` with

```text
sum_j a_j s_j=1.                                      (4.1)
```

For an arbitrary input process define

```text
Z=Phi_d X,  Y^j=Phi_(p_j)X=Phi_(s_j)Z.               (4.2)
```

Then (4.1) gives the exact reconstruction

```text
Z=product_(j) Phi_(a_j)Y^j                            (4.3)
```

in sign notation.  Thus the joint row process is measurably and
cellularly isomorphic to the *one* common noise process `Z`.  Since every
nonzero one-dimensional Laurent map is finite-to-one,

```text
h(Y^1,...,Y^K)=h(Z)=h(X),
h(Y^j)=h(X) for every j.                              (4.4)
```

There is no entropy increment when another filter is adjoined.  Algebraic
rank one per site and complete dependent-noise reuse are the same fact.

For a countable family, the global gcd is attained by a finite subfamily
because `Lambda` is a PID.  This still does not stabilize the *tail* gcd.
For example, if

```text
p_m(u)=p_0(u^(2^m))=p_0(u)^(2^m),                     (4.5)
```

then the tail gcd beginning at `M` is `p_M`, whose span diverges.  Dividing
by the global gcd transfers the moving correlation to increasingly
complicated quotient filters; it does not create independent noise or a
compact factor.

## 5. A simultaneous mixing Gibbs adversary for every finite family

This is the main finite-family audit.

### Theorem 5.1 (all finite filters can be strongly biased at once)

Fix nonzero Laurent polynomials `p_1,...,p_K` and `lambda>0`.  On the full
binary shift let `mu_(P,lambda)` be the equilibrium state for the
finite-range potential

```text
phi(x)=lambda sum_(j=1)^K chi_(p_j)(x).               (5.1)
```

Then:

1. `mu_(P,lambda)` is a mixing finite-state Markov process after a finite
   block recoding;
2. for every `j`,

   ```text
   muhat_(P,lambda)(p_j)>=1-(log 2)/lambda;            (5.2)
   ```

3. if `d=gcd(p_1,...,p_K)`, then

   ```text
   muhat_(P,lambda)(q)=0  whenever q notin (d).        (5.3)
   ```

#### Proof

Normalize all supports into one interval `[0,D]`.  The transfer matrix on
length-`D` words has the de-Bruijn transition graph and strictly positive
weights on every allowed edge.  This matrix is primitive.  Perron--Frobenius
therefore gives a unique equilibrium Markov chain, and primitivity gives
mixing.

Let `b_j=muhat(p_j)` and let `P(phi)` denote pressure.  The all-zero bit
configuration has every sign check equal to `+1`, hence

```text
P(phi)>=lambda K.                                    (5.4)
```

At equilibrium,

```text
P(phi)=h(mu)+lambda sum_j b_j.                        (5.5)
```

Since `h(mu)<=log 2` and every `b_j<=1`, (5.4)--(5.5) give

```text
sum_j(1-b_j)<=h(mu)/lambda<=(log 2)/lambda.           (5.6)
```

Each summand is nonnegative, proving (5.2).

For (5.3), let

```text
H=intersection_j ker Phi_(p_j)                        (5.7)
```

and let `eta_H` be Haar measure on this compact shift-invariant group.  If
`X` has law `mu` and `V` is an independent `eta_H` variable, then
`phi(X+V)=phi(X)`.  Moreover

```text
h(X+V)>=h(X+V | V)=h(X).                              (5.8)
```

Thus `mu*eta_H` is another equilibrium state.  Uniqueness gives
`mu*eta_H=mu`.  Fourier transformation now shows that `muhat(q)=0` unless
`q` lies in `H^perp`.  Pontryagin duality identifies

```text
H^perp=(p_1,...,p_K)=(d),                             (5.9)
```

which proves (5.3).  QED.

The estimate is independent of `K`, of all spans, and of every Bezout
coefficient.  It proves that finite pressure compatibility cannot possibly
contradict mixing, even at bias arbitrarily close to one.

### 5.2 Exact centered Frobenius-prefix test

Put

```text
d(u)=1+u+u^2,
p_m(u)=d(u^(2^m))=1+u^(2^m)+u^(2^(m+1)).              (5.10)
```

The three sites in `p_m` are pairwise separated as `m->infinity`.  For a
finite tail `m=M,...,M+K-1`, the gcd is `p_M`, a nonunit.  Every nonempty
proper subpolynomial of every selected `p_m` is outside `(p_M)`.  Indeed a
proper subpolynomial is a monomial or a binomial whose gap is `2^m` or
`2^(m+1)`.  In an algebraic closure choose `z` with
`z^(2^M)=omega`, where `omega^2+omega+1=0`.  Then `p_M(z)=0`, while the
binomial evaluates to `1+omega^(2^(m-M))` or
`1+omega^(2^(m-M+1))`, which is nonzero because powers of two are never
zero modulo three.

Theorem 5.1 therefore gives, for every finite `M,K`, a *mixing*, centered
process for which all proper displayed subrow moments vanish exactly and

```text
muhat(p_m)>=1-(log 2)/lambda
   (M<=m<M+K).                                        (5.11)
```

This duplicates every finite list of the least-failed-order local
constraints.  The process changes with `K`; passing to a weak limit does
not preserve mixing.

## 6. One-measure adversaries and exactly what they omit

The finite-family distinction is not cosmetic.

### 6.1 Infinite separated spectrum with mixing but without centering

For iid signs of mean `beta!=0`, every fixed-weight separated filter
`p_m` of weight `r` satisfies

```text
muhat(p_m)=beta^r                                     (6.1)
```

under one mixing measure.  Thus stationarity, all translates, one fixed
measure, fixed weight, and complete internal separation still do not help
unless the proper-subrow/centering information is used.

### 6.2 Centered mixing spectrum with a bounded cluster

Fix a nonmonomial `d` and use R-064's noisy-LFSR law with
`Y=Phi_dX` iid of nonzero mean `b`.  For

```text
p_m=d(1+u^(N_m))                                      (6.2)
```

one mixing centered measure has `muhat(p_m)=b^2` for all `m`.  The filter
weights and spans can grow, but each `p_m` contains a translated copy of
the fixed support of `d`, hence a bounded internal gap.  This shows that
full pairwise separation inside every row is indispensable.

### 6.3 All local least-order laws under one stationary nonmixing measure

Let `H=ker Phi_d` for `d=1+u+u^2`, let `m` be Bernoulli Haar measure on the
full shift, and let `eta_H` be Haar measure on `H`.  For `0<rho<1` set

```text
nu_rho=(1-rho)m+rho eta_H.                            (6.3)
```

Then

```text
nuhat_rho(q)=rho,  q in (d), q!=0;
nuhat_rho(q)=0,    q notin (d).                       (6.4)
```

For the Frobenius trinomials (5.10), every top coefficient is exactly
`rho`, while every nonempty proper subrow coefficient is exactly zero.
Hence the three displayed signs have precisely the noisy-parity law

```text
2^(-3)(1+rho x_0x_1x_2)                              (6.5)
```

for every `m`, not merely asymptotically.  A negative `rho` is obtained by
replacing `eta_H` with Haar measure on the shift-invariant affine coset
`1+H`; the constant-one bit sequence changes the sign of every odd
trinomial.

This measure is not ergodic: its Haar and finite algebraic components are
mutually singular invariant measures.  In fact `(d)` contains binomials at
gaps divisible by three, so two-point mixing also fails.  The example is an
abstract compatibility test only; it is not asserted to arise as an
off-diagonal limit of a mixing automorphism.  It shows that even one-measure
infinite compatibility plus every proper local marginal leaves the global
mixing input essential.

### 6.4 Split-secret/common-noise interpretation

On a finite cube, the same construction is

```text
(1-rho) Haar_(F_2^L)+rho Haar_H,                      (6.6)
```

where `H^perp` is a linear code.  Every nonzero dual-code character has
coefficient `rho` and every character outside the code has coefficient
zero.  If the dual code has distance `r`, all proper levels below `r`
vanish while many level-`r` coefficients remain.  The mixture label is the
common secret.  Making that label a slowly switching finite-state process
can mimic any prescribed finite window, but one fixed switching rate
decorrelates at sufficiently large windows.  Theorem 5.1 is the exact
stationary mixing version for each finite family and avoids relying on this
heuristic approximation.

## 7. Bounded certificates: the scale-free statement that does survive

Let `A_1,...,A_C` be sign variables with

```text
E A_l>=rho.                                           (7.1)
```

Since `P(A_l=-1)<=(1-rho)/2`, the union bound gives

```text
E product_(l=1)^C A_l>=1-C(1-rho).                   (7.2)
```

This elementary inequality becomes useful when Laurent algebra makes the
product a lower-order orbit character.

### Lemma 7.1 (quantitative Laurent certificate)

Suppose filters `p_(j,m)` have coefficients with a common eventual sign and

```text
|muhat(p_(j,m))|>=rho-o(1).                           (7.3)
```

Assume Laurent selectors `q_(j,m)` satisfy

```text
sum_j q_(j,m)p_(j,m)=1+u^(L_m),
|L_m|->infinity,
sum_j wt(q_(j,m))<=C.                                 (7.4)
```

Then twofold mixing implies

```text
rho<=1-1/C.                                           (7.5)
```

The same conclusion holds if the right side of (7.4) is any proper
separated character whose expectation tends to zero by the already known
lower order.

#### Proof

Orient each translated check by the sign of its expectation and list the
`C` or fewer occurrences in (7.4).  Their product is, up to one deterministic
sign, `chi_(1+u^(L_m))`.  Applying (7.2) and then twofold mixing gives

```text
0>=1-C(1-rho).
```

Rearrange.  QED.

For the trinomial `p_m=1+u^N+u^(2N)`,

```text
(1+u^N)p_m=1+u^(3N).                                 (7.6)
```

Thus `C=2`, and one fixed mixing process with
`muhat(p_m)->rho` must satisfy

```text
|rho|<=1/2.                                           (7.7)
```

This sharpens the Frobenius-prefix audit: every finite prefix admits mixing
Gibbs laws with bias above `1/2`, but no one mixing law can retain such a
bias through the whole sequence.

For an arbitrary finite family, define the endpoint presentation cost

```text
kappa(P;L)=min {sum_j wt(q_j): sum_j q_jp_j=1+u^L}.   (7.8)
```

The Laurent PID guarantees finiteness for suitable `L`, but gives no
uniform bound on `kappa`.  The squarefree separated families of R-071 have,
for every fixed `C`, a tail on which no multi-filter binomial certificate
with per-row cap `C` exists.  In the one-row case the quotient weight in a
binomial multiple can grow at least linearly in endpoint span.  Therefore
(7.5) supplies only a high-bias result when a genuinely bounded certificate
is independently available.

Nonlinear majority does not reduce `kappa`: it amplifies a biased check as a
Boolean function but is not a character, whereas (7.4) uses multiplication
because Laurent addition is the exact orbit identity.  Replacing majority
by its Fourier expansion reintroduces quotient weights and coefficient
loss.

## 8. Adversarial tests and quantifier audit

1. **One measure versus finite `K`.**  Theorem 5.1 is uniform in every
   numerical parameter except the measure itself.  Compactness of
   `mu_(P_K,lambda)` retains coefficients but not mixing.  No argument may
   replace the original one-measure hypothesis by consistency of all finite
   feasibility problems.

2. **Frobenius nesting.**  The filters (5.10) have complete pairwise
   separation and exact canonical proper marginals in every finite Gibbs
   model.  Their tail gcd and Markov range diverge.  The two-check identity
   (7.6) gives a real conclusion only above bias `1/2`.

3. **Noisy LFSR/Gibbs laws.**  A fixed one-filter LFSR law gives
   `muhat(ds)=b^wt(s)`; bounded quotient weight leaves a bounded spatial
   cluster, while fully separated fixed-weight outputs force quotient
   weight to grow.  The multi-interaction Gibbs law evades this attenuation
   for every finite list by changing its common-noise distribution.

4. **Zero-entropy mixing codings.**  The entropy cap (1.8) is automatic at
   entropy zero.  Tall-tower codings can make a chosen fixed local check
   almost deterministic while remaining a factor of a mixing zero-entropy
   system.  What they do not provide is one coding with all separated
   scales; controlling tower boundary at a moving list of spans is exactly
   the absent uniformity.

5. **Hyperforests and Sidon filters.**  They can remove bounded cycles in
   the input-incidence hypergraph, but cannot remove the row-coordinate
   Koszul cycle (2.10).  Treating `K N` interactions as independent is
   therefore invalid even in the most lacunary geometry.

6. **Finite cyclic wraparound.**  Formula (3.3) is exact, including repeated
   roots of `u^L-1` in characteristic two.  A rank defect obtained with
   `L=O(D)` cannot be imported to a line block, because the wrap boundary is
   then macroscopic.

7. **Signs.**  The Gibbs construction uses a compatible positive phase.
   A sequence with nonzero limiting correlation can be thinned to one sign,
   and Lemma 7.1 handles either sign by orientation.  For even-weight rows a
   globally negative Gibbs phase need not be algebraically compatible and
   has not been assumed.

8. **Ordinary versus Cesaro convergence.**  The only dynamical limit used
   in Lemma 7.1 is the ordinary two-point limit at the explicit endpoint
   gap `L_m`.  No averaging, density-one set, or subsequence outside the
   prescribed family is substituted.

9. **Arbitrary signed times.**  Laurent monomial normalization allows
   negative exponents.  Endpoint separation is `|L_m|->infinity`, and a
   common time shift changes none of the formulas.

## 9. Exact surviving lemma and unresolved step

The strongest general quantitative statement produced here is the
combination of Corollary 2.2 and Lemma 7.1:

```text
many simultaneous positive translation-orbit biases
 => exponentially large weighted Laurent cycle space;

a bounded part of that cycle space with a proper/binomial boundary
 => the explicit threshold rho<=1-1/C.                (9.1)
```

The first unresolved assertion is to promote the cycle mass in (2.7), for
one fixed mixing process and an infinite separated filter family, to a
bounded-cost nonzero boundary or to a fixed compact factor.  The obstacle is
quantified rather than hidden:

* cycle dimension can be `(K-1)N+O(D)` while all low-weight cycles are
  zero-boundary Koszul relations;
* disjoint bounded cycles have only `1/D` density;
* endpoint presentation cost can diverge with the moving span;
* entropy deficit is at most one source bit per site and may already be
  maximal at zero entropy;
* every finite family has a centered mixing Gibbs realization satisfying
  exact proper-row vanishing.

A theorem merely asserting uniformity over moving filters would have the
strength of the original least-failed-order problem.  A genuinely weaker
new target would have to use off-diagonal origin to prove one of the
following with explicit constants: tightness of endpoint presentation cost,
positive density of nonzero-boundary cycles independent of span, or a
mixing-stable compactness theorem for the finite Gibbs/common-noise phases.
No such assertion follows from the finite-volume tools audited above.

## 10. Relation to the nearest existing branches

This route was developed from pressure and finite-cube spectrum first, and
then cross-checked as follows.

* R-064 gives the sharp one-filter Gibbs/LFSR law and leaves simultaneous
  moving filters open.  Theorem 5.1 is the genuinely multi-filter addition:
  every finite collection has one mixing equilibrium with all biases near
  one and exact common-kernel symmetry.
* R-067 records Koszul compatibility at the level of multirow laws.  Lemma
  2.1 identifies its precise contribution to pressure as the cycle-code
  weight enumerator.
* R-071 proves that bounded-cost binomial boundaries need not exist on a
  separated tail.  Lemma 7.1 records exactly what such a boundary would buy
  and why unbounded cost attenuates the conclusion.
* R-072 studies entropy circuits and the cost of approximate elimination.
  Lemma 1.1 is the complementary large-spectrum entropy ledger; it shows
  that even exact simultaneous bias spends only the one-source rank.
* R-079 proves the one-source entropy cap in process-valued cellular limits.
  Section 4 gives the finite-family algebraic reconstruction behind that
  cap, while Theorem 5.1 shows that pressure cannot prevent it.

Status: the finite-volume large-spectrum, pressure-cycle, cyclic-rank,
common-noise, finite-Gibbs, Frobenius, and certificate calculations are
closed.  The route is blocked only at the explicitly infinite,
mixing-stable cycle-to-boundary promotion described in Section 9.
