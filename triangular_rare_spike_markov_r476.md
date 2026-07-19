# R-476: triangular rare-spike Markov maps and the `L2` boundary

## 0. Outcome

This note attacks the precise loophole left by R-472.  The
`L^infinity` contraction there gives the exact coefficient ceiling

```text
beta_M=M^((1-s)/2)                                               (0.1)
```

for an exact positive image of one bounded matched word.  A triangular
map could evade that argument by agreeing with a larger multiple of the
rematched chaos on typical configurations and clipping only extremely
rare large values.

There are two complementary exact conclusions.

1. Let `y` be any nonzero bounded full-top tensor, let `B_My` be its
   matched normalized sum, and let `D_My` be its complete role-rematched
   sum.  For arbitrary state-preserving positive unital maps `P_M`,

   ```text
   ||P_M B_My-c_M D_My||_2 ->0                                  (0.2)
   ```

   implies

   ```text
   c_M->0.                                                       (0.3)
   ```

   Thus rare spikes cannot retain a coefficient bounded away from zero.
   The proof is not an infinite-cumulant argument.  For each fixed
   `2<p<q`, uniform `L^q` bounds interpolate (0.2) into `L^p`; Markov
   contraction then compares the common Gaussian and decoupled Gaussian
   chaos `p`-norms.  Only after the `M` limit is taken is a larger fixed
   `p` chosen.
2. The exact scale (0.1) is not stable under `L2` approximation.  There is
   an explicit bistochastic rank-one Markov kernel such that, for every
   prescribed `c_M->0`,

   ```text
   P_M B_My=c_M D_My+o_(L2)(|c_M|).                              (0.4)
   ```

   In hard/noisy parity its error is bounded by

   ```text
   C_s |c_M| exp[-C_s'|c_M|^(-2/s)].                            (0.5)
   ```

   Hence `c_M=1/log(M+1)` beats `beta_M` by a polynomial factor while the
   rescaled outputs remain uniformly integrable in every fixed finite
   moment.

The construction in item 2 uses the desired target statistic `D_My` in
the kernel and biases an independently sampled source according to the
sign of `B_My`.  It is a legitimate abstract state-preserving Markov
operator, but not a fixed-time orbit coordinate.  An unconditioned
one-`T` replica selector whose weights use only the target data has exactly
zero response.  Implementing the clipping kernel requires inspecting and
accepting/rejecting source replicas, hence source conditioning or a
data-dependent time.  Fixed one-`T` line packing supplies the proposal
law, not this selected graph coordinate.

Consequently the `L2` loophole has a sharp answer: it destroys the precise
Hellinger coefficient but not qualitative attenuation.  The only maps
which beat (0.1) in the construction have `c_M->0`; rescaling them by
`c_M^(-1)` destroys positivity/unitality and has no uniform operator norm
on indicators.

## 1. Common and rematched words on the remote product state

Let `(X,mu)` be a standard probability space, let `s>=2`, and let

```text
0!=y in L_infinity(mu^s;R),
E_jy=0,             1<=j<=s,                                    (1.1)
```

where `E_j` integrates the `j`th coordinate.  On the product state of
variables

```text
X_(j,b),       1<=j<=s, 1<=b<=M,                                (1.2)
```

define

```text
B_My=M^(-1/2)sum_(b=1)^M
       y(X_(1,b),...,X_(s,b)),                                  (1.3)

D_My=M^(-s/2)sum_((b_1,...,b_s) in [M]^s)
       y(X_(1,b_1),...,X_(s,b_s)).                              (1.4)
```

Put

```text
tau=||y||_2>0.                                                   (1.5)
```

Full-top centering gives the exact isometries

```text
||B_My||_2=||D_My||_2=tau.                                      (1.6)
```

For `B_M`, this is ordinary iid orthogonality.  For `D_M`, two distinct
address tuples differ in some role; integrating a cell which occurs in
only one of the two terms kills their inner product by (1.1).

This state is not an artificial replacement in the joining application.
For the `M` independent lines of R-466, the complete remote marginal is
exactly `mu^(sM)`, and Proposition 2.1 there realizes it by fully separated
times of the original one `T` for every fixed `M`.  The enlarged
conditional-replica state of R-472 has the same one-replica marginal, so
all norm statements below remain valid when the Markov map may inspect
additional replicas or the hidden matching.

## 2. Fixed-moment bounds and limits

The following lemma records exactly the uniform-integrability input.  It
is the R-436 moment lemma, included here with its hypotheses.

### Lemma 2.1 (uniform fixed moments)

For every finite `q>=2` there is `K_q<infinity`, depending only on `q`,
such that, uniformly in `M`,

```text
||B_My||_q<=K_q||y||_q,
||D_My||_q<=K_q^s||y||_q.                                      (2.1)
```

Moreover, for every fixed finite `p>=2`,

```text
||B_My||_p ->||G_y||_p,
||D_My||_p ->||Z_y||_p,                                        (2.2)
```

where `G_y` is centered Gaussian of variance `tau^2` and `Z_y` is the
decoupled order-`s` Gaussian chaos associated with the Hilbert tensor `y`.
For every nonzero `y`,

```text
inf_(p even, p>=2) ||G_y||_p/||Z_y||_p=0.                       (2.3)
```

#### Proof

For a normalized sum of iid conditionally centered variables, expand an
even `q`th moment.  Every surviving label occurs at least twice, so at
most `q/2` labels survive; Holder bounds each label pattern by the one-cell
`q`th moment.  This gives the first inequality in (2.1).  Apply the same
estimate successively in the `s` roles; (1.1) is preserved when another
role is averaged, giving the second inequality.

The scalar and multivariate central limit theorems prove (2.2) first for
finite sums of bounded pure tensors.  Bounded rectangular functions,
followed by the projection

```text
Pi_top=product_(j=1)^s(I-E_j),                                  (2.4)
```

are dense in the full top sector in every finite `L^p`.  The bounds (2.1)
make this approximation uniform in `M`, proving (2.2) for bounded `y`.

Finally choose unit directions `h_j` with

```text
<y,h_1 tensor ... tensor h_s>!=0.                               (2.5)
```

Splitting each Gaussian block into its `h_j` coordinate and its orthogonal
part writes `Z_y` as a nonzero multiple of `g_1...g_s` plus terms of
degree at most `s-1` in the selected independent standard Gaussians.  On a
fixed positive-probability event the random lower-degree coefficients are
bounded.  Taking every `g_j` in `[sqrt(p),2sqrt(p)]` gives

```text
||Z_y||_p>=a_y p^(s/2),       ||G_y||_p<=tau sqrt(p)             (2.6)
```

for all sufficiently large even `p`, with `a_y>0`.  This proves (2.3).
All moments here are fixed before `M` tends to infinity.  QED.

For later use, the fourth-moment estimates can be made especially simple:

```text
||B_My||_4<=3^(1/4)||y||_4,
||D_My||_4<=3^(s/4)||y||_4.                                    (2.7)
```

Indeed, for conditionally centered iid `V_b`,

```text
E|M^(-1/2)sum_bV_b|^4
 <=3 E|V_1|^4,                                                   (2.8)
```

and (2.8) may be iterated role by role.

## 3. Approximate `L2` alignment still forces qualitative attenuation

### Theorem 3.1 (the `L2` rare-spike no-go)

Let

```text
P_M:L_infinity(Omega_M)->L_infinity(Omega_M)                     (3.1)
```

be arbitrary positive unital state-preserving maps.  The state may be
enlarged by auxiliary conditional replicas, provided the observables
`B_My,D_My` retain the product marginal of Section 1.  Let `c_M` be real
scalars and put

```text
epsilon_M=||P_MB_My-c_MD_My||_2.                                (3.2)
```

If `epsilon_M->0`, then `c_M->0`.

More quantitatively, fix `2<p<q` and let `theta in (0,1)` satisfy

```text
1/p=theta/2+(1-theta)/q.                                        (3.3)
```

There is `C_(q,y,s)<infinity` such that, whenever
`epsilon_M<=tau`,

```text
|c_M| ||D_My||_p
 <=||B_My||_p+C_(q,y,s)^(1-theta)epsilon_M^theta.                (3.4)
```

#### Proof

A state-preserving positive unital map is an `L^v` contraction for every
finite `v>=1`, by scalar Jensen:

```text
|P f|^v<=(P|f|)^v<=P|f|^v.                                     (3.5)
```

Using (1.6) at `v=2` gives

```text
|c_M|tau<=||P_MB_My||_2+epsilon_M<=tau+epsilon_M.                (3.6)
```

Thus `|c_M|<=2` when `epsilon_M<=tau`.  Put

```text
F_M=P_MB_My-c_MD_My.                                            (3.7)
```

Lemma 2.1, (3.5), and (3.6) give one constant independent of `M` with

```text
||F_M||_q<=C_(q,y,s).                                           (3.8)
```

Interpolation between `L2` and `Lq` now gives

```text
||F_M||_p
 <=epsilon_M^theta C_(q,y,s)^(1-theta).                         (3.9)
```

The triangle inequality and Markov `L^p` contraction prove (3.4).

Now fix one even `p>2` and take, for example, `q=2p`.  Equations
(2.2), (3.4), and `epsilon_M->0` give

```text
limsup_M |c_M|<=||G_y||_p/||Z_y||_p.                            (3.10)
```

This holds separately for every fixed even `p`.  Taking the deterministic
infimum only after (3.10), and using (2.3), proves `c_M->0`.  No moment
order depending on `M` and no escaping cumulant is used.  QED.

### Corollary 3.2 (a uniform `L2` gap at every fixed coefficient)

For every `gamma>0` there are `delta>0` and `M_0` such that

```text
|c|>=gamma, M>=M_0
  implies ||P_MB_My-cD_My||_2>=delta                             (3.11)
```

for every state-preserving positive unital `P_M`.

#### Proof

Otherwise a subsequence would have coefficients bounded below by `gamma`
and errors tending to zero, contradicting Theorem 3.1.  Equivalently,
choose a fixed even `p` for which the ratio in (3.10) is less than
`gamma/2` and invert the interpolation inequality (3.9).  QED.

### 3.1 What `L4` alone proves

If only a uniform fourth-moment bound is available, (3.9) may be used only
for `2<p<4`.  In the parity model, after normalization,

```text
||G_y||_p=gamma_p,
||Z_y||_p=gamma_p^s,
gamma_p=(E|g|^p)^(1/p)                                           (3.12)
```

for a standard Gaussian `g`.  Hence `L2` approximation plus uniform `L4`
control gives only

```text
limsup_M|c_M|<=3^((1-s)/4),                                     (3.13)
```

by first taking any `p<4` and then `p` upward to `4`.  If the error itself
tends to zero in `L4`, (3.13) follows directly from the fourth moments.
Fourth moments alone do not force the coefficient to zero.  Bounded
full-top `y`, however, supplies (2.1) for every fixed `q`; Theorem 3.1
therefore applies and closes the actual joining-model loophole.

## 4. Paley--Zygmund and rare postselection mass

The next estimate shows that a nonvanishing coefficient cannot be stored
only on an exceptional set while maintaining small `L2` error.

### Proposition 4.1 (general full-top support bound)

Put

```text
p_y=tau^4/[4*3^s||y||_4^4]>0.                                  (4.1)
```

For every `M`,

```text
P(|D_My|>=tau/sqrt(2))>=p_y.                                    (4.2)
```

If `F` is any measurable function, `c!=0`, and

```text
epsilon=||F-cD_My||_2,
A={|F|>=|c|tau/(2sqrt(2))},                                     (4.3)
```

then

```text
P(A)>=p_y-8epsilon^2/(|c|^2tau^2).                              (4.4)
```

If `F` is supported on an event `A_0`, the sharper bound

```text
epsilon^2
 >=(|c|^2tau^2/2)[p_y-P(A_0)]_+                                (4.5)
```

holds.

#### Proof

Apply Paley--Zygmund to the nonnegative variable `|D_My|^2`.  Equations
(1.6) and (2.7) give

```text
E|D_My|^2=tau^2,
E|D_My|^4<=3^s||y||_4^4.                                       (4.6)
```

At parameter `1/2`, Paley--Zygmund is exactly (4.2).  On the event in
(4.2) outside `A`, the error in (4.3) has magnitude at least
`|c|tau/(2sqrt(2))`.  Integrating its square proves (4.4).  If `F=0`
outside `A_0`, then on the event in (4.2) outside `A_0` the squared error
is at least `|c|^2tau^2/2`, which proves (4.5).  QED.

Thus, if `|c_M|` is bounded below and `epsilon_M->0`, the output must have
a fixed positive-size level set.  It cannot be a rare postselection.

For hard or noisy parity, the first-replica remote law is the same fair
product law and

```text
E B_M^2=E D_M^2=1,
E B_M^4=3-2/M,
E D_M^4=(3-2/M)^s.                                               (4.7)
```

Therefore the sharper model-specific Paley--Zygmund bound is

```text
P(|D_M|>=1/sqrt(2))
 >=1/[4(3-2/M)^s].                                               (4.8)
```

The noisy parameter `rho` changes the conditional response to the anchor,
but not these remote marginal formulas.  Multiplying both words by `rho`
also leaves the normalized support bound unchanged.

There is a second elementary indicator boundary.  If `R_M` is supported
on `E_M`, `P(E_M)->0`, and `sup_M||R_M||_2<infinity`, then

```text
sup_(||a||_infinity<=1)|E[aR_M]|
 <=||R_M||_1<=||R_M||_2 P(E_M)^(1/2)->0.                        (4.9)
```

Hence `L2` energy which escapes entirely to rarer sets cannot retain any
correlation with bounded indicators.  To retain an order-one `L1`
correlation on a set of mass `delta_M`, the `L2` norm must grow at least
as `delta_M^(-1/2)`; such an escaping moment is outside the present
uniform-integrability regime.

## 5. A bistochastic clipping channel which beats `beta_M`

Theorem 3.1 cannot be strengthened to `c_M=O(beta_M)` under `L2`
approximation.  We first give the exact parity construction.

### Theorem 5.1 (parity: scale-sharp rare-tail clipping)

Let

```text
B_M=M^(-1/2)sum_(b=1)^M product_(j=1)^s X_(j,b),
D_M=product_(j=1)^s[M^(-1/2)sum_(b=1)^M X_(j,b)]                 (5.1)
```

on fair independent signs.  For every scalar `c`, there is a
state-preserving positive unital Markov operator `P_(M,c)` such that, with

```text
a_M=E|B_M|>=1/sqrt(2),                                           (5.2)
```

one has exactly

```text
P_(M,c)B_M=clip(cD_M,[-a_M,a_M]).                               (5.3)
```

Moreover,

```text
||P_(M,c)B_M-cD_M||_2
 <=3^(s/4)(2s)^(1/4)|c|
   exp[-(a_M/|c|)^(2/s)/8],                                    (5.4)
```

with the right side interpreted as zero when `c=0`.

#### Proof

The laws of `B_M` and `D_M` are symmetric.  Put

```text
g(z)=sgn(B_M(z)),
h(x)=clip(cD_M(x),[-a_M,a_M])/a_M.                              (5.5)
```

Use `sgn(0)=0`.  Then `Eg=Eh=0`, `|g|,|h|<=1`, and

```text
k(x,z)=1+h(x)g(z)                                                (5.6)
```

is nonnegative and has both marginals equal to the original state.
Define

```text
P_(M,c)f(x)=integral f(z)k(x,z)dmu_M(z).                         (5.7)
```

It is positive, unital, and state preserving.  Since
`E[B_Mg]=E|B_M|=a_M`, (5.3) follows.  The lower bound (5.2) is the sharp
`p=1` Khintchine inequality for a normalized Rademacher sum.

The exact error is

```text
||(|cD_M|-a_M)_+||_2
 <=|c| ||D_M 1_(|D_M|>a_M/|c|)||_2.                             (5.8)
```

Every role sum `S_(j,M)` is subgaussian:

```text
P(|S_(j,M)|>u)<=2exp(-u^2/2).                                   (5.9)
```

If `|D_M|>R`, at least one role sum exceeds `R^(1/s)`.  Hence

```text
P(|D_M|>R)<=2s exp(-R^(2/s)/2).                                 (5.10)
```

Cauchy--Schwarz, (4.7), and (5.10) give

```text
||D_M1_(|D_M|>R)||_2
 <=3^(s/4)(2s)^(1/4)exp(-R^(2/s)/8).                            (5.11)
```

Insert `R=a_M/|c|` in (5.8).  QED.

The exponent `R^(2/s)` is the correct sub-Weibull scale for a product of
`s` Gaussian/subgaussian factors.  No fourth-moment estimate alone gives
the exponentially small error in (5.4).

Choose, for example,

```text
c_M=1/log(M+1).                                                  (5.12)
```

Then

```text
c_M/beta_M ->infinity,
||P_(M,c_M)B_M-c_MD_M||_2=o(|c_M|).                             (5.13)
```

In fact

```text
c_M^(-1)P_(M,c_M)B_M
 =clip(D_M,[-a_M/c_M,a_M/c_M])                                 (5.14)
```

converges to `D_M` in the triangular `L2` sense and is uniformly bounded
in every fixed `L^p` by `||D_M||_p`.  Thus failure of the exact coefficient
scale is not caused by a loss of fixed-moment uniform integrability.

### Theorem 5.2 (general bounded full-top clipping)

For general `y` in (1.1), define

```text
m_M=E sgn(B_My),
g_M=[sgn(B_My)-m_M]/2,
a_M=E[(B_My)g_M]=(1/2)E|B_My|.                                  (5.15)
```

There is a constant `a_0=a_0(y)>0` such that `a_M>=a_0` for every `M`.
For every scalar `c`, set

```text
u_M=clip(cD_My,[-a_M/2,a_M/2]),
h_M=(u_M-Eu_M)/a_M.                                             (5.16)
```

Then `|g_M|,|h_M|<=1`, both are centered, and the bistochastic density

```text
k_M(x,z)=1+h_M(x)g_M(z)                                         (5.17)
```

defines a state-preserving positive unital operator satisfying

```text
P_(M,c)B_My=u_M-Eu_M.                                           (5.18)
```

For every fixed `q>2`,

```text
||P_(M,c)B_My-cD_My||_2
 <=2(2/a_0)^((q-2)/2)|c|^(q/2)
      [K_q^s||y||_q]^(q/2).                                    (5.19)
```

Consequently every `c_M->0` gives (0.4), and the rescaled outputs satisfy

```text
sup_M||c_M^(-1)P_(M,c_M)B_My||_p
 <=2sup_M||D_My||_p<infinity                                   (5.20)
```

for each fixed finite `p`.

#### Proof

The centered score in (5.15) has norm at most one and
`E(B_My)g_M=(1/2)E|B_My|`, since `EB_My=0`.  Interpolation between
`L1,L2,L4`, together with (1.6) and (2.7), gives

```text
E|B_My|>=tau^3/||B_My||_4^2
 >=tau^3/[3^(1/2)||y||_4^2].                                   (5.21)
```

Thus one may take

```text
a_0=tau^3/[2*3^(1/2)||y||_4^2].                                (5.22)
```

In (5.16), `|u_M|,|Eu_M|<=a_M/2`, so `|h_M|<=1`; it is centered.
Therefore (5.17) is nonnegative and both its marginals are one.  Formula
(5.18) follows from `E(B_My)g_M=a_M`.

Put `R_M=cD_My-u_M`.  Since `ED_My=0`, one has `Eu_M=-ER_M`, and hence

```text
||P_(M,c)B_My-cD_My||_2
 =||-R_M+ER_M||_2<=2||R_M||_2.                                 (5.23)
```

Also

```text
|R_M|<=|cD_My|1_(|D_My|>a_M/(2|c|)).                           (5.24)
```

On the event in (5.24),

```text
|D_My|^2
 <=|D_My|^q(2|c|/a_0)^(q-2).                                  (5.25)
```

Equations (2.1), (5.23), and (5.25) give (5.19).  Finally
`|u_M/c|<=|D_My|` and `|Eu_M/c|<=E|D_My|`, proving (5.20).  QED.

The power `|c|^(q/2)` in (5.19) is optimal if only one uniform `q`th
moment is assumed: a symmetric variable of magnitude `R` on a set of probability
`R^(-q)` has bounded `q`th moment and `L2` tail of order
`R^(1-q/2)`.  Taking `R` proportional to `1/|c|` makes the clipped error
of order `|c|^(q/2)`.  Bounded `y` supplies all fixed `q`, while parity
supplies the sharper sub-Weibull estimate (5.4).

## 6. Why the clipping channel is not an unconditioned one-`T` selector

The density (5.17) is a perfectly valid abstract Markov coupling.  Its
physical provenance is nevertheless different from the line packings in
R-466/R-472.

### Lemma 6.1 (target-only selection of independent proposals has zero response)

Let `D` generate a target sigma-field `G`, and let

```text
S_1,...,S_L                                                     (6.1)
```

be centered source proposals, each independent of `G`.  If nonnegative
weights `W_1,...,W_L` are `G`-measurable and `sum_lW_l=1`, then

```text
E[sum_l W_lS_l | G]=0.                                         (6.2)
```

The same conclusion holds for an index `J` whose conditional selection
probabilities are `G`-measurable and whose auxiliary randomizer is
conditionally independent of the source proposals given `G`:

```text
E[S_J|G]=0.                                                     (6.3)
```

#### Proof

Independence and centering give `E(S_l|G)=0` for every `l`; multiply by
`W_l` and sum.  A randomized index is the same formula with its
conditional selection probabilities as weights.  QED.

By contrast, the conditional source law in (5.17) is

```text
k_M(x,z)dmu_M(z)
 =[1+h_M(x)g_M(z)]dmu_M(z).                                    (6.4)
```

It inspects the source score `g_M(z)` and favors one sign according to the
target value `h_M(x)`.  It can be sampled exactly by rejection: draw
independent source proposals until one is accepted with probability
`[1+h_M(x)g_M(z)]/2`.  This is explicitly source-value-dependent
postselection and uses a geometrically distributed, hence unbounded,
number of proposals.  Removing the dependence on `z` reduces it to Lemma
6.1 and annihilates the response.

For every fixed finite truncation of the proposal pool, R-466's translated line
packing can realize their unconditioned joint law using literal separated
powers of the original `T`.  R-472 similarly realizes finitely many
conditional replicas.  Neither construction turns the accepted proposal
into a coordinate `T^(n)x` at a deterministic integer `n`: the selected
index depends on the observed orbit values.  A data-dependent selected
time is not an off-diagonal tuple in the definition of multiple mixing.
The graph law of the selected value would require a separate origin
theorem, and none is supplied by twofold mixing.

There are two further provenance defects relevant to using (5.18) in an
order-descent proof.

1. The kernel is designed using the desired target `D_My` itself and the
   chosen witness `y`; it is not one state-preserving operation valid
   coherently on a generating algebra of observables.
2. Although `c_M^(-1)P_M B_My` is uniformly integrable for this one
   observable, the rescaled operator `c_M^(-1)P_M` sends `1` to
   `c_M^(-1)` and has norm at least `|c_M|^(-1)`.  It is neither unital nor
   a Markov operator.  Approximation errors for other observables or
   indicator partitions are amplified without a uniform bound.

Thus the clipping construction is an exact stress against an unjustified
`O(beta_M)` claim, not a physical common-to-rematched bridge.

## 7. Quantifier and adversarial audit

1. **No moving moment.**  Theorem 3.1 fixes `p,q`, takes `M->infinity`,
   and only then chooses a different fixed `p`.  It does not use
   `p=p(M)`.
2. **Uniform integrability is proved.**  It follows from (2.1) and Markov
   `L^q` contraction, rather than from boundedness of the finite-stage
   variables with a bound growing in `M`.
3. **Hard/noisy parity.**  Their first-replica remote marginals coincide;
   (4.7), (5.3), and (5.4) therefore cover both.  The parameter `rho`
   survives only in the anchor-response amplitude.
4. **General bounded response.**  No finite tensor rank is assumed.  The
   top projection and uniform moment bounds cover the complete bounded
   full-top sector.
5. **Indicator correlations.**  A genuinely rare `L2`-bounded spike has
   vanishing bounded correlations by (4.9).  The rescaled clipping output
   is uniformly integrable for its one chosen witness, but the rescaled
   operator is not positive/unital and has divergent norm.
6. **One-`T` origin.**  The independent proposal arrays have literal
   one-`T` origins for every fixed finite size.  The postselected output
   does not: its index depends on source and target values.  No mixture,
   rejection sampler, Cartesian product, or Markov kernel is silently
   identified with a deterministic power of `T`.
7. **No conditioning of the source.**  Lemma 6.1 proves the exact zero
   response of every target-only selector.  The positive construction
   works precisely by violating that restriction through (6.4).
8. **No all-orders claim.**  Theorem 3.1 gives qualitative attenuation of
   one proposed bridge, while Theorems 5.1-5.2 show that its exact rate is
   not `L2`-rigid.  Neither statement is an induction from order `r` to
   `r+1`.

## 8. Registry verdict

- **Mechanism:** triangular positive maps which clip or postselect the
  rare large values of the independently rematched chaos.
- **Strongest surviving theorem:** for every bounded nonzero full-top
  response, `L2`-approximate state-preserving positive alignment forces
  `c_M->0`; Paley--Zygmund gives a fixed positive support mass whenever the
  coefficient is bounded below.
- **Exact construction:** a bistochastic rank-one clipping kernel achieves
  every prescribed vanishing coefficient with relative `L2` error tending
  to zero, including coefficients polynomially larger than `beta_M`.
- **Exact unresolved step:** give such a selected output deterministic
  one-`T` off-diagonal provenance without conditioning on source values or
  using the desired target in the selector.
- **Strength classification:** target-only unconditioned replica selection
  cannot do this by Lemma 6.1.  The abstract Markov construction is weaker
  than the required one-`T` statement and cannot be promoted by rescaling,
  because unitality and uniform operator control are lost.
- **Concrete stresses:** hard parity, noisy parity, arbitrary bounded
  infinite-rank full-top `y`, `c_M=1/log(M+1)`, fixed `L4` only, and
  `L2`-bounded spikes supported on vanishing events.
