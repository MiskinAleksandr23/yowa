# R-534: conditional stars, complete role grids, and the exact selector loss

## 0. Scope and corrected boundary

Let `r=s+1>=3`, and let `lambda` be a nonproduct off-diagonal cluster of
one invertible probability-preserving transformation whose every proper
coordinate marginal is product.  Disintegrate at role zero:

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),       y in X^s.       (0.1)
```

Take `N` conditionally iid remote arms over the same anchor:

```text
Lambda_N(dx,dy^1,...,dy^N)
 =mu(dx) product_(a=1)^N kappa_x(dy^a).               (0.2)
```

This note computes exactly what happens when remote role `j` is selected
from an independently chosen arm.  The outcome is an exact boundary, not
an origin-preserving rematching theorem.

1. If all role indices are equal, the selected anchor--remote law is
   `lambda`.  If they are not all equal, it is exactly `mu^(s+1)`.
   Consequently independent uniform role selection produces

   ```text
   lambda_(grid,N)
    =N^(1-s)lambda+(1-N^(1-s))mu^(s+1).              (0.3)
   ```

2. For centered product tests, the probability-normalized common and
   complete-grid responses are respectively `g` and `N^(1-s)g`.  With the
   usual Hilbert normalizations their ratio is exactly

   ```text
   a_(N,s)=N^((1-s)/2).                               (0.4)
   ```

   This is simultaneously the angle of the unit diagonal and flat selector
   vectors and the Hellinger affinity of their index laws.  No normalization
   is hidden.

3. Applying a bounded nonlinear function *after* role selection does not
   help: (0.3) scales every centered anchor--remote defect by `N^(1-s)`.
   Taking a conditional square scales it by `N^(2-2s)`.  Applying a fixed
   polynomial to all normalized arm sums before selection can create only
   equality patterns containing a full-role arm; its anchor-dependent part
   is `O_(r,p)(N^(1-s/2))`.  Thus every fixed-degree power retains the same
   normalized coincidence loss.

4. Even under the most optimistic use of Gaussian high-chaos growth, an
   `L^p` comparison can offset (0.4) only at `p` of order `N`.  In a depth
   `d` arity-`r` hierarchy, `N=r^d`.  The currently certified windows are
   at most `p=2r+2` (R-516/R-520/R-526/R-528), so for `d>=2` the optimistic
   compensation factor is at most

   ```text
   [(2r+1)/r^d]^((r-2)/2).                            (0.5)
   ```

   It tends to zero in every licensed depth limit.  The case `d=1` cannot
   use an asymptotic hierarchy moment theorem, and allowing `p` to grow
   with `d` is outside all presently proved moment windows.

5. R-425 arity amplification does not repair this.  Only the deleted
   two-arm star is again proper-product.  Its inherited response is a
   conditional square; in noisy parity the coefficient is literally
   squared at every lift.  Amplified arity enlarges the certified moment
   window only linearly while the complete-word count is exponential in
   depth and the witness may become exponentially soft.

6. At every literal hierarchy depth there is an exact physical diagonal
   extractor.  For an arbitrary address coefficient array `c`, conditional
   expectation to one target slab deletes every nonconstant remote word
   tuple and retains exactly `c(u,...,u)`.  Consequently an `m`-arm grouped
   star obeys the exact multilinear identity (9.16), and replacing a common
   arm by a rematched arm costs

   ```text
   beta_d=r^(-d(r-2)/2)                               (0.6)
   ```

   per arm.  Cancelling this loss by conditional averaging requires
   `m >> beta_d^(-2)=r^(d(r-2))` replicas.  Binary and Gaussian channel
   stresses show that the same scale is sharp even for nonlinear decoding.
   The grouped star at positive depth is not the interleaved hierarchy of
   the amplified one-`T` row.

Hard finite-group PI laws show that softness is not the only obstruction:
their response has modulus one, but (0.3)--(0.4) remain exact.  Noisy
parity shows independently that no uniform hardness may be assumed.

The sharp corrected boundary is therefore this.  The conditional star
itself has ordinary one-`T` origin at every fixed arm count, and randomized
selection supplies an exact positive **attenuated** comparison on that
star.  The selector is an external Markov randomization, so its output is
not thereby an unweighted off-diagonal graph joining.  Removing its
coefficient would require either an additional
nonselector rematching identity, or uniform same-witness moment control at
orders `p_d` comparable with `r^d`, together with a compatible
multiplicative positive map.  Neither follows from the current endpoint
theorems.  No exchange of nested WOT limits and no exact rematching map is
used below.

This is distinct from the constructions already audited in R-518,
R-519, and R-521.  R-518/R-521 act on the persistent response by a
norm-one Hilbert partial isometry and fail positivity/multiplication.  The
selector below is a genuine positive Markov operation, but its centered
cochannel is multiplied by the explicit selector coefficient.  R-519's
grouped-versus-interleaved chronology obstruction is retained verbatim in
Sections 8 and 9.4; no conditional square of a completed grid is declared
to be the hierarchy of the squared row.

---

## 1. Privacy of incomplete arms and a bounded top witness

Put

```text
Q:L2(mu^s)->L2(mu),
(QH)(x)=int H(y)kappa_x(dy).                          (1.1)
```

### Lemma 1.1 (simultaneous conditional privacy)

On one common conull set, for every proper `I subsetneq [s]`,

```text
kappa_x^I=mu^I.                                      (1.2)
```

Moreover `int kappa_x dmu(x)=mu^s`.

#### Proof

The `(x,y_I)` marginal of `lambda` is product.  Hence for bounded tests
`a(x),b(y_I)`,

```text
int a(x)[int b d kappa_x^I]dmu(x)
 =int a dmu int b dmu^I.                             (1.3)
```

Uniqueness of conditional expectation gives (1.2) for a countable
determining class; intersect the finitely many resulting conull sets.  The
last assertion is the marginal obtained by deleting the anchor.  QED.

### Lemma 1.2 (centered rectangular witness)

There are real bounded centered `f_0,...,f_s`, which may be scaled so that
`|f_i|<=1`, such that, with

```text
psi(y)=product_(j=1)^s f_j(y_j),
g=Qpsi,
beta=<f_0,g> !=0,                                    (1.4)
```

one has `int g dmu=0`, `g!=0`, and `|g|<=1`.

#### Proof

The nonzero signed measure `lambda-mu^(s+1)` is detected by a bounded
rectangle.  Center every factor.  Expanding the centered tensor changes
the original tensor only by terms which omit at least one coordinate, and
the signed measure annihilates all such terms by proper productness.
After taking real or imaginary parts and scaling, (1.4) follows.  The full
remote marginal is `mu^s`, so `int g=product_j int f_j=0`.  QED.

The only quantitative information forced here is `g!=0`.  There is no
lower bound on `||g||_q` in terms of `r`.

---

## 2. Exact laws for arbitrary arm selections

For a map `alpha:[s]->[N]`, define the selected rectangle

```text
F_alpha(y^1,...,y^N)
 =product_(j=1)^s f_j(y_j^(alpha(j))).                (2.1)
```

For `a in [N]`, let `I_a=alpha^(-1){a}`.  Empty fibers are omitted.

### Theorem 2.1 (mixed-arm product law)

Conditionally on `x`, the law of the selected tuple

```text
(y_1^(alpha(1)),...,y_s^(alpha(s)))                  (2.2)
```

is

```text
kappa_x,                 if alpha is constant,
mu^s,                    if alpha is nonconstant.    (2.3)
```

Equivalently, for arbitrary bounded `f_j`,

```text
Q_NF_alpha(x)
 :=int F_alpha product_a kappa_x(dy^a)
 =Q(product_j f_j)(x),               alpha constant,
 =product_j int f_jdmu,              alpha nonconstant. (2.4)
```

In particular, for the centered witness (1.4),

```text
Q_NF_alpha=1_(alpha constant)g.                       (2.5)
```

#### Proof

Conditional independence of the arms factors the selected law over the
nonempty fibers `I_a`.  If `alpha` is nonconstant, every such fiber is a
proper subset of `[s]`, so Lemma 1.1 replaces its conditional law by
`mu^(I_a)`.  Their tensor product is `mu^s`.  If `alpha` is constant there
is one full fiber and its law is `kappa_x`.  QED.

Thus the unconditional selected remote tuple has law `mu^s` for *every*
`alpha`; only its coupling to the anchor distinguishes the diagonal.

### Corollary 2.2 (the exact complete-grid joining)

Choose `A_1,...,A_s` independently and uniformly from `[N]`, independently
of (0.2), and retain `(x,y_1^(A_1),...,y_s^(A_s))`.  Its law is

```text
lambda_(grid,N)=theta lambda+(1-theta)mu^(s+1),
theta=N^(1-s).                                      (2.6)
```

If instead one uniform arm `A` is used in every role, the retained law is
exactly `lambda`.

#### Proof

There are `N` constant maps among the `N^s` maps `[s]->[N]`.  Apply
Theorem 2.1 and average.  QED.

This is a positive, state-preserving randomized selector.  It is not an
unweighted graph joining merely because each deterministic projection of
the star has one-orbit provenance; convex randomization is an additional
Markov operation.

---

## 3. Markov, cochannel, and normalization audit

Let `Pi H=int H dmu^s`, viewed as a constant function on the anchor, and
let `C=Q^*` be the anchor-to-remote cochannel.  Corollary 2.2 gives the
complete Markov identities

```text
Q_(grid,N)=theta Q+(1-theta)Pi,                       (3.1)
C_(grid,N)a=theta Ca+(1-theta)(int a dmu)1.          (3.2)
```

Hence on centered anchor functions and mean-zero remote functions,

```text
C_(grid,N)a=theta Ca,
Q_(grid,N)H=theta QH.                                (3.3)
```

These identities hold for arbitrary bounded `H`, not only rectangles.

For the product witness put

```text
bar B_N=N^-1 sum_(a=1)^N F_(a,...,a),
bar D_N=N^-s sum_(alpha in [N]^s)F_alpha.            (3.4)
```

The bars denote probability normalization.  Theorem 2.1 gives exactly

```text
Q_N bar B_N=g,
Q_N bar D_N=N^(1-s)g.                                (3.5)
```

The standard Hilbert-normalized statistics are

```text
B_N=sqrt(N)bar B_N=N^-1/2 sum_aF_(a,...,a),
D_N=N^(s/2)bar D_N=N^-s/2 sum_alphaF_alpha.          (3.6)
```

Equivalently,

```text
D_N=product_(j=1)^s
       [N^-1/2 sum_(a=1)^N f_j(y_j^a)].              (3.6a)
```

Therefore

```text
Q_NB_N=sqrt(N)g,
Q_ND_N=N^(1-s/2)g,
Q_ND_N=N^((1-s)/2)Q_NB_N.                            (3.7)
```

Pairing with the actual anchor witness makes the origin tag explicit:

```text
<f_0,B_N>_(Lambda_N)=sqrt(N)beta,
<f_0,D_N>_(Lambda_N)=N^(1-s/2)beta.                  (3.8)
```

There is a second exact normalization check.  On the selector space
`[N]^s`, define

```text
b(alpha)=N^-1/2 1_(alpha constant),
d(alpha)=N^-s/2.                                    (3.9)
```

Then

```text
||b||_2=||d||_2=1,
<b,d>=N^((1-s)/2).                                  (3.10)
```

Equivalently, if `q` is uniform on the diagonal and `p` is uniform on the
whole grid, their Hellinger affinity is

```text
sum_alpha sqrt(q(alpha)p(alpha))=N^((1-s)/2).        (3.11)
```

Thus (3.7) is not a choice between probability and Hilbert conventions.
Probability normalization gives the mixture weight `N^(1-s)`; converting
both selector laws to unit Hilbert vectors gives its square-root angle
`N^((1-s)/2)`.

The word "Hilbert-normalized" here refers to the coefficient vectors in
(3.9), not to an assertion that `B_N,D_N` are unit vectors in
`L2(Lambda_N)`.  The shared directing variable makes their summands
nonorthogonal.  Formula (3.13) below gives the exact norm of `B_N`; the norm
of `D_N` depends on full-arm higher moments and is not determined by proper
marginals alone.  For example, the noisy-parity law of Section 6 satisfies

```text
||D_N||_2^2
 =1+2^(s-1)(N-1)N^(1-s)rho^2                        (3.11a)
```

for unit sign tests.  Thus (3.10) is exactly a selector-space angle, not a
silently asserted correlation coefficient of the two star observables.

### 3.1 The conditional-star common statistic is not a hierarchy CLT

Let `Z_a=psi(y^a)`.  Conditional on `x`, the `Z_a` are iid with mean
`g(x)`.  Exactly

```text
B_N=sqrt(N)g(x)+Xi_N,
E(Xi_N|x)=0,
||Xi_N||_2^2=||psi||_2^2-||g||_2^2,                 (3.12)
```

and

```text
||B_N||_2^2=||psi||_2^2+(N-1)||g||_2^2.             (3.13)
```

Thus a nonzero response is a growing directing displacement.  The
R-516/R-520/R-526/R-528 Gaussian moment theorems concern fixed observables
in the literal complete-grid hierarchy; they do not turn the growing
conditional-replica statistic (3.12) into a centered Gaussian.  Confusing
these two `B_N` constructions would erase precisely the origin response.

---

## 4. Nonlinear postprocessing and conditional squares

Equation (2.6) is an equality of measures.  Consequently, for every
bounded anchor test `a` and remote test `H`,

```text
int aH d lambda_(grid,N)-int a dmu int H dmu^s
 =theta[int aH d lambda-int a dmu int H dmu^s].      (4.1)
```

Replacing `H` by `Phi(H)` or by any other bounded measurable function of
the selected tuple leaves the factor `theta` unchanged.  Nonlinearity
after selection cannot undo the mixture coefficient.

There is also an exact square calculation.  The conditional kernel of
`lambda_(grid,N)` is

```text
kappa_(theta,x)=theta kappa_x+(1-theta)mu^s.         (4.2)
```

Delete the anchor after taking two conditional replicas.  If

```text
rho=int kappa_x tensor kappa_x dmu(x),               (4.3)
```

then

```text
int kappa_(theta,x) tensor kappa_(theta,x)dmu(x)
 =theta^2 rho+(1-theta^2)mu^(2s).                    (4.4)
```

The cross terms collapse to product because `int kappa_xdmu=mu^s`.
Therefore every conditional-square response energy is multiplied by
`theta^2=N^(2-2s)`.  Iterating the square raises, rather than removes, the
selector loss.

For the unattenuated original witness, normalize `|g|<=1` and put

```text
m_k=int |g|^(2k)dmu.                                 (4.5)
```

Every `m_k` is positive, but

```text
m_k decreases to mu{|g|=1}.                          (4.6)
```

Thus finite conditional powers retain a witness but do not create a
uniform hard floor.  A power-dependent division by `m_k` is an unbounded,
witness-specific renormalization, not a state-preserving Markov operation.

---

## 5. Fixed polynomials of all arm sums

One could apply a nonlinear function before reducing the star to one
selected tuple.  Proper marginal productness still forces a precise
coincidence loss.

Put

```text
U_(j,N)=N^-1/2 sum_(a=1)^N f_j(y_j^a),       1<=j<=s. (5.1)
```

### Theorem 5.1 (full-arm partition bound)

Assume `|f_j|<=1` and `int f_jdmu=0`.  For nonnegative integers
`k_1,...,k_s`, set `K=sum_jk_j` and

```text
M_k=product_(j=1)^s U_(j,N)^(k_j).                  (5.2)
```

If some `k_j=0`, then `E(M_k|x)` is constant.  If every `k_j>=1`, then

```text
||E(M_k|x)-E M_k||_infinity
 <=2 Bell(K) N^(1-s/2),                              (5.3)
```

where `Bell(K)` is the `K`-th Bell number.  Hence every fixed polynomial
`P(U_(1,N),...,U_(s,N))` has anchor-dependent part
`O_(P,s)(N^(1-s/2))`.

#### Proof

Expand (5.2).  An index assignment on the `K` labeled occurrences induces
a set partition `pi`; its blocks are the occurrences assigned to one arm.
For a block `B`, let `J(B)` be the set of physical roles occurring in it.
Conditional independence factors its contribution over the blocks.

If `J(B)` is proper, Lemma 1.1 says that its factor is

```text
product_(j in J(B)) int f_j^(m_(B,j))dmu,            (5.4)
```

which is independent of `x`.  A proper singleton block makes (5.4) zero.
If every block has proper role support, the whole contribution is constant
and disappears after subtracting `EM_k`.  Thus a surviving
anchor-dependent partition has `t>=1` full-role blocks, each of size at
least `s`, while every other block has size at least two.  If `b` is the
number of blocks,

```text
K>=ts+2(b-t),
b-K/2<=-t(s-2)/2<=1-s/2.                             (5.5)
```

There are `(N)_b<=N^b` injective assignments of arm labels to a fixed
partition.  The normalization in (5.2) is `N^(-K/2)`, every conditional
factor has modulus at most one, and centering costs at most a factor two.
Sum over the at most `Bell(K)` partitions.  If a role is absent, no block
can have full role support, proving the first assertion.  QED.

For example, with `D_N=product_jU_(j,N)`, every fixed power `D_N^q` has
an anchor-dependent part bounded by

```text
2 Bell(sq)N^(1-s/2).                                 (5.6)
```

The constant is intentionally not claimed uniform in `q`.  The theorem
separates the two regimes exactly: fixed nonlinear degree cannot remove
the coincidence power, while a growing degree would require new uniform
moment and combinatorial control.

---

## 6. Noisy parity and hard finite-group tests

### 6.1 Noisy binary parity

On signs define

```text
lambda_(r,rho)(x,y_1,...,y_s)
 =2^(-r)[1+rho x product_jy_j],       0<|rho|<=1.     (6.1)
```

Every proper marginal is uniform product and

```text
kappa_x(y)=2^(-s)[1+rho x product_jy_j],
g(x)=rho x                                             (6.2)
```

for `f_j(y)=y`.  Thus

```text
Q_NB_N=sqrt(N)rho x,
Q_ND_N=N^(1-s/2)rho x                                (6.3)
```

exactly, including at `|rho|=1`.

There is an exact generating-function audit.  With `U_j` as in (5.1),

```text
E[exp(sum_j t_jU_j)|x]
 =[product_j cosh(t_j/sqrt(N))
   +rho x product_j sinh(t_j/sqrt(N))]^N.            (6.4)
```

The anchor-dependent part is

```text
sum_(k odd) binom(N,k)rho^k
 [product_jcosh(t_j/sqrt(N))]^(N-k)
 [product_jsinh(t_j/sqrt(N))]^k.                     (6.5)
```

Taking two derivatives in every variable and then averaging over `x`
also verifies (3.11a): the all-even arm blocks contribute one, while two
full odd blocks contribute
`2^s binom(N,2)N^(-s)rho^2`.

Consequently even powers of `D_N` have zero correlation with `x`.  For
`s>=3` and each fixed odd `q`, differentiation gives

```text
E[xD_N^q]
 =rho(q!!)^s N^(1-s/2)+O_(s,q)(N^(-s/2)),            (6.6)
```

where `q!!=q(q-2)...1`.  Higher odd values of `k` in (6.5) have still
smaller powers of `N`.  (At the excluded edge `s=2`, they can have the
same order, consistently with the nondecaying exponent in (5.3).)  This
is an atom-by-atom verification in the relevant higher-arity range that a
fixed nonlinear power changes only the fixed coefficient, not the
selector exponent.

R-425 maps (6.1) at one deleted two-arm square to the parity law of arity
`2s` with coefficient `rho^2`.  After `n` lifts,

```text
r_n=2^n(r_0-2)+2,
rho_n=rho^(2^n).                                     (6.7)
```

Thus arbitrarily soft responses are compatible with every structural
hypothesis, and arity amplification can make them softer.

### 6.2 Hard finite-group PI laws

Let `G` be a finite abelian group and let `lambda_G` be Haar measure on

```text
{(x_0,...,x_s) in G^(s+1): x_0+...+x_s=0}.           (6.8)
```

Every proper coordinate marginal is Haar product.  For a nontrivial
character `chi`, take `f_j=chi`.  Then

```text
Q(product_jf_j)(x)=chi(-x),                          (6.9)
```

which has modulus one.  Nevertheless every nonconstant arm selection has
conditional product law and zero character expectation, while a constant
selection gives (6.9).  Equations (2.6), (3.7), and (3.10) therefore hold
with a hard response.

Powers do not manufacture a hidden floor: `chi(-x)^q` is another unit
character when `chi^q` is nontrivial and is constant when `chi^q=1`.
The first case retains the same selector count; the second loses the
anchor tag.  Hence noisy parity and hard finite-group PI laws isolate two
independent facts: inherited witnesses may be arbitrarily soft, and even a
perfectly hard witness suffers the exact complete-grid attenuation.

These finite laws are implication stresses for the conditional/Markov
calculation.  They are not asserted here to be off-diagonal clusters of a
mixing one-`T` system, so they do not by themselves refute a theorem using
additional graph-origin information.

---

## 7. High-chaos growth versus the certified moment windows

Let now `N_d=r^d` be the number of depth-`d` words in a literal arity-`r`
hierarchy, and retain `s=r-1`.  The unit selector angle is

```text
a_d=N_d^((1-s)/2)=r^(-d(r-2)/2).                     (7.1)
```

For a normalized rank-one payload, the Gaussian comparator for the common
statistic is one standard Gaussian `G`, while the decoupled comparator is
the product `Z_s=product_(j=1)^sG_j` of independent standard Gaussians.
At each even order inside a certified moment window, the corresponding
physical moments converge to these comparator moments.  No full CLT and
no simultaneous control of all orders is asserted.  For every `p>=2`,
the comparator norms satisfy

```text
||Z_s||_p/||G||_p=||G||_p^(s-1)
 <=(p-1)^((s-1)/2).                                 (7.2)
```

The last inequality is the standard Gaussian hypercontractive bound.  If
one optimistically treats the whole high-chaos norm ratio as usable
amplification, (7.1)--(7.2) give

```text
a_d ||Z_s||_p/||G||_p
 <=[(p-1)/N_d]^((s-1)/2).                            (7.3)
```

Therefore `p` must be comparable with `N_d`, not merely with `r`, before
high-chaos growth can numerically match the selector loss.  This is only a
necessary numerical test: norm growth by itself does not construct a
positive multiplicative rematching.

The current physical moment ledger is:

| input | arity range | certified total degree |
|---|---:|---:|
| R-516 (with R-511/R-517) | `r>=5` | `2r` |
| R-520 (with R-523/R-524) | `r>=6` | `2r+1` |
| R-526 | `r>=8` | `2r+2` |
| R-528 | `r=6,7` | `2r+2` |

Thus the largest certified even `L^p` order is `p=10` at `r=5` and
`p=2r+2` at every `r>=6`.  In all cases `p-1<=2r+1`, so (7.3) is at most

```text
[(2r+1)/r^d]^((r-2)/2).                              (7.4)
```

For every fixed `r`, (7.4) tends to zero exponentially in `d`.  Already
at `d=2`, `2r+1<r^2` for every relevant arity.  At `d=1` the numerical
inequality need not be small, but the cited theorems are conclusions as
`d->infinity`; they do not identify a one-level law with its Gaussian or
chaos limit.  Nor does convergence of each fixed moment authorize a
choice `p=p_d` growing like `r^d`.

### 7.1 Joint arity, depth, and moment choices

Iterated R-425 amplification gives

```text
r_n=2^n(r_0-2)+2,
s_n=r_n-1.                                           (7.5)
```

At each new arity the certified moment window is still only linear in
`r_n`.  If depths `d_n` are chosen large enough to invoke the separate
hierarchy limits, then eventually `d_n>=2`, and the optimistic factor is
bounded by

```text
[(2r_n+1)/r_n^(d_n)]^((r_n-2)/2)->0.                 (7.6)
```

The joining and response also change with `n`; in the parity stress their
strength is `|rho|^(2^n)`.  Hence a diagonal choice of arity, depth, and
moment does not retain the original fixed witness.

Choosing a small external arm count `N<=2r+2` does not repair (7.6).  The
complete depth-`d` word statistic has `r^d` role choices.  A selector using
only `N` arms is a different sparse statistic, and scaling it to the full
grid reintroduces the missing square-root normalization.  Identifying its
arms with all physical words would require a separate rematching theorem.

---

## 8. Arity amplification and chronology

For each fixed `N`, the conditional star (0.2) does have ordinary one-`T`
provenance.  Choose its `N` row indices successively.  When the next index
is sent to infinity, every earlier graph pullback is frozen and becomes
one fixed anchor test.  Weak convergence then inserts one more factor
`kappa_x`; a diagonalization over a countable determining algebra and
increasing separation requests gives one ordinary separated tuple.  No
relative-product continuity is used.

This licensed fact has three precise limits.

1. The star including its anchor is not proper-product once it contains a
   full old arm as a proper marginal.  After deleting the anchor, the
   `N=2` star is proper-product, but for `N>=3` the proper marginal retaining
   two complete arms is the nonproduct deleted square.  Therefore only the
   two-arm deletion iterates the R-425/R-516 hypotheses.
2. A conditional star of `N_d=r^d` separately escaping rows is not the
   literal depth-`d` grid.  The former groups complete replicas; the latter
   interleaves row limits level by level.  Passing between them exchanges
   moving nested WOT limits.  Qualitative graph convergence supplies no
   such exchange.
3. The independent selector in Corollary 2.2 is a convex Markov average
   of deterministic coordinate projections.  It is not an exact
   role-dependent permutation of one graph row, and its inverse on the
   unit selector vectors has norm at least

   ```text
   a_(N,s)^(-1)=N^((s-1)/2).                          (8.1)
   ```

   Hence the inverse cannot be a contraction or a state-preserving Markov
   map.

If one uses the only iterable choice `N=2` at every amplified stage, the
product of the selector angles through stage `n-1` is already

```text
product_(k=0)^(n-1)2^((1-s_k)/2)
 =2^(-(r_0-2)(2^n-1)/2).                             (8.2)
```

This loss is present even for the hard group laws, before any inherited
response softness is included.

---

## 9. The exact finite-depth physical diagonal extractor

The preceding selector calculation is intrinsic to one proper-product
row.  We now attach it to the literal physical hierarchy without replacing
that hierarchy by an iid tensor tower.  This gives an exact all-depth
identity which is stronger than a comparison of scalar moments.

Fix a target role `a`.  At depth `d` write

```text
H_d=L2_0(eta_d),             W_d=[r]^d,
n_d=|W_d|=r^d,               beta_d=n_d^((1-s)/2).   (9.1)
```

Let

```text
C_(a,d):H_d -> tensor_(i!=a)H_d,
Q_(a,d)=C_(a,d)^*                                      (9.2)
```

be respectively the pure-top cochannel and the remote-to-target
conditional expectation for the proper-product joining of the oldest
innermost slabs of `eta_(d+1)`.  For `u in W_d` let

```text
J_u:H_0->H_d                                           (9.3)
```

be the persistent cell embedding.  If

```text
v=(v_i)_(i!=a) in W_d^s,
M_(a,v)=tensor_(i!=a)J_(v_i),                         (9.4)
```

then the ranges of the maps `M_(a,v)` are mutually orthogonal.  For a
top payload

```text
y in K_(a,0)=tensor_(i!=a)H_0,
q=C_(a,0)^*y in H_0,                                  (9.5)
```

and an arbitrary coefficient array `c in ell_2(W_d^s)`, put

```text
H_(c,y)=sum_(v in W_d^s)c(v)M_(a,v)y.                (9.6)
```

### Theorem 9.1 (finite-depth diagonal extraction)

For every depth, target orientation, coefficient array, and top payload,

```text
Q_(a,d)H_(c,y)
 =sum_(u in W_d)c(u,...,u)J_uq,                      (9.7)

||Q_(a,d)H_(c,y)||_2^2
 =sum_(u in W_d)|c(u,...,u)|^2 ||q||_2^2.            (9.8)
```

In particular, if `c` vanishes on the complete diagonal, then

```text
E(H_(c,y) | target slab)=0                           (9.9)
```

identically.  This is exact mixed-arm annihilation, not asymptotic
decorrelation.

#### Proof

R-442's parastrophic diagonal-support theorem, in the same physical
oldest-innermost orientation, states

```text
C_(a,d)^*M_(a,v)y
 =0,                                      v nonconstant,
 =J_u C_(a,0)^*y,                         v=(u,...,u). (9.10)
```

Summing (9.10) with the coefficients `c(v)` proves (9.7).  Distinct
`J_uH_0` are orthogonal, so Pythagoras gives (9.8).  Everything is a
finite sum; no interchange of limits, conditional expectations, or
approximations occurs.  QED.

Define the unit common and flat arrays

```text
b_d(v)=n_d^(-1/2)1_(v constant),
d_d(v)=n_d^(-s/2),                                   (9.11)
```

and the corresponding physical statistics

```text
F_d=H_(b_d,y)=B_(a,d)y,
G_d=H_(d_d,y)=D_(a,d)y,
Z_d=A_dq=n_d^(-1/2)sum_uJ_uq.                       (9.12)
```

Theorem 9.1 gives the exact comparison

```text
E(F_d | target)=Z_d,
E(G_d | target)=beta_d Z_d,
beta_d=r^(-d(r-2)/2).                                (9.13)
```

Both `B_(a,d)` and `D_(a,d)` are isometries.  Thus the coefficient in
(9.13) is not caused by a mismatch of input norms.  It is exactly the
Hilbert angle between the diagonal and flat address selectors.

### 9.1 All conditional-star moments

Disintegrate the completed physical slab joining as

```text
eta_(d+1)(dz,dy)=eta_d(dz) kappa_(d,z)(dy),           (9.14)
```

where `z` is the target slab and `y` denotes its `s` remote slabs.  For
`m>=1`, form the grouped conditional star

```text
Sigma_(m,d)(dz,dy^1,...,dy^m)
 =eta_d(dz) product_(alpha=1)^m kappa_(d,z)(dy^alpha). (9.15)
```

For possibly different arrays and bounded algebraic top payloads,
conditional independence and Theorem 9.1 give the exact identity

```text
int product_(alpha=1)^m H_(c_alpha,y_alpha)(y^alpha)
                         dSigma_(m,d)
 =int_(eta_d) product_(alpha=1)^m
      [sum_u c_alpha(u,...,u)J_uq_alpha](z),          (9.16)
```

where `q_alpha=C_(a,0)^*y_alpha`.  Hence a factor whose address array has
zero diagonal annihilates the entire mixed-star moment.  If every factor
is either common (`F`) or rematched (`G`), then

```text
int product_alpha U_alpha dSigma_(m,d)
 =beta_d^(#{alpha:U_alpha=G_alpha})
   int_(eta_d)product_alpha A_dq_alpha.               (9.17)
```

Formula (9.17) is the full multilinear common-to-rematched comparison
available from the physical cochannels.  It retains the ordinary
hierarchy order inside `eta_d`; no Gaussian limit is used.  The bounded
formula extends, by truncation and Holder, whenever the displayed product
is uniformly integrable.  No such extension is silently claimed for an
arbitrary collection of merely `L2` payloads when `m>2`.

### 9.2 Exact replica cost of cancelling the selector loss

Take one real payload `y`, and in (9.15) let `G_d^1,...,G_d^m` be the
conditionally iid copies of `G_d`.  The unbiased linear reconstruction

```text
Zhat_(m,d)=(m beta_d)^(-1)sum_(alpha=1)^m G_d^alpha  (9.18)
```

has the exact error

```text
||Zhat_(m,d)-Z_d||_2^2
 =[||y||_2^2-beta_d^2||q||_2^2]/(m beta_d^2).        (9.19)
```

Indeed, conditionally on the target the summands are iid with mean
`beta_dZ_d`; their centered cross terms vanish.  Also

```text
||G_d||_2=||y||_2,       ||beta_dZ_d||_2=beta_d||q||_2,
```

which proves (9.19).  Unless `y=0`, for all sufficiently large `d` the
right side is bounded below by

```text
(1/2)||y||_2^2/(m beta_d^2).                         (9.20)
```

Thus this reconstruction converges only if

```text
m beta_d^2 -> infinity,
m >> beta_d^(-2)=r^(d(r-2)).                         (9.21)
```

The analogous common-arm average has error

```text
[||y||_2^2-||q||_2^2]/m,                             (9.22)
```

with no depth loss.  At the purely moment level, (9.17) says

```text
E product_(alpha=1)^m G_d^alpha
 =beta_d^m E Z_d^m.                                  (9.23)
```

Dividing by `beta_d^m` recovers the moment but gives every input factor
`L2` norm `beta_d^(-1)||y||_2`.  This is a depth-dependent unbounded
renormalization, not a positive-unital comparison.

### 9.3 Nonlinear reconstruction stresses

The scale in (9.21) is not an artifact of using the sample mean.  Two
elementary scalar channels satisfy the same conditional-mean identity and
give a sharp audit against arbitrary nonlinear decoders.

For the binary stress, let `X` be a fair sign and, conditionally on `X`,
let

```text
V_alpha=X xi_alpha,
P{xi_alpha=1}=(1+beta)/2                             (9.24)
```

independently.  Then `E(V_alpha|X)=beta X`.  The Hellinger affinity of
the laws of `(V_1,...,V_m)` under `X=1` and `X=-1` is exactly

```text
(1-beta^2)^(m/2).                                    (9.25)
```

Consequently no uniformly bounded nonlinear statistic has a nonvanishing
distinguishing advantage between the two anchor values when
`m beta^2->0`, while majority reconstructs `X` with error at
most `exp(-m beta^2/2)` when `m beta^2->infinity` (the inessential
constant may be improved).  Noisy parity (6.1)--(6.2) realizes this binary
channel at depth zero, with `beta` replaced by its parity coefficient.

For the Gaussian stress, let `Z,E_1,...,E_m` be independent standard
Gaussians and

```text
V_alpha=beta Z+sqrt(1-beta^2)E_alpha.                (9.26)
```

The full nonlinear conditional expectation is linear and its explained
variance and posterior error are exactly

```text
||E(Z|V_1,...,V_m)||_2^2
 =m beta^2/[1+(m-1)beta^2],

||Z-E(Z|V_1,...,V_m)||_2^2
 =(1-beta^2)/[1+(m-1)beta^2].                        (9.27)
```

Thus even the optimal decoder has the threshold `m beta^2`.  The binary
and Gaussian models are implication stresses for nonlinear amplification;
they are not asserted to realize the depth-`d` grouped physical star.

### 9.4 Origin and chronology audit

Equations (9.7)--(9.23) are exact consequences of the *physical* ordered
hierarchy because their only nontrivial input is the all-target
parastrophic identity (9.10).  However, for `d>=1` the grouped relative
product (9.15) is formed after the depth-`d` hierarchy has been completed.
The literal hierarchy of an R-425 amplified row instead interleaves the
replica choices level by level.  At depth two the two orders are

```text
(a_1,a_2),(b_1,b_2)             grouped star,
(a_1,b_1),(a_2,b_2)             amplified hierarchy. (9.28)
```

Identifying them exchanges moving ordinary WOT limits and is precisely
the chronology step rejected in R-519.  At `d=0`, every fixed finite star
has ordinary one-`T` provenance, and after deleting the anchor the
two-arm star is the genuine R-425 proper-product row.  At positive depth,
(9.15) is an exact probability coupling of the completed physical law,
but no graph-origin or interleaving identity is inferred.

This distinction is decisive.  The exact star formulas do produce a
common-to-rematched comparison, but either it carries the factor
`beta_d`, requires `r^(d(r-2))` grouped replicas, or uses the unbounded
division in (9.23).  None of those operations is a fixed-arity,
state-preserving common-to-rematched bridge inside the literal physical
hierarchy.

There is one tempting but invalid identification worth isolating.  If the
number of grouped star arms is chosen to be `m=n_d=r^d`, then the Hilbert
selector angle in (3.10) is numerically equal to `beta_d`.  The two labels
are nevertheless different: the former is a replica label outside the
completed grid, while the latter is a persistent word address inside each
physical role.  Turning this numerical equality into a map is exactly the
grouped/interleaved exchange in (9.28), not an additional identity.

---

## 10. Exact conclusion and the missing mechanism

The conditional-star route proves the following exact positive statement:

```text
common selector law  --independent role selection-->
N^(1-s)lambda+(1-N^(1-s))mu^(s+1),                 (10.1)
```

or, on the target conditional means of the unit common/complete selector
statistics,

```text
Q_ND_N=N^((1-s)/2)Q_NB_N.                          (10.2)
```

It does not prove an unattenuated positive arrow from `B_N` to `D_N`.

At literal depth `d`, Theorem 9.1 additionally proves that the physical
remote-to-target conditional expectation is exactly the complete-address
diagonal extractor.  The resulting grouped-star identity (9.17) charges
one factor `r^(-d(r-2)/2)` for every rematched arm.  This is the strongest
all-depth bridge proved here; its coefficient and chronology restrictions
are explicit.

Fixed nonlinear powers preserve the full-arm coincidence exponent;
postselection nonlinearities preserve the exact mixture coefficient;
conditional squares square it; and arity amplification worsens both the
selector exponent and, in legitimate soft examples, the witness.  The
certified Gaussian moment windows are too short by the depth factor:
their order is `O(r)`, whereas even optimistic compensation requires
order comparable with `r^d`.

Accordingly a successful continuation must add at least one genuinely new
ingredient:

1. an exact origin-sensitive, positive, state-preserving rematching whose
   centered cochannel action is not (3.3); or
2. uniform growing-moment control at `p_d>=c r^d` for the same fixed
   joining and witness, plus a physical multiplicative comparison on that
   response algebra.

Neither an exchange of the grouped and interleaved WOT limits nor a formal
Hilbert partial isometry may substitute for these statements.  This is a
sharp boundary for the conditional-star/complete-grid proposal; it is not
a no-go theorem for every possible origin argument and does not prove
unrestricted multiple mixing.

## 11. Theorem and circularity checklist

1. The only dynamical hypotheses used are invertibility, twofold mixing,
   the selected proper-product off-diagonal cluster, and the literal
   ordered hierarchy identities already certified for that cluster.
2. The selector mixture (2.6), cochannel formulas (3.1)--(3.7), partition
   bound (5.3), and physical diagonal extraction (9.7)--(9.8) are exact
   finite probability/Hilbert identities.  None assumes a rate of mixing
   or any higher-order limit.
3. Multilinear star formula (9.16) is asserted for bounded payloads (and
   only for Holder-licensed extensions).  No product of arbitrary `L2`
   variables is inserted.
4. Ordinary one-`T` graph origin is asserted for a fixed base conditional
   star only.  It is not asserted for the randomized selector output or
   for the grouped positive-depth star.
5. The grouped/interleaved identity needed to import (9.17) into an
   amplified literal hierarchy is explicitly not used.  Thus R-519's
   missing WOT-limit interchange is not hidden in the proof.
6. The parity, finite-group, binary-channel, and Gaussian calculations are
   implication stresses.  Only the depth-zero parity and finite-group laws
   are claimed as exact proper-product probability models; none is claimed
   to be a counterexample to the one-`T` conjecture.
7. No pairwise-independent joining is declared product, no fixed moment
   window is promoted to a full CLT, and no attenuation coefficient is
   divided out by a positive-unital contraction.

**Status.** Completed/registered exact conditional-star computation,
finite-depth physical diagonal extractor, nonlinear-amplification audit,
and corrected origin boundary.  No unrestricted multiple-mixing
conclusion is claimed.
