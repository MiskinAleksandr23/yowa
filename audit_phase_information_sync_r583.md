# R-583 — Independent audit of phase-information synchronization

## 0. Verdict

This report audits R-580 without assuming its conclusions.  The
disintegration, information, threshold, block-influence, Fejer, and
fixed-before-moving pullback arguments survive.  Two qualifications are
material.

Let `r=s+1>=3`, let

```text
P_m=sum_(i=0)^s u^(a_i(m)),       a_0(m)=0,                    (0.1)
```

have fixed weight `r` and pairwise escaping support, and let the lifted row
joining `Lambda` have product law on every proper collection of complete
role processes.  Put

```text
Z_t=product_(i=0)^s (X_i)_t,
G=E(Z_0 | I),
rho=EG,
beta=Var(G),                                               (0.2)
```

where `I` is the pullback of the diagonal invariant sigma-algebra of the
two-coordinate graph limit.

The independently verified statements are:

1. `I` is independent of every proper complete-role sigma-algebra.  The
   conditional time-zero law is exactly

   ```text
   P(X_i=e_i for every i | I)=2^(-r)(1+G product_i e_i).    (0.3)
   ```

2. With natural logarithms and

   ```text
   Delta(t)=((1+t)log(1+t)+(1-t)log(1-t))/2,               (0.4)
   ```

   every nontrivial all-role cut satisfies

   ```text
   I(X_A;X_B | X_C)=Delta(rho),
   I(X_A;X_B | X_C,I)=E Delta(G),                          (0.5)
   I(I;X_[r])=I(I;Z_0)=E Delta(G)-Delta(rho)>=beta/2.      (0.6)
   ```

   The constant `1/2` is correct and globally valid; it is locally sharp at
   `rho=0`.

3. There is an invariant root-process event `A` with, for every `k`,

   ```text
   P(A intersect {Z_k=1})-P(A)P(Z_k=1)>=beta/4.            (0.7)
   ```

   The absolute value in R-580 can be replaced by a positive sign.  Finite
   root-cylinder events approximate `A` while losing arbitrarily little in
   (0.7).

4. If a full-row event `C` approximates `A`, every entire role block has a
   quantitatively nonzero conditional-variance influence.  This is a
   complete-role statement and gives no individual physical coordinate.

5. Fejer recurrence gives a bounded correction to every prescribed
   internal difference in the **limiting** root process.  Its only licensed
   source pullback fixes the old stage `m` and its integer `k_m` before a
   later graph stage `n` is chosen:

   ```text
   c(k_m)=lim_(n->infinity)
      [nu_hat((1+u^k_m)P_n)-rho_n^2].                      (0.8)
   ```

   Nothing in disintegration, information, or Fejer averaging permits
   `n=m`.

6. R-580's generic Laurent counts are not universal.  The exact count is

   ```text
   wt((1+u^k)P_m)=2(r-|supp(P_m) intersect (supp(P_m)+k)|). (0.9)
   ```

   A nonzero bounded correction may itself be another internal difference.
   For arithmetic-progression supports, one internal shift cancels down to
   a binomial of weight two.  Thus a same-stage coefficient can descend for
   high-overlap shapes.  What survives uniformly is only that Fejer
   alignment controls neither the overlap multiplicity nor the diagonal
   coefficient for arbitrary shapes.

7. The scalar theorem is correct: a law satisfying

   ```text
   G =_law product_(j=1)^s G_j                              (0.10)
   ```

   for iid copies is either `G=0` a.s. or has `|G|=1` a.s.; a nonzero mean
   removes the zero case.  But `product_j G_j` is only the root parameter
   conditional on the input invariant labels.  It need not equal the
   maximal invariant projection of the convolved output.  Independent
   copies can create new invariant relative phases through spectral
   resonance.  The universally valid second-moment relation is an
   inequality in the nondescending direction.

8. A shared-label identity is decisively weaker.  A nonconstant
   `G in {0,1}` obeys `G^s=G` for every `s` and remains soft.  Therefore the
   physical reverse map must be compared with genuinely independent labels,
   and a no-new-invariants theorem is needed before their second moment is
   `a^s`.

9. The final hard-root contradiction is not a consequence of proper-role
   independence alone.  It depends on R-575's invocation of the R-099
   homogeneous norm-one exclusion (or the R-105 Pinsker-localized typed
   version), hence on actual one-generator off-diagonal-cluster provenance.
   An explicit stationary joining with iid Bernoulli proper marginals has a
   biased invariant hard parity and shows why this dependency is essential.

The strongest surviving proof target is therefore more specific than
plain continuity of invariant second moments: prove a same-stage diagonal
overlap theorem, or prove both output-phase continuity **and** absence of
new invariant resonances so that the actual output projection equals the
independent-label conditional parameter.  Neither statement is proved.

All logarithms below are natural.

---

## 1. Assumptions and the lifted joining

Let `nu` be a stationary fair-sign process mixing through order `s`.  Assume

```text
min_(i>0)|a_i(m)| -> infinity,
min_(i!=j)|a_i(m)-a_j(m)| -> infinity,                       (1.1)
```

and pass to a subsequence on which

```text
Lambda_m=Law((S^(a_i(m))X)_(i=0)^s) -> Lambda.              (1.2)
```

Every proper collection of complete role processes under `Lambda` has law
`nu^J`.  This follows by testing finitely many fixed cylinders in each role
and applying order-`s` mixing after the role offsets separate.  It is a
process statement, not merely a time-zero statement.

The map

```text
(x_0,...,x_s) |-> (x_0,product_(i=1)^s x_i)                 (1.3)
```

gives the graph limit `gamma`, and its root process is

```text
Z_t=product_(i=0)^s (x_i)_t.                               (1.4)
```

Let `I` denote the pullback of `I_gamma`.  No ergodic-component mixing is
assumed anywhere in Sections 2--6.

---

## 2. Disintegration and proper-role independence

### Proposition 2.1 (sigma-algebra independence)

For every proper `J subsetneq {0,...,s}`, every invariant event `A in I`,
and every event `C` measurable with respect to the complete processes in
roles `J`,

```text
P(A intersect C)=P(A)P(C).                                (2.1)
```

Equivalently,

```text
Law((X_j)_(j in J) | I)=nu^J                              (2.2)
```

almost surely.

#### Independent proof

For bounded `H in L2(I)`, equivariance of conditional expectation makes

```text
E(H | sigma(X_j:j in J))                                  (2.3)
```

invariant under the synchronous product shift on the `J` roles.  The
system `nu^J` is mixing, hence ergodic.  Expression (2.3) is therefore the
constant `EH`.  Testing first indicators and then a monotone class gives
(2.1)--(2.2).

The proof uses only ergodicity of each proper process marginal after that
marginal has been identified.  It does not use the Fourier-square sign of
the original coefficients.

### Proposition 2.2 (conditional parity disintegration)

For every `e=(e_0,...,e_s) in {-1,1}^r`,

```text
P(X_i(0)=e_i for all i | I)
  =2^(-r)(1+G product_i e_i).                             (2.4)
```

#### Independent proof

On the Boolean cube, the conditional Walsh coefficient of any nonempty
proper role set is zero by Proposition 2.1 and fairness.  The empty
coefficient is one, and the complete coefficient is

```text
E(product_i X_i(0) | I)=G.                                (2.5)
```

Walsh inversion gives (2.4).  Since `G in [-1,1]`, all displayed atom
probabilities are nonnegative.

For an invariant event `A`, integrating (2.4) gives the useful measurable-
set identity

```text
P(A intersect {X_i(0)=e_i for all i})
 =2^(-r)[P(A)+(product_i e_i) E(1_A G)].                  (2.6)
```

Conditioned on the parity `Z_0`, the row is uniform within its parity class
and independent of `I`.  Thus the Markov sufficiency statement

```text
I(I;X_[r])=I(I;Z_0)                                      (2.7)
```

is exact.  This remains meaningful when `I` is treated as a sigma-algebra
rather than as a preselected countable label.

---

## 3. All-cut information and the Jensen constant

Let `A,B,C` partition the role set, with `A` and `B` nonempty.  Under a
pure-parity row with deterministic parameter `t`, every proper role marginal
is uniform product, while

```text
H(X_[r])=(r-1)log 2+h_2((1+t)/2).                         (3.1)
```

Consequently

```text
I(X_A;X_B | X_C)=log 2-h_2((1+t)/2)=Delta(t).            (3.2)
```

Applying (3.2) to the unconditional parameter `rho` and then fiberwise to
(2.4) proves

```text
I(X_A;X_B | X_C)=Delta(rho),                             (3.3)
I(X_A;X_B | X_C,I)=E Delta(G).                           (3.4)
```

No factor depending on `r`, the cut sizes, or the number of intervening
roles is missing.

The phase information is

```text
I(I;X_[r])=E Delta(G)-Delta(rho).                        (3.5)
```

On `(-1,1)`,

```text
Delta''(t)=1/(1-t^2)>=1.                                 (3.6)
```

One-strong convexity around `rho`, followed by expectation, yields

```text
E Delta(G)-Delta(rho)>=E(G-rho)^2/2=beta/2.             (3.7)
```

If `rho` is an endpoint then `G=rho` a.s. and both sides vanish.  Otherwise
endpoint values of `G` follow by continuity.  The constant is sharp in the
universal sense: for symmetric `G in {-epsilon,+epsilon}`,

```text
[E Delta(G)-Delta(EG)]/Var(G)=Delta(epsilon)/epsilon^2
  ->1/2.                                                  (3.8)
```

Thus the information constants and logarithm normalization in R-580 are
accepted.

---

## 4. Threshold covariance and measurable-set formulation

Conditional expectation gives

```text
Cov(G,Z_0)=EG^2-rho^2=beta.                              (4.1)
```

For `-1<G<1`, layer cake gives

```text
G=-1+integral_(-1)^1 1_{G>t} dt.                        (4.2)
```

Taking covariance with `Z_0` shows that the integral of
`Cov(1_{G>t},Z_0)` is `beta`.  Hence some `t in (-1,1)` has

```text
Cov(1_{G>t},Z_0)>=beta/2.                               (4.3)
```

The sign can be chosen positive; an absolute value is unnecessary.  Put

```text
A={G>t}.                                                  (4.4)
```

Mean ergodic averages of `Z` converge in `L2` to `G`, so `G` and `A` are
measurable in the root-process sigma-algebra.  Invariance of `A` gives
(4.3) with `Z_k` for every integer `k`.

Let `E_k={Z_k=1}`.  Since `1_(E_k)=(1+Z_k)/2`,

```text
P(A intersect E_k)-P(A)P(E_k)
  =Cov(1_A,Z_k)/2>=beta/4                                (4.5)
```

for every `k`.  This is the strongest direct indicator statement.

Because `A` belongs to the two-sided root-process sigma-algebra, for every
`epsilon>0` there is a finite root-cylinder event `C` with

```text
P(A triangle C)<epsilon.                                (4.6)
```

For each fixed `k`,

```text
P(C intersect E_k)-P(C)P(E_k)>=beta/4-epsilon.          (4.7)
```

Indeed the two covariance expressions differ by
`E[(1_C-1_A)(1_(E_k)-P(E_k))]`, whose magnitude is at most the symmetric-
difference probability.  The order of choices is essential: `C` is fixed
in the limiting process before graph convergence is invoked.  There is no
uniform conclusion for a moving `k=k_m` or a growing cylinder window.

---

## 5. Entire-role influence and its event version

Let `B=1_A`, `v=Var(B)>0`, and let `F` be a full-row statistic with

```text
||F-B||_2<=epsilon.                                      (5.1)
```

For a role `i`, let `X_(-i)` denote all other complete role processes.
Proposition 2.1 gives

```text
E(B-EB | X_(-i))=0.                                     (5.2)
```

Therefore

```text
E[(B-EB)F]
 =E[(B-EB)(F-E(F|X_(-i)))]                              (5.3)
```

and the left side is at least `v-sqrt(v)epsilon`.  Cauchy--Schwarz proves

```text
||F-E(F|X_(-i))||_2>=(sqrt(v)-epsilon)_+.               (5.4)
```

This accepts R-580's block-influence lemma, including its constant.

For a measurable full-row event `C` with

```text
P(A triangle C)=delta,                                  (5.5)
```

take `F=1_C` and `epsilon=sqrt(delta)`.  Then

```text
E Var(1_C | X_(-i))
 >=(sqrt(P(A)(1-P(A)))-sqrt(delta))_+^2                 (5.6)
```

for every role `i`.  At `C=A`, the left side is exactly `v`, because `A`
is independent of every proper role collection.

The conclusion concerns resampling or revealing an entire complete role
process.  It does not authorize product resampling of time coordinates in a
dependent stationary root process.  For a finite root-window decoder,
every nonconstant Walsh term remains

```text
product_(k in K)Z_k
  =product_(i=0)^s product_(k in K)(X_i)_k,             (5.7)

so a derivative in a root time coordinate still retains all `r` role
blocks.  The influence route therefore detects full-coalition secrecy but
does not lower role order.

---

## 6. Fejer alignment and the exact source quantifiers

Set

```text
z=Z_0-rho,
c(k)=E[z(z o D^k)].                                     (6.1)
```

Let `A_L=L^(-1)sum_(j=0)^(L-1)D^j`.  The mean ergodic theorem gives
`A_Lz->G-rho` in `L2`.  For every `a in Z`,

```text
1/L sum_(j=0)^(L-1)c(a+j)
 =<z,D^a A_Lz>,                                         (6.2)
```

and

```text
|<z,D^a(A_Lz-(G-rho))>|
 <=||z||_2 ||A_Lz-(G-rho)||_2.                          (6.3)
```

The bound is independent of `a`, while

```text
<z,D^a(G-rho)>=<z,G-rho>=beta.                          (6.4)
```

Thus

```text
lim_(L->infinity) sup_(a in Z)
 |L^(-1)sum_(j<L)c(a+j)-beta|=0.                        (6.5)
```

This proves the syndetic conclusion exactly as stated in R-580.  Choose
`L_0` so every length-`L_0` average is at least `beta/2`.  Then for each
integer `d`, some `e in {0,...,L_0-1}` has

```text
c(d+e)>=beta/2.                                         (6.6)
```

For an internal difference

```text
d_m=a_p(m)-a_q(m),                                      (6.7)
```

finite pigeonhole permits a subsequence and one fixed `e` with

```text
c(k_m)>=beta/2,       k_m=d_m+e.                        (6.8)
```

### Proposition 6.1 (licensed fixed-`m` pullback)

For every fixed retained index `m`, `k_m` is now one fixed Laurent shift.
Graph convergence gives

```text
c(k_m)=lim_(n->infinity)
 [nu_hat((1+u^k_m)P_n)-rho_n^2].                        (6.9)
```

Hence a later stage `n_m` may be chosen so that

```text
nu_hat((1+u^k_m)P_(n_m))-rho_(n_m)^2>=beta/3.           (6.10)
```

The audit accepts (6.9)--(6.10).  The indices have different jobs:

```text
m: chooses an internal difference of the old support;
n: tends to infinity only after that integer has become a fixed test.    (6.11)
```

Replacing `n` by `m` is not a diagonal extraction from (6.9).  It reverses
the quantifiers.  The majority-multiplexer ledger in Section 10 realizes
this failure with positive-definite stationary covariances and one fixed
source.

The indicator form is equally explicit.  Let

```text
W_n=chi_(P_n),
p_n=P_nu(W_n=1)=(1+rho_n)/2.                            (6.12)
```

Then (6.10) is equivalent to

```text
P(W_(n_m)=1, S^(-k_m)W_(n_m)=1)-p_(n_m)^2>=beta/12.    (6.13)
```

No analogous lower bound with `n_m=m` has been proved.

---

## 7. Laurent overlap audit and correction

Write `S_m=supp(P_m)` and, for `k!=0`,

```text
h_m(k)=|S_m intersect (S_m+k)|.                         (7.1)
```

Over `F_2`, multiplication by `1+u^k` takes symmetric difference, so

```text
supp((1+u^k)P_m)=S_m triangle (S_m+k),
wt((1+u^k)P_m)=2(r-h_m(k)).                             (7.2)
```

If `k` is an internal difference then `h_m(k)>=1`.  The value `2r-2` is the
generic case `h_m(k)=1`; it is not a universal count.

### 7.1 A bounded correction can still cancel

Take

```text
S_m={0,m,2m+1},
d_m=m,
e=1.                                                     (7.3)
```

Although `e` is nonzero,

```text
d_m+e=m+1=(2m+1)-m                                     (7.4)
```

is another internal difference.  Thus `h_m(d_m+e)=1` and the output has
weight four, not six.  Pairwise support separation does not prevent two
internal differences from remaining a bounded distance apart.

### 7.2 One internal shift can genuinely lower order

For fixed `r` let

```text
S_m={0,m,2m,...,(r-1)m}.                                (7.5)
```

The support is pairwise escaping, but

```text
(1+u^m)P_m=1+u^(rm),
h_m(m)=r-1.                                              (7.6)
```

The resulting weight is two, which is below `r` for every `r>=3`.
Therefore a licensed same-stage coefficient at a high-overlap internal
difference can itself be an order descent.

The correct negative conclusion is narrower: Fejer recurrence selects a
nearby shift using only the limiting covariance and provides no lower bound
on `h_m(k_m)`.  For a Sidon-like support one has only `h_m(k_m)=1`, while an
old internal difference may have `h_n(k_m)=0` at every sufficiently later
superlacunary stage.  Hence neither useful overlap nor useless overlap is
forced uniformly.  R-580's proposed general descent remains open, but the
blanket `2r`/`2r-2` wording must be read as generic rather than exact.

---

## 8. Independent labels, shared labels, and output invariants

Conditionally on `I`, the one-time pair underlying `gamma` has fair
marginals and root mean `G`.  In `s` independent copies, conditioning on the
join of the input invariant labels gives

```text
H_ind=product_(j=1)^s G_j,                              (8.1)
E H_ind=rho^s,
E H_ind^2=(EG^2)^s.                                     (8.2)
```

In the artificial relative product over one common label,

```text
H_sh=G^s.                                                (8.3)
```

These formulas are correct as conditional root means relative to the
specified label sigma-algebras.

### 8.1 The independent scalar fixed point is decisive

Let `a=EG^2`.  If

```text
G =_law product_(j=1)^s G_j,                            (8.4)

```

then `a=a^s`.  Since `0<=a<=1`, either `a=0` and `G=0` a.s., or `a=1` and
`|G|=1` a.s.  Thus nonzero mean is sufficient but not necessary for the
moment argument; any proof that `G` is not identically zero removes the
zero branch.

The full fixed laws are easy to classify.  Besides `delta_0`, the magnitude
must be one.  The mean equation `mu=mu^s` then leaves `delta_1` and the fair
Rademacher law for every `s`, plus `delta_(-1)` when `s` is odd.  Under the
R-580 hypothesis `rho=EG>0`, only `delta_1` remains.  In fact, if one already
knows `0<rho<1`, the full law equality is contradicted by the first moment
`rho=rho^s`; the second-moment route matters because it is posed as a
separate scalar identity.

### 8.2 Shared-label equality is not decisive

Let

```text
P(G=1)=q,       P(G=0)=1-q,       0<q<1.               (8.5)
```

Then

```text
G^s=G                                                        (8.6)
```

pointwise for every `s>=2`, while `Var(G)=q(1-q)>0` and `G` is not hard.
The independent product instead satisfies

```text
P(product_j G_j=1)=q^s.                                  (8.7)
```

The R-575 majority limit is precisely the case `q=1/2`.  Thus equality with
a shared-label reverse map does not imply the independent-label fixed point.

### 8.3 The labelled parameter need not be the output phase

There is a second, logically distinct obstruction.  Let `M` be the output
root process of the independent coordinatewise convolution, and let

```text
K=E(M_0 | I_output)                                      (8.8)
```

be its actual maximal invariant projection.  Pull everything back to the
independent product of the input systems, and let `L` be the join of the
input invariant sigma-algebras.  Mean ergodic averaging and conditional
independence give

```text
E(K | L)=H_ind.                                          (8.9)
```

Consequently the universally valid second-moment statement is

```text
E K^2 >= E H_ind^2=(EG^2)^s.                            (8.10)
```

Equality requires the actual output root invariant to be measurable with
respect to the input component labels, equivalently no additional invariant
root fluctuation from relative spectral phases.  This is not implied by
measure-level convergence to `gamma^(*s)`.

### Proposition 8.1 (explicit period-three resonance)

Let `Theta` be uniform on `Z/3Z` and let

```text
w=(1,1,-1),
N_t=w_(t+Theta mod 3).                                    (8.11)
```

Let `X` be an independent fair Bernoulli process and put `Y_t=X_tN_t`.
Both `X` and `Y` are fair Bernoulli processes.  The pair system is the
product of a Bernoulli shift and the ergodic three-cycle, hence is ergodic.
Its invariant root projection is therefore the constant

```text
G=EN_0=1/3.                                              (8.12)
```

Take two independent copies and multiply both coordinates.  The relative
phase `Theta_2-Theta_1` is invariant.  If it is zero, the output root is
identically one; if it is `+/-1`, the output root has period-three mean
`-1/3`.  Therefore

```text
P(K=1)=1/3,
P(K=-1/3)=2/3,
EK=1/9=G^2,
EK^2=11/27 > 1/81=G^4.                                  (8.13)
```

Here the input invariant labels are trivial, so `H_ind=1/9` is constant,
yet the independent convolution creates a nonconstant output invariant
phase.  The example has mixing Bernoulli marginals but is not claimed to be
a finite-stage homogeneous graph cluster.  Its purpose is exact: it
falsifies the probability-theoretic identification of (8.1) with (8.8)
without a no-resonance theorem.

Thus R-580's direct target

```text
EG^2=(EG^2)^s                                             (8.14)
```

remains a valid sufficient criterion.  But “continuity of the invariant
second moment” is not alone a derivation of (8.14): one must also identify
the output invariant projection with `H_ind`, or prove equality in (8.10).

---

## 9. Hard-root exclusion: exact dependency audit

If (8.14) holds and `rho!=0`, then `EG^2=1`.  Since `N=Z_0` is a unit sign
and `G=E(N|I)`, the Pythagorean identity for conditional expectation gives

```text
E(N-G)^2=EN^2-EG^2=0.                                    (9.1)
```

Hence `N=G` and the literal root is invariant.  This part of the implication
is elementary and accepted.

The contradiction at the next step is external to the scalar argument.
R-575 Proposition 4.1 uses the following package:

1. the lifted joining is an actual cluster of separated powers of one
   mixing `Z`-transformation;
2. every proper collection of complete role processes is product;
3. the same centered sign observable occurs homogeneously in every role;
4. `r>=3`; and
5. the R-099 common-observable norm-one theorem, or the R-105 typed
   norm-one/Pinsker theorem, excludes the remaining hard parity sector.

The intermediate identity `c(k)=c(k)^s` and ordinary mixing remove the
nonzero fixed two-point solutions for large fixed `k`; they do not remove
the centered hard-parity joining.  R-099/R-105 and one-generator cluster
provenance do that work.

### Proposition 9.1 (proper marginals alone permit a hard root)

Let `H` be one invariant sign with any bias `P(H=1)=q`, and let
`X_1,...,X_s` be independent fair Bernoulli processes, independent of `H`.
Define

```text
(X_0)_t=H product_(i=1)^s (X_i)_t.                       (9.2)
```

Every proper collection of role processes is a product of fair Bernoulli
processes and is independent of `H`: an omitted fair role masks `H`
coordinatewise.  Nevertheless

```text
product_(i=0)^s (X_i)_t=H                                (9.3)
```

for every `t`, so the root is a biased invariant hard sign.  This is a
stationary proper-product joining with mixing role marginals.  It is not
asserted to arise as the required off-diagonal cluster of one fixed mixing
transformation.

This model proves that the phrase “contradicts hard-root exclusion” must
retain the R-099/R-105 provenance hypotheses.  The disintegration lemmas
alone do not supply the contradiction.

---

## 10. Stress-model audit

### 10.1 Majority multiplexer

For the one-source R-575 construction,

```text
Z_t^(m)=1                         if M_(m,t)=+1,
Z_t^(m)=X_(t+R_m)                if M_(m,t)=-1.           (10.1)
```

At `k=R_m+e`, the majority windows are disjoint while the far bit in the
first root is one input coordinate of the second majority.  Averaging the
two fresh bits gives

```text
Cov(Z_0^(m),Z_(R_m+e)^(m))
 =1/4 E[X_(R_m) M_(m,R_m+e)]
 =1/4 binom(2m,m)/2^(2m) ->0.                            (10.2)
```

The formula and constant are accepted.  For every fixed **nonzero** `k`,
the two majority windows agree with probability tending to one and the
covariance tends to `1/4`.  At `k=0`, however,

```text
Var(Z_0^(m))=1-(1/2)^2=3/4,                              (10.3)
```

not `1/4`.  Thus R-580 equation (6.12) needs the harmless qualification
`k!=0`.  The moving-mask conclusion is unaffected.

The example uses one fixed iid source, stationary deterministic graph maps,
and mixing at every finite stage.  It verifies the choice-order obstruction
but lacks bounded-weight homogeneous parity maps, exactly as R-580 states.

### 10.2 Primitive noisy recurrence

For one fixed finite parity support `P` containing its endpoints, prescribe
iid biased syndromes

```text
chi_(u^tP)(X)=E_t,
EE_t=rho.                                                  (10.4)
```

The state transition appends either possible next bit with positive
probability, so its graph is the full de Bruijn transition graph and is
primitive.  The uniform block distribution is stationary.  The resulting
source is mixing of all orders, every proper subset of one `P`-row is fair
product, and

```text
nu_hat(Pq)=rho^wt(q),
nu_hat((1+u^k)P)=rho^2                  (k!=0).           (10.5)
```

Thus the all-cut CMI is `Delta(rho)` while the root syndrome process is iid
and has `beta=0`.  These claims are accepted.  Changing `P` changes the
source transition law, so the model does not address one fixed source with
infinitely many moving bad shapes.

---

## 11. Surviving indicator theorem package

For later use, the audit packages the strongest results without hidden
random-variable notation.

Assume `beta>0`.  Then there is an invariant event `A` in the root-process
sigma-algebra such that:

1. for every proper role set `J` and every
   `C in sigma(X_j:j in J)`,

   ```text
   P(A intersect C)=P(A)P(C);                            (11.1)
   ```

2. for every `k in Z`, with `E_k={Z_k=1}`,

   ```text
   P(A intersect E_k)-P(A)P(E_k)>=beta/4;               (11.2)
   ```

3. for every `epsilon>0`, some finite root-cylinder event `C_epsilon`
   satisfies, for each fixed `k`,

   ```text
   P(C_epsilon intersect E_k)-P(C_epsilon)P(E_k)
     >=beta/4-epsilon;                                   (11.3)
   ```

4. every full-row event `C` with `P(A triangle C)=delta` obeys

   ```text
   E Var(1_C | X_(-i))
    >=(sqrt(P(A)(1-P(A)))-sqrt(delta))_+^2               (11.4)
   ```

   for each role `i`; and

5. for every chosen internal-difference sequence, a bounded correction and
   subsequence give old shifts `k_m` for which later stages `n_m` satisfy

   ```text
   P(W_(n_m)=1,S^(-k_m)W_(n_m)=1)-P(W_(n_m)=1)^2
     >=beta/12.                                          (11.5)
   ```

Statement (11.5) is deliberately not written with `W_m`.  That missing
replacement is the synchronized finite-stage problem.

---

## 12. Quantifier and dependency ledger

- **Disintegration first.**  Proper process marginals are identified before
  conditioning on `I`.  No component is assumed relatively mixing.
- **Natural logs.**  The Jensen gain is `beta/2`; changing to base-two logs
  would divide by `log 2`.
- **Threshold sign.**  Layer cake supplies positive covariance, and the
  indicator coefficient is exactly half the sign coefficient.
- **Finite approximation.**  A root-cylinder event is selected after the
  limiting invariant event, and before a graph stage or a shift is allowed
  to move.
- **Fejer choice order.**  The old internal difference chooses `k_m`; only
  then does fixed-cylinder graph convergence choose `n_m`.
- **Laurent geometry.**  Weight is controlled by the entire overlap count,
  not by the existence of one named cancelling pair.
- **Input labels versus output invariants.**  `H_ind` is a conditional mean
  over input labels.  Equality with the output invariant projection needs a
  no-resonance theorem.
- **Shared labels.**  The pointwise power `G^s` has soft fixed points and
  cannot replace an iid product.
- **Hard endpoint.**  Equality in conditional expectation makes the root
  invariant, but exclusion of that invariant root imports the R-099/R-105
  one-generator norm-one theorem.
- **Stress scope.**  Majority has one source but unbounded Boolean degree;
  primitive recurrence has fixed parity degree but only one prescribed
  shape; period-three resonance tests convolution disintegration but not
  homogeneous graph provenance.

---

## 13. Registry summary

**Mechanism audited.**  Conditional pure-top phase information, root-event
thresholding, role-block influence, Fejer alignment near internal support
differences, and independent-label scalar fixed points for homogeneous
parity graph limits.

**Accepted statements.**  Proper-role independence; conditional parity law;
all-cut CMI and phase-information identities; sharp universal `beta/2`
Jensen gain; invariant threshold event with `beta/4` indicator dependence;
block conditional-variance bound; uniform Fejer syndeticity; and the exact
fixed-`m` then moving-`n` source pullback.  The iid-product scalar fixed-point
lemma is also correct.

**Corrections.**  Laurent output weight is `2(r-h_m(k))`, so bounded offsets
can still cancel and high-overlap shapes can descend to weight two.  The
independent-label parameter need not be the maximal invariant phase of the
convolution output because new relative invariant phases may appear.  In the
majority stress, fixed-shift covariance tends to `1/4` only for nonzero fixed
shifts.  Hard-root exclusion depends on R-099/R-105 cluster provenance, not
proper-role independence alone.

**First unresolved assertion.**  Either prove a same-stage diagonal
coefficient at shifts with enough overlap to lower weight, or prove an
output-phase continuity theorem together with equality in (8.10), excluding
new invariant resonances and identifying the actual output projection with
the iid-labelled product.

**Strength.**  Either successful assertion can provide actual order descent;
neither follows from the audited limit statements.  No multiple-mixing
theorem or counterexample is claimed.

**Files and tests.**  This report is
`audit_phase_information_sync_r583.md`.  Exact finite phase tables, every
all-role partition, conditional CMI, Jensen sharpness, threshold/set
constants, event block influence, Fejer averages, majority choice-order
separation, Laurent overlap counterexamples, shared/independent phase laws,
period-three resonant output phases, and abstract hard-root proper marginals
are checked by `verify_r583_audit_phase_information_sync.py`.

**Status.**  Completed independent audit with two material qualifications;
no order descent is claimed.
