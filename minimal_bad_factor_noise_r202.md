# R-202: threshold-minimal bad factors, Zorn compactness, and noisy recovery

## 0. Verdict

Let `r>=3` be a least failed mixing order.  After Pinsker localization fix a
mixing zero-entropy system, one separated bad sequence, one cluster joining
`lambda`, and one bounded centered witness tuple.  There is a valid Zorn
argument, but only after fixing both the witnesses and a positive defect
threshold `delta`.

The resulting threshold-minimal factor has a surprisingly strong property.
Observe any finite generator through an independent full-column-rank
memoryless channel.  In the canonical coupling, the common factor of the
source and noisy output retains **exactly the same fixed cluster defect**, not
merely its attenuated one-letter shadow.  Minimality therefore forces

```text
source factor <= noisy-output factor                         (0.1)
```

for every nondegenerate BSC and every positive-retention visible erasure.
Thus noisy recoverability is genuinely derived rather than assumed.

This does not close the multiple-mixing problem.  The decoder is global and
may depend singularly on the noise level.  Its finite-cylinder inverse norms
blow up as the channel approaches complete noise, while the normalized raw
defect decays to zero.  Mixing zero-entropy singular-spectrum processes are
in fact exactly recoverable from every nondegenerate BSC or erasure output.
Independent copies of such outputs cause no entropy or mixing contradiction.

The unqualified poset of all bad factors is not closed under intersections.
Even a descending chain with a uniform defect can have trivial intersection
when its witnesses move.  With fixed witnesses but no positive threshold,
the defect can decrease to zero.  These failures are quantified below.

All factors and intersections are completed modulo null sets.  No uniform
mixing rate is used.

## 1. Fixed off-diagonal data and the factor functional

Let `(X,B,mu,T)` be standard, mixing, and of entropy zero.  Fix bounded
centered functions

```text
f_0,...,f_(r-1) in L^infinity(mu)                         (1.1)
```

and integer rows `n(m)=(n_0(m),...,n_(r-1)(m))` with

```text
sep(n(m))=min_(i!=j)|n_i(m)-n_j(m)| -> infinity.         (1.2)
```

After a subsequence suppose the off-diagonal joinings converge,

```text
Delta_(n(m)) -> lambda,                                  (1.3)
```

and

```text
Phi(B):=int_(X^r) product_i f_i(x_i) dlambda = rho !=0.  (1.4)
```

At a least failed order every proper coordinate marginal of `lambda` is
product, although only the one-coordinate marginals are needed below.

For a `T`-invariant factor `A` put

```text
h_i^A=E(f_i|A),
Phi(A)=int_(X^r) product_i h_i^A(x_i) dlambda.           (1.5)
```

Because factor maps push graph joinings to graph joinings,

```text
Phi(A)=lim_m int_X product_i T^(n_i(m))h_i^A dmu.        (1.6)
```

Thus `Phi(A)!=0` is an actual failure in the factor along the original
off-diagonal subsequence; no joining-origin tag is lost.

## 2. The exact intersection lemma

### Lemma 2.1 (quantified reverse-martingale continuity)

Let

```text
A_1 superset A_2 superset ...,
A_infinity=intersection_k A_k.                          (2.1)
```

Then

```text
|Phi(A_k)-Phi(A_infinity)|
 <=sum_i [product_(j!=i)||f_j||_infinity]
          ||E(f_i|A_k)-E(f_i|A_infinity)||_1 ->0.       (2.2)
```

#### Proof

The decreasing reverse-martingale theorem gives convergence of each
conditional expectation in `L^2`, hence in `L^1`.  Telescope the two
`r`-fold products.  Every intermediate factor is bounded by the appropriate
`||f_j||_infinity`.  Since the `i`th marginal of `lambda` is `mu`, the
`i`th telescoping term is at most the corresponding `L^1(mu)` norm.  This is
exactly (2.2).  QED.

The same conclusion holds for an arbitrary, possibly uncountable, descending
chain.

### Lemma 2.2 (countable reduction of a factor chain)

If `{A_alpha}` is a chain of factors on a standard probability space, there
is a decreasing sequence of members `B_k` of the chain such that

```text
intersection_alpha A_alpha = intersection_k B_k.       (2.3)
```

#### Proof

Work in the separable Hilbert space `L^2(mu)`.  Put
`H_alpha=L^2(A_alpha)` and `H=intersection_alpha H_alpha`.  The identity

```text
H^perp=closure(span union_alpha H_alpha^perp)           (2.4)
```

and separability allow one to choose a countable subfamily with the same
closed span on the right.  Its intersection is therefore `H`.  Enumerate
that subfamily and, among its first `k` members, take the smallest one under
inclusion; this exists because the family is a chain.  The resulting `B_k`
decrease and have intersection `H`.  Equality of the `L^2` subspaces is
equality of the completed factors.  QED.

Combining the two lemmas gives chain continuity of `Phi` in precisely the
direction needed for a factor meet.

## 3. The valid Zorn theorem

Fix

```text
0<delta<|rho|,
P_delta={A: A is a T-factor and |Phi(A)|>=delta}.       (3.1)
```

### Theorem 3.1 (threshold-minimal off-diagonal factor)

`P_delta` contains an inclusion-minimal factor `A_delta`.  It is nontrivial,
mixing, of entropy zero, mixing at every order below `r`, and it fails order
`r` along the same rows (1.2).

#### Proof

The full factor belongs to `P_delta`.  For any descending chain in
`P_delta`, Lemmas 2.1--2.2 show that its intersection still has defect of
modulus at least `delta`; hence it is a lower bound in `P_delta`.  Apply
Zorn to the reverse-inclusion order.  All dynamical properties except the
failure pass to factors, and the failure is (1.6).  QED.

This minimal factor has a canonical presentation by finitely many orbit
observables.  Write

```text
h_i=E(f_i|A_delta),
A_0=sigma(T^n h_i:n in Z, 0<=i<r).                     (3.2)
```

Since `A_0 subset A_delta` and `h_i` is `A_0`-measurable,

```text
E(f_i|A_0)=E(E(f_i|A_delta)|A_0)=h_i,                  (3.3)
```

so `Phi(A_0)=Phi(A_delta)`.  Minimality gives

```text
A_0=A_delta.                                           (3.4)
```

The word "threshold" is essential.  The class `{A:Phi(A)!=0}` need not be
closed under a descending chain because its nonzero values may tend to zero.
The class of factors which are bad for some moving witnesses is even less
closed; Section 4 gives exact models.

## 4. Why unqualified Zorn fails

### 4.1 One stationary joining, fixed witnesses, and vanishing amplitude

Let

```text
Omega={-1,1}^(N x Z),
mu=(fair product),
(Sx)_(j,n)=x_(j,n+1).                                  (4.1)
```

This marginal system is Bernoulli and mixing of all orders.  For every
track-time pair `(j,n)`, independently sample an `r`-tuple with law

```text
p_rho(x_0,...,x_(r-1))
 =2^(-r)(1+rho product_i x_i),       0<|rho|<=1.        (4.2)
```

The product over `(j,n)` is an `S^r`-invariant joining `Lambda`.  Every
proper role marginal is product.  Let

```text
A_N=sigma(x_(j,n):j>=N, n in Z).                       (4.3)
```

These are invariant, decrease, and have trivial intersection by the
Kolmogorov zero-one law in the track index.

Choose positive summable `c_j`, for example `c_j=2^(-j)`, and the one fixed
bounded witness

```text
f(x)=sum_(j>=1)c_j x_(j,0).                            (4.4)
```

Then

```text
E(f|A_N)=sum_(j>=N)c_j x_(j,0),
int product_(i<r)E(f|A_N)(x_i)dLambda
 =rho sum_(j>=N)c_j^r !=0,                             (4.5)
```

while the right side tends to zero and the intersection factor is trivial.
In the expansion, every term using a track in fewer than all `r` roles
vanishes by the proper-product marginals; hence (4.5) is exact.

Thus even a fixed-witness **nonzero** condition is not chain closed without
a common positive threshold.

### 4.2 Moving witnesses keep a uniform defect while the meet is good

For each `A_N`, use the track-`N` signs `x_(N,0)` in all roles.  Their top
moment under `Lambda` is exactly `rho`, independently of `N`, but
`intersection_N A_N` is trivial.  Uniform amplitude alone therefore does not
save the poset when the witnesses move.

The joining `Lambda` is not claimed to be an off-diagonal cluster of its
Bernoulli marginal, which is mixing of all orders.  It is an unconditional
test of every factor-lattice argument which has forgotten graph provenance.

There is also an origin-preserving conditional test.  If any mixing
zero-entropy least-order counterexample `(Z,nu,R)` exists, take its countable
product and the diagonal product action

```text
(X,T)=product_(j>=1)(Z,R).                              (4.6)
```

Cylinder approximation shows that this product is mixing through every
order through which `R` mixes, and it still fails order `r` in each track;
its entropy is zero.  The invariant tail-track factors

```text
B_N=sigma(tracks j>=N)                                 (4.7)
```

are all bad with the original off-diagonal rows and the same defect, while
their intersection is trivial.  Hence the contradiction hypothesis itself
does not license chain closure for the poset of all bad factors.  A fixed
witness and fixed threshold are not cosmetic bookkeeping; they are exactly
what makes Theorem 3.1 true.

## 5. Full-rank noise forces recovery of the threshold-minimal factor

Put `A=A_delta` and `h_i=E(f_i|A)`.  Since `A` is a nontrivial mixing
zero-entropy factor, the prescribed-distribution form of Krieger's theorem
gives a fair binary finite generator.  More generally, fix any finite
generator and realize `A` as a stationary finite-alphabet process `X`.

Let `K(b|a)` be a memoryless channel whose matrix has full column rank.  In
the canonical coupling, conditional on `X`, its output coordinates `Y_n`
are independent with law `K(.|X_n)`.  Write

```text
F_X=sigma(X_n:n in Z)=A,
F_Y=sigma(Y_n:n in Z),
C=F_X intersect F_Y.                                   (5.1)
```

For a memoryless finite-alphabet channel the exact Pinsker identities are

```text
Pi_(X,Y)=Pi_X,
Pi_Y=F_Y intersect Pi_X.                               (5.2)
```

Since `h(X)=0`, `Pi_X=F_X`, and consequently

```text
Pi_Y=C.                                                 (5.3)
```

### Theorem 5.1 (exact defect preservation in the common factor)

For every full-column-rank `K`,

```text
Phi(C)=Phi(A).                                          (5.4)
```

In particular `C` belongs to `P_delta`, and threshold minimality forces

```text
C=A,
F_X subset F_Y.                                        (5.5)
```

Thus the whole source factor is a measurable factor of its noisy output.

#### Proof

For each `i`, let `u_(i,L)` be the conditional expectation of `h_i` onto a
finite generator block.  Then

```text
u_(i,L)->h_i in L^1,
||u_(i,L)||_infinity<=||h_i||_infinity.                (5.6)
```

Full column rank says that the one-letter channel operator from output
functions to source functions is onto.  Its tensor power is onto on every
fixed block.  Hence there is a bounded output cylinder `v_(i,L)` such that

```text
E(v_(i,L)(Y)|F_X)=u_(i,L)(X).                          (5.7)
```

For fixed `L`, the translated cylinder supports in different roles are
disjoint for all large `m`, by (1.2).  Conditional independence of channel
noise then gives the exact identity

```text
E product_i S^(n_i(m))v_(i,L)(Y)
 =E product_i T^(n_i(m))u_(i,L)(X).                    (5.8)
```

The extension of the output over its Pinsker factor `C` is relatively K and
hence relatively mixing of every fixed finite order.  Therefore

```text
E product_i S^(n_i(m))v_(i,L)
 -E product_i S^(n_i(m))E(v_(i,L)|C) ->0.              (5.9)
```

Because `C subset F_X`, the tower property and (5.7) give

```text
E(v_(i,L)|C)=E(u_(i,L)|C).                             (5.10)
```

Take the cluster limit in (5.8)--(5.10):

```text
int product_i u_(i,L)(x_i) dlambda
 =int product_i E(u_(i,L)|C)(x_i) dlambda.             (5.11)
```

Let `L->infinity`.  The telescoping estimate (2.2), applied on both sides,
allows passage to the limit.  Since `C subset A`,

```text
E(h_i|C)=E(E(f_i|A)|C)=E(f_i|C).                       (5.12)
```

Equation (5.11) becomes exactly `Phi(A)=Phi(C)`.  Now `C subset A` and
`C in P_delta`; minimality of `A` proves (5.5).  QED.

This proof does not assume a decoder.  It first identifies `C` by (5.2),
proves that `C` retains the fixed off-diagonal coefficient, and only then
uses minimality to deduce `C=A`.

### Corollary 5.2 (BSC and erasure at every nondegenerate level)

Choose the fair binary generator of `A`.

1. For a BSC written in signs as
   ```text
   Y_n=X_n E_n,        E E_n=a,
   ```
   the channel has full column rank exactly when `a!=0`.
2. For visible erasure with retention `q`, the channel from
   `{-1,1}` to `{-1,1,*}` has full column rank exactly when `q>0`.

Therefore the entire factor `A` is recoverable from the two-sided output
path for every `a!=0` and every `q>0`, however close the channel is to
complete noise.

The conclusion also holds separately for every member of any finite or
countable family of conditionally independent noisy observations.  It says
nothing at the rank-deficient endpoints `a=0` or `q=0`.

## 6. Where the defect amplitude goes

There are three different amplitude statements, and conflating them creates
a false contradiction.

### 6.1 Normalized one-letter witnesses attenuate to zero

For centered sign witnesses at `r` distinct sites,

```text
E product_i Y_(n_i)=a^r E product_i X_(n_i)            (6.1)
```

under BSC noise.  Extending a centered source function by zero at the erasure
symbol gives

```text
E product_i g(Y_(n_i))=q^r E product_i g(X_(n_i)).     (6.2)
```

Thus every uniformly bounded raw witness loses its displayed coefficient as
`a->0` or `q->0`.

### 6.2 Channel inverses preserve the coefficient but lose norm control

For a one-site sign the BSC inverse uses `Y/a`, of sup norm `1/|a|`; a
degree-`d` Walsh character costs `|a|^(-d)`.  Erasure inversion costs `q^-1`
at one site and can cost `q^(-d)` on a `d`-site cylinder.  The output
cylinders `v_(i,L)` in Theorem 5.1 therefore have no bound uniform in `L`
or in the noise level.

Equation (5.4) is exact because one first fixes the channel and the cylinder,
uses its finite inverse, and only then takes the separated-row and cylinder
limits.  It supplies no compact family of normalized witnesses or decoders
as the channel approaches complete noise.

### 6.3 Measurable recovery is discontinuous at the endpoint

For every fixed nondegenerate channel, (5.5) gives an a.e. decoder of the
whole two-sided path.  The decoder may use arbitrarily remote coordinates and
depend on the channel parameter.  No common finite window, tail modulus, or
limit decoder is obtained.  At `a=0` or `q=0`, full rank and (5.7) fail and
the output is independent of the source.

Consequently neither factor intersections nor channel-parameter limits
preserve a uniformly normalized defect.  Zorn compactness in Section 3 is
compactness in the **source factor lattice for one fixed threshold**; it is
not compactness of the family of noise decoders.

## 7. Exact stress: recovery is compatible with mixing and zero entropy

There are mixing zero-entropy binary processes with singular maximal
spectral type and a fair binary generator `G`.  For such a process let
`sigma_G` be the spectral measure of `G_0`; choose a Borel support `D` with

```text
sigma_G(D^c)=0,       Haar(D)=0.                        (7.1)
```

Under BSC noise,

```text
Y_n=G_n E_n=aG_n+w_n,
sigma_(Y_0)=a^2 sigma_G+(1-a^2)Haar.                   (7.2)
```

The innovation `w_n=G_n(E_n-a)` is orthogonal to the source and white across
distinct times.  Spectral projection in the output cyclic space gives

```text
1_D(U)Y_0=aG_0.                                        (7.3)
```

Hence the whole generating source path is recovered from the BSC output for
every `a!=0`.

For visible erasure, write `Z_n=M_nG_n` with `P(M_n=1)=q`; zero is the
visible erasure symbol.  Then

```text
Z_n=qG_n+w'_n,
sigma_(Z_0)=q^2 sigma_G+q(1-q)Haar,                   (7.4)
1_D(U)Z_0=qG_0.                                        (7.5)
```

Thus recovery also holds for every `q>0`.  The noisy outputs remain mixing
as factors of the product of two mixing systems, and the recovered source
has zero entropy.  Their nontrivial Pinsker factor is exactly what recovery
predicts; ordinary mixing does not forbid such a factor.

With several conditionally independent outputs, each can contain the same
zero-entropy source factor.  Their joint entropy rate is paid entirely by
the independent noises, while the common recovered information has entropy
rate zero.  There is no additive entropy cost and no conflict with ordinary
mixing.  A countable intersection of conull decoder domains is legitimate,
but the complete-noise endpoint is not one of those finite levels.

This model is not a least-order counterexample.  It is an exact countermodel
to the proposed final implication

```text
mixing + zero entropy + recovery from arbitrarily noisy versions
    => contradiction.                                  (7.6)
```

## 8. Strongest theorem and exact frontier

The strongest theorem of this route is the following combined statement.

> For one fixed separated off-diagonal cluster `lambda`, one fixed bounded
> witness tuple, and one fixed `delta>0`, the factors retaining defect at
> least `delta` are closed under meets of chains.  Hence an
> inclusion-minimal threshold factor exists.  For every full-column-rank
> memoryless observation of any finite generator of that factor, the exact
> Pinsker common factor retains the same cluster coefficient.  The whole
> threshold-minimal source is therefore measurably recoverable from every
> nondegenerate BSC and erasure output.

What does **not** follow is any contradiction, for three independent reasons.

1. The poset of all bad factors, with moving witnesses or vanishing
   thresholds, is not chain closed.
2. Raw normalized defect amplitudes vanish as the noise tends to its
   rank-deficient endpoint, while inverse norms diverge.
3. Global recovery from every finite noise level is compatible with mixing
   and zero entropy, as (7.1)--(7.5) show.

To reopen this route one needs a new statement not supplied by Zorn or
Pinsker localization, for example a decoder with a finite-window or summable
tail modulus uniform on a sequence of noise levels tending to complete
noise, or a uniformly bounded family of output witnesses retaining a fixed
positive coefficient.  Either would exclude the singular endpoint behavior
above.  Merely knowing measurable recovery separately at every positive
noise level is insufficient.

## 9. Quantifier audit

1. **Original rows.**  Every factor defect is evaluated on the same arbitrary
   signed separated rows.  Only a subsequence used to define `lambda` is
   fixed once.
2. **Chain meets.**  An uncountable chain is reduced to a countable
   coinitial sequence using separability before reverse martingales are
   invoked.
3. **Fixed data.**  Both the witness tuple and `delta` stay fixed throughout
   the Zorn argument.  Section 4 shows failure when either is allowed to
   move or vanish.
4. **Channel inversion.**  The cylinder length and channel parameter are
   fixed before the separated-row limit.  No inverse norm is uniform in
   either parameter.
5. **Pinsker use.**  Recovery is concluded only after the common factor is
   proved to retain the defect.  It is not inserted as a property of noisy
   zero-entropy observations.
6. **Endpoint.**  `a=0` and `q=0` are rank-deficient limits, not members of
   the full-rank family.
7. **Countermodels.**  The track joining tests abstract factor compactness;
   the conditional product lift preserves graph provenance under the
   contradiction hypothesis; the singular-spectrum process tests only the
   claimed recovery-to-contradiction implication.  None is relabeled as an
   actual least-order counterexample.
