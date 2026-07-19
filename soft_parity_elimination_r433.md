# R-433: stationary soft-parity elimination and the certificate-length barrier

## 0. Verdict

This branch tests a one-dimensional constraint-elimination route after a
least-order defect has been reduced to finite signs.  The exact conclusions
are as follows.

1. A failed `r`-fold correlation can be lifted, without changing any row
   moment, to a stationary process on the finite alphabet `{-1,1}^r`.  The
   resulting interaction is **typed**: role `i` reads coordinate `i`.  A
   scalar Laurent polynomial is available only when the original witness is
   already homogeneous, or after a separate untyping theorem.
2. In the homogeneous sign case, if a binomial is obtained by multiplying a
   row polynomial `P` by a quotient having `C` monomials, the universal soft
   estimate is

   ```text
   E chi_(PQ) >= 1-C(1-rho),                          (0.1)
   ```

   after orienting the translated row checks to have mean `rho>=0`.  This is
   sharp in its useful near-hard range and has no content at fixed softness
   once `C` is large.
3. There is an explicit separated trinomial family

   ```text
   P_k=1+u^N+u^(N^2),       N=2^k,                    (0.2)
   ```

   whose minimum binomial quotient has exactly

   ```text
   C_k=3^k-1                                                   (0.3)
   ```

   monomials.  More precisely, `P_k | 1+u^d` exactly when
   `N(N^2-1) | d`, and the quotient for the smallest such `d` has weight
   `3^k-1`.
4. For every fixed `0<|rho|<1`, the primitive noisy recurrence

   ```text
   X_(t+N^2)=X_t+X_(t+N)+E_t  (mod 2),                (0.4)
   ```

   with iid syndrome signs of mean `rho` is stationary and mixing of all
   orders.  Every translated `P_k` row has the pure noisy-parity law with top
   coefficient `rho`, while **every** nontrivial pair coefficient is at most

   ```text
   |rho|^(3^k-1).                                    (0.5)
   ```

   Thus no exponent-independent pair or fixed-cylinder lower bound can be
   deduced from one fixed-soft row law, even for separated three-point rows.
5. Chi-square divergence, entropy, likelihood amplification, noise
   operators, maximal correlation, and bounded Fourier degree all retain the
   same certificate cost.  Parallel evidence may identify a moving
   high-support statistic, but the endpoint parity has signal `rho^C`.
6. Exact finite-field elimination works because characters multiply and a
   hard check has no error.  At fixed softness, independent syndrome errors
   multiply.  Hard elimination survives; near-hard elimination survives when
   `C_k(1-|rho_k|)->0`; fixed softness decays with `C_k`.
7. High-temperature Gibbs states exhibit the decay directly.  Finite cyclic
   models can keep an undiminished defect but are periodic.  A fixed mixing
   regenerative process can realize pure top laws on any prescribed rows,
   but its coefficients necessarily tend to zero.  These tests isolate the
   unresolved input: compatibility of infinitely many persistent shapes in
   one fixed mixing system, not a local soft-elimination inequality.

The recurrence below changes with `k`.  It excludes a universal local
inequality; it is not a counterexample to multiple mixing and does not settle
the one-common-`T` compatibility problem.

All polynomial algebra is over
`R=F_2[u,u^(-1)]`.  For a sign process `Z`, put

```text
chi_b(Z)=product_(j in supp b) Z_j,    wt(b)=|supp b|. (0.6)
```

---

## 1. Exact finite/sign reduction and the typing ledger

Suppose that, after passage to a subsequence, a least-order failure is
witnessed by real centered contractions `f_1,...,f_r` and pairwise separated
times `n_(m,1),...,n_(m,r)` such that

```text
int product_i f_i o T^(n_(m,i)) dmu -> rho !=0,       (1.1)
```

where every nonempty proper subproduct tends to zero.  Centering is legal:
expanding an uncentered failed correlation leaves only the full centered
term, because all proper terms are controlled by the lower mixing orders.
Real and imaginary parts and a harmless rescaling give contractions.

Take an independent Bernoulli shift carrying uniform variables
`U_(n,i)`, one lane for every role, and define a sign `F_i` by

```text
P(F_i=1 | x)=(1+f_i(x))/2.                            (1.2)
```

At distinct role--time sites the auxiliary coins are conditionally
independent.  Hence, for every `A subset [r]`, exactly

```text
E product_(i in A) F_i o S^(n_(m,i))
 =int product_(i in A) f_i o T^(n_(m,i)) dmu,         (1.3)
```

where `S` is the product transformation.  Products with a Bernoulli shift
preserve every already available mixing order.  Thus no approximation error
or tuple-dependent observable has entered the reduction.

Encode the role signs into the single stationary finite-alphabet process

```text
Y_n=(F_1 o S^n,...,F_r o S^n) in {-1,1}^r.           (1.4)
```

The row interaction reads coordinate `i` of `Y_(n_(m,i))`.  Let `nu_m` be
the law of these `r` reads and let `rho_m` be their full product moment.  By
Walsh inversion,

```text
nu_m(x)=2^(-r)[1+rho_m product_i x_i
          +sum_(empty!=A proper subset [r]) m_m(A)chi_A(x)].   (1.5)
```

If `nu_rho` denotes the pure noisy-parity law
`2^(-r)(1+rho product_i x_i)`, then

```text
||nu_m-nu_(rho_m)||_TV
 <=(1/2)sum_(empty!=A proper subset [r]) |m_m(A)| ->0. (1.6)
```

This is the precise finite-observable content of a least-order defect.

It does **not** produce a scalar row polynomial in general.  In the typed
Laurent module a row is

```text
(u^(n_(m,1)),...,u^(n_(m,r))) in R^r.                (1.7)
```

Multiplying translated checks uses one common scalar coefficient on all
roles.  Cancellations between different coordinates of (1.7) are not
licensed.  The scalar polynomial
`sum_i u^(n_(m,i))` applies only when all roles read the same sign process.
The rest of the algebraic analysis is explicitly conditional on that
homogeneous branch.

---

## 2. What a soft Laurent certificate actually proves

Let `X` be one stationary sign process and let

```text
P=sum_(a in A)u^a,       Z_t=chi_(u^tP)(X),
E Z_t=rho.                                             (2.1)
```

If `Q=sum_(j in B)u^j`, `C=|B|`, then the character identity is pointwise:

```text
chi_(PQ)(X)=product_(j in B) Z_j.                     (2.2)
```

For `rho>=0`, write `P(Z_j=-1)=(1-rho)/2`.  If the product in (2.2) is
negative, at least one check is negative, so the union bound gives

```text
P(product_j Z_j=-1)<=C(1-rho)/2,
E chi_(PQ)>=1-C(1-rho).                               (2.3)
```

For a negative row bias, orient every check first; the same statement holds
with `|rho|`, up to the deterministic orientation of the boundary.  The
bound is positive only when

```text
C(1-|rho|)<1.                                         (2.4)
```

It is sharp whenever the `C` rare failure events can be disjoint.  In the
opposite independent extreme, (2.2) has expectation exactly `rho^C`.
Consequently every estimate based only on the one-check bias must pay for
the expanded number of translated-row occurrences.  Algebraic degree or a
short symbolic factorization does not replace this occurrence count.

The positive conclusions are therefore precise:

* a uniformly bounded certificate `C` gives the fixed lower bound (2.3);
* a moving near-hard family gives a hard boundary when
  `C_m(1-|rho_m|)->0`;
* no conclusion follows at fixed `|rho|<1` when the minimum `C_m` diverges.

The last assertion is made quantitative by the next two sections.

---

## 3. A separated trinomial with exact minimum cost `3^k-1`

Fix `k>=1`, put `N=2^k`, and first consider

```text
A_k=1+u+u^N,       L=N^2-1.                           (3.1)
```

Frobenius gives

```text
A_k^N+A_k=u^(N^2)+u=u(1+u^L),                        (3.2)
```

and hence

```text
Q_k=(1+u^L)/A_k=u^(-1)(A_k^(N-1)+1).                 (3.3)
```

Since `N-1=sum_(j<k)2^j`,

```text
A_k^(N-1)=product_(j=0)^(k-1)
             (1+u^(2^j)+u^(N 2^j)).                 (3.4)
```

Every choice in this product has exponent `a+Nb`, where `0<=a,b<N` and
the binary supports of `a` and `b` are disjoint.  Conversely every such
pair occurs.  Base-`N` representation and the disjoint supports make all
`3^k` exponents distinct.  Adding one cancels only `(a,b)=(0,0)`, so

```text
wt(Q_k)=3^k-1.                                        (3.5)
```

This quotient is not merely one expensive choice.  The order of `u` in
`F_2[u]/(A_k)` is exactly `L`.  To see the only nonobvious direction, the
support of `Q_k` is

```text
{a+Nb-1:(a,b)!=(0,0), a bitand b=0}.                 (3.6)
```

It has no internal run of `N-1` zero coefficients.  Indeed, when `b=0` all
positive `a` are allowed; when `1<=b<N-1`, `a=0` is allowed and some positive
power of two is also disjoint from `b`.  The final block `b=N-1` contains the
last support point.  If the order were a proper divisor `d` of `L`, then

```text
Q_k=((1+u^d)/A_k)(1+u^d+...+u^(L-d)).                (3.7)
```

The shifted quotient blocks have degree `d-N` and nonzero endpoint
coefficients.  Two consecutive blocks would be separated by exactly
`N-1` zero coefficients, contradicting (3.6).  Thus

```text
A_k | 1+u^d  iff  L | d.                              (3.8)
```

Now make the row genuinely separated by taking the `N`th Frobenius power:

```text
P_k=A_k^N=1+u^N+u^(N^2),
D_k=NL=N(N^2-1).                                     (3.9)
```

Its three pairwise gaps have minimum `N->infinity`.  Equation (3.3) raised
to the `N`th power gives

```text
P_k Q_k(u^N)=1+u^(D_k),
wt(Q_k(u^N))=3^k-1.                                  (3.10)
```

Because `A_k` is square-free (`A_k'=1`), root multiplicities in a binary
binomial show that `A_k^N | 1+u^d` first requires `N | d`; after taking the
`N`th Frobenius root, (3.8) requires `L | d/N`.  Therefore

```text
P_k | 1+u^d  iff  D_k | d.                            (3.11)
```

If `d=tD_k`, factorization into `t` disjoint blocks gives

```text
wt((1+u^d)/P_k)=t(3^k-1).                            (3.12)
```

Thus `C_k=3^k-1` is the exact minimum cost of **any** binomial elimination
from the separated row (3.9), not just the cost of a displayed certificate.

---

## 4. The primitive noisy recurrence: exact soft attenuation

Let `(e_t)` be iid bits whose signs `epsilon_t=(-1)^(e_t)` have mean
`rho`, where `0<|rho|<1`, and solve

```text
x_(t+N^2)=x_t+x_(t+N)+e_t  (mod 2).                  (4.1)
```

Choose the initial `N^2`-block uniformly.  The block process is a finite
Markov chain.  For each noise value its update is an affine bijection, so
the uniform law is invariant.  The companion system is controllable from
the last coordinate, both noise values have positive probability, and the
zero state has a positive self-loop.  The chain is therefore primitive.
Its stationary sign-coordinate process `X_t=(-1)^(x_t)` is mixing of all
orders.

The syndrome identity is

```text
chi_(u^tP_k)(X)=epsilon_t.                             (4.2)
```

Polynomial division against the uniform initial state now gives, for every
finite Laurent polynomial `b`,

```text
muhat_k(b)=E chi_b(X)
 = rho^(wt(q))  if b=P_k q,
 = 0            if b notin (P_k).                    (4.3)
```

In particular every row `(t,t+N,t+N^2)` has law

```text
2^(-3)(1+rho x_0x_1x_2);                             (4.4)
```

all its proper marginals are fair, and all consecutive blocks of length
`N^2` are iid fair.  Equations (3.11)--(3.12) give the complete pair ledger:

```text
E X_0X_d = 0                         if D_k does not divide d,
E X_0X_(tD_k) = rho^(t(3^k-1))       for t>=1.        (4.5)
```

Hence

```text
sup_(d!=0)|E X_0X_d|=|rho|^(3^k-1)->0.               (4.6)
```

Any fixed-diameter nonconstant cylinder character is also zero once `k` is
large.  This proves that no lower bound depending only on the persistent row
bias can force a pair at a shape-dependent lag, much less a fixed cylinder.

At `|rho|=1`, the Markov chain ceases to be primitive: (4.1) becomes a hard
finite-state recurrence and (3.10) gives an exact periodic pair.  This is
the exact hard/soft boundary.  If `rho=rho_k->1`, (2.3) survives precisely
under the quantitative condition
`(3^k-1)(1-|rho_k|)->0`.

---

## 5. Why information and noise inequalities keep the same cost

Write

```text
I(rho)=((1+rho)/2)log(1+rho)+((1-rho)/2)log(1-rho).
                                                               (5.1)
```

Relative to the fair product law, one noisy-parity row has density
`1+rho chi_P`, and therefore

```text
chi^2=rho^2,                  D_KL=I(rho).             (5.2)
```

In the recurrence, `C` syndrome checks used by a quotient are independent:

```text
chi^2(full syndrome vector)=(1+rho^2)^C-1,
D_KL(full syndrome vector)=C I(rho).                  (5.3)
```

But their eliminated endpoint is their parity, whose law has

```text
chi^2(endpoint pair)=rho^(2C),
D_KL(endpoint pair)=I(rho^C) asymptotic to rho^(2C)/2. (5.4)
```

Thus global distinguishability can grow while the particular low-arity
Fourier character selected by elimination loses all signal.  A likelihood
ratio or majority can exploit all `C` moving checks, but its support grows
with `C` and it is not a fixed cylinder.

The same fact appears as a noise-operator statement.  On the ideal
character `P_kq`, the recurrence multiplies the hard coefficient by

```text
rho^(wt(q)).                                           (5.5)
```

Certificate weight, not exponent size, is the noise degree.  For a general
finite channel, serial composition has maximal correlation at most the
product of the one-step maximal correlations; the chi-square strong
data-processing coefficients are their squares.  Exact constraints have
coefficient one.  Every genuinely noisy full-support step has coefficient
strictly below one and therefore contracts along an unbounded certificate.

There is also a direct bounded-degree-circuit obstruction.  Let
`E_1,...,E_C` be the independent syndrome signs of mean `rho` and let
`Y=product_j E_j` be the endpoint character.  With

```text
psi_j=(E_j-rho)/sqrt(1-rho^2),                        (5.6)
```

the biased orthogonal expansion is

```text
Y=product_j(rho+sqrt(1-rho^2)psi_j).                 (5.7)
```

If `Phi` has Fourier degree at most `s`, then Cauchy--Schwarz gives

```text
|E Phi Y| <= ||Phi||_2
 [sum_(j=0)^s binom(C,j)rho^(2(C-j))(1-rho^2)^j]^(1/2). (5.8)
```

For fixed `s` and `|rho|<1`, this is
`O_s(C^(s/2)|rho|^(C-s))`.  Pointwise Laurent production is even stricter:
a degree-`s` polynomial in translated row checks contains only quotients of
weight at most `s`, so it cannot contain the binomial character when
`s<C_k`.  Bounded-degree nonlinear elimination therefore does not remove
the certificate-length loss.

Entropy gives a useful but different statement.  Since the syndrome map is
finite-to-one,

```text
h(X)=H_2((1+rho)/2),                                  (5.9)
```

and the noisy recurrence attains the sharp entropy bound from one translated
parity constraint while remaining mixing of all orders.  Several shapes do
not automatically add deficits: their translated linear checks span the
single Laurent ideal generated by their gcd, whose window rank still has
only one bit per site up to boundary.  Entropy alone cannot turn fixed
softness into a hard low-arity relation.

---

## 6. Gibbs, regenerative, finite-cycle, and finite-alphabet tests

### 6.1 One-dimensional Gibbs laws

Taking `rho=tanh(lambda)` in (4.1) gives the stationary Markov/Gibbs state
for the translated parity interaction

```text
-lambda sum_t chi_(u^tP_k)(X).                       (6.1)
```

Thus even a finite-range one-dimensional Gibbs model displays the exact
attenuation `(tanh lambda)^C`.  More generally, a summable family of
finite-alphabet interactions satisfying a Dobrushin bound such as

```text
sup_i sum_(A contains i)(|A|-1)tanh(2|lambda_A|)<1   (6.2)
```

has a unique quantitatively mixing state and hence all separated fixed-order
moments vanish.  Persistent nondecaying couplings at infinitely many moving
scales leave this high-temperature regime; they do not provide a hidden
uniform elimination estimate.

### 6.2 A fixed regenerative process

The stationary hyperedge-renewal construction of R-419 works for any
prescribed separated shapes `S_m`.  A type-`m` renewal block of probability
`q_m` carries one pure noisy-parity edge of coefficient `theta_m`; all unused
sites are fair.  The stationary row coefficient is exactly

```text
a_m=theta_m q_m/bar L.                                (6.3)
```

The process is absolutely regular and mixing of all orders, every set of
fewer than `r` sites is iid fair, and the law on `S_m` is pure top parity.
Summability of the block probabilities forces `a_m->0`.  This rules out any
same-row inequality bounding the top coefficient by proper row coefficients,
but it is fully consistent with multiple mixing.  A persistent defect would
have to defeat this stationarization cost by a genuinely cross-row theorem.

### 6.3 Finite cyclic one-`T` models

Hard Laurent recurrences live on a finite affine LFSR fiber.  Shift acts as
a finite permutation, and a binomial multiple records its periodic return;
this is why exact elimination retains a pair with modulus one.  Adding
full-support recurrence noise makes the state chain primitive and replaces
that modulus by `|rho|^C`.

Finite orbit provenance by itself does not enforce decay.  R-419 gives one
rotation on `Z/12Z` with a sign word whose rows
`(0,12m+4,24m+8)` have fair proper marginals and top coefficient `-1` for
every `m`; an analogous `Z/8Z` word gives four-point rows.  R-421 realizes a
pure top law of arbitrary coefficient on any finite marked shape using one
finite permutation.  All these models are periodic, not weakly mixing.
They show that no finite one-orbit identity or finite cyclic computation can
replace coherent use of one fixed mixing transformation across all scales.

### 6.4 General finite alphabets

For an arbitrary bounded interaction of diameter `D`, packing disjoint
translates yields an entropy-rate cost only of order `1/(D+1)`, which vanishes
along separated shapes.  A full-support finite channel has maximal
correlation `<1`, so a serial elimination path contracts.  Parallel channel
copies can harden a repeated latent hypothesis, but the canonical recurrence
shows that independent local syndromes need share no such latent variable.

The finite-field hard case is exceptional for two exact reasons:

```text
characters multiply pointwise,      translated checks form an ideal;
hard syndrome=constant,             no error is accumulated.            (6.4)
```

A general finite-alphabet interaction has neither ideal closure nor a
zero-error character.  Softness cannot be discarded by calling the
interaction a constraint.

---

## 7. Exact frontier

The route yields the following proved implication and no stronger one:

```text
homogeneous sign row + binomial certificate of load C
 + row error 1-|rho|
       => boundary error at most C(1-|rho|).          (7.1)
```

The separated family (3.9) and the all-orders-mixing recurrence (4.1) show
that the dependence on `C` is indispensable.  Chi-square, entropy, channel
contraction, likelihood, and bounded-degree circuits cannot replace it by a
constant independent of the moving exponents.

Three logically different regimes remain separated:

```text
hard translated constraints       -> finite LFSR/periodic pair phase;
fixed-soft local constraints      -> rho^C attenuation is possible;
infinitely many persistent shapes
 in one common mixing process     -> unresolved global compatibility.   (7.2)
```

Common stationary completions that close the soft coefficients under a
Laurent ideal do produce a two-point phase, but soft expectations do not
themselves form an ideal.  Proving that projective consistency of infinitely
many persistent moving shapes forces such a phase would be theorem-strength.
Nothing in the local elimination analysis proves it, and no counterexample
to multiple mixing is asserted.
