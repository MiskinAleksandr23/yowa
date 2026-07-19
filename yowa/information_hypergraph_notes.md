# Finite-alphabet information and dependency-hypergraph route

This round starts directly with a finite-alphabet stationary process and does
not use joinings or Ellis semigroups as its organizing language.  Its aim is
to test whether a persistent separated `r`-point defect can be amplified,
using information or dependency-hypergraph inequalities, into a fixed
two-point defect.

There are two genuine quantitative conclusions:

1. at a least failed order, the earliest symbol retains a fixed amount of
   mutual information with the remote future tail; and
2. an `r`-site defect of size `delta` forces a global entropy-rate deficit at
   least `2 delta^2/(r(r-1)+1)` in natural-log units.

The first is precisely a Pinsker-tail localization.  The second is compatible
with zero entropy and does not force any pair dependence.  Noisy parity,
noninteractive tensorization, a strongly mixing regenerative XOR process,
and sparse-scale/moving-block tests show why the remaining amplification
step is not a Shannon inequality.

## 1. Exact finite-alphabet reduction and notation

Let `(Omega,P,S)` be the shift system of a strictly stationary process

```text
Y=(Y_n)_(n in Z),       Y_n in a finite alphabet A.     (1)
```

"Mixing" below means the pointwise ergodic-theoretic condition

```text
P(B intersect S^(-n) C) -> P(B)P(C)                    (2)
```

for every two fixed measurable events.  It is not a uniform `alpha`-mixing
rate over moving or growing blocks.

Given fixed measurable sets `A_0,...,A_(r-1)` in the original system, use
the finite symbol

```text
Y_n=(1_(A_0) o T^n,...,1_(A_(r-1)) o T^n).             (3)
```

The process (3) is a mixing factor.  Every required correlation is a
coordinate-cylinder probability in this process.  Thus no finite-memory,
Markov, positive-entropy, or uniform-mixing property is gained by the
finite-alphabet reduction.

For finite random variables `Z_1,...,Z_s`, write

```text
TC(Z_1,...,Z_s)
 = D(P_(Z_1,...,Z_s) || product_i P_(Z_i))
 = sum_i H(Z_i)-H(Z_1,...,Z_s),                        (4)
```

where logarithms are natural.  This is total correlation or
multi-information.

Suppose, after normalizing and passing to a subsequence, that

```text
0=n_0^(m)<n_1^(m)<...<n_(r-1)^(m),
min_i (n_(i+1)^(m)-n_i^(m)) -> infinity,               (5)
```

and for fixed symbol maps `phi_i` and events `E_i`,

```text
|P(phi_i(Y_(n_i^(m))) in E_i for every i)
   - product_i P(phi_i(Y_0) in E_i)| >= delta.         (6)
```

Then the joint law in (6) has total variation distance at least `delta`
from the product of its marginals.  Pinsker's inequality gives

```text
TC(phi_0(Y_0),...,phi_(r-1)(Y_(n_(r-1)^(m))))
 >= 2 delta^2.                                         (7)
```

If `r` is the least failed order, every proper marginal in (7) tends to its
product law.  Hence (7) is asymptotically pure `r`-way information rather
than accumulated lower-order information.

## 2. The remote-tail information lemma

Put

```text
F_N = sigma(Y_n:n>=N),
T_+ = intersection_(N>=1) F_N.                         (8)
```

For a finite random variable `Z` and a sigma-algebra `G`, use

```text
I(Z;G)=H(Z)-H(Z|G).                                    (9)
```

**Lemma 2.1 (a minimal defect survives in the future tail).**  Under
(5)--(7), assume every proper marginal tends to its product law.  Put
`Z_0=phi_0(Y_0)`.  Then

```text
I(Z_0;T_+) >= 2 delta^2.                               (10)
```

More generally, if the lower bound in (7) is `eta`, then the right side of
(10) is `eta`.

**Proof.**  The chain rule for total correlation gives

```text
TC(Z_0,Z_1,...,Z_(r-1))
 = I(Z_0;Z_1,...,Z_(r-1))+TC(Z_1,...,Z_(r-1)).         (11)
```

The last term tends to zero because the remote proper marginal tends to a
product.  Thus the liminf of the first term is at least `2 delta^2`.

For every fixed `N`, all the remote times in (5) exceed `N` for large `m`.
The data-processing inequality then gives

```text
I(Z_0;F_N) >= I(Z_0;Z_1,...,Z_(r-1)) >= 2 delta^2-o(1).
```

The conditional probability vectors
`P(Z_0=a|F_N)` converge in `L^1`, by the reverse-martingale theorem, to
`P(Z_0=a|T_+)`.  Continuity and boundedness of finite-alphabet entropy imply
`H(Z_0|F_N)->H(Z_0|T_+)`.  Letting `N` tend to infinity proves (10).  QED.

For the finite generated process, the Rokhlin--Sinai tail theorem identifies
the invariant future tail with the Pinsker part of the coded factor (up to
the usual choice of time orientation).  Thus Lemma 2.1 is an entirely
information-theoretic derivation of Pinsker localization.  If the coded
factor is `K`, the tail is trivial and (10) is impossible.

It gives no contradiction for a zero-entropy process.  In fact, if the
coordinate partition generates and the entropy rate is zero, then

```text
H(Y_0|F_1)=0.                                          (12)
```

For every `N`, the reverse chain rule yields

```text
H(Y_0,...,Y_(N-1)|F_N)
 = sum_(j=0)^(N-1) H(Y_j|F_(j+1)) = 0.                (13)
```

Hence `Y_0` is measurable with respect to every `F_N`, and all coordinate
information lies in `T_+`.  The tail conclusion (10) is therefore automatic
in exactly the zero-entropy case to which the general obstruction localizes.

## 3. A diameter-free entropy-rate deficit

The following packing lemma is a quantitative consequence not requiring
minimality of the failed order.

**Lemma 3.1 (translated hyperedge packing).**  Let

```text
F={f_1,...,f_r} subset Z
```

have distinct elements, and let `Z_i=phi_i(Y_(f_i))` for deterministic maps
of the one-site symbol.  Set

```text
eta = TC(Z_1,...,Z_r).
```

If `h(Y)` is the entropy rate and `h_0=H(Y_0)`, then

```text
h_0-h(Y) >= eta/(|(F-F)\{0}|+1)
           >= eta/(r(r-1)+1).                          (14)
```

**Proof.**  On candidate translation indices `1,...,L`, connect `s` and `t`
when `(s+F)` and `(t+F)` intersect.  The graph has maximum degree at most
`|(F-F)\{0}|`.  A greedy independent set `J_L` therefore has

```text
|J_L| >= L/(|(F-F)\{0}|+1).                            (15)
```

The site sets `s+F`, `s in J_L`, are disjoint.  On their union, first reveal
the selected component variables `phi_i(Y_(s+f_i))` and then the remaining
information in the full symbols.  Subadditivity and stationarity give

```text
H(Y_(union_(s in J_L)(s+F)))
 <= |J_L| [H(Z_1,...,Z_r)
            +sum_i H(Y_0|phi_i(Y_0))]
 = |J_L| [r h_0-eta].                                  (16)
```

Add the unselected sites of the containing interval at cost at most `h_0`
per site.  Divide by the interval length and let `L` tend to infinity; the
fixed diameter of `F` contributes only a boundary `o(1)`.  Equations
(15)--(16) prove (14).  QED.

Combining (7) and (14) gives the fully uniform consequence

```text
H(Y_0)-h(Y) >= 2 delta^2/(r(r-1)+1).                   (17)
```

The bound is independent of the diameter and geometry of the separated
shape.  It rules out a defect of size `delta` whenever the coding's entropy
rate is closer to its one-symbol entropy than the right side of (17), but no
such near-iid entropy hypothesis is present in the problem.  A fixed positive
entropy deficit still permits arbitrarily small nonzero defects, so (17) is
not by itself an all-orders mixing criterion except in the iid case.

Repeated shapes do not make the right side additive.  The same global
entropy deficit can support every translated constraint and constraints at
many scales.  Shannon submodularity provides an upper bound such as (14),
not a lower bound forcing the deficit to grow with the number of hyperedges.

## 4. Pure higher-order information: soft and exact parity

Let `A_1,...,A_(r-1)` be independent fair bits, let `N` be an independent
Bernoulli(`p`) bit, and put

```text
A_r=A_1 xor ... xor A_(r-1) xor N,
rho=1-2p.                                               (18)
```

Every proper subcollection in (18) is independent and uniform.  Nevertheless

```text
E (-1)^(A_1+...+A_r) = rho,                             (19)

TC(A_1,...,A_r) = log 2-h(p),                          (20)

TV(P_(A_1,...,A_r),uniform) = |rho|/2.                 (21)
```

Here `h(p)=-p log p-(1-p)log(1-p)`.  For small `rho`, the information in
(20) is `rho^2/2+O(rho^4)`.  All pairwise mutual informations and all
pairwise maximal correlations are exactly zero.

For `r=3`, the optimal prediction of `A_3` from `(A_1,A_2)` has error

```text
(1-|rho|)/2.                                           (22)
```

Thus a small but fixed multi-information defect gives only a small advantage
over random guessing, not a high-probability functional dependency.  At
`p=0`, the functional dependency is exact, yet the three variables remain
pairwise independent.  Fano-type decoding inequalities cannot turn (20)
into a one-coordinate predictor.

The entropy polymatroid of exact parity is itself realizable:

```text
H(A_S)=|S| log 2 for every proper S,
H(A_1,...,A_r)=(r-1)log 2.                             (23)
```

Consequently no Shannon or non-Shannon entropy inequality can rule out the
local limiting distribution; it is an actual probability law.  In
dependency-hypergraph language, (18) is one `r`-uniform hyperedge with no
lower-order edge.  Hypergraph terminology does not force that edge to
contract to a pair.

## 5. Noninteractive repetition does not distill a pair defect

The noisy-XOR model admits an exact tensorization audit.  Take `k`
independent copies of a noisy XOR triple, regard
`A,B,N,C=A xor B xor N` as vectors in `F_2^k`, and assume
`E(-1)^(N_j)=rho` independently.  For functions on `F_2^k`, normalized
Fourier expansion gives

```text
E f(A) g(B) h(C)
 = sum_(S subset {1,...,k})
     rho^|S| f_hat(S) g_hat(S) h_hat(S).                (24)
```

If all three functions are centered and have `L^2` norm at most one, then

```text
|E f(A)g(B)h(C)| <= |rho|.                             (25)
```

Indeed the empty coefficient vanishes, `|rho|^|S|<=|rho|` for nonempty
`S`, and

```text
sum_S |f_hat(S)g_hat(S)h_hat(S)|
 <= ||f_hat||_2 ||g_hat||_2 ||h_hat||_infinity <= 1.   (26)
```

The same proof works for `r` parties.  Thus independent copies do not
amplify the best normalized parity correlation beyond `|rho|`.  Moreover,
every two parties remain exactly independent after arbitrary separate local
processing, so no noninteractive protocol can manufacture a pair defect.

At the same time information **does** add:

```text
TC((A_1,...,A_r)^k) = k[log 2-h(p)].                   (27)
```

The product law can therefore be distinguished from the noisy-parity law
with probability tending to one, while every proper collection of parties
remains product.  This separates amplification of detectability from the
required collapse to two-point dependence.

## 6. A strongly mixing process with pairwise-independent coordinates and
##    a local triple defect

Entropy deficit and even strong stochastic mixing do not by themselves
force a pair edge.

Construct independent consecutive blocks whose lengths are `3` or `4`, each
with positive probability.  In every block choose fair independent bits
`A,B`, output

```text
A, B, A xor B,
```

and, in a length-four block, append an independent fair bit `D`.  Take the
stationary renewal version.  Because the possible lengths have gcd one, the
augmented finite-state chain consisting of block position and unrevealed
block seed is irreducible and aperiodic.  The output process is therefore
exponentially mixing.

Conditional on the complete block-boundary configuration, any two distinct
output coordinates are independent fair bits: within a block the three XOR
bits are pairwise independent, the optional fourth bit is independent, and
different blocks have independent seeds.  Hence

```text
P(X_i=a,X_j=b)=1/4       for every i != j.              (28)
```

However,

```text
E (-1)^(X_n+X_(n+1)+X_(n+2))
 = P(n is the first site of a block)
 = 1/E(block length) >0.                               (29)
```

For every other position of `n` within its block, at least one independent
fair seed occurs once in the product, so its conditional expectation is
zero.  Thus (29) is exact.

This process is not a counterexample to multiple mixing: its dependence is
at a fixed local shape, and correlations at fully separated times decay.  It
is an adversarial model for the claimed implications

```text
entropy-rate deficit => some pair correlation,
pairwise independence + stochastic mixing => iid,
or a higher dependency hyperedge => a pair edge.       (30)
```

All three implications in (30) are false.

## 7. Exact versus soft translate cancellation

For an exact binary relation on a fixed shape

```text
sum_(i=1)^r X_(t+f_i)=0 mod 2       for every t,        (31)
```

let `P(u)=sum_i u^(f_i-min F)`.  Equation (31) is the
one-dimensional recurrence `P(S)X=0`.  If the first and last coefficients
are nonzero, every bi-infinite solution is determined by a block of length
`diam(F)`.  The solution space is finite, the shift permutes it, and a mixing
invariant measure on it is trivial.  This is a valid exact cancellation
mechanism.

A soft correlation supplies only biased error signs

```text
E_t=(-1)^(sum_i X_(t+f_i)),       E E_t=rho.            (32)
```

Multiplying a family of translated equations cancels repeated vertices, but
the surviving signal is

```text
E product_(t in J) E_t.                                (33)
```

The individual bounds `E E_t=rho` give no lower bound on (33).  If the
errors are independent, (33) equals `rho^|J|` and decays exponentially.  If
they are dependent, it can vanish or change sign even when every marginal
bias is fixed.  Ordinary mixing controls (33) only for a fixed finite error
block after its translations have been fixed; it supplies no uniform
estimate when `J`, the shape, or the scale grows.

Thus exact polynomial cancellation is not stable under a fixed soft defect.
An approximate functional-dependency proof would need a new synchronization
theorem for the errors, not merely a union bound, Fano's inequality, or
pairwise mixing.

## 8. The moving-block mixing threshold

For fixed finite block lengths `k,l`, define

```text
alpha_(k,l)(n)
 = max |P(B intersect C)-P(B)P(C)|,                    (34)
```

where `B` ranges over the finite algebra generated by
`Y_(-k),...,Y_0` and `C` over that generated by
`Y_n,...,Y_(n+l)`.  Pointwise mixing and finiteness imply

```text
alpha_(k,l)(n) -> 0          for every fixed k,l.       (35)
```

There is no bound uniform in growing `k,l`, nor a rate derived from alphabet
size or block entropy.  Even in a Bernoulli shift, for

```text
B_N={omega_0=1 and omega_N=1},
```

one has

```text
P(B_N)=1/4,
P(B_N intersect T^(-N)B_N)=1/8 != 1/16.               (36)
```

The two-atom partition generated by `B_N` has uniformly bounded entropy,
but its mixing threshold is at least of order `N`.  A proof that applies
mixing to a block assembled from the moving times in (5) has exactly this
quantifier problem.

By contrast, the probabilistic `alpha`-mixing assumption

```text
alpha(N)=sup{|P(B intersect C)-P(B)P(C)|:
             B in sigma(Y_j:j<=0),
             C in sigma(Y_j:j>=N)} -> 0                (37)
```

would immediately give all orders.  For ordered coordinate events, peel off
the rightmost event and apply (37) to the entire fixed left block; induction
gives an error at most the sum of `alpha` over the successive gaps.  This is
a legitimate special-case proof and also shows exactly why replacing (2) by
probabilistic `alpha`-mixing would add a forbidden uniform hypothesis.

There is a valid adaptive statement.  For one fixed finite block partition
`Q`, an integer `k`, and `epsilon>0`, one can choose translations
`c_1,...,c_k` recursively so that the `k` translated `Q`-names have joint law
within `epsilon` of the product law.  At each step the algebra generated by
the previously chosen copies is finite and fixed, so (2) applies.  The
translations depend on `Q,k,epsilon`, and hence on the scale `m` when
`Q=Q_m`.

This adaptive replication does not solve the problem.  Applied to a noisy
parity defect it creates nearly independent copies, and Sections 4--5 show
that their higher information can grow without producing any pair
dependence.  Requiring overlapping copies in order to cancel vertices loses
the independence supplied by the recursive construction.

Sparse or superlacunary scales sharpen the obstruction.  Every attempted
cancellation or decoding block may have complexity increasing with the
scale, while its threshold in (35) can increase faster than the available
gap.  Ordinary mixing contains no comparison between those two quantities.

## 9. Maximal correlation and block-versus-symbol dependence

At a least failed order the persistent rectangle defect also gives a
maximal-correlation statement, but only after grouping `r-1` sites together.
Let

```text
V=1_(E_0)(Z_0),
W=product_(i=1)^(r-1) 1_(E_i)(Z_i).
```

Product convergence of the remote proper marginal makes

```text
|Cov(V,W)| >= delta/2                                  (38)
```

for all sufficiently large `m`.  Hence the
Hirschfeld--Gebelein--Renyi maximal correlation between `Z_0` and the remote
tuple is bounded away from zero.  No individual remote coordinate need have
any maximal correlation with `Z_0`; noisy XOR has value zero for each pair
and positive value for the grouped bipartition.

Tensorization of bipartite maximal correlation and the explicit bound (25)
show that independent repetition preserves this distinction.  A proposed
"correlation rounding" lemma from tuple-versus-symbol correlation to one
coordinate-versus-symbol correlation is false.

## 10. Strongest conclusions and exact missing step

The fully proved information-theoretic consequences of a persistent minimal
failure are:

```text
TC at the bad shape >= 2 delta^2,

I(earliest witness symbol; future tail) >= 2 delta^2,

H(Y_0)-h(Y) >= 2 delta^2/(r(r-1)+1),

maximal correlation(earliest symbol; grouped remote tuple) > 0.           (39)
```

None forces a fixed two-coordinate dependence.  The first unresolved
assertion would have to say that, in a mixing one-dimensional process,
persistent top-order information on an unbounded sequence of translated
hyperedge shapes cannot remain entirely synergistic inside the Pinsker
tail.  Merely asserting that it must create a pair edge is equivalent to the
minimal-order multiple-mixing problem.

A useful reopening mechanism would need one of the following, derived from
ordinary mixing rather than added as an assumption:

1. quantitative nonredundancy of the translated soft constraints across
   infinitely many scales;
2. a synchronization estimate for the error variables in (32)--(33);
3. a uniform comparison between moving-block complexity and the thresholds
   in (35); or
4. a one-dimensional theorem ruling out pure higher-order information in a
   mixing zero-entropy tail.

No Shannon inequality, Fano bound, maximal-correlation tensorization,
noninteractive repetition, or generic dependency-hypergraph packing supplies
such a mechanism.  Adding a uniform `alpha`-mixing rate, finite memory,
positive entropy gap, or trivial Pinsker tail would be an extra hypothesis.
