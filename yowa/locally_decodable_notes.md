# Locally decodable codes and secret-sharing formulation

This round reformulates the fixed finite kernel and common tail predictor as
a family of finite-block local decoders.  The reformulation is exact and
translation-covariant.  It is not, however, a standard locally decodable
code.  Its messages are drawn from one dependent stationary source, the
remote block is not a deterministic encoding of the message block,
correctness is distributional rather than worst-case over messages, there
is no adversarial-error guarantee, and the smoothness constant of the
literal finite-block construction grows with the message-block length.

The distinction is essential.  Standard two-query LDC lower bounds are
exponential because they encode every Boolean message and remain locally
decodable after a fixed positive fraction of adversarial corruptions.  The
literal consecutive-block construction below has neither property.  A
sparse-center refinement does remove the dependent-message and stochastic-
encoder objections: for each finite message length it gives a genuine
average-case smooth code on the whole Boolean cube.  Its smoothness constant
is nevertheless `Theta(K)`, so the certified adversarial error fraction is
only `Theta(1/K)` and the quantitative two-query lower bound is vacuous.
Hadamard/simplex,
LFSR, polynomial-evaluation, repeated-secret-sharing, superlacunary, and
zero-entropy tests show that finite-message coding theorems alone give no
contradiction without a new constant-robustness or geometric-density lemma.

## 1. Fixed kernel, fixed tail variable, and binary normalization

Use the fixed-symbolic reduction at a least failed order `r>=3`.  Let

```text
ell=r-1,
Y=(Y_t)_(t in Z)                                      (1)
```

be one stationary finite-alphabet mixing process.  The central event may be
represented by a sign `B_t in {-1,1}`.  Put

```text
Z_t=B_t-E B_t.                                        (2)
```

Normalize every bad tuple by translating its earliest time to zero and use
that earliest coordinate for `B`.  After a fixed-order subsequence,

```text
0<a_(1,j)<...<a_(ell,j),
min(a_(1,j),a_(i+1,j)-a_(i,j))->infinity.             (2a)
```

In particular every remote offset tends to `+infinity`; this one-sided
normalization is what permits the recursive row selection below.

After a subsequence there is one fixed finite function

```text
p:{-1,1}^ell -> R,                                    (3)
```

one nonzero future-tail variable

```text
Q=E[Z_0 | T_+],       Q_t=Q o S^t,                    (4)
```

and separated shapes

```text
a^(j)=(a_(1,j),...,a_(ell,j))                         (5)
```

such that, with

```text
R_(t,j)=(X_(1,t+a_(1,j)),...,X_(ell,t+a_(ell,j))),    (6)
```

where every `X_i` is a fixed binary function of the one-site symbol,
stationarity and the fixed-kernel construction give

```text
E[Z_t p(R_(t,j))] -> alpha,
E[Q_t p(R_(t,j))] -> alpha,
E[p(R_(t,j))^2] -> alpha,
E[p(R_(t,j))] ->0,                                   (7)

alpha=||p||_2^2>0.                                    (8)
```

The limits are as `j->infinity` and are uniform in the base position `t`
because their laws are exactly translates.  At a least failed order, every
proper subset of the `ell` queried shares is asymptotically independent of
`B_t`; only the full tuple has the fixed advantage in (7).  For `r=3` this
is an approximate two-out-of-two secret-sharing pattern.

Since `p` is a limit of conditional expectations of (2),

```text
|p|<=2.                                                (9)
```

Put `h=p/2`, so `|h|<=1`.  A randomized binary decoder may, after seeing the
queried tuple, output a sign `Bhat` with

```text
P(Bhat=1 | R)= (1+h(R))/2.                            (10)
```

Then

```text
P(Bhat=B_t)=1/2+(1/2)E[B_t h(R_(t,j))]
             ->1/2+alpha/4.                           (11)
```

Thus, after discarding finitely many rows, the decoding advantage is at
least a fixed

```text
epsilon_0=alpha/8>0.                                  (12)
```

This is an average over the stationary source and the decoder coin, not a
claim for every possible message word.

There is also a fixed information advantage.  From (7), for all sufficiently
large rows,

```text
Cov(B_t,h(R_(t,j)))>=alpha/4.                          (13)
```

The bounded test function `(b,R)|->b h(R)` shows that the joint law of
`(B_t,R_(t,j))` has total-variation distance at least `alpha/8` from the
product of its marginals.  Pinsker's inequality therefore gives, in natural
logarithm units,

```text
I(B_t;R_(t,j)) >= beta:=alpha^2/32.                   (14)
```

The constants are deliberately conservative.  Their positivity, rather
than optimization, is what matters.

### Lemma 1.1 (a balanced central witness may be chosen)

In the contradiction setup the central sign may, after passing to a further
subsequence and rebuilding the finite conditional kernel, be assumed fair:

```text
P(B_0=1)=P(B_0=-1)=1/2.                               (14a)
```

**Proof.**  A nontrivial mixing probability automorphism is nonatomic.  The
bounded functions `p(R_(0,j))` have a weakly convergent subsequence in
`L^2`; call its limit `v`.  Equations (7) give

```text
E v=0,                 <Z_0,v>=alpha!=0.              (14b)
```

Thus `v` is nonzero.  On a nonatomic probability space there is a set `C`
of measure `1/2` with `int_C v dmu !=0`.  Indeed, if the integral vanished
on every half-measure set, swapping equal-measure pieces between two such
sets would force the integral of `v` to be the same on all sets of a given
measure, hence `v` would be constant and therefore zero.

Put `B_0=2 1_C-1`.  Then, along the selected subsequence,

```text
E[B_0 p(R_(0,j))] -> 2 int_C v dmu !=0.               (14c)
```

Bundle `1_C` into the fixed finite one-site coding and repeat the finite-
simplex conditional-kernel extraction.  The resulting kernel is nonzero;
minimality of the failed order again makes all its proper Hoeffding
components vanish.  This produces (7)--(14) with a balanced `B`.  QED.

The balancing lemma is optional for Proposition 2.1, but it is useful when
turning a sparse finite sample of central bits into an almost-uniform Boolean
message below.

## 2. Exact finite-block local decoder family

The fixed shape alone gives one deterministic query tuple per message
coordinate.  Replicated bad rows give randomized alternatives for the same
coordinate.

### Proposition 2.1 (stationary source decoder array)

For every positive integers `K,J` and every `eta>0`, one can choose `J`
rows from (5) so far out that:

1. every two of their `ell J` offsets differ by more than `K`, and every
   offset exceeds `K`;
2. the inequalities (12)--(14) hold with the fixed constants for every
   selected row; and
3. every proper subtuple of the `ell` shares within each selected row has
   joint law with `B_t` within `eta` of its product law.

Define the message block

```text
M^(K)=(B_0,...,B_(K-1))                               (15)
```

and the remote code array

```text
W_(j,i,t)=X_(i,t+a_(i,j)),
1<=j<=J, 1<=i<=ell, 0<=t<K.                          (16)
```

The entries in (16) occupy distinct physical times, so the array has

```text
N=ell J K                                              (17)
```

binary cells.  To decode coordinate `t`, choose `j` uniformly from
`{1,...,J}`, query the `ell` cells

```text
W_(j,1,t),...,W_(j,ell,t),                            (18)
```

and apply (10).  Then:

```text
number of nonadaptive queries = ell,
P(Bhat_t=B_t)>=1/2+epsilon_0,                          (19)

P(a fixed code cell is queried when decoding fixed t)<=1/J.    (20)
```

Moreover the real-valued decoder `p` detects the same translated tail
variable `Q_t` by the second limit in (7).

**Proof.**  The original within-row separation tends to infinity.  Since
every remote coordinate tends to `+infinity`, choose rows recursively so
that the next row lies more than `K` beyond all previously selected
coordinates; this gives item 1.  The limiting identities and proper-marginal
product laws give items 2--3 after discarding finitely many rows.  The
intervals `a_(i,j)+[0,K-1]` are disjoint, proving (17).  Stationarity makes
the performance independent of `t`.  For a fixed target `t`, each cell in
(18) belongs to at most one choice of row, proving (20).  QED.

This proposition is the exact locally decodable object forced by a putative
defect.  It is a joint source/remote-side-information distribution.  It is
not yet an encoding map.

If one nevertheless inserts (17)--(20) into the numerical definition of a
smooth decoder, its smoothness parameter is

```text
c=N/J=ell K,                                           (21)
```

because the standard bound is `P(query cell u)<=c/N`.  The parameter grows
linearly with the message length.  Stationarity balances the total load
over message coordinates, but standard smoothness is required separately
for each fixed message coordinate.  Averaging over `t` is not a substitute.

## 3. What standard LDC and smooth-code theorems actually say

The following imported results are recorded with the hypotheses relevant to
this problem.

### 3.1 Standard definitions

A binary `(q,delta,epsilon)` locally decodable code is a deterministic map

```text
C:{-1,1}^k -> {-1,1}^n                                (22)
```

with a randomized decoder which, for **every** message `x`, every coordinate
`i`, and every word at Hamming distance at most `delta n` from `C(x)`, uses
at most `q` nonadaptive queries and returns `x_i` with probability at least
`1/2+epsilon`.

A binary `(q,c,epsilon)` smooth code is again a map on the entire Boolean
cube.  There is no corruption in its definition, but for every `x,i` it has
success at least `1/2+epsilon`, and every code coordinate is queried with
probability at most `c/n` when decoding that fixed `i`.

Katz--Trevisan's conversion, in the parameter form recorded as Theorem 1.9
by Briet--Dvir--Gopi, says:

```text
(q,delta,epsilon)-LDC
   => (q,q/delta,epsilon)-smooth code,

(q,c,epsilon)-smooth code
   => (q,epsilon/(2c),epsilon/2)-LDC.                  (23)
```

These statements require correctness for every Boolean message.

### 3.2 The exponential two-query theorem

Kerenidis--de Wolf prove: for every fixed positive `delta,epsilon`, there is
`c_(delta,epsilon)>0` such that every binary two-query LDC encoding `k` bits
has length

```text
n >= 2^(c_(delta,epsilon) k).                          (24)
```

Their quantitative Theorem 4 gives, in the success convention
`1/2+epsilon`,

```text
n >= 2^((3 delta epsilon^2/(98 ln 2)) k - 1).          (24a)
```

The theorem allows general, not merely linear, codes.  The constant depends
on both the adversarial-error fraction and decoding advantage.  It cannot be
held fixed when `delta` tends to zero with `k`.  The two-query result applies
to the order-three formulation; it must not be silently promoted to an
exponential theorem for every fixed number of queries.

For reference, Briet--Dvir--Gopi also prove that a `(q,c,epsilon)`
average-case smooth code, where (22) is defined on the whole cube and
success is averaged over the **uniform** message and a uniform message
coordinate, yields a genuine LDC on

```text
k'=Omega(epsilon^2 k/log(1/epsilon))                  (25)
```

message bits, with error tolerance `Omega(epsilon/c)` and advantage
`Omega(epsilon)`.  Uniform Boolean messages and a deterministic code map are
still hypotheses.

Primary sources:

- I. Kerenidis and R. de Wolf, *Exponential Lower Bound for 2-Query Locally
  Decodable Codes via a Quantum Argument*, J. Comput. System Sci. 69 (2004),
  395--420, DOI `10.1016/j.jcss.2004.04.007`.
- J. Briet, Z. Dvir, and S. Gopi, *Outlaw Distributions and Locally Decodable
  Codes*, Theory Comput. 15 (2019), Article 12, especially Definition 1.8,
  Theorem 1.9, Definition 1.10, and Lemma 1.11,
  `https://theoryofcomputing.org/articles/v015a012/`.

### 3.3 Locally decodable source coding is also different

Makhdoumi--Huang--Medard--Polyanskiy define an almost-lossless source code as
a deterministic encoder `f:X^k->{0,1}^n` and a deterministic local decoder
whose **whole reconstructed block** has error probability at most `varepsilon`.
Their Theorem 3 says that for an iid Bernoulli(`theta`) source, a general
encoder and a two-local decoder, if

```text
varepsilon < min(theta,1-theta)^2,                    (26)
```

then the binary encoded length is at least the source block length.  This
theorem assumes iid source symbols, a deterministic encoder, and small block
error.  Proposition 2.1 has none of these three properties.

Source: A. Makhdoumi, S.-L. Huang, M. Medard, and Y. Polyanskiy, *On Locally
Decodable Source Coding*, arXiv:1308.5239, Definition 1 and Theorem 3.

## 4. Exact hypothesis audit for the stationary decoder

Proposition 2.1 differs from (22) in every structural hypothesis that drives
the lower bound.

1. **No deterministic encoder.**  The remote word `W` is jointly sampled
   with `M^(K)` from the stationary process.  In general it is not a function
   of the message block.  Writing the conditional law `P(W|M=x)` makes a
   stochastic channel only on source-supported messages.
2. **Dependent messages.**  The law of `M^(K)` need not be uniform or have
   support `2^K`.  After Pinsker localization its entropy rate can be zero.
3. **Average-source correctness.**  Equation (19) holds after averaging over
   the stationary source.  It is not a statement for every message word in
   the support, still less every word in the Boolean cube.
4. **No adversarial robustness.**  The proof gives correctness only on the
   unmodified remote process.  It supplies no guarantee after even one
   queried cell is changed.
5. **Growing smoothness constant.**  The literal construction has
   `c=ell K`.  Even if it otherwise were a smooth code, (23) would provide
   only an error fraction of order `1/K`.
6. **Coordinate, not block, error.**  A fixed error probability below `1/2`
   for each bit does not give a small probability of reconstructing all `K`
   bits.  Union bounding gives no useful almost-lossless block guarantee.

For a fixed target `t`, all `ell J` cells which any decoder alternative can
possibly query form only a fraction `1/K` of the array (17).  An adversary
can therefore overwrite every potentially queried cell for that target
while changing at most a `1/K` fraction.  This observation does not assert a
specific failure value for the arbitrary decoder `p`; it shows that no
constant-error robustness follows from the construction.  The vanishing
error fraction predicted by (23) is sharp at the level of this query-support
ledger.

Conditioning on `M^(K)=x` does not repair the issue.  Average success under
the source may be concentrated on a small set of high-probability messages.
Selecting one good remote word for each such `x` gives, at best, a partial
code on a source-weighted subset.  Extending it to the whole Boolean cube
does not preserve correctness.  No finite-message theorem may be applied
until the size/min-entropy and uniform correctness of that subset are
proved.  Section 5A proves these properties after replacing the interval by
a specially chosen sparse set of central times; the growing smoothness
constant survives that replacement.

## 5. Information and entropy bounds that do apply

The local correlation yields a fixed amount of information about each
message coordinate, but those amounts can be completely redundant.
Unless a base is displayed explicitly, `H` and `I` in (27)--(34) use natural
logarithms, consistently with (14); formulas marked `log_2` are in bits.

### Lemma 5.1 (total-correlation correction)

Let `M_1,...,M_K` and `W` be finite random variables.  Define

```text
TC(M^K)=sum_t H(M_t)-H(M^K),
TC(M^K|W)=sum_t H(M_t|W)-H(M^K|W).                    (27)
```

Then

```text
I(M^K;W)
 =sum_t I(M_t;W)-TC(M^K)+TC(M^K|W)                   (28)
 >=sum_t I(M_t;W)-TC(M^K).                           (29)
```

**Proof.**  Expand every mutual information as an entropy difference.
Conditional total correlation is nonnegative by conditional subadditivity.
QED.

For Proposition 2.1, data processing and (14) give

```text
I(B_t;W)>=beta,
H(W)>=I(M^(K);W)>=K beta-TC(M^(K)).                   (30)
```

If the message bits were independent, (30) would give a linear entropy
lower bound.  It still would not give the exponential *length* lower bound
(24), which uses local adversarial correction.  For a zero-entropy
stationary message process,

```text
H(M^(K))=o(K),
TC(M^(K))=K H(B_0)-o(K),                              (31)
```

so (30) may be vacuous.

There is an equivalent Fano-style bound.  If `Bhat_t` is a binary estimator
from `W` with error `e_t`, then

```text
H(W)>=I(M^(K);W)
 >=H(M^(K))-sum_t h_2(e_t).                           (32)
```

The right side can again be negative for a zero-entropy source and fixed
per-coordinate error.  A block-error Fano inequality would be stronger, but
no small block error has been proved.

### Lemma 5.2 (perfect secret-share size)

If a secret `S` is exactly reconstructed from shares `A_1,...,A_ell`, while
`S` is jointly independent of the tuple `A_-i` of all shares except `A_i`,
then

```text
H(A_i)>=H(S).                                         (33)
```

**Proof.**  With `A_-i` denoting all other shares,

```text
H(S)=H(S|A_-i)-H(S|A_1,...,A_ell)
    =I(S;A_i|A_-i)<=H(A_i).                           (34)
```

QED.

This is a one-secret bound.  Replicating many authorized rows for the same
secret does not make their information additive.  Likewise, if
`K` displayed message coordinates are copies or low-entropy functions of a
small latent seed, their number is not the number of independent secrets.

Even pairwise-independent unbiased displayed bits need carry only

```text
H(M_1,...,M_K)>=log_2(K+1),                           (35)
```

and this is sharp.  The proof is the Bessel bound for the orthonormal
functions `1,M_1,...,M_K`.  Pairwise independence by itself therefore gives
only logarithmic entropy.  Deliberately choosing a new sparse set of centers
for each `K` gives much more, as follows; it does not control an interval or
any prescribed family of centers.

## 5A. Sparse centers: linear min-entropy and a genuine average-case code

The entropy obstruction for a consecutive central block is real, but it can
be removed for a different finite set of central times.  This is the
strongest positive coding consequence of the present round.

### Lemma 5.3 (arbitrarily independent sparse finite samples)

Let `F` be any finite-valued observable of a mixing automorphism, with
one-site law `pi`.  For every `K`, `rho>0`, and prescribed minimum gap `R`,
there are

```text
t_1<...<t_K,       min_(s<s') |t_s-t_s'|>R,           (35a)
```

such that

```text
|| Law(F o T^(t_1),...,F o T^(t_K))-pi^K ||_TV<rho.  (35b)
```

**Proof.**  Choose the times inductively.  Once `t_1,...,t_j` have been
fixed, every atom of their joint finite sigma-algebra is one fixed
measurable set.  Twofold mixing, applied to these finitely many atoms and
the finitely many level sets of `F`, makes the law obtained by appending
`F o T^n` arbitrarily close to the old joint law tensored with `pi` as
`n->infinity`.  Choose `n` beyond the prescribed gap and with error less
than a preassigned `rho_j`; tensoring is a total-variation contraction, so
if `P_j` denotes the selected `j`-coordinate law, then

```text
||P_(j+1)-pi^(j+1)||_TV
 <=||P_(j+1)-P_j tensor pi||_TV+||P_j-pi^j||_TV
 <rho_j+||P_j-pi^j||_TV.                              (35b1)
```

Iteration gives total error below `sum_j rho_j`; take this sum below `rho`.
QED.

If `s=max_a pi(a)<1` and `rho<=s^K`, (35b) implies

```text
max_x P((F_(t_1),...,F_(t_K))=x)<=2s^K,
H_infty(F_(t_1),...,F_(t_K))>=K log_2(1/s)-1.         (35c)
```

Thus qualitative mixing does give linear min-entropy on a finite,
`K`-dependent irregular set.  For the balanced sign supplied by Lemma 1.1,
choosing `rho<2^(-K)` makes every Boolean word have positive probability
and makes the message law arbitrarily close to uniform.

### Proposition 5.4 (full-cube average-case smooth code)

Assume the balanced normalization of Lemma 1.1.  For every `K,J` there is a
deterministic map

```text
C_K:{-1,1}^K -> {-1,1}^N,       N=ell J K,            (35d)
```

which is an `(ell,ell K,epsilon_0/2)` average-case smooth code in the exact
sense of Definition 1.10 of Briet--Dvir--Gopi.

**Proof.**  First use Lemma 5.3 with

```text
rho<min(epsilon_0/2,2^(-K-1))                         (35e)
```

to choose central times `t_1,...,t_K`.  Let `D` be their diameter.  Select
`J` bad rows whose `ell J` offsets are all larger than `D` and mutually
more than `D` apart.  Then the cells

```text
W_(j,i,s)=X_i(t_s+a_(i,j))                            (35f)
```

are all distinct.  For each target `s`, the row-uniform decoder (10) has
source-averaged success at least `1/2+epsilon_0`, and every cell is queried
with probability at most `1/J`.

Write `M=(B_(t_1),...,B_(t_K))`.  For a message `x` and remote word `w`, let
`G(x,w)` be the decoder success averaged over the uniform target `s` and
decoder randomness.  Every `x` has positive source probability by (35e).
For each `x`, choose one word `w_x` in the conditional support of `W|M=x`
maximizing `G(x,w)`, and set `C_K(x)=w_x`.  Then

```text
E_(x~Law(M)) G(x,C_K(x)) >= 1/2+epsilon_0.            (35g)
```

Since `0<=G<=1` and `Law(M)` is within `rho` of the uniform cube law,
(35e) changes this average by at most `rho`.  More explicitly, writing `U_K`
for the uniform cube law,

```text
E_(x~U_K)G(x,C_K(x))
 >=E_(x~Law(M))G(x,C_K(x))-rho
 >=E[G(M,W)]-rho
 >=1/2+epsilon_0-rho
 >=1/2+epsilon_0/2.                                   (35g1)
```

The query distribution is still
row-uniform and independent of the chosen codeword.  Since `1/J=(ell K)/N`,
this is precisely the claimed average-case smooth code.  QED.

The approximate proper-subset privacy from Proposition 2.1 remains a
statement about the **source law** of `(M,W)` within each authorized row.
The conditional-support choice `x|->w_x` need not preserve that privacy for
each full-cube message.  This causes no gap in Proposition 5.4 or in the
Briet--Dvir--Gopi conversion, because average-case smooth codes require only
uniform-average correctness and the per-target query-probability bound, not
secret-sharing privacy.  Conversely, no perfect-secret-sharing lower bound
may be applied to the derandomized code without separately restoring
pointwise privacy.

Lemma 1.11 of Briet--Dvir--Gopi now gives a genuine `ell`-query LDC of the
same length `N`.  With

```text
eta=epsilon_0/2,        c=ell K,                      (35h0)
```

there are absolute positive constants `c_1,c_2,c_3` such that it encodes

```text
k'>=c_1 eta^2 K/log(1/eta)=Omega(K)                   (35h)
```

bits, with certified error fraction

```text
delta'>=c_2 eta/(ell K)=:c_0/K                       (35h1)
```

and advantage at least `c_3 eta`.  Regard the resulting code as an LDC with
the particular certified parameter `delta'=c_0/K`.  Also `k'<=K`.  For
`r=3`, inserting these parameters into (24a) yields only

```text
N >= 2^((3(c_0/K)(c_3 eta)^2/(98 ln 2)) k' - 1),
                                                        (35i)
```

whose exponent is bounded independently of `K` (and is bounded below by a
constant because `k'=Omega(K)`).  This is compatible even with `N=2K` (take
`J=1`).  The theorem would become
contradictory only after proving a constant smoothness/error fraction, the
same missing density resource identified in (46).

This sparse construction does not transfer linear min-entropy back to the
consecutive block `(B_0,...,B_(K-1))`.  Its times and gaps depend on `K` and
on the exponentially small tolerance in (35e); mixing supplies no rate or
positive-density choice.  Bounded-gap blocks may have entropy `o(K)` in a
mixing zero-entropy process.  Translation covariance transports the local
decoder to the chosen sparse centers, but it does not change the law of a
consecutive central name.

## 6. Translation covariance, geometry, and the missing rate

For one shape, stationarity gives `K` translated deterministic decoders, one
for each message coordinate.  It does not give `J` randomized query choices
for the same coordinate.  Replicating `J` bad rows does, but the cells form
`ell J` translated columns of length `K`, giving (21).

More generally, before separating the columns, the number of distinct cells
is the sumset size

```text
N_(K,J)=|[0,K-1]+{a_(i,j):1<=i<=ell,1<=j<=J}|.        (36)
```

For a fixed target, if `m(u)` is the number of row/query slots which collide
at code cell `u`, the exact ledger is

```text
c=N_(K,J) max_u m(u)/J.                               (36a)
```

Thus `N_(K,J)/J` is valid only when the collision multiplicity is one (and
is the optimistic order when multiplicity stays bounded).  A Hadamard-style
constant-smoothness decoder would require
the query offsets to fill a bounded-doubling/dense finite geometry.  A
separated bad sequence supplies no such bound.  It may be thinned to be
superlacunary **between selected row supports**, in which case (36) equals
`ell J K`.  This thinning says nothing about ratios or other internal
geometry inside an original row.

If one insists on retaining every unused physical site between the first
and last query, the code length is instead at least

```text
K+max_(i,j)a_(i,j)-min_(i,j)a_(i,j),                  (37)
```

which can grow arbitrarily faster than `J` or `K`.  Ordinary twofold mixing
gives no upper bound on these gaps.  An exponential lower bound such as
(24) cannot contradict a superlacunary physical length which may already be
superexponential.

There is also no hidden rate from block mixing.  For each fixed block length
`L` and tolerance, twofold mixing supplies a finite threshold after `L` is
fixed.  It gives no comparison among:

```text
number J of decoder alternatives,
message length K,
largest bad gap,
mixing threshold for the K-block algebra.             (38)
```

Making the shapes more lacunary only worsens this comparison.  Translation
covariance therefore cannot turn the two-query exponential lower bound into
a contradiction without a new density or quantitative-mixing estimate.

## 7. Adversarial finite models

### 7.1 Hadamard code: the exponential length is real

For `x in F_2^K`, the Hadamard code is indexed by `a in F_2^K`:

```text
C_x(a)=(-1)^(a dot x),       n=2^K.                   (39)
```

To decode bit `x_i`, choose uniform `a`, query `a` and `a+e_i`, and multiply
the two signs.  Each coordinate is queried with probability at most `2/n`.
If a fraction `delta` of the word is corrupted, the union bound gives
success at least `1-2 delta`.  Thus this is a genuine translation-covariant
two-query smooth/LDC construction, and its exponential length agrees with
(24).  Translation covariance by itself does not create a contradiction.

### 7.2 LFSR/simplex code: long displayed words, logarithmic seed

Let `V` be uniform in `GF(2^d)`, `gamma` primitive, and

```text
X_t=(-1)^Tr(gamma^t V),       N=2^d-1.                (40)
```

Distinct displayed coordinates are pairwise independent.  Whenever
`gamma^b=1+gamma^a`,

```text
X_t X_(t+a) X_(t+b)=1.                                (41)
```

Hence every displayed symbol has a translated deterministic two-query
decoder at the corresponding shape.  The complete word is determined by
the `d` seed bits, so

```text
H(X_0,...,X_(N-1))=d=log_2(N+1).                      (42)
```

This is the punctured Hadamard/simplex code.  Randomizing over all additive
decompositions of a target linear functional produces genuine smooth query
choices, but the exponential length is measured against the independent
seed dimension `d`, not the `N` highly dependent displayed coordinates.
Using one fixed relation as in (41) gives only deterministic, nonsmooth
queries.  A shared noisy sign gives the soft kernel `p(x,y)=rho xy` while
increasing the seed entropy by at most one bit.

### 7.3 Polynomial evaluation and higher order

Let `P` be uniform among polynomials of degree at most `r-2` over `F_Q`.
The word `(P(t))_(t in F_Q)` has entropy

```text
(r-1)log_2 Q.                                         (43)
```

Any `r-1` distinct evaluations are independent and determine every other
evaluation by interpolation.  Thus there are `(r-1)`-query local decoders
and perfect proper-subset privacy, while a long displayed word contains only
`r-1` independent field symbols.  This exactly tests the all-order
secret-sharing formulation.  Applying an LDC theorem with `Q` displayed
evaluations as `Q` independent messages would confuse word length with
message entropy.  This is a `Q`-ary secret-sharing test; no binary reduction
preserving exactly `r-1` queries and all privacy statements is being claimed.

### 7.4 Repeated secret and dependent source

Let `S` be one fair secret.  For every row `j` choose independent fair pads
`A_(j,1),...,A_(j,ell-1)` and put

```text
A_(j,ell)=S xor A_(j,1) xor ... xor A_(j,ell-1).      (44)
```

Every proper subset of a row is independent of `S`, and every full row
recovers it.  Declare all `K` message coordinates to equal `S`.  Then
arbitrarily many message positions and decoder rows encode only one bit of
message entropy.  This model saturates the redundancy and secret-sharing
identities and falsifies any lower bound depending on the number of displayed
message coordinates rather than their joint entropy.  It is a finite source
model, not a mixing process.

### 7.5 Zero entropy and superlacunarity

In a finite generating coding of a mixing zero-entropy automorphism,

```text
H(Y_0,...,Y_(K-1))=o(K).                              (45)
```

Every one-site variable is measurable in every remote future tail and has
finite remote-block approximations of growing length.  Thus dependent-source
recoverability and genuine twofold mixing coexist.  Known examples do not
supply the fixed finite-query bad shapes assumed in this round, but they
show that the missing independent-message hypothesis cannot be inferred
from mixing.

Selecting row supports successively beyond the preceding finite support
makes all finite query cells disjoint and removes accidental bounded
differences, exactly as in Proposition 2.1.  This inter-row lacunarity gives no
upper bound on (37), no constant smoothness, and no rate for the block-mixing
threshold.  LFSR and polynomial words show at every finite level that this
low-entropy local-decoder behavior is algebraically consistent.

## 8. Outcome

The strongest rigorous coding consequence of a putative least-order defect
is Proposition 5.4.  Sparse-center sampling and derandomization upgrade the
source decoder of Proposition 2.1 to a deterministic full-cube average-case
smooth code, and hence to a genuine `(r-1)`-query LDC encoding `Omega(K)`
bits.  With `J` replicated rows, each query cell has probability `1/J`, but
the standard smoothness parameter is still `c=(r-1)K`, so the certified
adversarial error fraction is only `Omega(1/K)`.

No standard coding lower bound applies:

- Kerenidis--de Wolf can be applied after Proposition 5.4 at the certified
  parameter `delta=c_0/K`, for which its exact exponent is bounded;
- Katz--Trevisan smoothness is per fixed message coordinate and has constant
  `c`, whereas the literal source array has `c` growing with `K`;
- sparse sampling supplies the uniform Boolean average and a deterministic
  full-cube code, but does not improve `c=(r-1)K`;
- the two-local source-coding converse assumes iid Bernoulli messages, a
  deterministic encoder, and small whole-block error; and
- Shannon/Fano bounds charge joint message entropy, which is sublinear in
  the zero-entropy obstruction and may be carried by one repeatedly shared
  secret.

To reopen the route one needs a new theorem derived from ordinary twofold
mixing which supplies at least one of the missing resources:

```text
linear min-entropy on a prescribed dense/consecutive message family,
worst-case correctness with constant smoothness on a large Boolean cube,
constant-fraction adversarial robustness,
or a density/small-sumset bound making N_(K,J)/J=O(1). (46)
```

Sparse qualitative mixing does give linear min-entropy and average-case
full-cube correctness, but none of the strengthened resources in (46)
follows from stationarity, pairwise separation, or qualitative mixing alone.
Producing one for the fixed off-diagonal decoder family would be a new
theorem-strength compatibility statement, not a routine application of LDC
theory.
