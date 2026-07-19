# R-047: slow entropy and graph-joining limits

This round asks whether a sublinear complexity invariant can replace
Kolmogorov--Sinai entropy after the Pinsker reduction.  The main outcome is
negative, but there is a useful exact lemma.  With the normalization by the
base name entropy, every fixed graph copy has asymptotic complexity one,
whereas a joining with a product `k`-coordinate marginal has complexity at
least `k`.  These two statements use opposite orders of limits.  Ordinary
mixing gives no common moving block scale on which both can be transferred.

All logarithms are natural unless a base is displayed.

## 1. Semicontinuity sign audit

Let `S` be the shift on a finite-alphabet shift space and let `Q` be its
time-zero partition.  For every invariant measure `rho`,

```text
h_rho(S,Q)=inf_(N>=1) N^(-1) H_rho(Q^[0,N)).          (1)
```

Each term on the right is continuous in the finite `N`-block law.  Thus the
entropy map is **upper** semicontinuous:

```text
rho_m -> rho  implies  h_rho(S,Q)>=limsup_m h_(rho_m)(S,Q).   (2)
```

Consequently entropy may jump upward.  This is exactly the direction in a
graph-joining limit.  If `Delta_n=(Id,T^n)_*mu` and `T` is mixing, then
`Delta_n -> mu x mu`; the systems `(X^2,Delta_n,T x T)` are copies of `T`,
whereas `(X^2,mu^2,T x T)` has entropy `2h(T)`.  Equations (1)--(2) permit

```text
h(T),h(T),...  ->  2h(T).                             (3)
```

Hence upper semicontinuity plus additivity is not a positive-entropy
obstruction.  The same sign issue applies to every complexity which is
larger on a product.  A contradiction would require lower semicontinuity,
or a direct upper bound on the limiting complexity.

Here is the invariant-independent no-go statement.

**Proposition 1.1 (wrong-way semicontinuity).**  Let `J` be an isomorphism
invariant of probability-preserving systems, and suppose for a nontrivial
mixing `T` that

```text
J(T x T)>J(T).                                        (4)
```

Then `J` is not lower semicontinuous along the graph measures
`Delta_n -> mu^2`.  More generally, if a separated graph limit `lambda` has
`T x T` as a factor and `J` is factor-monotone, then

```text
J(lambda)>=J(T x T)>J(T)=J(Delta_(n_1,...,n_s)),      (5)
```

so lower semicontinuity fails along that graph sequence.  Upper
semicontinuity is compatible with (5) and gives no contradiction.

**Proof.**  Projection onto the first graph coordinate is an isomorphism
from every graph joining to `T`.  In the two-coordinate case mixing gives
weak convergence to `mu^2`.  Lower semicontinuity would say
`J(T x T)<=liminf J(Delta_n)=J(T)`, contrary to (4).  The factor version is
identical.  QED.

The zero-entropy setting below is used only as the already registered
Pinsker reduction R-003.  No localization is inferred from (1)--(3).

## 2. Normalized Shannon name complexity

Fix a nontrivial finite partition `P` of `(X,mu)` and put

```text
P_N=join_(t=0)^(N-1) T^(-t)P,
E(N)=H_mu(P_N)>0.                                     (6)
```

For `s>=2`, an integer tuple `a=(a_1,...,a_s)`, and its graph joining

```text
Delta_a=(x |-> (T^(a_1)x,...,T^(a_s)x))_*mu,          (7)
```

let `S=T^(x s)` and

```text
Q=join_(i=1)^s pi_i^(-1)P,
R_a(N)=H_(Delta_a)(Q_N)/E(N).                         (8)
```

Write `D(a)=max_i a_i-min_i a_i`.

### Lemma 2.1 (every fixed graph has normalized complexity one)

For every fixed finite tuple `a`,

```text
1 <= R_a(N) <= E(N+D(a))/E(N) -> 1.                  (9)
```

This holds in particular for every zero-KS-entropy factor and for every
order `s`.

**Proof.**  Pulling `Q_N` back through the graph parametrization gives

```text
H_(Delta_a)(Q_N)
 =H_mu(join_(i=1)^s T^(-a_i)P_N).                    (10)
```

The join contains one translate of `P_N` and is contained in the name
partition on the integer interval from `min a_i` to `max a_i+N-1`.  This
gives the inequalities in (9).

For completeness, if `e_N=E(N+1)-E(N)`, stationarity and increasing
conditioning show that `e_N` decreases to `h_mu(T,P)`.  If this limit is
zero, then for fixed `D`,

```text
0<=E(N+D)-E(N)<=D e_N ->0,                            (11)
```

and division by `E(N)>=H(P)>0` proves (9).  If the limit is positive, then
`E(N)~Nh_mu(T,P)` and the same ratio also tends to one.  QED.

The tuple in Lemma 2.1 is fixed before `N` tends to infinity.  No statement
uniform in `D(a)` is present.

### Lemma 2.2 (product marginals force an exact integer lower bound)

Let `lambda` be an `s`-fold self-joining.  If its marginal on a set `I` of
`k` coordinates is `mu^k`, then for every `N`,

```text
H_lambda(Q_N)>=k E(N),
H_lambda(Q_N)/E(N)>=k.                                (12)
```

In particular pairwise product marginals force the factor `2` exactly.  At
a least failed order `s`, where every proper marginal is product, the lower
bound is `s-1`.

**Proof.**  The `I`-coordinate projection of `Q_N` has entropy
`H_(mu^k)(P_N^(x k))=kE(N)`, and entropy cannot increase under a factor map.
QED.

The factor `2` is the strongest consequence of pairwise product marginals
alone.  If `U,V` are independent uniform variables in a finite field `K`,
then the shares

```text
Z_c=U+cV  (c in K),       Z_infinity=V                (13)
```

are pairwise independent, while every number of them together has entropy
only `2 log|K|`.  Likewise, for all-proper-product marginals, independent
`Z_1,...,Z_(s-1)` and `Z_s=sum_(i<s)Z_i` have joint entropy exactly
`(s-1)log|K|`.  Thus neither `2` nor `s-1` can be improved without more than
the stated marginal information.

## 3. The exact noncommuting limits

Suppose graph joinings `Delta_(a^m)` converge to `lambda` in the joining
topology.  Equivalently for the present purpose, every fixed finite table of
rectangle probabilities converges.  Assume `lambda` has a product marginal
on some fixed `k>=2` coordinates.  Finite-simplex continuity of Shannon
entropy and Lemmas 2.1--2.2 give

```text
for every m:  lim_(N->infinity) R_(a^m)(N)=1,         (14)

for every N:  lim_(m->infinity) R_(a^m)(N)
 =H_lambda(Q_N)/E(N)>=k.                              (15)
```

Therefore

```text
lim_m lim_N R_(a^m)(N)=1,
liminf_N lim_m R_(a^m)(N)>=k.                         (16)
```

This is not a formal exchange of two existing uniform limits: (14) starts
only after the whole tuple `a^m` has been fixed, while (15) starts only after
the block length `N` has been fixed.

The failure persists under every proposed subsequence of scales.

**Corollary 3.1 (two hostile diagonals).**

1. For every prescribed sequence `N_j -> infinity` and every
   `eta_j downarrow 0`, there is a strictly increasing graph subsequence
   `m_j` such that
   ```text
   R_(a^(m_j))(N_j)>=k-eta_j.                         (17)
   ```
2. For every prescribed graph subsequence `m_j` and every
   `eta_j downarrow 0`, there are increasing lengths `N_j -> infinity`
   such that
   ```text
   R_(a^(m_j))(N_j)<=1+eta_j.                         (18)
   ```

**Proof.**  Choose `m_j` recursively from the fixed-`N_j` convergence (15).
For (18), choose `N_j` recursively large enough in the pointwise limit (14).
QED.

Thus choosing

```text
a_N=H_mu(P_N)=E(N)                                   (19)
```

does produce a perfect numerical detector:

```text
lim_(N->infinity) H_(Delta_a)(Q_N)/a_N=1
```

for each graph, whereas every pair-product limit has lower limit at least
`2`.  It does not produce an obstruction, because this detector has an
upward discontinuity along graph measures.  Restricting (19) to any fixed
subsequence of lengths leaves (14)--(18) unchanged.

The normalization asked for in symmetric notation is literally the same
one.  If

```text
widehat-P_L=join_(t=-L)^L T^(-t)P,
widehat-E(L)=H_mu(widehat-P_L),                        (19a)
```

then a graph tuple of diameter `D` is squeezed between
`widehat-E(L)` and `widehat-E(L+D)`, while a product `k`-coordinate
marginal has entropy `k widehat-E(L)`.  Hence every assertion in Sections
2--4 holds with `N` replaced by `L` and `E` by `widehat-E`.

## 4. The strongest genuine common-scale exclusion lemma

The preceding gap can be stated as an exact sufficient condition.  Let
`q=|P|`, let `D_m=D(a^m)`, and let

```text
delta_m(N)=d_TV(Law_(Delta_(a^m))(Q_N),Law_lambda(Q_N)).   (20)
```

### Proposition 4.1 (a common graph/product scale is impossible)

Under the hypotheses of Section 3, there is no sequence `N_m -> infinity`
such that both

```text
E(N_m+D_m)/E(N_m) -> 1,                               (21)
```

and

```text
[delta_m(N_m) s N_m log q+h_2(delta_m(N_m))]/E(N_m)
 ->0.                                                 (22)
```

Here (22) may be replaced by any hypothesis directly saying that the two
`Q_(N_m)` entropies differ by `o(E(N_m))`.

**Proof.**  By (9) and (21),

```text
H_(Delta_(a^m))(Q_(N_m))/E(N_m)<=1+o(1).              (23)
```

The two `Q_(N_m)` laws have at most `q^(sN_m)` atoms.  The finite-alphabet
entropy continuity bound gives

```text
|H_(Delta_(a^m))(Q_(N_m))-H_lambda(Q_(N_m))|
 <=delta_m(N_m)sN_m log q+h_2(delta_m(N_m)).          (24)
```

Equations (22)--(24) contradict the lower bound
`H_lambda(Q_(N_m))/E(N_m)>=k>=2`.  QED.

For every fixed `m`, a sufficiently large `N` makes (21) true.  For every
fixed `N`, a sufficiently large `m` makes (22) true.  Neither ordinary
mixing nor zero entropy puts the same `(m,N)` in both regions.  Proposition
4.1 is the exact missing uniformity statement; it does not assume an
entropy map uniform at moving block length.

The required accuracy in (22) can be much stronger than unnormalized weak
convergence.  In a zero-entropy process `E(N)=o(N)`, so one needs roughly

```text
delta_m(N_m)=o(E(N_m)/N_m),                           (25)
```

not merely `delta_m(N_m)->0`.  Mixing supplies a threshold only after both
`N_m` and this small accuracy have been fixed.

## 5. Superlacunary gaps do not repair the quantifiers

There is a complementary selection lemma which uses only ordinary mixing.

**Lemma 5.1 (blocks first, gaps second).**  Let `T` be mixing, `P` finite,
and `s>=2`.  Given arbitrary block lengths `N_j`, tolerances `eta_j>0`, and
gap lower bounds `G_j`, one can choose ordered tuples
`a_1^j<...<a_s^j` such that

```text
min_(u!=v)|a_u^j-a_v^j|>=G_j                          (26)
```

and every two coordinate `P_(N_j)`-names under `Delta_(a^j)` are within
`eta_j` of the product law.  The `G_j` may dominate any prescribed function
of `N_j`, for example an iterated exponential.

**Proof.**  Once `P_(N_j)` and `eta_j` are fixed, mixing of the finitely many
atoms gives a threshold `R_j` beyond which its two translates have joint
table within `eta_j` of product.  Choose a step larger than
`max(G_j,R_j)` and take an arithmetic progression of `s` times.  Every
nonzero difference is beyond the same threshold.  QED.

After decreasing the table tolerance according to the entropy continuity
bound, Lemma 5.1 gives

```text
H_(Delta_(a^j))(Q_(N_j))/E(N_j)>=2-o(1).              (27)
```

All graph systems in (27) are nevertheless copies of `T`.  This is a
fixed-system version of the moving-scale discontinuity.  It is not asserted
that the selected `s`-fold graph measures have a nonproduct cluster point;
the lemma is an adversarial test against any estimate based only on the
numerical ratio `gap/block length`.

## 6. Audit of proposed slow invariants

The following conclusions are definition-sensitive only in their first
sentence; the graph no-go in Proposition 1.1 is not.

1. **KS entropy.**  It is additive on products and, in finite-alphabet
   symbolic models, upper semicontinuous.  The sign permits the entropy
   increase in (3).  In the Pinsker factor it is zero on both the base and
   every finite product, so strictness disappears as well.

2. **Shannon entropy dimension.**  For the common partition version
   ```text
   overline-d(P)=limsup_N log E(N)/log N,              (28)
   ```
   replacing `E(N)` by `2E(N)` does not change the value.  Thus this critical
   exponent fails strict product growth.  The same warning applies to every
   critical scale which ignores multiplicative constants.

3. **Exact slow coefficients.**  A quantity such as
   `limsup E(N)/b_N` doubles for the product partition when it has a finite
   nonzero value.  With the adapted choice `b_N=E(N)` it is exactly the
   detector of Section 3, and it has the unavoidable upward graph jump.
   Taking a supremum over partitions restores isomorphism invariance but
   does not restore lower semicontinuity; Proposition 1.1 forbids that
   combination whenever product growth is strict.

4. **Kushnirenko sequence entropy.**  For a fixed sequence `A={t_j}` and
   fixed partition, the independent product partition has exactly twice the
   entropy of the base at every finite truncation, hence
   ```text
   h_A(T x T,P x P)=2h_A(T,P).                        (29)
   ```
   A graph coordinate partition pulls back to the moving partition
   `P join T^(-n)P`, not to `P`; only the system-level supremum is protected
   by graph isomorphism.  In either formulation, strict product growth plus
   isomorphism invariance falls under Proposition 1.1.  Sparse independence
   sequences also have no controlled density, as recorded in R-032.

5. **Covering slow entropy and finite-block complexity.**  At fixed `N`,
   every statistic continuous in the finite name law has the same diagonal
   obstruction as Shannon entropy.  Typical-cover numbers have the same
   conclusion with the usual slack in the covered mass and Hamming radius.
   Product covering numbers may multiply, but a critical growth exponent
   can ignore that constant on the logarithmic scale; if an exact rate is
   strictly larger, it suffers the graph jump.

6. **Rate distortion.**  Ordinary per-time finite-alphabet rate distortion
   is bounded above by lossless entropy rate and is therefore zero on a
   zero-entropy factor.  Unnormalized or slowly normalized finite-block
   rate-distortion functions are continuous in each fixed finite source law
   (away from an endpoint, or with distortion slack), so their block length
   cannot move through a graph limit without a new uniform modulus.  For
   independent identical sources and additive distortion, the exact
   rate-distortion function adds after the standard distortion allocation;
   this again makes the limit more complex and has the wrong semicontinuity
   sign.

For a general factor-monotone covering or rate invariant, a pair-product
factor universally forces only

```text
J(lambda)>=J(T x T).                                  (30)
```

A numerical factor `2` requires a separately proved product-additivity
formula.  It is automatic for Shannon block entropy by Lemma 2.2, but not
from factor monotonicity alone.

## 7. All-order finite cyclic/LFSR hostile model

The next exact model realizes both sides of the scale jump and shows that
proper-product block marginals do not force more complexity than their
factor lower bound.

### Proposition 7.1 (an MDS graph name at any prescribed scale)

Fix `s>=3`, a block length `L>=1`, and an arbitrary integer gap bound `G`.
There are a finite zero-entropy system `(Omega,T)`, a binary partition `P`,
and integer representatives `a_1,...,a_s` with all pairwise gaps greater
than `G` such that:

1. every `s-1` coordinate length-`L` graph name is a family of independent
   fair bits;
2. the full `s` coordinate blocks satisfy one coordinatewise parity relation;
3. with `Q=join_i pi_i^(-1)P`,
   ```text
   E(L)=L,
   H_(Delta_a)(Q_L)=(s-1)L;                            (31)
   ```
4. at every `N>=d=(s-1)L`,
   ```text
   E(N)=H_(Delta_a)(Q_N)=d.                            (32)
   ```

Thus the normalized graph complexity is exactly `s-1` at the proposed
scale and exactly `1` after the seed is resolved.  The integer gaps can be
superlacunary relative to `L` without changing any statistic.

**Construction and proof.**  Put `d=(s-1)L`, let
`F=GF(2^d)`, choose a primitive element `gamma`, and let `Omega=F` with
uniform measure and

```text
T(V)=gamma V,
X_t(V)=(-1)^(Tr(gamma^t V)).                           (33)
```

The partition `P` is the sign of `X_0`.  Set

```text
c_i=gamma^(iL),                   0<=i<=s-2,
c_(s-1)=sum_(i=0)^(s-2)c_i=gamma^b                    (34)
```

for the unique residue `b mod M`, where `M=2^d-1`.  The sum in (34) is
nonzero because `1,gamma,...,gamma^(d-1)` is an `F_2` basis.  Use time
residues `0,L,...,(s-2)L,b`.

The coefficient vectors of the first `s-1` length-`L` blocks are

```text
{gamma^(iL+j):0<=i<=s-2, 0<=j<L},                    (35)
```

which are precisely a basis of `F` over `F_2`.  The last block replaces,
for every `j`, its coefficient by

```text
c_(s-1)gamma^j=sum_(i=0)^(s-2)gamma^(iL+j).           (36)
```

Deleting any one of the `s` blocks leaves a basis: if an original block is
deleted, (36) replaces each missing basis vector by its sum with the
corresponding vectors in the other blocks.  The trace pairing is
nondegenerate, so evaluation at any such basis sends uniform `V` to `d`
independent fair bits.  Equation (36) is also the asserted coordinatewise
parity relation.  This proves (31).

The first `d` consecutive coefficients already form a basis, so a base
`d`-name determines `V`.  It follows that both entropies in (32) equal
`H(V)=d`.  Finally `T^M=Id`.  Adding independently chosen multiples of `M`
to the time residues leaves all powers unchanged and makes the integer
representatives ordered with gaps larger than `G`, or larger than any
prescribed finite list of bounds.  QED.

The uniform system has the fixed point `V=0` in addition to one Singer
cycle.  Conditioning on `F^*` gives an ergodic finite cycle; all stated
finite laws then change in total variation by at most `2^(-d)`, while the
parity relation remains exact.  These periodic models are hostile tests for
finite-block inequalities, not counterexamples to mixing of all orders.

For zero-radius typical name covers the same example is exact.  At scale
`L` the base law is uniform on `2^L` words and the graph law is uniform on a
linear code of size `2^((s-1)L)`; at scale `N>=d` both are uniform images of
the same `2^d` seeds.  Thus atom-cover complexity and zero-distortion rate
distortion see the exact same scale reversal.  Positive-radius Hamming
covers require their usual radius slack, but the fixed-law diagonal
obstruction of Section 6 still applies.  All `L` translated parity checks
share the same `d` seed bits, which is the finite MDS/common-syndrome
redundancy already encountered in R-043.

## 8. Surviving conclusion

The strongest universal statement from this route is Proposition 4.1:
a bad pair-product graph limit cannot admit one moving scale which is both

1. long enough to forget the finite graph diameter in normalized base name
   entropy; and
2. short/uniform enough that weak convergence of graph joinings transfers
   the entire moving block law with error `o(E(N))`.

Each condition is available separately, in the opposite order of limits.
Zero entropy, ordinary mixing, an adapted normalization `a_N=E(N)`, and an
arbitrary subsequence of scales do not put them together.  Pairwise product
marginals give the exact factor `2` lower bound for Shannon blocks (and
proper-product marginals give `s-1`), but the graph stages can already look
product-like on every preassigned finite scale.

Reopen this route only with an origin-sensitive estimate proving (21)--(22)
on a common scale for every arbitrary separated bad tuple sequence, or with
an invariant having a directly proved no-upward-jump property stronger than
ordinary lower semicontinuity.  Such a property cannot hold for all graph
limits of mixing systems by Proposition 1.1, so it must use additional
bad-limit structure beyond pairwise product marginals.
