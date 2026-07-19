# Sequence entropy, sparse independence, and bad-shape translations

This round starts from the fixed finite symbolic process and the exact
predictors `p,q` of R-028.  It does not assume nullness, finite rank, an
entropy sign, or a mixing rate.  The main quantitative outcome is a sharp
separation:

* suitably translated bad blocks have an exactly computable positive
  Kushnirenko sequence entropy;
* the same higher-order defect gives an entropy **deficit**, rather than an
  extra lower bound, inside each full bad block;
* along an untranslated union of bad rows, twofold mixing alone forces only
  logarithmic joint entropy, and finite linear models show that logarithmic
  order is sharp;
* the translations needed to make blocks independent have uncontrolled
  density.  Therefore none of these bounds yields positive Kolmogorov--Sinai
  entropy or a fixed pair-correlation spike.

All logarithms below are natural.

## 1. Fixed symbolic data and sequence entropy

Let `(Y_n)_(n in Z)` be a stationary mixing process on a finite alphabet
`A`, let `P` be its time-zero coordinate partition, and let `nu` be the law
of `Y_0`.  Write

```
H_0=H(nu)=H(P).                                        (1)
```

At a least failed order `r>=3`, R-028 gives, after ordering, translating,
and passing to a subsequence, shapes

```
F_m={0,n_1^m,...,n_(r-1)^m},
0<n_1^m<...<n_(r-1)^m,                                (2)
```

whose pairwise gaps tend to infinity.  The law `lambda_m` of the full
`F_m`-name converges to a law `lambda` on `A^r`.  Every proper marginal of
`lambda` is the corresponding product marginal.  There are centered
one-site functions `phi_i`, bounded by one, such that

```
integral product_(i=0)^(r-1) phi_i(y_i) d lambda
     =delta!=0.                                       (3)
```

R-028 also supplies a pure remote kernel `p` and one fixed future-tail
variable `q`, both bounded by one, with

```
a=||p||_2^2>0,
E[q p(Y_(n_1^m),...,Y_(n_(r-1)^m))] ->a.              (4)
```

For an increasing sequence `A={a_1<a_2<...}` define

```
h_A(S,P)=limsup_(N->infinity)
          (1/N) H(join_(j=1)^N S^(-a_j)P).            (5)
```

This normalization is per selected time, not per length of the ambient
integer interval.

## 2. Exact information in one bad block

Put `X=(Y_1,...,Y_(r-1))` for the remote coordinates under `lambda`.  Since
the remote marginal is exactly `nu^(r-1)`, the total correlation of the
full limiting block is just one mutual information:

```
I_*=I_lambda(Y_0;X)
   =D(lambda || nu^r)
   =r H_0-H(lambda).                                  (6)
```

In particular,

```
(r-1)H_0 <= H(lambda)=rH_0-I_* <=rH_0.               (7)
```

The correlation defect gives a numerical lower bound on `I_*`.  Under the
product law `nu^r`, the expectation in (3) is zero.  If `d_TV` denotes total
variation, then

```
|delta|<=2 d_TV(lambda,nu^r),
D(lambda||nu^r)>=2 d_TV(lambda,nu^r)^2,               (8)
```

where the second inequality is Pinsker's inequality in natural units.
Consequently

```
I_*>=delta^2/2,
H(lambda)<=rH_0-delta^2/2.                            (9)
```

Thus a bad block is not a source of excess entropy.  It has a fixed entropy
loss relative to `r` independent coordinates, while any `r-1` of its
coordinates still have maximal entropy.

The common tail predictor yields a second, fixed-secret formulation.  Let
`Q` be a finite-valued conditional expectation of `q` on a sufficiently
fine finite partition of its range.  It can be chosen centered, bounded by
one, and so that `||Q-q||_2<a/4`.  From (4), eventually

```
|E[Q p(X_m)]|>=a/2.                                   (10)
```

The product of the marginal laws of `Q` and `X_m` gives expectation zero
to `Q p(X_m)`.  Another application of Pinsker therefore gives

```
I(Q;X_m)>=a^2/8                                      (11)
```

for all sufficiently large selected rows.  This is genuinely about one
fixed finite secret `Q`, not a row-dependent central variable.  It still
does not add linearly over rows:

```
sum_(j=1)^J I(Q;X_j | X_1,...,X_(j-1))
   =I(Q;X_1,...,X_J)<=H(Q).                           (12)
```

Individual lower bounds (11) can be completely redundant, as in secret
sharing.

## 3. A changing-block independence lemma

Ordinary mixing is sufficient to separate a recursively chosen sequence of
whole finite blocks.  No uniform mixing coefficient is needed.

### Lemma 3.1 (independent translations of changing finite partitions)

Let `S` be mixing, let `beta_j` be any sequence of finite measurable
partitions, and let `epsilon_j>0`.  If each `beta_j` is supported on a finite
set of symbolic times, there are translations `t_j`, with the translated
supports occurring successively from left to right and with arbitrarily
prescribed finite lower bounds on the intervening gaps, such that

```
I(S^(-t_j)beta_j ; join_(i<j) S^(-t_i)beta_i)
    <=epsilon_j.                                      (13)
```

**Proof.**  Suppose the first `j-1` translations have been chosen and call
their finite join `alpha`.  At this stage both `alpha` and `beta_j` are
fixed finite partitions.  Mixing gives, for every pair of their atoms,

```
mu(A intersection S^(-t)B)->mu(A)mu(B).               (14)
```

Hence their finite joint probability table tends to the product table.
Mutual information is continuous on this fixed finite simplex, so it tends
to zero.  Choose `t=t_j` beyond both the resulting threshold and the right
endpoint/gap requirement.  This proves (13) recursively.  QED.

The threshold at stage `j` depends on the entire previous join and on the
current changing partition `beta_j`.  Lemma 3.1 is a sparse diagonal
selection, not uniform block mixing.

## 4. Exact sequence entropy on translated bad blocks

Let

```
beta_j=join_(u in F_(m_j)) S^(-u)P,                   (15)
```

where `m_j` is a subsequence along which the full name laws converge to
`lambda`.  Apply Lemma 3.1 with `sum_j epsilon_j<infinity`, and choose the
translations so that the sets `t_j+F_(m_j)` are disjoint ordered blocks.
Let `A^+` be the increasing enumeration of their union.

At the end of `J` complete blocks, the entropy chain rule and (13) give

```
sum_(j=1)^J H(beta_j)-sum_(j=1)^J epsilon_j
 <=H(join_(j=1)^J S^(-t_j)beta_j)
 <=sum_(j=1)^J H(beta_j).                             (16)
```

Since `H(beta_j)->H(lambda)` and every block contains exactly `r` selected
times, endpoint normalization gives `H(lambda)/r`.  Adding at most `r-1`
coordinates of the next block changes entropy by at most `(r-1)H_0`, so it
does not change the limit.  Therefore

```
h_(A^+)(S,P)=H(lambda)/r
            =H_0-I_*/r.                              (17)
```

Combining (7) and (9),

```
((r-1)/r)H_0
 <=h_(A^+)(S,P)
 <=H_0-delta^2/(2r).                                  (18)
```

This is the strongest direct quantitative statement obtained from the bad
full-block law.  The nonproduct defect produces the strict upper bound in
(18), not a stronger lower bound.

There is a useful comparison.  Remove the central time from every block
and let `A^-` enumerate

```
union_j (t_j+(F_(m_j) setminus {0})).                 (19)
```

Data processing shows that (13) also holds for the remote subpartitions.
Their entropies tend to `(r-1)H_0`, because their limiting law is product.
Thus

```
h_(A^-)(S,P)=H_0.                                     (20)
```

Equations (17) and (20) say that the remote coordinates have maximal sparse
sequence entropy, whereas adjoining one correlated central coordinate per
block dilutes the rate by `I_*/r`.  The two sequences have different
normalizations, so (20) does not contradict monotonicity of finite joins.

The construction respects all quantifiers.  Each shape is fixed before its
translation is chosen; ordinary mixing is used only for two fixed finite
partitions at that stage.  The translations and mixing thresholds may grow
arbitrarily fast, and no conclusion is asserted along the original
untranslated shapes.

## 5. The untranslated union: a sharp logarithmic bound

Twofold mixing does give a lower bound on the entropy of a sufficiently
thinned union of original remote rows, but only of logarithmic order.

Let `s=|supp(nu)|>=2` and choose a real orthonormal basis
`e_1,...,e_(s-1)` of `L^2_0(nu)`.  The complete-basis identity is

```
sum_(ell=1)^(s-1) e_ell(a)^2=1/nu(a)-1.               (21)
```

Set

```
kappa=min_(a in supp(nu))(1/nu(a)-1)>0.               (22)
```

By recursively thinning the bad rows, all covariances between basis
functions at distinct selected sites can be made summably small.  More
explicitly, number the retained rows and require, for sites in rows `i,j`
and all basis indices,

```
|E[e_alpha(Y_u)e_beta(Y_v)]|
    <=2^(-i-j-C),                                     (23)
```

with `C` chosen so that every off-diagonal absolute row sum is at most
`1/2`.  This is possible: at step `j` there are only finitely many old
sites, ordinary mixing controls them once the new row starts sufficiently
far out, and the internal gaps of the new row tend to infinity as well.

Enumerate all retained remote sites as `a_1,a_2,...`.  For the first `N`
sites, let `G_N` be the Gram matrix of the `N(s-1)` functions

```
e_ell(Y_(a_i)).                                       (24)
```

The Schur row-sum bound from (23) gives

```
(1/2)I <=G_N <=(3/2)I.                                (25)
```

Let `w=(w_1,...,w_N)` be an atom of the selected `N`-name with probability
`P_N(w)>0`, and let `v(w)` be the vector of all values `e_ell(w_i)`.  The
orthogonal projection formula, applied to the unit vector
`1_{Y_A=w}/sqrt(P_N(w))`, gives

```
P_N(w) v(w)^T G_N^(-1)v(w)<=1.                        (26)
```

By (21), (22), and (25),

```
||v(w)||^2>=kappa N,
P_N(w)<=3/(2 kappa N).                                (27)
```

Shannon entropy dominates min-entropy, so

```
H(Y_(a_1),...,Y_(a_N))
   >=log(2 kappa N/3)                                 (28)
```

whenever the logarithm is positive.

The normalization in (5) turns (28) into zero.  It is not a positive lower
bound for Kushnirenko sequence entropy.  The logarithmic order cannot be
improved using only pairwise independence and fixed marginals: the LFSR and
polynomial-share models in Section 8 have linearly many pairwise-independent
coordinates carried by only logarithmically many seed bits.

The common-secret estimate (11) does not change this conclusion.  It adds
only the fixed information `I(Q;X_1,...,X_J)<=H(Q)` to the union and can be
saturated by rows that all reveal the same secret.

## 6. Entropy growth on intervals and density

Let

```
E_P(L)=H(join_(n=0)^(L-1) S^(-n)P).                   (29)
```

This Shannon name-growth function is the common input to several versions
of slow entropy.  If `A={a_i}` is any selected sequence, then

```
E_P(a_N+1)>=H(join_(i=1)^N S^(-a_i)P).                (30)
```

For the untranslated sequence in Section 5 this gives only

```
E_P(a_N+1)>=log(2 kappa N/3).                         (31)
```

For the translated-block sequence in Section 4, if `L_J` is the right
endpoint after `J` blocks, then

```
E_P(L_J+1)>=J H(lambda)-o(J).                         (32)
```

Neither estimate gives a bound in terms of `L` alone, because ordinary
mixing gives no upper bound on `a_N` or `L_J` as a function of `N` or `J`.
Thus no prescribed polynomial, logarithmic, or other slow-entropy scale is
forced.

There is an exact density test.  If `A={a_N}` has positive lower density
`d_*>0` and `h_A(S,P)=c>0`, then

```
h_KS(S,P)>=d_* c.                                     (33)
```

Indeed, along a subsequence attaining the limsup in (5), divide (30) by
`a_N`; positive lower density gives `liminf N/a_N>=d_*`, and the ordinary
block-entropy quotient converges to `h_KS(S,P)` by subadditivity.

Therefore an entropy route to positive KS entropy would have to prove
positive lower density for an independence sequence or an equivalent
linear bound on the recursive mixing thresholds.  The construction in
Lemma 3.1 supplies neither.

## 7. Why translations do not create the missing additive closure

Stationarity translates (4) to every base time `t`:

```
E[(S^t q) p(Y_(t+n_1^m),...,Y_(t+n_(r-1)^m))] ->a.   (34)
```

Sparse base times can be chosen so that finite quantizations of `S^t q`
are almost independent; this is another application of Lemma 3.1.  It
explains the linear entropy in the number of translated blocks.  It says
nothing about consecutive base times.  In a zero-KS-entropy system,

```
(1/L)H(Q,SQ,...,S^(L-1)Q)->0                         (35)
```

for every fixed finite quantization `Q`, even when the system is mixing.

For one fixed shape `F_m`, the block process

```
B_t=(Y_(t+u))_(u in F_m)                              (36)
```

is a finite factor of the original process and is mixing.  Its one-block
entropy can be close to `H(lambda)`, while its entropy rate is still at most
the KS entropy of the original system.  Hence repeating a local bad law at
every translate does not make the translated constraints information-wise
independent.

Overlapping two translated shapes can align one site, but the remaining
union contains up to `2r-1` sites and generally raises the correlation order.
Minimality of `r` evaluates proper subconfigurations, not this larger union.
No Shannon inequality turns one aligned overlap into a fixed pair defect;
the finite interpolation models below have all translated constraints and
make them maximally redundant.

The exact missing additive statement would be one of the following:

1. a positive-lower-density family of translated bad blocks with a uniform
   conditional-information increment;
2. a bounded-complexity rule generating enough translated secrets at
   consecutive times;
3. an overlap identity that converts two translated pure kernels into two
   fixed cylinder observables.

Without a proof, each is at least theorem-strength.  Ordinary twofold mixing
only makes the good lag set cofinite after the two finite partitions have
been fixed; the growing past join in (13) prevents a uniform additive
closure.

## 8. Finite adversarial models

### 8.1 LFSR and Singer-cycle names

Let `gamma` be primitive in `GF(2^d)` and let `V` be uniform on the whole
field.  Put

```
X_t=(-1)^(Tr(gamma^t V)).                             (37)
```

Distinct nonzero linear functionals of `V` are independent fair signs, so
all distinct coordinate pairs are exactly independent.  The entire process
is determined by the `d` seed bits of `V`.  Among `N=2^d-1` distinct
nonzero coordinates,

```
H(X_0,...,X_(N-1))=d log 2=log(N+1).                 (38)
```

If `1+gamma^a+gamma^b=0`, then for every translate `t` and every Frobenius
iterate `k`,

```
X_t X_(t+2^k a) X_(t+2^k b)=1.                       (39)
```

Thus exact pair independence, translation of every constraint, and many
algebraically related shapes coexist with logarithmic total entropy.

There is also an ergodic finite-cycle version.  Let `J` be uniform modulo
`N=2^d-1` and put

```
Y_t=(-1)^(Tr(gamma^(J+t))).                           (40)
```

The shift `J->J+1` is one cyclic orbit.  The standard Singer/m-sequence
counts give

```
E Y_t=-1/N,
E[Y_tY_(t+k)]=-1/N       for k not congruent 0 mod N, (41)
```

while the whole name has entropy `log N` and the translated triple
relations (39) remain exact.  This model is periodic and not mixing; it is
a sharp finite test for any entropy or additive-closure lemma that has not
yet used all-lag mixing.

### 8.2 Polynomial shares

Fix `k=r-1` and a prime `q>k`.  Choose a polynomial

```
P(t)=C_0+C_1 t+...+C_(k-1)t^(k-1)                    (42)
```

with independent uniform coefficients in `GF(q)`, and use the shares
`P(t)`, `t in GF(q)`.  Vandermonde invertibility says that any `k` distinct
shares are independent uniform variables.  Any `k+1` shares satisfy one
deterministic interpolation relation.  In particular, with central secret
`Q=P(0)` and `k` distinct nonzero remote shares, every proper subtuple of
the resulting `r` variables is product, while the full tuple is nonproduct
and the remotes determine `Q`.

All `q` shares together have only

```
H((P(t))_(t in GF(q)))=k log q.                       (43)
```

Translation `t->t+1` is an invertible triangular change of the coefficient
vector, so the uniform law is stationary and every interpolation relation
has all its translates.  The resulting `Z`-system is finite periodic, not
mixing.  It shows concretely why repeated row information in (11) may be
fully redundant and why translation-invariance of a local relation supplies
no positive entropy density.

## 9. Exact imported sequence-entropy and rank-one theorems

Only the following named results are used as tests; the main estimates above
were proved directly.

1. **Kushnirenko's theorem.**  For an invertible probability-preserving
   transformation, discrete spectrum is equivalent to
   `h_Gamma(T)=0` for every infinite `Gamma subset N`, where
   `h_Gamma(T)=sup_P h_Gamma(T,P)`.  This is Theorem 0.1 as quoted, with the
   definition, in Qing Zhang,
   [Sequence Entropy and Mild Mixing](https://doi.org/10.4153/CJM-1992-014-5),
   citing A. G. Kushnirenko, *On metric invariants of entropy type*, Russian
   Math. Surveys 22(5) (1967), 53--62.  A nontrivial mixing system is
   therefore already non-null, independently of any bad higher-order
   shape.

2. **Zhang's weak-mixing characterization.**  For an invertible
   probability-preserving transformation `T`, weak mixing is equivalent to:
   for every subset `Gamma subset N` of positive density there is
   `Gamma_1 subset Gamma` such that
   `h_(Gamma_1)(T,P)=H(P)` for every finite measurable partition `P`.
   This is Theorem 0.2 of the same paper.  It is stronger than the
   partition-dependent recursion in Lemma 3.1, but it gives no positive
   density for `Gamma_1`.

3. **Mixing rank one.**  Ryzhikov proves that a mixing rank-one
   probability transformation is mixing of every finite order (and has
   minimal self-joinings of every order); see the stated result in
   [Mixing, rank, and minimal self-joining of actions with an invariant
   measure](https://www.mathnet.ru/eng/sm1042), Russian Acad. Sci. Sb. Math.
   75 (1993), 405--427.  Rank-one probability transformations have zero KS
   entropy.  Concrete mixing examples include Adams staircase
   transformations under `r_j->infinity` and `r_j^2/h_j->0`; this precise
   sufficient condition is recorded in the introduction of Creutz--Silva,
   [Mixing on a class of rank one
   transformations](https://arxiv.org/abs/math/0109159).

The last two items give the decisive test.  A mixing rank-one zero-entropy
system is, by Zhang, maximally sequence-entropic for every finite partition
along a suitable sparse sequence, and, by Ryzhikov, is nevertheless mixing
of all orders for a separate tower-geometric reason.  Positive or even
maximal sparse sequence entropy is therefore neither a surrogate for
positive KS entropy nor the mechanism behind known multiple-mixing proofs.

## 10. Outcome and reopening condition

The strongest surviving statements are:

1. the full bad block has exact information defect
   `I_*=rH_0-H(lambda)>=delta^2/2`;
2. translated full bad blocks have exact coordinate sequence entropy
   `H_0-I_*/r`, while their translated remote parts have maximal sequence
   entropy `H_0`;
3. a fixed finite quantization of the R-028 tail predictor has uniformly
   positive mutual information with every late bad remote row, but those
   informations can be completely redundant;
4. after thinning the original untranslated remote union, twofold mixing
   forces the sharp lower bound `H_N>=log N-O(1)`;
5. interval-name entropy grows linearly only in the number of recursively
   selected sparse blocks, with no control on their ambient span.

This route reaches KS entropy only if the translated block set is proved to
have positive lower density, by (33).  It reaches a fixed pair spike only if
overlapping translations are proved to localize the common information in
two fixed cylinder observables.  Neither follows from the current
hypotheses.  Reopen the route only with a new estimate that controls the
density of the recursive independence selection, or with a proved
translation-overlap inequality that is not saturated by the LFSR/Singer and
polynomial-share models and that genuinely uses mixing at all integer lags.

