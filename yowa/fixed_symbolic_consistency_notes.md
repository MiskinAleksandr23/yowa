# Fixed finite symbolic code: conditional kernels and local-to-global tests

This round stays in one fixed finite-alphabet stationary process.  No
ultrapower language and no stage-dependent coding partition is used.  The
main exact gain over the moving-partition model of R-017 is a common finite
conditional kernel and a common fixed future-tail predictor.  The cost is
that every finite-window realization of that predictor must have growing,
uncontrolled complexity.

## 1. One fixed symbolic process and a minimal bad order

Let

```
Y=(Y_n)_(n in Z),       Y_n in a finite alphabet A,     (1)
```

be strictly stationary, and let `S` be its shift.  Mixing means ordinary
pointwise measure-theoretic mixing for every two fixed measurable events;
no probabilistic alpha-mixing coefficient or rate is assumed.

Bundle the finitely many original indicator functions into the one-site
symbol if necessary.  At a least failed order `r>=3`, after permuting the
roles once, translating the earliest time to zero, and passing to a
subsequence, there are fixed centered one-site functions

```
Z=phi_0(Y_0),
X_(i,m)=phi_i(Y_(n_i^m)),       1<=i<=r-1,              (2)
```

bounded by one, such that

```
0<n_1^m<...<n_(r-1)^m,
min_i(n_(i+1)^m-n_i^m), n_1^m -> infinity,             (3)

E[Z product_(i=1)^(r-1) X_(i,m)] -> delta!=0.          (4)
```

All proper subtuples in (2) converge in law to the corresponding product
law.  In particular, the remote tuple

```
X_m=(X_(1,m),...,X_(r-1,m))                            (5)
```

converges to the product of its one-coordinate laws.

The reduction is uniform for the original measurable sets: approximating a
fixed set by the finite coding changes every moving correlation by at most
the sum of the symmetric-difference errors.  It does not make the process
Markov, K, positive entropy, or uniformly mixing over growing blocks.

## 2. A common finite conditional kernel

Let `G_m=sigma(X_m)` and define the optimal predictor

```
p_m(X_m)=E[Z|G_m].                                      (6)
```

The joint laws of `(Z,X_m)` lie in a finite-dimensional probability
simplex.  Pass to a subsequence on which they converge to a law `lambda`.
Let `pi` be the product limiting law of `X_m`, and on its support put

```
p(x)=E_lambda[Z|X=x].                                   (7)
```

Since every positive atom of `pi` has a fixed positive mass, convergence of
the finitely many joint probabilities gives

```
||p_m(X_m)-p(X_m)||_2 ->0.                              (8)
```

More quantitatively, if the joint-law total-variation error is `eta`, and
the least positive atom of `pi` is `pi_*`, then for all sufficiently small
`eta`, every conditional coefficient differs by
`O(eta/pi_*)`.  This gives no rate because ordinary mixing supplies no rate
for the joint-law convergence in the first place.

The predictor is nonzero.  By (4) and conditional expectation,

```
||p_m(X_m)||_2 >= |E[Z product_i X_(i,m)]|,
||p||_(L^2(pi)) >= |delta|.                             (9)
```

It is also a pure top-order interaction.  For every proper subset
`J subsetneq {1,...,r-1}`, minimality gives

```
E_lambda[Z|X_J]=0,
E_pi[p(X)|X_J]=0.                                      (10)
```

Thus `p` belongs to the top Hoeffding tensor component

```
tensor_(i=1)^(r-1) L^2_0(pi_i).                         (11)
```

For `r=3`, the finite matrix `p(x,y)` has every weighted row and column sum
zero and admits a finite singular-value expansion

```
p(x,y)=sum_(s=1)^D sigma_s u_s(x)v_s(y),
D<=min(|supp pi_1|-1,|supp pi_2|-1).                    (12)
```

Consequently one tensor term already carries a fixed fraction of the
defect.  This finite-rank observation is exact but is only another way to
choose fixed one-site witnesses; it does not turn the two remote sites into
one site.

The important fixed-code conclusion is that the **same rule** `p` is used
on infinitely many shapes:

```
E[Z p(X_m)] -> ||p||_(L^2(pi))^2>0.                    (13)
```

By stationarity the translated rule at every base time `t` has the same
correlation.  R-017 has the same finite kernel at each stage, but there the
coordinate partition itself changes with the stage; (7)--(13) concern one
fixed coordinate process.

There are two logically different layers here.  Equations (7)--(13) by
themselves are the finite-simplex encoding of a cluster joining at a least
failed order: compactness chooses one kernel and (10) records its product
proper marginals.  They are not a local-to-global theorem.  The genuinely
additional fixed-coordinate input begins at (14): because every remote
tuple algebra lies in the decreasing future algebra of the **same**
process, all of those finite kernels are projections of one standard tail
variable.  The replicated-row and finite-block consequences below concern
that one variable and do not follow for an unrelated sequence of moving
partitions.  They remain consequences of a putative defect, not yet a
contradiction to mixing.

## 3. Martingale stabilization gives one common tail predictor

Put

```
F_N=sigma(Y_n:n>=N),
T_+=intersection_(N>=1) F_N,
q_N=E[Z|F_N],       q=E[Z|T_+].                         (14)
```

The reverse-martingale theorem gives `q_N->q` in `L^2`.  Since
`G_m subset F_(n_1^m)`, the tower property gives

```
p_m(X_m)=E[q_(n_1^m)|G_m].                              (15)
```

Therefore

```
||p_m(X_m)-E[q|G_m]||_2
 <=||q_(n_1^m)-q||_2 ->0.                              (16)
```

Combining (8), (13), and (16),

```
||q||_2>=||p||_2>=|delta|,
E[q p(X_m)] ->||p||_2^2.                               (17)
```

This is the strongest common-predictor consequence peculiar to the fixed
code: one fixed nonzero tail variable `q` is detected, by one fixed finite
kernel `p`, at every selected separated shape.

If the coordinate partition is generating and the entropy rate is zero,
then

```
H(Y_0|sigma(Y_n:n>=1))=0.                               (18)
```

Applying the same identity after every shift shows that `Y_0`, and hence
every one-site function `Z`, is measurable with respect to every `F_N`.
Thus in a zero-entropy generating coding `q=Z`.  Mixing zero-entropy
systems therefore show that a fixed symbol may be completely recoverable
from every arbitrarily remote infinite future without violating twofold
mixing.

## 4. Replicated rows and quantitative martingale redundancy

Thin the bad shapes so that all their remote sites are mutually separated
between distinct rows.  This is possible recursively because every remote
time tends to infinity.  Write `G_j` for the remote-tuple algebra in row
`j`, and put

```
H_J=G_1 join ... join G_J,
M_J=E[q|H_J],       M_0=E q=0.                          (19)
```

The martingale differences are orthogonal, so for every `J`,

```
sum_(j=1)^J ||M_j-M_(j-1)||_2^2
   =||M_J||_2^2 <=||q||_2^2.                           (20)
```

In particular at most `||q||_2^2/epsilon^2` rows can add `L^2` prediction
energy greater than `epsilon^2`.

Let `g_j=E[q|G_j]`.  Since `G_j subset H_j`,

```
g_j-E[M_(j-1)|G_j]
   =E[M_j-M_(j-1)|G_j],

||g_j-E[M_(j-1)|G_j]||_2
   <=||M_j-M_(j-1)||_2 ->0.                            (21)
```

Thus late row predictors are asymptotically redundant with the accumulated
old predictor.  This is a genuine compatibility statement, not merely
compactness of one triple law.

The information version is equally exact.  For the finite central symbol,

```
sum_(j=1)^J I(Y_0;G_j|H_(j-1))
   =I(Y_0;H_J)<=H(Y_0).                                 (22)
```

Even if every individual row has a fixed positive mutual information with
`Y_0`, its new conditional information tends to zero along most rows.
This is redundancy, not a contradiction.  In the secret-sharing array
`(A_j,B_j)` with `B_j=Q xor A_j`, every row reveals the same secret `Q`,
all individual shares are pairwise independent, `M_1=Q`, and every later
martingale increment is zero.  Hence (20)--(22) cannot round a tuple
predictor to a one-coordinate predictor.

## 5. Finite remote reconstructions and necessary complexity growth

The fixed tail variable has finite-window representatives arbitrarily far
out, but their lengths and rules must grow.

### Lemma 5.1 (disjoint finite-block reconstructions)

Given any positive `epsilon_j->0`, there are disjoint intervals

```
[N_j,L_j],       L_j+j<N_(j+1),                         (23)
```

and functions `C_j` measurable with respect to
`Y_(N_j),...,Y_(L_j)` such that

```
||C_j-q||_2<=epsilon_j.                                 (24)
```

**Proof.**  Choose `N_j>L_(j-1)+j`.  Since `q in F_(N_j)` and the increasing
union of the finite block algebras
`sigma(Y_(N_j),...,Y_L)` generates `F_(N_j)`, the ordinary martingale
convergence theorem supplies a finite `L_j` and the conditional expectation
`C_j` satisfying (24).  QED.

Consequently

```
||C_j-C_k||_2<=epsilon_j+epsilon_k,
E[C_j C_k] ->||q||_2^2.                                (25)
```

Thus physically distant finite coordinate blocks may encode nearly the
same fixed variable.  This is fully compatible with mixing because both
the block length and the decoding rule move.

### Lemma 5.2 (no bounded-window reconstruction)

For fixed `L`, let

```
B_(N,L)=sigma(Y_N,...,Y_(N+L-1)).                       (26)
```

If `q` is centered, then

```
||E[q|B_(N,L)]||_2 ->0       as N->infinity.            (27)
```

**Proof.**  The algebra in (26) has finitely many atoms
`{Y_N^(N+L-1)=w}`, each a translate by `N` of one fixed cylinder.  Mixing
gives

```
E[q 1_{Y_N^(N+L-1)=w}] -> E q P(Y_0^(L-1)=w)=0.        (28)
```

Here mixing extends from indicators to the bounded fixed function `q` by
simple-function approximation.  On atoms of positive probability,

```
||E[q|B_(N,L)]||_2^2
 =sum_w |E[q1_{Y_N^(N+L-1)=w}]|^2/P(Y_0^(L-1)=w),      (29)
```

and the finite sum tends to zero.  QED.

Because conditional expectation is the best `L^2` approximation, (27)
implies

```
inf_(C measurable on B_(N,L)) ||q-C||_2 ->||q||_2.     (30)
```

For every accuracy strictly better than `||q||_2`, the minimum required
remote window length therefore tends to infinity with its starting point.
No rate comparing that length to a bad gap follows from ordinary mixing.

Lemmas 5.1--5.2 exactly locate the fixed-coordinate advantage and its
limit.  R-017 changes the one-site partition with `m`; here a single fixed
tail variable is reconstructed from the one coordinate process, but only
by a sequence of increasingly complex moving blocks.

## 6. Metric entropy and VC tests of the orbit-intersection class

A finite alphabet does not make the relevant orbit class precompact.  In a
fair binary Bernoulli shift let

```
A_n={Y_n=1},       C_n=A_0 intersection A_n.            (31)
```

For distinct nonzero `m,n`,

```
mu(A_m triangle A_n)=1/2,
mu(C_m triangle C_n)=1/4.                               (32)
```

Thus both the translate class and the anchored twofold-intersection class
contain an infinite fixed-radius packing in the probability-algebra metric.
They have no finite epsilon-net at the relevant scale.

Their combinatorial VC dimension is also infinite.  Given `d`, choose
`2^d` distinct coordinate indices `k_E`, one for each
`E subset {1,...,d}`.  Construct sample paths `omega^(1),...,omega^(d)`
with

```
omega^(i)_0=1,
omega^(i)_(k_E)=1 iff i in E.                           (33)
```

Then `{C_(k_E)}` shatters these `d` points.  All the points lie in the full
support of the Bernoulli measure.  Therefore no VC or uniform
Glivenko--Cantelli bound can be inferred merely from “one fixed binary
coordinate partition.”

The same failure appears for predictor functions.  If `p` is a nonzero
centered tensor on a Bernoulli alphabet, applying it to mutually disjoint
coordinate tuples gives mutually orthogonal `L^2` functions and hence an
infinite metric packing.

There is a valid finite-scale estimate.  For a block length `L`, the block
algebra has at most `Q=|A|^L` atoms.  If every atom-pair mixing error is at
most `eta`, the total-variation error of the two block names is bounded by

```
(1/2)Q^2 eta.                                           (34)
```

To obtain total variation at most `epsilon` from atomwise bounds therefore
requires `eta<=2 epsilon |A|^(-2L)`.  Pointwise mixing supplies such a
threshold after `L` and `epsilon` are fixed; it supplies no threshold
uniform in the growing lengths from Lemma 5.1.

## 7. Return words and an exact diagonal selection

Return-word theorems do not replace deterministic mixing.  In an iid binary
process, let `R_L` be the first positive location at which the random word

```
(Y_0,...,Y_(L-1))                                      (35)
```

appears again.  Then `R_L` is large, but by its definition the two sampled
blocks are identical.  The location has selected its own word.  Hence
ordinary mixing at deterministic lags cannot be applied at `R_L`.

The Ornstein--Weiss recurrence theorem states that for a stationary
ergodic finite-alphabet process the first return time of an `L`-word obeys

```
(1/L) log R_L -> h(Y)       almost surely              (36)
```

(with the matching logarithm base); see the formulation summarized in
<https://arxiv.org/abs/math/0601437>.  At zero entropy this gives
subexponential random returns, not a deterministic occurrence at one of
the prescribed bad shapes.  Conditioning on a rare return word may also
divide approximation errors by its vanishing cylinder probability.

The following diagonal selection is legitimate and is the strongest
local-to-global arrangement obtained here.

### Lemma 7.1 (alternating bad rows and common-tail blocks)

There are a subsequence of bad shapes and finite intervals
`[N_j,L_j]` such that, in order on the positive line,

```
bad row j < [N_j,L_j] < bad row j+1,                   (37)
```

all successive pieces are separated by gaps tending to infinity, and for
some block functions `C_j`,

```
||C_j-q||_2 ->0,
E[p(X_(m_j)) C_j] ->||p||_2^2,
E[C_j C_k] ->||q||_2^2       as min(j,k)->infinity.    (38)
```

**Proof.**  After choosing row `j`, choose `N_j` at least `j` beyond its largest time and
use Lemma 5.1 to obtain `L_j,C_j`.  Since every coordinate of the original
bad rows tends to infinity, choose the next row beyond `L_j+j`.  Equations
(17) and (24) give (38).  QED.

Here is the full separation ledger.  In the recursive choice require also

```
n_1^(m_j)>=j,
min_i(n_(i+1)^(m_j)-n_i^(m_j))>=j,
N_j-n_(r-1)^(m_j)>=j,
n_1^(m_(j+1))-L_j>=j.                                  (37a)
```

The first two requirements are available from the original pairwise
separation, and the last two from `q in F_N` and
`n_1^m->infinity`.  Hence within bad row `j`, including its central site
zero, every pair distance is at least `j`.  The gap from that row to its
following block is at least `j`, and the gap from the block to the next row
is at least `j`.  Every pair of nonadjacent pieces is even farther apart by
their linear order.  Thus for two rows, two blocks, or one row and one block
whose smaller index tends to infinity, the distance between their complete
coordinate supports tends to infinity.  Coordinates *inside* a
reconstruction block need not separate; the whole block is one moving
observable.  This last point is exactly why (38) cannot be inserted into
twofold mixing: neither the block length/rule nor the remote-tuple
observable is fixed.

This arrangement distinguishes a fixed coordinate from unrelated moving
stage partitions: all rows and all reconstruction blocks carry one common
standard variable `q`.  It still does not give fixed observables at a
moving lag.  Both `p(X_(m_j))` and `C_j` use changing coordinate sets, and
the decoder defining `C_j` may have increasing complexity.  Applying
mixing to the pair in (38) would be exactly the forbidden uniform
moving-block step.

## 8. Adversarial models

### 8.1 LFSR and noisy Frobenius shapes

For uniform `V in GF(2^d)` and a primitive `gamma`, put

```
X_t=(-1)^(Tr(gamma^t V)).                               (39)
```

Choose `a,b` with `1+gamma^a+gamma^b=0`.  Frobenius gives

```
X_0 X_(2^k a) X_(2^k b)=1                              (40)
```

at every available scale.  Distinct coordinates are pairwise independent,
while the fixed kernel is exactly `p(x,y)=xy` and predicts `X_0` at all
these shapes.  With an independent common sign `E` of mean `rho` and
`Y_t=EX_t`, the conditional kernel is `p(x,y)=rho xy`; every distinct
coordinate pair remains independent.

The future tail of this finite zero-entropy model contains the central
symbol, all martingale rows are completely redundant, and return words are
abundant.  Increasing `d` supplies arbitrarily many algebraically distinct
finite scales; after suitable choices and thinning, many of their integer
representatives can be placed far apart.  The model is periodic/nonmixing and is used
only to falsify finite-kernel, martingale, VC, or return-word lemmas that do
not exploit ordinary mixing at all lags.

### 8.2 Toeplitz/periodic and zero-entropy mixing tests

A periodic or Toeplitz finite skeleton can make one local rule recur at
many scales with extremely low word complexity.  This alone says nothing
about twofold mixing.  More precisely, if label agreement left by a
surviving periodic skeleton has nonzero centered covariance at one fixed
period after all other pieces are included, that period is already a
two-point correlation spike.  Accordingly these skeletons test finite
local-consistency claims only; a valid construction must separately prove
all-lag twofold mixing after the later modifications.

At the opposite test point, mixing zero-entropy automorphisms exist and
admit finite generating codings.  In such a coding (18) holds and every
one-site symbol has the disjoint remote finite-block reconstructions of
Lemma 5.1.  These systems do not supply bad higher correlations in the
known examples, but they prove that common tail prediction, martingale
stabilization, sublinear name complexity, and remote return-word
reconstruction are individually compatible with genuine twofold mixing.

### 8.3 Moving Markov partitions from R-017

At stage `m`, the R-017 Markov code has one-site signs `F_m` and a noisy-XOR
kernel of the form

```
E[F_m | U^(a_m)F_m,U^(b_m)F_m]
       =rho (U^(a_m)F_m)(U^(b_m)F_m)                   (41)
```

on every fixed standard window, while all fixed affine pairs are product.
After transporting every stage to one fixed Bernoulli automorphism, the
events `F_m` move.  Hence there is no one fixed coordinate process, no one
fixed central variable `Z`, and no common tail variable `q` to which
(14)--(24) apply.

The fixed-code route has therefore found a real distinction: equations
(17), (20)--(25), and (38) all fail to be statements about one common
standard variable in the R-017 model.  The zero-entropy mixing test shows
why that distinction is not yet a vanishing theorem.

### 8.4 Superlacunary shapes

Superlacunarity permits the recursive spatial arrangement (37) and removes
all accidental bounded cross-differences.  It does not bound the length
needed to reconstruct `q` after the current row, and it does not make the
orbit-intersection class precompact.  LFSR Frobenius shapes show at every
finite level that one fixed pure kernel can persist across many widely
different scales.  Thus any claimed benefit from superlacunarity must give
an explicit inequality comparing the current gaps with current decoder
lengths or mixing thresholds; no such comparison follows from (ordinary)
mixing.

## 9. Exact outcome and reopening condition

The strongest rigorous fixed-symbolic conclusions are:

1. one finite pure-interaction kernel `p` works on infinitely many bad
   shapes, (7)--(13);
2. all those kernels are projections of one fixed nonzero future-tail
   variable `q`, (14)--(17);
3. replicated rows become quantitatively redundant, (20)--(22);
4. `q` has mutually separated finite-block reconstructions, but every
   successful reconstruction requires growing window complexity,
   (23)--(30);
5. bad rows and common-tail reconstructions can be alternated with all
   gaps tending to infinity, (37)--(38).

None supplies a fixed remote two-point correlation.  Metric compactness and
finite VC dimension are false even for one Bernoulli coordinate.  Return
times are sample-dependent.  Martingale stabilization measures redundancy
and is saturated by secret sharing.  Fixed-length cylinder mixing cannot be
made uniform over the growing decoders without a quantitative estimate
absent from the hypotheses.

The first unresolved assertion is a local-to-global theorem saying that in
one fixed mixing finite-alphabet process, a common nonzero tail variable
cannot be detected by the same pure finite kernel on infinitely many
deterministic pairwise-separated shapes without creating a fixed-cylinder
pair spike.  Stated without a new complexity or overlap estimate, this is
the least-failed-order multiple-mixing problem itself.

Reopen this route only with a proved bound connecting at least two of:

```
bad-shape gaps,
minimum far-future reconstruction length of q,
finite-block mixing thresholds,
overlap/return complexity of the fixed coordinate language.              (42)
```

Such a bound must be uniform along the original prescribed shapes and must
survive superlacunary thinning.  A bound for one fixed block length, one
return word, a density-one family of lags, or a stage-dependent partition
does not suffice.
