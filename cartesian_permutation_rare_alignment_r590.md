# R-590: Cartesian copy alignment, permutation centralizers, and rare scaling

**Status:** completed/registered no-go with a sharp nonattenuating boundary
(2026-07-15 UTC).

## 0. Verdict

Let `r=s+1>=3`, and project a least-order nonproduct off-diagonal cluster
onto fair signs whose one-particle law is

```text
eta_rho(x_0,...,x_(r-1))
 =2^(-r)(1+rho product_i x_i),       0<|rho|<=1.       (0.1)
```

The range `0<|rho|<1` is noisy parity; `|rho|=1` is hard XOR.  Take `N`
iid particles.  For arbitrary role functions on the labelled particles,
the exact rectangle formula is

```text
E product_i F_i(X_i)
 =sum_(A subset [N]) rho^|A| product_i hat(F_i)(A).   (0.2)
```

This formula settles the centralizer question.

* A fixed role-dependent copy permutation merely reindexes the Fourier
  sets in (0.2).  It commutes with `T^(tensor N)` and is absorbed into a
  fixed observable, so literal one-`Z` graph provenance is preserved.
* If the role permutations are averaged independently, only Fourier-level
  sums survive.  With `M_(N,k)=binom(N,k)` and
  `S_(i,k)=sum_(|A|=k)hat(F_i)(A)`, the exact answer is

  ```text
  sum_(k=0)^N rho^k M_(N,k)^(1-r) product_i S_(i,k). (0.3)
  ```
* Boundedness alone does **not** attenuate the aligned mass.  For the fixed
  dictator tuple `F_i(x)=x_1`, common labels give correlation `rho`; every
  non-common fixed label assignment gives the exact product law; and
  independent uniform rematching gives `rho N^(1-r)`.  Hence the
  common-versus-rematched gap tends to `rho` with all observables bounded
  by one.

There is also a sharp complementary no-go.  If every `F_i` is bounded by
one and permutation-invariant, then its discrepancy from the product law
obeys

```text
|D_N(F_0,...,F_(r-1))|
 <=max_(1<=k<=N) |rho|^k M_(N,k)^(1-r/2).            (0.4)
```

Consequently

```text
0<|rho|<1:  |D_N|<=max(N^(1-r/2),|rho|^N)->0;        (0.5)

|rho|=1:    D_N=rho^N product_i hat(F_i)([N])
                 +O(N^(1-r/2)).                     (0.6)
```

Thus every bounded symmetric soft statistic attenuates.  At the hard
boundary only full particle parity can survive, and that is the tensor
power of the deterministic one-particle XOR already present at `N=1`.
This theorem is uniform over **all** bounded symmetric functions, not just
factorial polynomials or exponentials.

The requested scalings all fall on the attenuating side:

| statistic | exact full discrepancy | conclusion |
|---|---:|---|
| normalized sums | `rho N^(1-r/2)` | independent Gaussian limit, even for hard XOR |
| bounded Gaussian characters | equations (5.4)--(5.5) below | `O(N^(1-r/2))` at fixed frequencies |
| raw degree-`k` U-statistic | `rho^k M_(N,k)^(1-r)` | bounded, but loses catalogue mass |
| `L2`-normalized U-statistic | `rho^k M_(N,k)^(1-r/2)` | has `L-infinity` as large as `sqrt(M_(N,k))` |
| majority, `N=2m+1` | equation (5.10) below | tends to zero for noisy parity and hard XOR |
| rare union, success rate `q` | equation (5.17) below | `O(Nq^r)`; at `q=lambda/N`, `O(N^(1-r))` |
| centered rare counts | equation (5.15) below | `rho lambda^(r/2)N^(1-r)(1+o(1))` at Poisson scale |

In the countable Cartesian power there is an even more general fixed-tuple
statement.  Common copy permutations leave the cluster correlation
unchanged, whereas independent permutation averages over the first `N`
copies send every fixed bounded tuple to the product of its means.  This
is the mean ergodic theorem for finite copy permutations plus the
Hewitt--Savage zero-one law.  It licenses the limiting comparison but does
not create an order descent: both sides are still `r`-role correlations.

The obstruction is therefore exact.  A common copy can retain a bounded
top response without attenuation, but only by keeping the original
`r`-fold defect in a labelled particle.  Forgetting labels by a symmetric
or diffuse bounded statistic loses the diagonal catalogue mass; rare
Poissonization loses it as `Nq^r`; and the hard exception is merely full
parity.  No lower-order nonmixing coefficient and no unrestricted Rokhlin
descent are obtained.

---

## 1. Pure-top input and one-generator provenance

Write a separated off-diagonal row as

```text
lambda_m=(Id,T^(n_1(m)),...,T^(n_(r-1)(m)))_*mu
          ->lambda.                                  (1.1)
```

At a least nonmixing order, every proper role marginal of `lambda` is the
corresponding product measure.  The usual homogeneous sign extension lets
one select fair signs `f_i` with

```text
E_lambda product_(i in J)f_i
 ={1,   J=empty,
   rho, J=[r],
   0,   otherwise}.                                 (1.2)
```

Walsh inversion gives (0.1).  The auxiliary sign extension remains one
probability automorphism; it is only a convenient exact model of the
selected pure-top coefficient.

Let

```text
S=T^(tensor N) on (X^N,mu^N).                        (1.3)
```

For the same integer row as (1.1), the graph joinings of `S` converge to
`lambda^(tensor N)`.  This is immediate on finite tensors and extends to
all bounded tests by marginal-preserving approximation.  For the
countable product `S=T^(tensor N)` with `N=mathbb N`, the same argument on
cylinders gives the cluster

```text
Lambda=lambda^(tensor mathbb N).                     (1.4)
```

If `T` is mixing at every order below `r`, then so is this countable
Cartesian power: prove the assertion first for finite-coordinate cylinder
tests by factorization over copies, and then use marginal-preserving `L2`
approximation.  Thus the functor does not spend the lower-order mixing
hypothesis.

Every coordinate permutation `P_sigma` commutes with `S`.  Hence, for a
**fixed** tuple of role permutations,

```text
product_i (F_i compose P_(sigma_i))
          (S^(n_i(m))z)                              (1.5)
```

is an ordinary multiple correlation of one generator with fixed
observables.  Nothing in the copy reindexing replaces the `Z`-action by an
external joining.

This statement has an essential quantifier: `sigma_i` must be fixed while
`m->infinity`.  If `sigma_i=sigma_i(m)`, then (1.5) contains moving
observables.  Mixing of fixed tuples says nothing about that diagonal
choice.  All two-parameter limits below use the lawful order

```text
fix N and the permutations; take m->infinity; then take N->infinity.
                                                               (1.6)
```

## 2. Exact labelled rectangle calculus

For `A subset [N]`, put

```text
chi_A(x)=product_(a in A)x_a,
hat(F)(A)=2^(-N)sum_x F(x)chi_A(x).                  (2.1)
```

### Theorem 2.1 (pure-top tensor formula)

Under `eta_rho^(tensor N)`, arbitrary functions
`F_i:{-1,1}^N->C` satisfy (0.2).  Therefore their rectangle discrepancy
from the product of the role marginals is

```text
D_N(F_0,...,F_(r-1))
 =sum_(empty!=A subset [N])
      rho^|A| product_i hat(F_i)(A).                 (2.2)
```

#### Proof

Relative to the uniform law of all `rN` signs, the tensor density is

```text
product_(a=1)^N (1+rho product_i x_(i,a))
 =sum_(A subset [N]) rho^|A| product_i chi_A(x_i).   (2.3)
```

Integrating each role separately proves (0.2).  The empty-set term is
`product_i E(F_i)`, proving (2.2).  QED.

### 2.2 Fixed and independently rematched permutations

Use the convention

```text
(P_sigma x)_a=x_(sigma(a)).                          (2.4)
```

Then

```text
hat(F compose P_sigma)(A)=hat(F)(sigma^(-1)A),       (2.5)
```

so fixed role permutations give

```text
C_sigma
 =sum_A rho^|A| product_i hat(F_i)(sigma_i^(-1)A).  (2.6)
```

If the `sigma_i` are independent uniform elements of `S_N`, then for a
fixed `k`-set `A`, each `sigma_i^(-1)A` is an independent uniform `k`-set.
Summing over the `M_(N,k)` choices of `A` proves (0.3).  The answer is the
same if role zero is held fixed and only the other `r-1` roles are
permuted: the outer sum over `A` then supplies `S_(0,k)`, while the remote
averages supply the same factor `M_(N,k)^(1-r)`.

Formula (0.3) is the exact diagonal-versus-product catalogue ledger.  A
common subset has catalogue mass `M_(N,k)`, whereas independently chosen
role subsets have mass `M_(N,k)^r`; their coincidence probability is
`M_(N,k)^(1-r)`.  No asymptotic approximation is involved.

## 3. A genuine bounded nonattenuating lemma

### Lemma 3.1 (dictator alignment/product dichotomy)

Let every role observe the first particle,

```text
F_i(x_1,...,x_N)=x_1.                                (3.1)
```

Under common labels,

```text
E product_i F_i=rho.                                 (3.2)
```

After fixed role permutations, let `b_i=sigma_i(1)` be the particle label
seen by role `i`.  If the labels are not all equal, the complete output
law is uniform product.  If they are all equal, it is `eta_rho`.

#### Proof

Group the roles by particle label.  Distinct particles are independent.
If the labels are not all equal, each label class is a proper role subset,
whose marginal is uniform product by (1.2).  The product over label
classes is therefore the uniform law on all roles.  The all-equal case is
one copy of (0.1).  QED.

For independent uniform permutations, the labels `b_i` are iid uniform on
`[N]`.  Thus

```text
P(all labels equal)=N^(1-r),                         (3.3)

Law(rematched outputs)
 =2^(-r)(1+rho N^(1-r)product_i x_i),                (3.4)

E product_i F_i after rematching=rho N^(1-r).        (3.5)
```

If `N>=r`, one may instead choose fixed distinct `b_i` and obtain the
product law exactly.  Equations (3.2)--(3.5) are the requested bounded
nonattenuating common-copy response.  They also show why it is not a
descent: the surviving quantity in (3.2) is exactly the original
`r`-role coefficient stored in particle one.

### Theorem 3.2 (every fixed countable-power tuple is forgotten)

Now work on the countable product.  Let `P_sigma` permute the first `N`
copies and fix the rest, and define the rolewise averaging operator

```text
A_N F=(N!)^(-1)sum_(sigma in S_N) F compose P_sigma. (3.6)
```

For every fixed `F in L2(mu^(tensor mathbb N))`,

```text
A_NF -> integral F dmu^(tensor mathbb N) in L2.      (3.7)
```

Indeed, `A_N` is the orthogonal projection onto the `S_N`-invariant
subspace.  These subspaces decrease to the functions invariant under all
finite copy permutations.  The latter sigma-field is trivial for an iid
sequence by the Hewitt--Savage zero-one law.  The reverse-martingale/mean
ergodic projection limit is therefore the constant mean.

Let `Lambda=lambda^(tensor mathbb N)` and take fixed bounded `F_i`.  Averaging
the role permutations independently gives

```text
E_(sigma_0,...,sigma_(r-1))
 integral product_i(F_i compose P_(sigma_i)) dLambda
 =integral product_i A_NF_i dLambda
 ->product_i integral F_i dmu^(tensor mathbb N).     (3.8)
```

The convergence follows from (3.7), a telescoping product, and the fact
that every role marginal of `Lambda` is `mu^(tensor mathbb N)`.  By
contrast, applying the **same** permutation in every role leaves `Lambda`
invariant and hence leaves the common correlation exactly unchanged.
Holding role zero fixed and independently averaging only the remote roles
also tends to the full product, so no randomness on the anchor is needed.

Theorem 3.2 is stronger than a cylinder calculation: it covers every
single fixed bounded tuple.  It does not license selecting
`sigma_i=sigma_i(m)` during the original graph limit; that would violate
the fixed-observable quantifier in (1.6).

## 4. Sharp bounded symmetric no-go

Assume each `F_i` is invariant under `S_N` and `|F_i|<=1`.  Its Fourier
coefficient is constant on every level:

```text
hat(F_i)(A)=a_(i,k)                    when |A|=k.
```

Set

```text
b_(i,k)=sqrt(M_(N,k))a_(i,k).                        (4.1)
```

Parseval gives

```text
sum_(k=0)^N |b_(i,k)|^2=||F_i||_2^2<=1.             (4.2)
```

Theorem 2.1 gives the exact level expansion

```text
D_N=sum_(k=1)^N rho^k M_(N,k)^(1-r/2)
                    product_i b_(i,k).               (4.3)
```

Generalized Holder and `||b_i||_r<=||b_i||_2<=1` imply

```text
sum_k product_i |b_(i,k)|<=1.                        (4.4)
```

Equations (4.3)--(4.4) prove (0.4).  For `1<=k<N`,
`M_(N,k)>=N`, while `M_(N,N)=1`.  This proves (0.5).  At `|rho|=1`, split
off `k=N` and apply the same estimate to the remaining levels to obtain
(0.6).

The hard boundary in the estimate is sharp within the bounded class.

* An `L2`-normalized degree-one sum attains the analytic scale
  `N^(1-r/2)`, but has supremum `sqrt(N)` and is not a bounded sharpness
  example.  For fixed `0<|rho|<1`, bounded majority has the corresponding
  leading Gaussian scale; only its vanishing, proved in Section 5.3, is
  needed here.
* At hard XOR, `F_i=chi_[N]` has discrepancy `rho^N` exactly.
* At soft parity, the same full parity has discrepancy `rho^N` and hence
  still vanishes.

Clipping, thresholding, taking signs, or mixing degrees cannot evade
(0.4): the result already ranges over every bounded symmetric function.
For observables bounded by constants `B_i`, the right side is simply
multiplied by `product_i B_i` after rescaling.

## 5. Scaling audit

### 5.1 Linear and Gaussian scaling

For role-dependent linear weights,

```text
G_i=sum_(a=1)^N c_(i,a)X_(i,a),
```

the pure-top condition kills every label pattern except a common label:

```text
E product_i G_i=rho sum_(a=1)^N product_i c_(i,a).   (5.1)
```

Independent uniform role permutations give instead

```text
rho N^(1-r) product_i sum_(a=1)^N c_(i,a).           (5.2)
```

Thus concentrated weights reproduce Lemma 3.1, while diffuse weights lose
the common-label mass.  In particular, with

```text
G_i=N^(-1/2)sum_a X_(i,a),
```

one gets

```text
E product_i G_i=rho N^(1-r/2).                       (5.3)
```

Every proper role subfamily is iid, so the covariance matrix of one
particle is the identity.  The multivariate CLT therefore sends the
`G_i` to independent standard Gaussians, even when `|rho|=1` and every
particle obeys a deterministic XOR.

There is no uniform-integrability loophole.  For fixed real `t_i`, the
bounded joint characteristic function is exactly

```text
Phi_N(t)
 =[product_i cos(t_i/sqrt(N))
   +rho i^r product_i sin(t_i/sqrt(N))]^N,           (5.4)

Phi_N^product(t)=[product_i cos(t_i/sqrt(N))]^N.     (5.5)
```

At fixed `t`, their difference is `O(N^(1-r/2))`.  This again holds at
hard XOR.

### 5.2 Bounded U-statistics

Let `M=M_(N,k)` and define the raw elementary statistic

```text
E_(N,k)(x)=M^(-1)sum_(|A|=k)chi_A(x).                (5.6)
```

It is bounded by one and has

```text
||E_(N,k)||_2^2=M^(-1).                              (5.7)
```

Only a common `k`-set can survive across all roles, so

```text
E product_i E_(N,k)(X_i)=rho^k M^(1-r).              (5.8)
```

Multiplying by `sqrt(M)` in every role gives the familiar normalized
coefficient `rho^k M^(1-r/2)`, but the resulting statistic has supremum
as large as `sqrt(M)`.  Clipping it returns to the bounded symmetric
theorem.  For soft parity every choice of `k`, including `k=N`, attenuates
uniformly.  For hard XOR only `k=N`, where `M=1`, survives.

### 5.3 Majority

Take `N=2m+1` and let `Maj_N` be the sign of the coordinate sum.  Its
Fourier coefficient vanishes on even levels.  For `k=2j+1`, every
`k`-subset has coefficient

```text
a_(N,2j+1)
 =(-1)^j [binom(m,j)/binom(2m,2j)]
          [binom(2m,m)/2^(2m)].                      (5.9)
```

Hence the exact majority discrepancy is

```text
D_N(Maj_N,...,Maj_N)
 =sum_(j=0)^m binom(N,2j+1) rho^(2j+1)
                  a_(N,2j+1)^r.                     (5.10)
```

For `0<|rho|<1`, (0.5) sends this to zero.  For hard XOR, (0.6) applies,
and the only potentially exceptional coefficient is

```text
|a_(N,N)|=binom(2m,m)/2^(2m)=Theta(N^(-1/2)).        (5.11)
```

It also vanishes.  Thus majority loses even a deterministic per-particle
XOR.

### 5.4 Legitimate rare thinning and Poisson scale

A common Poisson particle count would be shared by the roles, creating a
nonconstant invariant and nonproduct proper role marginals.  To test a
lawful rare construction, attach independent role markers

```text
M_(i,a)~Bernoulli(p),
B_(i,a)=M_(i,a)1_(X_(i,a)=1),
q=p/2,
C_i=sum_(a=1)^N B_(i,a).                             (5.12)
```

Every proper family of role counts is now exactly independent.  For one
particle, direct expansion of the probability generating function gives

```text
E product_i z_i^B_i
 =product_i[1+q(z_i-1)]
   +rho q^r product_i(z_i-1).                        (5.13)
```

Consequently

```text
E product_i z_i^C_i
 ={product_i[1+q(z_i-1)]
    +rho q^r product_i(z_i-1)}^N.                    (5.14)
```

At Poisson scale `q=lambda/N`, the top logarithmic correction is
`N rho q^r=O(N^(1-r))`, and (5.14) converges to the pgf of independent
`Poisson(lambda)` variables.  The exact centered count moment is

```text
E product_i [(C_i-Nq)/sqrt(Nq(1-q))]
 =rho N^(1-r/2)[q/(1-q)]^(r/2).                      (5.15)
```

At `q=lambda/N`, this equals

```text
rho lambda^(r/2)N^(1-r)(1+o(1)).                    (5.16)
```

For a bounded rare-union observable `U_i=1_(C_i>=1)`, all proper role
marginals are still product, and inclusion--exclusion collapses to the
one full rectangle

```text
E product_i(U_i-EU_i)
 =(-1)^r {[(1-q)^r+rho(-q)^r]^N-(1-q)^(rN)}.         (5.17)
```

Both bases in braces are probabilities in `[0,1]`, so

```text
|E product_i(U_i-EU_i)|<=N|rho|q^r.                 (5.18)
```

This is `O(N^(1-r))` at Poisson scale.  Trying to retain
`Nq^r=Theta(1)` requires `q` of order `N^(-1/r)`, but then
`Nq->infinity`, `U_i->1`, and

```text
||U_i-EU_i||_2^2=P(C_i=0)P(C_i>0)->0.               (5.19)
```

Renormalizing the vanishing complement destroys uniform boundedness.
Using one common marker instead would improve `q^r` to a common-event
scale only by making proper role indicators dependent.  The rare route
therefore has no lawful bounded escape.

## 6. What the hard boundary does and does not prove

For `|rho|=1`, one particle satisfies a deterministic XOR.  Three
different facts must not be conflated.

1. The fixed dictator tuple retains correlation `rho` exactly.
2. Full `N`-particle parity retains `rho^N` exactly and is bounded.
3. Diffuse sums, bounded Gaussian characters, majority, Poisson-scale
   counts, and rare unions still attenuate.

Thus boundedness is not the cause of attenuation.  The cause is forgetting
which catalogue entry carries the common hyperedge.  Full parity evades
the catalogue penalty only because there is a single `N`-set; it is the
tensor power of an already hard one-particle relation, not a new
lower-order consequence.

Nor may the moving full parities `chi_[N]` be called one fixed observable
on the countable power.  Embedding a new `N`-particle statistic at each
stage changes the observable.  In the common linear storage attempt,
centered statistics on disjoint copy blocks are orthogonal: if

```text
F=sum_j c_jG_j in L2,
```

then `sum_j |c_j|^2||G_j||_2^2<infinity`, so the individual stored
amplitudes tend to zero.  Rare block selectors have the analogous
bounded-support loss `||1_(A_j)H_j||_2<=sqrt(P(A_j))`.  These facts are not
needed for (0.4), but explain why the standard attempts to pack the moving
exceptions into one bounded tuple do not restore them.

## 7. Provenance ledger and redirect

The constructions above preserve the following facts exactly.

* `T^(tensor mathbb N)` is one fixed `Z`-action.
* The off-diagonal integer row is the original row, applied componentwise.
* Every fixed coordinate permutation is a centralizer and is absorbed into
  a fixed role observable.
* Proper role products survive finite and countable Cartesian powers.
* Independent permutation averaging is taken only after the fixed-row
  cluster limit.

What is missing is precisely what an order descent needs.  The aligned
dictator correlation still uses all `r` roles.  The rematched product law
is a second `r`-role test, not a nonzero coefficient on a proper role
subfamily.  Averaging or comparing the two does not manufacture a fixed
pair (or lower-order tuple) of observables at escaping times.  Selecting
permutations as the graph stage changes would abandon fixed-observable
mixing, while symmetric positive label forgetting obeys (0.4).

The viable redirect is therefore not another Gaussian/Poisson/U-statistic
normalization.  It would require additional structure that converts the
common-copy **top** response into a fixed proper-role observable before
label forgetting, or a deterministic factor that identifies the common
label without carrying the original hard relation.  Cartesian
centralizers and rare events alone supply neither.

## 8. Reproducibility

`verify_r590_cartesian_permutation_rare_alignment.py` checks finite exact
ledgers, with rational enumeration except for the
characteristic-function identity:

1. the full Walsh rectangle formula;
2. fixed permutation reindexing and independent level averaging;
3. the dictator common/product/rematched trichotomy;
4. a finite rational instance of the bounded symmetric estimate;
5. the raw U-statistic norm/correlation ledger and hard full parity;
6. the closed majority Fourier formula;
7. the common-label linear/Gaussian moment and the finite bounded
   characteristic-function identity;
8. the lawful thinned-particle pgf, proper role independence, centered
   rare counts, rare unions, and the Poisson-scale bound.

Run:

```text
python3 verify_r590_cartesian_permutation_rare_alignment.py
```

It prints

```text
R-590 permutation/rare alignment ledgers: PASS
```

The general countable-power `L2` theorem, the rematched linear identity,
the normalized U-statistic rescaling, and the characteristic asymptotic
are proved in the text rather than represented as finite exhaustive tests.
An independent audit ran the checker and found the formulas, quantifiers,
and soft/hard conclusions correct after the wording corrections above.

No exact-problem web search was used.
