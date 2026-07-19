# R-613: replica centralizers, role alignment, and the homoclinic boundary

**Status:** completed/registered sharp no-go with a conditional positive
homoclinic criterion (2026-07-15 UTC).

## 0. Verdict

Let `r>=3`, let `T` mix through order `r-1`, and let an arbitrary signed,
pairwise-separated row have a nonproduct graph-cluster limit

```text
Delta_m=(x |-> (T^(n_i(m))x)_(i<r))_*mu -> lambda!=pi=mu^r,
min_(i!=j)|n_i(m)-n_j(m)| -> infinity.                 (0.1)
```

Minimality gives `lambda_I=mu^I` for every proper set of roles.  R-609,
Theorem 1.1 permits the exact origin-preserving normalization

```text
S=T^(tensor N) on (Y,nu)=(X^N,mu^N),
Delta_m^(tensor N) -> Lambda=lambda^(tensor N),
Lambda perpendicular Pi=nu^r.                         (0.2)
```

The countable power retains zero entropy and every known lower mixing
order.  The finite copy depth is always fixed before `m->infinity`.
Singularity in (0.2) is the input to this report, not its conclusion.

The large centralizer of `S` has an exact but insufficient invariance.  Put

```text
W_fin=C(T)^(N,fin) semidirect Sym_fin(N).               (0.3)
```

Every common copy permutation and every common finite coordinatewise
centralizer map preserves **each** graph law `Delta_m^(tensor N)`, hence
also `Lambda`.  This is literal graph-stage invariance, not static
exchangeability invented after taking the limit.  In fact `Lambda` is
ergodic for the diagonal finite-permutation action, by Hewitt--Savage on
the iid sequence of `lambda`-cells, while it remains nonproduct.

What would force product is a different statement.  If an ergodic group
on `(Y,nu)` preserves a joining in just one role and the complementary
marginal is product, then the joining is `nu^r`.  Finite copy permutations
are already such an ergodic group.  Thus independent-role invariance is
not a hidden consequence waiting to be extracted: for a nonproduct
cluster it is false, quantitatively.  If `A_K` averages the first `K`
copies in one role, then for every fixed rectangle

```text
int product_i f_i d(A_K^(j)Lambda) -> product_i int f_i dnu,   (0.4)
```

and a rectangle defect of size `d` forces displacement by at least
`d-o(1)` under that role average.

There are five sharp refinements.

1. If all roles are independently permuted on `K` copies, a cylinder using
   `ell_i` copies in role `i` differs from product by at most

   ```text
   2 product_i ell_i / K^(r-1)                         (0.5)
   ```

   for tests bounded by one.  On one output copy the averaged law is
   exactly

   ```text
   (1-K^(1-r))pi+K^(1-r)lambda.                       (0.6)
   ```

   Dictators attain the collision exponent.  A common permutation leaves
   the law unchanged.

2. A singularizing empirical test is invariant under common permutations
   and separates the aligned laws exponentially well.  After independent
   role rematching its mean returns to the product mean and its variance is
   `O_r(K^(-1))`; an explicit Chebyshev bound is given in Theorem 5.1.
   Thus empirical hardening detects aligned full-role hyperedges, not an
   unlabelled proper-role defect.

3. Hewitt--Savage convergence is pointwise, never uniform over moving
   tests.  The averaging projection has norm one on `L2_0` for every `K`.
   Hard full parity is rolewise permutation invariant and survives; it is
   a different function at every `K` and has no countable iid infinite
   parity.  Majority attenuates even at the hard endpoint.

4. Positive Fourier-square origin prevents sign cancellation but not
   catalogue dilution.  For the pure-top sign law with `0<=rho<=1`, the
   independently averaged discrepancy of arbitrary bounded local
   functions satisfies

   ```text
   |Dbar_K|<=max_(1<=k<=K)
       rho^k binom(K,k)^(1-r/2).                       (0.7)
   ```

   If all local Fourier coefficients are nonnegative, every summand is
   nonnegative and the same bound still tends to zero for `rho<1`.
   Hence this is attenuation with no cancellation.  For `rho=1`, only the
   moving full-degree parity term can evade (0.7).

5. There is one genuine origin-sensitive positive mechanism.  After
   ordering a subsequence, a one-sided homoclinic transformation can be
   moved from the extreme role to conjugates tending strongly to the
   identity on all other roles.  Therefore an ergodic homoclinic group
   forces product and hence multiple mixing.  A merely commuting map has
   constant conjugates instead.  Copy permutations and the direct-sum
   commuting centralizer are homoclinic only at the identity, so the
   Cartesian enlargement does not create the needed hypothesis.

The strongest averaging which keeps every summand a genuine off-diagonal
power graph is averaging a fixed role over global powers `S^q`.  In the
homogeneous Fourier-square normal form all these correlations are
nonnegative, yet their Cesaro mean tends to zero by the mean ergodic
theorem.  The original positive coefficient receives weight
`1/|F_K|`.  This is dilution, not cancellation, and is the sharp answer to
the proposed positive-square rescue.

No order descent and no counterexample to multiple mixing is claimed.

---

## 1. Exact countable-power input and quantifiers

Normalize one time by a common translation; this changes no graph law.
No positivity or ordering of the remaining times is assumed.  Passing to
one of finitely many subsequences permits a fixed ordering when it is
needed later, but Sections 1--7 use only

```text
g_m=min_(i!=j)|n_i(m)-n_j(m)| -> infinity.             (1.1)
```

For a finite copy set `[K]`, regrouping roles and copies gives the identity

```text
(y |->(S^(n_i(m))y)_(i<r))_*nu
       =Delta_m^(tensor K),                            (1.2)
```

where here `S=T^(tensor K)`.  Thus

```text
Delta_m^(tensor K) -> lambda^(tensor K)                (1.3)
```

for every fixed `K`.  On the countable power, (1.3) holds on every fixed
cylinder and defines (0.2).  All uses of a growing `K` have the lawful
order

```text
fix K and every finite permutation;
take m->infinity;
then take K->infinity.                                 (1.4)
```

Choose `0<=H<=1` with

```text
p=int H dlambda,       q=int H dpi,       delta=|p-q|>0.       (1.5)
```

The variables `H(Z_c)` are iid on the copy axis under both `Lambda` and
`Pi`, with different means.  Their strong-law level sets prove
`Lambda perpendicular Pi`.  This full-role event cannot be measurable in
any proper set of roles because those marginals agree exactly.  All local
role maps, deterministic or Markov, preserve that equality.

This restates the arity wall deliberately: static singularity is not used
as a descent.

## 2. The graph-stage wreath-product invariance

Let `C(T)` denote the group of invertible measure-preserving maps commuting
with `T`.  For a finite-support family `R=(R_c)` in `C(T)` and a finite
copy permutation `sigma`, define

```text
(w y)_c=R_c y_(sigma^(-1)c).                           (2.1)
```

Such `w` preserves `nu` and commutes with `S=T^(tensor N)`.

### Theorem 2.1 (exact diagonal centralizer provenance)

For every signed row, every stage `m`, and every `w in W_fin`,

```text
(w,...,w)_* Delta_m^(tensor N)=Delta_m^(tensor N).     (2.2)
```

Consequently `(w,...,w)_*Lambda=Lambda`.  The assertion also holds for a
finite copy set with the corresponding finite wreath product.

#### Proof

Write the iid sources as `(x_c)`.  In role `i`, output coordinate `c`
after the common `w` is

```text
R_c T^(n_i(m))x_(sigma^(-1)c)
 =T^(n_i(m))R_c x_(sigma^(-1)c).                       (2.3)
```

The variables `x'_c=R_c x_(sigma^(-1)c)` are again iid with law `mu`.
Equation (2.3) is therefore the original graph map with source `x'`.
This proves (2.2) before any limit.  QED.

Under the diagonal permutation action, the cells

```text
((x_(0,c),...,x_(r-1,c)))_(c in N)                    (2.4)
```

have iid law `lambda`.  Hewitt--Savage makes the diagonal invariant
sigma-field trivial.  Thus `Lambda` is diagonally permutation-ergodic.
This gives an exact graph-origin stress against the false implication

```text
diagonal centralizer ergodicity => product joining.            (2.5)
```

### 2.2 Common, rolewise, and power provenance are different

For fixed role maps `w_i in C(S)`, the transformed stage law is

```text
((w_i S^(n_i(m)))_(i<r))_*nu.                         (2.6)
```

For fixed tests it remains an ordinary correlation of the one generator
`S` along the same row, with `f_i` replaced by `f_i compose w_i`.  But
(2.6) is generally not a raw off-diagonal **power** graph of `S`.

There are exactly three safe cases relevant here.

* A common `w` gives the identical graph law by (2.2).
* If `w_i=S^(q_i)` for fixed signed integers `q_i`, then (2.6) is the
  genuine perturbed power row

  ```text
  (S^(n_i(m)+q_i))_(i<r).                              (2.7)
  ```

  It remains separated for every fixed tuple `q`.
* A finite average of different `q` or different role permutations is a
  convex average of graph correlations.  It is not one graph law.  Adding
  a static selector realizes the convex mixture only by adding an
  invariant factor, which is not a mixing extension.

Thus independent role permutation averaging is a valid analytic operation
on fixed correlations and retains the one-`S` observable quantifier.  It
must not be renamed an off-diagonal graph law.

## 3. One-role invariance would already force product

The following elementary rigidity identifies the missing statement.

### Proposition 3.1 (ergodic one-role rigidity)

Let `theta` be a joining on `(Y^r,nu^r)` whose complementary marginal
`theta_(-j)` is `nu^(r-1)`.  Let `G` be an ergodic group of
measure-preserving maps of `(Y,nu)`.  If

```text
(g on role j)_*theta=theta                 for every g in G,   (3.1)
```

then `theta=nu^r`.

#### Proof

For bounded `B` on the complementary roles, disintegrate and put

```text
h_B(y_j)=E_theta(B | y_j).                              (3.2)
```

Equation (3.1) makes `h_B` `G`-invariant.  Ergodicity makes it constant,
equal to `int B dtheta_(-j)=int B dnu^(r-1)`.  Hence role `j` is independent
of its complement.  QED.

The finite copy-permutation group in increasing windows is ergodic on
`Y=X^N`.  Therefore just one independently permutable role would force
product.  The graph construction supplies only the diagonal action of
Theorem 2.1.

### Proposition 3.2 (quantified failure of averaged invariance)

Let

```text
A_K f=(1/K!)sum_(sigma in Sym(K)) f compose P_sigma,   (3.3)
```

where the permutation fixes copies after `K`, and let `Q_(j,K)theta`
denote averaging that permutation in role `j` only.  For bounded `f_i`,

```text
|int product_i f_i d(Q_(j,K)theta)-product_i int f_i dnu|
 <=||A_Kf_j-int f_j dnu||_2 product_(i!=j)||f_i||_2.   (3.4)
```

Here the norms on the complement factor because its marginal is product.
Hewitt--Savage and reverse martingale convergence give

```text
A_Kf_j -> int f_j dnu                  in L2(nu).       (3.5)
```

If the original rectangle has defect

```text
d=|int product_i f_i dtheta-product_i int f_i dnu|,    (3.6)
```

then

```text
|int product_i f_i dtheta-int product_i f_i d(Q_(j,K)theta)|
 >=d-e_(j,K),                                           (3.7)
```

where `e_(j,K)` is the right side of (3.4).  Every nonproduct joining has
a rectangle with `d>0`; for it, one-role orbit displacement tends to at
least `d`.

If `|f_j|<=1` depends on at most `ell` of the first `K` coordinates, the
Efron--Stein bounded-difference estimate gives the explicit rate

```text
||A_Kf_j-int f_j dnu||_2 <=sqrt(2) ell/sqrt(K).        (3.8)
```

Indeed replacing one input copy changes at most an `ell/K` fraction of
the permutation average, each by at most `2`.

There is no uniform version of (3.5).  After the fair-sign extension, put

```text
F_K(y)=product_(c=1)^K Z(y_c).                         (3.9)
```

Then `F_K` is centered, has norm one, and `A_KF_K=F_K`.  Hence

```text
||A_K||_(L2_0 -> L2_0)=1                  for every K. (3.10)
```

The intersection of the invariant subspaces is constant, but their
projections have no spectral gap.  Moving empirical and parity tests
cannot be inserted into the fixed-function quantifier of (3.5).

## 4. Exact finite-permutation collision calculus

Work first with `Lambda_K=lambda^(tensor K)`.  Let role `i` be observed on
a coordinate set `C_i subset [K]`, `|C_i|=ell_i`, and let the role
permutations be independent uniform elements of `Sym(K)`.  By common
diagonal invariance one permutation may equivalently be fixed to the
identity.

### Theorem 4.1 (complete-hyperedge collision bound)

Let `F_i` depend only on `C_i` and satisfy `|F_i|<=B_i`.  Then

```text
|E_sigma int product_i(F_i compose P_(sigma_i)) dLambda_K
       -product_i int F_i dnu|
 <=2 product_i B_i P(intersection_i sigma_i(C_i)!=empty)
 <=2 product_i(B_i ell_i)/K^(r-1).                    (4.1)
```

#### Proof

For a source copy `c`, let `J_c` be the roles whose observed coordinates
are sent to `c`.  Different `c` are independent `lambda`-cells.  If the
displayed intersection is empty, every `J_c` is proper, so

```text
lambda_(J_c)=mu^(J_c).                                 (4.2)
```

The complete displayed array is then exactly product.  On the collision
event the difference of two tests bounded by `product B_i` is at most
twice that bound.  Finally

```text
P(intersection_i sigma_i(C_i)!=empty)
 <=E |intersection_i sigma_i(C_i)|
 =product_i ell_i/K^(r-1).                            (4.3)
```

QED.

For one output coordinate, the role source labels are iid uniform after
fixing one of them.  If they are not all equal, their equality partition
has only proper role blocks, and the output law is product.  Therefore the
stronger exact identity is

```text
Law(one rematched output)
 =(1-K^(1-r))pi+K^(1-r)lambda.                        (4.4)
```

For a one-copy rectangle of defect `d`, the averaged defect is exactly
`K^(1-r)d`.  This proves sharpness of the exponent in (4.1).  A common
permutation gives defect `d`, not an attenuated value.

The result is unchanged if arbitrary measure-preserving centralizer maps
are attached to the role copies: on a noncollision cell they act on a
proper product marginal.  On a complete collision they merely replace
`lambda` by a rolewise image of `lambda`; they do not increase the
collision probability.

## 5. The empirical singularity test fails rolewise alignment

Assume after replacing `H` by `1-H` if necessary that `p>q` in (1.5), and
put `delta=p-q`.  The aligned statistic is

```text
L_K=K^(-1)sum_(c=1)^K H(Z_(0,c),...,Z_(r-1,c)),
E_K=1_(L_K >= (p+q)/2).                               (5.1)
```

It is invariant under every common copy permutation.  Hoeffding gives

```text
Lambda_K(E_K=0)<=exp(-K delta^2/2),
Pi_K(E_K=1)<=exp(-K delta^2/2).                       (5.2)
```

Thus these finite tests harden to the singular separator in (0.2).

Now fix the role-zero permutation and choose independent uniform
`sigma_1,...,sigma_(r-1)`.  Define the rematched mean

```text
Ltilde_K=K^(-1)sum_c
 H(Z_(0,c),Z_(1,sigma_1(c)),...,Z_(r-1,sigma_(r-1)(c))).       (5.3)
```

### Theorem 5.1 (fully quantified empirical de-alignment)

Under `lambda^(tensor K)` and the independent permutations,

```text
E Ltilde_K=q+delta K^(1-r),                            (5.4)

Var(Ltilde_K)<=r^2/(2K)+delta^2 K^(1-r).               (5.5)
```

For `K>=2` and `r>=3`,

```text
P(Ltilde_K >=(p+q)/2)
 <=min(1, 8r^2/(K delta^2)+16K^(1-r)) ->0.            (5.6)
```

#### Proof

Condition on the permutations.  A summand has law `lambda` exactly when

```text
sigma_1(c)=...=sigma_(r-1)(c)=c;                      (5.7)
```

otherwise its law is product.  If `A` counts (5.7), the conditional mean
is `q+delta A/K`.  Since `E A=K^(2-r)`, (5.4) follows.

For fixed permutations, changing one iid source `lambda`-cell affects at
most `r` summands of (5.3).  Efron--Stein therefore bounds the conditional
variance by `r^2/(2K)`.  Also

```text
Var(delta A/K)<=delta^2 E(A/K)^2
              <=delta^2 E(A/K)=delta^2 K^(1-r).       (5.8)
```

The total-variance identity proves (5.5).  The gap from the mean in (5.4)
to the threshold is `delta(1/2-K^(1-r))>=delta/4`; Chebyshev proves (5.6).
QED.

The hidden `lambda`-hyperedges have not vanished.  Independent
permutations scatter their role endpoints among different output
positions.  A moving global matching test may still find them.  This is
why (4.1) is cylinderwise and why no total-variation convergence is
claimed.  What fails specifically is the diagonally aligned empirical
test supplied by singularization.

## 6. Noninteractive distillation, parity, and quasirandom multiplication

Every separate local map of the roles preserves all proper product
marginals.  It may output an `r`-way statistic, but cannot turn it into a
proper-role dependence.  The exact Boolean calculation shows the sharper
noninteractive boundary.

Let

```text
kappa_rho(x_0,...,x_(r-1))
 =2^(-r)(1+rho product_i x_i),          0<=rho<=1.     (6.1)
```

For `K` iid copies and arbitrary real or complex functions
`F_i:{-1,1}^K->C`, Walsh expansion gives

```text
D_K=E_(kappa_rho^K)product_i F_i-product_i EF_i
   =sum_(empty!=A subset [K])rho^|A| product_i Fhat_i(A).      (6.2)
```

Generalized Holder and Parseval imply, for `|F_i|<=1`,

```text
|D_K|<=rho.                                             (6.3)
```

A dictator attains `rho`; iid replication cannot distill a larger bounded
top correlation.

After independent uniform role permutations, put

```text
M_(K,k)=binom(K,k),
S_(i,k)=sum_(|A|=k)Fhat_i(A).                          (6.4)
```

The exact averaged formula is

```text
Dbar_K=sum_(k=1)^K rho^k M_(K,k)^(1-r) product_i S_(i,k).      (6.5)
```

With `b_(i,k)=S_(i,k)/sqrt(M_(K,k))`, Cauchy--Schwarz and
Parseval give `sum_k|b_(i,k)|^2<=1`.  Another Holder inequality proves
(0.7).  In particular,

```text
rho<1: |Dbar_K|<=max(K^(1-r/2),rho^K)->0,              (6.6)

rho=1: |Dbar_K-product_i Fhat_i([K])|
       <=K^(1-r/2).                                    (6.7)
```

These formulas cover arbitrary signs in the decoder rows.  If every
`Fhat_i(A)>=0`, every term in (6.2) and (6.5) is nonnegative.  There is no
cancellation at all, but (6.6) still holds.  More explicitly, for a fixed
`k`-set `A` and `F_i=chi_A`,

```text
aligned discrepancy=rho^k,
rematched discrepancy=rho^k M_(K,k)^(1-r).            (6.8)
```

All Fourier coefficients in this example are nonnegative.

For hard parity, `F_i=chi_[K]` gives discrepancy one and is invariant
under every rolewise permutation.  It is the moving exception behind
(3.10).  For soft parity its value is `rho^K`.  If `K=2m+1`, majority is
also permutation invariant but its full coefficient is

```text
|Fhat_Maj([K])|=binom(2m,m)/2^(2m)=Theta(K^(-1/2)).    (6.9)
```

Equations (6.6)--(6.7) show that majority attenuates for both soft and hard
parity.  Hence positivity, symmetry, and thresholding do not identify the
hidden copy label.

### 6.1 Quasirandom hard multiplication

Let `G` be a finite `D`-quasirandom group and let `lambda_G` be the law of

```text
X,Y uniform independent,             Z=XY.             (6.10)
```

Every pair marginal is uniform product, while the joint relation is hard.
Schur orthogonality gives, for bounded centered local functions,

```text
|E f(X)g(Y)h(XY)|
 <=D^(-1/2)||f||_2||g||_2||h||_2.                    (6.11)
```

The product group `G^K` is still `D`-quasirandom, so (6.11) is uniform in
replica depth.  Meanwhile the centralized relation test

```text
H(x,y,z)=1_(z=xy)                                     (6.12)
```

has `p=1`, `q=|G|^(-1)` and hardens under aligned copies.  Theorem 5.1
sends its independently rematched empirical mean back to `q`.  Alternating
groups have `D->infinity`, so no dimension-free noninteractive scalar
response can be extracted from this perfect centralized test.  This is an
origin-free stress, not a multiple-mixing counterexample; its role is to
show exactly what graph provenance would still have to add.

## 7. Positive Fourier square does not save a lawful power average

R-566 permits a finite origin-preserving extension with one centered sign
`Z`, used in every role, such that

```text
E product_(a in A) Z compose S^a >=0
                                      for every finite A subset Z,        (7.1)
```

and the bad row coefficient tends to `rho>0`.  Fix a role `j` and, for a
fixed signed integer `q`, put

```text
c_m(q)=int product_(i<r) Z compose S^(n_i(m)+1_(i=j)q) dnu,
c(q)=lim_m c_m(q).                                      (7.2)
```

Every `c_m(q)` and hence every `c(q)` is nonnegative.  For fixed `q`, the
row in (7.2) is still pairwise separated for large `m`, and its cluster is
the role-`j` image `(S^q)_j lambda`.  Thus every summand has literal
one-generator signed-row provenance.

Let `F_K` be any finite interval Følner sequence in `Z` and

```text
B_KZ=|F_K|^(-1)sum_(q in F_K) Z compose S^q.            (7.3)
```

The mean ergodic theorem and `EZ=0` give `||B_KZ||_2->0`.  Therefore

```text
0<=|F_K|^(-1)sum_(q in F_K)c(q)
 =int (B_KZ)(x_j) product_(i!=j)Z(x_i) dlambda
 <=||B_KZ||_2 ->0.                                     (7.4)
```

The exact quantifier order is

```text
lim_(K->infinity) lim_(m->infinity)
 |F_K|^(-1)sum_(q in F_K)c_m(q)=0.                     (7.5)
```

No positive and negative terms cancel.  For every `eta>0`,

```text
|{q in F_K:c(q)>=eta}|/|F_K|
 <=||B_KZ||_2/eta.                                     (7.6)
```

The original `q=0` spike contributes only `rho/|F_K|`.  A finite average
in (7.5) is a convex average of genuine graph laws, not one graph law.
Keeping an atom of nonvanishing weight at `q=0` prevents the averages from
being Følner and prevents the role action from approaching its ergodic
projection.

Thus the strongest positivity available from graph provenance proves
noncancellation and simultaneously displays why noncancellation is not
enough.

## 8. Homoclinic transformations versus commuting transformations

Use the strong topology on measure-preserving transformations:

```text
U_m->Id  iff  ||f compose U_m-f||_2->0 for every f in L2.       (8.1)
```

After a fixed role permutation and subsequence, order the signed times

```text
n_0(m)<n_1(m)<...<n_(r-1)(m).                         (8.2)
```

All positive gaps `d_i(m)=n_i(m)-n_0(m)` tend to infinity.  Define the
one-sided homoclinic group

```text
H_+(S)={U:S^d U S^(-d)->Id strongly as d->+infinity}.  (8.3)
```

### Theorem 8.1 (exact source change and homoclinic descent)

For every invertible measure-preserving `U`, the finite graph law obeys

```text
(U on role 0)_*Delta_m
 = (Id on role 0,
    S^(d_i(m))U^(-1)S^(-d_i(m)) on role i>0)_*Delta_m. (8.4)
```

For bounded tests,

```text
|int product_i f_i d((U)_0 Delta_m)-int product_i f_i dDelta_m|
 <=sum_(i=1)^(r-1)
   ||f_i compose(S^(d_i(m))U^(-1)S^(-d_i(m)))-f_i||_2
   product_(ell!=i)||f_ell||_infinity.                 (8.5)
```

Consequently every cluster limit is invariant under `H_+(S)` in the
extreme role `0`.  If `H_+(S)` acts ergodically on `(Y,nu)`, Proposition
3.1 forces `lambda=nu^r`.

#### Proof

In `(U)_0 Delta_m`, make the source change

```text
x=S^(-n_0(m))U^(-1)S^(n_0(m))y.                       (8.6)
```

The zero-role coordinate becomes `S^(n_0(m))y`.  Role `i>0` becomes

```text
S^(d_i(m))U^(-1)S^(-d_i(m)) S^(n_i(m))y,              (8.7)
```

which proves (8.4).  Telescoping the product and using the one-role
marginals gives (8.5).  For `U in H_+(S)` the right side tends to zero.
Pass to the cluster and use Proposition 3.1.  QED.

This proof covers negative and interlaced original rows: only the finite
ordering subsequence (8.2) and their positive relative gaps are used.

If instead `U in C(S)`, every conjugate in (8.4) is the constant `U^(-1)`.
Diagonal invariance gives only the exact covariance

```text
(U on role 0)_*lambda
 =(U^(-1) on every role i>0)_*lambda,                 (8.8)
```

not one-role invariance.  In particular, for a nonidentity copy
permutation `P`,

```text
S^d P S^(-d)=P                                      (all d),   (8.9)
```

so `P` is not homoclinic.  The same holds for every nonidentity member of
the commuting wreath product (0.3).

There is a conditional way the countable power can carry a useful
homoclinic group, but it must come from `T`: finite direct sums of elements
of `H_+(T)` lie in `H_+(T^(tensor N))`.  If `H_+(T)` acts ergodically on
`X`, those coordinatewise finite direct sums act ergodically on `X^N`, and
Theorem 8.1 applies.  Copy amplification alone creates no such elements.

## 9. Exact frontier

The centralizer route now has a sharp four-line ledger.

```text
common wreath action:
    exact at every graph stage, but preserves each full r-hyperedge;

one-role wreath action:
    would force product, and therefore moves every nonproduct cluster;

independent role averaging:
    product on fixed cylinders, with collision rate K^(1-r),
    but no uniform control of moving hard/global tests;

homoclinic extreme-role action:
    genuine limit invariance; ergodicity would force product.           (9.1)
```

The empirical likelihood separator, majority/parity, noninteractive
distillation, quasirandom multiplication, and positive Fourier-square
tests all land on one of these four lines.  None converts the singular
full-role event into a proper-role coefficient.  A successful new argument
would have to prove a sequence-homoclinic or averaged-conjugacy property
from one-generator graph provenance, or construct a bounded
role-deleting compiler.  Mere commutation, diagonal exchangeability,
positivity of all orbit Walsh coefficients, and singularity do not do it.

## 10. Reproducibility

`verify_r613_replica_centralizer.py` checks with exact rational arithmetic:

1. graph-stage diagonal wreath invariance for several arbitrary signed
   rows, and failure of a rolewise permutation;
2. the exact one-output mixture (4.4), proper marginals, dictator
   `K^(1-r)` attenuation, and common-permutation invariance;
3. the arbitrary-function Walsh tensor and independent-permutation
   formulas, including signed decoder tables;
4. positive-character attenuation, soft/hard full parity, majority, and
   the absence of a finite Hewitt--Savage spectral gap;
5. aligned empirical hardening and the exact rematched mean/variance
   ledger on a finite pure-top model;
6. a finite hard multiplication relation and its proper marginals;
7. the exact source-change identity (8.4) for signed rows, contrasting a
   commuting translation with a noncommuting permutation.

Run

```text
python3 verify_r613_replica_centralizer.py
```

It prints

```text
R-613 replica-centralizer ledgers: PASS
```

The countable Hewitt--Savage limit, the general homoclinic theorem, the
quasirandom representation bound, and zero-entropy/lower-mixing retention
are analytic statements proved here or in R-609; they are not replaced by
finite enumeration.

No exact-problem web search was used.
