# R-031: cumulants, connected correlations, and block products

This round asks whether the partition-lattice organization of connected
correlations supplies an induction from lower-order mixing to the next
order.  It gives a clean exact formulation of a least failed order and an
exact reduction to covariances of block products.  The reduction does not
lower the dynamical complexity: the block observables move with the entire
separated tuple.  The Leonov--Shiryaev product-cumulant formula makes the
same gap explicit combinatorially.  Connected diagrams can be built solely
from full parity hyperedges, with no lower-order connected block to which
mixing applies.

No analytic moment-generating-function assumption is used.  Boundedness
does give a small uniform zero-free neighborhood, but pure noisy-parity
laws are analytic there and have an arbitrary top mixed cumulant with every
proper mixed cumulant equal to zero.

## 1. Partition-lattice definitions

Let `Pi_r` be the lattice of partitions of `[r]={1,...,r}`.  For bounded
random variables `X_1,...,X_r`, define

```text
kappa(X_1,...,X_r)
 =sum_(pi in Pi_r) mu(pi,1_hat)
       product_(B in pi) E product_(i in B) X_i,       (1)

mu(pi,1_hat)=(-1)^(|pi|-1)(|pi|-1)!.                  (2)
```

Möbius inversion gives the moment-cumulant formula

```text
E product_(i=1)^r X_i
 =sum_(pi in Pi_r) product_(B in pi) kappa(X_i:i in B). (3)
```

The cumulant is symmetric and multilinear, and is zero for `r>=2` if any
argument is constant.  If the variables split into two nonempty independent
families, their joint cumulant is zero.  For `r=2`, it is covariance.

For a stationary process and the Koopman action `U`, invariance gives the
exact translation identity

```text
kappa(U^(n_1+c)f_1,...,U^(n_r+c)f_r)
 =kappa(U^(n_1)f_1,...,U^(n_r)f_r).                   (4)
```

There is no positivity sign for (1) when `r>=3`; positivity belongs to the
underlying moments, not to their Möbius transform.

## 2. A least failed order is exactly a nondecaying top cumulant

**Proposition 2.1.**  Suppose `T` is mixing of every order strictly below
`r`, where `r>=3`.  Then `T` is mixing of order `r` if and only if, for
every bounded `f_1,...,f_r` and every pairwise-separated sequence of time
tuples,

```text
kappa(U^(n_1^m)f_1,...,U^(n_r^m)f_r)->0.              (5)
```

If order `r` fails, there are real centered bounded functions, which may be
scaled so that `||f_i||_infinity<=1`, a separated sequence, and `delta>0`
such that after a subsequence

```text
|kappa(U^(n_1^m)f_1,...,U^(n_r^m)f_r)|>=delta.        (6)
```

Moreover,

```text
kappa(U^(n_1^m)f_1,...,U^(n_r^m)f_r)
 - integral product_i U^(n_i^m)f_i dmu ->0.           (7)
```

**Proof.**  Mixing of all proper orders makes every cumulant associated
with a proper separated subtuple tend to zero, by (1).  In (3), every
partition other than the one-block partition consists of proper blocks;
all its nonsingleton cumulants tend to zero, while centered singleton
cumulants are exactly zero.  This proves (7) and both directions of (5)
for centered functions.

If an indicator correlation has a persistent order-`r` defect, expand
`1_(A_i)=mu(A_i)+f_i`.  Every term from a proper subset has its required
limit by the lower-order hypothesis, so the full centered term retains a
nonzero defect.  Scaling and passing to a phase/sign subsequence gives (6).
Conversely, approximation by bounded simple functions transfers the moment
conclusion to all measurable sets.  QED.

Thus a minimal failure contains no hidden lower-order cumulant.  It is a
pure connected `r`-point defect.

## 3. Connected signed joining measures

For a probability measure `lambda` on `X^r` and `pi in Pi_r`, let

```text
lambda_pi= tensor_(B in pi) (p_B)_*lambda             (8)
```

placed back on the coordinates of `X^r`.  Define its connected signed
measure

```text
C_r(lambda)=sum_(pi in Pi_r) mu(pi,1_hat) lambda_pi.  (9)
```

For a measurable rectangle,

```text
C_r(lambda)(A_1 times ... times A_r)
 =kappa_lambda(1_(A_1),...,1_(A_r)).                  (10)
```

This is a finite signed measure with

```text
||C_r(lambda)||_TV
 <=sum_(pi in Pi_r)(|pi|-1)!,                         (11)
```

and every proper coordinate marginal of `C_r(lambda)` is zero.  The latter
follows from (10), because marginalization inserts a constant argument into
the cumulant.

If every proper marginal of `lambda` is product, then for every
`pi!=1_hat`,

```text
lambda_pi=mu^r.
```

Since `sum_(pi in Pi_r)mu(pi,1_hat)=0`, one obtains the exact identity

```text
C_r(lambda)=lambda-mu^r.                              (12)
```

Consequently, at a least failed order an off-diagonal cluster joining is
equivalently

```text
lambda=mu^r+C,
C has all proper marginals zero,
mu^r+C>=0.                                            (13)
```

Diagonal invariance and coordinate symmetries of `lambda` pass to `C`.
Equation (13) is all the automatic positivity at this level.  The signed
measure `C` itself need not be positive or negative.

For a stationary scalar process one may also form the bounded array

```text
c_r(n_1,...,n_(r-1))
 =kappa(f,U^(n_1)f,...,U^(n_(r-1))f).                 (14)
```

Unlike covariance, this array is not positive definite in general.  It
need not be the Fourier transform of a finite polyspectral measure without
an additional summability or bounded-variation theorem.  Referring to a
"cumulant spectral measure" cannot silently add such a theorem.

## 4. Product cumulants: the exact Leonov--Shiryaev formula

Let a finite labeled set `I` be partitioned into nonempty rows

```text
rho={I_1,...,I_s},
Y_j=product_(i in I_j) X_i.                           (15)
```

Repeated occurrences of the same random variable are kept as distinct
labels in `I`.  Then

```text
kappa(Y_1,...,Y_s)
 =sum_(pi in Pi(I): pi join rho=1_hat_I)
       product_(B in pi) kappa(X_i:i in B).           (16)
```

The condition `pi join rho=1_hat_I` says that the cumulant blocks of `pi`
connect all product rows.  Formula (16) is the Leonov--Shiryaev
product-cumulant identity.

For completeness, expand the left side by (1), expand every row moment by
(3), and collect a primitive partition `pi`.  Its coefficient is the sum
of the Möbius coefficients over row partitions which are coarser than the
connectivity relation induced by `pi`.  That sum is one if `pi join rho` is
the top partition and zero otherwise, proving (16).

At a minimal failed order, (16) does not force a proper connected block.
A connected primitive partition may consist of:

1. full `r`-site cumulant blocks supplied by the bad configuration;
2. local blocks joining repeated labels at the same time; and
3. several full bad hyperedges connecting different product rows.

Lower-order mixing eliminates a cumulant block only when it consists of a
proper set of **distinct pairwise-separated primitive sites**.  It does not
eliminate the three classes above.  Thus connectedness of the product
cumulant is not the same as the existence of a lower-order remote
cumulant.

## 5. The block-product reduction and its exact quantifier gap

Let the functions and times be as in Proposition 2.1.  For any nontrivial
bipartition `[r]=A disjoint_union B`, set

```text
Y_A^m=product_(i in A)U^(n_i^m)f_i,
Y_B^m=product_(i in B)U^(n_i^m)f_i.                   (17)
```

Then lower-order mixing and (7) give

```text
Cov(Y_A^m,Y_B^m)
 =integral product_i U^(n_i^m)f_i
  -(integral Y_A^m)(integral Y_B^m)
 =kappa_r^m+o(1).                                     (18)
```

Hence a bad top cumulant really is a nondecaying **two-variable**
covariance after grouping.  This is not twofold mixing: `Y_A^m` and
`Y_B^m` are tuple-dependent observables.  Even if `A` is a singleton and
its time is normalized to zero, the other block is a product with moving
internal gaps and is not a translate of one fixed function.

Formula (16) gives the same reduction for more than two rows, but does not
change this quantifier.  Cauchy--Schwarz supplies only

```text
|kappa_r^m|^2
 <=Var(Y_A^m)Var(Y_B^m)+o(1),                          (19)
```

an upper bound compatible with unit-modulus block products.

Taking two translated replicas, squaring (18), or applying a Gram-matrix
argument creates cumulants on up to `2r` primitive sites.  Aligning enough
sites to reduce their number either introduces repeated-site cumulants or
makes the remaining block observables depend on the tuple.  The
Leonov--Shiryaev connectivity condition records this rather than removing
it.

A valid special clustering statement remains available.  If each row in
(15) has a fixed internal pattern and two groups of rows are separated by a
single translation tending to infinity, then the row products are fixed
bounded observables, and twofold mixing makes every cumulant connecting the
two groups tend to zero.  Arbitrary pairwise-separated configurations do
not have fixed internal row patterns, which is exactly the missing
local-to-global step.

## 6. Exponential generating functions and polarization

For bounded real variables with `|X_i|<=1`, put

```text
M(z)=E exp(sum_i z_i X_i),       K(z)=log M(z).        (20)
```

No global logarithm is assumed.  If `sum_i|z_i|<log 2`, then

```text
|M(z)-1|<=exp(sum_i|z_i|)-1<1,                         (21)
```

so the principal logarithm is analytic on this uniform local domain and

```text
partial_(z_1)...partial_(z_r)K(0)=kappa(X_1,...,X_r). (22)
```

Cauchy estimates from (21) give upper bounds on cumulants.  They give no
identity forcing a top mixed coefficient to be controlled by proper mixed
coefficients.

Likewise, symmetric multilinearity permits polarization.  If
`P(x)=kappa(x,...,x)`, then over the reals

```text
kappa(x_1,...,x_r)
 =1/(2^r r!) sum_(epsilon_i in {-1,1})
    (product_i epsilon_i) P(sum_i epsilon_i x_i).     (23)
```

But the sums in (23) contain all the moving time components, and `P` has no
fixed sign for `r>=3`.  Repeating a variable also puts two labels at the
same time and leaves the separated regime.  Polarization therefore
recovers the target cumulant without lowering its dynamical order.

All universal positivity constraints can be written as

```text
[ E(P_i conjugate(P_j)) ]_(i,j)>=0                    (24)
```

for finite families of polynomials `P_i`; substituting (3) expresses these
as inequalities among cumulants.  There is no additional positive
semidefinite matrix made only from a general `r`th cumulant array.  The
models below satisfy (24) and show that this distinction is sharp.

## 7. Exact pure-top-order models

### 7.1 Full-support noisy parity

Let `X_1,...,X_r` be fair signs with law

```text
P(x_1,...,x_r)=2^(-r)(1+rho product_i x_i),
|rho|<=1.                                             (25)
```

Every proper coordinate marginal is product.  For the centered coordinate
signs,

```text
kappa(X_i:i in S)=0       for every proper |S|>=2,
kappa(X_1,...,X_r)=rho.                               (26)
```

When `|rho|<1`, the law has full support.  Its moment-generating function is

```text
M_rho(z)
 =product_i cosh(z_i)+rho product_i sinh(z_i)
 =product_i cosh(z_i)[1+rho product_i tanh(z_i)],      (27)

K_rho(z)
 =sum_i log cosh(z_i)
   +log[1+rho product_i tanh(z_i)].                   (28)
```

This is a legitimate positive analytic family on a uniform neighborhood of
zero.  The last logarithm has a top mixed coefficient `rho` without any
proper mixed coefficient.  Therefore neither analyticity nor positivity of
the exponential generating function supplies the proposed induction.

For every bipartition `A disjoint_union B=[r]`, the products

```text
Y_A=product_(i in A)X_i,       Y_B=product_(i in B)X_i
```

are fair signs with `E(Y_AY_B)=rho`.  Thus (18) is exact: the top cumulant
has merely become a covariance between composite observables.

### 7.2 Degree-`r-2` polynomial shares

Let `q>=r` be a prime power, choose distinct `t_1,...,t_r in F_q`, and let
`P` be a uniformly random polynomial of degree at most `r-2`.  The shares

```text
Z_i=P(t_i)                                             (29)
```

have product uniform law on every proper set of at most `r-1` coordinates.
There is a linear relation

```text
sum_i c_i Z_i=0                                       (30)
```

with every `c_i!=0`.  For a nontrivial additive character `psi`, put

```text
X_i=psi(c_i Z_i).
```

Then every proper mixed cumulant vanishes, while

```text
kappa(X_1,...,X_r)=E product_i X_i=1.                 (31)
```

This realizes a pure top cumulant at every finite order, with only
`r-1` independent seed variables.  Repetition and product-cumulant
identities are satisfied exactly but reveal no lower-order dependence among
the primitive shares.  The displayed observables may be complex; cumulants
extend complex multilinearly, and expansion into real and imaginary parts
leaves at least one nonzero real top component while all proper components
remain zero.

### 7.3 The Ledrappier field

For the Haar `F_2` field on `Z^2` satisfying

```text
x_v+x_(v+e_1)+x_(v+e_2)=0,
```

distinct site signs are pairwise independent.  Frobenius gives

```text
X_0 X_(2^k e_1) X_(2^k e_2)=1                       (32)
```

for every `k`.  Hence the separated third cumulant is one while every
proper cumulant is zero.  This is a stationary algebraic `Z^2` action, not
the target `Z`-automorphism; its role is to test translation identities,
positivity, and connected-diagram arguments.  It passes all of them.

### 7.4 Moving Bernoulli graph-origin test

In the moving-partition Bernoulli construction from R-017, the three
standard sign processes satisfy

```text
Z_j=X_j Y_j N_j,       E N_j=rho,                    (33)
```

with `X,Y,N` independent iid processes.  Thus the three process algebras
are pairwise independent and

```text
kappa(X_j,Y_j,Z_j)=rho.                               (34)
```

For different `j`, the error signs `N_j` are independent, so translating
and multiplying many bad edges need not create a connected lower-order
error cumulant.  This model uses actual internal hyperpowers of one fixed
Bernoulli automorphism and satisfies all translation and product-cumulant
identities.  Its deliberate defect is that the tested partition moves with
the stage.  It therefore rules out a cumulant argument which uses only the
formal identities while losing fixed-observable provenance.

## 8. Consequences for an order induction

Moment-cumulant inversion proves the following equivalence but no induction:

```text
mixing through order r
<=> every separated mixed cumulant of orders 2,...,r vanishes. (35)
```

Assuming vanishing through order `r` leaves the order-`r+1` cumulant as a
new algebraically independent connected coefficient.  The positive laws
(25) and the polynomial shares (29)--(31) realize exactly that pattern for
every finite `r+1`.  The product-cumulant formula can move the coefficient
into covariances or cumulants of block products, but those blocks depend on
the separated tuple.  Analytic generating functions and polarization only
re-encode the same coefficient.

Accordingly, the strongest surviving cumulant formulation of the desired
step is:

> Prove that a connected cumulant carried by fixed observables at arbitrary
> pairwise-separated powers of one mixing automorphism cannot remain a pure
> top-order interaction.

Without an additional fixed-observable graph-origin identity, this is the
original minimal-failed-order assertion.  General cumulant algebra,
positivity, Leonov--Shiryaev connectivity, repetitions, and local analytic
generating functions do not provide that identity.
