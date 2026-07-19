# R-608: a mixing zero-entropy pressure cusp from tower painting

**Status:** completed/registered counterexample and R-603 correction
(2026-07-15 UTC).

## 0. Verdict

The proposed universal zero-slope theorem is false.  In fact the failure is
maximal and does not require a transformation which fails multiple mixing.

> **Pressure-cusp theorem.**  There is a stationary fair sign process
> `(K_t)_(t in Z)` such that
>
> 1. its two-sided shift is invertible, mixing of all orders, and has
>    Kolmogorov--Sinai entropy zero;
> 2. every finite Walsh coefficient is nonnegative,
>
>    ```text
>    E product_(t in F) K_t >= 0                 (F finite);       (0.1)
>    ```
>
> 3. for every `theta>0`,
>
>    ```text
>    lim_(N->infinity) 1/N log E exp(theta sum_(t=0)^(N-1)K_t)
>      =theta.                                                   (0.2)
>    ```

Thus the limiting pressure has right derivative one at the origin although
`E K_0=0` and every finite-volume log moment-generating function has
derivative zero there.

The independent-product potential occurring in R-603 behaves identically.
For every fixed `r>=1`, take `r` independent copies of the process and put

```text
V_t=product_(i=1)^r K_t^i.                            (0.3)
```

Then `V_t` is centered, takes values in `{ -1,1 }`, and

```text
lim_(N->infinity) 1/N log E exp(theta sum_(t<N)V_t)=theta
                                                       (theta>0). (0.4)
```

Independence raises a subexponential island probability to a fixed power;
it does not turn that probability into an exponential one.  Consequently
the entropy-pressure inequality proved in R-603 remains correct, but its
proposed universal zero-slope hypothesis (ESS) is false.  This example is
mixing of all orders, so it is not a counterexample to Rokhlin multiple
mixing and gives no bad separated row.  It shows that a pressure cusp is a
one-way necessary signature in R-603, not a signature specific to failure
of multiple mixing.

All logarithms are natural.

---

## 1. An exact invertible mixing zero-entropy base

The construction can start from any nonatomic aperiodic probability
automorphism.  To remove any existence ambiguity, fix the following
classical staircase rank-one automorphism `T`.

Start with a column of height `h_0=1`.  At stage `n>=0`, cut the current
column into

```text
r_n=n+2                                                   (1.1)
```

equal subcolumns, put

```text
s_(n,j)=j                    (0<=j<r_n)                   (1.2)
```

spacers over subcolumn `j`, and stack from left to right.  Hence

```text
h_(n+1)=(n+2)h_n+(n+2)(n+1)/2.                           (1.3)
```

If the initial width is `w_0`, then

```text
w_n=w_0/(n+1)!,
mu(C_(n+1))-mu(C_n)=w_0/(2n!).                           (1.4)
```

Choose

```text
w_0=(1+e/2)^(-1).                                        (1.5)
```

The limiting cutting-and-stacking space then has measure one.  The map is
invertible modulo the null set of tops and limiting boundaries.  Moreover

```text
h_n>=(n+1)!,
r_n^2/h_n<=(n+2)^2/(n+1)! -> 0.                         (1.6)
```

This is a linear polynomial staircase with restricted growth.  The
polynomial-staircase theorem makes it mixing; see Creutz--Silva,
[Mixing on Rank-One Transformations](https://arxiv.org/abs/math/0603553).
Every probability rank-one automorphism has entropy zero.  Finally, a
mixing rank-one automorphism is mixing of every order by Ryzhikov,
[Mixing, rank, and minimal self-joining of actions with an invariant
measure](https://doi.org/10.1070/SM1993v075n02ABEH003391).  Thus this one
explicit `T` supplies all the dynamical properties used below.

Only the ordinary Rokhlin lemma is needed for the painting.  The staircase
parameters are included to make clear that no periodic model, odometer, or
positive-entropy refresh is hidden in the base.

## 2. A fixed fair painting with coherent runs at every length

The next lemma is independent of rank one.

### Lemma 2.1 (all-scale solid-run painting)

Let `T` be any nonatomic aperiodic probability automorphism.  There is a
measurable set `C` of measure `1/2` such that, for every `N>=1`,

```text
mu(intersection_(t=0)^(N-1) T^(-t)C)
  >=q_N:=1/[8N(N+1)].                                   (2.1)
```

#### Proof

Put

```text
delta_N=1/[4N(N+1)],       beta_N=delta_N/(2N)
       =1/[8N^2(N+1)].                                      (2.2)
```

For each `N`, the Rokhlin lemma gives a tower of height `2N` whose union
has measure greater than `1/2`.  Its base therefore has measure greater
than `1/(4N)`.  By nonatomicity choose a subset `B_N` of that base with
measure exactly `beta_N`.  The levels

```text
B_N,TB_N,...,T^(2N-1)B_N                                  (2.3)
```

are disjoint and their union `A_N` has measure `delta_N`.
Let

```text
A=union_(N>=1) A_N.                                       (2.4)
```

The towers for different values of `N` need not be disjoint.  The union
bound and telescoping series give

```text
mu(A)<=sum_(N>=1)delta_N=1/4.                             (2.5)
```

Extend `A` to a measurable set `C` of measure exactly `1/2`.  This is
possible by nonatomicity.  For fixed `N`, define

```text
E_N=union_(j=0)^(N-1)T^jB_N.                              (2.6)
```

If `x=T^j b` lies in `E_N` and `0<=t<N`, then
`0<=j+t<=2N-2`; hence `T^t x` lies in `A_N subset C`.  The levels in
(2.6) are disjoint, so

```text
mu(E_N)=N beta_N=1/[8N(N+1)]=q_N.                        (2.7)
```

This proves (2.1).  QED.

The quantifiers are important.  There is one tower for every integer
`N`, all towers are chosen once, and the fixed observable below uses their
single countable union.  Therefore (2.1) holds for every `N`, not just for
a subsequence.  Cross-scale overlaps only decrease the union-bound cost;
they cannot damage any already-painted solid run.

Put

```text
G(x)=2 1_C(x)-1,             G_t=G o T^t.               (2.8)
```

This is a fair sign because `mu(C)=1/2`.  The event `E_N` makes
`G_0=...=G_(N-1)=1`, so

```text
P(G_[0,N)=1^N)>=q_N=exp(-O(log N)).                      (2.9)
```

For `theta>0`, boundedness and (2.9) give the two-sided sandwich

```text
theta+log q_N/N
 <= 1/N log E exp(theta sum_(t<N)G_t)
 <= theta.                                               (2.10)
```

Thus even the fair process `G` has limiting right pressure `theta`.
It is a binary factor of `T`, so it is mixing of all orders and has zero
entropy.  The next step adds exact global Walsh positivity.

## 3. The fair zero-entropy Fourier square

Take two independent copies `(x,y)` of the staircase system and define

```text
K_t=G(T^t x)G(T^t y).                                    (3.1)
```

The process is fair since `E K_0=(E G_0)^2=0`.  For every finite
`F subset Z`, independence gives the exact identity

```text
E product_(t in F)K_t
  =[E product_(t in F)G_t]^2>=0.                         (3.2)
```

This is the desired global nonnegative-Walsh property, with no limiting
qualification and no entropy-bearing noise.  The Cartesian square
`T times T` is invertible, zero entropy, and mixing of all orders, and these
properties pass to the two-sided sign factor.

On `E_N times E_N`, all the `K_t`, `0<=t<N`, equal one.  Its probability
is at least `q_N^2`.  Since always `sum_(t<N)K_t<=N`,

```text
theta+2log q_N/N
 <=1/N log E exp(theta sum_(t<N)K_t)
 <=theta.                                               (3.3)
```

Because `log q_N= -log(8N(N+1))=o(N)`, (3.3) proves (0.2), including
the ordinary limit rather than only a liminf.  For `theta<0`, Jensen's
inequality gives

```text
1<=E exp(theta sum_(t<N)K_t),                         (3.4)
```

so the lower pressure is nonnegative on the left of zero.  Hence every
left difference quotient is nonpositive, whereas the right difference
quotient is one.  This is a genuine one-sided corner at the origin even
though no formula for all negative `theta` is needed.

Let `nu` be the law of `(K_t)_(t in Z)` on `{ -1,1 }^Z`.  The two-sided
shift on this path space is itself invertible.  It is mixing of all orders
and has entropy zero because it is a factor of `T times T`.  Thus all
claims concern a genuine stationary finite-alphabet process, not merely a
measurable observable on an unspecified nonmixing model.

## 4. Independent product potentials do not repair the cusp

Let `K^1,...,K^r` be independent processes with law `nu` and take the
one-site centered functions

```text
f_i(k)=k,                    E_nu f_i(K_0)=0.            (4.1)
```

For the R-603 potential

```text
V_t=product_(i=1)^r f_i(K_t^i)                           (4.2)
```

we have `E V_t=product_i E K_t^i=0` and `V_t<=1`.  On the independent
event

```text
(E_N times E_N)^r,                                      (4.3)
```

all `r` copies of `K` equal one throughout `[0,N)`.  This event has
probability `q_N^(2r)`.  Therefore

```text
theta+2r log q_N/N
 <=1/N log E exp(theta sum_(t<N)V_t)
 <=theta,                                               (4.4)
```

which proves (0.4).

This is the entire independence ledger: multiplying a probability
`exp(-o(N))` a fixed number of times still gives `exp(-o(N))`.  Neither
zero entropy nor independent roles provides an exponential concentration
rate.  The example works for every fixed arity `r`, and already its base
sign has the stronger property (0.1).

### Consequence for R-603

R-603 Theorem 3.1 proves the implication

```text
uniform separated top bias rho
   => lower product pressure at least theta rho.         (4.5)
```

Nothing here challenges that Gibbs/relative-entropy proof.  The converse
to (4.5) was never proved and is false: the process above is mixing of all
orders, hence has no separated top defect of any order, while its product
pressure has maximal slope one.  In particular the proposed universal
entropy-scale synchronization assertion

```text
inf_(theta>0) theta^(-1) liminf_N N^(-1)log Z_N(theta)=0 (4.6)
```

fails even for a fair sign with all Walsh coefficients nonnegative.

## 5. Zero-entropy threshold rounding: correction to R-603

R-603 correctly observed that its particular iid threshold coordinate adds
Bernoulli entropy.  That implementation is not necessary.  The following
replacement validates the fair globally nonnegative-Fourier normal form
without leaving zero entropy.

> **Theorem 5.1 (zero-entropy fair Fourier-square normal form).**  Let
> `(Y,S,eta)` be a zero-entropy system, let `H:Y->[ -1,1 ]` be centered,
> and let `a_(0,j),...,a_(r-1,j)` be pairwise separating rows.  There is a
> zero-entropy extension `(Y~,S~,eta~)` and a fair sign `L` such that
>
> ```text
> E product_(i<r)L o S~^(a_(i,j))
>    ->[lim_j E product_(i<r)H o S^(a_(i,j))]^2,         (5.1)
> ```
>
> whenever the limit on the right exists, and every finite Walsh
> coefficient of `L` is nonnegative.  If `S` has any specified mixing
> orders, the extension retains them.

#### Proof

Use an independent copy `(Z,R,zeta)` of the explicit staircase in Section
1.  Since it is nonatomic, choose a measurable `U:Z->[0,1]` with uniform
law.  Define on `Y times Z`

```text
B(y,z)=2 1_{U(z)<=(1+H(y))/2}-1.                       (5.2)
```

At one time, conditional expectation over `z` gives

```text
E(B | y)=H(y),               E B=0.                    (5.3)
```

Mixing of all orders of `R` implies, for fixed thresholds
`q_0,...,q_(r-1)`,

```text
E_z product_i [2 1_{U(R^(a_(i,j))z)<=q_i}-1]
  ->product_i(2q_i-1).                                  (5.4)
```

The passage to the random thresholds
`q_i=(1+H(S^(a_(i,j))y))/2` needs a small uniformity argument.  The left
side of (5.4) changes by at most `2 sum_i|q_i-q_i'|`; the product on the
right has the same finite-dimensional Lipschitz control.  A fixed finite
grid in `[0,1]^r`, followed by all-orders mixing on that grid, therefore
makes (5.4) uniform in the threshold vector.  Integrating over `y` yields

```text
E product_i B o (S times R)^(a_(i,j))
 -E product_i H o S^(a_(i,j)) ->0.                     (5.5)
```

On two independent copies put `L=BB'`.  It is fair, and for every finite
time set `F`,

```text
E product_(t in F)L_t=[E product_(t in F)B_t]^2>=0.    (5.6)
```

Equation (5.1) follows by squaring (5.5).  Finite Cartesian products have
zero entropy, and the all-orders-mixing auxiliary cannot reduce any mixing
order already held by `S`.  QED.

The exact imported hypotheses are therefore:

1. a nonatomic zero-entropy probability automorphism `R` mixing of all
   orders;
2. a uniform measurable coordinate on its standard Lebesgue space; and
3. pairwise separation of the finitely many row times.

The staircase (1.1)--(1.3), the polynomial-staircase mixing theorem, and
Ryzhikov's rank-one multiple-mixing theorem supply item 1 explicitly.
No iid process and no positive entropy are used.

The direct process in Sections 2--3 also shows that this stronger normal
form cannot imply zero pressure slope: fair rounding and the Fourier square
preserve subexponential coherent islands.

## 6. Large deviations, entropy, and the spectral ledger

For the fair Fourier-square process `K`, set

```text
A_N=N^(-1)sum_(t<N)K_t.                                (6.1)
```

Mixing and the ergodic theorem give `A_N->0` in probability and in `L^2`.
There is no conflict with

```text
P(A_N=1)>=q_N^2=1/[64N^2(N+1)^2],                      (6.2)
```

because the right side tends to zero.  It is merely subexponential, which
is exactly the scale exponential pressure detects.  For the `r`-copy
product the analogous lower bound is `q_N^(2r)`.

Let `sigma_K` be the spectral measure of the centered vector `K_0`.  Then

```text
E A_N^2
 =1/N^2 integral |1+z+...+z^(N-1)|^2 d sigma_K(z)
 >=q_N^2.                                               (6.3)
```

Mixing says the Fourier coefficients
`sigmahat_K(n)=E K_0K_n` tend to zero, so `sigma_K` has no atoms; the mean
ergodic theorem makes the left side of (6.3) tend to zero.  Neither fact
gives a decay rate.  The polynomial lower bound in (6.3) is fully
compatible with continuous spectrum.  For `V` in (4.2), independence gives

```text
E V_0V_n=(E K_0K_n)^r,                                 (6.4)
```

which still supplies no exponential concentration.

The block entropy of every finite name of this system is `o(N)` because
the ambient transformation has entropy zero.  Thus the coherent islands
are not being purchased with hidden marker entropy.  Their cost is the
polynomial tower-base mass in (2.7).

## 7. Marker, renewal, and spacer diagnostics

The sets `B_N` act as rare deterministic markers of rate

```text
beta_N=1/[8N^2(N+1)].                                  (7.1)
```

A marker starts a solid painted interval of length `2N`.  Unlike an iid
renewal construction, the markers are measurable sets inside one fixed
zero-entropy automorphism; no independent gap choices are made.  A
nondegenerate iid renewal word may also have subexponential residual-gap
tails, but its fresh gap choices generally carry positive entropy.  Tower
painting realizes the needed residual-run tail without that cost.

The staircase spacers are used only to provide an exact mixing,
zero-entropy, invertible host.  The painting lemma itself is universal for
aperiodic nonatomic hosts.  This separation is useful:

- periodic cyclic words can check the finite pressure algebra but do not
  prove mixing;
- an odometer can host the same painting but is not mixing;
- iid refreshes make mixing easy but add entropy;
- the explicit staircase plus Rokhlin painting has all required properties
  simultaneously.

## 8. Adversarial audit

The following are the points at which an apparent cusp construction most
often loses a required quantifier.

1. **One name, every scale.**  `C` is the extension of the single countable
   union (2.4).  It is not repainted when `N` changes.
2. **All `N`, not a subsequence.**  A height-`2N` tower is installed for
   each integer `N`, so the sandwich (3.3) holds for every `N`.
3. **Exact centering.**  Enlarging `A` to measure `1/2` makes `G` fair;
   independent squaring keeps `K` fair.
4. **No cross-tower disjointness assumption.**  Only levels within one
   height-`2N` tower must be disjoint.  Cross-scale overlaps are harmless.
5. **No positive entropy.**  Every coordinate is a measurable finite-valued
   factor of a finite Cartesian power of a rank-one zero-entropy map.
6. **Genuine mixing.**  Mixing comes from the explicit staircase theorem,
   not from a periodic finite approximation.  Rank-one mixing of all orders
   is imported explicitly.
7. **The ordinary limit.**  Matching upper and lower bounds in (3.3) and
   (4.4) prove a limit, hence also the requested liminf.
8. **Role independence.**  The coherent event probability is raised to
   the fixed power `r`; `2r log q_N/N` still tends to zero.
9. **Global Fourier positivity.**  Identity (3.2) holds for every finite
   set, including overlapping or nonseparated shapes.
10. **No Rokhlin counterexample claim.**  The process mixes of all orders.
    It refutes only the proposed universal pressure/concentration theorem.

## 9. Executable finite audit

`verify_r608_pressure_cusp.py` checks, with exact rational arithmetic where
possible:

1. the staircase height, width, added-mass, and restricted-growth ledgers;
2. the exact tower masses `delta_N,beta_N,q_N` and their summable union
   budget;
3. the pressure sandwiches for one sign, its Fourier square, and every
   fixed independent-product arity;
4. on a finite stationary cyclic approximation, the identity that every
   Walsh coefficient of the independent square is the square of the
   original coefficient; and
5. the polynomial event/variance lower bound and its compatibility with
   convergence to zero.

The cyclic word in item 4 is explicitly only a finite algebra checker.  The
mixing assertion belongs to the staircase theorem and the factor argument,
not to that periodic approximation.
