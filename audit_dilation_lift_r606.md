# R-606: audit of the dilation lift, zero-entropy Fourier squaring, and the exact soft wall

**Status:** completed independent audit (2026-07-15 UTC).

## 0. Verdict

The finite construction in R-602 Section 6 is correct, including negative
input times, but it imports more from the R-566 normal form than its displayed
formulas restate.  The precise imported hypotheses are: a least failed order
`r>=3`, pairwise-separated rows, invertibility, mixing through every order
below `r`, a fair sign, and nonnegativity of **every** finite Walsh coefficient.
With those hypotheses in place:

1. the residue extraction and the transformation

   ```text
   S=product_(k=1)^M T^(L/k)
   ```

   are type-correct for arbitrary signed row times;
2. every nonconstant product-coordinate assignment vanishes by lower-order
   mixing, while every constant assignment is nonnegative;
3. every permuted pure typed term is nonnegative, so the simultaneous
   symmetric polarization is nonzero at each of the finitely many scales;
4. one common subsequence is selected before polarization, and threshold
   rounding followed by a Cartesian convolution square gives one sign and
   one row subsequence on which all `M` dilation coefficients are positive.

The power-sum theorem in Section 7 is also correct.  Its grouping proof
handles repeated values among the powers, and repeated algebraic roots of the
gcd are paid for by one sufficiently large Frobenius power.  At odd weight,
the gcd of the first `r` dilates is exactly one.  The trinomial identity and
the weight-five bound are exact.

There are three genuine strengthenings.

* Cyclic Cartesian roots remove both the residue extraction and the finite
  catalogue.  One fixed countable product system and one `l^1` observable
  retain **every positive integer dilation** of the original bad rows, on the
  same original subsequence.  The scale-`s` lower bound is positive but
  decays with `s`; there is no uniform lower bound over all `s`.
* The Bernoulli threshold lane can be replaced by one fixed nonatomic,
  zero-entropy transformation mixing of all orders.  Consequently, after
  Pinsker localization, the fair nonnegative-Fourier sign normal form and the
  all-dilation lift can both be kept at zero entropy.
* The six-variable soft stress in R-602 is far from sharp.  For `N`
  certificate occurrences, the exact local positivity threshold is
  `(N-1)/N`: a nonnegative-Walsh law has all singleton means `1-1/N` and zero
  complete product.  For a generic trinomial `N=6`, this is `5/6`; for the AP
  cancellation `N=4`, it is `3/4`.

None of these strengthenings proves order descent for a fixed arbitrary
`rho>0`.  In particular, there is an explicit **stationary, fair,
all-orders-mixing** process with globally nonnegative Walsh coefficients
which, for any one fixed trinomial `P`, has positive coefficients on
`P`, `P(u^2)`, and `P(u^3)` and coefficient exactly zero on the certificate
binomial.  Its common bias can be made arbitrarily close to `1/2`.  The law
depends on `P`.  Thus the exact unresolved provenance is not stationarity,
positive definiteness, all translations, or even literal mixing at every
fixed catalogue.  It is the occurrence of infinitely many moving separated
`P_m` with a uniform bias in **one fixed zero-entropy mixing source**.

No near-hard estimate is treated here as a theorem for fixed `rho`.

## 1. Exact R-566 input ledger

Let `T` be invertible.  If mixing first fails at order `r`, R-566 permits a
subsequence and a fixed sign process `(Z_n)` such that

```text
EZ_0=0,
phi(A)=E product_(t in A) Z_t >=0        (every finite A subset Z),
phi(P_m)>=rho>0,
P_m=sum_(i<r)u^(n_(i,m)),
min_(i!=j)|n_(i,m)-n_(j,m)| -> infinity.             (1.1)
```

The resulting transformation still mixes through order `r-1`.  R-566 in
fact supplies convergence of the bad coefficient to a positive number after
its convolution square.  Replacing that number by half its value and
discarding a finite prefix gives the uniform inequality in (1.1).

These facts matter separately.

* Fairness kills every one-role fiber in a product expansion.
* Mixing through all orders below `r`, not merely twofold mixing, kills every
  fiber of size `2,...,r-1`.
* Pairwise separation is what licenses that lower-order mixing after a fixed
  affine rescaling of the times.
* Global Fourier nonnegativity is used at finite, not limiting, rows.
* Invertibility makes every signed quotient time legal.

R-602 Section 6 says "work in the R-566 fair sign normal form," so these are
valid imports.  They should not be weakened to just "one mixing sign
process" and the two displayed inequalities (6.1)--(6.2).

## 2. Line-by-line audit of the finite residue lift

Fix `M` and `L=lcm(1,...,M)`.  For each role, ordinary congruence compactness
gives, on one common subsequence,

```text
n_(i,m)=Lq_(i,m)+a_i,              0<=a_i<L.          (2.1)
```

This remains true for negative `n_(i,m)`: use the Euclidean remainder in
`{0,...,L-1}`.  Moreover,

```text
|q_(i,m)-q_(j,m)| -> infinity      (i!=j),             (2.2)
```

because the residue differences are fixed and bounded.

On the `M`-fold Cartesian product, let coordinate `k` evolve by `T^(L/k)`
and put

```text
F_i=sum_(k=1)^M Z_(a_i)^(k).                            (2.3)
```

At dilation `s`, a term of

```text
E product_(i<r) S^(s q_(i,m))F_i                      (2.4)
```

is indexed by a coordinate assignment `kappa:[r]->[M]`.  Independence of
the Cartesian coordinates gives the exact factorization

```text
product_(k=1)^M
  phi(sum_(i:kappa(i)=k)
      u^(a_i+(Ls/k)q_(i,m))).                          (2.5)
```

Empty factors equal one.  If `kappa` is not constant, every nonempty fiber
has cardinality strictly below `r`.  Within a fiber its times separate by
(2.2).  Lower-order mixing sends that factor to the product of its one-site
means, hence to zero.  This proves the vanishing of **every** mixed
coordinate assignment, including assignments with more than two occupied
coordinates.  There are only finitely many assignments, so termwise limits
may be summed.

If `kappa` is constantly `k`, (2.5) is one finite Walsh coefficient and is
nonnegative at every `m`.  For `k=s`, its exponents are

```text
a_i+(Ls/s)q_(i,m)=n_(i,m),                            (2.6)
```

so that term is exactly `phi(P_m)>=rho`.  Therefore

```text
liminf_m E product_(i<r) S^(s q_(i,m))F_i >=rho
                                             (1<=s<=M). (2.7)
```

Every nonzero power of a transformation mixing through order `r-1` has the
same property.  Finite Cartesian products preserve it.  Thus `S` has all
the mixing orders needed above.  This also confirms that arbitrary signed
`q_(i,m)` cause no problem.

### 2.1 Every permuted pure term

For a role permutation `pi`, replace `F_i` at time slot `i` by `F_(pi(i))`.
A pure coordinate-`k` term is now

```text
phi(sum_(i<r)u^(a_(pi(i))+(Ls/k)q_(i,m)))>=0.          (2.8)
```

It need not equal the original bad coefficient, but it is nonnegative.
Every mixed assignment still vanishes: the moving part is indexed by the
role time `q_(i,m)`, while the permuted residue is only a fixed offset.  The
identity permutation retains the positive coordinate-`s` term.  This is
exactly the sign ledger needed for symmetrization; no exchangeability of the
original process is being assumed.

## 3. Simultaneous extraction, polarization, and threshold squaring

Let `V=span_R{F_0,...,F_(r-1)}`.  Before choosing a homogeneous observable,
pass to one further subsequence on which

```text
B_s(v_0,...,v_(r-1))
 =lim_m E product_(i<r) S^(s q_(i,m))v_i              (3.1)
```

exists for every `s<=M` and every basis tensor in `V^(tensor r)`.  There are
only finitely many such scalar sequences.  Multilinearity then defines all
of `B_s` on `V`.

Symmetrize in the arguments:

```text
bar B_s=(1/r!)sum_(pi in S_r) B_s o pi.               (3.2)
```

By (2.8), `bar B_s(F_0,...,F_(r-1))` is an average of
nonnegative limits and contains the positive identity contribution.  Hence
`bar B_s` is nonzero.  Over the reals, the polarization identity says that
the diagonal homogeneous polynomial

```text
p_s(v)=bar B_s(v,...,v)                               (3.3)
```

is nonzero.  The product `product_(s<=M)p_s` is therefore a nonzero
polynomial on the finite-dimensional real space `V`.  Choose one `H` away
from its zero set and rescale it into `[-1,1]`.  Since every `F_i` is
centered, so is `H`.

The diagonal is permutation invariant, so

```text
lim_m E product_(i<r) S^(s q_(i,m))H
  =B_s(H,...,H)=bar B_s(H,...,H)=:c_s!=0.             (3.4)
```

This is one `H`, one system, and one common subsequence for all `s<=M`.

On an iid uniform extension define a sign `G` with

```text
E(G|H)=H.                                             (3.5)
```

The row times are distinct eventually, so the auxiliary coordinates are
independent and the `G` correlation equals the `H` correlation exactly.
For two independent copies put `Z=GG'`.  For every finite `A`, not only the
selected rows,

```text
E product_(t in A)Z_t
 =[E product_(t in A)G_t]^2>=0.                       (3.6)
```

At scale `s` the limit is `c_s^2`.  Thus

```text
rho_M=(1/2)min_(s<=M)c_s^2>0                          (3.7)
```

is a valid lower bound after discarding a finite prefix.  It depends on
`M` and on the chosen polarization.  Nothing here supplies a lower bound
uniform in `M`.

This confirms the intended quantifier order in R-602.  Its prose compresses
the extraction in (3.1), but does not reverse it.

## 4. A countable cyclic-root lift: all positive dilations at once

The finite residue device is unnecessary in the nonnegative-Fourier normal
form.  For each `k>=1`, on `X^k` define

```text
R_k(x_0,...,x_(k-1))=(x_1,...,x_(k-1),T x_0).         (4.1)
```

Then

```text
R_k^k=T times ... times T.                            (4.2)
```

If a power of a transformation mixes through order `j`, the transformation
does too: pass to one of the finitely many residue classes of every role
time modulo `k` and apply order-`j` mixing to (4.2).  Hence every `R_k`
mixes through order `r-1`.  The countable product

```text
S=product_(k>=1)R_k                                   (4.3)
```

also does, first on finite-coordinate cylinder functions and then by
density.

Choose `w_k>0` with

```text
C=sum_(k>=1)w_k<infinity                              (4.4)
```

and let `Z^(k)` be the original sign on internal coordinate zero of lane
`k`.  Put

```text
H=C^(-1)sum_(k>=1)w_k Z^(k).                          (4.5)
```

The series is absolutely convergent and `|H|<=1`, `EH=0`.

For an arbitrary signed integer `t`, write its Euclidean division as

```text
t=qk+b,                    0<=b<k.                    (4.6)
```

Direct iteration of (4.1) gives

```text
Z^(k) o R_k^t = Z o T^q       on internal coordinate b. (4.7)
```

Expand the homogeneous correlation of `H` at the row
`(s n_(i,m))_(i<r)`.  An outer-lane assignment first factors over `k`.
Within lane `k`, group roles according to the residue of `s n_(i,m)` modulo
`k`.  Equation (4.7) makes the resulting term

```text
C^(-r) product_(roles i)w_(kappa(i))
 product_(k,b)
 phi(sum_(i in I_(k,b))u^(floor(s n_(i,m)/k))).       (4.8)
```

Every factor is an original Walsh coefficient and is nonnegative.  The
absolute `l^1` bound permits the countable expansion and Tonelli summation.
For the assignment sending every role to lane `k=s`, every residue is zero
and every quotient is `n_(i,m)`.  It contributes

```text
C^(-r)w_s^r phi(P_m).                                 (4.9)
```

Consequently, simultaneously for every `s>=1` and every retained `m`,

```text
E product_(i<r) H o S^(s n_(i,m))
 >=C^(-r)w_s^r rho.                                  (4.10)
```

Threshold rounding and one independent convolution square give one fixed
fair sign process with globally nonnegative Walsh coefficients and

```text
phi_new(P_m(u^s))
 >=delta_s:=C^(-2r)w_s^(2r)rho^2>0
                         (every m, every s>=1).       (4.11)
```

This uses the original `P_m` sequence and requires no new subsequence beyond
the R-566 input.  Original times may be positive or negative.  The dilation
parameter in (4.11) is a positive integer.  The decisive caveat is

```text
inf_(s>=1)delta_s=0                                   (4.12)
```

for every positive `l^1` weight sequence.  Thus (4.11) is an all-dilation
catalogue with scale-dependent soft bias, not hardening.

## 5. Countable simultaneous polarization before the sign normal form

The all-root construction also works directly in the zero-entropy typed
least-order system, without first using global Fourier positivity.

Suppose centered bounded `f_i` have a nonzero top correlation along the
separated rows.  On `T times T` put

```text
g_i=f_i tensor f_i.                                   (5.1)
```

For every role subset and every time choice,

```text
E product g_i o (T times T)^t_i
 =[E product f_i o T^t_i]^2>=0.                       (5.2)
```

Use the cyclic roots (4.1) of `T times T`, their countable product, and

```text
F_i=sum_(k>=1)w_k g_i^(k).                            (5.3)
```

Every term in every scale-`s` typed expansion factors into squares as in
(5.2).  The all-role lane `s` retains `w_s^r` times the square of the
original bad coefficient.  Permuting the typed inputs preserves the square
property.

Let `V=span{F_i}`.  There are countably many scales but only finitely many
basis tensors per scale.  A diagonal subsequence makes all their correlations
converge.  At each `s`, symmetrization gives a genuinely nonzero symmetric
form by the positive identity term.  Its diagonal is a nonzero polynomial
`p_s` on `V`.  Each zero set `{p_s=0}` is closed and nowhere dense.  The
finite-dimensional space `V` is complete, so Baire's theorem supplies one
bounded centered `h` with

```text
p_s(h)!=0                       for every s>=1.        (5.4)
```

On an independent copy replace `h` by `h tensor h`; every retained limit is
then positive.  Finite and countable products of zero-entropy systems have
zero entropy, as do their cyclic roots: from

`R_k^k=(T times T)^(times k)` one gets `h(R_k)=0`.
Therefore this entire real-observable construction stays at zero entropy.

This validates all four potentially delicate countable quantifiers:

1. countable simultaneous extraction is performed on basis tensors;
2. each symmetrized form is nonzero before Baire is invoked;
3. a countable union of polynomial zero sets cannot cover `V`;
4. the final independent square changes the ambient system to `S times S`
   and squares, rather than merely signs, every retained limit.

## 6. Zero-entropy threshold rounding and Fourier squaring

The iid Bernoulli threshold in R-566 and R-603 is convenient but not
essential.  Fix once and for all a nonatomic zero-entropy transformation
`R` which mixes of all orders, and a uniform random variable
`U:Z->[0,1]`.  A concrete choice is the time-one map of the classical
horocycle flow on a compact hyperbolic surface.  The classical flow is
mixing of all degrees (Brian Marcus, *Inventiones* 46 (1978),
[bibliographic record](https://eudml.org/doc/142560)) and has zero entropy;
the latter classical fact is also summarized in the introduction of
[Forni--Ulcigrai](https://arxiv.org/abs/1202.4986).

For a centered `H:X->[-1,1]`, define on `X times Z`

```text
G(x,z)=2 1_{U(z)<=(1+H(x))/2}-1.                     (6.1)
```

At one time, uniformity gives

```text
E(G|x)=H(x),                  EG=0.                   (6.2)
```

The auxiliary coordinates at separated times are no longer literally
independent, so an argument is required.  For `h in [-1,1]` put

```text
g_h(z)=2 1_{U(z)<=(1+h)/2}-1.                        (6.3)
```

Then

```text
int g_h=h,                 ||g_h-g_h'||_1=|h-h'|.     (6.4)
```

Approximate `H` uniformly by a finite-valued step function `H_epsilon`.
The associated threshold sign is a finite sum

```text
sum_j 1_{H_epsilon=h_j}(x)g_(h_j)(z).                (6.5)
```

Along any pairwise-separated signed tuple, all-orders mixing of `R` sends
each of the finitely many `z`-correlations in the expansion to the product
of its means.  The remaining `x` sum is exactly the `H_epsilon` correlation.
Equation (6.4) and a telescoping product bound give an error at most
`O(r epsilon)`, uniformly in the row.  Letting `epsilon` tend to zero proves

```text
E product_i G o (T times R)^(n_(i,m))
 -E product_i H o T^(n_(i,m)) ->0.                   (6.6)
```

This is a fixed-function approximation; it does not invoke mixing on a
moving threshold test.

Now take two independent copies and put `Z=GG'`.  At every finite set of
times, without taking a limit,

```text
phi_Z(A)=phi_G(A)^2>=0.                               (6.7)
```

The bad limiting coefficient is squared and survives.  Products and factors
preserve all known lower mixing orders, and

```text
h(T times R)=h(T)+h(R)=0.                             (6.8)
```

Thus a zero-entropy Pinsker-localized least-order defect admits a fair sign
normal form with global Fourier nonnegativity **without adding entropy**.
Applying this threshold to Section 5, or applying the direct root lift of
Section 4 after this normal form, gives one zero-entropy fair sign process
with all positive integer dilations retained.

This corrects the positive-entropy caveat in R-603; it does not create a new
entropy inequality.

## 7. Audit of the power-sum gcd theorem

Let

```text
P(u)=sum_(i=1)^r u^a_i,
G=gcd(P(u),P(u^2),...,P(u^r)),                        (7.1)
```

with distinct Laurent exponents.  A monomial normalization gives constant
term one and does not change the gcd up to a unit.

Let `alpha!=0` be a common root and set `z_i=alpha^a_i`.  Then

```text
sum_i z_i^k=0,                  1<=k<=r.              (7.2)
```

Group equal `z_i`.  In characteristic two, an even multiplicity vanishes
from every power sum.  Retain the `s` distinct values with odd multiplicity.
If `s>0`, the first `s` equations have coefficient matrix

```text
[z_j^k]_(1<=k,j<=s),
det=(product_j z_j)product_(j<l)(z_l+z_j)!=0.         (7.3)
```

This is a contradiction.  Therefore every equality class has even
cardinality.  If `r` is odd, that is impossible; hence there is no common
root and

```text
G=1.                                                  (7.4)
```

This root argument is enough even if an irreducible factor occurs repeatedly
in one or more dilates: a nonconstant gcd would still have a root.

For the general even-weight statement, every common root has two indices
with

```text
alpha^(a_i-a_j)=1.                                   (7.5)
```

Let `D_0` be the lcm of all nonzero pair differences.  Then every root of
`G` is a root of `1+u^D_0`, so

```text
rad(G) divides 1+u^D_0.                              (7.6)
```

If `2^N` dominates every multiplicity in `G`, the Frobenius identity gives

```text
(1+u^D_0)^(2^N)=1+u^(D_0 2^N),                       (7.7)
```

and `G` divides the right side.  This is the missing explicit repeated-root
ledger behind the phrase "after a sufficiently large Frobenius power."

At even weight, `P(1)=0`, so `1+u` divides every dilate.  Thus the odd/even
dichotomy is sharp.  The R-606 checker includes the inseparable examples

```text
1+u^2=(1+u)^2,
1+u^2+u^4=(1+u+u^2)^2,                               (7.8)
```

and confirms that the first retains a repeated common factor at weight two,
while the first three dilates of the second have gcd one at weight three.

## 8. Trinomial certificate and the sharp finite soft wall

Normalize a trinomial to

```text
P=1+x+y,                    x=u^a, y=u^b, 0<a<b.      (8.1)
```

Set

```text
Q=y^2+y(1+x)+(1+x)^2.                                (8.2)
```

Since `P=y+(1+x)`, the difference-of-cubes identity in characteristic two
gives

```text
QP=y^3+(1+x)^3.
```

Therefore

```text
P(u^3)+QP=x+x^2.                                     (8.3)
```

After expansion,

```text
Q=1+y+xy+x^2+y^2,                                   (8.4)
```

so `wt(Q)<=5`.  Equality holds unless `b=2a`, when `y` and `x^2` cancel and
`wt(Q)=3`.  Thus the endpoint character in (8.3) is a product of

```text
N=1+wt(Q) in {4,6}                                   (8.5)
```

biased syndrome occurrences: one `P(u^3)` occurrence and translated `P`
occurrences.

For arbitrary signs `D_1,...,D_N`, the pointwise inequality

```text
product_j D_j >=sum_j D_j-(N-1)                      (8.6)
```

gives

```text
E product_jD_j >=N rho-(N-1)                         (8.7)
```

when all singleton means are at least `rho`.  Consequently the certificate
forces a positive endpoint only above `5/6` in the generic case, or above
`3/4` in the AP case.  It gives no conclusion for an arbitrary fixed small
`rho`.

These thresholds are sharp even under nonnegativity of every Walsh moment.
Put probability `1/2` on the all-plus vector and probability `1/(2N)` on
each vector with exactly one negative coordinate.  For every subset `A`,

```text
E product_(j in A)D_j=1-|A|/N>=0.                    (8.8)
```

Every singleton mean is `1-1/N`, while the complete product has mean zero.
R-602's displayed density with small singleton coefficient is valid, but
(8.8) identifies the actual finite threshold.

The additional `P(u^2)` bias does not repair this local ledger.  The six
generic certificate characters are linearly independent over `F_2`, and
`P(u^2)` is independent of their span:

* `gcd(P,P(u^3))=1`: by (8.3), a common root `alpha` would satisfy
  `alpha^a=1`, but then
  `P(alpha)=1+1+alpha^b=alpha^b!=0`;
* `P(u^2)=P^2`, whose quotient by `P` is `P=1+x+y`, not a sub-sum of the
  five monomials in (8.4);
* adding `P(u^3)` cannot fix that, because `P` does not divide `P(u^3)`.

Hence the law (8.8) for the six certificate variables may be tensored with
an independent sign of mean `5/6` representing `P(u^2)`.  All selected
Walsh moments remain nonnegative, every one of the seven singleton biases is
`5/6`, and the certificate product is zero.  This is an exact finite
character law, not yet a stationary orbit law.

## 9. A literal stationary mixing stress for the whole fixed trinomial catalogue

The all-translate and positive-definite constraints still do not yield a
soft endpoint bound at one fixed catalogue.

### 9.1 Canonical primitive recurrence

For any normalized nonmonomial `R` and `0<theta<1`, there is a stationary
fair finite-register process `X^(R)` with Walsh law

```text
psi_R(A)=0                         if R does not divide A,
psi_R(Rq)=theta^wt(q).                                    (9.1)
```

One construction prescribes the syndrome

```text
E_n=C_(u^nR)(X)
```

to be iid with mean `theta`.  Given a register of length `deg R`, each of
the two next bits has positive probability.  The transition support is the
binary de Bruijn graph, which is irreducible and has a self-loop, hence is
primitive.  The stationary chain is mixing of all orders.  Haar symmetry on
the homogeneous recurrence kernel proves the zero line in (9.1), and the
iid syndrome proves the second line.  In particular all its Walsh
coefficients are nonnegative.

### 9.2 Slow mixing selector

Take independent recurrence processes

```text
X=X^(P),                 Y=X^(P(u^3)),                (9.2)
```

with the same parameter `theta`.  Let `K_n` be an independent stationary
symmetric two-state Markov chain which flips with probability
`epsilon in (0,1/2)`.  Define the literal sign

```text
Z_n=X_n if K_n=0,
Z_n=Y_n if K_n=1.                                     (9.3)
```

This is a factor of a product of primitive finite-state Markov chains, so it
is stationary and mixing of all orders.  It is fair because `X` and `Y` are
fair.

Condition on the selector pattern on a finite set `A`.  If `A_0` is sent to
`X` and `A_1` to `Y`, then

```text
E(C_A(Z)|K|_A)=psi_P(A_0)psi_(P(u^3))(A_1)>=0.        (9.4)
```

Averaging proves global Fourier nonnegativity for `Z`, and stationarity
automatically supplies every translate.

The event that `K` stays zero over an interval of length `D` has probability
`(1/2)(1-epsilon)^D`, and similarly for state one.  Retaining just the
constant-selector contributions gives

```text
phi_Z(P)       >=(1/2)(1-epsilon)^b theta,
phi_Z(P(u^2))  >=(1/2)(1-epsilon)^(2b) theta^3,
phi_Z(P(u^3))  >=(1/2)(1-epsilon)^(3b) theta.         (9.5)
```

Here `P(u^2)=P^2`, so its quotient in the `P` recurrence has weight three.
Taking `theta` close to one and then `epsilon b` small makes the minimum in
(9.5) arbitrarily close to `1/2`.

For the certificate endpoint `B=x+x^2`,

```text
psi_P(B)=0,
psi_(P(u^3))(B)=0.                                   (9.6)
```

Indeed, after removing a monomial, `B` has degree `a<b=deg P`, while
`deg P(u^3)=3b>2a`.  If the two endpoint sites select different recurrence
processes, independence and fairness make their product mean zero.  Thus

```text
phi_Z(x+x^2)=0                                        (9.7)
```

exactly.

This construction passes all translations, stationarity, positive
definiteness, global Walsh nonnegativity, literal fairness, and even
all-orders mixing.  It also includes the `P(u^2)` bias.  For every
`rho<1/2` it can realize the entire fixed-catalogue conjunction with common
bias at least `rho` and zero certificate endpoint.

Its law depends on `P`, through both recurrence registers and the selector
mixing time.  Choosing a new, more separated trinomial changes the process.
It therefore does not realize infinitely many `P_m` in one fixed source and
is not a counterexample to multiple mixing.  It proves that no inequality
which inspects only one finite catalogue at a time, even while using all its
translations and literal mixing, can close the problem.

## 10. PSD, all translations, zero entropy, and many certificates

### 10.1 Positive definiteness

For translated syndrome characters

```text
D_j=C_(u^h_jP)(Z),                    ED_j=phi(P),     (10.1)
```

the usual Gram/Bochner inequality gives

```text
(1/(N(N-1)))sum_(i!=j)
 phi((u^h_i+u^h_j)P)
 >=(N phi(P)^2-1)/(N-1).                              (10.2)
```

For large `N` the right side is positive.  But the output characters are
doubled copies of `P`; their support order rises and no fixed one is the
binomial endpoint.  Global Fourier positivity prevents cancellation among
them but supplies no upper budget.  The selector construction in Section 9
is an actual stationary probability law, so it passes every PSD matrix
formed from any finite family of translations.  Therefore no PSD-only
strengthening of (10.2) can contradict the fixed catalogue.

### 10.2 Zero entropy and Pinsker localization

Section 6 shows that the exact all-dilation conjunction may legitimately be
placed in a zero-entropy fair sign process.  This makes the obstruction
sharper, but the Pinsker algebra of that process is then the whole algebra;
Pinsker localization has no further place to move it.

Zero entropy does not make a one-site symbol, or a fixed soft syndrome,
deterministic.  It says that long blocks have sublinear new information.
The three coprime dilated syndromes recover the sign through a finite Bezout
identity at each fixed `P_m`, but the inverse boundary depends on `m` and
escapes with the diameter.  Amortizing it chooses a block much longer than
that diameter; lower-order product comparison chooses the row only after a
fixed block and requires the opposite scale order.  The all-dilation lift
does not reverse either quantifier.

The R-603 pressure inequality also does not add over dilations.  After
homogenization, every scale uses the same independent-product Birkhoff
observable

```text
V_t=product_(i<r)H(X_t^i).                            (10.3)
```

Different dilations give different graph-cluster limits and different
positive constants, but repeat the same lower-pressure ledger.  The
strongest one merely keeps the largest constant.  Adding those ledgers
would require a cross-scale product comparison not supplied by mixing,
entropy, or the root construction.

### 10.3 Infinitely many decaying dilation biases

The all-root bound (4.11) necessarily decays.  At the abstract Walsh level,
any summable sequence `delta_s>=0`, `sum_s delta_s<=1`, is compatible with
complete absence of higher catalogue moments: on independent fair
coordinates `D_s`, the density

```text
1+sum_(s>=1)delta_s D_s                               (10.4)
```

is nonnegative and has

```text
ED_s=delta_s,
E product_(s in A)D_s=0             (|A|>=2).         (10.5)
```

This is not a Laurent orbit model, but it proves that countably many
scale-dependent positive numbers alone do not approach a hard character.
The origin-sensitive overlap among all moving `P_m` remains indispensable.

### 10.4 What would actually finish the `r=3` attack

After the audited reductions, a successful soft theorem would have to use
all of the following at once:

```text
one fixed zero-entropy mixing fair sign process;
phi(A)>=0 for every finite Laurent character A;
inf_m phi(P_m(u^s))>0 for s=1,2,3 (indeed every fixed s);
P_m pairwise separated and changing with m;
all translated copies and their exact polynomial overlaps. (10.6)
```

It would need to force a nonzero coefficient on a fixed-order remote
binomial, or a fixed factor/compact component, with a bound depending only
on the three retained soft biases.  Section 9 rules out proving such a bound
uniformly one catalogue at a time.  Section 8 rules it out from the six
certificate variables alone.  Sections 10.1--10.3 rule out plain PSD,
Pinsker membership, repeated pressure, and countably many decaying biases.

No such one-source moving-catalogue theorem is proved here.  Producing a
literal model satisfying (10.6) for infinitely many `P_m` would itself give
a mixing transformation which is not mixing of order three.  The absence of
such a model is not evidence that a fixed `rho` has become near-hard.

## 11. Audit of `verify_r602_cross_scale_laurent.py`

The R-602 checker has no detected false assertion.  It correctly verifies:

* Laurent Vandermonde determinants and adjugate identities in small
  dimensions, including negative scales;
* the factorial cofactor monomial bound;
* the AP cancellation and the complete nonnegative Walsh table of the
  alternating-subgroup path stress;
* exhaustive small dilation gcds and the Frobenius-binomial divisor;
* the trinomial identity and `wt(Q)<=5`.

Its coverage is narrower than the prose under audit.  It does **not** check
the Section 6 residue identity, coordinate-assignment classification,
signed cyclic-root formula, permuted pure terms, threshold/convolution
ledger, or the finite soft law in Section 7.  Its gcd loop includes some
inseparable examples implicitly but does not name the repeated-root issue,
and it does not test the independence of `P(u^2)` from the trinomial
certificate characters.

The companion `verify_r606_dilation_lift.py` fills those finite ledgers.  It
checks:

1. signed Euclidean residues and literal positive/negative iteration of all
   cyclic roots;
2. a complete nonnegative root-lane expansion with the retained lane term;
3. threshold conditional moments, the exact `L1` threshold modulus, and
   convolution-square Walsh coefficients;
4. 847 sparse gcd catalogues, explicit repeated-root inputs, negative
   Laurent inputs, and Frobenius divisibility;
5. the trinomial identity, the generic/AP occurrence counts, character
   independence of `P(u^2)`, and the sharp `N`-variable laws;
6. the canonical recurrence/selector stationary stress, its exact zero
   endpoint, bias above `0.49` on all three dilates, and primitive de Bruijn
   support graphs;
7. the summable all-dilation singleton-bias density.

All checks pass.

## 12. Final provenance boundary

The accepted implications are

```text
least failed order
 -> R-566 fair nonnegative-Fourier sign normal form
 -> one finite-dilation lift (R-602)
 -> one all-positive-dilation cyclic-root lift (R-606)
 -> odd-weight unit gcd and bounded trinomial hard certificate. (12.1)
```

After Pinsker localization, every arrow may be kept at zero entropy by the
all-orders-mixing threshold lemma.  What does **not** follow is

```text
uniform soft bias on finitely/countably many syndrome characters
 -> near-hard joint syndrome
 -> positive remote binomial coefficient.            (12.2)
```

The exact gap is simultaneous compatibility across infinitely many moving
filters in one fixed graph-origin process.  Any future use of the dilation
catalogue must either prove a theorem exploiting that compatibility or add
a stated quantitative hypothesis, such as a uniform pressure-slope,
mixing-rate, bounded Bezout boundary, or genuine near-hardness assumption.
It may not silently replace a fixed `rho>0` by `1-o(1)`.
