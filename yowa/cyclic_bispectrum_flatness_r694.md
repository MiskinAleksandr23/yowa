# R-694 — Cyclic autocorrelation flatness does not exclude bispectral spikes

## 0. Verdict

This branch does **not** produce an order descent.  It finds a sharp finite
obstruction at the first possible order, `r=3`, and extends it to every
fixed `r`.

For infinitely many odd lengths `N` there is a real centered vector

```text
f_N: Z/NZ -> [-1,1]                                      (0.1)
```

with the following simultaneous properties.

```text
R_N(0)=(N-1)/(N+1),
R_N(h)=-1/(N+1)                 for every h!=0,           (0.2)

|hat f_N(k)|^2=1/(N+1)         for every k!=0,
hat f_N(0)=0.                                             (0.3)
```

Thus the full off-zero autocorrelation profile is as small as is
algebraically possible for a centered vector, the normalized spectral
energy is exactly uniform on the `N-1` nonzero characters, and the largest
Fourier atom is `1/sqrt(N+1)`.  Nevertheless there are three shifts whose
minimum circular pair gap is `N/3` and for which

```text
(1/N) sum_x f_N(x)f_N(x+a)f_N(x+b)=(N-2)/(N+1) -> 1.     (0.4)
```

The construction is the binary trace m-sequence at even extension degree.
It is real, bounded and scalar; complex CAZAC phenomena are not needed.
Consequently no inequality depending only on the maximum Fourier atom, any
standard `L^p` flatness statistic of the power spectrum, or even the entire
two-point autocorrelation profile can force one separated triple
correlation to be small.

For every fixed `r>=3`, binary-matroid circuits give distinct shifts
`t_1,...,t_r` with all circular pair gaps at least `c_r N` and

```text
(1/N) sum_x product_j f_N(x+t_j) -> 1.                   (0.5)
```

Hence the failure is not confined to the bispectrum.

There is a second, logically separate sampling issue.  For a fixed mixing
transformation, mixing makes the **expectation** of every wrapped empirical
autocorrelation small outside a collision window.  Birkhoff's theorem also
retains any one prescribed bad row coefficient.  It does not show that the
same orbit name has all `O(L)` empirical autocorrelations small.  The
missing step is a maximal, growing-family empirical selection assertion;
its variance already contains moving four-point correlations.  First
moments, large-sieve positivity, and independent multi-sample averaging do
not give one contiguous orbit name.

The finite trace words and scale-dependent primitive Markov compilers are
hostile tests, not counterexamples to the Rokhlin conjecture.  Their period,
observable or mixing time changes with `N`.  They do not produce one fixed
twofold-mixing transformation with a persistent bad ordinary row.  The
conclusion of R-694 is therefore precise:

* the proposed deterministic Fourier bridge is false, already for triples;
* the one-name simultaneous empirical bridge is an additional unproved
  maximal assertion, even before it is asked to preserve a bad row; and
* this route supplies no fixed-observable affirmative proof under the full
  pairwise-separation quantifiers.

---

## 1. Target quantifiers and the proposed cyclic reduction

At a least failed order `r>=3`, the dynamical input would be one fixed
invertible probability-preserving transformation `T`, mixing through every
order below `r`, fixed bounded centered observables `f_1,...,f_r`, and an
ordinary sequence

```text
t(m)=(t_1(m),...,t_r(m)) in Z^r,
g_m=min_(i!=j)|t_i(m)-t_j(m)| -> infinity,              (1.1)

c_m=int product_i f_i(T^(t_i(m))x) dmu(x),
|c_m| >= rho > 0.                                       (1.2)
```

The times may be negative and interlaced.  A common translation is legal
by stationarity.  After a finite-permutation subsequence one may sort them,
but no argument below needs all gaps to have one sign.

The cyclic proposal has two required bridges.

1. For a row `t(m)`, select a long contiguous orbit name whose cyclic
   empirical two-point correlations are simultaneously small at every lag
   outside a fixed collision window, while its empirical version of (1.2)
   remains nonzero.
2. Apply a deterministic finite-cycle inequality saying that this
   autocorrelation flatness makes the selected separated `r`-correlation
   small.

Sections 2--5 disprove bridge 2 in its strongest power-spectrum form.
Sections 7--10 isolate the exact extra assertion in bridge 1.  Since bridge
2 is false, proving bridge 1 would still not complete the proposed route.

The hostile construction uses the same scalar observable in every role.
That is stronger than is needed to refute a universal deterministic
inequality.  It is not an assertion that every dynamical least-order defect
can be homogenized to one scalar name.

## 2. Exact normalized Fourier ledger

Let `G=Z/NZ`, put

```text
e_N(u)=exp(2 pi i u/N),
E_x F(x)=(1/N)sum_(x in G)F(x),                         (2.1)

hat f(k)=E_x f(x)e_N(-kx),
f(x)=sum_(k in G)hat f(k)e_N(kx).                       (2.2)
```

Then

```text
E_x |f(x)|^2=sum_k |hat f(k)|^2.                        (2.3)
```

For the conjugated autocorrelation

```text
R_f(h)=E_x f(x) overline(f(x+h)),                       (2.4)
```

one has the exact Wiener--Khinchin pair

```text
R_f(h)=sum_k |hat f(k)|^2 e_N(-kh),
|hat f(k)|^2=E_h R_f(h)e_N(kh).                         (2.5)
```

If `f` is real, conjugation in (2.4) is immaterial.  If `E f=0`, then

```text
sum_(h in G)R_f(h)=N|hat f(0)|^2=0.                     (2.6)
```

Consequently, with `delta=max_(h!=0)|R_f(h)|`,

```text
delta >= R_f(0)/(N-1).                                 (2.7)
```

This is the elementary centered Welch/simplex lower bound.  Equality
requires every off-zero correlation to be the same negative real number.

For shifts `t_1=0,t_2,...,t_r`, define the homogeneous cyclic correlation

```text
C_f(t_1,...,t_r)=E_x product_(j=1)^r f(x+t_j).          (2.8)
```

Fourier inversion gives

```text
C_f(t_1,...,t_r)
 =sum_(k_1+...+k_r=0)
    product_j hat f(k_j) e_N(sum_j k_j t_j).            (2.9)
```

Equivalently the order-`r` polyspectrum is

```text
B_r(k_1,...,k_(r-1))
 =product_(j<r)hat f(k_j) hat f(-sum_(j<r)k_j),          (2.10)
```

and (2.9) is its inverse Fourier transform.  For `r=3`, this is the usual
bispectral product

```text
B_3(k,l)=hat f(k)hat f(l)hat f(-k-l).                   (2.11)
```

A single bispectral atom is small when the Fourier atoms are small.  A
single physical correlation is a sum of `N^(r-1)` such atoms, and their
phases can align.

The honest phase-blind majorant is

```text
|C_f(t)| <= Lambda_r(hat f)
 :=sum_(k_1+...+k_r=0)product_j |hat f(k_j)|.            (2.12)
```

Two general bounds are

```text
Lambda_r(hat f)
 <= ||hat f||_1^(r-2)||hat f||_2^2
 <= N^((r-2)/2)||f||_2^r,                              (2.13)

|C_f(t)| <= ||f||_infinity^(r-2)||f||_2^2.             (2.14)
```

The first line follows by summing the final two frequencies with
Cauchy--Schwarz; the second is physical-space Hölder.  Neither decays for
a flat bounded word.  The examples below asymptotically saturate the
physical bound, showing that the absence of a better estimate is sharp and
not a defect of (2.12).

## 3. The least failed triple: an optimally flat real word

Let `q=2^d`, `N=q-1`, let `alpha` generate `F_q^*`, and let

```text
psi(z)=(-1)^Tr_(F_q/F_2)(z),
X_n=psi(alpha^n),                 n in Z/NZ.             (3.1)
```

The additive character is multiplicative with respect to addition:
`psi(u)psi(v)=psi(u+v)`.  Since the nonzero field elements are exactly the
powers of `alpha`,

```text
E_n X_n=-1/N.                                           (3.2)
```

For `h!=0`, `1+alpha^h!=0`, and therefore

```text
E_n X_nX_(n+h)
 =(1/N)sum_(z in F_q^*)psi((1+alpha^h)z)
 =-1/N.                                                 (3.3)
```

More generally, for any shifts `s_1,...,s_j`,

```text
E_n product_i X_(n+s_i)
 = 1       if sum_i alpha^(s_i)=0,
   -1/N    otherwise.                                  (3.4)
```

For even `d`, the field contains `F_4`.  Put

```text
a=N/3,                    b=2N/3.                       (3.5)
```

Then `omega=alpha^(N/3)` is a nontrivial cube root of one and, in
characteristic two,

```text
1+omega+omega^2=0.                                     (3.6)
```

Thus

```text
X_n X_(n+a) X_(n+b)=1              for every n,         (3.7)
```

and the three circular pair gaps are all exactly `N/3`.  This already
meets the full pairwise-separation requirement as `d` runs through the even
integers.

Center and scale without leaving the real unit ball:

```text
f_n=(X_n+1/N)/(1+1/N)=(NX_n+1)/(N+1).                  (3.8)
```

Then `E f=0`, `f_n` equals `1` or `-(N-1)/(N+1)`, and direct expansion of
(3.2)--(3.7) gives

```text
R_f(0)=(N-1)/(N+1),
R_f(h)=-1/(N+1)                     (h!=0),              (3.9)

C_f(0,N/3,2N/3)=(N-2)/(N+1).                            (3.10)
```

Equation (3.9) is equality in (2.7).  Applying (2.5),

```text
hat f(0)=0,
|hat f(k)|^2=1/(N+1)                 (k!=0).             (3.11)
```

After normalization by the variance, the spectral energy weights are

```text
w_k=|hat f(k)|^2/R_f(0)=1/(N-1),      k!=0.              (3.12)
```

Hence, for every `1<p<infinity`,

```text
||w||_p=(N-1)^(1/p-1),
||w||_infinity=1/(N-1),
sum_k w_k^2=1/(N-1),                                  (3.13)
```

while

```text
max_k|hat f(k)|=1/sqrt(N+1).                            (3.14)
```

All standard power-spectrum flatness measures are therefore at their
uniform optimum, but (3.10) tends to one.

### The sharp envelope consequence

Let `A_N(delta,v)` be the supremum of a separated triple coefficient over
real centered `f:G->[-1,1]` with `R_f(0)>=v` and
`max_(h!=0)|R_f(h)|<=delta`.  Physical Hölder gives `A_N<=1`.  The trace
words give

```text
v_N=(N-1)/(N+1) ->1,
delta_N=1/(N+1) ->0,
A_N(delta_N,v_N)>=(N-2)/(N+1) ->1.                     (3.15)
```

Thus the optimal universal asymptotic upper bound remains one even at the
smallest autocorrelation scale permitted by centering.  Any claimed
flatness-to-bispectrum inequality whose right side tends to zero is false.

## 4. Every fixed order: separated binary circuits

The same trace word gives an all-`r` obstruction.  Choose distinct nonzero
field elements

```text
v_j=alpha^(t_j),              j=1,...,r,                (4.1)
```

which form a binary circuit:

```text
sum_(j=1)^r v_j=0,
sum_(j in A)v_j !=0       for every nonempty proper A.  (4.2)
```

Equation (3.4) then says that the raw full correlation is one, while every
nonempty proper subcorrelation is `-1/N`.

Put `c=1/N` and first use the unscaled centered word `g=X+c`.  Expanding
over all subsets and using (4.2) gives the exact formula

```text
E_n product_(j=1)^r g_(n+t_j)
 =1+c^r-c((1+c)^r-1-c^r).                              (4.3)
```

For the unit-ball word `f=g/(1+c)`,

```text
C_f(t_1,...,t_r)
 =[1+c^r-c((1+c)^r-1-c^r)]/(1+c)^r ->1                (4.4)
```

for every fixed `r`.  At `r=3`, (4.4) reduces to (3.10).

### Lemma 4.1 (circuits with all circular gaps linear in `N`)

Fix `r>=3` and a constant

```text
0<c_r<1/(2 binom(r,2)).                                (4.5)
```

For all sufficiently large `q=2^d` with `d>=r-1`, there is a circuit
(4.1)--(4.2) satisfying

```text
min_(i!=j)||t_i-t_j||_(Z/NZ) > c_r N.                  (4.6)
```

**Proof.** Fix `v_1=1`.  Choose an ordered linearly independent extension
`v_2,...,v_(r-1)` and put `v_r=sum_(j<r)v_j`.  Independence makes the full
set a circuit.  The number of extensions is

```text
T_q=product_(j=1)^(r-2)(q-2^j).                        (4.7)
```

For an integer `K<N/2`, let

```text
H_K={alpha^s: ||s||_(Z/NZ)<=K},       |H_K|=2K+1.       (4.8)
```

A bad pair has `v_i/v_j in H_K`.  For each unordered pair and each fixed
element of `H_K`, this vector equation leaves at most `r-3` freely chosen
field elements and hence at most `q^(r-3)` ordered tuples.  The same count
holds when one member is `v_r`: solve
`sum_(j<r)v_j=h v_i` for one of the other variables.  The `r=3` case has
at most one solution and is the same bound.  Therefore the number of bad
extensions is at most

```text
binom(r,2)(2K+1)q^(r-3).                               (4.9)
```

With `K=floor(c_r N)`, (4.7) divided by `q^(r-2)` tends to one, whereas
(4.9) divided by `q^(r-2)` tends to
`2c_r binom(r,2)<1`.  A good extension exists.  This proves (4.6).  `QED`

Thus (4.4) holds along genuinely pairwise-separated `r`-tuples, not only
along positive ordered gaps or an arithmetic progression.  The shifts are
distinct modulo `N`, all forward and backward wrap gaps are large, and `r`
is fixed before `N` tends to infinity.

## 5. Why power-spectrum norms cannot repair the inequality

The power spectrum records only `|hat f(k)|`.  The physical coefficient
(2.9) depends on products of Fourier phases on the zero-sum hyperplane.
For the trace words those phases satisfy enough additive relations for
`N^(r-1)` small polyspectral atoms to add coherently at a circuit shift.

For example, every nonzero Fourier amplitude in (3.11) is
`1/sqrt(N+1)`, so a nonzero triple bispectral atom has size
`(N+1)^(-3/2)`.  This does not prevent their inverse transform from being
`1-O(1/N)`.

The obstruction covers each of the proposed inputs.

* **Maximum atom:** (3.14) tends to zero.
* **Spectral `L^p` flatness:** the normalized weights have the exact uniform
  values (3.12)--(3.13).
* **Full autocorrelation profile:** (3.9) is not merely small; it is the
  unique constant profile attaining the lower bound (2.7).
* **Large sieve/Parseval:** these control averages such as
  `E_h|R(h)|^2=sum_k|hat f(k)|^4`.  The trace word minimizes that energy but
  retains the spike.
* **Higher fixed order:** Lemma 4.1 and (4.4) give the same failure for
  every fixed `r`.

The only always-valid bound of the requested type is therefore the
nondecaying physical bound (2.14), asymptotically sharp on this family.
Additional information must constrain Fourier phases or genuine higher
moments; it cannot be encoded solely in two-point data.

## 6. Mandatory finite stresses

### 6.1 Cyclic difference sets and Legendre words

For an odd prime `p`, let `L(x)` be the quadratic character, with `L(0)=0`.
Then

```text
sum_x L(x)=0,
(1/p)sum_x L(x)L(x+h)=-1/p             (h!=0).          (6.1)
```

This is another optimal simplex/difference-set power profile.  For distinct
`0,a,b`, however,

```text
|sum_x L(x)L(x+a)L(x+b)| <= 2 sqrt(p),                 (6.2)
```

by the degree-three character-sum bound.  More generally a fixed product
with distinct roots is `O_r(sqrt(p))`.  Thus Legendre words happen to have
small separated higher correlations.  Comparing (6.2) with the trace
identity (3.7) proves that pair flatness alone is not the cause; the missing
datum is higher phase arithmetic.

The trace support itself is a cyclic two-level difference-set/LFSR object,
but it respects the required real bounded/sign constraint (up to the exact
centering (3.8)).

### 6.2 Complex CAZAC stress and realification

For an odd prime `p`, the quadratic phase

```text
z_n=e_p(n^2)                                               (6.3)
```

has perfect conjugated off-zero autocorrelation.  Its parallelogram product

```text
z_n overline(z_(n+a)) overline(z_(n+b)) z_(n+a+b)
 =e_p(2ab)                                                (6.4)
```

is pointwise constant.  Centering changes (6.4) by `O(p^(-1/2))` because
the quadratic Gauss mean has modulus `p^(-1/2)`.  Complex conjugates can be
expanded into finitely many correlations of the real and imaginary parts,
so at least one real vector-valued fourth-order coefficient survives.
This is the familiar CAZAC phase-blindness stress.  The scalar real trace
construction is stronger because it already spikes at order three.

### 6.3 Bernoulli words

For an iid fair sign word of length `N`, changing one letter alters a fixed
cyclic autocorrelation by at most `4/N`.  McDiarmid's inequality gives

```text
Pr(|R_word(h)|>=u) <= 2 exp(-Nu^2/8),                   (6.5)
```

and a union bound gives

```text
max_(h!=0)|R_word(h)|=O_P(sqrt(log N/N)).               (6.6)
```

A fixed separated triple is also small with overwhelming probability.
Thus Bernoulli sampling supplies the desired empirical flatness because it
has concentration far stronger than qualitative twofold mixing.  It does
not justify transferring (6.6) to an arbitrary mixing transformation.
The trace words also show that even the stronger flatness `O(1/N)` is
combinatorially compatible with a unit triple spike.

## 7. What ordinary mixing gives for one wrapped orbit name

Fix one bounded centered complex observable `f` of a mixing `T` and write

```text
R(h)=int f(x)overline(f(T^h x))dmu(x).                  (7.1)
```

For a length-`L` contiguous name

```text
w_j(x)=f(T^j x),                    0<=j<L,             (7.2)
```

define its cyclic empirical autocorrelation

```text
A_(L,h)(x)=(1/L)sum_(j=0)^(L-1)
 w_j(x) overline(w_((j+h) mod L)(x)).                   (7.3)
```

Splitting the sum at `L-h` gives the exact expectation

```text
int A_(L,h)dmu
 =(1-h/L)R(h)+(h/L)R(h-L),          0<=h<L.             (7.4)
```

Given `epsilon>0`, ordinary twofold mixing gives one fixed threshold `K`
such that

```text
|R(n)|<=epsilon                 whenever |n|>=K.        (7.5)
```

Therefore

```text
|int A_(L,h)dmu|<=epsilon       for K<=h<=L-K.          (7.6)
```

This is uniform over the growing middle range and uses both tails in
(7.4).  It correctly handles negative wrap lags; replacing (7.4) by only
`R(h)` would be an error.

Equation (7.6) is an expectation statement.  It does not imply

```text
mu{max_(K<=h<=L-K)|A_(L,h)|<=o(1)}>0.                  (7.7)
```

The logical gap is already visible abstractly.  If a random character
`w_j=e_L(Jj)` has uniform random frequency `J`, then every off-zero
`E_J A_(L,h)` is zero, while `|A_(L,h)|=1` for every individual word and
every `h`.  This character mixture is not a mixing fixed process; it is a
countermodel only to the inference from the first moments (7.6) to (7.7).

### 7.1 The variance is a moving four-point object

Even without cyclic wrap, put

```text
F_h=f overline(f o T^h),
tilde A_(Q,h)=Q^(-1)sum_(j<Q)F_h o T^j.                 (7.8)
```

Then

```text
int |tilde A_(Q,h)-R(h)|^2 dmu
 =Q^(-2)sum_(|u|<Q)(Q-|u|)
   [<F_h,F_h o T^u>-|R(h)|^2],                         (7.9)
```

with the usual conjugation in the complex inner product.  For each fixed
`h`, `F_h` is a fixed observable and ergodicity makes (7.9) tend to zero.
In (7.7), however, `h` ranges up to `L` while the averaging length is also
`L`.  The functions `F_h` move, and (7.9) consists of four-point
correlations of `f`.  Qualitative twofold mixing supplies neither a rate
uniform in `h` nor the summable tail needed for a union bound over `L`
lags.

This is the first exact simultaneous-empirical assertion in the route.  It
is stronger than the expectation-level consequence of mixing and is not a
rephrasing of Birkhoff's theorem.

## 8. Retaining one prescribed bad row

For a fixed row, retaining its coefficient is the easy part.  After a
common translation and a fixed role permutation, suppose

```text
0=t_1<=...<=t_r=D.                                     (8.1)
```

Let

```text
F_t(x)=product_i f_i(T^(t_i)x),
B_(Q,t)(x)=Q^(-1)sum_(j=0)^(Q-1)F_t(T^j x).             (8.2)
```

Mixing implies ergodicity, so for this fixed row the mean ergodic theorem
gives

```text
B_(Q,t) -> int F_t dmu=c_t                in L^2(mu).   (8.3)
```

The length `Q` may be chosen after the row.  This does not replace an
ordinary bad-row limit by a Cesaro limit: stationarity makes the expectation
of every summand in (8.2) exactly `c_t`.  The average is only a device for
selecting a finite representative name.

To put (8.2) into a length-`L` cyclic name, take `L` much larger than `D`
and either discard the boundary or wrap.  At most `D` starting positions
cross an endpoint after the normalization (8.1), so the error is

```text
O(D/L) product_i||f_i||_infinity.                       (8.4)
```

Choosing `L/D -> infinity` makes it negligible.  If the original times are
negative or interlaced, the common translation and finite role permutation
used in (8.1) preserve every absolute pair gap and the coefficient.  For
cyclic pair gaps one also requires `L-D>=K`; then both an original
difference and its wrap complement remain outside the collision window.

Thus one can make the bad empirical event have measure tending to one for
each frozen row.  What is missing is proof that it intersects the all-lag
flat event (7.7).  Small signed expectations of every `A_(L,h)` do not give
positive measure for that intersection.

## 9. Multi-sample averaging and why it is not one orbit name

Take `Q` independent base points `x_1,...,x_Q`.  For a fixed finite `L`,
Hoeffding applied across the sample index gives, with
`Q=O(epsilon^(-2)log L)`, simultaneous concentration of

```text
Q^(-1)sum_s A_(L,h)(x_s)                               (9.1)
```

for all `h`, and simultaneous concentration of the averaged bad-row
statistic.  Hence a finite **multiset** of orbit names with flat aggregate
two-point data and retained aggregate bad coefficient always exists.

This does not select one member of the multiset.  Convex cancellation can
make every coordinate of the average small even when every constituent has
a large coordinate, as the random-character example shows.

Interlacing the samples into a word by

```text
W_(s+Qj)=w_j(x_s)                                      (9.2)
```

makes shifts divisible by `Q` reproduce (9.1), but it is not a contiguous
name of the original `T`.  Other shifts mix lanes and need additional
control.  A Rokhlin or Markov compiler can realize such a finite artificial
word only by changing the observable/system or by introducing a
row-dependent reader.  That loses the fixed-observable quantifier.

Large-sieve and spectral convexity arguments have the same limitation:
they control an aggregate periodogram, not the existence of one source
point carrying all the required inequalities and the bad statistic.

## 10. Primitive one-shape compiler and the fixed-system wall

The trace word can occur with positive probability inside a primitive
finite-state Markov chain.  On `Z/NZ`, let

```text
P(i,j)=(1-eta)1_{j=i+1 mod N}+eta/N,      0<eta<1.      (10.1)
```

Every entry is positive and the uniform law is stationary, so the
two-sided chain is mixing of all finite orders.  Output the trace label of
the current state.  A run of deterministic edges of length `N-1` has
positive probability and its cyclic empirical word is exactly the
m-sequence, including (3.9)--(3.10).

The transition powers are

```text
P^h=(1-eta)^h S^h+(1-(1-eta)^h)J,                      (10.2)
```

where `S` is cyclic increment and `J` is uniform refresh.  For the centered
output,

```text
Corr(h)=(1-eta)^h R_trace(h mod N).                     (10.3)
```

Choosing `eta N` small preserves the finite triple row and the long trace
run, but creates a mixing time much larger than `N`; in particular the lag
`N` correlation remains large.  The row therefore lies before the chain's
qualitative mixing threshold at the relevant accuracy.

Letting `N` grow changes the state space, output and mixing time.  A
countable regenerative compiler can contain rare trace excursions of
unbounded lengths in one mixing process, but positive recurrence forces
the stationary mass of longer excursion types to vanish.  It can supply
rare finite words, not a nonvanishing ordinary bad-row coefficient of one
fixed bounded observable.

Conversely, a fixed primitive finite-state compiler has one fixed mixing
rate and is mixing of all orders, so every genuinely separated fixed-
observable correlation eventually vanishes.  Primitive one-shape
compilers therefore certify finite compatibility and expose the quantifier
exchange; they do not give a dynamical counterexample.

## 11. Singular Gaussian, slow-tower, and fixed-observable stresses

### 11.1 Singular Rajchman Gaussian signs

Let `(G_n)` be a centered stationary Gaussian process whose spectral
measure is singular Rajchman.  Its covariance `rho(h)` tends to zero, even
though the spectral measure need not have an `L^p` density.  For any two
finite clusters whose mutual gaps escape, every cross-covariance tends to
zero, so the joint Gaussian law tends to the product law.  The Gaussian
shift is therefore mixing of all finite orders.

For `X_n=sign(G_n)`,

```text
E X_0X_h=(2/pi)arcsin(rho(h)) ->0,                      (11.1)
```

all odd centered sign moments vanish by global sign symmetry, and the sign
factor remains mixing of all orders.  Thus singularity of the spectrum and
the absence of a spectral-density flatness rate do not create the desired
bispectral spike.  They do show why an empirical `L^p` density estimate is
not a consequence of qualitative mixing.

### 11.2 Slow and rank-one towers

In a slow mixing or rank-one presentation, long tower names can contain
large repeated blocks and scale-tied periodogram peaks.  Twofold mixing
still gives (7.5) for the fixed observable, but it gives no quantitative
control of the moving four-point ledger (7.9).  Choosing a tower/sample
height first and then invoking a mixing threshold for a block observable
whose radius grows with that height reverses the legal quantifier order.

No rank-one counterexample to the universal multiple-mixing implication is
claimed here.  The stress has the narrower rigorous role of invalidating
any proof that inserts an unproved uniform empirical law or a rate-based
union bound into qualitative mixing.

## 12. Quantifier audit

The legal and illegal orders in the cyclic route are as follows.

```text
LEGAL EXPECTATION ORDER
  fix T and f
  -> fix epsilon
  -> choose the twofold-mixing threshold K
  -> choose L and any h in [K,L-K]
  -> use the exact two-tail formula (7.4).

LEGAL BAD-ROW SAMPLING ORDER
  fix a row t(m)
  -> form its fixed observable F_t
  -> choose L after its diameter and Birkhoff error
  -> select a name retaining c_m.

UNLICENSED SIMULTANEOUS ORDER
  let the number of lags grow with L
  -> treat all F_h, h<=L, as one fixed mixing test family
  -> union-bound without a uniform variance/rate
  -> assert intersection with the bad-name event.
                                                               (12.1)
```

For the original arbitrary row:

* all absolute differences, not just consecutive positive gaps, must tend
  to infinity;
* common translation handles negative times, and a finite-permutation
  subsequence handles interlacing;
* `L` must dominate the full row diameter, not only its minimum gap;
* wrapped pair estimates require both `h` and `L-h` beyond `K`;
* boundary error is `O(D/L)` and must be sent to zero after the row is
  frozen;
* Birkhoff averaging is internal finite-name selection and cannot replace
  the ordinary limit in the row parameter `m`; and
* neither an `N`-dependent word nor an `N`-dependent primitive compiler is
  one fixed transformation/observable.

The trace circuits pass all finite circular pair-separation conditions.
Their only missing dynamical datum is exactly the decisive one: persistence
inside one fixed twofold-mixing `Z`-action along an ordinary infinite row.

## 13. First unresolved assertion and strength classification

The exact one-name assertion exposed by this branch can be stated as
follows.

> **Simultaneous orbit-name flatness with retention (SOFR).**  Given one
> fixed mixing `T`, fixed bounded centered observables, an accuracy
> `epsilon`, its fixed twofold collision threshold `K`, and a frozen bad
> row of diameter `D`, there are `L` arbitrarily large relative to `D+K`
> and a source point `x` such that the cyclic name both retains the row
> coefficient within `epsilon` and satisfies
> `max_(K<=h<=L-K)|A_(L,h)(x)|<=C epsilon`.

The evidence classifies SOFR precisely.

1. Its expectation-level version is true by (7.4)--(7.6).
2. Retention alone is true by (8.2)--(8.4).
3. Its independent multi-sample aggregate version is true by Hoeffding.
4. The inference from these statements to one name is false for abstract
   mixtures, as random characters show.
5. A proof by second moments would require uniform control of the moving
   four-point family (7.9), which twofold mixing does not provide.
6. Finite primitive compilers show that flat retained names are compatible
   at any one scale, but cannot make the scale escape for one fixed system
   with a nonvanishing coefficient.

SOFR is therefore an additional maximal empirical hypothesis, not a proved
consequence of qualitative mixing.  This report neither proves SOFR nor
constructs a fixed mixing counterexample to it.  Importantly, SOFR would
not repair R-694: the deterministic implication from its conclusion to a
small higher correlation is disproved by Sections 3--5.

## 14. Final status

The finite harmonic question has a complete negative answer.

```text
two-point cyclic flatness
  --X--> one separated higher correlation is small.     (14.1)
```

The failure is optimal, real, centered, scalar, all-`r`, and fully
pairwise-separated.  The first orbit-sampling assertion is isolated at
SOFR and audited through wrap-around, growing lag count, Birkhoff error,
negative/interlaced times, multi-sample averaging and primitive compilers.

No fixed-observable order descent is obtained.  The trace/LFSR and CAZAC
models do not refute the universal dynamical implication because they do
not meet its one-fixed-system ordinary-limit quantifier.  They do refute
the central finite lemma required by this proposed proof mechanism.

## 15. Reproducibility

The standard-library executable

```text
verify_r694_cyclic_bispectrum_flatness.py
```

checks the finite-field tables, every periodic pair correlation, normalized
DFT magnitudes, the maximally separated triple, circuits through order
seven, exact centered circuit moments, the Legendre and CAZAC stresses, the
primitive reset compiler, and the exact wrapped expectation formula.  It
also prints a seeded Bernoulli illustration; no theorem depends on that
floating-point sample.

Run with

```text
python3 verify_r694_cyclic_bispectrum_flatness.py
```

Frozen hashes are recorded in
`cyclic_bispectrum_flatness_r694.sha256`.
