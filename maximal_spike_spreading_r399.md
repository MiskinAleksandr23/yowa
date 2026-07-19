# R-399 — Nonconventional maximal inequalities and the no-spreading boundary

## 0. Outcome

Put `d=r-1` and, for fixed bounded centered functions, write

```text
c(n_1,...,n_d)
 =int f_0 product_(i=1)^d U^(n_i)f_i dmu.              (0.1)
```

Only the ordinary mixing of the one transformation is used below.  Define

```text
M=product_(i=0)^d ||f_i||_infinity,
C_j=||f_0||_2 product_(i!=j)||f_i||_infinity,          (0.2)

omega_j(L)^2
 =L^(-2) sum_(|q|<L)(L-|q|)
      |<f_j,U^qf_j>|.                                  (0.3)
```

Then `omega_j(L)->0`.  The strongest local-to-global theorem obtained in
this branch points in the opposite direction from spike spreading.

1. If `k` is any probability kernel on `Z^d` and

   ```text
   delta_j(k)=||tau_(e_j)k-k||_1,
   ```

   then

   ```text
   sup_v sum_h k(h)|c(v+h)|
    <=inf_(L>=1)[C_j omega_j(L)
             +M(L-1)delta_j(k)/2].                    (0.4)
   ```

   Thus every Reiter or Folner smoothing in one root direction tends to
   zero uniformly in the translated center.  This covers anisotropic
   shapes, signed times, and centers whose gaps grow at unrelated rates.
2. For a rectangle with side lengths `N_i`,

   ```text
   sup_v (E_(h in B)|c(v+h)|^p)^(1/p)
    <=M^(1-1/p)
       [min_j C_j omega_j(N_j)]^(1/p),  1<=p<infinity. (0.5)
   ```

   In particular every fixed-height level set has uniformly vanishing
   rectangular and Reiter density.  The estimate says nothing at
   `p=infinity`, exactly where an isolated bad value lives.
3. One-coordinate Cesaro convolutions have a uniform spectral variation
   estimate.  With

   ```text
   A_N^(j)c(v)=N^(-1)sum_(t=0)^(N-1)c(v+te_j),
   ```

   there is an explicit universal constant `C_*<=50` such that

   ```text
   sup_v V^2_(N>=1)(A_N^(j)c(v))
      <=C_* C_j||f_j||_2.                              (0.6)
   ```

   The tail variation tends to zero uniformly in `v`, with an exact
   modulus read from the spectral measure of `f_j`.  Product Cesaro
   kernels obey the analogous bound along every coordinatewise monotone
   multi-parameter chain, with constant `C_*sqrt(d)` times the Euclidean
   sum of the role bounds.
4. Neither (0.4), a strong maximal inequality, nor (0.6) sums over the
   center variable.  Replacing `sup_v` by an `ell^p(v)` norm is invalid:
   the correlation array need not lie in any prescribed `ell^p`, even in
   an all-order-mixing Gaussian system.  Large variation at each member of
   a sparse list is compatible with the same bound at every member.
5. More decisively, one fixed Bernoulli automorphism realizes an exact
   isolated higher-correlation spike.  On `d` independent sign tracks,

   ```text
   f_j=epsilon_(j,0),
   f_0=product_j epsilon_(j,a_j)
      => c(n)=1_(n=a).                                 (0.7)
   ```

   The prescribed `a` may be arbitrarily far out, signed, interlaced, and
   internally separated.  Hence no inequality depending only on the
   function norms and the height of one spike can force a fixed-height
   positive-density halo, even with literal one-`T` provenance.

Equation (0.7) is not a counterexample to multiple mixing: the functions
change when the prescribed location `a` changes.  For one fixed list of
functions, an escaping sequence of fixed-height spikes remains exactly
the open origin-sensitive issue.  The missing estimate is a Bessel or
Blum--Hanson bound for the moving products

```text
x_m=product_(i=1)^d U^(n_i(m))f_i.                    (0.8)
```

At `d=1` it is ordinary mixing.  At `d>=2` its Gram entries are
`2d`-site correlations.  Proving the required bound under only the
lower-order induction hypothesis already proves the next mixing order.

---

## 1. Root coordinates and admissible local shapes

An arbitrary labeled tuple of times is considered modulo common
translation.  Write it as

```text
(0,n_1,...,n_d) in Z^(d+1)/Z(1,...,1).                 (1.1)
```

No `n_i` is required to be positive.  After passing to one of finitely
many labeled ordering chambers, a bad row has

```text
D(n)=min_(0<=i<j<=d)|n_i-n_j| ->infinity,
n_0=0.                                                 (1.2)
```

If a local displacement `h` satisfies

```text
|h_i|+|h_j|<=D(n)/2      (i,j>=1),
|h_i|<=D(n)/2,                                       (1.3)
```

then `n+h` is still separated.  Smaller adjacent-gap inequalities keep it
in the same ordering chamber.  Hence anisotropic radii may be chosen
independently, subject only to (1.3), and may all tend to infinity along a
separated row.  Superlacunarity of the centers is irrelevant to the local
estimates, since all their constants are uniform in `n`.

The centered reduction at a least failed order is standard and finite:
expand every observable into its mean and centered part.  Terms omitting a
role are controlled by the already known lower order.  Thus (0.1), with
one fixed centered function in every role, loses no prospective failure.

## 2. Arbitrary local convolutions

### 2.1 A fiberwise spectral inequality

Let `w` be a finitely supported complex array on `Z^d`.  Split
`h=(t,h')` in root coordinate `j`.  Then, for every center `v`,

```text
|sum_h w(h)c(v+h)|
 <=C_j sum_(h')
   [sum_(s,t)conj(w(t,h'))w(s,h')
      <U^t f_j,U^s f_j>]^(1/2)                         (2.1)
```

when the nonnegative square roots of the exact quadratic forms are used.
Taking absolute values inside those forms gives the always valid estimate

```text
|sum_h w(h)c(v+h)|
 <=C_j sum_(h')
   [sum_(s,t)|w(t,h')w(s,h')|
      |<f_j,U^(s-t)f_j>|]^(1/2).                       (2.2)
```

Indeed, put

```text
P_(h')=sum_t w(t,h')U^t f_j.
```

The part of the integrand containing every role other than `j` has
`L^2` norm at most `C_j`, independently of `v,h'`.  Cauchy--Schwarz and
the triangle inequality give `C_j sum_(h')||P_(h')||_2`; expanding the
norm gives (2.1)--(2.2).  This is the exact one-`T` input.

For `B=I_1 times ... times I_d`, choose
`w(h)=psi(h)1_B(h)/|B|`, `|psi|<=1`.  Formula (2.2) gives

```text
sup_(v,|psi|<=1)
 |B|^(-1)|sum_(h in B)psi(h)c(v+h)|
 <=C_j omega_j(|I_j|).                                (2.3)
```

Choosing `psi(h)=conj(c(v+h))/|c(v+h)|` proves

```text
sup_v E_(h in B)|c(v+h)|
 <=min_j C_j omega_j(N_j).                            (2.4)
```

Mixing and centeredness make every autocorrelation in (0.3) tend to zero,
so its triangular Cesaro mean tends to zero.  No mixing rate is assumed.

### 2.2 Exact product-kernel formula

For finitely supported one-dimensional kernels `k_i`, let

```text
P_(k_i)(U)=sum_t k_i(t)U^t,
K(h)=product_i k_i(h_i).
```

Direct multiplication of the finite sums gives

```text
(K*c)(v)
 =int f_0 product_(i=1)^d
       U^(v_i)P_(k_i)(U)f_i dmu.                      (2.5)
```

Consequently

```text
|(K*c)(v)|
 <=min_j C_j ||P_(k_j)(U)f_j||_2
       product_(i!=j)||k_i||_1.                       (2.6)
```

If `sigma_(f_j)` is the spectral measure of `f_j` and
`hat k(z)=sum_t k(t)z^t`, then the factor in (2.6) is exact:

```text
||P_k(U)f_j||_2^2
 =int_T |hat k(z)|^2 dsigma_(f_j)(z)
 =sum_(s,t)conj(k(t))k(s)<U^t f_j,U^s f_j>.           (2.7)
```

For probability interval kernels, (2.5) is stronger than (2.3), since it
retains cancellation.  Formula (2.3) is stronger for maximal and level-set
questions because it permits an arbitrary phase at every lattice point.

### 2.3 Reiter kernels and arbitrary Folner shapes

Let `k>=0`, `sum k=1`, and set

```text
k_L=L^(-1)sum_(t=0)^(L-1)tau_(te_j)k.
```

Telescoping in `ell^1` gives

```text
||k-k_L||_1
 <=L^(-1)sum_(t=0)^(L-1)t delta_j(k)
 =(L-1)delta_j(k)/2.                                  (2.8)
```

On the other hand, Fubini and the one-dimensional case of (2.3) give

```text
sum_h k_L(h)|c(v+h)|
 <=C_j omega_j(L)                                     (2.9)
```

uniformly in `v` and `k`.  Bounding the error by `M||k-k_L||_1`
proves (0.4).

For a finite set `F`, take `k=1_F/|F|`.  Then

```text
delta_j(k)=|(F+e_j) triangle F|/|F|.                  (2.10)
```

Thus (0.4) applies to arbitrary shapes which are Folner in even one root
direction.  It also applies to nonnested and anisotropic sequences.  For
a complex kernel `K`, apply it to
`k=|K|/||K||_1`; the boundary condition is required of its total variation,
not merely of a cancellation-prone signed kernel.

### 2.4 Local `L^p` and level-set bounds

Since `|c|<=M`, (2.4) implies, for `1<=p<infinity`,

```text
(E_B|c(v+h)|^p)^(1/p)
 <=M^(1-1/p)[E_B|c(v+h)|]^(1/p),                      (2.11)
```

which is (0.5).  If

```text
E_eta={n:|c(n)|>=eta},
```

then

```text
sup_v |E_eta intersect (v+B)|/|B|
 <=eta^(-1)min_j C_j omega_j(N_j),                    (2.12)
```

and for every probability kernel `k`,

```text
sup_v sum_h k(h)1_(E_eta)(v+h)
 <=eta^(-1)inf_L[C_jomega_j(L)
              +M(L-1)delta_j(k)/2].                  (2.13)
```

These are quantified zero-density theorems, not a statement called
"uniformity" without a modulus.  They show that any hypothetical
fixed-height bad sequence must occupy a zero-density set for every such
smoothing.

## 3. Strong maximal functions

Let `bar omega_j(L)=sup_(N>=L)omega_j(N)`.  Since
`omega_j(N)->0`, also `bar omega_j(L)->0`.  Define the large-scale strong
maximal tail using axis-parallel rectangles:

```text
M_str,L |c|(v)
 =sup{E_(h in B)|c(v+h)|: 0 in B, max_i |I_i|>=L}.    (3.1)
```

For every rectangle in (3.1), choose a coordinate having length at least
`L`.  Formula (2.4) gives

```text
||M_str,L |c|||_infinity
 <=max_j C_j bar omega_j(L) ->0.                       (3.2)
```

With anisotropic lower bounds `|I_j|>=L_j` for every `j`, the right side
can be replaced by `min_j C_j bar omega_j(L_j)`.

The full strong maximal operator includes singleton rectangles, so

```text
M_str|c|(v)>=|c(v)|.                                  (3.3)
```

There is no contradiction between (3.2) and a point spike: the latter is
seen only at bounded scales.

For a generic counting-measure array `a`, iteration of the one-dimensional
uncentered discrete maximal inequality gives, for `1<p<infinity`,

```text
||M_str a||_(ell^p(Z^d))
 <=(2p/(p-1))^d ||a||_(ell^p(Z^d)).                   (3.4)
```

The constant is independent of sets and centers.  It is inapplicable when
`c` is not globally in `ell^p`, which qualitative mixing does not imply.
Applying (3.4) to truncations and then silently dropping the truncation
boundary would replace a local mean by a global center norm and is not a
Banach-principle argument.

The exact point-spike test is especially transparent.  For the uncentered
strong maximal operator and `delta_a` on `Z^d`,

```text
M_str delta_a(v)
 =product_(j=1)^d (1+|v_j-a_j|)^(-1).                 (3.5)
```

Indeed, the smallest rectangle containing `a` and `v` has precisely those
side lengths.  Hence, for `p>1`,

```text
||M_str delta_a||_p^p=[2 zeta(p)-1]^d,                (3.6)
```

whereas every fixed superlevel set of (3.5) is finite and therefore has
zero density.  A maximal inequality spreads a spike into a decaying halo;
it does not spread a fixed fraction of its height to positive density.

## 4. Spectral `V^2` inequalities

### 4.1 A unitary Cesaro variation lemma

For a scalar or Hilbert-valued sequence, use the seminorm

```text
V^2_(N in I)(a_N)
 =sup_(N_0<...<N_s in I)
    [sum_(l=1)^s ||a_(N_l)-a_(N_(l-1))||^2]^(1/2).    (4.1)
```

Let

```text
m_N(z)=N^(-1)sum_(t=0)^(N-1)z^t.
```

An elementary dyadic long/short decomposition gives

```text
sup_(z in T)V^2_(N>=1)(m_N(z)) <= C_*,
C_*=50 is valid.                                      (4.2)
```

Here is a quantitative proof ledger.  For
`theta=|arg z|` and `rho=|1-z|`,

```text
|m_N(z)|<=min(1,2/(Nrho)),
|m_(N+1)(z)-m_N(z)|<=min(theta,2/(N+1)),               (4.3)
|m_(2N)(z)-m_N(z)|
 <=min(3pi Nrho/4,3/(Nrho)).                          (4.4)
```

The first two follow from the geometric sum and

```text
m_(N+1)-m_N=(z^N-m_N)/(N+1).
```

For the low-frequency half of (4.4), compare both averages with `1`; for
the high-frequency half, use the first line of (4.3).

On a dyadic block `2^k<=N<=2^(k+1)`, let `TV_k` and `Osc_k` be the total
variation and oscillation of `m_N`.  Equations (4.3) give

```text
TV_k<=min(2^k theta,2 log 2),
Osc_k<=min(TV_k,4/(2^k rho)).                          (4.5)
```

For every partition inside that block,

```text
sum |Delta m|^2<=Osc_k TV_k.                          (4.6)
```

Summing (4.6) below and above `2^k rho=1` gives a bounded geometric
series.  Equation (4.4) makes the total variation of the dyadic skeleton
`m_(2^k)` bounded by another geometric series.  Decomposing every jump
into at most two within-block pieces and one skeleton piece, and using
`|x+y+z|^2<=3(|x|^2+|y|^2+|z|^2)`, gives (4.2) with room to spare under
the displayed constant `50`.  No optimal constant is claimed.

Let `A_N=N^(-1)sum_(t<N)U^t` for a unitary `U`.  The spectral theorem and
(4.2) give the Hilbert-space estimate

```text
V^2_(N>=1)(A_Nf)<=C_*||f||_2.                         (4.7)
```

Indeed, for each fixed partition, its squared left side is the integral
of the corresponding scalar square sum; take the pointwise supremum only
after this equality and use (4.2).

There is an exact function-dependent tail modulus

```text
vartheta_f(K)
 =[int_T {V^2_(N>=K)(m_N(z))}^2 dsigma_f(z)]^(1/2).   (4.8)
```

It satisfies

```text
V^2_(N>=K)(A_Nf)<=vartheta_f(K),
vartheta_f(K)->0.                                     (4.9)
```

Pointwise tail variation tends to zero for every `z` (it is identically
zero at `z=1`), and (4.2) supplies dominated convergence.  No spectral
rate is hidden.

### 4.2 One-coordinate correlation variation

Fix `v` and `j`, and put

```text
H_(v,j)=conj(f_0) product_(i!=j)conj(U^(v_i)f_i).      (4.10)
```

This is the important index check: `H_(v,j)` is independent of `N`, and
`||H_(v,j)||_2<=C_j`.  With the convention
`<g,h>=int conj(g)h dmu`,

```text
A_N^(j)c(v)=<H_(v,j),U^(v_j)A_Nf_j>.                  (4.11)
```

For every partition of the `N` parameter, Cauchy--Schwarz term by term,
followed by (4.7)--(4.9), proves

```text
sup_v V^2_(N>=1)(A_N^(j)c(v))
 <=C_* C_j||f_j||_2,                                  (4.12)

sup_v V^2_(N>=K)(A_N^(j)c(v))
 <=C_j vartheta_(f_j)(K)->0.                          (4.13)
```

These are suprema of separate scalar variations.  There is no sum or
counting-measure norm over `v` in (4.12)--(4.13).

### 4.3 Product kernels and monotone multi-parameter chains

For `N=(N_1,...,N_d)`, define

```text
A_N^box c(v)
 =E_(0<=t_i<N_i)c(v+t)
 =int f_0 product_i U^(v_i)A_(N_i)f_i dmu.             (4.14)
```

Let

```text
N^0<=N^1<=...<=N^s                                   (4.15)
```

coordinatewise.  Telescope the difference of the two products in (4.14),
changing one factor at a time.  The other Cesaro factors have their
original `L^infinity` bounds, so

```text
|A_(N^l)^box c(v)-A_(N^(l-1))^box c(v)|
 <=sum_j C_j
   ||(A_(N_j^l)-A_(N_j^(l-1)))f_j||_2.                (4.16)
```

Using `(sum_j a_j)^2<=d sum_j a_j^2`, summing in `l`, and applying (4.7)
to each nondecreasing coordinate sequence gives

```text
sup_v V^2_chain(A_N^box c(v))
 <=C_*sqrt(d)[sum_j C_j^2||f_j||_2^2]^(1/2).          (4.17)
```

If every entry of the chain is at least `K`, then

```text
sup_v V^2_chain(A_N^box c(v))
 <=sqrt(d)[sum_j C_j^2 vartheta_(f_j)(K)^2]^(1/2)
 ->0.                                                  (4.18)
```

The restriction to monotone scale chains is essential.  Alternating a
small and a large scale repeats the same jump and gives infinite variation
even for a point mass.  The center `v` is arbitrary but fixed while the
scales vary; allowing the center itself to jump is a different norm and
has no bound here.

## 5. Spike stresses with exact provenance labels

### 5.1 WAP and Riesz models

A translation-finite WAP marker can put unit values on a superlacunary
zero-density set while every Folner mean is zero.  A dissociated Riesz
product gives a positive-definite coefficient with prescribed lacunary
Fourier spikes.  These show that WAP, positive definiteness, and zero
invariant mean do not imply a reverse maximal inequality.  Constant-height
Riesz coefficients fail the Rajchman condition and therefore do not by
themselves have mixing one-`T` provenance.  They are abstract stresses,
not counterexample transformations.

### 5.2 Exact Bernoulli finite arrays

Let one Bernoulli automorphism shift the independent coordinates

```text
epsilon_(j,t),    1<=j<=d, t in Z.
```

Set `f_j=epsilon_(j,0)`.  The Walsh characters

```text
chi_a=product_(j=1)^d epsilon_(j,a_j),    a in Z^d,    (5.1)
```

are orthonormal centered signs.  For an arbitrary finite array `(b_a)`
with

```text
sum_a |b_a|<=1,
```

take

```text
f_0=sum_a b_a chi_a.                                  (5.2)
```

Then `f_0` is centered, `||f_0||_infinity<=1`, and

```text
c(n)=<conj(f_0),product_jU^(n_j)f_j>=b_n              (5.3)
```

up to the harmless conjugation dictated by the coefficient convention.
Thus every finitely supported bounded pattern after its `ell^1`
normalization is an exact higher correlation of one all-order-mixing
Bernoulli automorphism.  Taking one coefficient gives (0.7).

There is also a sharp many-spike bounded stress.  Choose odd `K` centers
`a^1,...,a^K` so that the coordinates `a_j^s` are distinct in `s` for
each role `j`.  The signs `X_s=chi_(a^s)` are independent.  Put

```text
f_0=sign(sum_(s=1)^K X_s).
```

Then

```text
c(n)=beta_K 1_(n in {a^1,...,a^K}),
beta_K=2^(-(K-1)) binom(K-1,(K-1)/2)
      asymp sqrt(2/(pi K)).                            (5.4)
```

All other root characters are orthogonal to the algebraic Fourier levels
appearing in `f_0`.  The centers may be chosen fully cross-separated and
superlacunary.  Formula (5.4) saturates an `ell^2`, not a positive-density,
budget and makes every proposed `ell^p` center estimate with `p<2`
diverge as `K^(1/p-1/2)`.

For one fixed `f_0 in L^2`, this special coordinate model has the exact
Bessel estimate

```text
sum_(a in Z^d)|c(a)|^2<=||f_0||_2^2.                  (5.5)
```

In particular, if
`f_0=sum_a b_a chi_a in L^2`, infinitely many fixed-height coefficients
are impossible only because `sum|b_a|^2<infinity`.  Infinite `ell^1`
series give bounded examples with arbitrarily sparse decaying spikes, and
finite truncations give (5.3).  This Bessel mechanism uses the literal
orthogonality of the Walsh masks.  General moving products (0.8) are not
known to be Bessel.

The logical boundary is exact.  Bernoulli mixing of all orders says that
one fixed choice of the functions in (5.2) cannot have an escaping
fixed-height separated sequence.  Changing `a`, `S`, or `f_0` from one
finite test to the next cannot be used inside a proof of mixing.  The
tests nevertheless rule out every local reverse estimate whose constants
depend only on the displayed norms.

### 5.3 Slow Gaussian correlations and failure of global `ell^p`

Take `d` independent stationary unit Gaussian processes with covariances
`rho_j(n)->0`, and let `G_(j,t)=sign(X_(j,t))`.  Their product shift is one
mixing automorphism and is mixing of all orders.  Put

```text
f_j=G_(j,0),
f_0=product_j G_(j,0).
```

Then the actual higher correlation factors exactly:

```text
c(n_1,...,n_d)=product_j gamma_j(n_j),
gamma_j(n)=(2/pi)arcsin(rho_j(n)).                     (5.6)
```

Choose a nonnegative integrable spectral density with a power singularity
at zero so that `rho_j(n) asymp n^(-alpha_j)`, with
`0<alpha_j<=1/p`.  Then `gamma_j` is not in `ell^p(Z)`, and (5.6) is not
in `ell^p(Z^d)`.  Nevertheless every factor tends to zero, and along
distinct-slope rows all times are fully separated and the top correlation
tends to zero.  More general Rajchman covariances can decay arbitrarily
slowly.  This proves that neither the gap size nor the function norms give
a global `ell^p` or a row-independent decay modulus.

### 5.4 Mixing rank-one finite-scale stress

In a mixing rank-one transformation, take a high Rokhlin column covering
`1-epsilon` of the space and a bounded centered level sign `g_H`, positive
on the first half and negative on the second.  Only the middle cut, the
top, and the tower error change under a short translation.  Hence

```text
||U^n g_H-g_H||_2^2=O(n/H+epsilon),
<g_H,U^n g_H>
 =||g_H||_2^2-O(n/H+epsilon)                          (5.7)
```

uniformly for `n=o(H)`.  Thus actual correlations of one mixing rank-one
generator can keep a maximal or variation tail large to any prescribed
finite scale while all functions remain bounded.  The tower height and
the function change with the test scale; no fixed-function nondecaying
sequence is asserted.  Taking a product of `d` copies and the functions
used in (5.6) embeds the product of these pair correlations into one
higher-correlation array, although that product automorphism is no longer
rank one.  This is the exact scope of the rank-one stress.

## 6. Arbitrary centers, van der Corput, and Banach closure

### 6.1 Supremum is not a center norm

For a finite center set `V`, the proved estimates imply only the trivial
consequence

```text
||(k*|c|)(v):v in V||_(ell^p(V))
 <=|V|^(1/p) sup_v(k*|c|)(v).                          (6.1)
```

Neither internal separation of each tuple nor cross-separation among the
centers removes the factor `|V|^(1/p)`.  Lacunarity makes local boxes more
disjoint, which helps a spike avoid rather than acquire Cesaro mass.

If `|c(v)|>=eta`, then `A_1^(j)c(v)=c(v)`, while (2.6) with the interval
kernel gives
`|A_N^(j)c(v)|<=C_j||A_Nf_j||_2->0`.  Hence the full variation at that
center is at least `eta`.  Equation (4.12) allows this at every member of
an arbitrary sparse set because it is a separate bound at each center.
No summation has occurred.

### 6.2 Van der Corput raises the uncontrolled order

For cross-separated rows set

```text
x_m=product_(i=1)^d U^(n_i(m))f_i.
```

Van der Corput asks for

```text
<x_m,x_l>
 =int product_(i=1)^d
   U^(n_i(m))f_i U^(n_i(l))conj(f_i) dmu,              (6.2)
```

a correlation on as many as `2d` separated sites.  At the least possibly
failed order `d+1`, the induction hypothesis controls at most `d`
clusters.  Iterating van der Corput doubles the number of occurrences
again.  Signed or interlaced times do not change this count.  Grouping
collisions lowers it only in specially aligned rows and cannot be assumed
for arbitrary lacunary centers.

The Bernoulli majority model (5.4) has orthonormal `x_m`, so the usual
square-root estimate is sharp there.  In a general bad profile, the
`x_m` may instead have uncontrolled positive Gram blocks.  That distinction
is precisely the missing one-`T` estimate.

### 6.3 Banach principle and countable dense algebras

For uniformly bounded functions, telescoping the product gives the
center-uniform approximation bound

```text
sup_n |c_f(n)-c_g(n)|
 <=sum_(i=0)^d ||f_i-g_i||_1
       product_(k!=i)max(||f_k||_infinity,||g_k||_infinity).
                                                               (6.3)
```

Thus a countable dense algebra is sufficient to extend any already proved
correlation estimate from its bounded elements to all bounded measurable
observables.  Likewise, a genuine maximal weak-type bound extends
convergence of smoothing operators by the usual Banach principle.

Neither device changes the index quantifier.  Cesaro convergence on a
dense algebra remains Cesaro convergence after (6.3); it does not become
ordinary convergence on every sparse sequence.  The exact Bernoulli delta
has zero large-scale averages and one point value equal to one, so even
the nicest dense cylinder algebra witnesses the distinction.  A diagonal
argument over countably many observables may choose a density-one good set
of indices, but the prospective bad row may lie entirely in its
zero-density complement.

## 7. The no-reverse theorem and the exact missing provenance estimate

A local spike-spreading lemma strong enough for the proposed proof would
need a row-independent reverse inequality of the following kind: from

```text
|c(v)|>=eta                                             (7.1)
```

it would produce a probability kernel `k` with small Reiter boundary and

```text
sum_h k(h)|c(v+h)|>=Phi(eta)>0,                         (7.2)
```

where `Phi`, the boundary scale, and the support complexity depend only on
`eta,r` and the function norms.  Equations (0.7) and (3.5) refute this
statement even for an exact Bernoulli higher correlation.  For a Reiter
family, every atom of `k` tends to zero.  Quantitatively, averaging `k`
over `L` consecutive `e_j`-translates as in (2.8) gives

```text
sup_h k(h)<=L^(-1)+(L-1)delta_j(k)/2.                  (7.3)
```

The averaged kernel is at most `1/L` at each point, since the `L` entries
in that coordinate fiber have total mass at most one.  First choose `L`
large and then let the Reiter boundary vanish.  Convolving with `delta_v`
therefore makes (7.2) tend to zero.

The only version not refuted is explicitly global: assume one fixed list
of functions has infinitely many escaping spikes and use their common
cyclic origin simultaneously.  Two sufficient estimates would be

```text
sum_m |<conj(f_0),x_m>|^2<=C_f||f_0||_2^2           (Bessel_d)
```

for every all-cross-row-separated family, or even the weaker

```text
||K^(-1)sum_(m=1)^K x_m||_2 ->0.                     (BH_d)
```

After selecting one phase sector, `(BH_d)` already contradicts a
fixed-height bad row.  For `d=1`, ordinary mixing and the classical
Blum--Hanson calculation prove it.  For `d>=2`, (6.2) is the obstruction.

More formally, if a transformation is mixing through order `d` and
satisfies `(BH_d)` for every fixed bounded centered `f_1,...,f_d`, then it
is mixing of order `d+1`: a failed centered row can be thinned to all-cross-
row separation, and pairing its Cesaro average with the fixed `f_0`
contradicts `(BH_d)`.  Thus proving the missing estimate for every `d`
closes the desired induction, but the estimate is itself exactly an
origin-sensitive form of the next mixing order.

## 8. Mechanism-grouped registry ledger

### Local convolution / Reiter mechanism

**Proved.**  The fiber inequality (2.1)--(2.2), exact product-kernel
identity (2.5)--(2.7), and uniform Reiter estimate (0.4), with constants
independent of the center, row, kernel support, and other side lengths.

**Consequence.**  Every fixed-height level set has the explicit vanishing
densities (2.12)--(2.13), including anisotropic Folner shapes fitted inside
arbitrary signed separated gaps.

### Strong maximal mechanism

**Proved.**  The large-scale `L^infinity` tail (3.2), the standard global
`ell^p` bound (3.4) when its hypothesis holds, and the exact spike halo
(3.5)--(3.6).

**Failure.**  Qualitative mixing supplies no global `ell^p` input, and a
fixed-height superlevel halo of one spike has zero density.

### Variation mechanism

**Proved.**  The spectral multiplier theorem (4.2) with a row-independent
constant `50`, the exact tail modulus (4.8), the fixed-center estimates
(4.12)--(4.13), and the all-`r` product-chain estimates
(4.17)--(4.18).

**Failure.**  These are suprema of separate variations, not `ell^p` norms
over arbitrary centers.  Variation detects the fall from a spike to its
vanishing averages but does not charge that fall to a shared finite
budget.

### Provenance stress mechanism

**Actual one-`T` tests.**  Exact Bernoulli finite arrays and delta spikes;
bounded Bernoulli majority spikes saturating an orthogonal `ell^2` budget;
arbitrarily slow and non-`ell^p` all-order-mixing Gaussian correlations;
and finite-scale mixing rank-one tower correlations.

**Abstract tests.**  WAP translation-finite markers and positive-definite
Riesz spikes.  Their missing Rajchman or fixed-observable provenance is
kept explicit.

### Induction frontier

**Exact missing estimate.**  `(Bessel_d)` or `(BH_d)` for fixed-role moving
products along arbitrary all-cross-row-separated centers.  Van der Corput
exposes uncontrolled `2d`-site Gram correlations.  Neither a Banach
principle nor a countable dense algebra changes this arity or upgrades a
density-one conclusion to the required ordinary row limit.

**Status.**  Completed/registered.  The branch proves strong uniform
smoothing and variation theorems for every finite `r`, but no reverse
spike-spreading theorem and no unrestricted order descent.  The Bernoulli
delta model rules out every norm-only local repair; the surviving
fixed-functions/global-origin estimate is theorem-strength.
