# Gram positivity and difference amplification for one bad sequence

This round asks how much can be forced from the Hilbert geometry of the
products witnessing a least failed order of mixing.  All limits below are
ordinary subsequential limits.  The tests distinguish three levels of
structure:

1. positivity of Gram matrices of composite products;
2. the exact time-configuration formula for their inner products;
3. provenance from fixed observables and powers of one fixed automorphism.

The first level has a complete description.  It does not by itself produce
a forbidden two-point correlation.

## 1. Centered witnesses and the first weak limit

Assume `r>=3` is the least failed order.  Expanding indicators around their
means and using all lower orders, one obtains real functions

```
f_0,...,f_(r-1) in L^infinity(mu),
int f_i dmu=0,       ||f_i||_infinity<=1,                (1)
```

and pairwise-separated time tuples.  Translate every tuple by its zeroth
time and pass to a subsequence so that

```
n_0^(m)=0,
min_(i<j)|n_i^(m)-n_j^(m)| -> infinity,
int product_(i=0)^(r-1) U^{n_i^(m)}f_i dmu -> delta>0.  (2)
```

This normalization is valid with positive and negative times because a
common translate does not change the integral.  Define

```
h_m=product_(i=1)^(r-1) U^{n_i^(m)}f_i.                 (3)
```

Then

```
<f_0,h_m> -> delta.                                     (4)
```

Order `r-1` mixing and (1) give `int h_m dmu->0`.  After extracting a weakly
convergent subsequence,

```
h_m -> h weakly in L^2,
int h dmu=0,
<f_0,h>=delta,
||h||_2 >= delta/||f_0||_2 >0.                          (5)
```

Thus every failed configuration produces a fixed nonzero centered weak
component `h`.  Mixing of `T` implies

```
<h,U^q h> ->0,       <f_0,U^q h> ->0                    (6)
```

as `|q|->infinity`.  A successful difference argument would therefore have
to force a lower bound at moving `q`, not merely at `q=0`.

## 2. Exact finite Gram inequalities

For any indices `m_1,...,m_N`, the Gram matrix of
`f_0,h_(m_1),...,h_(m_N)` is positive semidefinite.  Put

```
alpha=||f_0||_2^2,
a_j=<f_0,h_(m_j)>,
K_(jk)=<h_(m_j),h_(m_k)>.                               (7)
```

Since `alpha>0`, its Schur complement says exactly

```
K-alpha^(-1) a^* a >=0.                                 (8)
```

Equivalently, for arbitrary complex coefficients `z_j`,

```
sum_(j,k) conjugate(z_j)z_k K_(jk)
 >= alpha^(-1)|sum_j z_j a_j|^2.                        (9)
```

Taking all `z_j=1`, using `|a_j-delta|=o(1)`, and
`||h_m||_2<=1` gives

```
sum_(j!=k) Re K_(jk)
 >= N^2(delta-o(1))^2/alpha-N.                          (10)
```

Consequently the average off-diagonal inner product is asymptotically at
least `delta^2/alpha`, and some pairs have a fixed positive correlation.
This is the precise content of the elementary Gram/van der Corput slogan
that many vectors correlated with one vector must correlate with each
other.

It is not yet a two-point correlation of fixed primitive observables:

```
K_(jk)=int product_(i=1)^(r-1)U^{n_i^(m_j)}f_i
                product_(i=1)^(r-1)U^{n_i^(m_k)}f_i dmu.       (11)
```

The right side has `2(r-1)` moving factors.

Random signs do not strengthen (9).  If `epsilon_j` are independent signs,

```
E_epsilon ||sum_j epsilon_j h_(m_j)||_2^2
   =sum_j ||h_(m_j)||_2^2,
E_epsilon |<f_0,sum_j epsilon_j h_(m_j)>|^2
   =sum_j |a_j|^2.                                      (12)
```

Thus randomization cancels the common `N^2` contribution and probes only
the unconstrained residual part of (8).

## 3. The maximal shifted Gram system

The preceding matrices can be extracted simultaneously for all fixed
Koopman shifts.

### Proposition 3.1 (common component plus replica residuals)

After a further subsequence there are positive-definite functions
`Gamma,R:Z->C` such that

```
Gamma(q)=<h,U^q h>,                                     (13)
```

and, for any fixed integers `s,t`,

```
lim_(j->infinity) <U^s h_(m_j),U^t h_(m_j)>
       =Gamma(t-s)+R(t-s),                              (14)

lim_(min(j,k)->infinity, j!=k)
       <U^s h_(m_j),U^t h_(m_k)>
       =Gamma(t-s).                                     (15)
```

Moreover the full matrix kernel, including the anchor orbit, is positive
semidefinite:

```
<U^s f_0,U^t f_0>                         anchor/anchor,
<U^s f_0,U^t h>                           anchor/replica,
Gamma(t-s)+1_(j=k)R(t-s)                  replica j/k.   (16)
```

Here `Gamma(q)->0` by mixing, but no Rajchman conclusion follows for `R`.

**Proof.**  Put `r_m=h_m-h`, so `r_m->0` weakly.  Diagonalize so that, for
every `q in Z`, both

```
<h_m,U^q h_m>,       <r_m,U^q r_m>                      (17)
```

converge.  Inductively thin once more so that, whenever `j<k` and
`|s|,|t|<=k`,

```
|<U^s r_(m_j),U^t r_(m_k)>| <=2^{-k}.                   (18)
```

This is possible because `r_m` is weakly null and there are only finitely
many earlier vectors and shifts at each step.  Expanding `h_m=h+r_m` proves
(14)--(15), with

```
R(q)=lim_m <r_m,U^q r_m>.                               (19)
```

Both `Gamma` and `R` are positive definite, since every finite quadratic
form is a limit of squared norms.  Formula (16) is a Gram limit.  QED.

The kernel in (16) is the strongest conclusion available from weak
convergence and positivity alone.  Abstractly it can always be realized by
one common cyclic representation carrying `h`, together with mutually
orthogonal copies of a cyclic representation whose coefficient is `R`.
Thus a determinant argument using only (13)--(16) cannot produce an
identity not already implied by positive definiteness.

The defect coefficient `R` need not decay.  Even in a Bernoulli shift, use
Rokhlin towers to choose centered unit vectors `g_m` with
`||Ug_m-g_m||_2->0`.  Every weak cluster is invariant and centered, hence
zero, but for every fixed `q`,

```
<g_m,U^q g_m> ->1.                                      (20)
```

Each fixed `g_m` has correlations tending to zero as `|q|->infinity`; the
limit in `m` taken first is the constant positive-definite function one.
This is the same moving-partition/nonergodic-ultrapower phenomenon recorded
in R-017.  Exchanging the `m` and `q` limits is therefore invalid.

## 4. Pairwise-separation audit of the amplified correlations

The weak/Gram subsequence may simultaneously be made geometrically
lacunary.  Since `|n_i^(m)|->infinity` for every `i>=1`, recursively choose
`m_j` so that all points in

```
{n_i^(m_j):1<=i<=r-1, j>=1}                             (21)
```

belonging to different selected tuples become mutually separated; at the
`j`-th stage require distance at least `j` from all earlier points.  This
works regardless of signs of the times.

For distinct large `j,k`, every time appearing in (11) is then pairwise
separated, and Proposition 3.1 gives

```
<h_(m_j),h_(m_k)> -> ||h||_2^2>0.                       (22)
```

Thus the rigorous zero-shift amplification of a failed order `r` is a
nonzero separated correlation of order `2r-2`.  This does not contradict
minimality of `r`; `2r-2>=r`.  It is also implied formally by the fact that
failure at order `r` precludes all higher orders, so it is not an induction
step toward order two.

### Shifted alignment

For an arbitrary integer `q`, the exact formula is

```
<h_m,U^q h_l>
 =int product_(i=1)^(r-1)U^{n_i^(m)}f_i
       product_(j=1)^(r-1)U^{n_j^(l)+q}f_j dmu.         (23)
```

Taking

```
q=n_i^(m)-n_j^(l)                                      (24)
```

aligns one cross pair.  It does not guarantee that all other cross pairs
remain separated, because their differences are

```
(n_k^(m)-n_i^(m))-(n_v^(l)-n_j^(l)).                    (25)
```

After a subsequence, every expression in (25) is either constant or tends
to infinity in modulus.  The bounded cross alignments form a partial
matching: one time in either tuple cannot remain within bounded distance of
two times in the other tuple, since times inside each tuple separate.

If there are `c` matched pairs, combining each bounded cluster leaves

```
2(r-1)-c                                                 (26)
```

pairwise-separated clusters of fixed composite observables.  Minimality of
`r` evaluates this correlation only when (26) is below `r`, which requires
`c=r-1`, a complete matching.  Aligning just one pair leaves `2r-3>=r`
clusters and supplies no usable lower-order limit.

More importantly, (9)--(10) lower-bound (23) only at `q=0`.  Positivity does
not transfer that lower bound to the moving value (24).  A scalar
positive-definite function may be positive at zero and vanish at every
nonzero integer (Lebesgue spectral measure).  The Walsh model below realizes
exactly this behavior for the full block Gram kernel.

In the complete-matching case, lower-order mixing merely gives a product of
fixed within-cluster correlations such as `<f_i,U^d f_j>`.  Such a product
is compatible with twofold mixing and is not a remote two-point defect.

## 5. Van der Corput, large determinants, and parallelograms

For bounded Hilbert vectors `x_1,...,x_N` and `1<=H<=N`, the Hilbert-space
van der Corput inequality is

```
||sum_(j=1)^N x_j||^2
 <=(N+H-1)/H [
      sum_j ||x_j||^2
      +2 sum_(d=1)^(H-1)(1-d/H)
           Re sum_(j=1)^(N-d)<x_(j+d),x_j> ].           (27)
```

Applied to `x_j=h_(m_j)`, a nonzero norm of the average forces an averaged
lag correlation in the index `j`.  Each lag term is still (11), a
`2r-2`-point correlation.  The lemma replaces an ordinary bad sequence by a
Cesaro statement about its differences; it does not make any time in (23)
fixed.  This is precisely why van der Corput proves weak mixing of all
orders (Cesaro largeness) but does not by itself prove strong multiple
mixing.

Large Gram determinants give no additional rank obstruction in the
infinite-dimensional space.  The Schur complement (8) may have arbitrary
positive residual rank.  The parallelogram identity

```
||h_j+h_k||^2+||h_j-h_k||^2
       =2||h_j||^2+2||h_k||^2                           (28)
```

only separates the common component `h` from the residuals.  Even the
strong conclusion `h_j=h_k` would be equality of two products; it does not
identify or correlate any individual factors.  The exact LFSR test in
Section 6.2 has this feature.

Repeated Cauchy--Schwarz/differencing doubles the number of moving factors
and produces cube or parallelogram correlations.  Without a uniformity
estimate it never permits ordinary twofold mixing to be applied to the
moving composite faces.  Pairwise separation must be rechecked after every
alignment by (25); it is not inherited from the original tuples.

## 6. Adversarial models

### 6.1 Infinite Walsh/noisy-XOR fan: all Gram determinants survive

Let `U` be the Bernoulli shift on mutually independent sign processes

```
Z=(Z_t),
A_m=(A_(m,t)),
N_m=(N_(m,t)),       m>=1,                              (29)
```

where `Z` and every `A_m` are fair and the `N_m` are iid with
`E N_(m,t)=rho`, `0<|rho|<1`.  Put

```
B_(m,t)=Z_t A_(m,t) N_(m,t).                            (30)
```

Every pair among the primitive processes `Z,A_m,B_m` has product law.  At
time zero define

```
f_0=Z_0,
h_m=A_(m,0)B_(m,0)=Z_0N_(m,0).                         (31)
```

Then

```
<f_0,h_m>=rho,
h_m -> rho Z_0 weakly,
<h_m,h_l>=rho^2             (m!=l),
||h_m||_2=1.                                          (32)
```

For `N` replicas the composite Gram matrix is

```
K_N=(1-rho^2)I_N+rho^2 J_N.                             (33)
```

Its eigenvalues are `1-rho^2` with multiplicity `N-1` and
`1+(N-1)rho^2` once, so

```
det K_N=(1-rho^2)^(N-1)(1+(N-1)rho^2)>0.               (34)
```

The augmented Gram matrix of `f_0,h_1,...,h_N` has Schur complement
`(1-rho^2)I_N` and determinant

```
(1-rho^2)^N.                                            (35)
```

Thus arbitrarily large determinants are strictly positive while every
primitive pair remains independent and

```
E[Z_0 A_(m,0) B_(m,0)]=rho.                            (36)
```

For fixed shifts, this model realizes Proposition 3.1 with

```
Gamma(q)=rho^2 1_(q=0),
R(q)=(1-rho^2)1_(q=0).                                  (37)
```

In particular all nonzero shifted alignments vanish despite the large
zero-shift Gram entries.  At `rho=1`, all `h_m` equal `Z_0`; product equality
still creates no primitive pair dependence.

This is a mixing probability system and an exact multiplicative Walsh
model.  Its replica index `m` is not generated by powers of one fixed
observable, so it tests every argument that has discarded that provenance,
not the original conjecture itself.

### 6.2 LFSR/Frobenius test: identical products, independent factors

Let `F=GF(2^d)`, let `gamma` generate `F^*`, and for uniform `V in F` put

```
X_t=(-1)^(Tr(gamma^t V)).                                (38)
```

Distinct coordinates are pairwise independent.  Choose `a,b` with
`1+gamma^a+gamma^b=0`.  Frobenius gives, for every available scale `k`,

```
X_0 X_(2^k a) X_(2^k b)=1.                              (39)
```

Let `E` be an independent sign of mean `rho` and set `Y_t=E X_t`.  All
distinct coordinate pairs of `Y` remain independent, while

```
f_0=Y_0,
h_k=Y_(2^k a)Y_(2^k b)=X_0,
<f_0,h_k>=rho.                                          (40)
```

Hence the composite Gram matrix is `J_N` for as many distinct Frobenius
scales as the finite field supplies.  The augmented Schur complement is
`(1-rho^2)J_N>=0`.  All parallelogram differences `h_k-h_l` vanish exactly,
yet no two distinct primitive coordinates correlate.  The entire
construction uses only `O(d)` seed bits, so increasing the number of Gram
vectors does not create a dimension or entropy contradiction.

This finite rotation is not mixing and is used only to falsify finite Gram,
factor-cancellation, and LFSR-name lemmas.  Passing its wrapped algebraic
identity to fixed observables in one infinite mixing system is an additional
step, not a consequence of positivity.

### 6.3 The moving-partition Bernoulli model of R-017

R-017 constructs, inside one fixed fair Bernoulli automorphism, moving sign
observables `F_m`, times

```
a_m=m,       b_m=m^2+1,                                 (41)
```

and iid sign processes `N_(m,j)` of mean `rho` such that, for every fixed
standard window of `j`'s,

```
(U^jF_m)(U^(j+a_m)F_m)(U^(j+b_m)F_m)=N_(m,j).           (42)
```

All distinct fixed affine process algebras are pairwise independent in the
ultralimit.  Put

```
F_(m,j)=U^jF_m,
H_(m,j)=U^(j+a_m)F_m U^(j+b_m)F_m.                      (43)
```

Equation (42) says `H_(m,j)=F_(m,j)N_(m,j)`.  Therefore, for each fixed
`N`, the limiting Gram matrix of
`F_(m,1),...,F_(m,N),H_(m,1),...,H_(m,N)` is

```
[ I_N       rho I_N ]
[ rho I_N   I_N     ],                                  (44)
```

whose determinant is `(1-rho^2)^N`.  Translation amplification supplies
arbitrarily many independent positive `2 x 2` blocks, not a forbidden
cross-correlation.

On Walsh characters the associated conditional operator is exactly

```
Q_rho(chi_A tensor chi_B)=0                 if A!=B,
Q_rho(chi_A tensor chi_A)=rho^|A| chi_A.                 (45)
```

It is positive, Markov, shift-intertwining, and has singular value `|rho|`
with infinite multiplicity on singleton Walsh levels.  Thus positivity,
large Gram systems, and shifted copies do not force compactness or a finite
rank sector.

The deliberate missing property is that `F_m` moves with `m`.  In the
actual problem `f_0,...,f_(r-1)` are fixed diagonal observables.  Any Gram
argument that also proves vanishing for (41)--(45) has silently lost this
distinction.  Conversely, an argument exploiting fixedness must keep it
through every difference and alignment; hyper-Bezout iteration in R-017
turns a fixed observable into a moving one and cannot then invoke mixing
uniformly.

## 7. Exact outcome of the route

The strongest valid consequences of a bad sequence are:

1. a nonzero centered weak composite limit `h` as in (5);
2. the Schur-complement lower bound (8)--(10);
3. the complete shifted replica kernel (13)--(16);
4. a separated `2r-2`-point correlation (22);
5. the exact partial-matching audit (25)--(26) for every shifted alignment.

None is a fixed remote two-point defect.  To contradict twofold mixing one
would need fixed `g,k in L^2_0` and `|q_m|->infinity` with
`|<g,U^{q_m}k>|` bounded below.  Gram positivity controls the composite
kernel at shift zero; it supplies no lower bound at the moving shifts needed
to collapse factors.  The delta kernel (37), the identical-product LFSR
model (40), and the moving-partition Gram blocks (44) answer respectively
the determinant, parallelogram, and translation-amplification proposals.

The unresolved assertion would be a new provenance-sensitive inequality
that transfers the zero-shift common component to a fully matched moving
alignment while retaining fixed observables and pairwise separation.  Such
an inequality is not a Hilbert/positive-definite consequence: it must use an
additional compatibility property peculiar to off-diagonal products of one
fixed diagonal algebra.  Without that new input, van der Corput yields only
Cesaro/difference information and repeated differencing raises rather than
lowers the uncontrolled correlation order.
