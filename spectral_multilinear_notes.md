# Higher spectral measures and realizability constraints

These notes examine what the spectral data of a single Koopman
multiplication algebra actually adds to the pairwise-marginal reduction.  The
conclusion is partly positive and partly a no-go result.  At a least failed
order there is a genuine convolution-overlap obstruction, stated precisely
in Proposition 4 below.  Positivity, permutation covariance, ordinary
Fourier--Stieltjes bounds, and the formal multiplication intertwiner do not
upgrade that obstruction to unrestricted multiple mixing.

Throughout, `T` is an invertible probability-preserving transformation,

```text
U f = f o T,
H_0 = {f in L^2(mu) : integral f dmu = 0},
```

and `sigma` denotes a representative of the maximal spectral type of
`U|H_0`.  For bounded functions define

```text
C_(f0,f1,f2)(n,m)
  = integral f0 (U^n f1) (U^m f2) dmu.                 (1)
```

The order-three problem is exactly the assertion that (1), after centering
the three functions, tends to zero whenever

```text
|n|, |m|, |n-m| -> infinity.                           (2)
```

All sign conventions below can be reversed by replacing `T` with `T^-1`.

## 1. Exact covariance and multiplication-algebra identities

Commutativity of `L^infinity(mu)` and invariance of `mu` give

```text
C_(f0,f1,f2)(n,m) = C_(f0,f2,f1)(m,n),

C_(f0,f1,f2)(n,m) = C_(f1,f0,f2)(-n,m-n),

C_(f0,f1,f2)(n,m) = C_(f2,f1,f0)(n-m,-m),              (3)

C_(U^c0 f0,U^c1 f1,U^c2 f2)(n,m)
  = C_(f0,f1,f2)(n+c1-c0,m+c2-c0),

conjugate(C_(f0,f1,f2)(n,m))
  = C_(conjugate(f0),conjugate(f1),conjugate(f2))(n,m).
```

The remaining permutation formulas follow from the first three.  The three
collision sections are ordinary two-point coefficients:

```text
C(n,0) = integral (f0 f2) U^n f1 dmu,
C(0,m) = integral (f0 f1) U^m f2 dmu,
C(n,n) = integral f0 U^n(f1 f2) dmu.                   (4)
```

Consequently, if all three functions are centered and `T` is mixing, all
three sections in (4) tend to zero.  This says nothing about (2): the points
in (2) leave all three collision lines simultaneously.

There is an exact one-generator word identity.  Let `alpha(f)=Uf`, let `v`
be the implementing unitary in the crossed product
`L^infinity(mu) semidirect_alpha Z`, and let `tau` be its canonical trace.
Then

```text
C_(f0,f1,f2)(n,m)
 = tau(M_f0 v^n M_f1 v^(m-n) M_f2 v^(-m)).             (5)
```

Thus all higher correlations are moments in one tracial multiplication
algebra, and the three intervening powers in (5) sum to zero.  Formula (5)
is an exact realizability condition, but applying strong mixing to adjacent
terms is invalid because the middle multiplication operator depends on the
other moving gap.

For every finite family of words `W_1,...,W_s` in time translates of bounded
functions, one also has the full moment positivity

```text
[ tau(W_i^* W_j) ]_(i,j=1)^s >= 0.                     (6)
```

This is stronger than positivity of any isolated third-order coefficient,
but Section 6 gives pairwise-independent nonproduct models satisfying all of
(3), (5) at the joining level, and (6).

## 2. The order-three object is a bimeasure, not automatically a measure

Let `E` be the spectral projection measure of `U`.  For
`f0 in L^infinity` and `f1,f2 in L^2`, define on Borel rectangles in the
two-torus

```text
beta(A,B)
 = integral f0 (E(A)f1) (E(B)f2) dmu.                 (7)
```

For fixed `A` or fixed `B`, (7) is a countably additive complex measure in
the other variable.  If `p,q` are trigonometric polynomials, the spectral
theorem and Cauchy--Schwarz give the fully uniform estimate

```text
| integral f0 (p(U)f1) (q(U)f2) dmu |
 <= ||f0||_infinity ||f1||_2 ||f2||_2
       ||p||_infinity ||q||_infinity.                 (8)
```

Hence (7) is a bounded regular bimeasure, equivalently a bounded bilinear
functional on `C(T) x C(T)`, and

```text
beta_hat(n,m) = C_(f0,f1,f2)(n,m).                     (9)
```

Estimate (8) does **not** bound the corresponding functional by the uniform
norm of a general function on `T^2`.  A bounded bilinear form on
`C(T) x C(T)` need not extend to a bounded functional on `C(T^2)`.  Thus the
correlation array is not, under the present assumptions, proved to be the
Fourier--Stieltjes transform of a finite complex measure on `T^2`.  Treating
it as such silently inserts precisely the missing continuity across the
diagonal.

For orders above three the situation is weaker.  Every bounded
`(r-1)`-parameter correlation array is the Fourier coefficient array of a
distribution on `T^(r-1)`.  On bounded observables it is also multilinearly
continuous when each trigonometric polynomial is given its Wiener
`l^1`-coefficient norm.  There is no consequence of unitarity on `L^2` that
gives the required `C(T)^(r-1)` polymeasure norm for three or more moving
factors.

## 3. Why the Koopman multiplication map supplies no missing continuity

On bounded elementary tensors, pointwise multiplication satisfies

```text
M(g tensor h) = gh,
M (U tensor U) = U M.                                  (10)
```

It is tempting to combine (10) with weak convergence in a Hilbert tensor
product.  This is impossible without an additional regularity hypothesis:
`M` is not even closable from `L^2(mu) tensor_2 L^2(mu)` to `L^2(mu)` on a
nonatomic space.

Indeed, on `[0,1]` let `I_(N,1),...,I_(N,N)` be the equal interval
partition and put

```text
F_N(x,y) = sum_(j=1)^N 1_(I_(N,j))(x) 1_(I_(N,j))(y).
```

Then

```text
||F_N||_(L^2(mu^2)) = N^(-1/2) -> 0,
M F_N = 1,
||M F_N||_(L^2(mu)) = 1.                               (11)
```

The algebraic support slogan "spectral supports multiply" is valid for
eigenfunctions and whenever (10) has a separately proved bounded extension
on the relevant spectral subspaces.  Formula (10) alone does not provide
such an extension and therefore does not justify a general domination
`sigma_(fg) << sigma_f * sigma_g` for arbitrary bounded observables.

## 4. A genuine convolution-overlap obstruction

Here is the strongest universal spectral consequence found in this route.

**Proposition 4.1 (least-failed-order spectral overlap).**  Suppose `r>=3`
is the least order at which a mixing `T` fails to mix.  Let `lambda` be a
nonproduct cluster point of a fully separated `r`-fold off-diagonal joining.
Then there is a nonzero contraction

```text
Q : H_0 -> H_0 tensor_2 ... tensor_2 H_0     (`r-1` factors)
```

such that

```text
Q U = U^(tensor (r-1)) Q.                              (12)
```

Consequently there is a nonzero finite measure `rho` satisfying

```text
rho << sigma,                 rho << sigma^(*(r-1)).   (13)
```

In particular

```text
sigma perpendicular sigma^(*(r-1))
   implies mixing of order r, provided all lower orders hold.             (14)
```

**Proof.** Minimality of `r` makes every proper marginal of `lambda` a
product.  In particular, the marginal on coordinates `1,...,r-1` is
`mu^(r-1)`.  Define

```text
Qf = E_lambda(f(x_0) | x_1,...,x_(r-1)).               (15)
```

Conditional expectation makes `Q` a contraction.  Diagonal `T`-invariance
of `lambda` gives (12).  If `f` is centered, product of every proper marginal
shows that `Qf` is orthogonal to every elementary tensor having at least one
constant factor.  Hence it lies in the top Hoeffding component
`H_0^(tensor(r-1))`.  Nonproductness supplies centered bounded
`f_0,...,f_(r-1)` with

```text
integral product_i f_i(x_i) dlambda != 0,
```

so the centered restriction of `Q` is nonzero.

Intertwining gives

```text
Q E_U(A) = E_(U^(tensor(r-1)))(A) Q
```

for every Borel `A`.  The maximal type of `U^(tensor(r-1))` is the
`(r-1)`-fold convolution of `sigma`.  Taking the spectral type of a nonzero
vector in the range of `Q` proves (13), and (14) is the contrapositive.  QED.

For `r=3`, failure therefore forces

```text
sigma not perpendicular sigma * sigma.                 (16)
```

This is necessary, not sufficient.  Lebesgue spectrum satisfies maximal
overlap with its convolution, and Bernoulli systems nevertheless mix of all
orders.  Even for singular `sigma`, singularity alone does not imply the
convolution disjointness in (14); results proving PID for singular-spectrum
systems contain more than this elementary support argument.

The operator in (15) has additional Markov constraints:

```text
Q 1 = 1,
Q is positive,
|Qf|^2 <= Q(|f|^2),
integral Qf dmu^(r-1) = integral f dmu.                (17)
```

At a least failed order, conditional expectation of `Qf` onto any proper
subset of the remote coordinates is zero for centered `f`.  These conditions
still do not characterize off-diagonal limits; the XOR examples below obey
their order-three analogues.

## 5. A positive Riesz-product test

Even if one strengthens the bimeasure in Section 2 to a positive probability
measure and imposes all three collision-section conditions, directional
Fourier decay does not follow.

Fix `0<epsilon<=1`, put `N_k=4^k`, and set

```text
v_k = N_k (1,3) in Z^2.
```

The finite Riesz products

```text
d nu_K(theta,phi)
 = product_(k=1)^K [1+epsilon cos(N_k(theta+3phi))]
     dtheta dphi/(2 pi)^2                              (18)
```

are probability measures.  The dissociation inequality

```text
N_k > sum_(j<k) N_j
```

shows that their Fourier coefficients stabilize, so they converge weakly to
a probability measure `nu`.  Its nonzero Fourier coefficients lie on the
line generated by `(1,3)`, and

```text
nu_hat(v_k) = epsilon/2                                (19)
```

for every `k`.  On the other hand,

```text
nu_hat(t,0) = nu_hat(0,t) = nu_hat(t,t) = 0            (20)
```

for every nonzero integer `t`.  The time pairs `v_k=(N_k,3N_k)` satisfy
`|N_k|,|3N_k|,|2N_k| -> infinity`, so (19) is exactly a failure of the
desired directional decay while all three collision sections are flat.

One can also impose the complete permutation covariance (3).  Average the
six pushforwards of `nu` under the dual actions induced by permuting the
three times `(0,n,m)`.  The union of the three collision lines is invariant
under this action, and the orbit of `(1,3)` misses that union.  The resulting
positive probability measure is `S_3`-invariant, still satisfies (20), and
has Fourier coefficients at an orbit of `v_k` bounded below by
`epsilon/12`.

This example is a harmonic-analysis obstruction, not a claimed Koopman
bispectrum.  It proves that positivity, finite variation, permutation
symmetry, and Rajchman behavior on the three pairwise sections cannot be the
missing lemma.  Any successful spectral criterion must use realizability by
the off-diagonal powers of one strongly mixing automorphism.

## 6. Multiplication-algebra adversaries: XOR and noisy XOR

Let

```text
K = F_2^Z,
T = the two-sided shift,
chi(x) = (-1)^(x_0).
```

For independent Haar variables `A,B in K`, put `C=A+B`.  The law of
`(A,B,C)` is invariant under diagonal `T`, each pair has Haar-product law,
but

```text
E chi(A) chi(B) chi(C) = 1.                            (21)
```

More generally, let `N` be an independent Bernoulli(`p`) sequence and put
`C=A+B+N`.  Then every pair is still independent and

```text
E chi(A) chi(B) chi(C) = 1-2p.                         (22)
```

The diagonal joining is mixing, is invariant under all coordinate
permutations, and satisfies the full positivity system (6).  Its conditional
expectation operator is a positive unital Markov intertwiner satisfying
(12) and (17).  Varying `p` realizes every triple coefficient in `[-1,1]`
while leaving all pair marginals unchanged.

These joinings are not separated off-diagonal limits of the Bernoulli shift,
because that shift mixes of all orders.  They show exactly what the spectral
operator must retain: `Q` being nonzero, positive, Markov, equivariant, and
supported in the correct convolution spectrum is not enough.  The additional
off-diagonal-origin tag is indispensable.

## 7. Ledrappier's field tests every multi-generator spectral constraint

Consider the compact group

```text
X_L = {x in F_2^(Z^2) :
       x_(i,j)+x_(i+1,j)+x_(i,j+1)=0 for all (i,j)}
```

with Haar measure and the `Z^2` shift action `S`.  For
`f(x)=(-1)^(x_(0,0))`, Pontryagin duality gives

```text
integral f (f o S^v) dmu = 0 for every v != 0.         (23)
```

Thus the spectral measure of `f` for the `Z^2` representation is Haar
measure on the two-torus.  In characteristic two,

```text
(1+u+v)^(2^k) = 1+u^(2^k)+v^(2^k),
```

and therefore

```text
f(x) f(S^((2^k,0))x) f(S^((0,2^k))x) = 1 a.s.         (24)
```

All three pairwise vector differences in (24) tend to infinity.  This is a
fully realizable commutative Koopman multiplication algebra with moment
positivity, flat two-point spectrum, exact permutation covariance, and a
persistent higher correlation.

It is a `Z^2` action, not a counterexample for one automorphism.  Its force as
an audit model is precise: no spectral lemma valid for arbitrary commuting
Koopman operators, even one using all multiplication moments, can prove the
desired `Z` result.  The lemma must use that both large directions are powers
of the same operator at every finite stage, in a way that survives their
relation-free affine limit.

Restricting the Ledrappier action to one fixed one-dimensional subaction does
not retain the triangles in (24); the two directions are not collinear.  This
is the exact point at which importing the `Z^2` example into the present
problem would be invalid.

## 8. Exact surviving lemma and exact gap

The route yields the following legitimate sufficient criterion:

```text
If T mixes through order r-1 and
sigma perpendicular sigma^(*(r-1)),
then T mixes of order r.                               (25)
```

It also yields the stronger description of a hypothetical failure as a
nonzero positive Markov intertwiner in the top Hoeffding component.  Neither
condition is contradictory for a general mixing automorphism.

The first unresolved assertion can be stated in either of two equivalent
off-diagonal forms:

1. every positive Markov intertwiner obtained as a separated off-diagonal
   cluster operator is zero on `H_0`; or
2. every bimeasure (7) obtained from one strongly mixing Koopman
   multiplication algebra has Fourier coefficients tending to zero under
   (2).

With the phrase "obtained as a separated off-diagonal cluster" retained,
the first assertion is exactly threefold mixing.  With that phrase removed,
it is false by (21)--(22).  The Riesz product shows that replacing it by
ordinary measure positivity is false, and the Ledrappier field shows that
replacing one generator by a commuting action is false.

Therefore the higher-spectral route is blocked at a theorem-strength
realizability problem.  It can be reopened only by a new compactness,
regularity, or algebraic identity that is proved for the finite-stage graph
joinings of powers of one `T`, survives their singular-to-product marginal
limit, and is not already equivalent to directional Fourier decay.
