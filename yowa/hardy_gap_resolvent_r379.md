# R-379 — Ordered-gap resolvents, Hardy growth, and the diagonal-spike obstruction

## 0. Outcome

For a fixed ordering of an arbitrary signed separated tuple, write the
positive adjacent gaps as `d_1,...,d_s`, `s=r-1`.  The exact higher
correlation is the coefficient of a nested product of Koopman resolvents:

```text
F(z_1,...,z_s)
 =<1,M_(f_0) R(z_1)M_(f_1)R(z_2)...M_(f_(s-1))R(z_s)f_s>,

R(z)=sum_(n>=1) z^n U^n=zU(I-zU)^(-1).                 (0.1)
```

The order of the multiplication operators in (0.1) is essential.  Its
coefficient at `z_1^(d_1)...z_s^(d_s)` is

```text
c(d)=int f_0 U^(d_1)f_1 U^(d_1+d_2)f_2 ...
                 U^(d_1+...+d_s)f_s dmu.               (0.2)
```

The analytic audit gives the following exact conclusions.

1. The universal class furnished by bounded observables is only the
   product growth class

   ```text
   |F(z)|<=product_i||f_i||_infinity
             product_j |z_j|/(1-|z_j|).                 (0.3)
   ```

   There is no automatic `H^2`, `H^infinity`, Schur, Schur--Agler,
   bounded-Hankel, or compact-Hankel bound.
2. This failure is already sharp at `r=2`.  A bounded sign observable in
   the mixing zero-entropy Gaussian system built from the symmetric
   singular Rajchman type of R-341 has a symmetric singular Rajchman
   spectral measure.  Its correlation coefficients tend to zero, but are
   not square summable.  Hence its generating function is not `H^2`, and
   therefore not `H^infinity`; its shifted Hankel matrix is in fact
   unbounded by Nehari plus the F. and M. Riesz theorem.  Thus the false
   Hardy premise fails for an actual fixed bounded observable of one
   mixing `Z`-automorphism, even though the desired two-point conclusion
   holds.
3. Twofold mixing does give an exact separate Abel boundary recursion.  If
   only `d_j` tends to infinity while all other gaps are fixed, the two
   blocks on the sides of that cut become independent.  Consequently

   ```text
   lim_(t up 1)(1-t)F(z_<j,t,z_>j)
      =F_left(z_<j)F_right(z_>j).                       (0.4)
   ```

   For connected cumulants the right side is zero.  This is a nested/Abel
   statement and does not control coefficients on a simultaneous escaping
   diagonal.
4. The nonnegative diagonal array

   ```text
   a(d_1,...,d_s)=1_(d_1=...=d_s)                       (0.5)
   ```

   defeats every such boundary argument.  Its series is

   ```text
   A(z)=z_1...z_s/(1-z_1...z_s),                        (0.6)
   ```

   all separate and box Abel/Cesaro averages vanish after the natural
   normalization, and every coordinate section tends to zero, while
   `a(n,...,n)=1`.  Moreover (0.5), extended to `Z^s`, is positive
   definite: it is the indicator of the diagonal subgroup.  Thus even a
   global positive kernel and mixing of each coordinate generator do not
   supply the missing corner limit.
5. Positivity from finite partitions does not repair the premise.  The
   R-257 full Hoeffding chi-square defect has nonnegative coefficients and
   an exact product-system correlation formula.  Its geometrically
   normalized series is bounded on the positive real polydisk, but that
   normalization is not a bounded analytic function on the complex
   polydisk.  The noisy-parity table

   ```text
   2^(-r)[1+rho a(d) product_i x_i]                     (0.7)
   ```

   is positive and has every proper marginal product, while its chi-square
   defect is `rho^2 a(d)`.  It is an abstract compatible table family, not
   an off-diagonal process of one `T`; it shows exactly that pointwise
   probability positivity is insufficient.
6. The nested resolvents do generate a positive operator-valued kernel
   `K(z,w)=<V(w),V(z)>`, but this is the generic Gram kernel of an analytic
   Hilbert-valued map.  It has the same boundary growth as (0.3) and no
   Agler decomposition.  A Bessel/compact synthesis estimate would force
   coefficient decay, but it is false already for the singular Rajchman
   example.
7. A fixed `H^2` or `H^infinity` generating function would indeed solve
   the coefficient problem, because its Taylor coefficients are in
   `ell^2`.  The premise is therefore stronger than needed and false.
   Inner monomials `z_1^N...z_s^N` also show that the unit ball has no
   uniform moving-coefficient tail; weak-star compactness cannot be used
   with a coefficient index that moves with the approximant.
8. R-230 supplies the complementary actual higher-order stress: a fixed
   triple correlation of one Bernoulli automorphism can lie in
   `c_0(Z^2)` but outside `B(Z^2)`.  Hence a global Toeplitz,
   Fourier--Stieltjes, or fixed-entry operator-valued positive lift is not
   available even for a system which is mixing of all orders.  The safe
   kernel coming from (0.1) is non-Toeplitz.

Thus the Hardy route yields a useful exact resolvent and boundary ledger,
but its decisive analytic premise is false.  Any new graph-origin estimate
placing the ordered-gap series (or the nonnegative partition defect) in a
fixed coefficient-decay class would itself be an origin-sensitive
multiple-mixing theorem; Abel or Cesaro information alone cannot replace
ordinary convergence.

---

## 1. From arbitrary signed tuples to positive adjacent gaps

Let

```text
(n_0^(m),...,n_(r-1)^(m))                               (1.1)
```

be any sequence with all pairwise differences tending to infinity in
absolute value.  For each `m`, order the labelled times.  There are only
`r!` permutations, so every subsequence has a further subsequence on which
one permutation `sigma` is fixed and

```text
n_(sigma(0))^(m)<...<n_(sigma(r-1))^(m).                 (1.2)
```

Apply the common translation `-n_(sigma(0))^(m)`.  Invariance of `mu`
replaces the observables by the fixed role order
`f_(sigma(0)),...,f_(sigma(r-1))` and gives

```text
d_j^(m)=n_(sigma(j))^(m)-n_(sigma(j-1))^(m)>0,
min_j d_j^(m)->infinity.                                (1.3)
```

For ordered points, the minimum of all pairwise distances is the minimum
adjacent gap, so (1.3) is exactly the original separation condition.  No
original time is assumed positive, and invertibility is the only fact used
in the common shift.

It is therefore enough to prove the positive-gap corner limit for each of
the finitely many role permutations.  Conversely, if every ordered chamber
has the product limit, the usual subsequence criterion gives the product
limit for the original sequence: a bad subsequence would have a
constant-order further subsequence, which is impossible.

Put `s=r-1` and, for `d in N^s`, define cumulative positions

```text
D_0=0,             D_j=d_1+...+d_j.                    (1.4)
```

For bounded complex observables,

```text
c(d)=int product_(j=0)^s U^(D_j)f_j dmu.               (1.5)
```

Expansion into centered parts reduces set correlations to finitely many
arrays of this form.  In a least-failed-order induction, all arrays with
fewer than `r` nonconstant roles already have the required corner limit;
the only remaining term has all `f_j` centered.  The analytic statements
below do not assume that induction unless explicitly stated.

---

## 2. Exact nested-resolvent formula and norm classes

Let `H=L^2(mu)`, use

```text
Uf=f o T,
M_f g=fg,
R(z)=zU(I-zU)^(-1)=sum_(n>=1)z^nU^n.                   (2.1)
```

The series for `R(z)` converges in operator norm for `|z|<1` and

```text
||R(z)||<=|z|/(1-|z|).                                 (2.2)
```

### Proposition 2.1 (the ordered-gap resolvent)

For `z in D^s`, the series

```text
F(z)=sum_(d in N^s)c(d)z_1^(d_1)...z_s^(d_s)           (2.3)
```

converges absolutely and satisfies the exact formula

```text
F(z)=<1,M_(f_0)R(z_1)M_(f_1)R(z_2)...
                       M_(f_(s-1))R(z_s)f_s>.           (2.4)
```

In particular, with `M=product_j||f_j||_infinity`,

```text
|F(z)|<=M product_(j=1)^s |z_j|/(1-|z_j|).             (2.5)
```

#### Proof

Apply the rightmost resolvent first.  The coefficient of
`z_1^(d_1)...z_s^(d_s)` in the right side of (2.4) is

```text
int f_0(x) f_1(T^(d_1)x) f_2(T^(d_1+d_2)x)...
                     f_s(T^(d_1+...+d_s)x)dmu(x),       (2.6)
```

which is (1.5).  Absolute convergence follows from `|c(d)|<=M`, and
(2.5) follows either from the geometric series or from (2.2) and
`||M_f||=||f||_infinity`.  QED.

For radial dilates, Parseval gives the exact identity and universal bound

```text
||F(r_1 ., ...,r_s .)||_(H^2(T^s))^2
 =sum_(d in N^s)|c(d)|^2 product_j r_j^(2d_j)
 <=M^2 product_j r_j^2/(1-r_j^2).                      (2.7)
```

This is a family of finite radial norms, not membership of the undilated
function in `H^2(D^s)`.  The latter is exactly the additional assertion

```text
sum_d |c(d)|^2<infinity.                               (2.8)
```

Likewise, (2.5) places `F` only in the product analytic growth class with

```text
sup_(z in D^s) product_j(1-|z_j|)|F(z)|<=M.             (2.9)
```

It does not place `F` in `H^infinity`.

### 2.1 The only automatic positive kernel

Put

```text
V(z)=R(z_1)M_(f_1)R(z_2)...M_(f_(s-1))R(z_s)f_s in H.  (2.10)
```

Then

```text
K(z,w)=<V(w),V(z)>                                     (2.11)
```

is a positive analytic--anti-analytic kernel, and `F(z)` is its fixed
vector coefficient after multiplication by `f_0`.  This is the Gram
kernel attached to every Hilbert-valued analytic map.  Its diagonal obeys
only the square of the growth bound in (2.5).

It is not a Schur--Agler kernel.  No identity of the form

```text
1-S(z)overline(S(w))
 =sum_j(1-z_j overline(w_j))K_j(z,w),       K_j>=0,      (2.12)
```

has been obtained for `F` or for a lossless transform of its coefficients.
Multiplication by the positive operators `M_(1_A)` does not help: the
unitaries and intervening multiplications do not make the nested product a
positive-real Herglotz function.

A related synthesis formulation is useful.  Let

```text
H_d=product_(j=1)^s U^(D_j)f_j in L^2(mu).              (2.13)
```

Then `c(d)=int f_0 H_d dmu`.  If the synthesis map
`S:e_d mapsto H_d` were bounded from `ell^2(N^s)` to `L^2`, Bessel would
give `(c(d)) in ell^2` and solve the corner limit.  Neither mixing nor
positivity gives that Bessel estimate; persistent common weak components
make it fail in exactly the direction relevant to a hypothetical bad row.

---

## 3. Exact Abel boundary recursion

Fix a cut `1<=j<=s` and all gaps except `d_j`.  Define the fixed left and
right block observables

```text
L_(d_<j)(x)=f_0(x) product_(i=1)^(j-1)f_i(T^(D_i)x),

R_(d_>j)(x)=f_j(x)
 product_(i=j+1)^s f_i(T^(d_(j+1)+...+d_i)x).           (3.1)
```

Then

```text
c(d)=int L_(d_<j)(x)
       R_(d_>j)(T^(D_(j-1)+d_j)x)dmu(x).                (3.2)
```

Twofold mixing, with the other gaps fixed, gives

```text
lim_(d_j->infinity)c(d)
 =ell(d_<j) r(d_>j),

ell(d_<j)=int L_(d_<j)dmu,
r(d_>j)=int R_(d_>j)dmu.                               (3.3)
```

Let `F_left` and `F_right` be the lower-dimensional generating functions
of `ell` and `r`.  Absolute summability in all the fixed disk variables and
the scalar Abel theorem permit dominated passage through those sums.
Therefore

```text
lim_(t up 1)(1-t)F(z_1,...,z_(j-1),t,z_(j+1),...,z_s)
 =F_left(z_1,...,z_(j-1))
    F_right(z_(j+1),...,z_s).                           (3.4)
```

The empty-side generating function is interpreted as the corresponding
one-block mean.  No rate of mixing is used.

If the moment is replaced by its joint cumulant, independence across the
cut makes the right side zero.  Thus connected generating functions have
zero separate normalized Abel boundary.  Formula (3.4) also explains why
every nested order of Abel limits gives the lower-order factorization.
It gives no simultaneous coefficient estimate.

There is a further analytic trap.  For real `0<t<1`, the factor `(1-t)`
in (3.4) is positive and has the probabilistic Abel meaning.  Replacing it
by the analytic factor `(1-z)` does not give a bounded polydisk function:

```text
sup_(|w|=1) |(1-z)z/(1-zw)|
 =|1-z||z|/(1-|z|),                                    (3.5)
```

which diverges when `z` approaches boundary points away from `1`.
Hence the real Abel normalization cannot be inserted into a complex
maximum principle or a Schur class without a new estimate.

---

## 4. The optimal obstruction is already present at order two

For `r=2`, with centered bounded `f_0,f_1`, mixing gives

```text
c_n=int f_0 U^n f_1 dmu ->0.                           (4.1)
```

The universal series is `F(z)=sum_(n>=1)c_nz^n`.  Besides (2.5), (4.1)
implies the two little-growth estimates

```text
(1-r) sup_(theta)|F(r e^(i theta))| ->0,

(1-r^2)||F(r .)||_(H^2)^2
 =(1-r^2)sum_n|c_n|^2r^(2n)->0.                        (4.2)
```

To prove the first, split the sum at a fixed `N` and use
`sup_(n>N)|c_n|`; the second is the same Abel argument for `|c_n|^2`.
There is no uniform rate in (4.2).

### Proposition 4.1 (actual mixing failure of `H^2` and Hankel boundedness)

There is a mixing standard probability automorphism and a centered bounded
real observable `f` such that its correlation sequence

```text
c_n=<f,U^n f>                                          (4.3)
```

is Rajchman, while

```text
sum_(n>=1)|c_n|^2=infinity.                             (4.4)
```

For the same sequence, the shifted Hankel matrix

```text
Gamma=(c_(j+k+1))_(j,k>=0)                             (4.5)
```

is unbounded on `ell^2(N_0)`.

#### Proof

Use the symmetric purely singular Rajchman probability `sigma` of R-341,
which is equivalent to every convolution power, and its mixing Gaussian
automorphism.  Let `f` be the sign of a real first-chaos Gaussian.  The
Hermite expansion of the sign shows that the spectral measure `tau` of
`f` is a positive sum of odd convolution powers of `sigma`.  Hence
`tau~sigma`: it is symmetric, purely singular, and Rajchman.  The
coefficients in (4.3) are the Fourier coefficients of `tau` and tend to
zero.

If their positive half were square summable, symmetry would make all the
Fourier coefficients of `tau` square summable.  Plancherel would then make
`tau` an `L^2` density with respect to Haar measure, contradicting
singularity.  This proves (4.4).

Suppose (4.5) were bounded.  By Nehari's theorem there would be
`phi in L^infinity(T)` whose negative Fourier coefficients satisfy

```text
hat phi(-n)=hat tau(n),             n>=1.               (4.6)
```

Symmetry gives `hat tau(-n)=hat tau(n)`.  Thus the finite measure
`tau-phi m` has every negative Fourier coefficient equal to zero.  The F.
and M. Riesz theorem makes this measure absolutely continuous.  Since
`phi m` is absolutely continuous, so is `tau`, again a contradiction.
QED.

It follows that the correlation generating function in this genuine
mixing example is not `H^2`, hence not `H^infinity`; no bounded or compact
Hankel operator is available.  This is not a higher-order counterexample:
the Gaussian system is mixing of all orders.  It proves that the proposed
analytic norm is strictly stronger than the desired conclusion.

The qualitative growth in (4.2) is optimal.  Rajchman Fourier
coefficients, even for bounded Gaussian sign observables, can decay along
arbitrarily slow prescribed scales.  Finite-state primitive Markov chains
and finite-cylinder Bernoulli observables behave much better: their
transition/compression operators have a spectral gap (or finite
dependence), the corresponding nested resolvents extend past the unit
polydisk, and the coefficients decay exponentially (or eventually
factor).  Those are quantitative/symbolic hypotheses unavailable for an
arbitrary mixing transformation.

---

## 5. Why `H^infinity`, inner functions, and maximum principles do not bridge the gap

There is one valid sufficient coefficient theorem:

```text
F in H^2(D^s)  =>  (hat F(d)) in ell^2(N^s)
                 => hat F(d^(m))->0 whenever d^(m) leaves finite sets.
                                                               (5.1)
```

In particular `H^infinity subset H^2`, and every scalar Schur--Agler
function has the desired coefficient decay.  Proposition 4.1 proves that
none of these memberships follows from mixing and the exact resolvent
origin.

Even within the unit ball there is no **uniform** coefficient tail.  The
functions

```text
S_N(z)=z^N,
S_N(z_1,...,z_s)=z_1^N...z_s^N                         (5.2)
```

are inner and have norm one, while their coefficient at the escaping index
`N` is one.  A fixed `H^infinity` function has coefficients tending to
zero, but a weak-star compactness argument applied to functions or
normalizations which change with the graph stage cannot test a coefficient
whose index changes with that stage.  This is the analytic form of the
moving-observable error.

The multivariable boundary data supplied by (3.4) are also too thin for a
maximum principle.  They concern normalized approach to the special point
`1` in one variable with all other variables strictly inside the disk.
They are not bounded boundary values on the distinguished torus.  The
normalization `(1-|z|)` is nonanalytic, while the analytic normalization
`(1-z)` has the blow-up in (3.5).

---

## 6. Diagonal spikes defeat separate Abel, Cesaro, and positive kernels

For every `s>=2`, extend (0.5) to `Z^s` by

```text
a(k)=1_H(k),       H={(n,...,n):n in Z}.               (6.1)
```

Its positive-cone generating function is (0.6).  Every fixed coordinate
section tends to zero when that coordinate escapes, unless the other
coordinates move in exact lockstep.  Nevertheless

```text
a(n,...,n)=1.                                          (6.2)
```

For `s=2`, with `r,t up 1`,

```text
(1-r)(1-t) A(r,t)
 =(1-r)(1-t)rt/(1-rt)->0.                              (6.3)
```

The same calculation holds in all dimensions.  Box Cesaro means also
vanish: only `N` points of `[1,N]^s` lie on the diagonal, so their density
is `N^(1-s)`.  Every iterated Abel or Cesaro limit is zero as well.  Thus
all these averaged statements coexist with the forbidden ordinary corner
sequence (6.2).

This is not merely a signed-array pathology.  The indicator of a subgroup
is positive definite.  Explicitly, on

```text
ell^2(Z^s/H)
```

let `pi` be the quasi-regular representation and let `e_H` be the base
coset.  Then

```text
a(k)=<e_H,pi(k)e_H>.                                    (6.4)
```

Each individual coordinate generator acts as a nonzero regular
translation and is mixing, but the diagonal subgroup acts trivially.  For
`s=2` this is the bilateral-shift model `pi(m,n)=S^(m-n)` on `ell^2(Z)`.
Hence separate generator mixing plus a global positive-definite kernel is
still insufficient.  What fails is precisely joint escape in the
configuration group.

The model is not the nested multiplication coefficient (0.2) of one fixed
Koopman unitary.  It is an abstract analytic/operator obstruction, just as
Ledrappier's Frobenius resonances are genuine for a `Z^2` action but not an
example for one `Z`-automorphism.  Its role is to refute an inference from
separate boundary behavior and positivity alone.

---

## 7. Finite-partition chi-square positivity

Use fixed finite role partitions and the notation of R-257.  If
`psi_(i,k)` are centered orthonormal name functions, the full Hoeffding
defect is

```text
D(n_0,...,n_(r-1))
 =sum_(k_i>=1)|int product_i U^(n_i)psi_(i,k_i)dmu|^2>=0. (7.1)
```

With the fixed bounded partition kernels

```text
H_i(x,y)=sum_(k>=1)psi_(i,k)(x)psi_(i,k)(y),            (7.2)
```

and `V=U tensor U`, it has the exact one-system formula

```text
D(n)=int product_i V^(n_i)H_i d(mu tensor mu).          (7.3)
```

After ordering and taking adjacent gaps, its generating function therefore
has exactly the nested-resolvent form (2.4) for the product system.  It has
nonnegative coefficients, but the multiplication kernels `H_i` themselves
are signed.

If `0<=D(d)<=C`, then for positive real radii

```text
0<=product_j((1-r_j)/r_j)
       sum_(d in N^s)D(d)product_jr_j^(d_j)<=C.          (7.4)
```

This is simply the expectation of `D` at independent geometric gaps.  It
does not define a bounded analytic function after replacing the `r_j` by
complex `z_j`.  For the diagonal array, the putative analytic
normalization

```text
product_j((1-z_j)/z_j) A(z)                            (7.5)
```

has poles when `z_1...z_s=1` at boundary points where the individual
`z_j` are not one.  Thus coefficient positivity on the positive real cube
does not give a Herglotz or Schur function.

Pointwise probability positivity is equally compatible with (0.5).  For
`0<|rho|<1`, define for each gap tuple a law on fair signs by

```text
P_d(x_0,...,x_s)=2^(-r)[1+rho a(d)product_(i=0)^s x_i]. (7.6)
```

Every atom is positive, every proper marginal is product, and the full
binary defect (7.1) is

```text
D(d)=rho^2 a(d).                                       (7.7)
```

The family (7.6) need not be the collection of overlapping marginals of
one stationary process and is not claimed to have power-graph origin.  It
proves that nonnegativity, all finite probability inequalities, proper
product marginals, and even the positive-definite profile (6.4) do not
imply the corner limit.

One can package the finite interaction vectors into the positive Gram
kernel

```text
K(d,e)=<kappa_d,kappa_e>_(L^2(q)),
D(d)=K(d,d).                                            (7.8)
```

But positivity of `K` is tautological and imposes no Toeplitz relation in
`d-e`.  The diagonal-spike choice `kappa_d=rho a(d)v` passes (7.8).  A
Toeplitz positive lift would be stronger, yet (6.4) shows that even that
strength does not eliminate a diagonal subgroup.  The additional datum
would have to be joint mixing of the entire gap action, which is the
conclusion being sought.

---

## 8. Actual one-`T` tests versus abstract analytic models

The examples separate the premises carefully.

1. **Singular Rajchman Gaussian sign.**  This is an actual fixed bounded
   observable of one mixing `Z`-automorphism.  It proves that `H^2`,
   `H^infinity`, bounded Hankel, compact Hankel, and any uniform coefficient
   rate are unavailable already at order two.
2. **Bernoulli and primitive Markov systems.**  They are mixing of all
   orders and their cylinder/finite-state correlations have much stronger
   rational or exponentially decaying generating functions.  They test
   the resolvent formula positively but use special finite-memory or
   spectral-gap structure.
3. **R-230 regenerative Bernoulli correlation.**  This is one fixed
   all-orders-mixing `Z`-automorphism with a triple array in `c_0(Z^2)` but
   outside `B(Z^2)`.  Therefore the raw higher correlation need not have a
   global Fourier--Stieltjes, Herz--Schur, or fixed-entry operator-valued
   positive representation.  It satisfies the desired corner limit; it
   refutes only the proposed analytic lift.
4. **Diagonal subgroup/bilateral shift and noisy parity.**  These satisfy
   the abstract positive-kernel and finite probability ledgers and violate
   the corner conclusion.  They do not have nested one-`T` multiplication
   origin.
5. **Ledrappier/XOR resonances.**  Algebraic `Z^2` actions genuinely realize
   sparse higher-order resonances while each relevant lower-dimensional
   direction can look mixing.  They confirm the diagonal-spike geometry
   for another group, but are not admissible counterexamples for the
   present `Z` problem.

Thus the only stresses which violate the desired ordinary coefficient
limit are deliberately outside the one-`T` class.  Conversely, the actual
one-`T` examples show that every proposed standard Hardy/Hankel/Toeplitz
norm is already too strong.  What remains possible is only a new,
origin-specific analytic class strictly between separate Abel boundary
factorization and the false global norms; defining such a class without
building the desired corner limit into its axioms is the substantive step.

---

## 9. Strength and quantifier audit

1. A fixed `H^2` bound would prove more than required: it makes the
   coefficients tend to zero whenever the multi-index leaves every finite
   set, whereas multiple mixing in one ordered chamber asks only for all
   adjacent gaps to tend to infinity.
2. The `H^2/H^infinity` premise is false for actual mixing one-`T`
   coefficients at `r=2`; global Fourier--Stieltjes/Toeplitz premises are
   false for actual Bernoulli triple coefficients by R-230.
3. The separate Abel recursion (3.4), real-geometric bound (7.4), box
   Cesaro decay, and density-one coefficient decay are insufficient for an
   ordinary corner limit, as (6.1)--(6.3) show exactly.
4. No rate of mixing is inserted.  Finite-state Markov and Bernoulli
   calculations are tests, not hypotheses used for the general system.
5. The finite-partition defect keeps fixed partitions and fixed bounded
   kernels.  Its positivity is not promoted to a complex positive-real
   function or a Toeplitz kernel without proof.
6. The operator kernel (2.11) is recorded as a non-Toeplitz Gram kernel;
   compactness, Schatten membership, a Bessel synthesis bound, and an
   Agler decomposition are all explicitly unproved and are false under the
   standard stronger interpretations audited above.
7. Every signed tuple is handled by a common shift and one of finitely many
   role orderings.  The conclusion for all ordered chambers would return to
   the original arbitrary sequence by the subsequence criterion; no
   positive-time restriction remains.
8. The diagonal, bilateral-shift, noisy-parity, and Ledrappier models are
   not called counterexamples to multiple mixing for a `Z`-automorphism.
   They isolate the exact false analytic implication.  Abel or Cesaro
   convergence is nowhere substituted for the requested ordinary limit.

**Status.**  Completed exact resolvent, growth-class, boundary,
finite-partition positivity, and provenance audit.  The nested Koopman
formula survives.  The hoped-for Hardy/Schur/Hankel premise fails already
for an actual bounded two-point coefficient of a mixing transformation,
while separate Abel boundary data and even global positive definiteness
permit simultaneous diagonal spikes.  No unrestricted order descent is
claimed.
