# R-188: local stationary extension of every translation-consistent finite law

## 0. Result and relevance

This note tests a genuinely one-generator necessary condition.  If a finite
array is sampled as

```text
(G o T^n)_(n in F)
```

from one stationary `Z`-process, then its Walsh moments must agree whenever
two subsets of `F` are integer translates.  In addition, all moment and Gram
matrices obtained from all translates must be simultaneously positive.

Near the fair product law, these requirements have no hidden finite
content.  More precisely, the obvious partial-translation equalities are
locally sufficient: every sufficiently small finite law satisfying them is
the exact `F`-marginal of a two-sided mixing finite-state Markov process.
The proof uses a finite-range Gibbs family whose pressure Hessian at the
Bernoulli point is the identity on translation classes of Walsh characters.

As a consequence, every fixed-depth soft tower from R-187, after shrinking
its nonzero parameter, is the exact joint law of one fixed sign sampled at
finitely many arbitrarily separated powers of one mixing Markov shift.  A
Sidon labeling already proves this for an arbitrary near-product fair law.
Using the coordinatewise `S_3^D` symmetry available in R-187 gives more:
the labels may be the genuine additive box

```text
b(v)=sum_(j=1)^D B_jv_j,             v in {0,1,2}^D,
```

with all finite face-lattice addition equations retained.  Thus R-187 does
not merely pass abstract finite positivity tests: at each fixed depth it
has an exact finite cyclic-orbit chart with one standard `T`, one standard
observable, and the prescribed additive cube geometry.

The construction changes the Markov system, observable, interaction range,
and weights when the depth changes.  Hence this is a local-universality
theorem, not a counterexample.  It identifies the remaining possible
obstruction as unbounded coherence in the same fixed `(T,G)`, rather than a
finite positive-definiteness, stationary-extension, or additive-label
condition.

---

## 1. Finite stationary consistency

Let `F` be a nonempty finite subset of `Z`.  On

```text
Omega_F={-1,1}^F
```

write, for nonempty `A subset F`,

```text
chi_A(x)=product_(a in A)x_a,
m_eta(A)=integral chi_A d eta.                         (1.1)
```

Call a probability law `eta` on `Omega_F`
**translation-consistent** if

```text
m_eta(A)=m_eta(B)
whenever A,B subset F are nonempty and B=A+t
for some t in Z.                                      (1.2)
```

Condition (1.2) is necessary for stationary extension.  Indeed, if
`eta=Law((X_n)_(n in F))` for a stationary process, stationarity gives

```text
E product_(a in A)X_a
 =E product_(a in A)X_(a+t).                          (1.3)
```

Let `C_F` be the finite set of integer-translation classes of nonempty
subsets of `F`, and choose one representative `A_c subset F` for every
`c in C_F`.  Walsh inversion shows that the affine space of signed laws
satisfying (1.2) has local coordinates

```text
(m_eta(A_c))_(c in C_F).                              (1.4)
```

At the fair product law all these coordinates vanish.

---

## 2. A finite-range Gibbs family

Translate `F` once so that `min F=0`, and put `R=max F`.  On the full
two-sided sign shift `Omega={-1,1}^Z`, define the finite-range potential

```text
phi_theta(x)=sum_(c in C_F) theta_c chi_(A_c)(x),
theta in R^(C_F).                                     (2.1)
```

Here every `chi_(A_c)` is read in the window `[0,R]`.  Let `P(theta)` be
the pressure of this one-dimensional potential and `mu_theta` its
equilibrium Gibbs state.

If `R=0`, then `F` is a singleton and the theorem below is immediate from
the iid Bernoulli family with a variable one-site bias.  In the transfer-
matrix description that follows, assume `R>=1`.

For completeness, these objects require no nonunique Gibbs-state
selection.  Use states in `{-1,1}^R`; two states are connected when their
last `R-1` signs equal the first `R-1` signs of the next state, and give
the edge the strictly positive weight obtained from (2.1).  The underlying
de Bruijn graph is irreducible and has a self-loop, hence its weighted
matrix is primitive.  Perron--Frobenius supplies a unique stationary
Markov measure.  Its two-sided shift is invertible and mixing.  The simple
Perron eigenvalue, its eigenvectors, `P(theta)`, and all finite cylinder
moments depend real-analytically on `theta`.

Standard differentiation of this finite transfer matrix gives

```text
partial_(theta_c)P(theta)
 = integral chi_(A_c) d mu_theta.                     (2.2)
```

At `theta=0`, `mu_0` is the fair iid Bernoulli law.  The pressure Hessian
is the integrated covariance matrix

```text
partial_c partial_d P(0)
 =sum_(k in Z)
   Cov_(mu_0)(chi_(A_c),chi_(A_d+k)).                 (2.3)
```

The sum is actually finite.  Every nonempty fair Bernoulli Walsh character
has mean zero, and orthogonality gives

```text
integral chi_(A_c)chi_(A_d+k)d mu_0
 ={1, A_c=A_d+k,
   0, otherwise.}                                    (2.4)
```

The chosen representatives belong to different translation classes.  A
nonempty finite set cannot equal a nonzero translate of itself.  Therefore
the only nonzero term in (2.3) is `c=d,k=0`, and

```text
D^2P(0)=I_(C_F).                                      (2.5)
```

This identity is the origin-sensitive positive-definiteness calculation:
it simultaneously includes all translate overlaps rather than checking one
finite marginal in isolation.

---

## 3. Local stationary extension theorem

### Theorem 3.1

For every finite nonempty `F subset Z`, there is a neighborhood `U_F` of
the fair product law, relative to the affine space of
translation-consistent laws on `{-1,1}^F`, such that every `eta in U_F`
is exactly the `F`-marginal of a two-sided mixing finite-state Markov
process.

The realizing process may be chosen from the analytic Gibbs family (2.1).

#### Proof

Define the moment map

```text
M(theta)=
 (integral chi_(A_c)d mu_theta)_(c in C_F)
 =nabla P(theta).                                     (3.1)
```

Equations (2.2) and (2.5) give

```text
M(0)=0,                 DM(0)=I.                      (3.2)
```

The finite-dimensional inverse function theorem gives neighborhoods `V`
of `0` in parameter space and `W` of `0` in moment space such that
`M:V->W` is an analytic diffeomorphism.

Let `eta` be translation-consistent and sufficiently close to the fair
law that

```text
(m_eta(A_c))_c in W.                                  (3.3)
```

Choose `theta in V` with `M(theta)` equal to (3.3).  For an arbitrary
nonempty `A subset F`, choose `c` and `t` with `A=A_c+t`.  Stationarity of
`mu_theta` and translation consistency of `eta` give

```text
integral chi_A d mu_theta
 =integral chi_(A_c)d mu_theta
 =m_eta(A_c)=m_eta(A).                                (3.4)
```

The empty Walsh moment is one for both laws.  All `2^|F|` Walsh moments
of the `F`-marginal of `mu_theta` therefore equal those of `eta`; Walsh
inversion makes the two laws identical.  The transfer matrix in Section 2
is primitive, so its two-sided Markov shift is mixing.  QED.

### Corollary 3.2 (all finite moment matrices)

Every `eta in U_F` extends to one stationary probability measure on the
whole sign shift.  Consequently, for every finite list of translated
Walsh polynomials `W_1,...,W_N` and scalars `z_1,...,z_N`, including lists
whose translate windows extend arbitrarily far beyond `F`,

```text
sum_(i,j) conjugate(z_i)z_j
 integral conjugate(W_i)W_j d mu_theta >=0.           (3.5)
```

Thus all Toeplitz, Hankel, Gram, and higher polynomial positivity tests are
satisfied simultaneously, not merely the positivity of the prescribed
`F`-law.  The realizing process has full support and exponential Markov
mixing.

---

## 4. Scalar Sidon labels remove all finite stationary constraints

Call `F` an oriented Sidon set if every nonzero difference `a-b`, with
`a,b in F`, has a unique ordered representation.

### Lemma 4.1

If `F` is oriented Sidon and `A,B subset F` have at least two elements,
then

```text
B=A+t  implies t=0 and B=A.                           (4.1)
```

#### Proof

Choose distinct `a_1,a_2 in A`.  Their translates
`b_i=a_i+t` lie in `B`, and

```text
a_1-a_2=b_1-b_2 !=0.                                 (4.2)
```

Uniqueness of the ordered representation gives `a_i=b_i`, so `t=0` and
then `A=B`.  QED.

For every `N` and gap bound `L_0`, an oriented Sidon set of size `N` and
minimum gap above `L_0` is obtained by scaling

```text
{0,4,4^2,...,4^(N-1)}.                                (4.3)
```

Indeed, in a difference `4^a-4^b`, `a>b>=1`, the 2-adic valuation
determines `b` and the remaining odd factor determines `a`; a difference
from zero is a power of two and cannot equal such a difference.  Scaling
preserves uniqueness and makes every gap arbitrarily large.

### Corollary 4.2 (arbitrary near-product law with common marginals)

Let `eta` be a law on `N` signs, sufficiently close to fair product, and
assume all its one-site marginals are fair.  Given `L_0`, label its
coordinates by an oriented Sidon set `F` of size `N` and gap above `L_0`.
Then there are one invertible mixing finite-state Markov shift `T`, one
fixed fair coordinate sign `G`, and the times `F` such that

```text
Law((G o T^n)_(n in F))=eta.                          (4.4)
```

#### Proof

By Lemma 4.1 the only distinct subsets of `F` which are translates of one
another are singletons.  Their moments agree because all one-site
marginals are fair.  Hence `eta` is translation-consistent, and Theorem
3.1 applies.  QED.

The same conclusion holds with a common nonfair one-site marginal; one
then uses the singleton coordinate in the moment map.  Fairness is stated
because it is the case needed below.

---

## 5. Exact additive cyclic-orbit charts for every fixed R-187 depth

Fix a depth `D`.  The R-187 law

```text
eta_D(rho) on {-1,1}^([3]^D)                          (5.1)
```

has fair one-cell marginals and depends continuously on `rho`, with

```text
eta_D(0)=uniform product.                             (5.2)
```

The first statement follows from the fair one-cell marginals of
`P_rho` and the projective face construction; the second is part of the
finite-dimensional positivity induction in R-187.  Section 4.1 of R-187
also shows that the correction can be chosen so that

```text
eta_D(rho) is invariant under S_3^D,                  (5.3)
```

where the `j`-th copy of `S_3` permutes the three values of coordinate
`j` simultaneously throughout the array.

Choose positive integers `B_1,...,B_D` so rapidly increasing that

```text
B_j>4 sum_(i<j)B_i                         (j>=2),    (5.4)
```

and put

```text
L(v)=sum_j B_jv_j,
F_D=L({0,1,2}^D).                                     (5.5)
```

Scaling all `B_j` by one common integer makes the minimum gap in `F_D`
larger than any prescribed bound.  Condition (5.4) makes `L` injective on
`{-2,-1,0,1,2}^D`: in a nonzero vector, the contribution of its largest
nonzero coordinate dominates the sum of all earlier contributions.

### Lemma 5.1 (partial translations of the additive box)

The law obtained by labeling `eta_D(rho)` with `F_D` through `L` is
translation-consistent.

#### Proof

Let nonempty index sets `A,B subset {0,1,2}^D` satisfy

```text
L(B)=L(A)+t.                                          (5.6)
```

For `v in A`, write its translated point as `w(v) in B`.  If
`delta(v)=w(v)-v`, then `L(delta(v))=t`.  Every `delta(v)` belongs to
`{-2,-1,0,1,2}^D`, so injectivity of `L` on this difference box makes it
one fixed vector `delta`, independent of `v`.  Hence

```text
B=A+delta.                                            (5.7)
```

For each coordinate `j`, addition by `delta_j` maps the finite set of
values appearing in that coordinate of `A` injectively into
`{0,1,2}`.  Extend this partial bijection to a permutation
`pi_j in S_3`.  The coordinatewise permutation
`pi=(pi_1,...,pi_D)` sends every `v in A` to `v+delta`, hence sends `A`
to `B`.  Invariance (5.3) makes the two Walsh moments equal.  This is
exactly translation consistency.  QED.

Theorem 3.1, Lemma 5.1, and (5.2) give an `epsilon'_D>0` such that, for
every

```text
0<|rho|<min(epsilon_D,epsilon'_D),                    (5.8)
```

there are one mixing finite-state Markov shift `T_D` and one fixed fair
sign `G_D` satisfying the exact identity

```text
Law((G_D o T_D^(L(v)))_(v in [3]^D))=eta_D(rho).      (5.9)
```

Thus every proper-slab law, every face law, every pair-face law, both full
channel identities, every interlevel identity available through depth
`D`, and the nonzero `P_rho` line coefficient occur inside the finite
moment table of literal powers of one fixed observable in one mixing
`Z`-system.  All those statements concern only the displayed finite set of
times; the Markov shift remains mixing because the gap is finite even when
chosen extremely large.

Every coordinate-axis line in (5.9) is sampled at the literal three times

```text
c, c+B_j, c+2B_j,                                    (5.10)
```

and every cell time is the sum of its selected axis increments.  Thus all
finite additive face equations are retained, rather than hidden by an
arbitrary enumeration.  Equation (5.9) is stronger than abstract
positivity of R-187.  It also
shows why a singular-support test on one finite cluster cannot work: the
realizing process is a full-support primitive Markov chain.

The word "finite" is essential.  Once `T_D` is fixed, it is a primitive
Markov shift and hence mixing of all orders.  Along any sequence of copies
of the chart whose minimum gap tends to infinity, its law tends to product;
it does not keep (5.9).  Prescribing a larger finite gap changes the Gibbs
interaction/system constructed above.  Therefore (5.9) is not a weak
off-diagonal graph limit and is not called graph origin here.

---

## 6. Exact boundary and audits

The theorem retains, at each fixed depth:

* one standard probability space;
* one invertible mixing `Z`-automorphism;
* one fixed standard sign observable;
* an exact law, not an approximation;
* arbitrarily large signed-time gaps;
* simultaneous positivity of every global translated moment matrix.

It deliberately does not retain the one unbounded clause needed for the
original problem: the system `T_D`, sign `G_D`, interaction range, weights,
and allowed neighborhood of `rho=0` may all depend on `D`.  No one fixed
`(T,G)` realizes an unbounded tower with one fixed nonzero `rho`.  This is
an infinite/coherent restriction, not a further positivity or additive
condition on a fixed finite law.

Quantifier checks:

1. The inverse-function neighborhood is chosen after the finite set `F`
   is fixed.  No uniform radius in `D` or in the Markov range is asserted.
2. Every realization in (5.9) is exact for its finite target law.  There is
   no limiting system whose mixing property is inferred from varying
   approximants.
3. The arbitrarily large gap is still a fixed finite gap inside each
   realizing system; no contradiction with Markov mixing is claimed.
4. Negative times cause no issue: a common translation puts `F` in
   `[0,R]`, and the resulting two-sided shift is invertible.
5. Full moment-matrix positivity in (3.5) comes from an actual global
   stationary law.  It is not inferred formally from positivity of the
   finite marginal.
6. No all-orders conclusion is drawn from a special Markov model.  The
   result is an adversarial local-extension theorem identifying what a
   successful off-diagonal-origin invariant must still use.
