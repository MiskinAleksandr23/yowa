# R-052: bounded coboundaries and mixed root derivatives

## 0. Verdict

At a least failed order there is an exact cohomological reduction which is
slightly stronger than the usual density statement.  Every bounded centered
observable has uniformly bounded coboundary approximants

```text
h_N=f-(1/N) sum_(k=0)^(N-1) U^k f=(I-U)g_N,
||h_N||_infinity <= 2||f||_infinity,                    (1)
```

and the resulting multilinear approximation is uniform over the entire root
lattice.  If all `r` entries are bounded coboundaries, their correlation is
the full mixed difference

```text
C=product_(i=0)^(r-1)(I-tau_(rho_i)) A,
sum_i rho_i=0.                                          (2)
```

There is also an exact root-box telescoping identity.  It proves uniform
Cesaro cancellation, and rules out a bad correlation which persists on a
growing local root box.  It does not rule out an isolated bad sequence.

This failure is sharp at the level of all the functional properties presently
available.  A compact metrizable WAP sparse-marker model has a bounded `A`
for which (2) has unit spikes on fully separated arithmetic-progression
configurations, vanishes on every fixed root line and every collision
boundary, satisfies the exact two-escaping-directions annihilation law, and
obeys all root-box telescoping identities.  Its bad diagonal matrix is the
positive Gram matrix `delta_(ij)`.  A separate Riesz-product construction
makes `A` positive definite (and hence gives every Hilbert Gram inequality)
while retaining the derivative spikes and all boundary limits.  The first
model deliberately is not a global Hilbert coefficient; the second
deliberately fails the two-step annihilation identity.  Having both properties
would already supply the spectral diagonal-promotion theorem isolated in
R-046.

Thus bounded-coboundary density, positivity/Gram tests, lower-order boundary
factorization, the exact relation `sum rho_i=0`, WAP, and ordinary
multivariate telescoping do not by themselves prove multiple mixing.  The
first unavailable assertion is an origin-sensitive mechanism which turns one
bad off-diagonal value into a nonzero root-box average (or, equivalently in
the known WAP formulation, excludes the sparse transient marker).  That
assertion has the strength of the unrestricted order-`r` conclusion.

## 1. The root lattice and the exact derivative identity

Let

```text
Lambda=Z^r/Z(1,...,1),          rho_i=[e_i] in Lambda.   (3)
```

Then `Lambda` has rank `r-1` and

```text
rho_0+...+rho_(r-1)=0.                                  (4)
```

For bounded `g_0,...,g_(r-1)` and `x=[t_0,...,t_(r-1)]`, put

```text
A_g(x)=integral product_i U^(t_i) g_i dmu.              (5)
```

This is well defined on the quotient: adding the same integer to all `t_i`
applies one common power of `U` to the integrand and leaves its integral
unchanged.  Write

```text
(tau_y F)(x)=F(x+y).                                    (6)
```

**Lemma 1.1 (mixed-root derivative).**  If

```text
h_i=(I-U)g_i,
```

then, for every `x in Lambda`,

```text
C_h(x):=integral product_i U^(t_i)h_i dmu
       =P A_g(x),
P:=product_i(I-tau_(rho_i)).                            (7)
```

**Proof.**  Expand the product.  Choosing the `-Ug_i` term for the indices
in `E` adds one to exactly those absolute times, and hence gives

```text
sum_(E subset {0,...,r-1})
  (-1)^|E| A_g(x+sum_(i in E)rho_i),
```

which is (7).  No ordering or sign assumption on the absolute times was
used.  QED.

The group-ring involution `tau_y |-> tau_(-y)` and (4) give

```text
P^vee=product_i(I-tau_(-rho_i))=(-1)^r P.               (8)
```

Thus `P` is symmetric when `r` is even and antisymmetric when `r` is odd;
neither parity makes it a positive or elliptic operator.  For `r=3`, (7)
reduces to the particularly transparent divergence identity

```text
P=sum_i (tau_(-rho_i)-tau_(rho_i)).                     (9)
```

Characters on `Lambda` already show that (4), (8), and boundedness alone
cannot be a maximum principle: for a character nontrivial on every root,
`P chi` is a nonzero constant multiple of `chi`.

### 1.1 Every root slice vanishes

If `T` is twofold mixing, then for each fixed `x` and each `i`,

```text
C_h(x+k rho_i) -> 0             as |k|->infinity.       (10)
```

Indeed, all factors other than `U^(t_i+k)h_i` form one fixed bounded
observable, while `integral h_i=0`; (10) is exactly twofold mixing.  Notice
that the transverse point `x` is fixed.  There is no uniformity in `x`.

## 2. Uniformly bounded coboundary density

The usual Hilbert-space assertion `closure Ran(I-U)=L^2_0` is enough for
pointwise multilinear approximation only if the sup norms of the
approximants are controlled.  Here that control is available explicitly.

**Lemma 2.1 (bounded mean-ergodic coboundaries).**  If `T` is ergodic and
`f in L^infinity` has mean zero, define

```text
E_N f=(1/N)sum_(k=0)^(N-1)U^k f,
g_N=sum_(k=0)^(N-2) ((N-1-k)/N) U^k f,
h_N=f-E_Nf.                                             (11)
```

Then

```text
h_N=(I-U)g_N,
||h_N||_infinity<=2||f||_infinity,
||h_N-f||_2=||E_Nf||_2 ->0.                             (12)
```

**Proof.**  Subtracting the two shifted triangular sums in (11) gives
`f-E_Nf`.  The sup-norm bound follows from
`||E_Nf||_infinity<=||f||_infinity`.  The mean ergodic theorem sends `E_Nf`
in `L^2` to the invariant projection of `f`, which is zero by ergodicity and
centering.  QED.

In particular, bounded coboundaries are dense in `L^2_0`.  This also has the
standard orthogonality proof: a centered vector orthogonal to
`(I-U)L^infinity` is fixed by `U^*`, hence is zero.  Lemma 2.1 is stronger
because it supplies the uniform sup-norm bound needed below.

**Lemma 2.2 (uniform multilinear approximation).**  For bounded centered
`f_0,...,f_(r-1)`, let `h_(i,N)` be (11), and let `C_f,C_(h_N)` be their root
correlation arrays.  Then

```text
||C_f-C_(h_N)||_(l^infinity(Lambda)) ->0.               (13)
```

**Proof.**  The telescoping expansion of a difference of two products and
Cauchy--Schwarz give, uniformly in all integer times,

```text
|C_f(x)-C_(h_N)(x)|
 <=sum_j ||f_j-h_(j,N)||_2
       product_(i<j)||h_(i,N)||_infinity
       product_(i>j)||f_i||_infinity.                  (14)
```

Use (12) in (14).  QED.

There is an equivalent useful identity.  Put

```text
Q_(N,i)=(1/N)sum_(k=0)^(N-1)tau_(k rho_i).              (15)
```

Multilinearity gives exactly

```text
C_(h_N)=product_i(I-Q_(N,i))C_f,                        (16)
```

and hence

```text
||C_f-product_i(I-Q_(N,i))C_f||_infinity ->0.           (17)
```

Thus actual centered correlations are uniformly high-pass in every root
direction.  Section 5 shows that even (17) does not exclude sparse spikes.

### 2.1 Reduction at a least failed order

Suppose inductively that `T` is mixing of every order below `r`.  Expanding
each bounded observable into its mean and centered part shows that order-`r`
mixing is equivalent to

```text
C_f(x_m)->0                                             (18)
```

for all bounded centered `f_i` and every fully separated `x_m`: every proper
term is handled by the induction hypothesis.  By Lemma 2.2, it would suffice
to prove (18) when all `f_i` are bounded coboundaries.  This reduction is
uniform in the moving tuple and therefore extends, by simple-function and
`L^2` approximation, to indicator sets without a hidden tuple-dependent
error.

## 3. Exact lower-order boundary values

The boundary data available from the induction hypothesis can also be
stated without any positive-time convention.

**Lemma 3.1 (cluster-partition boundary formula).**  Let `x_m=[t^(m)]` be a
sequence in `Lambda`.  Pass to a subsequence so that every difference
`t_i^(m)-t_j^(m)` is either eventually constant or tends to infinity in
absolute value.  Let `pi` be the partition into the classes with eventually
constant differences.  If `2<=q:=|pi|<r` and `T` is mixing of order `q`,
then, after choosing one representative in each block and writing the fixed
internal offsets as `d_i`,

```text
integral product_i U^(t_i^(m))f_i dmu
 -> product_(B in pi) integral product_(i in B)U^(d_i)f_i dmu.             (19)
```

**Proof.**  For each block `B`, the internal product

```text
F_B=product_(i in B)U^(d_i)f_i
```

is fixed and bounded.  The reference times of distinct blocks have all
pairwise differences tending to infinity.  Apply order-`q` mixing to the
`q` observables `F_B`.  QED.

If the `f_i` are centered and `pi` has a singleton block, the limit in (19)
is zero.  Partitions such as `2+2` need not have zero boundary value; (19),
not an unjustified all-zero boundary condition, is the exact statement.
The sparse model below has zero on every collision boundary, which is a
permitted special case and is stronger than the vanishing needed to test a
putative maximum principle.

## 4. Multivariate telescoping and its exact limitation

Let `B=PA`, where `A` is any bounded scalar array on `Lambda`.  Define

```text
S_(N,i)=sum_(k=0)^(N-1)tau_(k rho_i).                   (20)
```

Since all translations commute,

```text
S_(N,i)(I-tau_(rho_i))=I-tau_(N rho_i).
```

Multiplying these identities gives the full root-box formula

```text
sum_(0<=k_0,...,k_(r-1)<N)
 B(x+sum_i k_i rho_i)
 =product_i(I-tau_(N rho_i))A(x).                      (21)
```

Consequently

```text
|N^(-r) sum_k B(x+sum_i k_i rho_i)|
 <=2^r||A||_infinity/N^r,                              (22)
```

uniformly in `x`.  Because of (4), the `N^r` indices in (21) map with
multiplicity to a rank-`r-1` box; the identity and the bound remain literal.
The relation also makes the endpoint polynomial in (21) symmetric or
antisymmetric as in (8).

More generally, summing over a Følner set gives a boundary estimate.  For a
finite `F subset Lambda`, factor off one root difference to obtain

```text
|sum_(y in F)B(x+y)|
 <=2^(r-1)||A||_infinity |F triangle (F-rho_i)|.        (23)
```

Thus every such mixed derivative has zero uniform Cesaro mean.

**Corollary 4.1 (local-plateau criterion).**  Let `N_m->infinity`.  If

```text
sup_(0<=k_i<N_m)
 |B(x_m+sum_i k_i rho_i)-c| ->0,                        (24)
```

then `c=0`.  The same conclusion holds if the left side of (24) is replaced
by convergence to `c` in the normalized root-box average.

If the separation margin of `x_m` is much larger than `N_m`, every point in
the box is still fully separated.  Hence (24) would be a valid local-to-global
mechanism.  Ordinary mixing supplies no such plateau: it controls fixed
root translates one at a time, whereas `N_m` grows with the bad tuple.  The
next section gives an exact isolated-spike model, so replacing the ordinary
limit by (22) is genuinely only a Cesaro conclusion.

## 5. A WAP mixed derivative with exact sparse diagonal spikes

Assume `r>=3` and identify `Lambda` with `Z^d`, `d=r-1`, by normalizing the
zeroth absolute time to zero.  Then

```text
rho_0=-(1,...,1),       rho_i=e_i (1<=i<=d).             (25)
```

Take the fully regular vector

```text
v=(1,2,...,d)                                             (26)
```

and a superlacunary even sequence, for example

```text
M_k=2^(2^(k+2)).                                         (27)
```

Let

```text
S={M_k v:k>=1},               A=1_S.                    (28)
```

Every nonzero translate of `S` meets `S` only finitely.  Indeed, a
nonparallel translate has empty intersection, while a parallel translate
would require `M_j-M_k` to equal one fixed integer; the gaps in (27) tend to
infinity.

**Lemma 5.1.**  `A` is WAP on `Lambda`.

**Proof.**  Use Grothendieck's double-limit criterion.  If two existing
binary iterated limits of `A(a_i+b_j)` differed, thin the two sequences to a
strict triangular matrix: in one orientation every sufficiently far entry
of each fixed row is one, while every sufficiently far entry of each fixed
column is zero.  The row translations may be assumed distinct, since a
repeated row makes the two limits equal.  Two distinct rows would then give
infinitely many points in the intersection of two distinct translates of
`S`, contrary to the preceding paragraph.  The reverse orientation uses
two columns in the same way.  QED.

Let `P` be (7), with like translates combined, and choose the nonzero support
point

```text
s_*=rho_0.                                               (29)
```

Its coefficient in `P` is `-1`.  The only duplication among subset sums
`sum_(i in E)rho_i` is between `E=emptyset` and the full set: if two subset
sums agree, their indicator vectors differ by an integral constant vector,
so the subsets are equal or are those two exceptional subsets.

Put

```text
B=PA,             y_k=M_kv-s_*.                         (30)
```

After discarding finitely many `k`,

```text
B(y_k)=-1.                                               (31)
```

To see this, a term indexed by another support point `s` could be nonzero
only if

```text
(M_k-M_l)v=s_*-s
```

for some `l`.  For each of the finitely many `s`, this either has no solution
or asks for two `M`'s to differ by one fixed integer, and hence has no
solution for large `k`.  Since the coordinates `0,M_k,2M_k,...,dM_k`, up to
the fixed offset `s_*`, have mutual gaps tending to infinity, `(y_k)` is a
fully separated sequence.  It is in fact an arithmetic-progression
configuration, not merely an arbitrary sparse shape.

The support of `B` lies in the finite union

```text
union_(s in supp P)(S-s).                               (32)
```

It follows at once that:

1. every affine root line contains only finitely many support points of
   `B`, so `B(x+n rho_i)->0` as `|n|->infinity` for every fixed `x,i`;
2. every sequence lying in a fixed-width collision tube
   `|t_i-t_j|<=R` is eventually outside (32), because
   `(i-j)M_k+O(1)` is unbounded;
3. `B` obeys (21)--(23), being the literal mixed derivative `PA`;
4. `B` is WAP, because WAP is translation invariant and closed under finite
   linear combinations.

It also obeys the stronger two-direction identity available for actual
least-order correlations.

**Lemma 5.2 (two escaping clusters annihilate).**  If `g_i,h_j` both leave
every finite subset of `Lambda`, then, whenever the iterated limits exist,

```text
lim_i lim_j B(x+g_i+h_j)
=lim_j lim_i B(x+g_i+h_j)=0                             (33)
```

for every fixed `x`.

**Proof.**  Let `K` be the pointwise orbit closure of `A` in
`{0,1}^Lambda`.  Finite intersections of distinct translates imply

```text
K={tau_g A:g in Lambda} union {1_{ {g} }:g in Lambda} union {0}.           (34)
```

Indeed, a pointwise cluster of escaping translates can have two ones only
if two distinct translates of `S` have infinite intersection; singletons
occur by recentering at `M_kv`, and zero is the remaining possibility.
Every cluster map of an escaping translation sends the orbit layer in (34)
to the singleton/zero layers and sends every singleton to zero.  The
composition of any two such cluster maps is therefore the constant zero
map.  Evaluating the finite translated linear combination `PA` proves (33).
QED.

This is exactly the diagonal/iterated distinction, not just separate
root-line decay.  To make it numerical, after thinning once more put

```text
a_i=(M_i/2)v,
b_j=(M_j/2)v-s_*.
```

The lacunarity of `(M_i)` gives

```text
(-B)(a_i+b_j)=delta_(ij).                               (35)
```

For `i=j` this is (31).  For `i!=j`, the number
`(M_i+M_j)/2` stays an unbounded distance from every `M_l`, even after any
of the finitely many fixed scalar corrections coming from `supp P`.
Both `(a_i)` and `(b_j)` are fully directional.  The matrix in (35) is a
positive Gram matrix (the Gram matrix of an orthonormal sequence), both
iterated limits are zero, and its coupled diagonal is one.

Finally, `K` is compact metrizable and WAP.  Passing to `Prob(K)` makes the
translations positive affine homeomorphisms and the escaping cluster maps
positive affine square-zero maps.  Thus positivity of the ambient dynamics,
affinity, metrizability, WAP, Gram positivity of the critical matrix, the
exact root relation, the exact derivative identity, all fixed boundary
limits, and the two-step law still do not create an ordinary diagonal
limit.  This model is not asserted to be the graphical off-diagonal orbit
of one mixing automorphism; that provenance is exactly what a successful
extra lemma would have to use.

### 5.1 The high-pass property does not repair the model

The model also satisfies the uniform approximation property (17).  Indeed,

```text
Q_(N,i)(I-tau_(rho_i))=(I-tau_(N rho_i))/N,             (36)
```

so

```text
||Q_(N,i)B||_infinity<=2^r||A||_infinity/N.             (37)
```

Expanding `I-product_i(I-Q_(N,i))` and using (37) proves

```text
||B-product_i(I-Q_(N,i))B||_infinity=O_r(1/N).          (38)
```

Thus even the strongest uniform consequence of the explicit mean-ergodic
coboundary approximation is compatible with (31).

## 6. A positive-definite Riesz-product test

The previous model retains the exact WAP two-step identity, but its base
array `A` is not positive definite.  Positivity by itself can also be tested
sharply.

Choose integers `L_k`, all divisible by an integer `D` larger than every
possible scalar correction in `supp P-s_*`, and satisfying

```text
L_(k+1)>3 sum_(j<=k)L_j.                                (39)
```

On the dual torus of `Lambda`, let `0<eta<=1` and take the weak-star limit
of the probability measures with densities

```text
product_(k=1)^N (1+eta cos(2 pi <L_kv,z>)).             (40)
```

Strong dissociation in (39) makes every density have integral one and makes
all Fourier coefficients stabilize.  If `nu` is the limiting Riesz product,
then

```text
A(n)=nu_hat(n)                                          (41)
```

is positive definite, its Fourier support is contained in the line `Zv`,
and

```text
A(L_kv)=eta/2.                                          (42)
```

The divisibility choice of `D` and the same support calculation as in
Section 5 give, exactly,

```text
(PA)(L_kv-s_*)=-eta/2.                                  (43)
```

Every root slice and every collision boundary still tends to zero because
the Fourier support line `Zv` meets an affine root line in at most one point
and is fully regular away from the origin.  Since `A` is positive definite,
all matrices `[A(x_p-x_q)]` are positive semidefinite.  Moreover `PA` is a
global Hilbert-space matrix coefficient (equivalently a Fourier--Stieltjes
function), so it satisfies the standard Cauchy--Schwarz and Gram
factorizations available from a unitary representation.

This model cannot also satisfy (33).  For example, sums of two distinct
frequencies have coefficient `(eta/2)^2`, so a suitable fixed translate of
`(PA)(L_i v+L_j v+g)` has a nonzero iterated limit.  This is not an accident:
a global Fourier--Stieltjes coefficient together with the translated
two-step annihilation law forces the bad diagonal to vanish by the spectral
square argument recorded in R-046.  The contrast between Sections 5 and 6
locates the exact gap: actual higher correlations have the two-step law and
are WAP, but ordinary twofold mixing has not made their joint root-lattice
array a Hilbert coefficient.

One may realize (41) as a two-point coefficient of a Gaussian
`Z^(r-1)`-action whose individual root subactions are mixing while the full
action is nonmixing along `L_kv`.  This is only an adversarial model for the
proposed root-lattice lemma, not a counterexample for a single
`Z`-automorphism.

## 7. Parity, LFSR, and quantifier audits

1. **Finite parity/LFSR systems.**  On a finite cyclic orbit every centered
   function is an exact bounded coboundary: summing once around the cycle
   solves `(I-U)g=f`.  Linear trace/LFSR models can simultaneously have all
   proper coordinate collections independent and one moving parity circuit.
   Hence all finite algebraic derivative identities and all finite Gram
   tests tolerate a higher spike.  Their periods move and the finite systems
   are not mixing; the missing estimate is precisely uniformity between the
   mixing threshold and the growing circuit.

2. **Arithmetic progressions.**  The choice (26) makes the spike in (31)
   occur at `(0,M_k,2M_k,...,(r-1)M_k)`, up to one bounded root offset.
   Therefore the abstract cohomological conditions do not even eliminate a
   fixed-slope ray, much less arbitrary pairwise-separated tuples.  The
   bounded offset can be absorbed into the fixed observables, so it is not a
   positive-time or normalization artifact.

3. **Negative times and changing order.**  The quotient formulation (3)
   and the cluster formula (19) use absolute differences.  All formulas are
   invariant under a common signed shift, and no ordering of the times was
   imposed.

4. **Ordinary versus Cesaro.**  Equations (21)--(23) give uniform Cesaro
   cancellation.  Equation (31) gives an ordinary subsequential limit of
   modulus one in the same array.  No density-one, Følner, or averaged
   conclusion can replace the target limit.

5. **Sparse maximum tests.**  Selecting `y_k` near the supremum of `|B|`
   does not help: (35) is already a diagonal matrix with maximal diagonal
   and zero rows/columns at infinity.  Positivity of that matrix supplies no
   local plateau around `y_k`.

## 8. Comparison with R-035 and R-046

The independent calculation above agrees with, and sharpens in one
direction, the two earlier routes.

- R-035's nested cube lemma factors an expectation only when each new cube
  direction is chosen after the preceding observable and directions are
  fixed.  Formula (21) is an exact algebraic cube for all directions, but it
  gives a signed boundary cancellation, not a positive product of fixed
  means.  On a moving bad tuple the observable to which mixing would be
  applied also moves, so coordinatewise divergence of a chosen cube does not
  justify the required diagonal factorization.  The marker (30) is the
  explicit sparse-spike version of this quantifier failure.

- R-046 proves that actual least-order correlation arrays are jointly WAP
  and satisfy the translated two-step annihilation law.  Lemmas 5.1--5.2
  show that adding the exact mixed-coboundary range condition `B=PA`, all
  boundary values, and the uniform high-pass property (38) still leaves its
  WAP square-zero marker intact.  Section 6 confirms the complementary fact:
  replacing WAP by a global Hilbert/Fourier--Stieltjes representation would
  eliminate the marker, but that representation is exactly what diagonal
  multiplication fails to provide for arbitrary higher correlations.

## 9. Surviving lemma and exact gap

The strongest unconditional output of this family is the following package.

**Theorem 9.1 (cohomological package at a least failed order).**  Let `T` be
mixing and mixing of every order below `r`.  For every bounded centered
`r`-tuple, its correlation array is a uniform sup-norm limit of arrays
`P A_N`, with `P` given by (7), `sum rho_i=0`, and bounded `A_N`.  Every such
approximant has the exact root-box cancellation (21), while the original
array has the exact cluster-boundary formula (19), vanishes on every fixed
root line, and satisfies the uniform high-pass identity (17).  Independently,
R-046 supplies joint WAP and two-step annihilation.

Every assertion in this theorem keeps arbitrary signed, pairwise-separated
tuples and ordinary (not averaged) convergence.  The package still admits
the WAP derivative model of Section 5.

The first unresolved assertion can be stated precisely as follows:

> From the singular graph origin of `C`, prove that a nonzero value along a
> fully separated sequence forces a nonzero limiting average on root boxes
> whose side tends to infinity but is `o` of the separation margin, or prove
> another graph-origin identity which excludes the WAP mixed-derivative
> marker.

By Corollary 4.1 this assertion would prove order-`r` mixing.  Conversely,
the marker shows it does not follow from the cohomological, WAP, positivity,
boundary, or two-step identities listed here.  Applied to genuine
off-diagonal correlations, the assertion rules out exactly every bad
order-`r` sequence, so without an additional independently proved structure
the step is equivalent in theorem strength to the target order-`r`
conclusion.  This route is therefore blocked at origin-sensitive
ordinary-to-local-Cesaro promotion, not at coboundary density or
telescoping.
