# R-410 — Fixed-generator infinitary coherence: threshold-enriched diagonals and the polynomial-phase stress

## 0. Outcome

This note reopens the infinitary standard-copy issue only after fixing all
four pieces that survive R-351, R-389, R-401, and R-403:

```text
one finite generating partition P;
one pairwise-separated bad row sequence p(m);
one adaptive block sequence L_m with L_m/g_m->0;
one preassigned table of all lower-order mixing-tail thresholds.       (0.1)
```

There are three conclusions.

1. **The R-389 diagonal can carry the complete tail table.**  Every block
   length is frozen until the physical row has passed the convergence
   threshold for that block, the Fannes tolerance, the separation bound
   `g_m>=jL_m`, all previously enumerated mixing thresholds, and the
   threshold for the current moving block.  Thus no stage-varying
   observable is needed, and no mixing modulus is silently assumed.
2. **Compact entropy profiles do not close the argument.**  Once a
   sublinear block-entropy envelope, all lower-order tail thresholds, and
   all top-row defects are fixed, the corresponding constraints are closed
   in the compact space of stationary finite-alphabet laws.  Nonemptiness
   of all their finite intersections would already produce a zero-entropy
   transformation mixing through order `r-1` and failing at order `r`.
   That finite-intersection property is the counterexample construction,
   not a consequence of compactness.  The R-389 graph-span inequality is
   still the strongest entropy inequality.
3. **There is a single fixed-generator zero-entropy stress at every
   order.**  An irrational unipotent skew shift has a finite symbolic
   factor in which every `r-1` distinct coordinate symbols are independent,
   while one fixed family of functions has a persistent pure order-`r`
   defect on every dilated arithmetic row.  The same finite coordinate
   partition is used at every scale.  Its block entropy is only `O(log L)`.
   It nevertheless is not mixing: one fixed block of length `r-1`
   approximates a rotation eigenfunction, so one fixed mixing-tail modulus
   stays bounded away from zero at every distance.  Consequently the
   proper role-block laws fail to become product for every adaptive
   `L_m->infinity`, even when `L_m/g_m->0`.

The skew stress is the maximal clean replacement for R-351's moving-word
models: it realizes the complete fixed-coordinate pure-top pattern in one
ergodic zero-entropy process, with one fixed finite generator.  It does not
realize the full lower-order process mixing required by (0.1), and the
failure is visible at one explicit, fixed block complexity.  A nonmixing
process satisfying every tail threshold in (0.1) cannot exist, by the
definition and monotone-class extension of mixing.

In the hard character sector, the row shapes are

```text
(u^a-1)^(r-1),                                          (0.2)
```

and their gcd descends to the fixed quasi-eigenfunction obstruction.  This
recovers R-403's hard Bezout mechanism.  For a genuinely soft top
coefficient, R-403's tensorization audit prevents that descent.  No new
compact or entropy-profile invariant for the soft sector is obtained.

---

## 1. Fixed data from a least failed order

Let `r>=3`.  Start with the exact R-389 reduction: `(X,mu,T)` is mixing
through order `r-1`, has zero entropy, `P` is one fixed finite generator,
and after sorting and a common translation there is one row sequence

```text
0=p_0(m)<p_1(m)<...<p_(r-1)(m),
g_m=min_(i<j)(p_j(m)-p_i(m))->infinity.                 (1.1)
```

The off-diagonal laws have a nonproduct proper-product limit `lambda`.
For length `L`, write

```text
E_L=H_mu(P_[0,L)),
K_L=H_lambda(all r role blocks of length L),
Delta_L=rE_L-K_L.                                       (1.2)
```

R-389 proves

```text
Delta_L increases to infinity,       Delta_L=o(L),      (1.3)
```

and constructs `L_m->infinity`, `L_m/g_m->0`, for which the full physical
row-block law is close at the Fannes scale to the `lambda` block law.

We now record all lower-order mixing thresholds before making that
diagonal choice.

For `2<=s<=r-1`, block radius `k`, and tolerance `epsilon>0`, let

```text
alpha^(s)_(k,N)(nu_P)                                   (1.4)
```

be the supremum, over `s` integer starts whose pairwise distances are at
least `N`, and over events in the corresponding translates of the finite
block algebra `sigma(P_[0,k])`, of

```text
|nu_P(intersection_(i<s) C_i)-product_(i<s)nu_P(C_i)|. (1.5)
```

Changing `N` by `2k+2` converts without consequence between separation of
starts and separation of supports.  Because `T` mixes through order
`r-1`, for every fixed `(s,k,q)` there is a finite integer

```text
N(s,k,q) such that alpha^(s)_(k,N(s,k,q))<=1/q.         (1.6)
```

Choose one such table once and for all.  The functions and block algebras
in (1.4) are fixed before the tail is taken.

### Proposition 1.1 (threshold-enriched adaptive diagonal)

The R-389 lengths may be chosen so that, in addition to its total-variation
and entropy conclusions,

```text
for every fixed (s,k,q),
g_m-L_m >= N(s,k,q) eventually,                         (1.7)
```

and the current moving block of length `L_m` lies beyond a tail threshold
whose tolerance is small enough to control its full finite atom table and
its Fannes modulus.

#### Proof

Choose increasing `ell_j` with

```text
Delta_(ell_j)>=j.                                       (1.8)
```

Let `A` be the alphabet of `P`.  Choose `epsilon_j downarrow0` so that

```text
epsilon_j r ell_j log|A|+h_2(epsilon_j)<=1/j.           (1.9)
```

For every `s<=r-1`, choose a rational `delta_(j,s)>0` so small that

```text
(1/2)|A|^(s ell_j) delta_(j,s)<=epsilon_j.              (1.10)
```

Use a threshold from the fixed table (1.6), after refining its rational
tolerance, which makes every `s`-tuple of atoms of the length-`ell_j`
block algebra accurate to `delta_(j,s)`.  Denote the maximum of these
finitely many current-block thresholds by `B_j`.  Also let

```text
C_j=max {N(s,k,q):2<=s<=r-1, s,k,q<=j}.                 (1.11)
```

For the one fixed block length `ell_j`, convergence of the physical row
law to the `lambda` block law gives a finite row-convergence threshold.
Enlarge it until, for every later row,

```text
TV(row law at ell_j, lambda law at ell_j)<=epsilon_j,
g_m>=j ell_j,
g_m-ell_j>=max(B_j,C_j).                                (1.12)
```

This is legal because `ell_j` is fixed while the threshold is selected and
`g_m->infinity`.  Make the resulting indices `M_j` strictly increasing and
put

```text
L_m=ell_j                 when M_j<=m<M_(j+1).           (1.13)
```

Equations (1.8), (1.9), and the first line of (1.12) are exactly the
R-389 total-variation/Fannes diagonal.  The second line gives
`L_m/g_m<=1/j`.  Equations (1.11)--(1.13) give (1.7).

For the moving block itself, (1.10) and summation over the finite atom
table turn the current tail bounds into total-variation product estimates
for every proper role family.  This duplicates the proper-product
conclusion already obtained from the cluster, now with the tail thresholds
and their quantifiers explicit.  QED.

The order is important:

```text
fix P and the physical row sequence;
fix the complete table N(s,k,q);
choose ell_j;
wait until row convergence and every threshold in (1.12) holds;
only then let L_m take the value ell_j.                 (1.14)
```

No observable, partition, or decoder changes with `m`.

---

## 2. The compact entropy/tail profile and why it is theorem-strength

Let `M_sigma(A^Z)` be the compact space of stationary laws.  For a
deterministic sequence `b_L`, consider the following constraints on a law
`nu`:

```text
H_nu(P_[0,L))<=b_L                         for every L; (2.1)
alpha^(s)_(k,N(s,k,q))(nu)<=1/q            for all s,k,q; (2.2)
|Gamma_(p(m),f)(nu)|>=eta                  for every m. (2.3)
```

Here `f=(f_0,...,f_(r-1))` is one fixed tuple of coordinate or finite-block
functions and `p(m)` is one fixed separated row sequence.

Each finite-block entropy in (2.1) is continuous in `nu`.  For fixed
`s,k,N`, (1.4) is a supremum of countably many continuous cylinder
functionals and is lower semicontinuous, exactly as in R-401.  Hence the
sublevel in (2.2) is closed.  Each fixed marked-row condition (2.3) is
closed.  Intersections of any prescribed collection of these constraints
are therefore compact.

### Proposition 2.1 (the finite-intersection boundary)

Suppose `b_L/L->0` and every finite subset of (2.1)--(2.3), with the same
preassigned threshold table, is jointly satisfiable.  Then there is a
stationary finite-alphabet law of zero entropy whose canonical shift mixes
through order `r-1` and has the persistent order-`r` defect (2.3).

#### Proof

Order all constraints in one countable list and take the decreasing compact
sets obtained from their initial segments.  The finite-intersection
hypothesis and compactness give a law in their full intersection.
Equation (2.1) makes its entropy rate zero.  Equation (2.2), followed by
cylinder approximation with a time-uniform symmetric-difference bound,
gives mixing through every order `s<=r-1`.  Equation (2.3) gives failure at
order `r`.  The coordinate partition generates the canonical shift, so
this is a statement about the whole transformation.  QED.

For `r=3`, Proposition 2.1 is already the classical mixing-versus-
threefold-mixing endpoint.  Thus compactness has only repackaged the
problem.  Primitive Markov, cyclic-word, and tower models may satisfy any
finite family after increasing their memory and tail thresholds, but they
do not satisfy the already fixed infinite table.

The entropy part adds no missing coercivity.  Along Proposition 1.1, the
one-source identity remains

```text
(r-1)E_(L_m)-o(1)<=E_(D_m+L_m),                        (2.4)
```

where `D_m` is the physical row diameter.  Both sides are compatible with
every concave sublinear profile discussed in R-389.  Translating the top
interaction gives R-403's packing cost `1/(D_m+1)`; it vanishes as the row
diameter escapes.  To obtain a contradiction from (2.1) would still require
a uniform comparison of entropy at the incomparable scales `L_m` and
`D_m+L_m`.

---

## 3. A single fixed-generator polynomial-phase stress

The next construction shows that even an extremely small entropy profile
does not exclude the finite-coordinate H-XOR pattern once the tail table is
removed.

Fix `r>=3` and put

```text
d=r-1.                                                    (3.1)
```

Let `alpha in R/Z` be irrational.  On `X=(R/Z)^d` with Haar probability,
define the affine unipotent map

```text
T_alpha(x_0,...,x_(d-1))
 =(x_0+x_1, x_1+x_2, ..., x_(d-2)+x_(d-1),
   x_(d-1)+alpha).                                       (3.2)
```

Write `Z_n(x)` for the first coordinate of `T_alpha^n x`.  The binomial
identity gives, for every signed integer `n`,

```text
Z_n=sum_(j=0)^(d-1) binom(n,j)x_j+binom(n,d)alpha
                                                     mod 1. (3.3)
```

The linear part of (3.2) has determinant one, so Haar measure is invariant.
It is useful to record the elementary ergodicity proof.  If
`chi_k(x)=exp(2pi i k dot x)`, then Koopman sends `chi_k` to a scalar
multiple of `chi_(A^T k)`, where `A` is the unipotent linear part.  Unless

```text
k=(0,...,0,k_(d-1)),                                    (3.4)
```

the orbit of `k` under `A^T` is infinite, so an invariant `L^2` function
has zero Fourier coefficient there.  For (3.4), invariance also requires
`exp(2pi i k_(d-1)alpha)=1`, forcing `k_(d-1)=0`.  Thus `T_alpha` is
ergodic.

It is not weakly mixing.  The character

```text
H(x)=exp(2pi i x_(d-1))                                 (3.5)
```

satisfies

```text
H o T_alpha=exp(2pi i alpha)H.                          (3.6)
```

The map has zero entropy; an explicit symbolic entropy bound is proved in
Section 5, so no entropy formula for affine maps is needed.

### Proposition 3.1 (`d`-wise independent coordinate phases)

For every `s<=d` and every `s` distinct integers
`n_1,...,n_s`, the variables

```text
Z_(n_1),...,Z_(n_s)                                     (3.7)
```

are independent Haar circle variables.

#### Proof

For `s=d`, the linear part of the evaluation map has matrix

```text
M_(i,j)=binom(n_i,j),             0<=j<d.               (3.8)
```

Its determinant is the generalized Vandermonde determinant

```text
det M=product_(i<j)(n_j-n_i)/product_(j=0)^(d-1) j!,   (3.9)
```

a nonzero integer.  Therefore the associated homomorphism from `T^d` to
`T^d` is onto and pushes Haar measure to Haar measure.  The affine term in
(3.3) only translates the image.  The case `s<d` follows by projection,
or by using the first `s` columns in the same argument.  QED.

### Proposition 3.2 (one pure top defect on every dilated row)

Put

```text
c_i=(-1)^(d-i) binom(d,i),              0<=i<=d.        (3.10)
```

For every positive integer `a`,

```text
sum_(i=0)^d c_i Z_(ia)=a^d alpha             mod 1.     (3.11)
```

Consequently, with `chi_c(z)=exp(2pi i c z)`,

```text
integral product_(i=0)^d chi_(c_i)(Z_(ia))dmu
 =exp(2pi i a^d alpha),                                (3.12)
```

which has modulus one, while every proper subfamily in the row is
independent and every displayed character has mean zero.

#### Proof

The left side of (3.11) is the `d`th finite difference with step `a`.
It kills the terms `binom(n,j)` for `j<d` and sends `binom(n,d)` to
`a^d`.  Equation (3.12) follows by exponentiating.  Proper independence is
Proposition 3.1.  QED.

Thus the rows

```text
p_i(m)=i a_m,             0<=i<=d,                     (3.13)
```

have minimum gap `g_m=a_m->infinity` and a persistent pure top defect for
one fixed tuple of functions.  Complex functions are harmless.  If a real
witness is required, expand the fixed characters into real and imaginary
parts.  There are only finitely many resulting real tuples; since the
complex moment has modulus one, a finite-pigeonhole subsequence retains a
nonzero moment for one fixed real tuple.

---

## 4. One fixed finite generator, not moving characters

The circle characters in Section 3 can be frozen into one finite
partition.  Let

```text
b_j=(-1)^((d-1)-j)binom(d-1,j),          0<=j<d.        (4.1)
```

Fix `epsilon>0` sufficiently small.  Choose one finite partition `P` of
the circle into intervals so fine that, for every integer in the finite
set

```text
{c_0,...,c_d,b_0,...,b_(d-1)},                         (4.2)
```

there is a `P`-measurable step function `phi_k`, bounded by one, satisfying

```text
||phi_k-chi_k||_infinity<=epsilon.                      (4.3)
```

Let

```text
Y_n=P(Z_n)                                               (4.4)
```

and let `nu` be the law of `Y` on the finite-alphabet full shift.  Work
from now on in the symbolic factor `(A^Z,nu,sigma)`.  Its coordinate
partition is one fixed finite generator by construction.  The functions
`phi_k` are fixed functions of that one coordinate; they do not vary with
`a` or with `m`.

Because measurable coordinatewise factors preserve independence,
Proposition 3.1 gives

```text
every d distinct variables Y_n are jointly independent.                (4.5)
```

Telescoping a product of unit-bounded functions in (3.12) gives, uniformly
in every positive `a`,

```text
| integral product_(i=0)^d phi_(c_i)(Y_(ia))dnu
     -exp(2pi i a^d alpha) |
 <=(d+1)epsilon.                                        (4.6)
```

Also `|integral phi_(c_i)dnu|<=epsilon`.  Therefore the absolute pure-top
defect of this one fixed finite-alphabet tuple is at least

```text
1-(d+1)epsilon-epsilon^(d+1).                           (4.7)
```

It is greater than `1/2` after choosing `epsilon` once.  This is a
single-law, single-generator realization of the finite-coordinate
H-stationary XOR stress at all scales.

The symbolic factor is ergodic because the skew shift is ergodic.  It has
zero entropy by Section 5.  It will fail mixing for the fixed block reason
in Section 6, not because its observable changes or because a periodic
stage is substituted for a limit.

---

## 5. The entropy profile is only logarithmic

Let

```text
E_L=H_nu(Y_[0,L)).                                      (5.1)
```

Suppose the interval partition `P` has `K` endpoints.  On the fundamental
cube `[0,1)^d`, a boundary of the time-`n` partition has the form

```text
sum_(j=0)^(d-1) binom(n,j)x_j
 = t-binom(n,d)alpha+k                                  (5.2)
```

for an endpoint `t` and an integer `k`.  For `0<=n<L`, the coefficients in
(5.2) have size `O_d(L^(d-1))`, so only `O_d(L^(d-1))` values of `k` meet
the unit cube.  Across all `L` times and all `K` endpoints, there are

```text
O_(d,K)(L^d)                                             (5.3)
```

ordinary affine hyperplanes.

An arrangement of `M` hyperplanes in `R^d` has at most
`sum_(j=0)^d binom(M,j)=O_d(M^d)` cells.  The name
`Y_[0,L)` is constant on each cell outside a null boundary.  Hence

```text
number of positive P_[0,L) atoms <=C_(d,P)L^(d^2),
E_L<=d^2 log L+O_(d,P)(1).                              (5.4)
```

In particular

```text
h(nu)=0.                                                 (5.5)
```

Thus ordinary entropy rate, entropy dimension based on powers of `L`, and
the broad concave sublinear envelopes allowed in R-389 all fail to exclude
this coherent fixed-coordinate stress.  It is substantially smaller than
profiles such as `sqrt L` which already defeated the graph-span comparison.

---

## 6. The exact fixed-complexity tail failure

The finite-difference coefficients (4.1) give the exact identity

```text
product_(j=0)^(d-1) chi_(b_j)(Z_j)
 =exp(2pi i x_(d-1))=H(x).                              (6.1)
```

Indeed the left exponent is the `(d-1)`st forward difference of `Z` at
zero; the `binom(n,d)alpha` term contributes zero there.  Define the one
fixed length-`d` block function

```text
G(Y_[0,d))=product_(j=0)^(d-1) phi_(b_j)(Y_j).          (6.2)
```

Equations (4.3) and (6.1) give

```text
||G-H||_infinity<=d epsilon.                            (6.3)
```

By (3.6), for every integer `n`,

```text
| integral G overline(G o sigma^n)dnu
       -exp(-2pi i n alpha) |
 <=2d epsilon.                                          (6.4)
```

Also `|integral Gdnu|<=d epsilon`.  Taking `epsilon` still smaller if
necessary gives

```text
|Cov_nu(G,overline(G o sigma^n))|>=1/2
                                             for every n. (6.5)
```

For real unit-bounded functions on two finite block algebras, the standard
layer-cake argument bounds covariance by four times the event coefficient.
Decomposing complex functions into real and imaginary parts changes the
constant to at most sixteen.  After translating the first copy of `G` to
`[-d+1,0]`, (6.5) therefore gives

```text
alpha_(d-1,N)(nu)>=1/32                 for every N,    (6.6)
M_(d-1,1/64)(nu)=infinity.                              (6.7)
```

The exact constants are unimportant; the block complexity `d-1` is fixed.

At lower complexities the opposite statement is exact.  If

```text
2(k+1)<=d,                                               (6.8)
```

then two disjoint `k`-block algebras involve at most `d` distinct
coordinates, so (4.5) makes them independent.  Thus

```text
alpha_(k,N)(nu)=0                                        (6.9)
```

once `N` is large enough merely to separate the supports.  The stress can
pass every one-coordinate pair test and many bounded-complexity tests while
failing at the single fixed complexity which reveals the quasi-eigenvalue.

Now choose any `a_m->infinity` and any `L_m->infinity` with
`L_m/a_m->0`; for example `L_m=floor(sqrt(a_m))`.  Once `L_m>=d`, the first
two role blocks at starts `0` and `a_m` contain the two copies of `G` in
(6.5).  If their joint law were close in total variation to the product of
their marginals, every unit-bounded covariance would be small.  Instead
(6.5) gives a uniform positive total-variation lower bound.  Hence

```text
Law(Y_[0,L_m),Y_[a_m,a_m+L_m))
 stays a fixed distance from
Law(Y_[0,L_m)) tensor Law(Y_[0,L_m)).                   (6.10)
```

The adaptive density condition `L_m/g_m->0` is therefore not enough.  The
current-block threshold in Proposition 1.1 is indispensable.  This process
does not furnish a least-order counterexample because its least failure is
already visible in the two-block algebra (6.2).

---

## 7. Relation to translated pressure and hard gcd descent

In the character calculation, the row polynomial is

```text
P_a(u)=sum_(i=0)^d c_i u^(ia)=(u^a-1)^d.               (7.1)
```

Equation (3.11) is the affine hard relation

```text
P_a(S)Z=a^d alpha.                                      (7.2)
```

For two coprime integers `a,b`,

```text
gcd(P_a,P_b)=(u-1)^d.                                   (7.3)
```

Over `Q[u,u^(-1)]`, a finite Bezout identity expresses `(u-1)^d` in the
ideal generated by `P_a,P_b`; clearing denominators gives a nonzero integer
multiple over the integral Laurent ring.  In the present explicit model the
fixed affine relation already holds directly:

```text
(u-1)^d Z=alpha,                                        (7.4)
```

whose `(d-1)`st difference is precisely the eigenfunction exposed in
Section 6.  This is R-403's hard-character mechanism in a fully coherent
one-process model.  All translates and all row scales spend the same
rank-one Laurent budget; they do not create independent entropy penalties.

The finite partition makes the character equations uniformly approximate,
but it was chosen once and the approximation is arbitrarily close to hard.
For a genuinely soft coefficient bounded away from one, R-403 shows that
noninteractive tensor powers do not harden it, and growing Bezout
coefficients prevent a uniform error descent.  Thus (7.3) is a useful
restricted invariant, not a solution of the soft least-order problem.

---

## 8. What is and is not excluded

The combined audit is

```text
R-351 finite H-stationary/cyclic stresses
  --fixed P and one law--> polynomial-phase stress of Sections 3--6
  --full tail table--> excluded at the fixed threshold (6.7).           (8.1)
```

Entropy does not perform the second arrow: the stress already satisfies
the strong logarithmic bound (5.4).  Compactness does not perform it either:
fixing all thresholds and all bad rows makes finite-intersection
nonemptiness equivalent to the desired counterexample.  The threshold table
itself performs the arrow, and requiring its finiteness at every block
complexity is exactly lower-order mixing.

A single stationary nonmixing process cannot satisfy the complete twofold
tail table and then fail mixing “somewhere else”; Proposition 2.2 of R-401
extends cylinder tails to all measurable events.  What one can do, and what
Sections 3--6 do without any moving observable, is push the failure above
all coordinate tests and expose the first missing block threshold exactly.

For a genuine bad row from a mixing system, Proposition 1.1 rules out this
escape.  It leaves the R-389 data

```text
Delta_(L_m)->infinity,
Delta_(L_m)=o(L_m),
L_m=o(g_m),
all proper role-block laws product,
all fixed tail thresholds already passed,               (8.2)
```

together with the sparse graph-span bound (2.4).  Neither the logarithmic
stress nor any H-stationary finite model realizes (8.2).  Conversely, no
new scale comparison or soft interaction invariant has been derived from
(8.2).

---

## 9. Quantifier ledger

The legal positive order is

```text
fix T, P, the bad row sequence, and its cluster;
fix all numbers N(s,k,q);
choose a block length ell_j and Fannes tolerance;
wait until row convergence, gap, and every required tail threshold hold;
hold ell_j fixed until the next stage is licensed.       (9.1)
```

The polynomial stress uses

```text
one irrational alpha;
one affine transformation T_alpha;
one finite interval partition P;
one fixed tuple of P-step functions;
one arbitrary separated arithmetic-row sequence.        (9.2)
```

Nothing in (9.2) changes with the stage.  Its entropy profile and all
coordinate proper-product identities are coherent at every scale.  The
failure of (9.1) is the one fixed infinite threshold (6.7), and that same
failure gives the uniform role-block obstruction (6.10).

The remaining positive target would need an invariant which uses (8.2) but
is strictly weaker than assuming the desired order-`r` mixing.  Ordinary
block entropy, entropy dimension, translated pressure, weak compactness,
and finite H-stationary coherence do not provide one.
