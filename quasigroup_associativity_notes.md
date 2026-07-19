# R-099: sum grids, medial quasigroup skeletons, and the norm-one factor

## 0. Verdict

There is a genuine identity peculiar to the one-orbit off-diagonal origin.
Let `r>=3`, put `s=r-1`, and let a separated sequence of `r`-fold
off-diagonal joinings converge to a proper-product joining `lambda`.  Form
an `r by r` array at the sum times

```text
p_i(m)+p_j(l),              0<=i,j<=s.                 (0.1)
```

First let `l` tend to infinity with `m` fixed, and only afterwards let `m`
tend to infinity.  The resulting array has every row and every column with
law `lambda`, while its upper-left `s by s` block has law
`mu^(s^2)`.  This uses neither an exchange of limits nor a common diagonal
`m=l`.

Consequently, if `lambda` is the graph of one `(r-1)`-ary operation `F`,
then `F` satisfies the entropic, or medial, matrix identity

```text
F(F(each row)) = F(F(each column))                     (0.2)
```

for `mu^(s^2)`-almost every matrix.  For `r=3`, this is

```text
(a*b)*(c*d)=(a*c)*(b*d).                               (0.3)
```

Thus the singular graph origin really gives more than invariance and
proper-product marginals.  An invariant graph joining built from
nonabelian multiplication does not satisfy (0.3) and cannot have this
off-diagonal origin.

The identity is mediality, not associativity.  A strict `s`-ary medial
quasigroup is affine over an abelian group by the Evans extension of the
Bruck--Murdoch--Toyoda theorem.  In a strict Borel/Haar model, diagonal
equivariance makes `T` affine over a compact metrizable abelian group.  A
mixing affine `Z`-automorphism of such a group is mixing of all orders, so
the strict medial graph cannot be a bad off-diagonal cluster point.  This
completely eliminates finite full-support Latin skeletons and every graph
skeleton already supplied in a strict compact quasigroup model.

There is a measure-theoretic qualification in the argument as originally
recorded here.  The grid proves the medial
identity only almost everywhere.  Applying the pointwise Evans theorem
requires either a strict conull quasigroup model or an almost-everywhere
rectification theorem.  Repeated-variable and repeated-constant
substitutions in an algebraic proof are not licensed by Fubini alone.  This
note does not silently insert that rectification theorem for an arbitrary
nonatomic measurable quasigroup.  R-107
(`ae_quasigroup_rectification_notes.md`) proves a compact ergodic
displacement reduction under genuine measurable two-sided divisions, but
its normalizer and all-arity commutator steps remain unproved; the
qualification is therefore not closed there.

The homogeneous norm-one sign sector has no such gap and is completely
excluded.  If one centered sign `g` satisfies

```text
product_(i=0)^s g(x_i)=epsilon                         (0.4)
```

almost surely under `lambda`, its whole-orbit process law `nu` obeys

```text
nu=delta_c * nu^(*s),                                 (0.5)
```

where `c` is the constant `epsilon` process.  Fourier coefficients are
therefore zero or have modulus one, so `nu` is Haar measure on a
shift-invariant coset of a closed subgroup of the binary full shift.  The
annihilator of that subgroup is an ideal in the one-variable PID
`F_2[u,u^(-1)]`: a nonzero ideal gives a finite subgroup, incompatible with
nontrivial mixing, while the zero ideal gives the full Bernoulli shift.  In
the latter case every nonempty separated sign product is already zero,
contradicting (0.4) directly.  This argument handles every
finite `r`, every sign of `epsilon`, and arbitrary signed separated times.

No soft conclusion follows.  For every `|rho|<1` and every `s>=2` there is
an explicit `(s+1) by (s+1)` sign array whose upper-left block is iid and
whose every row and column has noisy-parity law of parameter `rho`.  Shared
edge noise makes the two bottom-cell constructions agree.  Thus the exact
grid constraints retain a soft top-order selector and do not lower its
arity.

## 1. Least-order setup and notation

Assume that `r>=3` is a least failed mixing order.  Thus `T` is mixing of
every order below `r`.  After a common time translation, write the chosen
time rows as

```text
p(m)=(p_0(m),...,p_s(m)),       p_0(m)=0,
s=r-1,                                                (1.1)
```

with

```text
min_(i!=j)|p_i(m)-p_j(m)| -> infinity.                (1.2)
```

No ordering or positivity is imposed on the other `p_i(m)`.  Passing to a
subsequence on a countable determining algebra, let

```text
lambda_m=Law((T^(p_i(m))x)_(i=0)^s) -> lambda.         (1.3)
```

Every `lambda_m` and hence `lambda` is invariant under the diagonal
automorphism `T^(times r)`.  Minimality gives

```text
(pi_I)_*lambda=mu^I             (I proper subset {0,...,s}).
                                                            (1.4)
```

The proof below actually needs only (1.3), diagonal invariance, and the
product marginal on the first `s` roles.  Minimality supplies those
hypotheses for every choice of the omitted role.

Convergence of joinings is meant on rectangles.  Since the spaces are
standard, a countable generating algebra and a diagonal subsequence suffice
for all the finite arrays below.  Equivalently, choose Polish models; the
fixed-marginal families are tight.

## 2. The iterated sum-grid theorem

For two row indices `m,l`, define an `r by r` array with common source `x`:

```text
Z_(ij)^(m,l)=T^(p_i(m)+p_j(l))x,        0<=i,j<=s,     (2.1)
eta_(m,l)=Law((Z_(ij)^(m,l))_(i,j)).                   (2.2)
```

### Theorem 2.1 (row--column sum grid)

For every fixed `m`, `eta_(m,l)` converges as `l->infinity` to a law
`eta_m`.  Every horizontal row of `eta_m` has law `lambda`.  Every vertical
column has law `lambda_m`.  Every cluster point `eta` of `eta_m` as
`m->infinity` therefore has all horizontal and vertical rows equal to
`lambda`.  Moreover,

```text
Law_eta((Z_(ij))_(0<=i,j<s))=mu^(s^2).                 (2.3)
```

#### Proof

Fix `m`.  For a grid rectangle, group its indicators by the horizontal
index `j`:

```text
product_(i,j) 1_(A_ij)(T^(p_i(m)+p_j(l))x)
 =product_j U^(p_j(l))
       [product_i U^(p_i(m))1_(A_ij)](x).             (2.4)
```

The bracketed observables are fixed while `l` tends to infinity.  Equation
(1.3) therefore shows that the limit is obtained by sampling

```text
(Y_0,...,Y_s)~lambda,
Z_ij=T^(p_i(m))Y_j.                                   (2.5)
```

This defines `eta_m` and proves convergence on rectangles.  For a fixed
`i`, the horizontal row in (2.5) is the image of `lambda` by the common
diagonal power `T^(p_i(m))`; diagonal invariance makes its law exactly
`lambda`.  For a fixed `j`, `Y_j` has law `mu`, so the vertical column has
law exactly `lambda_m`.

Take any cluster point of `(eta_m)`.  The preceding marginal identities and
(1.3) put `lambda` on every row and every column.  It remains to calculate
the corner.  Under `lambda`,

```text
(Y_0,...,Y_(s-1))~mu^s.                               (2.6)
```

Hence these `s` complete system states are independent.  If

```text
q_m=Law((T^(p_i(m))Y)_(0<=i<s)),       Y~mu,          (2.7)
```

then the corner law under `eta_m` is exactly `q_m^(tensor s)`.  But `q_m`
is a proper projection of `lambda_m`, so (1.3)--(1.4) give
`q_m->mu^s`.  Thus `q_m^(tensor s)->mu^(s^2)`, proving (2.3).  QED.

### 2.1 What was not used

The construction never asserts convergence with `m=l`.  In particular,
collisions or resonances among the common-scale sums `p_i(m)+p_j(m)` are
irrelevant.  The first limit is taken with `m` fixed, so every grouped
observable in (2.4) is fixed; only after that limit has been completed is
`m` sent to infinity.  The reverse iterated limit is not identified with
the first one.

All `p_i(m)` may be negative.  Addition in (2.1) and diagonal invariance are
valid because `T` is invertible.  The construction uses commutativity of the
one-generator `Z`-action.  It has no analogous row--column equality for a
noncommuting group action.

## 3. The forced medial identity

Suppose now that for a measurable map

```text
F:X^s->X                                                (3.1)
```

the cluster joining is carried by its graph:

```text
x_s=F(x_0,...,x_(s-1))       lambda-a.s.              (3.2)
```

Every row and column of the array in Theorem 2.1 then obeys (3.2).  Write
the iid corner variables as `(x_ij)_(i,j<s)`.  The last entry of row `i`
is

```text
R_i=F(x_i0,...,x_i,s-1),                               (3.3)
```

and the last entry of column `j` is

```text
C_j=F(x_0j,...,x_s-1,j).                               (3.4)
```

The bottom-right entry is both `F(R_0,...,R_(s-1))` and
`F(C_0,...,C_(s-1))`.  Since the corner has law `mu^(s^2)`, we have proved:

### Corollary 3.1 (off-diagonal entropic law)

```text
F(F(x_00,...,x_0,s-1),...,F(x_s-1,0,...,x_s-1,s-1))
 =F(F(x_00,...,x_s-1,0),...,F(x_0,s-1,...,x_s-1,s-1))
                                                        (3.5)
```

for `mu^(s^2)`-almost every matrix.  For `s=2`, (3.5) is (0.3).

Diagonal invariance gives a second exact identity:

```text
F(Tx_0,...,Tx_(s-1))=T F(x_0,...,x_(s-1))             (3.6)
```

for `mu^s`-almost every input.  Indeed both sides are the unique graph
output after applying `T^(times r)` to `lambda`.

### 3.1 Two different graph cluster points

Suppose two subsequences have proper-product graph limits with operations
`F` and `G`.  Use the `F` subsequence for `m` and the `G` subsequence for
`l` in (2.1).  The same proof gives `G` on every horizontal row, `F` on
every vertical column, and an iid corner.  Therefore

```text
F(G(row 0),...,G(row s-1))
 =G(F(column 0),...,F(column s-1))                    (3.7)
```

almost everywhere.  Thus strict quasigroup graph cluster operations form
an entropic family, not a collection of unrelated moving operations.  The
generalized Evans theorem puts a pointwise entropic family of quasigroup
operations on one common abelian group.  As in the one-operation case, an
almost-everywhere rectification is needed before applying that pointwise
classification on an arbitrary nonatomic model.

## 4. Strict Latin skeletons and affine classification

An `s`-ary quasigroup is an operation for which, after fixing any `s-1`
arguments and the output, the remaining argument is uniquely recoverable.
In a measurable probability model we additionally require the coordinate
division maps to be measurable modulo null sets.  A full Latin graph joining
is one in which every coordinate is determined by the other `s` coordinates.

If the model is finite with full support, the almost-everywhere identity
(3.5) is pointwise.  More generally, suppose there is a conull set on which
the operation and all divisions are represented by a strict Borel
quasigroup and (3.5) holds pointwise.

### Theorem 4.1 (Evans--Toyoda--Bruck, exact hypotheses)

Let `s>1`.  Every nonempty entropic `s`-ary quasigroup has a representation

```text
F(x_1,...,x_s)=alpha_1x_1+...+alpha_sx_s+c,            (4.1)
```

where `(X,+)` is an abelian group, the `alpha_i` are pairwise commuting
group automorphisms, and `c` is fixed.  Conversely every operation (4.1)
is an entropic `s`-ary quasigroup.

For `s=2` this is the Bruck--Murdoch--Toyoda theorem.  The general statement
is Evans' theorem for an entropic `n`-quasigroup.  Bijectivity in every
coordinate is essential.  An arbitrary medial magma need not have the
affine quasigroup form.

In the probability model, every coordinate section of `F` preserves `mu`.
For example, fixing all inputs but `x_i`, the graph marginal obtained by
deleting `x_i` is product; hence the conditional law of the output is `mu`.
The same is true of every division map.  The affine group translations
constructed from these coordinate sections preserve `mu`.  In a strict
standard Borel group realization, a translation-invariant probability is
Haar measure on a compact second-countable group (after discarding a null
kernel).  Thus the strict model is a compact metrizable abelian Haar model.

### 4.1 Equivariance makes the dynamics affine

Every automorphism of the affine quasigroup (4.1) is affine for the
underlying group.  Hence (3.6) has the form

```text
Tx=beta x+d,                                           (4.2)
```

where `beta` is a group automorphism.  Comparing the coefficients in
(3.6) gives

```text
beta alpha_i=alpha_i beta                 (all i),
beta c+d=sum_i alpha_i d+c.                            (4.3)
```

Borel homomorphisms between Polish groups are continuous, so `beta` is a
continuous compact-group automorphism in the standard topological model.

### 4.2 The one-generator algebraic exclusion

We use the classical one-generator theorem with its exact scope (in this
form due to the structure theory of compact-group automorphisms; see Lind,
and Miles--Thomas, as recorded explicitly in the introduction of
Schmidt--Ward, *Mixing automorphisms of compact groups and a theorem of
Schlickewei*, 1993):

> A mixing automorphism of a compact metrizable abelian group with Haar
> measure is Bernoulli, and in particular is mixing of every finite order.

The same conclusion holds for a mixing affine automorphism.  On characters,
the translation in (4.2) changes only unit phases; all vanishing conditions
are those of `beta`.  Thus mixing and every higher mixing order are shared
by (4.2) and its linear part.

It follows that a nonproduct affine graph `lambda` cannot be the limit in
(1.3).  Explicitly, for a nontrivial character `chi`, the graph law (4.1)
has the nonzero coefficient

```text
E_lambda[chi(x_s) product_i overline(chi(alpha_i x_i))]
 =chi(c).                                              (4.4)
```

Every `alpha_i^*chi` is nontrivial.  Mixing of order `r` for the affine
`Z`-action makes the corresponding separated off-diagonal coefficient tend
to zero, contradicting (4.4).

This last theorem is special to one-generator algebraic actions.  Mixing
algebraic `Z^d`-actions on disconnected groups need not mix in higher order;
Ledrappier-type examples pass the medial grid test.  No `Z^d` result is
being imported into the present `Z` problem.

### 4.3 The nonatomic almost-everywhere boundary

The preceding application is unconditional for finite full-support
quasigroups and conditional on a strict conull quasigroup realization in
the general standard-space case.  From the joining alone we have:

```text
* graph and division identities almost everywhere;
* measure-preserving coordinate translations almost everywhere;
* the Evans matrix identity (3.5) almost everywhere.
```

One cannot justify the pointwise Evans construction merely by fixing the
same generic constant in several slots.  An identity holding for independent
variables may fail on a repeated-variable diagonal of product measure zero.
A legitimate completion would prove that a probability quasigroup with
measure-preserving translations and the entropic identity almost everywhere
is mod-zero isomorphic to a compact abelian affine quasigroup.  This is a
precise functional-equation/translation-group rectification lemma, weaker
in appearance than the original multiple-mixing statement.  R-107 obtains
the common compact displacement group using random coordinate sections in
`Aut(X,mu)`, but is blocked at normalization and the all-arity commutator;
product marginals without two-sided divisions are insufficient even for
that reduction.  The norm-one theorem below avoids it entirely.

## 5. Complete elimination of the common norm-one sign sector

Let `g:X->{-1,1}` be measurable with

```text
int g dmu=0.                                           (5.1)
```

Suppose the proper-product cluster joining satisfies, for one
`epsilon in {-1,1}`,

```text
product_(i=0)^s g(x_i)=epsilon             lambda-a.s. (5.2)
```

No division map on `X` is assumed.

Define the whole-orbit coding

```text
Pi(x)=(g(T^n x))_(n in Z),
K={-1,1}^Z,                                            (5.3)
nu=Pi_*mu.
```

The group operation on `K` is coordinatewise multiplication and the time
shift is denoted by `S`.

### Theorem 5.1 (norm-one cluster implies an algebraic factor)

Under (5.1)--(5.2), `nu` is Haar measure on a nontrivial coset of a closed
shift-invariant subgroup of `K`.  If `T` is mixing, this forces `nu` to be
the full Bernoulli Haar measure on `K`.  Therefore (5.2) is impossible for
a separated off-diagonal cluster joining.

#### Proof

Diagonal invariance of `lambda` and (5.2) give, simultaneously for every
`n in Z`,

```text
product_i g(T^n x_i)=epsilon.                          (5.4)
```

Let `c=(epsilon)_(n in Z)` be the constant process.  Since the first `s`
coordinates of `lambda` have law `mu^s`, their complete orbit names are iid
with law `nu`.  The last coordinate has law `mu` and (5.4) says that its
name is `c` times the product of the first `s` names.  Hence

```text
nu=delta_c * nu^(*s).                                  (5.5)
```

For a character `chi` of `K`, put `a_chi=int chi dnu`.  Fourier transforming
(5.5) gives

```text
a_chi=chi(c) a_chi^s.                                  (5.6)
```

Because `s>=2`, every nonzero `a_chi` has modulus one.  A unit-modulus
expectation of a unit-modulus random variable means that character is
constant almost surely.  Let

```text
L={chi:|a_chi|=1}.                                     (5.7)
```

Then `L` is a subgroup of the countable dual group, the constants define a
character of `L`, and `nu` is supported on the corresponding coset of
`H=L^perp`.  For `chi notin L`, (5.6) gives `a_chi=0`.  These are exactly the
Fourier coefficients of Haar measure on that coset, proving the claim.

Stationarity of `nu` makes both the coset and its stabilizer `H`
shift-invariant.  Relative to one point of the coset, `S` is an affine
automorphism of `H`.  It is mixing because it is a factor of the mixing
system `T`.  Equation (5.1) says that the time-zero character has zero
mean, so the coset is not a point.

There is now a completely elementary one-variable conclusion, with no
appeal to the general compact-group multiple-mixing theorem.  Identify the
dual of the binary full shift with

```text
R=F_2[u,u^(-1)].                                       (5.8)
```

The annihilator `I=H^perp` is a shift-invariant subgroup of `R`, hence an
ideal.  Since `R` is a PID, either `I=0` or `I=(p)` for a nonzero Laurent
polynomial `p`.  In the second case

```text
Hhat=R/(p)                                             (5.9)
```

is finite-dimensional over `F_2`; hence `H`, and therefore its coset, is a
finite probability space.  A mixing invertible transformation on a finite
probability space is supported on one fixed point.  This contradicts the
centered coordinate in (5.1).  Thus `I=0`, so `H=K` and `nu` is the full
fair Bernoulli Haar measure.

For every stage `m`, the times `p_0(m),...,p_s(m)` are distinct.  Under the
full Bernoulli process law,

```text
int product_(i=0)^s g(T^(p_i(m))x)dmu=0.               (5.10)
```

On the other hand, joining convergence and (5.2) make the left side tend to
`epsilon`.  This contradiction proves the theorem.  Equivalently one may
push the joining convergence through `Pi` on finite process cylinders, but
no higher-order theorem is needed.  QED.

The same proof works for a compact abelian phase observable when all roles
use the same law and the deterministic relation gives a genuine convolution
power equation.  It must not be applied to arbitrary role-dependent phase
maps: a convolution of different measures need not be idempotent.

## 6. Exact soft-grid adversary

The deterministic support step in Section 3 cannot be replaced by a
nonzero conditional correlation.  Fix `s>=2` and `-1<=rho<=1`.  Let

```text
(X_ij)_(i,j<s)      iid fair signs,
(E_i)_(i<s)         iid signs with E E_i=rho,
N                   an independent sign with E N=rho. (6.1)
```

Set

```text
R_i=E_i product_(j<s)X_ij,                             (6.2)
C_j=E_j product_(i<s)X_ij,                             (6.3)
Z=N product_(i<s)R_i=N product_(j<s)C_j.               (6.4)
```

The equality in (6.4) holds because both middle products equal

```text
product_(i,j<s)X_ij product_(i<s)E_i.                  (6.5)
```

Form the `(s+1) by (s+1)` array with upper-left corner `X_ij`, last entry
of row `i` equal to `R_i`, last entry of column `j` equal to `C_j`, and
bottom-right entry `Z`.

### Proposition 6.1 (noisy medial square)

The corner variables are iid fair.  Every one of the `s+1` rows and every
one of the `s+1` columns has the noisy-parity law

```text
P(a_0,...,a_s)=2^(-(s+1))(1+rho product_k a_k).        (6.6)
```

#### Proof

For a nonbottom row, its `s` inputs are iid fair and its output is their
product times the independent noise `E_i`.  The same holds for a nonright
column.  The variables `R_i` are independent fair signs because distinct
rows use disjoint fair inputs and independent noises.  Likewise the `C_j`
are independent fair signs.  Equation (6.4) makes the bottom row and right
column noisy parity with the common independent noise `N`.  QED.

For `|rho|<1`, no row or column is a graph.  Proposition 6.1 satisfies all
row, column, proper-marginal, and iid-corner conclusions of Theorem 2.1, yet
retains the complete top-order coefficient `rho`.  It is a static array
adversary, not an off-diagonal counterexample.  Its purpose is to show that
the grid identity alone supplies no soft order reduction.

## 7. Algebraic and probabilistic stress tests

### 7.1 Bernoulli XOR: medial but not an off-diagonal limit

Let `X=F_2^Z` with Haar Bernoulli measure, let `T` be the shift, and put
`x*y=x+y` coordinatewise.  If `A,B` are independent Haar points and
`C=A*B`, then `(A,B,C)` is pairwise independent, invariant, and a graph
joining.  It satisfies every grid identity.  It is not a separated
off-diagonal cluster joining of the shift, because the Bernoulli shift is
mixing of all orders.  Thus abstract invariant graph joinings remain too
broad even after mediality; the one-generator algebraic theorem is the
final exclusion in the strict sector.

### 7.2 A nonassociative medial Latin operation

On `F_3`, define

```text
x*y=x+2y.                                              (7.1)
```

Both coefficients are invertible, so this is a Latin quasigroup.  It is
medial because it is affine over the abelian group, but

```text
(x*y)*z=x+2y+2z,
x*(y*z)=x+2y+z                                         (7.2)
```

need not agree.  Coordinatewise use on the `F_3` Bernoulli shift gives an
invariant proper-product graph joining satisfying all finite sum-grid
identities.  Therefore neither the `3 by 3` grid nor higher iterated grids
force associativity.  Medial affine classification is the correct
conclusion.

### 7.3 A nonmedial Latin operation

Take uniform iid points in the Bernoulli shift over a finite nonabelian group
such as `S_3`, and use coordinatewise group multiplication.  The graph law
is pairwise independent and invariant, and every coordinate is recoverable
from the other two.  Multiplication is not medial:

```text
(ab)(cd) need not equal (ac)(bd).                      (7.3)
```

It therefore passes all abstract joining and Latin tests but fails the
sum-grid identity.  This isolates the extra information contributed by
common-source off-diagonal origin.

### 7.4 Why `Z^2` is not a counterargument to the proof

Characteristic-`p` algebraic `Z^2` systems can have exact Frobenius parity
relations on separated triples.  Their graph operation is XOR and hence
medial, so Theorem 2.1 is consistent with them.  What fails is precisely the
one-generator assertion in Section 4.2: a mixing algebraic `Z^2`-action on a
disconnected compact group need not mix in every order.  The present branch
uses that theorem only for one affine `Z`-automorphism.

## 8. Quantifier and limit audit

1. A common shift normalizes one time to zero.  No other exponent is assumed
   positive or ordered.
2. The grid uses arbitrary pairwise-separated input rows and their sums.  It
   does not restrict the original configuration to arithmetic progressions.
3. The first and second limits are iterated.  There is no exchange of limits
   and no assertion about a diagonal array `eta_(m,m)`.
4. At the first limit, all tests depending on `m` are fixed.  At the second
   limit, only already constructed joining marginals are passed to the
   limit.  No mixing theorem is applied to a moving observable.
5. The proof is uniform in every finite `r`; at a least failed order it uses
   only the product law of proper subrows.
6. The exact sign theorem uses full process cylinders, but each cylinder
   pulls back to one fixed measurable set in each role.  Thus lower-order
   mixing supplies independence of complete input process states, not only
   of their time-zero signs.
7. The homogeneous sign theorem uses only the PID classification of closed
   one-dimensional binary group shifts; it does not import any general
   compact-group multiple-mixing result.  The classical compact-group
   theorem in the separate strict-Latin sector is invoked only after a Haar
   compact abelian `Z` model has actually been proved.  It is not applied to
   an abstract pairwise-independent joining, a `Z^d`-action, or the noisy
   array of Section 6.

## 9. Strongest surviving lemmas and exact boundary

The strongest unconditional conclusions are:

* every proper-product off-diagonal graph cluster operation satisfies the
  entropic matrix identity almost everywhere;
* any two such graph cluster operations satisfy the mixed interchange law;
* every common homogeneous norm-one sign skeleton is impossible for a
  mixing `Z`-automorphism;
* every finite full-support Latin graph skeleton, and every skeleton already
  represented as a strict compact quasigroup, is impossible.

The soft boundary remains separate, and the first item below is still open
at a precise section-normalization lemma.

* **Measurable Latin rectification (blocked in R-107).**  For a nonatomic
  full graph skeleton with genuine measurable two-sided coordinate
  divisions, random coordinate sections generate a compact ergodic
  displacement group without any diagonal specialization.  The claim that
  all sections normalize this group, and the subsequent all-arity
  commutator calculation, are not proved.  Thus strict compact affine
  rectification remains conditional.  Proper product marginals without
  divisions do not suffice.
* **Soft top dependence.**  For `0<|rho|<1`, Proposition 6.1 realizes every
  grid marginal constraint with no deterministic operation.  Turning the
  common-source grid into a proper-role coefficient in this sector would be
  a new theorem-strength order-reduction mechanism.

The first boundary concerns only the exact deterministic graph sector.  The
second contains the general least-order problem and is not resolved by
associativity, mediality, or quasigroup classification.
