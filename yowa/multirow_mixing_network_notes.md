# R-067 — multirow mixing constraints on translated parity networks

## 0. Scope and outcome

Work at a least failed order `r>=3` and use the homogeneous sign reduction
of R-056.  On a fixed mixing extension there is one centered sign process

```text
X_t=G o S^t,                 E X_t=0,                 (0.1)
```

and, after a subsequence, `r`-sets

```text
E_m={N_0(m),...,N_(r-1)(m)},
N_i(m)=(r+1)n_i(m)-i,                                (0.2)
```

whose proper moments tend to zero and whose full moments tend to a fixed
`c_0!=0`.  As in R-059, an iid sign attenuation lets us replace `c_0` by
any fixed nonzero `c` of the same sign and arbitrarily small magnitude.
The limiting law on one row is

```text
P_c(x_0,...,x_(r-1))
 =2^(-r)(1+c product_i x_i).                          (0.3)
```

The new input tested here is not another one-row predicate.  If a **fixed**
finite block observable is translated to fewer than `r` pairwise escaping
locations, mixing of all orders below `r` makes the whole translated blocks
jointly independent.  This genuinely rules out the global residue-color
coupling of R-059.

It does not, by itself, make a Koszul grid contradictory.  There is an
explicit positive law on an `r x r` grid under which every proper family of
parallel rows and every proper family of parallel columns has exactly the
required product canonical law, while every two cell variables are
independent.  The common top row/column parity remains a free Fourier
coefficient.  A finite-dimensional version works for all proper families
of disjoint axis lines in a fixed Cartesian product.  Thus row/column
syzygies saturate precisely at the first unavailable order.

There is also a separate quantifier obstruction: ordinary mixing proves the
column law after freezing the column template and sending the row scale to
infinity, and proves the row law in the opposite iterated order.  It gives
no diagonal on which both conclusions hold.  This is the two-rate problem
`j>=J(i)` and `i>=I(j)`, not a harmless diagonal extraction.

The strongest surviving criterion is exact.  A translated network would
give a two-point contradiction if it represented a remote endpoint
binomial by fewer than `r` **simultaneously proven independent** whole-row
characters.  Koszul products use `r` rows on either side, higher products
use at least `r` rows, and growing Laurent quotients either use at least
`r` rows or make the row observable move.  No fixed-rate-free instance of
the criterion is supplied by these networks.

---

## 1. The legitimate multirow consequence of minimality

For a finite set `A={a_1,...,a_s}` write

```text
X_A=(X_(a_1),...,X_(a_s)).                            (1.1)
```

### Lemma 1.1 (fixed blocks at fewer than `r` escaping shifts)

Assume `S` is mixing of every order `k<r`.  Fix finite sets
`A_1,...,A_k`, where `1<=k<r`.  If

```text
min_(i<j) |t_i(m)-t_j(m)| -> infinity,                (1.2)
```

then the joint law of

```text
(X_(A_1+t_1(m)),...,X_(A_k+t_k(m)))                  (1.3)
```

converges to the product of the `k` fixed block laws.

#### Proof

For cylinder events `B_i` in the finite sign blocks, let

```text
C_i={x:X_(A_i)(x) in B_i}.
```

Then the probability in question is

```text
mu(intersection_i S^(-t_i(m)) C_i),                  (1.4)
```

which factors by mixing of order `k`.  The finite state spaces require no
approximation.  The same conclusion for arbitrary fixed bounded block
observables follows by finite linearity.  QED.

Two qualifications in this lemma are essential.

1.  Each `A_i` is fixed before the shifts escape.  The assertion is not
    uniform over a moving family `A_i=A_i(m)`.
2.  It controls fewer than `r` whole blocks.  It gives all proper marginals
    of an `r`-tuple of remote copies, but leaves their top joint coefficient
    free.

Applied to a fixed row shape `E_a`, Lemma 1.1 says that fewer than `r`
pairwise remote translates of the whole row vector `X_(E_a)` become
independent.  If `a` is then sent to infinity in a valid iterated order,
each factor tends to (0.3).

### Fourier ledger for a proper family

If `L_1,...,L_k` are disjoint row supports and their whole row vectors have
the product law `P_c^(tensor k)`, then relative to the uniform law on their
union the marginal density is

```text
product_(j=1)^k (1+c chi_(L_j)),
chi_L(x)=product_(v in L)x_v.                         (1.5)
```

Hence

```text
E product_(j in J) chi_(L_j)=c^|J|                  (1.6)
```

for all `J subset {1,...,k}`, and every Fourier character which uses a
proper nonempty subset of at least one row has expectation zero.  Formula
(1.5), rather than only (1.6), is what is needed for fiber-sensitive row
predicates.

---

## 2. The R-059 residue phase fails the new test

The universal one-row coupling of R-059 writes a site as

```text
X_(qk+a)=A_a B_k,              q=r+1,                (2.1)
```

where a row of orientation `j` uses the color character

```text
H_j=product_(a!=j) A_a,
E H_j=gamma,                                          (2.2)
```

and its `r` distinct cell signs have mean product `theta^r`.  Thus the row
parity has mean

```text
c=gamma theta^r.                                     (2.3)
```

Take two translated rows with disjoint cell sets.  If their orientations
are the same, the common color character squares out and

```text
E(chi_(L_1)chi_(L_2))=theta^(2r),                    (2.4)
```

whereas independence requires

```text
(E chi_(L_1))(E chi_(L_2))=gamma^2 theta^(2r).        (2.5)
```

The construction has `0<|gamma|<1`, so these are unequal.  If the two
orientations omit distinct colors `j,k`, then

```text
H_j H_k=A_j A_k,
E H_jH_k=0,                                           (2.6)
```

by the exact Fourier ledger of the color secret.  The pair moment is then
zero rather than `c^2`.  The bounded same-color endpoint repair in R-059
does not alter this calculation for rows translated outside its finite
exceptional cell set.

Thus the R-059 law is a complete all-network extension of the individual
row marginals, but it is not an extension of the legitimate two-row
mixing constraints.  The failure is quantitative and already occurs for
two disjoint translates of one fixed row.

It would be invalid, however, to infer a dynamical contradiction merely
because this particular coupling fails.  The next sections give different
couplings which retain the relevant multirow laws.

### 2.1 An exact stationary repair for one fixed template

There is an actual mixing model, not just a finite coupling, which passes
all multirow tests for one fixed row polynomial.  Normalize a nonmonomial

```text
p(u)=1+c_1u+...+c_(d-1)u^(d-1)+u^d.                  (2.7)
```

Let `Y_n` be iid signs of mean `c` (written additively as biased bits) and
solve the recurrence

```text
xi_(n+d)=Y_n+sum_(a=0)^(d-1)c_a xi_(n+a)   in F_2.   (2.8)
```

Start the `d`-bit state uniformly.  The resulting state chain is the
irreducible aperiodic de Bruijn chain when `|c|<1`, hence its stationary
sign process is mixing of all orders.  The filtered process

```text
chi_(u^n p)(X)=Y_n^sign                               (2.9)
```

is iid with mean `c`.  Conditional uniformity on the affine fibers of the
filter gives the exact Fourier formula

```text
E chi_q(X)=c^wt(a)   if q=pa,
           0         if p does not divide q.          (2.10)
```

In particular every translated `p`-row has exactly law `P_c`, and every
finite family of remote whole rows has the product limit required by
Lemma 1.1.  All translated checks coexist without a persistent color
phase.  If `p a_L=1+u^L`, then

```text
E X_0X_L=c^wt(a_L),                                   (2.11)
```

and the quotient weight tends to infinity with `L`; this is compatible
with mixing.  The model depends on `p`.  It cannot be substituted for one
fixed process carrying the moving family `p_m`, but it proves that failure
of the R-059 phase is not a one-template obstruction.

---

## 3. Affine saturation at the unavailable top coefficient

Let `Z_1,...,Z_r` be signs such that every proper subfamily is iid with
mean `c`.  All Fourier coefficients except the top one are fixed:

```text
E product_(i in I)Z_i=c^|I|,       I proper.          (3.1)
```

Put

```text
h=E product_(i=1)^r Z_i.                             (3.2)
```

Fourier inversion gives the entire one-parameter family

```text
P_h(z)=2^(-r)[product_i(1+c z_i)
                    +(h-c^r)product_i z_i].          (3.3)
```

For `c>=0`, if

```text
a_even=min_(0<=k<=r, k even)(1+c)^(r-k)(1-c)^k,
a_odd =min_(0<=k<=r, k odd )(1+c)^(r-k)(1-c)^k,       (3.4)
```

then (3.3) is nonnegative exactly when

```text
c^r-a_even <= h <= c^r+a_odd.                         (3.5)
```

The same statement after a global sign change covers `c<0`.  In
particular, for `|c|<=1/2`, `h=0` lies in the feasible interval.  Therefore
proper-family independence does not even force the total parity to have a
nonzero mean.  It leaves exactly the degree-`r` Fourier slot in which a
least-order obstruction can live.

This is the affine-saturation issue in its sharp finite form.  Identifying
two top parities from different decompositions only identifies their free
parameter `h`; it does not determine it from the proper marginals.

---

## 4. The Koszul grid and its exact positive extension

Choose two superlacunary row shapes

```text
E={e_0,...,e_(r-1)},        F={f_0,...,f_(r-1)}.       (4.1)
```

The product polynomial `p_E p_F` gives the sites

```text
v_(i,j)=e_i+f_j.                                      (4.2)
```

If the two shapes come from distinct levels of the superlacunary thinning,
these `r^2` sites are distinct.  Indeed an equality of two sums gives a
nonzero difference from `D_E` equal to one from `D_F`, whereas the signed
difference sets of distinct levels are disjoint.  Relabel the site signs
as an `r x r` matrix `x_(i,j)` and put

```text
C_j=product_i x_(i,j),        R_i=product_j x_(i,j),
H=product_(i,j)x_(i,j).                               (4.3)
```

The Laurent/Koszul identity is precisely

```text
product_j C_j=H=product_i R_i.                        (4.4)
```

### Theorem 4.1 (row/column extension)

For every sufficiently small fixed `|c|>0`, the density

```text
F_C=product_j(1+c C_j),
F_R=product_i(1+c R_i),
f_0=F_C+F_R-1                                         (4.5)
```

relative to the uniform law on the `r^2` sites is a probability density.
Under this law:

1. every proper family of column **vectors** has law equal to the product
   of its canonical `P_c` column laws;
2. every proper family of row **vectors** has the analogous product law;
3. every two distinct cell signs are independent fair signs;
4. both total parity moments in (4.4) equal `2c^r`.

More generally,

```text
f_h=F_C+F_R-1+(h-2c^r)H                              (4.6)
```

has the same proper row and column marginals and total parity moment `h`
whenever it is nonnegative.  In particular, after decreasing `|c|` once,
one may take `h=0`.

#### Proof

The column characters are independent Fourier characters under the
uniform site law, so `E F_C=1`; similarly `E F_R=1`.  Also

```text
f_0 >= 2(1-|c|)^r-1.                                  (4.7)
```

Thus `f_0>=0` whenever `(1-|c|)^r>=1/2`.

Let `J` be a proper set of columns.  Integrate every site outside these
columns.  The first term in (4.5) becomes

```text
product_(j in J)(1+c C_j).                            (4.8)
```

Every nonconstant Fourier term of `F_R` contains a selected row character,
hence one site in every column.  Since at least one column is integrated
out, that term vanishes.  The marginal of `F_R` is therefore `1`, and the
`-1` cancels it.  This proves the full vector assertion, not merely the
syndrome moments.  The row proof is symmetric.

No nonconstant Fourier term in either `F_C` or `F_R` is supported on two
sites, since each nonempty union of parallel lines has at least `r>=3`
sites.  Hence every two-site Fourier coefficient is zero.  Finally the
coefficient of `H` is `c^r` in each of `F_C,F_R`, proving item 4.

The extra term in (4.6) integrates to zero on every proper row or column
family and changes only the common top coefficient.  Since (4.7) has a
strict positive margin for sufficiently small `|c|`, every `h` with
`|h-2c^r|` below that margin is allowed.  Taking, for example,
`|c|<=1/(8r)` permits `h=0`.  QED.

Theorem 4.1 is an explicit extension of all the multirow laws one would
like to put on both axes of one Koszul grid.  The original residue-color
phase fails these laws, but the failure is not forced by the canonical row
marginals or by (4.4).

---

## 5. Why ordinary mixing does not actually supply both grid axes

There is a second, logically independent problem before Theorem 4.1 is even
needed.  Let `p_i,p_j` be two moving bad shapes.  The columns of their
product grid are translates of the fixed-when-`i` block `X_(E_i)` by the
points of `E_j`.  For each fixed `i`, Lemma 1.1 gives the proper column laws
once `j` is sufficiently large.  Quantitatively, for a requested accuracy
`epsilon` there is some threshold

```text
j>=J_epsilon(i).                                      (5.1)
```

The rows are translates of `X_(E_j)` by the points of `E_i`.  For each
fixed `j`, their proper laws follow only once

```text
i>=I_epsilon(j).                                      (5.2)
```

There need not be a pair satisfying both (5.1) and (5.2).  The abstract
rate pattern

```text
J(i)=i+1,                I(j)=j+1                     (5.3)
```

already makes the two inequalities incompatible.  Ordinary qualitative
mixing places no uniform bound on `J(i)` as the block `E_i` moves and no
uniform bound on `I(j)` as `E_j` moves.

Equivalently, the two legitimate statements are opposite iterated limits.
In

```text
lim_(i->infinity) lim_(j->infinity)                   (5.4)
```

the column template is frozen during the inner limit, whereas in the
reverse iterated limit the row template is frozen.  Interchanging these
limits is exactly a moving-observable uniformity assertion.  Compactness
can extract a joint grid law, but it cannot add the missing marginal
factorization.

Superlacunarity controls collisions of exponent sets.  It gives no estimate
on the mixing thresholds of the corresponding block observables, so it
does not repair (5.1)--(5.2).

---

## 6. Fixed higher-dimensional product grids

The row/column extension is not an accident of two dimensions.  Consider
the abstract grid

```text
V=[r]^d                                                   (6.1)
```

for a fixed finite `d`.  An axis line has `r` sites.  Let `mathcal L` be
the finite set of all axis lines, and call a family `A subset mathcal L`
admissible if its lines are pairwise disjoint and

```text
1<=|A|<=r-1.                                           (6.2)
```

For a family put

```text
chi_A=product_(L in A)chi_L;                           (6.3)
```

disjointness makes this the character of the union of its lines.

### Lemma 6.1 (uniqueness below the line length)

If `A,B` are admissible and their line unions agree, then `A=B`.  Moreover,
if the union of `B` is contained in the union of `A`, every line of `B`
is one of the lines of `A`.

#### Proof

Take `L in B`.  If `L` is not one of the lines in `A`, then every axis line
in `A` meets `L` in at most one point.  Fewer than `r` such lines cannot
cover all `r` points of `L`.  This contradicts containment.  Apply the same
argument to all lines and, for equality, in both directions.  QED.

### Theorem 6.2 (finite product-grid extension)

For sufficiently small `|c|`, depending only on the fixed `r,d`,

```text
f=1+sum_(A admissible)c^|A| chi_A                     (6.4)
```

is a probability density on the uniform grid.  Under it, every family of
fewer than `r` pairwise disjoint axis-line **vectors** is independent and
each line has canonical law `P_c`.  Every two distinct site signs are
independent fair signs.

#### Proof

All characters in (6.4) are distinct by Lemma 6.1 and have uniform mean
zero.  Since there are finitely many admissible families, choose `|c|>0`
so small that

```text
sum_(A admissible)|c|^|A| <=1.                        (6.5)
```

Then `f>=0` and `E f=1`.

Let `A_0` be a family of `k<r` disjoint lines and integrate outside its
union.  A term `chi_A` survives only if the union of `A` is contained in
the union of `A_0`.  Lemma 6.1 says exactly that `A subset A_0`.  The
marginal density is therefore

```text
1+sum_(emptyset!=A subset A_0)c^|A|chi_A
 =product_(L in A_0)(1+c chi_L),                      (6.6)
```

which is the full product canonical law.  No admissible line union has
cardinality two, proving the endpoint assertion.  QED.

For superlacunary Laurent shapes

```text
p_(m_1)...p_(m_d),                                    (6.7)
```

with increasingly separated scales, the sites indexed by sums of one
exponent from each factor are all distinct: at the largest coordinate at
which two choices differ, the gap dominates the sum of all earlier spans.
Thus (6.1) is the exact finite product geometry, not a periodic quotient.

Theorem 6.2 may impose more disjoint-line independence than a particular
dynamical diagonal legitimately provides.  This only strengthens its role
as an adversarial extension.  It shows that even granting every such
proper multirow law on a fixed finite product grid leaves product endpoint
variables possible.  Positivity is uniform in the exponent sizes, though
not in an unbounded product dimension `d`.

---

## 7. The exact endpoint-cancellation criterion

The preceding constructions isolate the only immediate fixed two-point
contradiction available from lower-order block mixing.

### Proposition 7.1 (subcritical row certificate)

Suppose that for some fixed `1<=k<r` and along a sequence there are row
supports `L_1(m),...,L_k(m)` and endpoints `s_m,t_m` such that

1. the `k` whole row vectors have been legitimately proved to converge to
   `P_c^(tensor k)` by Lemma 1.1 (in particular their block observables are
   fixed in the relevant limiting step and their translations are
   pairwise escaping);
2. pointwise in the site signs,

   ```text
   product_(j=1)^k chi_(L_j(m))=X_(s_m)X_(t_m);       (7.1)
   ```

3. `|s_m-t_m|->infinity`.

Then `c=0`, contradicting the homogeneous bad row.

#### Proof

The first hypothesis and (1.6) make the expectation of the left side tend
to `c^k`.  The right side tends to zero by twofold mixing and centering of
`G`.  QED.

This proposition also covers a bounded vector or nonlinear argument after
taking the appropriate Fourier character: exact cancellation-compatible
products are characters.

Koszul does not meet its hypotheses.  Each side of (4.4) uses exactly `r`
rows, the first order not supplied by minimality.  A `d`-fold polynomial
product has `r^(d-1)>=r` parallel lines in each complete decomposition.
Long Bezout or cellular quotients use a growing number of rows.  Short
identities for a moving resonant shape, such as

```text
(1+u^D)(1+u^D+u^(2D))=1+u^(3D),                      (7.2)
```

use fewer than `r` rows but move the whole block together with the mixing
lag.  Lemma 1.1 is not uniform over that moving block, so (7.2) does not
satisfy hypothesis 1.

For a finite set of genuinely fixed row templates, a bounded number of
pairwise escaping translates cannot both overlap enough to cancel all
interior variables and remain pairwise escaping.  Disjoint remote row
supports have symmetric difference equal to their union, of size at least
`kr>2`.  Any cancellation must therefore occur inside nonescaping clusters,
where Lemma 1.1 does not give independence of the individual rows.

### Finite perturbative completion

There is a useful general audit behind Proposition 7.1.  Fix any finite
site network and any finite list of proper-family product marginals which
have been legitimately derived.  In Fourier language these prescribe
coefficients

```text
hat(mu)(triangle_(e in A)e)=c^|A|                    (7.3)
```

for the corresponding subfamilies `A`, and prescribe zero for all partial
row characters.  If two descriptions prescribe different values to the
same character, the dynamical assumptions themselves already give a
contradiction.  Otherwise collect the distinct nonzero prescribed
characters in `D` with coefficients `b_D`.  The density

```text
1+sum_(D)b_D chi_D                                    (7.4)

```

realizes every prescription whenever

```text
sum_D |b_D|<=1.                                       (7.5)
```

Since the network is finite, attenuation makes (7.5) true unless a
nonzero coefficient is forced at the endpoint character.  The latter is
exactly a certificate of the form in Proposition 7.1 (or a conflicting
representation).  This proves a finite local extension theorem; it is not
uniform over a sequence whose number of prescribed characters diverges.

---

## 8. Fixed Cartesian powers, majority, and likelihood tests

Let `D` be any fixed copy dimension.  Take `D` independent copies of the
scalar laws in Theorem 4.1 or 6.2.  Then:

* every row label in `F_2^D` has exactly the tensor canonical noisy-parity
  law;
* every legitimately constrained proper family of whole row labels has
  the product of those tensor laws;
* two endpoint labels are independent uniform vectors.

Consequently any pointwise soundness inequality whose local predicates see
only such constrained row families may be integrated under this coupling.
Its local expectations are exactly the canonical likelihood, majority, or
arbitrary fiber-predicate expectations, while its endpoint event has the
product probability.  Taking `D` large does not evade the coupling: the
scalar law is chosen first and then tensored exactly.

If a test consumes `r` or more rows jointly, its expectation is not
determined by lower-order mixing.  Substituting the product law there would
assume the missing order.  If a growing test consumes only proper families,
the finite perturbative construction applies stage by stage only after an
attenuation depending on that stage; it is not a uniform coupling at one
fixed `c`.  Conversely, dynamical factorization across a growing list of
moving blocks is itself nonuniform.  Thus neither side of this ledger
currently supplies a rate-free increasing-network contradiction.

---

## 9. Increasing networks and the remaining quantifiers

Three notions of growth must not be conflated.

1. **Exponent scale grows, combinatorial template fixed.**  Theorems 4.1
   and 6.2 are uniform in the actual exponents.  A fixed-dimensional grid
   can escape to infinity while retaining the same adversarial law.
2. **Cartesian copy dimension grows after the scalar construction.**  Exact
   tensoring handles every fixed chosen dimension.  All likelihood
   exponents must still be compared with the product endpoint probability.
3. **The number of grid directions, rows, or prescribed proper families
   grows without bound.**  The elementary positivity margin in (6.5) or
   (7.5) need not be uniform at a fixed `c`.  This is a genuine open ledger
   for the coupling, not a contradiction.  On the dynamical side, ordinary
   mixing also gives no uniform error over the growing family, and the
   opposite-limit problem of Section 5 already appears in the first
   two-direction grid.

An increasing network therefore helps only if it proves both of the
following with fixed constants:

```text
(a) all multirow laws used by the test follow on one diagonal from
    qualitative lower-order mixing with fixed observables;
(b) a pointwise robust endpoint conclusion survives even though every
    exact cancellation presentation uses at least r rows.              (9.1)
```

Koszul, higher polynomial products, and fixed-copy majority supply neither
bridge.  Treating nested limits as a simultaneous diagonal violates (a);
replacing the unknown top row-family law by a product violates the least
failed-order hypothesis.

---

## 10. Negative times, normalization, and final audit

* A common translation sends the least exponent of each shape to zero.
  It multiplies the Laurent polynomial by a monomial and does not change
  any parity identity.  Network translations remain arbitrary integers,
  so original negative times are retained rather than discarded.
* The cyclic-root formula in R-056 is valid for every integer power.  The
  residue signature and iid attenuation used here therefore do not assume
  nonnegative times.
* Superlacunary thinning is performed only after choosing a subsequence on
  which the bad coefficient stays nonzero.  It preserves the original
  ordinary-limit countersequence.  Its uses here are only collision
  avoidance and unique product-grid coordinates, never a mixing-rate
  estimate.
* Lemma 1.1 always freezes the whole block observable before sending its
  translation parameters to infinity.  Sections 5 and 7 explicitly reject
  the moving-block substitution.
* The grid laws match full row-vector marginals.  They therefore audit
  arbitrary finite measurable predicates, not only row parity syndromes.
* The common row/column top parity in a Koszul grid is not assumed
  independent.  Formula (4.6) displays it as the one free coefficient left
  by every proper-family constraint.
* No Cesaro, density-one, Ramsey, or subsequential factorization is used in
  place of an ordinary limit.  Subsequences are used only to retain a
  putative nonzero defect and to separate exponents.

## 11. Registry diagnosis

The additional multirow information is real: it falsifies the global
residue-color phase of R-059.  The strongest finite translated cycles still
do not promote it to a two-point defect.  Proper row/column laws admit an
explicit product-endpoint completion, and ordinary mixing does not even
place the two axis laws on one common diagonal without a new uniformity
principle.  Reopen this family only with either

1. a subcritical certificate satisfying Proposition 7.1 with genuinely
   fixed block observables, or
2. a rate-free simultaneous-grid theorem plus a robust conclusion which
   uses the additional joint law without inserting the unknown degree-`r`
   coefficient.
