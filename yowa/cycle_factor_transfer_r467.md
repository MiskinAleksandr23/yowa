# R-467: cycle transfer in the all-fiber-two pair sector

## 0. Scope and outcome

Fix

```text
r=s+1>=5
```

and the literal ordered same-row hierarchy of R-109, R-151, R-438, and
R-446.  The first unclassified complete-grid moment has two cell
occurrences in each of the `r` block roles.  On one scale, assume that
each of the `r` scale labels occurs exactly twice.  The incidence pattern
is then a bipartite multigraph with `r` role vertices, `r` scale-label
vertices, and degree two at every vertex.

This note gives the complete finite combinatorics and the exact
one-`T` ordered-limit formula for that pattern.  Its conclusions are as
follows.

1. Every pattern is a disjoint union of alternating even cycles.  A
   doubled edge is the cycle of half-length one.  Thus the cycle type is a
   partition

   ```text
   lambda=(1^m_1 2^m_2 ...),       sum_l l m_l=r.     (0.1)
   ```

   Exact formulas are obtained for the number of labeled graphs and for
   the number of ordered label maps of each type.

2. Alternating edge coloring writes every graph as the union of two
   perfect matchings `sigma,tau in S_r`.  At a literal two-scale stage its
   correlation is exactly a Gram entry

   ```text
   A_(sigma,tau)(m,n)=<H_sigma(m,n),H_tau(m,n)>_L2(mu).
                                                               (0.2)
   ```

   The complete sum of ordered patterns of cycle type `lambda` is the
   weighted class trace

   ```text
   2^(r-c(lambda))
   sum_(sigma in S_r) sum_(pi in C_lambda)
       A_(sigma,sigma pi)(m,n),                    (0.3)
   ```

   where `c(lambda)=sum_l m_l` and `C_lambda` is the corresponding
   conjugacy class.

3. The physical one-generator origin gives an exact transpose identity.
   An individual graph is sent to its bipartite transpose and the two
   scale variables are exchanged.  After conjugacy-class averaging, the
   scalar kernel in (0.3) is symmetric in the two scale variables.  The
   limiting Gram matrix is positive semidefinite.  These are genuine
   compatibility conditions, but the nontrivial class operators in
   (0.3) are indefinite.  Positivity gives only a trace bound and does not
   force a Hamilton-cycle coefficient, or any disconnected-cycle
   coefficient, to vanish.

4. Taking the innermost row limit first gives an exact transfer to the
   original top joining `lambda`.  Every non-double label carries a
   centered two-shift product.  The ordinary product-marginal term tends
   to zero by twofold mixing; the surviving term is

   ```text
   lim_m Delta_lambda(F_(0,m)^0,...,F_(r-1,m)^0).    (0.4)
   ```

   Even when the incidence graph is disconnected, (0.4) still uses all
   `r` coordinates of `lambda`.  It therefore does not factor into its
   cycle components.

5. The hard- and noisy-parity tensor towers have an identity Gram matrix
   on the transversal catalogue: every nontrivial cycle coefficient is
   exactly zero.  In contrast, a strictly positive finite sign law can
   give an arbitrary simple cycle union a nonzero coefficient while every
   proper row family and every proper column family has the required
   product law.  Hence cycle factorization does not follow from the
   certified static and matched-line identities.

The new exact object is the conjugacy-class Gram trace (0.3).  Controlling
its chronological ordered limit would control the cyclic part of the
flat pair response.  Neither its positivity nor its transpose symmetry
supplies a depth-decaying recurrence.

---

## 1. The incidence alphabet

Let

```text
R=[r],                   L=[r],
O=R times {0,1}.                                       (1.1)
```

A one-axis ordered label pattern is a map

```text
theta:O -> L.                                         (1.2)
```

Join role `i` to label `theta(i,epsilon)` for each
`epsilon in {0,1}`.  Parallel edges are retained.  Say that `theta` is
all-fiber-two when

```text
|theta^(-1){j}|=2                 for every j in L.   (1.3)
```

The resulting bipartite multigraph `G_theta` has degree two on both
parts.

### Lemma 1.1 (cycle classification)

Every connected component of `G_theta` is one of

```text
C_2, C_4, C_6, ... .                                  (1.4)
```

Here `C_2` means two parallel edges between one role and one label.  A
component `C_(2l)` contains `l` role vertices and `l` label vertices.
Consequently the component half-lengths form a partition (0.1) of `r`.

#### Proof

Start at any vertex and traverse an unused edge.  At every visited vertex
there is exactly one unused exit until the walk returns to its initial
vertex.  Bipartiteness makes the closed walk alternating and even.  Degree
two prevents a branch or a proper tail.  Two parallel edges give the
length-two case.  Removing the component and iterating proves the claim.
QED.

Write `mathcal G_lambda` for the labeled uncolored multigraphs of type
`lambda`.  Put

```text
c_l=1                                  if l=1,
c_l=l!(l-1)!/2                         if l>=2.        (1.5)
```

For prescribed labeled vertex sets of size `l`, `c_l` is the number of
alternating cycles which use every vertex.  For `l>=2`, choose one perfect
matching, choose an `l`-cycle for the relative permutation, and divide by
two for interchanging the two matchings.

### Proposition 1.2 (exact type counts)

For `lambda=(1^m_1 2^m_2...)`,

```text
|mathcal G_lambda|
 =r!^2/[m_1! product_(l>=2)m_l!(2l)^m_l].            (1.6)
```

The number of ordered maps (1.2) with this graph type is

```text
a_lambda
 =2^(r-m_1)|mathcal G_lambda|
 =r!^2 2^(r-m_1)
   /[m_1! product_(l>=2)m_l!(2l)^m_l].               (1.7)
```

In particular,

```text
sum_(lambda partition r)a_lambda=(2r)!/2^r.          (1.8)
```

#### Proof

Partition each labeled vertex part into blocks of sizes prescribed by
`lambda`, pair blocks of equal size, and on every paired block choose one
of the cycles counted by (1.5).  The two set partitions contribute

```text
[r!/(product_l(l!)^m_l m_l!)]^2,                    (1.9)
```

and pairing equal-size blocks contributes `product_l m_l!`.  Substitution
of (1.5) gives (1.6).

For every role in a nontrivial component, its two incident labels may be
assigned to its ordered occurrence slots in two ways.  A double-edge role
has only one assignment.  There are `r-m_1` roles of the first kind,
which proves (1.7).  Finally, an unrestricted map satisfying (1.3) is an
assignment of the `r` labels, each with multiplicity two, to `2r` ordered
slots.  This gives the right side of (1.8), and the cycle types partition
those assignments.  QED.

If the two cells in every role are required to be different already on
this axis, then `m_1=0`.  At depth greater than one, a doubled edge on one
axis is allowed: the two complete word addresses may first differ on a
different axis.

---

## 2. Two matchings and the exact Gram matrix

Fix a real bounded centered `h in L_infinity(mu)`.  For two finite marked
row indices `m,n` and `sigma in S_r`, define the transversal monomial

```text
H_sigma(m,n)
 =product_(i in [r])
    h o T^(p_i(m)+p_(sigma(i))(n)).                   (2.1)
```

Let

```text
A_(sigma,tau)(m,n)
 =int H_sigma(m,n)H_tau(m,n)dmu.                     (2.2)
```

For every fixed `m,n`, `A(m,n)` is a positive semidefinite `r! by r!`
Gram matrix.

### Lemma 2.1 (edge coloring)

Every `G in mathcal G_lambda` is the union of two perfect matchings.  If
the matchings are represented by `sigma,tau in S_r`, then the cycle type
of `sigma^(-1)tau` is `lambda`.  The number of ordered pairs
`(sigma,tau)` which color one fixed `G` is

```text
2^(c(lambda)-m_1).                                   (2.3)
```

#### Proof

Color the edges alternately on every nontrivial even cycle.  Each color
meets every vertex once and is therefore a perfect matching.  The two
parallel edges in a `C_2` component receive the two colors in the unique
way as an ordered multiset.  Each nontrivial component permits the two
alternating colorings, independently.  Following first one matching and
then the inverse of the other traverses exactly the corresponding cycle,
so the relative permutation has the stated type.  QED.

For an uncolored graph `G`, let

```text
M_G(m,n)
 =int product_((i,j) in E(G), with multiplicity)
      h o T^(p_i(m)+p_j(n)) dmu.                     (2.4)
```

Any edge coloring `G=sigma union tau` gives the exact identity

```text
M_G(m,n)=A_(sigma,tau)(m,n).                         (2.5)
```

There is no limiting assertion in (2.5).

Let `C_lambda subset S_r` be the conjugacy class of type `lambda`.
Because one uncolored graph occurs `2^(r-m_1)` times among ordered
occurrence maps, while it occurs `2^(c(lambda)-m_1)` times among ordered
matching colorings, (2.5) gives the following exact finite-stage transfer.

### Theorem 2.2 (cycle-class Gram trace)

```text
sum_(theta: type(theta)=lambda) M_(G_theta)(m,n)
 =2^(r-c(lambda))
   sum_(sigma in S_r)sum_(pi in C_lambda)
      A_(sigma,sigma pi)(m,n).                       (2.6)
```

Equivalently, if `R_lambda` is the right-regular conjugacy-class operator
on `ell2(S_r)`, the right side is, up to the harmless inverse convention,

```text
2^(r-c(lambda)) Tr(A(m,n)R_lambda).                  (2.7)
```

For the Hamilton type `lambda=(r)`,

```text
sum_(theta: Hamilton)M_(G_theta)
 =2^(r-1)sum_sigma sum_(pi an r-cycle)
      A_(sigma,sigma pi).                            (2.8)
```

For the all-double type `lambda=(1^r)`, (2.6) is simply

```text
sum_sigma ||H_sigma(m,n)||_2^2.                      (2.9)
```

### 2.1 What positivity says, exactly

For every fixed `pi`, Cauchy--Schwarz gives

```text
|sum_sigma A_(sigma,sigma pi)(m,n)|
 <=Tr A(m,n).                                        (2.10)
```

Indeed the left side is the sum of scalar products of two permutations
of the same finite vector family.  Thus

```text
|Tr(A R_lambda)|<=|C_lambda|Tr A.                    (2.11)
```

This is the full origin-free trace estimate.

It cannot be sharpened to positivity of a nontrivial cycle type.  The
class operator `R_(r)` for `r`-cycles is indefinite.  On the standard
irreducible representation of `S_r`, its scalar is

```text
|C_(r)| chi_std((r))/dim(std)
 =-(r-1)!/(r-1)=-(r-2)!,                             (2.12)
```

because an `r`-cycle has no fixed point and
`chi_std(pi)=#Fix(pi)-1`.  Hence a positive Gram matrix may have either
sign in (2.8).

There is a useful positive-definite reformulation.  Average the Gram
matrix over simultaneous left translations and put

```text
b_(m,n)(pi)
 =(1/r!)sum_(sigma in S_r)A_(sigma,sigma pi)(m,n).   (2.13)
```

Then `(b(alpha^(-1)beta))_(alpha,beta)` is positive semidefinite.  In
particular,

```text
|b_(m,n)(pi)|<=b_(m,n)(id).                          (2.14)
```

This controls a cycle coefficient by the doubled-matching energy, but it
provides no factor tending to zero with a hierarchy depth.

---

## 3. The literal ordered one-axis transfer

The preceding formulas are finite.  We now record exactly what happens
when one of the scale variables is the next licensed innermost limit.

For an incidence matrix `a_(ij) in {0,1,2}` with every row and column sum
two, set, for fixed `m`,

```text
F_(j,m)(x)=product_(i in [r])
              (h o T^(p_i(m))(x))^a_(ij).            (3.1)
```

Then the finite additive-grid identity is

```text
M_G(m,n)=int product_(j in [r])
                   F_(j,m)o T^(p_j(n)) dmu.          (3.2)
```

Taking the `n` row limit with `m` fixed is licensed by the definition of
the base off-diagonal joining:

```text
lim_(n->omega)M_G(m,n)
 =int_(X^r) product_j F_(j,m)(x_j) dlambda(x).        (3.3)
```

No test in (3.3) moves during that inner limit.

For arbitrary bounded functions `F_j`, proper product marginals of
`lambda` give the exact identity

```text
int product_j F_j d lambda
 =product_j int F_jdmu
  +Delta_lambda(F_j^0:j in [r]),                     (3.4)

F_j^0=F_j-int F_jdmu.                                (3.5)
```

Suppose `G` has at least one nontrivial cycle.  Every label vertex in a
nontrivial component is incident with two distinct roles, and hence

```text
int F_(j,m)dmu
 =<h,U_T^(p_k(m)-p_i(m))h> ->0                       (3.6)
```

for such a label.  Therefore the product term in (3.4) tends to zero and
the chronological depth-two coefficient is exactly

```text
L_G
 =lim_(m->omega)
   Delta_lambda(F_(0,m)^0,...,F_(r-1,m)^0).          (3.7)
```

Formula (3.7) is valid for connected and disconnected `G`.  If

```text
G=G_1 disjoint union ... disjoint union G_c,         (3.8)
```

then every `G_a` uses a proper role set and a proper label set when
`c>=2`.  Nevertheless the second term in (3.4) is the top form of
`lambda` on all `r` label coordinates.  It does not split as a product of
the component correlations.  Such a splitting would be a new assertion
about the top joining, not a consequence of its proper marginals.

For the Hamilton cycle, after relabeling its edges one obtains precisely

```text
L_H=lim_m Delta_lambda(
  (U^(p_j(m))h U^(p_(j+1)(m))h)^0:j in Z/rZ).        (3.9)
```

This is the moving top form hidden by the concise phrase "cyclic pair
leakage."  Each individual two-shift product is a fixed-test weak-null
object after one endpoint is normalized, but all `r` tests move together
in (3.9).  Twofold mixing supplies (3.6), not the vanishing of (3.9).

### 3.1 General depth and the order audit

For pair addresses

```text
e_i={u_i^0,u_i^1},          u_i^epsilon in [r]^d,    (3.10)
```

the literal coefficient in `eta_(d+1)` is

```text
Lambda_d(e_0,...,e_(r-1))
 =lim_(m_0->omega)...lim_(m_d->omega)
   int product_(i,epsilon)
     h o T^[p_i(m_0)+sum_(a=1)^d
                 p_(u_(i,a)^epsilon)(m_a)] dmu.     (3.11)
```

The displayed order is chronological from newest outer scale to oldest
innermost scale; `m_d` is evaluated first.  At the innermost remaining
axis, freeze every outer index and group the occurrences by that axis
label.  If its incidence graph is all-fiber-two, (3.1)--(3.4) apply with
the fixed outer offsets absorbed into the two factors of each `F_j`.

One may not apply (3.3) to a non-innermost marked axis after the inner
limits have already been taken: its tests then depend on a completed
moving cluster.  Commutativity permits axis exchange for the full uniform
complete-grid polynomial, as in R-438, but not for one marked cycle
summand.  This is the precise order restriction in the cycle transfer.

---

## 4. Transpose and conjugacy-class symmetry

The transversal monomials obey the pointwise identity

```text
H_sigma(m,n)=H_(sigma^(-1))(n,m).                    (4.1)
```

Indeed, set `j=sigma(i)` in (2.1).  Consequently

```text
A_(sigma,tau)(m,n)
 =A_(sigma^(-1),tau^(-1))(n,m).                      (4.2)
```

If `pi=sigma^(-1)tau`, the relative permutation on the right side is
conjugate to `pi^(-1)` and hence has the same cycle type.  Summing (4.2)
over a whole type therefore gives

```text
mathcal A_lambda(m,n)=mathcal A_lambda(n,m),          (4.3)
```

where `mathcal A_lambda` denotes either side of (2.6).

Thus, for the same selected ultrafilter or the same two cofinal copies of
the marked sequence, the two Fubini-ordered limits of the **class
aggregate** agree.  For an individual labeled graph, (4.2) instead
relates its chronological limit to the reverse-order limit of the
transposed graph.

Equation (4.3) still does not identify an iterated limit with a
common-scale diagonal.  A bounded symmetric scalar kernel may have
nonzero off-diagonal iterated limit and zero diagonal.  Nor does (4.3)
turn the indefinite class trace (2.7) into a positive quantity.  The
origin-specific compatibility obtained here is therefore exact but not
a decay estimate.

Every entrywise iterated limit of `A(m,n)` remains positive semidefinite,
because positivity is a finite collection of closed quadratic
inequalities.  The limiting version of (2.13) is consequently a
positive-definite function on `S_r`.  Again, (2.14) survives with no
depth-dependent improvement.

---

## 5. Hard and noisy parity

Let

```text
W_r={x in F_2^r:sum_i x_i=0},
eta_2=Haar(W_r tensor W_r),                           (5.1)
```

and let `X_(ij)=(-1)^x_(ij)`.  For `sigma,tau in S_r`, character
orthogonality gives

```text
A_(sigma,tau)=1_(sigma=tau).                         (5.2)
```

Here is the direct incidence check, including possible fixed points of
`sigma^(-1)tau`.  The orthogonal complement of `W_r tensor W_r` consists
of the binary matrices

```text
F_(ij)=a_j+b_i.                                       (5.2a)
```

In row `i`, the character `H_sigma H_tau` has support empty when
`sigma(i)=tau(i)` and otherwise has support
`{sigma(i),tau(i)}`.  Thus every row has weight zero or two.  In (5.2a)
the two possible row weights are `|a|` and `r-|a|`.  For `r>=5` they
cannot both belong to `{0,2}`.  Hence all rows of `F` are identical.
Because `sigma` and `tau` are permutations, every column also has weight
zero or two; an identical nonempty two-point row repeated `r` times would
give two columns of weight `r`.  Therefore `F=0`, which is equivalent to
`sigma=tau`.  In that case every selected cell occurs twice and the
character is one.

Therefore every type containing a nontrivial cycle has coefficient zero
exactly.  If each cell is independently multiplied by a sign of mean
`theta`, every character which was zero under the hard code remains zero.
Thus the noisy-parity tower has the same conclusion on all nontrivial
cycle types.  This independently checks (2.6): its Gram matrix is the
identity, so every off-diagonal conjugacy-class trace vanishes.

The parity calculation is evidence for the desired physical decay, but
it uses the dual code and does not prove that an arbitrary one-`T`
off-diagonal hierarchy has an asymptotically diagonal transversal Gram
matrix.

---

## 6. Disconnected cycles do not factor under the certified static laws

The stress below works for a Hamilton cycle and for every disjoint union
of nontrivial cycles.  Let `G` be a simple 2-regular bipartite graph on
`[r] times [r]`, so it has no doubled-edge component.  On fair signs
`x_(ij)`, put

```text
R_i=product_j x_(ij),
Q_j=product_i x_(ij),
E_G=product_((i,j) in E(G))x_(ij).                   (6.1)
```

Choose

```text
|rho|<1-2^(-1/r),
0<|delta|<2(1-|rho|)^r-1,                            (6.2)
```

and define a density relative to uniform counting measure by

```text
D_G(x)=product_i(1+rho R_i)
      +product_j(1+rho Q_j)-1+delta E_G.             (6.3)
```

Both products in (6.3) are at least `(1-|rho|)^r`, so (6.2) gives strict
positivity.  Fourier orthogonality gives integral one.

Every proper row marginal is the product of the retained noisy-parity
row laws.  Indeed, integrating one omitted row kills every nonconstant
column character and kills `E_G`, since `G` uses two cells in that row.
The transposed assertion holds for every proper column marginal.  Every
set of fewer than `r` cells is iid fair.  Matched pairs of parallel lines
have exactly the tensor-square noisy-parity coefficient `rho^2`.

Nevertheless,

```text
int E_G D_G d(uniform)=delta.                         (6.4)
```

The character `E_G` is different from every union of complete rows and
every union of complete columns.  Formula (6.4) is therefore its isolated
Fourier coefficient.

When `G` has two or more components, (6.4) is an explicit failure of
cycle-component factorization under all the static proper-row,
proper-column, subcritical-cell, and matched-line laws.  Averaging (6.3)
over simultaneous row and column relabelings gives the same conclusion
for a conjugacy-class aggregate, after decreasing `|delta|` if necessary.

This is a finite static array, not the recursive graph cluster of one
mixing automorphism.  It does not contradict a future use of the dynamic
identity (3.11).  It proves that such a use must control the moving top
form (3.7); it cannot replace that form by a product over graph
components.

---

## 7. Relation to the flat quadratic coefficient

Use ordered pair addresses to write the exact two-cell part of R-457 as

```text
q_d^(2)
 =N^(-1)sum_(u!=v)J_uh J_vh,       N=r^d.            (7.1)
```

For an `r`-tuple of ordered pairs, fix one word coordinate and form its
incidence graph.  The contribution of the all-fiber-two subfamily of type
`lambda` is the physical ordered limit (3.11), summed with the exact
finite coefficient `N^(-r)`.  At one naked axis, the label multiplicity
is exactly `a_lambda` from (1.7).  With lower tails of length `d-1`, put
`N'=r^(d-1)`.  For a fixed ordered axis pattern of type `lambda`, the
number of ordered tail choices satisfying `u_i!=v_i` is

```text
N'^(2r)(1-N'^(-1))^m_1.                              (7.2)
```

Indeed a non-double role has arbitrary two tails, while a double role
requires two different tails.

Equations (1.7), (3.11), and (7.2) give an exact finite partition of this
one-axis subfamily.  They do not give a useful estimate term by term:
the number of moving pair addresses grows, while contractivity controls
only their complete flat sum.  Summing (2.10) similarly gives a constant
trace bound, not a power of `N`.

If a new theorem made the chronological transversal Gram matrices
asymptotically diagonal in the flat direction, (2.6) would kill every
nontrivial cycle type.  An all-double letter merely transfers a
lower-dimensional pair tuple and creates no fresh cycle; only its fully
matched-address subcase is already controlled in R-457/R-464.  Hard and
noisy parity have exactly the diagonal Gram property.  The one-`T`
hypotheses proved so far give only:

```text
finite Gram positivity,
class transpose symmetry,
the moving-top-form formula (3.7),
matched pair compression,
common-prefix transport of pair leakage.             (7.3)
```

No licensed implication from (7.3) to asymptotic Gram diagonalization is
known in this calculation.

---

## 8. Quantifier and circularity audit

1. The cycle classification is finite combinatorics.  It assumes only
   that each role and each selected scale label has multiplicity two.
2. Equations (2.1)--(2.8) hold before a limit.  They use only integer
   commutativity and alternating edge coloring.
3. In (3.3), `m` is fixed before `n` tends to its row limit.  Twofold
   mixing is used only for the fixed two-point correlation (3.6).
4. Disconnected components are not declared independent.  Formula (3.7)
   displays the full `r`-coordinate top form which prevents that
   inference.
5. Transpose symmetry is asserted for a conjugacy-class sum, or between
   one labeled graph and its transpose.  No arbitrary chronological axes
   are exchanged.
6. Positive semidefiniteness is used only for the genuine finite Gram
   matrix.  The cycle class operator is explicitly indefinite, so no
   positivity conclusion is smuggled into (2.7).
7. The parity tower and (6.3) are implication stresses.  Neither is
   claimed to be a bad off-diagonal hierarchy of a mixing `Z`-action.
8. The exact target remains the ordinary chronological limit of the flat
   sum.  No Cesaro, density-one, subsequential-in-depth, or common-scale
   diagonal convergence is substituted.

**Status.**  Completed classification, exact type enumeration,
finite-stage Gram/class-trace formula, ordered one-axis transfer,
transpose/positivity audit, and hard/noisy-parity and full-support static
tests.  The surviving origin-specific question is asymptotic
diagonalization or cancellation of the chronological transversal Gram
trace; the identities proved here do not establish it.
