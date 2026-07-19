# R-528: the first-arity four-cell synthesis and excess-two closure

## 0. Scope and theorem

Fix a marked proper-product physical row of arity `r=6`, its literal
ordered complete-grid hierarchy `(eta_d)`, and bounded centered payloads.
Write

```text
W_d=[6]^d,                 N=6^d.                    (0.1)
```

R-516 and R-520, with the audits R-517 and R-524, give polarized Gaussian
moments through degree thirteen.  R-525 proves that at degree fourteen the
weighted address automaton for the two no-singleton profiles

```text
A=(4,2,2,2,2,2),          B=(3,3,2,2,2,2)           (0.2)
```

is strictly below the pair-target Hilbert--Schmidt threshold `6^12`.
It leaves one typed question: whether the four-cell synthesis on the remote
side of profile `A` is bounded uniformly in the depth.

This note answers that question affirmatively.  For a normalized bounded
payload, let

```text
K_(4,d) delta_F=product_(u in F)J_u h,
F in binom(W_d,4).                                  (0.3)
```

The scalar and polarized versions satisfy

```text
||K_(4,d)||^2<=7                         (r=6),       (0.4)
```

uniformly in `d`.  There is no power of `N`, no line-count factor, and no
compression loss.  Consequently every marked polarized complete-role
interaction of type `A` or `B` tends to zero.  The degree-fourteen cumulant
recursion then gives all joint physical Gaussian moments through degree
fourteen.

The same argument repairs the adjacent endpoint omitted from the corrected
version of R-526:

```text
||K_(4,d)||^2<=5                         (r=7).       (0.5)
```

Together with R-526's already verified address count, repeated-incidence
ledger, and late mask, (0.5) extends its excess-two conclusion from `r>=8`
to `r=7`.  The proof for `r>=8` is not changed.

The new input is an exact low-cardinality vanishing theorem.  In an arity
`r` physical hierarchy, every centered correlation on `k` distinct
persistent cells is zero whenever

```text
r<k<=2r-3.                                           (0.6)
```

The endpoint is sharp for the stated structural inputs: at `k=2r-2`, the
hard tensor-parity hierarchy has the nonzero character obtained by adding
two axis lines meeting in one cell.

---

## 1. Persistent-cell preliminaries

Let

```text
H_d=L2_0(eta_d),
J_u:H_0->H_d,                  u in [r]^d,            (1.1)
```

be the persistent cell embeddings.  We use only the following certified
properties.

1. Every family of fewer than `r` distinct persistent cells has product
   law.
2. The `r` innermost slabs of `eta_(d+1)`, each with law `eta_d`, have
   proper-product marginal law.
3. For every physical target slab `a`, its pure-top cochannel obeys the
   forward common-word identity

   ```text
   C_(a,d)J_v=J_v^(tensor(r-1))C_(a,0).              (1.2)
   ```

4. A centered correlation on exactly `r` distinct cells is zero unless
   those cells form one complete coordinate-axis line (R-478).

All four statements hold with different bounded centered functions in
the cells.  We never polarize a preferred scalar sign in order to obtain
the arbitrary-function form.

The following elementary orthogonality will be used repeatedly.

### Lemma 1.1 (a short cell product misses every common word)

Let `u_1,...,u_s` be distinct persistent words, let `f_i` be bounded and
centered, and assume

```text
2<=s<=r-2.                                           (1.3)
```

Then for every word `v`,

```text
J_v^* product_(i=1)^s J_(u_i)f_i=0.                 (1.4)
```

#### Proof

Test the left side against a bounded centered `g in H_0`.  If `v` is not
among the `u_i`, the integral uses `s+1<=r-1` distinct cells and therefore
factors; every factor is centered.  If `v=u_j`, it uses `s<r` distinct
cells.  The cell `u_j` carries `g f_j`, while at least one other cell
carries a centered `f_i`, so the product value is again zero.  Bounded
centered tests are dense in `H_0`, proving (1.4).  QED.

---

## 2. Exact vanishing between arity and twice arity

### Theorem 2.1 (low-cardinality rerooting gap)

Let `r>=4`, let `d>=0`, and let `U subset [r]^d` consist of `k` distinct
persistent cells.  For bounded centered payloads `(f_u)_(u in U)`,

```text
r<k<=2r-3

implies

int_(eta_d) product_(u in U)J_u f_u=0.              (2.1)
```

#### Proof

Induct on `d`.  At depth zero there is no such set.  Group the cells by
their innermost digit, and let `q` be the number of occupied innermost
slabs.

Suppose first that `q<r`.  The occupied slabs form a proper family and are
independent.  If `q=1`, delete the common innermost digit and invoke the
induction hypothesis at depth `d-1`.  If `q>=2`, not every occupied slab
can contain at least `r` cells, since that would require at least `2r`
cells.  Hence one occupied slab contains between one and `r-1` distinct
centered cells.  Its correlation is its product value and is zero.  The
factorization over the occupied slabs makes the whole correlation zero.

It remains to take `q=r`.  Because `k<2r`, the positive slab-load profile
has a singleton.  Choose a singleton slab `a` as target.  Since `k>r`, at
least one remote slab `b` is heavy.  If it contains `s` cells, then

```text
2<=s<=k-(r-1)<=r-2.                                 (2.2)
```

In fact the same upper bound applies to every slab load.  Consequently
each within-slab product is centered: a slab contains at most `r-2`
distinct centered cells and therefore has zero scalar mean by the
subcritical product law.

Write the singleton target function as `J_v f`.  Rerooting the complete
slab correlation at `a` uses `C_(a,d-1)` in the distinguished
oldest-innermost direction.  The identity (1.2) puts its response in

```text
tensor_(i!=a) J_vH_0.                               (2.3)
```

The remote tensor is the tensor product, over the other slabs, of the
within-slab cell products.  Its factor in slab `b` is orthogonal to
`J_vH_0` by Lemma 1.1.  Therefore its pairing with (2.3) is zero.  This
completes the induction.  QED.

### 2.1 Sharpness of the endpoint

The proof fails for a concrete reason at `k=2r-2`: in the all-slab case a
heavy block may have size `r-1`, and testing it against the forced common
word may use exactly `r` cells.  Those cells can form an axis line.

This is realized in the hard tensor-parity hierarchy.  The symmetric
difference of two distinct coordinate-axis lines meeting at one cell has
weight

```text
r+r-2=2r-2                                           (2.4)
```

and belongs to the dual parity code, so the product of the corresponding
centered sign cells is one.  Thus (2.1) cannot be extended to `2r-2` from
proper-slab productness, common-word rerooting, and the axis-line law alone.

For the main arity, Theorem 2.1 gives in particular

```text
r=6: every seven- or eight-cell centered correlation is zero;
r=7: every eight-cell centered correlation is zero. (2.5)
```

---

## 3. Complete classification of the four-cell Gram support

For each four-subset `F` of `W_d`, fix an orientation and normalized
bounded centered payloads, and put

```text
Y_F=product_(u in F)J_uh_(F,u).                     (3.1)
```

Because four cells are subcritical at `r=6,7`, `||Y_F||_2=1`.  Different
orientations and payloads are allowed; the geometric support statement
below is independent of them.

All numerical Gram bounds below are first asserted for each fixed ordered
orientation.  Passing to a fully symmetrized occurrence convention is a
finite direct sum over the `4!` orientations and incurs only the fixed
orientation factor recorded later in (5.5), never a depth-dependent loss.

Let `F!=G` and put `s=|F intersect G|`.  At every shared cell, expand the
product of the two payloads as its scalar mean plus a centered function.

### Proposition 3.1 (the `r=6` Gram graph)

At `r=6`, a nonzero off-diagonal entry `<Y_F,Y_G>` is possible only in one
of the following two cases.

```text
(i)  s=2 and F union G is one six-point axis line;

(ii) s=1 and F triangle G is one six-point axis line. (3.2)
```

#### Proof

If `s=3`, the union has five cells and productness leaves a centered cell
appearing on only one side, so the inner product is zero.

If `s=2`, the four symmetric-difference cells are centered.  Expanding the
two shared products, the terms with zero or one centered shared payload use
four or five centered cells and vanish by subcritical productness.  The
remaining term uses six centered cells.  R-478 makes it zero unless the
six-cell union is an axis line.  This is (i).

If `s=1`, the scalar part of the shared product leaves the six centered
cells in `F triangle G`, and R-478 restricts them to an axis line.  The
centered part uses seven distinct centered cells and is zero by Theorem
2.1.  This is (ii).

If `s=0`, eight distinct centered cells occur and Theorem 2.1 makes the
entry zero.  These cases exhaust the possibilities.  QED.

The two types in (3.2) have disjoint incidence components.

* In case (i), `F` is a four-subset of a unique six-point line `L`.  Its
  neighbours are

  ```text
  G=(L\F) union E,             E in binom(F,2),      (3.3)
  ```

  so there are exactly six.  All fifteen four-subsets of `L` form one
  finite component.  A four-subset lies in at most one axis line.
* In case (ii), write `F={z} union A`, where `A` is a three-subset of the
  axis line `L` and `z notin L`.  Its sole neighbour is

  ```text
  G={z} union (L\A).                                 (3.4)
  ```

  A four-set cannot contain two triples lying on different axis lines,
  since those triples would share two points while distinct axis lines
  meet in at most one point.  These components are therefore matchings.
* A case-(i) vertex cannot be a case-(ii) vertex: all four of its points
  lie on `L`, whereas the common point `z` in (3.4) lies outside `L`.

Consequently the off-diagonal conflict graph has maximum degree six and
is a disjoint union of fifteen-vertex axis components, two-vertex matching
components, and isolated vertices.

### Proposition 3.2 (the `r=7` Gram graph)

At `r=7`, a nonzero off-diagonal Gram entry is possible only when

```text
|F intersect G|=1,
F union G is one seven-point axis line.              (3.5)
```

Every vertex in such an axis component has exactly four neighbours.

#### Proof

For intersection sizes three or two, the union has fewer than seven cells
and a symmetric-difference centered factor kills the product.  If the
intersection has size one, the scalar part of the shared product leaves six
centered cells and is zero by subcritical productness.  The centered part
uses the seven-cell union, so R-478 restricts it to an axis line.  If the
sets are disjoint, their eight-cell centered correlation is zero by Theorem
2.1.

On a fixed seven-point line, a four-set `F` has a neighbour with
intersection one precisely by choosing the common point in `F` and taking
all three points of `L\F`.  There are four choices.  Again a four-set lies
on at most one axis line.  QED.

### Theorem 3.3 (uniform scalar and polarized synthesis)

For every depth,

```text
||K_(4,d)||^2<=7       at r=6,
||K_(4,d)||^2<=5       at r=7.                       (3.6)
```

#### Proof

The Gram operator has identity diagonal blocks.  Every off-diagonal block
listed in Propositions 3.1--3.2 is a contraction, since it is `K_F^*K_G`
between two isometries.  The block Schur test bounds the Gram norm by one
plus the maximum conflict degree.  This gives seven and five.

For a polarized synthesis, take the fiber over `F` to be the appropriate
ordered tensor power of `H_0`.  Four-cell productness makes every diagonal
map an isometry.  The proofs of Propositions 3.1--3.2 use arbitrary
centered cell functions, so exactly the same zero blocks occur and every
remaining operator block is a contraction.  The same block Schur test
applies.  Symmetrizing over the `4!` orientations costs only a fixed
payload factor and never a power of `N`.  QED.

The finite incidence calculation is reproduced by
`verify_r528_k4_incidence.py`.  It gives

```text
r=6 axis component:       15 vertices, degree 6;
r=6 external matching:    20 vertices per (line,z), degree 1;
r=7 axis component:       35 vertices, degree 4.     (3.7)
```

---

## 4. Quartic Wick reduction without a hidden degree-fourteen input

We next verify that passing from a quartic Wick polynomial to its
four-distinct-cell part costs `o(1)` at `r=6`.  This is necessary because
the simpler `r>=7` argument in the first draft of R-526 used six-cell
subcritical productness, which is not available at `r=6`.

For one bounded centered real payload put

```text
X_u=J_uh,         sigma^2=E h^2,       mu_3=E h^3,
S=N^(-1/2)sum_uX_u.                                  (4.1)
```

Use the centered fourth Appell--Wick polynomial (equivalently, use the
following display modulo its scalar mean)

```text
R_4(S)=S^4-6sigma^2S^2-4(mu_3/sqrt(N))S+3sigma^4
       -E[S^4-6sigma^2S^2+3sigma^4].                (4.2)
```

The linear correction in (4.2) is essential for the exact one-cell
Hoeffding order.  Let

```text
A_u=X_u^2-sigma^2,          B_u=X_u^3-mu_3.          (4.3)
```

Its four-distinct-cell part is

```text
R_4^[4]=(24/N^2)sum_(F in binom(W_d,4))product_(u in F)X_u.     (4.4)
```

A direct equality-pattern expansion gives, again modulo a scalar,

```text
R_4-R_4^[4]
 =(12/N^2)sum_(i,j,k distinct; j<k) A_iX_jX_k
  +(6/N^2)sum_(i<j)A_iA_j
  +(4/N^2)sum_(i!=j)B_iX_j
  -(24sigma^2/N^2)sum_(i<j)X_iX_j
  +(1/N^2)sum_i
       [X_i^4-Eh^4-6sigma^2A_i-4mu_3X_i].           (4.5)
```

Every displayed cell payload is centered.

### Lemma 4.1 (quartic remainder)

At `r=6` or `r=7`, for fixed bounded polarized payloads,

```text
||R_4-R_4^[4]||_2=O(N^(-1/2)).                      (4.6)
```

Moreover there is a cell-Hoeffding decomposition

```text
R_4=R_4^[1]+R_4^[>=2],
||R_4^[1]||_2=O(N^(-3/2)),
J_w^*R_4^[>=2]=0                  for every w.       (4.7)
```

#### Proof

Consider first the three-cell sum in (4.5).  In its squared norm, equal
three-cell supports contribute `O(N^3)` terms.  Two distinct supports with
union of size at most five give zero by subcritical productness and a
centered symmetric-difference cell.  At `r=6`, two disjoint triples can
contribute only when their union is one axis line.  There are `d6^(d-1)`
lines and only a fixed number of ordered splittings of each line, hence
`O(dN)` such terms.  Thus its squared norm is

```text
O(N^(-4)(N^3+dN))=O(N^(-1)).                        (4.8)
```

At `r=7`, the disjoint union has six subcritical cells and contributes
zero, so the same bound is immediate.  Every two-cell sum in (4.5) has
`O(N^2)` diagonal support pairs after subcritical orthogonality and
coefficient `N^-2`; it is `O(N^-1)` in `L2`.  The one-cell sum has norm
`O(N^(-3/2))`.  Triangle inequality proves (4.6).

For (4.7), group (4.5) by the number of distinct cells.  The last line is
the one-cell part.  Every term using at least two distinct cells has a
centered payload in each used cell.  Testing its projection onto `J_wH_0`
uses at most five distinct cells.  Productness and a remaining centered
cell make the test zero, exactly as in Lemma 1.1.  The norm of the
one-cell line follows from persistent-cell orthogonality.  Polarization is
the finite multilinear expansion of the same identities.  QED.

The quadratic and cubic analogues are R-520/R-523:

```text
Q_2=Q_2^[2]+o_(L2)(1),
P_3=P_3^[3]+o_(L2)(1),                               (4.9)
```

with respective remainder bounds `O(N^-1/2)`.  The already proved moment
range through degree thirteen bounds all other fixed role-polynomial
`L2` norms.  Rerooting a complete-role defect at a remainder role and
using Cauchy--Schwarz therefore reduces profiles `A,B` to

```text
Delta(R_4^[4],Q_2^[2],Q_2^[2],Q_2^[2],Q_2^[2],Q_2^[2]),

Delta(P_3^[3],P_3^[3],Q_2^[2],Q_2^[2],Q_2^[2],Q_2^[2]).       (4.10)
```

No degree-fourteen moment is assumed in this reduction.

---

## 5. Pair-target cochannels

Let

```text
E_d=binom(W_d,2),       T_d=binom(W_d,3),
F_d=binom(W_d,4).                                  (5.1)
```

The pair synthesis is an isometry.  At `r=6`, the triple synthesis has
norm at most `sqrt(2)` by R-520.  Choose a physical pair role as target.

For profile `A`, the remote synthesis contains one four-cell factor and
four pair factors.  If `C_(a,d)` is the target cochannel, the completed
typed matrix is

```text
B_(A,a,d)
 =(K_(4,d)^* tensor K_(2,d)^*(tensor4))
      C_(a,d)K_(2,d).                               (5.2)
```

Theorem 3.3 gives

```text
||B_(A,a,d)||<=sqrt(7),
||B_(A,a,d)||_(S_2)^2<=7|E_d|.                      (5.3)
```

For profile `B`, target one of its four pair roles.  The remote synthesis
contains two triples and three pairs, so

```text
||B_(B,a,d)||<=2,
||B_(B,a,d)||_(S_2)^2<=4|E_d|.                      (5.4)
```

Passing from unordered cell sets to ordered occurrences costs the fixed
factors

```text
sqrt(4!(2!)^5)=16sqrt(3),
sqrt((3!)^2(2!)^4)=24,                              (5.5)
```

respectively.  Equations (5.3)--(5.5) are independent of the depth.  The
pair-target Hilbert--Schmidt support threshold remains exactly

```text
6^(14-2)=6^12.                                      (5.6)
```

---

## 6. Repeated-source sectors use only degree thirteen

The occurrence set has fourteen elements.  Fix a completed source
incidence pattern with `v<14` vertices, and let `t` be the number of
vertices incident with all six physical roles.

The degree-thirteen moment theorem and multilinear uniform boundedness,
followed by the R-478 partition-lattice inversion, uniformly bound every
centered injective persistent-cell statistic of order at most thirteen.
After centering the line payloads at the finite outer row parameter, only
full-degree vertices may contribute scalar means.  If `q<=t` of those
vertices are scalarized, the unnormalized injection is

```text
O(N^((v+q)/2)).                                    (6.1)
```

The physical normalization is `N^-7`.

* If `t=0`, then `v<=13` and the exponent is at most `-1/2`.
* If `t=1`, the full vertex consumes six incidences, so `v<=9`; the worst
  exponent is `(v+1-14)/2<=-2`.
* If `t=2`, twelve incidences are consumed, so `v<=4`; the worst exponent
  is `(v+2-14)/2<=-4`.
* Three full vertices are impossible because there are only fourteen
  incidences.

Thus every non-disjoint incidence pattern is `o(1)`.  This argument uses
moments only through order thirteen; the desired order fourteen is not
inserted through Banach--Steinhaus.

---

## 7. The verified weighted early entropy bound

R-525 orders the eleven recurrent profiles as

```text
(9,1,1,1,1,1), (8,2,1,1,1,1),
(7,3,1,1,1,1), (7,2,2,1,1,1),
(6,4,1,1,1,1), (6,3,2,1,1,1), (6,2,2,2,1,1),
A, B, (8,6), (7,7).                                 (7.1)
```

For its exact nonnegative domination matrix `M_14`, the integer vector

```text
w=(1006,1001,1001,1001,1001,1000,1001,
   11252,12378,1001,20208)^T                        (7.2)
```

satisfies

```text
M_14 w<=1902000000 w<6^12w.                         (7.3)
```

The minimum componentwise slack in the first inequality is
`18057500982`.  Lifting the weight by profile to exact partitions, target
alignments, and matching states proves the same bound for every refined
transition product.  Put

```text
delta=log(6^12/1902000000)>0.                        (7.4)
```

If an exact suffix kernel `pi` with `v=|pi|<14` first separates after
`ell` inner digits, Cauchy--Schwarz with (5.3) or (5.4) and the weighted
support count gives

```text
|D_(d,ell,pi)|
 <=C sqrt(d+1)
   exp{-1/2[delta d-(delta+log 6)ell]}.              (7.5)
```

The constant absorbs only the fixed synthesis, orientation, and profile
weights.  In particular, (0.4) is applied once to the completed depth-`d`
cochannel; its factor is not multiplied once per digit.

---

## 8. The late exact-kernel estimate

Let the common suffix partition have

```text
v=14-q,                 q>=1.                       (8.1)
```

For a pair target `a`, let `c_a(pi)` be the number of partition blocks
crossing its target/remote cut.  Profile `A` has five pair roles and
profile `B` has four.  Summing over those roles gives

```text
sum_a c_a(pi)<=q+t<=2q,                             (8.2)
```

where `t<=q` is the number of nonsingleton blocks.  Hence one fixed pair
target, chosen from `pi` before any digit is summed, obeys

```text
c_a(pi)<=floor(2q/5)  for A,
c_a(pi)<=floor(2q/4)  for B,
c_a(pi)<=q-1.                                       (8.3)
```

In that cut the normalized equality digit has exact trace norm

```text
6^-7 6^((v+c_a)/2)=6^(-(q-c_a)/2)<=6^-1/2.          (8.4)
```

The separating digit costs at most six, unrestricted outer digits cost
one, and exact-kernel Möbius inversion costs at most `v!`, paid once for
the whole suffix.  Pairing against the completed cochannel yields

```text
|D_(d,ell,pi)|<=C 6 v! 6^(-(ell-1)/2).              (8.5)
```

No target is realigned inside the trace pairing and no ordered row limits
are exchanged.

Choose

```text
theta=delta/(delta+2log 6),
kappa=delta log 6/[2(delta+2log 6)]>0.               (8.6)
```

Sum (7.5) for `ell<=theta d` and (8.5) for
`ell>theta d`.  There are only finitely many partitions of fourteen
occurrences, so

```text
|D_d^disj|<=C sqrt(d+1)exp(-kappa d)->0.             (8.7)
```

Section 6 removes every remaining incidence sector.  We have proved:

### Theorem 8.1 (first-arity excess-two endpoint)

For every marked proper-product physical hierarchy of arity six and every
fixed bounded polarized payload assignment,

```text
Delta(R_4 at one role,Q_2 at the other five roles)->0,

Delta(P_3 at two roles,Q_2 at the other four roles)->0.          (8.8)
```

Here `R_4,P_3,Q_2` are the centered Appell--Wick role polynomials.  Thus
the marked profiles `(4,2^5)` and `(3,3,2^4)` both vanish.

---

## 9. Singleton profiles and the degree-fourteen cumulant

For completeness we verify the lower-profile part of the cumulant step.

### Lemma 9.1 (every singleton load at degree fourteen decays)

Let `(n_0,...,n_5)` be a positive composition of fourteen containing a
singleton.  Every associated centered complete-role defect tends to zero.

#### Proof

If every load is at most five, this is R-446 Lemma 3.3, rerooted at a
singleton role.

Otherwise the largest load `m` belongs to `{6,7,8,9}`.  The loads outside
that heavy role, after removing the mandatory singletons, have the
following possible excess profiles:

```text
m=9: empty;
m=8: (2);
m=7: (3) or (2,2);
m=6: (4), (3,2), or (2,2,2).                        (9.1)
```

Use the cell-Hoeffding decompositions of the quadratic and cubic Wick
polynomials from R-523 and the quartic decomposition (4.7).  Reroot at a
singleton role.  The common-word response forces `J_w` in every remote
leg.  Any remote component using at least two distinct cells has zero
`J_w` projection, so that term vanishes exactly.  In every surviving term,
all non-heavy remote roles have become one-cell averages.  Their explicit
coefficients are at worst

```text
N^-1/2 for degree two,
N^-1   for degree three,
N^-3/2 for degree four.                              (9.2)
```

Now reroot at the heavy role and use the R-442 adjoint identity.  It pays

```text
N^((2-6)/2)=N^-2                                    (9.3)
```

and leaves the inner product of the heavy centered polynomial with one
additional complete-grid average.  There are at most `m+1<=10` fixed
factors.  The already proved joint moment range through degree thirteen
makes this inner product uniformly bounded by Hölder.  Equations
(9.2)--(9.3) force every remaining term to zero.  This exhausts (9.1).
QED.

In the exact one-row cumulant expansion at order fourteen, nonconstant
proper-image label maps vanish.  Constant maps contribute

```text
6^(1-14/2) kappa_(14,d)=6^-6 kappa_(14,d).           (9.4)
```

Every partition term with a smaller complete-role block tends to zero by
the polarized moment theorem through degree thirteen.  Lemma 9.1 removes
every surjective profile containing a singleton.  Subtracting two from
every remaining positive role load leaves total excess two, hence only the
profiles `A` and `B`.  Theorem 8.1 removes them.  Iterating the strict
contraction in (9.4), then using polarization and the moment--cumulant
formula, proves:

### Theorem 9.2

Every fixed finite family of bounded centered complete-grid averages in a
marked proper-product physical hierarchy of arity six has its joint
Gaussian moments through total degree fourteen.

---

## 10. The adjacent arity-seven repair

At `r=7`, Theorem 3.3 supplies the only synthesis estimate absent from the
corrected R-526 proof:

```text
||K_(4,d)||<=sqrt(5).                                (10.1)
```

R-526's exact raw active-alphabet count at `r=7` is

```text
647824247077<7^14=678223072849.                      (10.2)
```

Its repeated-source argument uses moments only through degree fifteen,
and its common-suffix pair target loses `7^-1/2` per equality digit.  The
quartic remainder Lemma 4.1 is valid at `r=7` without an axis exception.
Thus the entire early/late endpoint proof applies with the fixed leading
factor `sqrt(5)`.  The singleton audit of Section 9 has the same form: the
heavy load is at most ten, the final Hölder product has at most eleven
factors, and degree fifteen is already available.  Consequently the
excess-two profiles vanish and joint Gaussian moments extend through
degree sixteen at `r=7`.

This is a correction only to the omitted endpoint.  The `r>=8` theorem of
the revised R-526 uses its own simpler Gram classification and remains
unchanged.

---

## 11. Quantifier, polarization, and circularity audit

1. The marked row, arity, payloads, and physical target are fixed before
   the depth tends to infinity.
2. Theorem 2.1 is exact at every finite depth.  It uses the licensed
   innermost-slab decomposition and the forward cochannel identity, not an
   interchange of two selected row limits.
3. The theorem stops at `2r-3`; the tensor-parity word of weight `2r-2`
   prevents a silent extension.
4. The Gram proof treats all four intersection sizes.  Seven- and
   eight-cell unions are killed by Theorem 2.1; they are not mislabeled as
   subcritical.
5. A four-set belongs to at most one axis line.  Hence the line counts
   `d r^(d-1)` do not enter the operator norm.  Only the fixed local
   degrees six and four enter.
6. Polarized address fibers have operator-valued Gram blocks, but every
   allowed off-diagonal block is a contraction and the block Schur test is
   unchanged.
7. Lemma 4.1 explicitly includes the fourth Appell linear correction.
   Its only six-cell exception has `O(dN)` supports and is dominated by the
   `O(N^3)` diagonal ledger.
8. Repeated-source sectors invoke Banach--Steinhaus only through degree
   thirteen.  Neither the `K_4` bound nor the quartic remainder assumes a
   degree-fourteen flat moment.
9. The Perron certificate is exact integer arithmetic.  Its profile weight
   is lifted to every target/matching refinement before histories are
   multiplied.
10. The late target depends only on the fixed suffix partition.  It is not
    changed from digit to digit or after the cochannel is paired.
11. The conclusion concerns every marked orientation and every fixed
    polarized bounded payload, not merely the scalar symmetrized sum.

## 12. Registered conclusion

Completed/registered and independently accepted in R-533.  The first-arity four-cell
synthesis is uniformly bounded by `sqrt(7)`, the degree-fourteen marked
profiles `(4,2^5)` and `(3,3,2^4)` vanish, and the physical Gaussian moment
range advances through degree fourteen at arity six.  The same
low-cardinality rerooting lemma gives the missing `sqrt(5)` synthesis at
arity seven and repairs that endpoint of the excess-two theorem.  These
are fixed higher-moment advances; no origin-sensitive positive comparison
and no all-orders conclusion is asserted here.
