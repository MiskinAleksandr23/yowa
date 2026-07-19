# R-321 — Typed two-scale rectangles and the finite parastrophic closure obstruction

## 0. Scope and conclusion

Let `r=s+1>=3` be a least possibly failed order.  Let

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)|->infinity                 (0.1)
```

be a bad row after common translation, and let `B_i` be the typed minimal
response factors of R-292, represented by maps

```text
pi_i:X->Z_i.                                        (0.2)
```

R-292 proves an internal factor circuit under the same-source law `kappa`:
every `pi_i(x)` is a measurable function of the other `s` components.
Suppose, for the strongest hard audit, that the external compressed line law
also has full typed divisions in every orientation.  This note asks whether
two copies of the bad row and all their parastrophes form a finite shared
rectangle which aligns the role factors and yields mediality.

The answer is no for the finite identities presently available.

1. For `r=3`, two row scales give a `3 by 3` sum grid.  There are six
   physical lines and three target orientations per line, hence eighteen
   parastrophic division formulas.  At cell `(i,j)`, all of them together
   expose only factor types `i` and `j`.  A parastrophe solves the same line
   relation for another one of its three already designated values; it does
   not expose the third component of a full cell state.
2. The four open-core full source bundles are product in the ordered
   two-scale limit.  This follows directly from twofold mixing, with an
   explicit three-term error ledger.  The four type-`2` edge outputs are
   determined from the core, but the type-`0` and type-`1` inputs needed at
   the last row and column remain free.  Row-first and column-first
   completion are two cyclic constraints, not two functions of the product
   core.
3. This failure persists at every finite Hamming depth and for every
   `r>=3`.  Starting from all factor components on the open core
   `{0,...,s-1}^d`, close under every external parastrophe and every internal
   factor-circuit division.  The exact closure consists only of

   ```text
   all components on the open core,
   plus the type-s component at cells having exactly one s-coordinate.
                                                               (0.3)
   ```

   No cell with two or more output coordinates is reached.  In particular
   the far corner `(s,...,s)` is not computed for any `d>=2`.  Increasing
   depth repeats rather than repairs the typed obstruction.
4. The obstruction is sharp.  For every finite quasigroup alphabet one can
   put a full internal Latin circuit in each cell and a possibly different
   typed Latin relation on every row and column of an `r by r` square.  The
   open `s by s` block is iid in full cell states, every row and column has
   the prescribed proper-product full-division law, yet the far-corner
   output remains uniform conditional on the entire open core.
5. For `r=3`, use the explicit nonmedial Latin table of R-306 externally and
   addition modulo six internally.  The resulting finite law has all
   internal and external parastrophes and an iid `2 by 2` full-state core,
   while the far output has conditional entropy `log 6`.  Since the external
   operation itself is nonmedial, the finite rectangle package cannot force
   a common compact abelian factor or an a.e. medial operation.

The finite stress is not a same-row off-diagonal cluster.  What it lacks is
the complete prelimit realization by sums of powers of one fixed
automorphism at unboundedly many nested scales.  The result proves that no
finite list of the two-row parastrophic, internal-circuit, product-boundary,
and returned-source identities can supply the typed shared rectangle used in
R-306.  A successful argument must exploit a genuinely infinite
constant-`T` compatibility not expressible by the finite closure rules below.

---

## 1. The physical two-scale grid

For row indices `m,n`, put

```text
X_(ij)^(m,n)=T^(p_i(m)+p_j(n))x,       0<=i,j<=s,    (1.1)
Z_(ij,k)^(m,n)=pi_k(X_(ij)^(m,n)).                   (1.2)
```

Commutativity of integer powers makes (1.1) one literal square: varying
`j` gives a translate of the `n`-row and varying `i` gives a translate of
the `m`-row.  Take the ordered limit

```text
n->infinity first with m fixed,
then m->infinity.                                    (1.3)
```

After a common finite diagonal extraction, every row and every column has
the compressed external cluster law.  No exchange of the two limits is
used.

Let the typed full-division relation be

```text
R subset product_(k=0)^s Z_k,                        (1.4)
```

with parastrophes

```text
F_k:product_(l!=k)Z_l->Z_k,
z_k=F_k(z_(-k))                 R-a.s.               (1.5)
```

In row `i`, the line tuple is

```text
(Z_(i0,0),Z_(i1,1),...,Z_(is,s)),                   (1.6)
```

whereas in column `j` it is

```text
(Z_(0j,0),Z_(1j,1),...,Z_(sj,s)).                   (1.7)
```

The component label is tied to the position in the bad row, not to the
full state carried by the cell.

### Proposition 1.1 (the complete finite parastrophe list)

For `r=3`, the two-scale square has exactly the following underlying line
relations:

```text
R_i: R(Z_(i0,0),Z_(i1,1),Z_(i2,2)),       i=0,1,2,
C_j: R(Z_(0j,0),Z_(1j,1),Z_(2j,2)),       j=0,1,2.   (1.8)
```

Taking every target orientation gives the eighteen formulas

```text
R_i^(k): Z_(ik,k)=F_k((Z_(il,l))_(l!=k)),
C_j^(k): Z_(kj,k)=F_k((Z_(lj,l))_(l!=k)),
                    i,j,k in {0,1,2}.                (1.9)
```

Input-order conventions are already part of the typed maps `F_k`; writing
both orders gives thirty-six notational presentations but no additional
random variable or constraint.

At a fixed cell `(i,j)`, the formulas in (1.9) mention only

```text
Z_(ij,i) and Z_(ij,j).                               (1.10)
```

If `i!=j`, the third factor component at that cell occurs in none of the
six line relations or their parastrophes.

#### Proof

The row containing `(i,j)` uses the cell in role position `j`, hence only
`Z_(ij,j)`.  The column uses it in role position `i`, hence only
`Z_(ij,i)`.  A parastrophe of a line changes which one of the three
designated values is solved for; it does not change which component map is
attached to a position.  This proves (1.8)--(1.10).  QED.

Rerooting a line subtracts one common exponent and cyclically rewrites
(1.8); it still attaches `B_k` to the old role-`k` cell.  Thus all
rerootings are contained in (1.9).

---

## 2. Product law of the four full boundary bundles

For `r=3`, write

```text
a_m=p_1(m)-p_0(m)=p_1(m).                            (2.1)
```

The open `2 by 2` core consists of the full source states at times

```text
0, a_n, a_m, a_m+a_n.                               (2.2)
```

### Lemma 2.1 (ordered two-scale product boundary)

For bounded `|f_ij|<=1`, `i,j in {0,1}`, put

```text
I_(m,n)=int product_(i,j<2)
 f_ij(T^(p_i(m)+p_j(n))x)dmu.                        (2.3)
```

Then

```text
lim_m lim_n I_(m,n)=product_(i,j<2)int f_ij dmu.     (2.4)
```

More precisely, define

```text
A_m(x)=f_00(x)f_10(T^(a_m)x),
B_m(x)=f_01(x)f_11(T^(a_m)x),                        (2.5)

beta_(m,n)=|int A_m (B_m o T^(a_n))dmu
             -int A_m dmu int B_m dmu|,

alpha_m^0=|int f_00(f_10 o T^(a_m))dmu
             -int f_00dmu int f_10dmu|,
alpha_m^1=|int f_01(f_11 o T^(a_m))dmu
             -int f_01dmu int f_11dmu|.             (2.6)
```

Then

```text
|I_(m,n)-product_(i,j<2)int f_ij dmu|
 <=beta_(m,n)+alpha_m^0+alpha_m^1.                  (2.7)
```

For fixed `m`, `beta_(m,n)->0` as `n->infinity`; both `alpha` terms tend
to zero as `m->infinity`.

#### Proof

Equation (2.3) is

```text
int A_m(x)B_m(T^(a_n)x)dmu(x).                       (2.8)
```

For fixed `m`, the two functions in (2.8) are fixed, so twofold mixing
gives the first assertion about `beta`.  Apply twofold mixing separately to
the two pair integrals in (2.5) to obtain the assertions about `alpha`.
Insert and subtract `(int A_m)(int B_m)` and then the two products of one-
point means.  Since every factor is bounded by one, the triangle inequality
gives (2.7).  QED.

For a fixed finite partition, summing (2.7) over its finitely many atom
rectangles gives total-variation convergence of the four full bundle names.
For arbitrary fixed measurable tests, approximate them by a countable
dense algebra; replacing four events changes any joint probability by at
most the sum of their four symmetric-difference errors, uniformly in
`m,n`.  Thus no uniformity in moving observables is hidden in (2.4).

### 2.1 General `r`

For `i,j<s`, put

```text
X_(ij)=T^(p_i(m)+p_j(n))x.                           (2.9)
```

For fixed `m`, group the integrand by the `s` values of `j`:

```text
F_(j,m)(x)=product_(i<s)f_ij(T^(p_i(m))x).           (2.10)
```

Mixing of order `s`, available by least-order minimality, gives

```text
lim_n int product_(j<s)F_(j,m)(T^(p_j(n))x)dmu
 =product_(j<s)int F_(j,m)dmu.                       (2.11)
```

Then order-`s` mixing in `m` gives

```text
lim_m int F_(j,m)dmu=product_(i<s)int f_ij dmu.      (2.12)
```

For a finite family of tests, define the inner error in (2.11) and the `s`
outer errors in (2.12).  The total error is bounded by their sum, because
all remaining factors have modulus at most one.  This is the exact
general-`r` analogue of (2.7).  Hence the open `s by s` array consists of
`s^2` iid full source bundles in the ordered two-scale limit.

---

## 3. The `3 by 3` closure ledger

Write the four iid full core bundles as

```text
A=X_00,       B=X_01,
C=X_10,       D=X_11.                               (3.1)
```

Every bundle carries its complete internal typed tuple
`(pi_0,pi_1,pi_2)`.  The four noncorner outer cells are

```text
E=X_02,       F=X_12,
G=X_20,       H=X_21,
Q=X_22.                                               (3.2)
```

The first four external divisions determine exactly

```text
E_2=F_2(A_0,B_1),       F_2=F_2(C_0,D_1),
G_2=F_2(A_0,C_1),       H_2=F_2(B_0,D_1).            (3.3)
```

Here subscripts on capital cell letters denote their factor components;
the use of `F_2` on both sides is disambiguated by its arguments.

The last row and column require

```text
Q_2=F_2(G_0,H_1),
Q_2=F_2(E_0,F_1).                                   (3.4)
```

The four inputs

```text
G_0,H_1,E_0,F_1                                    (3.5)
```

are not determined in (3.3).  At `G`, for example, the column determines
`G_2`; the row uses `G_0`; and the missing internal component `G_1` occurs
in no external line.  The internal circuit can recover any one component
from the other two, but one known component does not determine the other
two.  The same statement holds at the other three edge cells.

Every parastrophe in (1.9) merely solves one equation in (3.3)--(3.4) for a
different displayed variable.  It does not create a formula for (3.5) from
the core.  Thus (3.4) is a compatibility constraint on free edge data, not
an iid medial identity on `(A,B,C,D)`.

### Proposition 3.1 (the finite two-row diagram does not close)

Using all eighteen external parastrophes, all internal divisions at the
nine cells, and the complete four core states, there is no formal acyclic
derivation of `Q_2` from the core alone.  In particular the physical
equality of the two expressions in (3.4) does not yield two product-law
functions whose equality could be submitted to the R-306 shared-rectangle
argument.

#### Proof

This is the depth-two case of the exact closure theorem in Section 4.  It
can also be read directly from (3.3)--(3.5): each attempted parastrophic
solution for one variable in (3.5) uses `Q_2` or another variable in (3.5),
while an internal solution needs the third, unexposed component of the same
edge cell.  Hence every dependency path returns to the unresolved set
before reaching the core.  QED.

---

## 4. Exact closure under every finite-depth parastrophe

The obstruction has a simple combinatorial formulation valid in every
arity.  Fix a depth `d`.  A cell is indexed by

```text
u=(u_1,...,u_d) in [r]^d,             [r]={0,...,s}. (4.1)
```

Write `(u,k)` for factor component `k` of the full state at cell `u`.
Start with the full open-core information

```text
B_0={(u,k):u in {0,...,s-1}^d, k in [r]}.            (4.2)
```

Close under the following two families of rules.

* **External parastrophe.**  If `u_a=k` and every

  ```text
  (u^(a<-l),l),             l!=k,                    (4.3)
  ```

  is known, infer `(u,k)`.  Here `u^(a<-l)` replaces the `a`th coordinate
  by `l`.  This is every target orientation of every axis line.
* **Internal circuit.**  If `(u,l)` is known for every `l!=k`, infer
  `(u,k)`.                                                     (4.4)

Let `Cl_d` be the least set containing (4.2) and closed under (4.3)--(4.4).

### Theorem 4.1 (finite typed closure theorem)

For every `r=s+1>=3` and every `d>=1`,

```text
Cl_d=B_0 union
 { (u,s): exactly one coordinate of u equals s }.    (4.5)
```

In particular, if `d>=2`,

```text
((s,...,s),s) notin Cl_d.                            (4.6)
```

#### Proof

The right side of (4.5), call it `D`, is contained in `Cl_d`.  The open
core is present by definition.  If `u` has exactly one `s` coordinate,
apply the external rule on that axis with target type `s`; all its premises
replace the unique `s` by `l<s` and therefore lie in the open core.

It remains to prove that `D` is closed under both rules.  Put

```text
q(u)=|{a:u_a=s}|.                                    (4.7)
```

Consider an external inference of `(u,k)` along an axis with `u_a=k`.

* If `k=s`, each premise with label `l<s` has `q(u)-1` output
  coordinates and asks for component `l`.  Such premises all belong to
  `D` only when `q(u)-1=0`; then the target is exactly the second family in
  (4.5).
* If `k<s`, the premise with label `l=s` has `q(u)+1` output coordinates
  and asks for component `s`.  It belongs to `D` only when `q(u)=0`; then
  the target already belongs to the open core.

Thus no external rule leaves `D`.

For an internal inference, if `q(u)=0`, all components are already in the
open core.  If `q(u)=1`, `D` contains only component `s` at `u`.  To infer a
different component requires, among the other `s` components, at least one
non-`s` component besides the target because `s>=2`; it is absent.  To infer
component `s` requires all non-`s` components, also absent.  If `q(u)>=2`,
`D` contains no component at `u`.  Hence the internal rule also leaves `D`
closed.

Since `D` contains the initial set, is closed, and every additional element
of `D` was explicitly inferred, it is the least closure.  This proves
(4.5)--(4.6).  QED.

### Corollary 4.2 (unbounded depth does not create finite closure)

Adding finitely many new Hamming axes replaces `d` by a larger finite
integer.  The new global far corner still has at least two `s` coordinates
and remains outside the closure.  To expose a missing type of an old corner,
one may embed it in a new face with that type label, but the new line creates
new cells and moves the unresolved global corner outward.  No bounded-depth
iteration terminates.

Theorem 4.1 allows every external parastrophe on every axis and every
internal division at every cell.  It is therefore stronger than the finite
list generated by two physical bad rows.  Axis permutation, rerooting, and
commutativity preserve the coordinate labels and do not change (4.5).

---

## 5. Approximation and error ledger for a hypothetical closure

The combinatorial failure occurs before analytic limits.  For clarity,
record what the analytic argument would have given if a finite closure
existed.

Suppose a finite diagram used `M` oriented line divisions and produced two
measurable formulas

```text
Phi_row(A,B,C,D),       Phi_col(A,B,C,D)             (5.1)
```

for the same physical corner factor.  Fix finite partitions approximating
every factor map and every division used by the formulas.  Let

```text
epsilon_line=max failure probability of a named line identity,
epsilon_fact=sum of all factor/decoder approximation errors,
delta_core=TV(Law(A,B,C,D),mu^4)                     (5.2)
```

at the selected finite graph stages.  A union bound and coupling of the
core give

```text
P_(mu^4){Phi_row!=Phi_col}
 <=2M epsilon_line+2epsilon_fact+delta_core.          (5.3)
```

If the line relation is treated as one joint graph event per physical line,
`M=6`; if all three orientations are approximated separately, one may take
`M=18`.  The factor `2` permits separate row and column derivations.

By the ordered cluster convergence, after the finite algebra is fixed,
`epsilon_line` can be made arbitrarily small.  The factor approximation is
chosen next.  Lemma 2.1 makes `delta_core` arbitrarily small by first taking
the inner scale and then the outer scale in the licensed order.  Thus the
right side of (5.3) would tend to zero and (5.1) would yield a product-a.e.
rectangle identity.

Theorem 4.1 says that the premise of this calculation is false: there are
no such finite formulas.  No limit exchange or missing uniform error bound
is needed to see the first failure.  The variables in (3.5) never enter the
sigma-algebra generated by a finite typed division proof from the core.

---

## 6. A finite typed quasigroup stress

We now show that the formal nonclosure corresponds to genuine probability
models, not merely to a weak proof calculus.

Let `Q` be a finite set of size `N>=2`.  Let

```text
G:Q^s->Q,
F:Q^s->Q                                           (6.1)
```

be `s`-ary quasigroup operations: fixing the output and all but one input
determines the remaining input uniquely.  Define the full cell state space

```text
X=Q^s                                                 (6.2)
```

with uniform measure and typed component maps

```text
pi_k(x)=x_k,                         0<=k<s,
pi_s(x)=G(x_0,...,x_(s-1)).                          (6.3)
```

The tuple `(pi_0,...,pi_s)` is an internal full Latin circuit: any `s` of
its components determine the complete state.

On an `r by r` array `(x_ij)_(0<=i,j<=s)` impose the `2r` constraints

```text
pi_s(x_(i,s))
 =F(pi_0(x_(i,0)),...,pi_(s-1)(x_(i,s-1)))          (6.4)

pi_s(x_(s,j))
 =F(pi_0(x_(0,j)),...,pi_(s-1)(x_(s-1,j))).         (6.5)
```

Let `P_(F,G)` be the uniform law on the finite solution set.

### Theorem 6.1 (typed quasigroup square)

The law `P_(F,G)` has the following properties.

1. Every row and every column has the uniform typed full-division law

   ```text
   pi_s(y_s)=F(pi_0(y_0),...,pi_(s-1)(y_(s-1))).     (6.6)
   ```

   Every proper role marginal of this line law is the product of uniform
   full cell states.
2. The open `s by s` family `(x_ij)_(i,j<s)` is iid uniform on `X`.
3. Conditional on the entire open core,

   ```text
   pi_s(x_(s,s))                                    (6.7)
   ```

   is uniform on `Q`.  In particular its conditional entropy is `log N`
   and it is not a function of the core.
4. All internal divisions (6.3) and all external parastrophes of (6.6)
   hold pointwise.

#### Proof

The counting is clearest in incidence variables.  At an off-diagonal cell
`(i,j)`, the row constraint sees `pi_j(x_ij)` and the column constraint sees
`pi_i(x_ij)`.  Since `i!=j`, these two components of the internal Latin
circuit are independent uniform under a uniform full state; every pair of
values has exactly `N^(s-2)` preimages.  At a diagonal cell, both constraints
see the same scalar `pi_i(x_ii)`, and each value has `N^(s-1)` preimages.

After integrating the unused cell components, the incidence model has:

```text
one diagonal variable d_i for each i;
independent row and column incidence variables off the diagonal;
one F-relation on every row and every column.         (6.8)
```

Given the diagonal vector, each line relation has `N^(r-2)=N^(s-1)`
solutions in its remaining variables, independently of its fixed value.
Thus every diagonal vector and every allowed line tuple have constant fiber
size.  More explicitly, fix complete row `i`.  It fixes `d_i`, its row
incidence tuple, and one column-incidence value in each column `j!=i`.
Choose the other `r-1` diagonal values freely.  Conditional on them:

```text
each of the other r-1 rows has N^(r-2) completions;
column i has N^(r-2) completions;
each column j!=i has N^(r-3) completions,            (6.8a)
```

because it has its diagonal value and the value contributed by the fixed
row already specified.  These numbers are independent of the fixed row.
Every unused off-diagonal cell has the constant hidden multiplicity
`N^(s-2)` and every unused diagonal cell has multiplicity `N^(s-1)`.
Multiplying the constants proves that the row marginal is uniform on
(6.6).  The column proof is its transpose.  Deleting any one role from
(6.6) leaves arbitrary full states and a constant number `N^(s-1)` of
completions of the missing state, proving the proper-product claim in
item 1.

For item 2, fix arbitrary full states in the open core.  The top `s` row
constraints prescribe only `pi_s` of the `s` right-edge states; each has
`N^(s-1)` completions.  The left `s` column constraints similarly prescribe
only `pi_s` of the bottom-edge states.  Conditional on a prescribed
`pi_s`, any selected input component `pi_j` is uniform and every value has
`N^(s-2)` completions.

Write

```text
a_j=pi_j(x_(s,j)),        b_i=pi_i(x_(i,s)),         (6.9)
```

for the bottom-row and right-column incidence values.  The two last line
constraints require

```text
F(a_0,...,a_(s-1))=F(b_0,...,b_(s-1))=q,            (6.10)
```

where `q=pi_s(x_(s,s))`.  For each `q`, the fiber of an `s`-ary quasigroup
has size `N^(s-1)`.  Hence the number of choices in (6.10), all hidden edge
components, and the corner fiber is independent of both the fixed core and
`q`.  Every core assignment therefore has the same number of extensions,
proving item 2, and every `q` has the same number of extensions, proving
item 3.  Item 4 is built into (6.3)--(6.6).  QED.

Theorem 6.1 is the exact probability realization of Theorem 4.1 at depth
two.  The free variables in (6.9) are precisely (3.5).

### 6.1 An explicit nonmedial order-six instance

For `r=3`, take `Q=Z/6Z` and use the internal operation

```text
G(u,v)=u+v mod 6.                                    (6.11)
```

Use externally the Latin table

```text
F(a,x)=
0  4  5  3  1  2
1  2  3  4  5  0
2  0  1  5  3  4
3  1  2  0  4  5
4  5  0  1  2  3
5  3  4  2  0  1,                                   (6.12)
```

where rows are indexed by `a` and columns by `x`.  Every row and column is
a permutation, so all external divisions exist.  But

```text
F(F(0,0),F(1,1))=F(0,2)=5,
F(F(0,1),F(0,1))=F(4,4)=2.                          (6.13)
```

Thus `F` is not medial.

The uniform `3 by 3` law of Theorem 6.1 has:

```text
an iid 2 by 2 core of full states in (Z/6Z)^2;
the same proper-product hard typed line law on all six lines;
all eighteen external parastrophes;
all twenty-seven internal cell divisions;
and H(pi_2(x_22)|the full core)=log 6.               (6.14)
```

For reference, every fixed core has exactly `6^4` completions and every
fixed far output has `6^3` of them.  Every supported complete row has
exactly `6^7` extensions to the square, so its marginal is the uniform line
law.  These counts are the specialization of the incidence proof above.

Since a nonmedial `F` passes the entire finite typed square package, that
package cannot imply the R-306 shared rectangle, convolution idempotence of
section differences, or compact-abelian affine rectification.  The issue is
not merely that the three role spaces have different names: even on the
same six-element target set, the three maps `pi_0,pi_1,pi_2` select different
components of a full cell state.

---

## 7. Relation to literal powers and returned sources

At every finite physical stage all grid cells in (1.1) are powers of one
source point, and each role embedding has its inverse return.  This adds

```text
T^(-q)T^q A=A                                       (7.1)
```

for each named cell event.  It does not identify `pi_i(T^q x)` with
`pi_j(T^q x)` for `i!=j`, nor does it give a deterministic relation between
two distinct collision-free cell times.

R-307's dominance lemma permits every fixed finite collection of sum-grid
cells to be chosen pairwise separated, even for signed rows and stable
affine relations.  Consequently no universal finite closure may rely on an
unintended equality of two cell times.  Returned-source maps preserve the
component label when a cell is pulled back; they do not add an inference
rule beyond (4.3)--(4.4).

The finite quasigroup law is not asserted to possess the prelimit form
(1.1).  It proves the logical statement that the complete finite limiting
diagram does not determine the corner.  A theorem using the one fixed
automorphism coherently over unboundedly many refinements could still add
new information.  By Corollary 4.2, that information cannot be a finite
parastrophic closure at a larger Hamming depth.

---

## 8. Quantifier and arbitrary-order audit

1. The two scales are taken in the declared iterated order.  Lemma 2.1 does
   not interchange them.
2. Negative and interlaced row entries are allowed; only absolute pairwise
   differences enter the mixing hypotheses.
3. For general `r`, productness of the `s by s` open core uses mixing of
   order `s`, which is available only because `r=s+1` is the least failed
   order.  No higher-order mixing is used.
4. All line and factor tests are fixed before the corresponding graph
   limit.  The finite error ledger (5.3) contains every approximation and
   uses no rate of mixing.
5. The eighteen parastrophes for `r=3` are presentations of six underlying
   line events; they are not counted as independent probabilistic samples.
6. Internal factor-circuit divisions hold under the same-source law; the
   proof calculus uses them only at one literal cell.  It never substitutes
   that law for the external cluster law across different cells.
7. Theorem 4.1 grants more identities than the genuine two-row rectangle:
   every axis line and every internal division at arbitrary finite depth.
   Its failure is therefore a genuine typed incidence obstruction.
8. The quasigroup stress has exact hard divisions and product proper line
   marginals, but it is a static finite probability model, not a mixing
   off-diagonal counterexample.
9. The nonmedial table is used only to refute a formal finite-diagram
   implication.  No compact-group theorem is invoked before mediality.
10. For every finite `r`, the general construction uses an `s`-ary
    quasigroup and the closure proof uses only `s>=2`.  It does not prove
    one order and assume an induction to all higher orders.

---

## 9. Registry ledger and status

### Proposed mechanism

Use two independently escaping occurrences of the bad row, all target
orientations and parastrophes, and the iid open boundary to compute the same
far-corner factor by rows and by columns.  Apply R-306's shared-rectangle
theorem to obtain a common medial compact-abelian factor.

### Strongest positive statement

The full open boundary is genuinely product in the ordered two-scale limit,
with the explicit error ledger (2.7) and its order-`s` analogue.  If a
finite typed corner formula existed, (5.3) would rigorously transfer the
physical corner equality to a product-a.e. rectangle identity.

### Exact obstruction

No such finite formula exists.  In `r=3`, all eighteen parastrophes expose
only the row and column types at each cell.  In every arity and at every
finite depth, Theorem 4.1 computes the complete closure (4.5); the far
corner is outside it.  Adding axes moves the unresolved corner and does not
terminate.

### Stress tests

Theorem 6.1 constructs, for every finite quasigroup alphabet and arity, an
exact typed row/column square with iid full-state open core and uniform
undetermined far output.  The order-six instance additionally has a
nonmedial external operation while satisfying every internal and external
division in the finite square.

### Strength of the remaining step

A successful continuation must derive from the unbounded one-`T` graph
origin an alignment of the typed cell factors, or another identity not
generated by any finite Hamming parastrophe/internal-circuit calculus.
Finite larger rectangles, a finite list of returned-source equations, and
ordinary iterated product-boundary limits are ruled out.  Such an infinite
alignment would supply exactly the external shared rectangle missing in
R-306 and is therefore endpoint-strength.

**Status:** completed/registered.
