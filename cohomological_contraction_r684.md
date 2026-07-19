# R-684 — cohomological dimension one, explicit bar contraction, and the
# fixed-role boundary gap

**Date:** 2026-07-16 UTC

**Status:** completed exact obstruction audit; no unrestricted order descent.

## 0. Verdict

Let `r>=3` be a least failed mixing order, let
`f_0,...,f_(r-1)` be fixed centered bounded readers, and let

```text
n(m)=(n_0(m),...,n_(r-1)(m)),
Delta_m=min_(i!=j)|n_i(m)-n_j(m)| -> infinity           (0.1)
```

be an arbitrary signed bad row.  There are two honest contractions of the
`Z` bar complex, and neither produces a fixed proper-role correlation.

1. The finite cellular comparison sends a long edge `[a,b]` to the signed
   unit path `L(a,b)`.  An explicit translation-equivariant chain homotopy
   satisfies

   ```text
   partial H+H partial=I-i p.                            (0.2)
   ```

   If `d=|a-b|>=2`, every finite two-chain `A` with

   ```text
   partial A=[a,b]-L(a,b)                               (0.3)
   ```

   obeys the exact lower bound

   ```text
   ||A||_1 >= (d+1)/3.                                  (0.4)
   ```

   Thus the algebraic `cd(Z)=1` contraction necessarily has unbounded
   physical support on separated, in particular superlacunary, markings.
   Applying qualitative mixing term by term would require a rate that beats
   this growing support.

2. A translation-invariant mean gives the norm-one bounded-cohomology
   homotopy

   ```text
   (sF)(g_0,...,g_(q-1))=M_x F(x,g_0,...,g_(q-1)),
   d s+s d=I.                                           (0.5)
   ```

   For the actual `r`-point correlation cochain

   ```text
   K(g_0,...,g_q)=int product_(i=0)^q U^(g_i)f_i dmu,
   q=r-1,                                               (0.6)
   ```

   twofold mixing gives `sK=0`.  Hence the strongest pointwise identity is

   ```text
   K=s(dK).                                             (0.7)
   ```

   The right side is not a proper-role primitive.  The face omitting the
   averaged cone vertex is exactly `K` again; every other face is another
   `r`-reader correlation with positional reader reassignment.  A nonzero
   top response therefore appears as a nonzero **top cocycle defect**, not
   as the boundary of an `(r-1)`-role statistic.

The distinction between positional bar faces and typed statistical faces is
essential when the `f_i` differ and remains an arity obstruction when all
`f_i` are the same sign reader.  Pure hard and soft parity have a nonzero top
Hoeffding tensor with every proper marginal boundary equal to zero.  A
literal primitive finite-state Bernoulli shift compiles either law at any
one prescribed signed shape, while fixed finite Laurent readers lose the
relation on a later superlacunary shape.  Finite Laurent hyperchains have no
nonzero cycle; bi-infinite cycles exist, but every truncation leaves a moving
boundary whose span follows the row.

The tempting cup-product repair is also exact but non-descending.  The orbit
differences `b_i(n)=U^n f_i-f_i` form bounded one-cocycles, and their `r`-fold
cup product has the explicit bounded Leibniz primitive
`f_0 cup b_1 cup ... cup b_(r-1)`.  After integration, and when the
associated path vertices are pairwise distinct (as they eventually are on
the separated bad row), the original `r`-role correlation is the unique
collision-free summand of that primitive; all other summands have adjacent
time collisions.  Bar degree has fallen, but all `r` tensor roles remain.

The first unsupported step is therefore fully concrete: replace either the
unbounded finite filling or the non-tight invariant-mean cone by one fixed
finite sum (or a uniform norm limit) of correlations using at most `r-1`
fixed readers.  Neither cohomological contraction performs that statistical
role deletion.

The central mean identity (0.7) was already registered in R-424.  R-684's
new exact contribution is the cellular projection, recursive homotopy, the
sharp-for-this-ledger lower bound (0.4), and the explicit typed-face audit.
The frontier itself is a duplicate of R-050/R-386/R-424/R-667/R-673, not a
new mechanism family.

---

## 1. Least failure with the ordinary signed quantifiers

Write

```text
U^n f=f o T^n,             n in Z.                     (1.1)
```

For `k>=2`, order-`k` mixing means that for every fixed bounded
`h_1,...,h_k` and every integer array `a_1(m),...,a_k(m)` with

```text
min_(i!=j)|a_i(m)-a_j(m)| -> infinity,                  (1.2)
```

one has

```text
int product_i U^(a_i(m))h_i dmu -> product_i int h_i dmu. (1.3)
```

Assume that (1.3) holds for every `2<=k<r` and fails for `k=r`.
The standard centering and subsequence normalization gives fixed real
readers with `int f_i dmu=0`, `||f_i||_infinity<=1`, a number `eta>0`, and
the signed row (0.1) such that, after changing one sign once,

```text
c_m:=int product_(i=0)^(r-1) U^(n_i(m))f_i dmu >= eta   (1.4)
```

for every `m`.  For every nonempty proper role set
`I proper subset {0,...,r-1}`,

```text
c_(I,m):=int product_(i in I)U^(n_i(m))f_i dmu ->0.     (1.5)
```

The case `|I|=1` is exactly centered; the other cases are the already known
orders applied to the inherited signed subrow.  No rate is available.

A common translation is pointwise harmless:

```text
int product_i U^(n_i(m)+a)f_i dmu=c_m                  (1.6)
```

for every integer `a`.  One may put one selected time at zero without
sorting.  If chronological order is useful, there are only `r!` labeled
orders, so a bad sequence has a bad subsequence on which one fixed
permutation sorts the times.  This is only the usual contradiction to an
ordinary limit; no Cesaro, density-one, or final subsequence conclusion is
being substituted for (1.3).

Every construction below keeps the same `T` and the same `f_i`.  The
finite-state examples later are audits of an algebraic implication, not
replacements for the persistent bad row (1.4).

## 2. Three different degrees and the typed-face audit

### 2.1 Common translation puts the response naturally in degree zero

For a fixed row index `m`, put

```text
A_m=product_i U^(n_i(m))f_i.                            (2.1)
```

The scalar translation orbit is

```text
a |-> int U^a A_m dmu=c_m.                              (2.2)
```

Thus the most literal scalar object is a constant homogeneous zero-cochain.
Its coboundary is zero, it represents the nonzero class in
`H_b^0(Z;R)=R`, and there is no negative-degree primitive.  Positive-degree
bounded-cohomology vanishing does not touch (2.2).

Equivalently, before choosing gap coordinates, the full correlation array is
a fixed vector in

```text
l^infinity(Z^r)^Z,                                     (2.3)
```

where `Z` acts by common translation.  Calling the `r-1` relative gaps bar
variables is useful bookkeeping, but it changes the displayed degree; it
does not supply a cocycle identity.

### 2.2 The correlation array is a genuine scalar homogeneous cochain

For `p>=0`, let `C_b^p(Z)` be the bounded diagonally translation-invariant
scalar functions on `Z^(p+1)`.  Define

```text
(dF)(h_0,...,h_(p+1))
 =sum_(j=0)^(p+1)(-1)^j
    F(h_0,...,hat(h_j),...,h_(p+1)).                    (2.4)
```

For every scalar function, independently of its origin,

```text
d^2F=0.                                                 (2.5)
```

Indeed, for each pair `i<j`, the tuple with both arguments deleted occurs
once with sign `(-1)^(i+j-1)` and once with sign `(-1)^(i+j)`.  These two
terms cancel.  Diagonal invariance is also preserved by (2.4).

After the ordered reader list `(f_0,...,f_q)` is frozen, (0.6) is therefore
a genuine member of `C_b^q(Z)`, even when the readers differ.  Invariance of
`mu` gives

```text
K(g_0+a,...,g_q+a)=K(g_0,...,g_q),                      (2.6)
```

and `|K|<=product_i||f_i||_infinity`.

The fact that `K` is a scalar cochain must not be confused with preservation
of reader types under its faces.  On the tuple `(x,g_0,...,g_q)`, (2.4)
reads

```text
dK(x,g_0,...,g_q)
 =K(g_0,...,g_q)
  +sum_(j=0)^q(-1)^(j+1)
      K(x,g_0,...,hat(g_j),...,g_q).                    (2.7)
```

Every occurrence of `K` on the right uses the full ordered list
`f_0,...,f_q`.  For example, in the term which omits `g_j`, `f_0` is attached
to `x`; the other coordinates are reassigned to the remaining reader slots
by position.  This term is not

```text
K_(hat j)((g_i)_(i!=j))
 :=int product_(i!=j)U^(g_i)f_i dmu,                    (2.8)
```

which has only `q=r-1` readers.  Equations (2.4)--(2.5) are type-correct as
scalar bar formulas precisely because they do **not** claim (2.8).

If all readers are one homogeneous sign `f_i=f`, positional reassignment is
invisible.  Nevertheless, every face in (2.7) is still an `r`-fold
correlation on an `r`-vertex face of an `(r+1)`-vertex configuration.  It is
not an `(r-1)`-fold correlation.  Homogenizing the readers repairs the label
issue but not the statistical-arity issue.

### 2.3 Typed role deletion is a different complex

The data licensed by leastness are the separately typed arrays (2.8), one
for each proper subset of roles.  Deleting `g_j` and deleting `f_j` together
is a statistical marginal operation.  Standard group-bar deletion removes
one geometric argument while retaining the number of coefficient slots of
the cochain being evaluated.

At one fixed row one can always place the scalar `c_m` on a selected proper
face and call it a simplicial primitive.  Such a primitive depends on `m`
and on the missing coordinate; it is not a fixed function of the displayed
proper roles.  This is the exact type error hidden by an unqualified phrase
such as “the top simplex is a boundary of its proper faces.”

## 3. The explicit finite cellular/bar contraction

### 3.1 Normalized homogeneous chains and the cellular line

Let `B_p` be the real normalized homogeneous bar chain group with basis

```text
[a_0,...,a_p],             a_i in Z,                   (3.1)
```

where a tuple with two consecutive equal vertices is degenerate.  Its
unaugmented boundary and translation are

```text
partial[a_0,...,a_p]
 =sum_(j=0)^p(-1)^j[a_0,...,hat(a_j),...,a_p], p>=1,
partial[a]=0,                                           (3.2)

tau_k[a_0,...,a_p]=[a_0+k,...,a_p+k].                  (3.3)
```

Give finite chains the coefficient `l1` norm.  Let `P_*` be the cellular
chain complex of the integer line: `P_0` has the integer vertices,
`P_1` has the positively oriented unit edges `[j,j+1]`, and `P_p=0` for
`p>=2`.

For `a,b in Z`, define the signed unit path

```text
L(a,b)= sum_(j=a)^(b-1)[j,j+1],            b>a,
       =-sum_(j=b)^(a-1)[j,j+1],           b<a,
       =0,                                 b=a.          (3.4)
```

Define the translation-equivariant projection `p:B_*->P_*` by

```text
p[a]=[a],                 p[a,b]=L(a,b),
p=0 in degrees >=2.                                     (3.5)
```

It is a chain map.  The only nontrivial check is

```text
L(b,c)-L(a,c)+L(a,b)=0,                                 (3.6)
```

which is exact for every signed triple.  Let `i:P_*->B_*` be the evident
inclusion.

### 3.2 A recursive translation-equivariant homotopy

For an integer `a`, define the cone

```text
C_a[v_0,...,v_p]=[a,v_0,...,v_p].                       (3.7)
```

Modulo degenerate chains, on every positive-degree chain,

```text
partial C_a+C_a partial=I.                              (3.8)
```

The positive-degree qualification is essential in the unaugmented complex:
on a vertex `[v]` the left side of (3.8) would be `[v]-[a]`.  This degree is
never coned below.  Set `H_(-1)=H_0=0`.  For a basis simplex
`sigma=[a_0,...,a_p]`, `p>=1`, define recursively

```text
z_sigma=sigma-i p(sigma)-H_(p-1)(partial sigma),
H_p(sigma)=C_(a_0)z_sigma.                              (3.9)
```

This is an actual finite formula at every fixed simplex.

**Proposition 3.1 (exact cellular comparison).**  For every `p>=0` and every
finite chain `c in B_p`,

```text
partial H_p c+H_(p-1)partial c=c-i p(c).                (3.10)
```

Moreover `H_p tau_k=tau_k H_p` for every integer `k`.

**Proof.**  Assume (3.10) in degree `p-1`.  Since `p` is a chain map,

```text
partial z_sigma
 =partial sigma-i p(partial sigma)
  -partial H_(p-1)partial sigma
 =0.                                                    (3.11)
```

Equation (3.8) gives `partial H_p sigma=z_sigma`, which rearranges to
(3.10).  All ingredients in (3.9) translate together with `a_0`, proving
equivariance.  The degree-zero case is immediate.  QED.

### 3.3 The signed long-edge formula and unavoidable support

For `b>a`, (3.9) gives

```text
H_1[a,b]= -sum_(j=a+1)^(b-1)[a,j,j+1].                 (3.12)
```

For `b<a`, it gives

```text
H_1[a,b]= sum_(j=b)^(a-1)[a,j,j+1].                    (3.13)
```

The last simplex `[a,a-1,a]` in (3.13) is nondegenerate; only consecutive
repetitions are normalized away.  Directly,

```text
partial H_1[a,b]=[a,b]-L(a,b).                          (3.14)
```

The two formulas have respectively `b-a-1` and `a-b` basis terms.  This
asymmetry only records the choice of positively oriented cellular edges.

**Proposition 3.2 (finite filling lower bound).**  Let `a,b in Z` and
`d=|a-b|>=2`.  If a finite two-chain `A` satisfies (0.3), then

```text
||A||_1 >= (d+1)/3.                                    (3.15)
```

No equivariance hypothesis on `A` is required.

**Proof.**  For `d>=2`, the long edge `[a,b]` is distinct from all `d` unit
edges in `L(a,b)`.  Hence

```text
||[a,b]-L(a,b)||_1=d+1.                                (3.16)
```

The boundary of one normalized two-simplex has at most three terms, so
`||partial A||_1<=3||A||_1`.  Combine this with (0.3) and (3.16).  QED.

Thus no finite-support comparison of the bar resolution with the
length-one cellular resolution can be uniformly bounded on long marked
edges.  A global comparison homotopy already fails uniformity in degree
one; its higher recursive terms inherit this nonlocal path ledger.

### 3.4 The exact dual identity does not lower roles

For a scalar `p`-cochain `F`, put

```text
(hF)(c)=F(H_(p-1)c),             c in B_(p-1).          (3.17)
```

Dualizing (3.10) gives, for every finite `p`-chain `c`,

```text
F(c)-F(i p(c))=(d hF)(c)+(h dF)(c).                    (3.18)
```

For `p>=2`, `p(c)=0`, so (3.18) is an exact algebraic contraction.  If
`dF=0`, it writes `F=dhF`.  However,

```text
|(hF)(c)|<=||F||_infinity ||H_(p-1)c||_1,              (3.19)
```

and Proposition 3.2 rules out a gap-uniform bound for the comparison.
More importantly, `F(H_(p-1)c)` still evaluates `p`-cochain values on
`p`-simplices.  Applied to (0.6), it still uses all `r` readers.  The words
“degree drops by one” do not mean “one statistical role was deleted.”

Even granting, contrary to the type audit, that all `L_m` summands produced
by a filling were proper-role correlations bounded by `epsilon_m`, the only
available estimate would be

```text
|sum_(ell=1)^(L_m)e_(m,ell)|<=L_m epsilon_m.            (3.20)
```

Qualitative mixing gives `epsilon_m->0`, not
`L_m epsilon_m->0`.  The exact scalar example

```text
L_m=m,                  e_(m,ell)=1/m                  (3.21)
```

has every summand tending to zero and sum equal to one.  This is the growing
soft-sum loss in its simplest form; no product estimate has been used.

## 4. The norm-one invariant-mean contraction

### 4.1 Exact bounded-cohomology formula

Let `M:l^infinity(Z)->R` be a positive translation-invariant mean with
`M(1)=1`.  For `F in C_b^p(Z)`, `p>=1`, define `sF` by (0.5).
Translation invariance of `M` and diagonal invariance of `F` show that
`sF in C_b^(p-1)(Z)`, and

```text
||sF||_infinity<=||F||_infinity.                        (4.1)
```

**Proposition 4.1 (mean contraction).**  For every `p>=1` and every
`F in C_b^p(Z)`,

```text
d(sF)+s(dF)=F                                           (4.2)
```

pointwise on every integer `(p+1)`-tuple.

**Proof.**  At `(g_0,...,g_p)`, the first face of
`dF(x,g_0,...,g_p)` omits `x` and is the constant
`F(g_0,...,g_p)`.  Every other averaged face is

```text
M_x F(x,g_0,...,hat(g_j),...,g_p)                       (4.3)
```

with sign `(-1)^(j+1)`.  It cancels the same term in `d(sF)`, whose sign is
`(-1)^j`.  QED.

The mean has norm one but no finite or tight support.  If a countably
additive translation-invariant probability on `Z` existed, every singleton
would have the same mass `alpha`; finite additivity forces `alpha=0`, while
countable additivity would then give total mass zero.  Every invariant mean
assigns mass zero to every finite subset.  Thus (4.2) is not an average over
one fixed finite physical window and cannot itself be installed as a fixed
reader.

### 4.2 Application to the actual correlation cochain

Fix `g_0,...,g_(q-1)` and put

```text
G=product_(i=1)^q U^(g_(i-1))f_i.                      (4.4)
```

Then

```text
K(x,g_0,...,g_(q-1))=int U^x f_0 . G dmu ->0
                      as |x|->infinity                 (4.5)
```

by twofold mixing and `int f_0 dmu=0`.  The sequence in (4.5) lies in
`c_0(Z)`, and every invariant mean vanishes on `c_0(Z)`.  Therefore

```text
sK=0.                                                   (4.6)
```

Combining (4.2) and (4.6) proves the promised fully quantified identity:

```text
for every (g_0,...,g_q) in Z^(q+1),
K(g_0,...,g_q)=(s dK)(g_0,...,g_q).                    (4.7)
```

Expanding (2.7) inside the mean makes (4.7) completely transparent:

```text
(s dK)(g_0,...,g_q)
 =M_x K(g_0,...,g_q)
  +sum_(j=0)^q(-1)^(j+1)
      M_x K(x,g_0,...,hat(g_j),...,g_q)
 =K(g_0,...,g_q).                                      (4.8)
```

Every mean in the sum is zero by (4.5).  The surviving term is the original
top correlation itself.  In particular,

```text
dK=0  implies  K=0,                                    (4.9)
```

and a bad value `|K(n_0(m),...,n_q(m))|>=eta` implies

```text
||dK||_infinity>=eta.                                  (4.10)
```

Equations (4.7)--(4.10) say that the obstruction is noncocyclicity.  They do
not identify one term of `dK` with (2.8), and they do not use a lower-order
mixing hypothesis beyond the twofold mixing used in (4.5).

The same calculation holds in the homogeneous-sign case.  There the face
labels no longer shift visibly, but all terms of `dK` are still `r`-point
moments.  Thus neither typed readers nor homogeneous signs turn (4.7) into a
proper-role identity.

### 4.3 Why the norm-one homotopy does not repair the finite homotopy

The two contractions make opposite trades.

* The cellular homotopy has finite physical support at every fixed row, but
  its support and `l1` norm diverge with a long marked relation.
* The invariant-mean homotopy has operator norm one, but its support is
  finitely additive, non-countably-additive, and completely non-tight.

Neither trade yields an ordinary correlation of fixed readers.  Replacing
the mean by a Følner average would introduce a window length; taking that
length to infinity is a Cesaro operation, and choosing a row-dependent
window returns to the moving-reader problem.  The exact identity (4.8)
already shows that even this replacement would be averaging top terms, not
proper-role terms.

### 4.4 The cup-product cocycle and its full-role Leibniz primitive

Let `E=L^infinity(mu)` with the Koopman `Z`-action.  For every fixed reader
put

```text
b_i(n)=U^n f_i-f_i.                                     (4.11)
```

This is a bounded one-coboundary and hence a one-cocycle:

```text
b_i(a+b)=b_i(a)+U^a b_i(b),
||b_i||_infinity<=2||f_i||_infinity.                    (4.12)
```

Use the projective tensor coefficient module
`E^(tensor_pi r)` with diagonal action.  For
`s_j=g_1+...+g_j`, define the inhomogeneous cup cocycle

```text
B_r(g_1,...,g_r)
 =b_0(g_1)
   tensor U^(s_1)b_1(g_2)
   tensor ...
   tensor U^(s_(r-1))b_(r-1)(g_r).                     (4.13)
```

The cup-product Leibniz rule gives the explicit primitive

```text
A_(r-1)(g_1,...,g_(r-1))
 =f_0
   tensor b_1(g_1)
   tensor U^(s_1)b_2(g_2)
   tensor ...
   tensor U^(s_(r-2))b_(r-1)(g_(r-1)),                 (4.14)

delta A_(r-1)=B_r,                                     (4.15)

||A_(r-1)||_infinity
 <=2^(r-1)product_(i=0)^(r-1)||f_i||_infinity.          (4.16)
```

Thus this route starts with a genuine bounded cocycle, unlike `K`.  It does
not, however, primitive the top correlation cochain.  It primitives the
full cubical orbit difference (4.13).

To see exactly what its scalar evaluation contains, let

```text
Lambda(h_0 tensor ... tensor h_(r-1))
 =int product_i h_i dmu.                               (4.17)
```

This is a bounded invariant functional.  Put `a=Lambda A_(r-1)` and
`b=Lambda B_r`.  Then

```text
delta a=b                                                (4.18)
```

exactly.  Define path vertices `v_0=0` and
`v_j=g_1+...+g_j`.  Since

```text
U^(v_(i-1))b_i(g_i)
 =U^(v_i)f_i-U^(v_(i-1))f_i,                            (4.19)
```

direct expansion gives the fully quantified identity

```text
a(g_1,...,g_(r-1))
 =sum_(epsilon in {0,1}^(r-1))
   (-1)^(number of i with epsilon_i=0)
   int f_0 product_(i=1)^(r-1)
       U^(v_(i-1+epsilon_i))f_i dmu.                    (4.20)
```

The all-one choice is precisely

```text
K(v_0,...,v_(r-1)).                                    (4.21)
```

If the path vertices `v_0,...,v_(r-1)` are pairwise distinct, it is the
unique collision-free term.  Indeed, `f_0` occupies `v_0`; to avoid
colliding with it, `f_1` must choose its upper endpoint `v_1`.  Inductively,
once `f_(i-1)` occupies `v_(i-1)`, `f_i` must choose `v_i`.  Every other
choice then has at most `r-1` distinct time clusters, and each cluster
consists of one reader or two adjacent readers.  Without pairwise
distinctness this uniqueness statement is false (and is not used).

Suppose now that `(v_0(m),...,v_(r-1)(m))` is pairwise separated.  The
already known mixing orders evaluate every non-top term in (4.20) as the
product of the fixed integrals over its collision clusters.  Because all
`f_i` are centered, every partition containing a singleton has limit zero.
There is no singleton only when `r` is even, in the unique adjacent perfect
matching

```text
{0,1},{2,3},...,{r-2,r-1}.                              (4.22)
```

Consequently the ordinary asymptotic identity is

```text
a(g_1(m),...,g_(r-1)(m))
 =K(v_0(m),...,v_(r-1)(m))+D_f+o(1),                   (4.23)

D_f=0,                                                   r odd,
D_f=(-1)^(r/2) product_(j=0)^(r/2-1)
          int f_(2j)f_(2j+1)dmu,                        r even. (4.24)
```

Thus the bounded primitive contains the bad top correlation, up to a fixed
collision constant and an ordinary lower-cluster error.  It has not
converted that correlation into a proper-role reader.

For `r=3`, write the two path gaps as `a,b`.  Equation (4.20) is the exact
four-term identity

```text
a_2(a,b)
 =int f_0(U^a f_1-f_1)(U^(a+b)f_2-U^a f_2)dmu

 =K(0,a,a+b)
  -int f_0 U^a(f_1f_2)dmu
  -int (f_0f_1)U^(a+b)f_2 dmu
  +int (f_0f_1)U^a f_2 dmu.                            (4.25)
```

Its coboundary is

```text
(delta a_2)(a,b,c)
 =a_2(b,c)-a_2(a+b,c)+a_2(a,b+c)-a_2(a,b)
 =Lambda B_3(a,b,c).                                   (4.26)
```

If `0,a_m,a_m+b_m` are pairwise separated, twofold mixing and centering
kill all three collision terms in (4.25), so

```text
a_2(a_m,b_m)=K(0,a_m,a_m+b_m)+o(1).                    (4.27)
```

This is the opposite of order descent: the norm-controlled primitive keeps
the entire three-role spike.

Any primitive supplied abstractly by bounded-cohomology vanishing still
lives in the same coefficient module `E^(tensor_pi r)`.  The theorem lowers
cochain degree; it contains no natural map

```text
E^(tensor_pi r) -> E^(tensor_pi (r-1))                  (4.28)
```

which deletes one statistical role while preserving (4.18).  Marginalizing
a centered tensor factor instead kills the pure top sector, as the parity
audit below makes exact.  Hence choosing a different norm-controlled
primitive does not repair the arity gap without an additional dynamical
proper-role theorem.

## 5. Nonzero objects with zero finite statistical boundary

### 5.1 Pure hard and soft parity

For `rho in [-1,1]`, define a law on `r` fair signs by

```text
p_rho(y)=2^(-r)(1+rho product_(i=0)^(r-1)y_i).          (5.1)
```

It is a probability and satisfies

```text
E_rho product_iY_i=rho,                                (5.2)

Law((Y_i)_(i in I))=uniform product
                  for every proper I subset {0,...,r-1}. (5.3)
```

For `rho=+/-1`, (5.1) is hard parity supported on one parity hyperplane.
For `|rho|<1`, it is a full-support soft law.  Summing over any omitted sign
kills the top character and proves (5.3).

More algebraically, let

```text
h(y)=product_i y_i,
(M_j h)(y_(hat j))=(1/2)sum_(y_j=+/-1)h(y).             (5.4)
```

Then

```text
h!=0,                    M_jh=0 for every j.            (5.5)
```

Thus the pure top Hoeffding tensor is a nonzero object with every finite
proper marginal boundary equal to zero.  This statistical boundary is not
the group-bar boundary (2.4).  It explains why replacing positional bar
faces by typed marginal faces cannot work algebraically: the replacement
annihilates precisely the top class one is trying to detect.

The hard and soft laws have the same proper-role data as product measure.
Consequently no identity depending only on the proper marginal laws of one
row can recover `rho`.  This is stronger than saying that one attempted
inequality is weak; the input data are literally identical.

Soft constraints also cannot be multiplied as if they were hard equations.
If a sign `Z` has `E Z=rho` with `|rho|<1`, then

```text
E(Z^2)=1 !=rho^2=(E Z)^2.                              (5.6)
```

Any multiplication of many edge expectations needs an independently proved
factorization.  Lower-order mixing does not factor a growing, row-dependent
family.

### 5.2 The genuine group-cohomology zero-boundary class is degree zero

There is also a literal group-cohomology example already present in the
problem: the constant scalar response (2.2).  It is a nonzero degree-zero
cocycle with zero boundary and no negative-degree primitive.  The top
Hoeffding cycle (5.5) and the group class (2.2) live in different complexes,
but both warn against inferring a proper-role boundary from positive-degree
vanishing.

## 6. Laurent hyperchains, superlacunarity, and finite-state compilers

### 6.1 Finite one-shape hyperchains have no cycle

Let `S subset Z` be a nonempty finite scalar shape and write

```text
P_S(u)=sum_(s in S)u^s in F_2[u,u^(-1)].                (6.1)
```

A finite selector `q=(q_a)` of translates has scalar boundary

```text
(partial_S q)_v=sum_(s in S)q_(v-s) mod 2.              (6.2)
```

If `Q(u)=sum_a q_a u^a`, then the exact identity is

```text
sum_v(partial_Sq)_v u^v=P_S(u)Q(u).                    (6.3)
```

Because the Laurent polynomial ring over `F_2` is an integral domain,

```text
q finite and partial_Sq=0  implies q=0.                 (6.4)
```

Thus a nonzero finite cohomological/hypergraph cycle cannot be made from
distinct translates of one finite scalar shape.  This is an algebraic
zero-boundary statement, independent of mixing.

Normalize `min S=0`, put `D=max S>0`, and allow a bi-infinite selector.
Equation `partial_Sq=0` becomes the reversible length-`D` recurrence

```text
sum_(s in S)q_(v-s)=0 mod 2.                            (6.5)
```

The coefficients at `s=0,D` are one, so the update on `F_2^D` is a
permutation.  Every nonzero state lies on a nonzero periodic orbit of period
at most `2^D-1`.  Hence nonzero infinite cycles do exist.

If such a periodic selector is truncated to `0<=a<N`, every vertex
`D<=v<=N-1` still cancels.  The finite boundary is contained in

```text
{0,...,D-1} union {N,...,N+D-1}.                        (6.6)
```

For a moving shape `S_m` with `D_m->infinity`, both the boundary width and
the reader addresses move.  Multiplying hard parity equalities across the
cycle is legitimate pointwise; multiplying the soft expectations is
forbidden by (5.6).  A fixed proper-role boundary has not been produced.

### 6.2 Superlacunary Laurent shapes defeat fixed finite supports

Represent a finite Walsh reader by a nonempty local support
`A_i subset [-R,R]`.  At physical time `t_i`, its support is `t_i+A_i`.
If

```text
min_(i!=j)|t_i-t_j|>2R,                                (6.7)
```

these translated supports are pairwise disjoint, so their symmetric
difference is nonempty.  In a fair Bernoulli shift the expectation of the
product is therefore exactly zero.

For example, for any fixed arity choose `B_m->infinity` and

```text
t_0(m)=0,
t_i(m)=(-1)^i B_m^i,             1<=i<r.               (6.8)
```

This is an arbitrary signed superlacunary row with ordinary pairwise
separation.  Every fixed finite Laurent catalogue eventually satisfies
(6.7).  To keep a Walsh collision, its support must grow with the row.  This
is the Laurent version of the unbounded bar filling in Proposition 3.2.

### 6.3 A literal primitive finite-state one-shape compiler

The preceding obstruction is persistence, not a one-shape algebraic
restriction.  Fix any distinct signed times

```text
t=(t_0,...,t_(r-1))                                    (6.9)
```

and any `rho in [-1,1]`.  On an iid finite-alphabet two-sided process take
a fair sign lane `(xi_k)` and an independent sign lane `(zeta_k)` with
`E zeta_k=rho`.  With the shift convention `xi_0 o T^n=xi_n`, define fixed
cylinder readers

```text
f_i=xi_0,                                  i<r-1,
f_(r-1)=zeta_0 product_(i<r-1)xi_(t_i-t_(r-1)).         (6.10)
```

At the prescribed row,

```text
Y_i=U^(t_i)f_i=xi_(t_i),                  i<r-1,
Y_(r-1)=zeta_(t_(r-1)) product_(i<r-1)xi_(t_i).         (6.11)
```

Consequently

```text
Law(Y_0,...,Y_(r-1))=p_rho,
E product_iY_i=rho,                                    (6.12)
```

and every proper output law is product.  When `|rho|<1`, the one-step
transition matrix has every row equal to a strictly positive stationary
law, hence is primitive.  At `rho=+/-1`, discard the deterministic noise
coordinate; the fair Bernoulli source remains primitive on its support.
Thus (6.12) has literal graph provenance inside one all-orders-mixing
finite-state automorphism.

Let

```text
R=max_(i<r-1)|t_i-t_(r-1)|.                            (6.13)
```

Keep the readers (6.10) fixed and evaluate them at a later shape `s` with
minimum gap greater than `2R`.  The first `r-1` fair supports are singletons
near their respective `s_i`, while the last fair support is contained in
`s_(r-1)+[-R,R]`.  All supports are disjoint, so

```text
E product_i U^(s_i)f_i=0.                              (6.14)
```

The compiler is therefore exact at one chosen shape and fails exactly at a
later superlacunary shape.  It disproves any finite-shape algebraic
inference, but it is not a persistent bad row and hence not a counterexample
to multiple mixing.

## 7. What a fixed proper-role boundary would have to say

The desired conclusion does follow from an explicit fixed boundary of the
following form.  This statement records sufficient quantifiers; it is not
being asserted equivalent to an unspecified cohomological condition.

**Proposition 7.1 (fixed proper-role certificate).**  Retain (0.1) and
(1.4).  Suppose there are:

* a fixed integer `L>=1`;
* for each `1<=ell<=L`, a fixed nonempty proper role set
  `J_ell subsetneq {0,...,r-1}`;
* fixed bounded readers `h_(ell,i)`, `i in J_ell`, with at least one centered
  reader in each `ell` term;
* fixed integer offsets `b_(ell,i)` and fixed scalars `alpha_ell`; and
* real errors `e_m->0`;

such that every displayed tuple

```text
(n_i(m)+b_(ell,i))_(i in J_ell)                        (7.1)
```

is pairwise separated as `m->infinity`, and, for every `m`,

```text
c_m=
 sum_(ell=1)^L alpha_ell
   int product_(i in J_ell)
       U^(n_i(m)+b_(ell,i))h_(ell,i) dmu
 +e_m.                                                  (7.2)
```

Then `c_m->0`, contradicting (1.4).

**Proof.**  Every integral in (7.2) has at most `r-1` fixed readers at
pairwise-separated signed times.  The known mixing order sends it to the
product of its means, which is zero because one reader is centered.  The
number of terms, readers, offsets, and coefficients are fixed.  Now let
`m->infinity` in (7.2).  QED.

This proposition is the exact fixed-boundary target.  The two contractions
miss it in different ways.

* `H` gives a growing family of `r`-reader simplex values and pays (3.15).
* `s` gives a non-tight mean of `r`-reader values, and (4.8) retains `K`
  through its leading top face.
* Typed marginal deletion gives the proper arrays (1.5), but pure parity
  makes all of them zero while keeping (5.2) nonzero.

The first unsupported inference is therefore

```text
one persistent graph-origin top response
  + cd(Z)=1 or amenability
    => one identity of the fixed form (7.2).             (7.3)
```

No calculation in Sections 2--6 proves (7.3).  Assuming a uniformly tight
or fixed proper-role primitive would be new dynamical information of the
same strength needed to close the least-order induction.

## 8. Requested prior-work comparison and novelty classification

The derivation above was completed before the following comparison.

| Prior entry | Exact overlap with R-684 | What R-684 adds |
|---|---|---|
| R-050 | Superlacunary markings have no bounded-complexity standard relation; internal/Følner certificates require error times complexity to vanish. | The chain-level filling inequality (3.15) gives an elementary `l1` constant for the cellular comparison. |
| R-386 | The long-edge coefficient `D_n=(u^n-1)/(u-1)` has `l1` and operator norm growing like `|n|`; marked monothetic geometry can look higher-dimensional locally. | The recursive homogeneous-chain homotopy (3.9) and signed formulas (3.12)--(3.14). |
| R-424 | Already proves the natural degree-zero audit, the invariant-mean contraction, `sK=0`, and exactly `K=s(dK)`; it also gives the stronger separated-Rajchman topology analysis. | Only the explicit cellular filling lower bound and fuller positional-type regression are new.  The main bounded-cohomology lemma is a duplicate. |
| R-667 | Already proves finite Laurent translate injectivity, bi-infinite recurrences, moving endpoint boundaries, the hard/soft distinction, and finite one-`T` Bernoulli compilers. | The same obstruction is recast as the finite bar/cellular support cost; no new infinite-boundary tightness is obtained. |
| R-673 | Already records exact scalar-potential zero holonomy and shows that passing moving coordinatewise powers through a singular weak limit is the theorem-strength gap; it also has finite Walsh catalogue stresses. | The invariant mean is another exact zero-holonomy contraction, but it likewise has no fixed carrier or proper-role reader.  No transport through the moving graph base is proved. |

Accordingly:

1. R-684 does **not** produce a new order-descent mechanism.
2. The strongest bounded-cohomology identity (4.7) is a direct rediscovery of
   R-424.
3. Propositions 3.1--3.2 are a useful new exact normalization of the finite
   support obstruction, with signs and constants frozen.
4. Sections 5--6 are deliberately duplicate stress tests tying that chain
   normalization to R-667/R-673's hard/soft, Laurent, and compiler ledgers.
5. The unresolved fixed-boundary statement is (7.2), not an appeal to an
   abstract equivalence or to vanishing cohomology.

## 9. Quantifier and provenance ledger

1. **All finite arities.**  Sections 1--7 apply separately to every fixed
   `r>=3`; no constant uniform in `r` is claimed.
2. **Arbitrary signed rows.**  Every formula uses integer times and absolute
   separation.  The cellular path reverses orientation when a gap is
   negative.  Sorting is optional and, when used, employs one fixed
   permutation subsequence.
3. **Ordinary limits.**  Only (1.2)--(1.5), (4.5), (6.8), and (7.2) take
   ordinary sequential limits.  The invariant mean is explicitly an
   algebraic diagnostic and is not passed off as an ordinary limiting
   conclusion.
4. **Fixed readers.**  The bad row, correlation cochain, and Proposition 7.1
   use fixed readers.  The one-shape compiler also uses fixed readers but is
   tuned to one prescribed row; equation (6.14) records the loss at later
   shapes.
5. **Literal one-`T` provenance.**  The cochain `K` comes from powers of the
   original `T`.  The cellular homotopy stays on literal integer vertices
   but adds top-arity cones.  The invariant mean loses finite/tight physical
   support.  The Bernoulli compiler is a literal all-orders-mixing graph
   model, but not a persistent compiler.
6. **No multiplied soft expectations.**  The proof makes no multiplication
   of moving expectations.  Equations (3.20)--(3.21) and (5.6) state exactly
   why the two tempting soft operations are invalid.
7. **No conclusion by equivalence.**  The only order-descent statement used
   is the fully quantified sufficient identity (7.2).  It is not derived.

## 10. Exact verification

The companion checker `verify_r684_cohomological_contraction.py` uses exact
integer and `Fraction` arithmetic to verify:

* `partial^2=0`, the cone identity, the cellular chain map, (3.10), and
  translation equivariance through degree four on signed regressions;
* the exact formulas (3.12)--(3.14), `l1` ledger (3.16), and the boundary
  operator constant three underlying (3.15);
* double-deletion cancellation, positional reader reassignment, and the
  homogeneous-sign arity count;
* formal cancellation in `ds+sd=I` and finite cyclic exact models of
  `sK=0 => K=s(dK)`;
* `delta A_2=B_3`, the four-term integrated cup expansion (4.25), and the
  unique collision-free/perfect-matching ledger through `r=9`;
* hard and soft parity at every `3<=r<=7` and every proper Walsh moment,
  together with the pointwise zero marginal boundary (5.5);
* finite Laurent injectivity, periodic nonzero recurrence cycles, and their
  two endpoint strips;
* an arbitrary-signed primitive Bernoulli one-shape compiler, its exact
  `p_rho` output law, and loss of its collision on a later superlacunary
  shape; and
* the growing soft-sum and soft nonmultiplicativity examples.

The frozen command is

```text
python3 verify_r684_cohomological_contraction.py
```

and prints

```text
R-684 exact checks passed: bar/cellular homotopy, typed faces, mean contraction, parity, Laurent boundary, primitive compiler
```

The checker verifies finite algebra.  The analytic statement (4.5) is the
ordinary definition of twofold mixing applied to one fixed bounded product;
the missing fixed-reader construction (7.3) is not encoded or assumed.
