# R-552 — A polynomial exact-kernel Schur bound and the shallow-depth ledger

## 0. Scope and outcome

The late-separation arguments R-516/R-517 imposed exactness of a suffix
partition by partition-lattice inversion.  For a quotient partition with
`v` blocks this cost `v!` in trace-class Schur norm.  That estimate is
valid, but it is far from sharp when the physical target contains a fixed
number `k` of occurrences.

This note proves the exact replacement

```text
||Exact_pi||_(S1->S1)
 <=(1+sqrt(c))^b
 <=(1+sqrt(v))^k,                                    (0.1)
```

where `b` is the number of quotient blocks visible only on the target
side and `c` the number visible only on the remote side.  In the pair
target used throughout the moment induction,

```text
||Exact_pi||_(S1->S1)<=(1+sqrt(v))^2.                (0.2)
```

The estimate is uniform in the suffix alphabet and hence in hierarchy
depth.  It uses only row and column projections plus a Haagerup
factorization of a vertex-versus-injective-tuple incidence mask.  No
moment of the degree being proved is used.

Substitution in the late chamber replaces R-517 (6.5) by

```text
||W_(F_(d,ell,pi))||_1
 <= r(1+sqrt(v))^2
      r^(-(q-c_a(pi))(ell-1)/2),                     (0.3)
```

for a pair target, where `v=n-q`.  Thus the factorial exact-kernel cost is
not an obstacle to varying arity.

This improvement does **not**, by itself, complete the proposed amplified
shallow-depth argument.  R-549 shows that the exact Gaussian alignment has
coefficient `N^(-1/2)`, whereas a generic Bernoulli/XOR alignment has
coefficient `N^((1-s)/2)`.  More decisively, the independent R-551 audit
found an exact one-address lower bound for the iid Gaussian common
statistic.  In the high moment window `p~3R` that bound already forces
`log N >= (1-o(1))R log R`, or depth `d >= (1-o(1))R`.  At that depth the
Gaussian alignment is no larger than the R-546 upper scale.  Section 6
records this exact obstruction.  Thus the polynomial exact-kernel theorem
survives, but it does not open a shallow-depth contradiction.

---

## 1. Rectangular quotient geometry

Let `O=P disjoint_union Q` be a finite occurrence set.  The target side
`P` has size `k`; in the physical pair cut `k=2`.  Let `L` be any finite
label alphabet and let `pi` be a partition of `O` with block set
`mathcal V`, `|mathcal V|=v`.

The rectangular matrix indices are

```text
x in L^P,                  y in L^Q.                 (1.1)
```

First restrict to the equality support

```text
E_pi(x,y)=1_(pi<=ker(x,y)).                          (1.2)
```

On this support every block `B in mathcal V` has one well-defined label
`lambda_B`.  Split the blocks into

```text
mathcal R={B:B meets P, B misses Q},
mathcal C={B:B misses P, B meets Q},
mathcal X={B:B meets P and Q}.                       (1.3)
```

Put `b=|mathcal R|`, `c=|mathcal C|`.  Since distinct target-only blocks
contain distinct target occurrences,

```text
b<=k.                                                (1.4)
```

The exact-kernel mask on (1.2) is

```text
X_pi=1_(ker(x,y)=pi),                                (1.5)
```

or equivalently the requirement that all quotient labels
`(lambda_B)_(B in mathcal V)` be distinct.

---

## 2. One incidence multiplier

We use the following elementary trace-class Schur lemma.

### Lemma 2.1 (injective-column incidence)

Let row indices `x` carry a label `alpha(x) in L`.  Let column indices
`y` carry an injective `c`-tuple

```text
(beta_1(y),...,beta_c(y)) in L^c.                    (2.1)
```

Then the Schur multiplier

```text
I_c(x,y)=1_(alpha(x) belongs to {beta_j(y):j<=c})    (2.2)
```

has operator and trace-class multiplier norms at most `sqrt(c)`.  Hence

```text
1-I_c                                                 (2.3)
```

has both norms at most `1+sqrt(c)`.

#### Proof

In `ell_2(L)` put

```text
xi_x=e_(alpha(x)),
eta_y=sum_(j<=c)e_(beta_j(y)).                       (2.4)
```

Injectivity gives

```text
||xi_x||=1,             ||eta_y||=sqrt(c),           (2.5)
```

and (2.2) is exactly `<xi_x,eta_y>`.  The standard Hilbert-space
factorization of a Schur multiplier now gives norm at most the product of
the two suprema in (2.5).  Explicitly, if `A_t` and `B_t` are the diagonal
row and column operators with diagonal entries `xi_x(t)` and
`conjugate(eta_y(t))`, then

```text
I_c odot Z=sum_(t in L) A_t Z B_t,                  (2.6)

sum_t A_tA_t^*<=I,       sum_t B_t^*B_t<=cI.        (2.7)
```

The row/column operator Cauchy--Schwarz inequality proves the operator
bound `sqrt(c)`.  Trace duality proves the same bound on `S_1`.  Subtract
from the identity multiplier and use the triangle inequality to get
(2.3).  QED.

The estimate includes `c=0`, with the natural value one for the
no-equality mask.

---

## 3. Polynomial exact-kernel theorem

### Theorem 3.1 (fixed-target exactness)

On matrices already supported on `E_pi`, entrywise multiplication by
`X_pi` has operator and trace-class norms at most

```text
(1+sqrt(c))^b<=(1+sqrt(v))^k.                       (3.1)
```

The constants do not depend on `|L|`.

#### Proof

First impose distinctness among all blocks in `mathcal R union mathcal X`.
Every one of their labels is visible in the row index, so this is a
diagonal row projection.  It is contractive on every Schatten class.

Next impose distinctness among all blocks in `mathcal C union mathcal X`.
This is a diagonal column projection and is likewise contractive.  After
these two projections, every pair of quotient blocks has distinct labels
except possibly a pair

```text
(B,C) in mathcal R times mathcal C.                  (3.2)
```

Fix `B in mathcal R`.  The labels of the `c` blocks in `mathcal C` are
already injective on the column side.  Lemma 2.1 therefore shows that
imposing

```text
lambda_B notin {lambda_C:C in mathcal C}             (3.3)
```

costs at most `1+sqrt(c)` in Schur norm.  Apply (3.3) successively for
the `b` target-only blocks.  The product of the masks is precisely (1.5),
and submultiplicativity gives the first inequality in (3.1).  The second
uses `b<=k` and `c<=v`.  QED.

### Corollary 3.2 (physical pair cut)

When `|P|=2`,

```text
||X_pi||_(S1->S1)<=(1+sqrt(v))^2<=2(v+1).           (3.4)
```

The last inequality follows from `2sqrt(v)<=v+1`.

---

## 4. Substitution in the late-separation chamber

Use the notation of R-516/R-517.  A lower suffix has exact kernel `pi`,

```text
v=|pi|=n-q,                                         (4.1)
```

and `c_a(pi)` blocks cross the target-versus-remote cut.  Before exactness
is imposed, the coordinate tensor is

```text
J_r^(tensor(d-ell)) tensor S_(r,pi)
 tensor E_(r,pi)^(tensor(ell-1)).                    (4.2)
```

The three exact digit bounds remain

```text
||J_r||_1=1,
||S_(r,pi)||_1<=r,
||E_(r,pi)||_1=r^(-(q-c_a(pi))/2).                  (4.3)
```

R-517 used the partition-lattice bound `v!` for the exactness filter.
Theorem 3.1 applies to the complete suffix alphabet

```text
L=[r]^(ell-1)                                       (4.4)
```

and is uniform in its cardinality.  For a pair target, (4.2)--(4.4) give

```text
||W_(F_(d,ell,pi))||_1
 <=r(1+sqrt(v))^2
   r^(-(q-c_a(pi))(ell-1)/2).                       (4.5)
```

This is (0.3).  All equality blocks which cross the cut were already
incorporated in `E_(r,pi)`; Theorem 3.1 acts on that supported matrix and
does not duplicate their cost.

At the quadratic endpoint `n=2r`, all `r` physical roles are pair roles
and the target choice in R-517 is unchanged:

```text
c_a(pi)<=floor(2q/r)<=q-1.                          (4.6)
```

For `q<r/2`, some pair target is disjoint from every nonsingleton block
and one may take `c_a(pi)=0`.  Hence at this quadratic endpoint the
strengthened small-deficit form is

```text
||W_(F_(d,ell,pi))||_1
 <=2r(v+1) r^(-q(ell-1)/2),       q<r/2.             (4.7)
```

No factorial or Bell-number factor occurs for one fixed exact partition.

For a general no-singleton load profile at degree `n<=3r-3`, let `p_2`
be the number of physical roles of load two.  Summing crossing-block
counts only over those available pair targets still gives

```text
sum_(a:load(a)=2)c_a(pi)<=2q,
c_a(pi)<=floor(2q/p_2) for some pair target a.       (4.8)
```

At the endpoint `n=3r-3`, the sharp universal guarantee is only
`p_2>=3`.  Therefore the cross-window estimate which may be used without
an extra load hypothesis is

```text
q-c_a(pi)>=ceil(q/3),
||W_(F_(d,ell,pi))||_1
 <=2r(n+1) r^(-q(ell-1)/6).                         (4.9)
```

Equation (4.7), with exponent `q/2`, must not be imported verbatim from
the all-pair endpoint into the full degree-`3r-3` window.

---

## 5. Summing exact partitions by deficit

Let `B(n,q)` be the number of partitions of an `n`-set with `n-q`
blocks.  A partition of deficit `q` can be encoded by choosing `q`
ordered pairs and taking the transitive closure of the corresponding
edges.  This overcounts, but proves

```text
B(n,q)<=n^(2q).                                      (5.1)
```

At the all-pair endpoint, for `q<r/2`, summing (4.7) at fixed
first-separation length gives

```text
sum_(pi:deficit q)||W_(F_(d,ell,pi))||_1
 <=2r(n+1)n^(2q) r^(-q(ell-1)/2).                  (5.2)
```

Thus every `q`-sector is summable once

```text
r^((ell-1)/2)>n^2.                                  (5.3)
```

For `n<=3r`, condition (5.3) already holds for a fixed numerical
`ell` once `r` is large.  Large deficits have a proportionally stronger
common-digit exponent in (4.5); grouping them by `q` avoids multiplying
the weakest `r^(-(ell-1)/2)` loss by the full Bell number.

This proves a genuine cross-arity improvement: the exact-kernel and
partition-count ledgers can be kept polynomial/exponential in the
deficit, rather than paying `(3r)! Bell(3r)` uniformly.

For the full no-singleton window through `3r-3`, use (4.9) instead.  It
gives the universally licensed sum

```text
sum_(pi:deficit q)||W_(F_(d,ell,pi))||_1
 <=2r(n+1)n^(2q)r^(-q(ell-1)/6).                   (5.4)
```

Thus the corresponding base is below one once

```text
r^((ell-1)/6)>n^2.                                  (5.5)
```

For `n<=3r` this again requires only a fixed numerical suffix length for
large `r`, but with a larger constant than (5.3).

---

## 6. The amplified shallow-depth comparison

Let an R-425 tower have arities

```text
R_j=2^j(R_0-2)+2,             s_j=R_j-1,             (6.1)
```

and let a depth-`d` address grid have `N=R_j^d` cells.  R-546 gives, from
the finite Gaussian window near `p=3R_j`, the conditional upper scale

```text
m_p^(1-s_j)
 =exp[-(1/2+o(1))R_j log R_j].                       (6.2)
```

R-549 computes the best Gaussian common-to-independent scalar as

```text
N^(-1/2)=exp[-(d/2)log R_j].                         (6.3)
```

The formal scalar scales cross when `d<R_j`, but that comparison omits an
exact high-moment contribution of the common statistic.  Let

```text
B_N=N^(-1/2) sum_(w=1)^N prod_(a=1)^s g_(a,w),
D_N=prod_(a=1)^s (N^(-1/2) sum_(w=1)^N g_(a,w)),     (6.4)
```

where all `g_(a,w)` are independent standard Gaussians.  If `p` is even,
every term in the multinomial expansion of `E|B_N|^p` is nonnegative.
Keeping only the `N` terms for which all `p` factors use the same address
gives the exact lower bound

```text
E|B_N|^p >= N^(1-p/2)(E|g|^p)^s,
||B_N||_p >= N^(1/p-1/2)m_p^s.                      (6.5)
```

Consequently, even in the ideal iid Gaussian model, having the common
statistic within a fixed factor of the target scale `m_p` requires

```text
N^(1/p-1/2)m_p^(s-1) <= C.                          (6.6)
```

For `p=3R+O(1)`, `s=R-1`, and
`log m_p=(1/2)log p+O(1)`, (6.6) implies

```text
log N >= (1-o(1))R log R,
d=log N/log R >= (1-o(1))R.                         (6.7)
```

At precisely that depth, (6.3) is already

```text
N^(-1/2) <= exp[-(1/2-o(1))R log R],                (6.8)
```

the same asymptotic scale as (6.2).  Hence the proposed
`d=Theta(R/log R)` Gaussian diagonal lies outside the high-moment regime
needed for the argument; a uniform triangular estimate cannot repair this
one-address lower bound.

There is also a separate physical-law issue: finite moment agreement does
not provide the convex order needed to transport the Gaussian rotation to
the one-`T` construction.  But (6.5)--(6.8) rule out the shallow argument
already before that transport question.  The exact conclusion of R-552 is
therefore (3.1)--(5.4), together with the no-go calculation (6.5)--(6.8).

---

## 7. Quantifier and circularity audit

1. `L` is arbitrary and finite in Theorem 3.1; the bound is uniform as
   the suffix length grows.
2. The matrix is first restricted to `pi<=ker`; all quotient labels are
   therefore well defined before row/column injectivity is imposed.
3. Row and column projections impose every inequality involving a
   crossing block.  Lemma 2.1 is used only for target-only versus
   remote-only blocks.
4. The target size `k` is fixed before applying (3.1).  The physical
   pair-target consequence uses exactly `k=2`.
5. The `q-c_a>=q` improvement is confined to the all-pair small-deficit
   chamber.  The unrestricted `3r-3` window uses only `q-c_a>=q/3`.
6. The proof is for complete trace-class matrices and arbitrary payload
   blocks; it is not a scalar-sign calculation.
7. No desired degree-`n` moment or cumulant is invoked.
8. The one-address estimate (6.5) is an exact finite-`N` Gaussian
   inequality.  It shows that the formerly diagnostic crossing
   (6.2)--(6.3) occurs outside the required high-moment regime.

**Status.**  The polynomial exact-kernel Schur estimate and its
late-chamber substitution are proved.  The proposed amplified
shallow-depth contradiction is ruled out, even for the iid Gaussian
model, by the exact one-address contribution (6.5).
