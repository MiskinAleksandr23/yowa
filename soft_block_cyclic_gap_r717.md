# R-717 — a quantitative soft cyclic gap for an exposed matrix block

## 0. Verdict

There is a uniform cyclic obstruction once the response has already been
upgraded from one scalar coefficient to a complete finite-dimensional
orthogonal matrix block on every licensed line.

Let `rho:G->O(d)` be any orthogonal representation of a finite group, let
`r>=3`, and put `s=r-1`.  On an `r by r` array
`(g_(a,i))_(0<=a,i<=s)`, use target index zero and the same increasing
product order on both axes.  For every row and column define the normalized
full-block score

```text
S^row_a=(1/d) E Tr[rho(g_(a,0))^T
                    product_(i=1)^s rho(g_(a,i))],

S^col_i=(1/d) E Tr[rho(g_(0,i))^T
                    product_(a=1)^s rho(g_(a,i))],                 (0.1)

epsilon^row_a=1-S^row_a,       epsilon^col_i=1-S^col_i.
```

For an iid Haar interior, let `R` and `C` be respectively its row-major and
column-major representation products and put

```text
Delta_F(rho,s)=E_iid ||R-C||_F^2.                       (0.2)
```

If the actual interior is within total variation `delta` of iid Haar, put
`L=max(0,Delta_F(rho,s)-4d delta)`.  Then

```text
sum_(all 2r lines) sqrt(epsilon_l)
 >=sqrt(L/(2d)),                                        (0.3)

sum_l epsilon_l
 >=L/(4dr),                                             (0.4)

max_l epsilon_l
 >=L/(8dr^2).                                           (0.5)
```

Moreover, `Delta_F(rho,s)>0` exactly when the finite image `rho(G)` is
nonabelian.  Thus (0.3)--(0.5) already give a strict endpoint for every
noncommutative orthogonal block, without an irreducibility or real-type
assumption.

If in addition the block is absolutely irreducible over `R`, equivalently
`End_G(R^d)=R I`, then for every normalized coefficient

```text
Q_pq(g)=sqrt(d)rho(g)_pq,
D_(d,s):=E_iid|Q_pq(R)-Q_pq(C)|^2
         =2-2d^(-s(s-1)),                             (0.6)

Delta_F(rho,s)=d D_(d,s)
              =2d(1-d^(-s(s-1))).                    (0.7)
```

For the `D8` block of R-715, `d=2`.  At `r=3`, the one-coefficient gap is
`3/2` and the full Frobenius gap is `3`, so with an iid interior some line
has score defect at least `1/48`.  For every fixed `r>=3` the lower bound
is positive; the Frobenius gap tends to `4` as `r` grows.

This closes the **terminal soft square inequality for an already exposed
full block**.  It does not expose that block from the raw crossed response.
One scalar normalized coefficient may have correlation exactly one while
the full-block score is zero, even in a translated proper-product group
graph.  Therefore R-710's single moving scalar response cannot be inserted
into (0.4) without a new scalar-to-block or rank-one dichotomy.

---

## 1. General noncommutative gap and the exact real-type formula

Let the interior matrices be

```text
M_(a,i)=rho(g_(a,i)),       1<=a,i<=s,                (1.1)
```

with the `g_(a,i)` iid Haar.  Define

```text
R=product_(a=1)^s product_(i=1)^s M_(a,i),
C=product_(i=1)^s product_(a=1)^s M_(a,i).            (1.2)
```

If `rho(G)` is abelian, the two products in (1.2) agree pointwise, so
`Delta_F(rho,s)=0`.  Conversely, if the image is nonabelian, choose
`x,y in G` with `rho(x)rho(y)!=rho(y)rho(x)`.  The iid interior event on
which every entry is the identity except the crossing cells `(1,2)=x`
and `(2,1)=y` has positive probability.  On that event `R!=C`, so
`Delta_F(rho,s)>0`.  This proves the general strictness assertion without
Schur orthogonality.

For the remainder of this section assume `End_G(R^d)=R I` and define the
normalized coefficients in (0.6).

Both `R` and `C` are Haar-distributed representation matrices, so Schur
orthogonality gives

```text
E Q_pq(R)^2=E Q_pq(C)^2=1.                            (1.3)
```

The mixed moment can be counted exactly.

### Lemma 1.1

For every `p,q` and every `s>=2`,

```text
E Q_pq(R) Q_pq(C)=d^(-s(s-1)).                       (1.4)
```

### Proof

There are `N=s^2` independent matrices.  Expand the `(p,q)` entry of each
ordered product and call the consecutive matrix indices in the row-major
word

```text
u_0=p,u_1,...,u_(N-1),u_N=q,
```

and those in the column-major word

```text
v_0=p,v_1,...,v_(N-1),v_N=q.                         (1.5)
```

The cell `(a,i)`, now indexed from zero, occupies row-major position
`as+i` and column-major position `is+a`.  Real Schur orthogonality is

```text
E rho(g)_(jk) rho(g)_(lm)=d^(-1) delta_(jl)delta_(km).
                                                                    (1.6)
```

Integrating the matrix at `(a,i)` therefore identifies

```text
u_(as+i)=v_(is+a),       u_(as+i+1)=v_(is+a+1),       (1.7)
```

and contributes `d^(-1)`.  Eliminating the `u` indices, the internal
`v` indices split into exactly `s-1` classes:

```text
{j,j+(s-1),j+2(s-1),...} intersect {1,...,N-1},
                                      j=1,...,s-1.   (1.8)
```

The two boundary indices `v_0=p` and `v_N=q` remain separate.  Thus the
sum over internal indices contributes `d^(s-1)`, while the `N` Haar
integrals contribute `d^(-N)`.  Finally the two normalized coefficients
contribute the factor `d`.  Hence

```text
d * d^(s-1) * d^(-s^2)=d^(-s(s-1)),                 (1.9)
```

which proves (1.4).  QED.

Combining (1.3) and (1.4) gives the coefficient formula in (0.6).  Summing
the `d^2` coefficient discrepancies and using
`sum_(p,q)|Q_pq(R)-Q_pq(C)|^2=d||R-C||_F^2` gives (0.7).  In particular,
the `3/2` value in
R-713/R-715 is the first member of an all-arity formula, not an isolated
four-cell count.

The calculation uses the second Schur relation for one absolutely
irreducible real block, also called a real-type block.  It does not assume
that `rho` is faithful.  For `G=D8 x C2`, the central `C2` lies in the
kernel and changes none of the values.  The standard D8 block is of real
type: a matrix commuting with the quarter rotation has form `aI+bJ`, and
commuting also with a reflection forces `b=0`.

The real-type hypothesis is mandatory.  The two-dimensional rotation
representation of `C3` is irreducible over `R` but has complex
commutant.  There

```text
E rho(g)_11 rho(g)_22=E cos(g)^2=1/2,               (1.10)
```

whereas the right side of (1.6) would be zero.  Since `C3` is abelian,
the row-major and column-major products agree pointwise and their true
discrepancy is zero.  Thus neither real irreducibility alone nor a
complex/quaternionic-type block is licensed by Lemma 1.1.

---

## 2. Full-block score is exactly Frobenius calibration

For two orthogonal `d by d` matrices `A,B`,

```text
||A-B||_F^2=2d-2 Tr(A^T B).                          (2.1)
```

Consequently every defect in (0.1) has the exact form

```text
E ||rho(target)-product rho(remotes)||_F^2
       =2d epsilon_l.                                (2.2)
```

No marginal assumption is needed for (2.2); orthogonality alone makes
`epsilon_l>=0`.  Proper Haar role marginals are relevant earlier, when a
physical response is to be identified with these scores.

For later comparison with scalar responses, if every role and every
remote product is Haar, then

```text
S_l=d^(-2) sum_(p,q) E[Q_pq(target)Q_pq(product)],   (2.3)
```

and every scalar correlation in the sum is at most one.  Thus simultaneous
near-unit calibration of all `d^2` coefficients implies a near-unit block
score.  A single coefficient does not.

---

## 3. The two licensed square expansions

For the actual array write

```text
M_(a,i)=rho(g_(a,i)),
A_a=product_(i=1)^s M_(a,i),       1<=a<=s,
B_i=product_(a=1)^s M_(a,i),       1<=i<=s,          (3.1)

R=product_(a=1)^s A_a,
C=product_(i=1)^s B_i.                              (3.2)
```

Multiplication by orthogonal matrices preserves Frobenius norm.  The
telescoping inequality therefore gives pointwise

```text
||M_(0,0)-R||_F
 <=||M_(0,0)-product_(a=1)^s M_(a,0)||_F
   +sum_(a=1)^s ||M_(a,0)-A_a||_F,                  (3.3)

||M_(0,0)-C||_F
 <=||M_(0,0)-product_(i=1)^s M_(0,i)||_F
   +sum_(i=1)^s ||M_(0,i)-B_i||_F.                  (3.4)
```

Taking `L2` norms and using Minkowski and (2.2) yields the stronger
full-block estimate

```text
||R-C||_(L2(F))
 <=sqrt(2d) sum_(all 2r lines) sqrt(epsilon_l).      (3.5)
```

This is the precise place where a complete block is needed.  Replacing an
inner factor inside the outer product requires Frobenius control of that
whole matrix.  Agreement of one entry is not stable under the subsequent
matrix multiplications.

If the interior law `nu` satisfies

```text
d_TV(nu,Haar(G)^(s^2))<=delta                       (3.6)
```

with `d_TV=sup_A |nu(A)-Haar(A)|`, then

```text
0<=||R-C||_F^2<=4d.                                  (3.7)
```

Equations (0.2), (3.6), and (3.7) imply

```text
||R-C||_(L2(F))^2
 >=max(0,Delta_F(rho,s)-4d delta)=L.                (3.8)
```

Combining (3.5) and (3.8) proves (0.3).  Cauchy--Schwarz over the `2r`
lines proves (0.4), and averaging once more proves (0.5).

The argument uses one common synchronized array.  It never replaces a
same-source line completion by an independent conditional sample.  It is
therefore compatible with the R-099/R-500 provenance firewall once the
displayed array and its line scores have actually been obtained.

---

## 4. The D8 constants

For the R-715 representation `d=2`, the coefficient and Frobenius gaps are

```text
D_(2,r-1)=2-2^(1-(r-1)(r-2)).                       (4.1)

Delta_F(rho,r-1)=2D_(2,r-1)
                =4[1-2^(-(r-1)(r-2))].              (4.2)
```

At `r=3`,

```text
D_(2,2)=3/2,
Delta_F(rho,2)=3,
sum_l sqrt(epsilon_l)>=sqrt(3)/2,
sum_l epsilon_l>=1/8,
max_l epsilon_l>=1/48.                               (4.3)
```

For a general fixed `r>=3` and exact iid interior,

```text
max_l epsilon_l
 >=[1-2^(-(r-1)(r-2))]/(4r^2).                      (4.4)
```

The constant need not be uniform in `r` for the amplified-arity argument:
R-714 only needs a positive contradiction at each fixed marked even
arity.  Nevertheless the bracketed numerator in (4.4) increases to one.

---

## 5. Exact scalar blindness

Fix a coefficient row `p`.  In the signed-permutation realization of
`D8`, choose the nonidentity diagonal matrix `D_p` which fixes row `p` and
changes the sign of the other row.  If `P` is Haar in `D8`, put

```text
M_target=D_p P.                                      (5.1)
```

Then for both columns `q`,

```text
Q_pq(M_target)=Q_pq(P) pointwise,                    (5.2)
```

so the selected scalar correlation is exactly one.  Yet

```text
(1/2)Tr(M_target^T P)
 =(1/2)Tr(P^T D_p P)
 =(1/2)Tr(D_p)=0.                                    (5.3)
```

This is not merely a two-variable marginal trick.  The translated group
graph

```text
g_0=d_p g_1...g_s                                    (5.4)
```

has Haar-product marginal on every proper role family, by the same unique
completion count as an ordinary group graph.  Hence properness, exact
scalar calibration, and hard local graph structure still do not imply
full-block calibration.

The scalar-blind graph (5.4) is not claimed to satisfy the complete cyclic
same-operation square.  Simultaneous rerootings and oldest-face recycling
may rule it out.  Proving that they either do so or expose a rank-one line
is exactly the live R-716 bridge.

---

## 6. Scope and remaining theorem

R-717 proves the implication for every orthogonal block with nonabelian
image; the closed all-arity constant (0.7) additionally uses real type:

```text
one physically licensed common square
+ iid (or TV-near-iid) interior
+ near-unit full orthogonal-block score on every line
=> a fixed quantitative contradiction for a noncommutative block.    (6.1)
```

It does not prove any of the following arrows:

```text
nonzero complete-injective aggregate -> one nondecaying physical cut;
one moving scalar response -> near-unit response;
one scalar coefficient -> all entries of a matrix block;
local internal address faces -> the cyclic oldest-role square;
abstract line resampling -> a synchronized one-T common-source array. (6.2)
```

Thus the surviving dichotomy remains sharply stated:

```text
physical response
  -> near rank-one/group-like quadratic line
     or a near-isometric finite matrix-coalgebra block.               (6.3)
```

R-708/R-709 close the first branch after genuine calibration.  R-717
closes the second branch after full-block calibration.  Establishing
(6.3), with the origin and fair-cube typing retained, is still open.

**Status.** Conditional soft cyclic endpoint proved.  Scalar-to-block,
origin-to-response, and the original multiple-mixing implication remain
open.
