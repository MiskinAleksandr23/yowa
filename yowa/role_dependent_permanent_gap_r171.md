# R-171: the role-dependent permanent gap and asymmetric collision regrouping

## 0. Result

R-161/R-169 treat the homogeneous Laurent amplification in which the same
normalized coefficient vector is applied in every cumulant role.  This
note allows a different real unit vector in each role and at every scale.

For an `r by r` real matrix `D=(d_(j,i))` with every row of Euclidean norm
one, put

```text
A(D)=sum_(i=0)^(r-1) product_(j=0)^(r-1)d_(j,i),
P(D)=per(|D|)
    =sum_(sigma in S_r)product_j|d_(j,sigma(j))|.       (0.1)
```

There is a finite constant `C_r^asym`, depending only on `r>=3`, such that

```text
P(D)<=C_r^asym(1-|A(D)|).                              (0.2)
```

At a transfer scale, `A(D)` is exactly the total coefficient of constant
maps, while `P(D)` bounds the absolute total coefficient of permutation
maps.  Combining (0.2) with R-169's innermost-slab contraction gives a
uniform depth bound for every role-dependent normalized Laurent
amplification.  Thus asymmetry among the roles does not reopen the
cumulant-growth mechanism.

---

## 1. Equality in the diagonal multilinear form

### Lemma 1.1

For row-unit `D`,

```text
|A(D)|<=1.                                             (1.1)
```

Equality holds exactly when, for some column `k`, every row is supported
on `k`; that is,

```text
d_j=s_j e_k,        s_j in {-1,1}.                     (1.2)
```

#### Proof

Hölder followed by monotonicity of finite-dimensional norms gives

```text
|A(D)|
 <=sum_i product_j|d_(j,i)|
 <=product_j(sum_i|d_(j,i)|^r)^(1/r)
 <=product_j||d_j||_2=1.                              (1.3)
```

Since `r>2`, equality in `||x||_r<=||x||_2` for a unit vector occurs only
when `x` is supported on one coordinate.  Equality in Hölder forces the
absolute support coordinate to be common to all rows, and equality in the
first triangle inequality imposes only the overall sign.  This is (1.2).
Conversely (1.2) plainly gives `|A|=1`.  QED.

At every equality matrix, `P(D)=0`, because no permutation can assign the
same column `k` to all `r` rows.

---

## 2. A quantitative local gap

Fix one equality matrix (1.2).  In a sufficiently small neighborhood its
row signs in column `k` are fixed, and every row has the unique form

```text
d_j=s_j sqrt(1-||y_j||_2^2)e_k+y_j,
y_j perpendicular e_k.                                (2.1)
```

Put

```text
delta^2=sum_j||y_j||_2^2.                              (2.2)
```

### Lemma 2.1

There are constants `epsilon_r,c_r,C_r>0`, uniform over the finitely many
equality matrices, such that, whenever `delta<=epsilon_r`,

```text
1-|A(D)|>=c_r delta^2,
P(D)<=C_r delta^2.                                    (2.3)
```

#### Proof

Let `S=product_j s_j`.  Separating column `k` in (0.1) gives

```text
A(D)=S product_j sqrt(1-||y_j||_2^2)
     +sum_(i!=k)product_j y_(j,i).                    (2.4)
```

Uniformly as `delta->0`,

```text
product_j sqrt(1-||y_j||_2^2)
 =1-(1/2)delta^2+O_r(delta^4),                         (2.5)
```

and, by the arithmetic--geometric mean inequality,

```text
sum_(i!=k)product_j|y_(j,i)|=O_r(delta^r).             (2.6)
```

Because `r>=3`, the error in (2.6) is `o(delta^2)`.  Equations
(2.4)--(2.6) give the first half of (2.3) after decreasing `epsilon_r`.

Every monomial in `P(D)` uses column `k` in exactly one row, say `t`.
All its other `r-1` factors are coordinates of `y_j`, `j!=t`.  Hence

```text
P(D)
 <=sum_(t=0)^(r-1)(r-1)! product_(j!=t)||y_j||_2.      (2.7)
```

The products on the right have degree `r-1>=2`.  For `delta<=1`, AM--GM
therefore bounds each by a constant depending only on `r` times
`delta^2`.  This proves the second half.  QED.

---

## 3. Global permanent gap

### Theorem 3.1

Inequality (0.2) holds.

#### Proof

The product of the `r` row spheres is compact.  By Lemma 1.1 the zero set
of `1-|A|` is the finite collection (1.2).  Lemma 2.1 bounds the quotient

```text
P(D)/(1-|A(D)|)                                       (3.1)
```

on a neighborhood of this zero set.  On the compact complement, the
denominator has a strictly positive minimum and the numerator is
continuous.  The quotient is therefore bounded globally.  Its supremum is
a valid `C_r^asym`.  QED.

The proof is qualitative but completely uniform: `C_r^asym` depends only
on the fixed finite order, not on any sets, times, coefficient choices, or
grid depth.

---

## 4. Role-dependent transfer

At scale `q` and role `j`, choose a real coefficient vector

```text
d_j^(q)=(d_(j,0)^(q),...,d_(j,r-1)^(q)),
sum_i(d_(j,i)^(q))^2=1.                               (4.1)
```

Apply the corresponding Laurent row to the `j`th copy of the homogeneous
sign `f`.  Let

```text
a_q=|A(D_q)|,       p_q=P(D_q).                       (4.2)
```

Expand the ordered depth-`d` cumulant into equality-pattern words and
classify a word by its rightmost nonconstant letter, exactly as in R-169.

* All-constant words contribute
  `(product_q A(D_q))K`.
* A rightmost intermediate map vanishes by the innermost proper-slab law.
* If the rightmost nonconstant position is `q`, every later constant scale
  contributes `A(D_ell)`.  The permutation at `q` has absolute total
  weight at most `p_q`.

It remains to bound the unrestricted earlier prefix.  For each role `j`,
that prefix is one linear statistic

```text
F_(q,j)=sum_(u in [r]^(q-1))
          [product_(ell<q)d_(j,u_ell)^(ell)]e_u.       (4.3)
```

The cell orthogonality of R-169 gives

```text
E F_(q,j)=0,       ||F_(q,j)||_2=1.                   (4.4)
```

For a fixed permutation `sigma`, slab `i` carries
`F_(q,sigma^(-1)(i))`.  Choose any one slab as target and condition its
assigned function against the tensor product of the functions assigned to
the other `r-1` slabs.  Those remote slabs have product law, so their tensor
has `L2` norm equal to the product of the individual norms, namely one.
The conditional-expectation contraction and (4.4) therefore bound this
sector by one.  No invariance under permutations of the slab law is used.
Consequently the whole class with
rightmost nonconstant position `q` has magnitude at most

```text
p_q product_(ell>q)a_ell.                             (4.5)
```

Using Theorem 3.1 and telescoping,

```text
|K_d|
 <=|K|product_q a_q
   +sum_q p_q product_(ell>q)a_ell
 <=|K|product_q a_q
   +C_r^asym sum_q(1-a_q)product_(ell>q)a_ell
 = |K|product_q a_q+C_r^asym(1-product_q a_q)
 <=max(|K|,C_r^asym).                                 (4.6)
```

This is uniform over all role-dependent filters and all depths.  It uses
only ordered limits, face identities, the innermost proper-slab product
law, and the axis-cell orthogonality already audited in R-169.  It does not
exchange the outer dynamic and inner static scales and does not assert
that different permutation sectors are equal.

R-172 subsequently supplies the dynamic arbitrary-face identity.  In the
present role-dependent expansion it kills every word with two or more
nonconstant letters.  If

```text
B(D)=per(D)=sum_(sigma in S_r)product_j d_(j,sigma(j)), (4.7)
```

the inequality above sharpens to the exact formula

```text
K_d=(product_q A(D_q))K
    +Phi sum_q B(D_q)product_(ell!=q)A(D_ell).         (4.8)
```

The absolute permanent bound (0.2) still gives (4.6).  Thus R-171 remains
the coefficient estimate needed for arbitrary role filters, while R-172
removes the previously merely bounded asymmetric collision sectors.
