# R-723: all-anchor soft syndrome grids

## 0. Verdict

Every finite all-anchor scalar catalogue in the question is exactly
positive-feasible.  In fact the construction works at every fixed line
length `n>=3` and every signed softness

```text
-1<=rho<=1.                                           (0.1)
```

There is a positive law on an `n by n` sign grid `(X_ij)` with the following
properties.

1. The open `(n-1) by (n-1)` corner is iid fair.
2. Every row and column has the exact pure-top law

   ```text
   P((X_line)=x)=2^(-n)[1+rho product_k x_k].         (0.2)
   ```

   Hence every proper line marginal, in particular every pair marginal, is
   fair product.
3. If

   ```text
   r_i=product_j X_ij,          c_j=product_i X_ij,  (0.3)
   ```

   then

   ```text
   product_i r_i=product_j c_j                         (0.4)
   ```

   pointwise and

   ```text
   E r_i=E c_j=rho,
   E(r_i c_j)=rho^2                 for every i,j.    (0.5)
   ```
4. More strongly, delete the anchor cell `(i,j)` from its row and column.
   The resulting `2(n-1)`-cell cross has the exact pure-top law

   ```text
   P((X_cross)=y)
    =2^(-2(n-1))[1+rho^2 product_k y_k].              (0.6)
   ```

At `n=3`, (0.5) gives all nine proposed R-510 deleted-square scalar moments
inside one R-099-shaped grid.  Thus even the complete nine-anchor moment
catalogue is compatible with the parity identity for every
`0<|rho|<1`; the endpoints `rho=0,+-1` are compatible as well.

This is a finite static positive law.  It does not assert that the grid is
an off-diagonal cluster of powers of one mixing transformation.  Nor does
equality of the deleted-cross marginals with (0.6) identify the full
conditional kernels, independently moving limits, or same-source
chronology of an R-510 lift.  Consequently the construction is a finite
scalar-catalogue stress, not a one-`T` counterexample.

---

## 1. The signed syndrome law

Put

```text
t=|rho|,
s=1 if rho>=0, and s=-1 if rho<0.                    (1.1)
```

The convention `s=1` at `rho=0` is harmless and keeps the endpoint formula
single-valued.  Let

```text
H_(n,s)={u in {+-1}^n: product_i u_i=s^n}.           (1.2)
```

Define a probability law on syndrome vectors by

```text
nu_(n,rho)
 =t delta_((s,...,s))+(1-t) Unif(H_(n,s)).           (1.3)
```

Both coefficients in (1.3) are nonnegative for (0.1), and `H_(n,s)` has
`2^(n-1)` elements.  The uniform parity-class law has every proper marginal
fair product.  Therefore, for `U~nu_(n,rho)`,

```text
E U_i=t s=rho,
product_i U_i=s^n                         a.s.       (1.4)
```

For `n=3`, (1.3) has the fully explicit four-atom form

```text
P(U=(s,s,s))=(1+3t)/4,

P(U=the result of flipping any prescribed two coordinates of (s,s,s))
 =(1-t)/4.                                           (1.5)
```

The four probabilities in (1.5) are nonnegative and sum to one.  At
`rho=0` they are all `1/4`; at `rho=1` the law is the point mass `+++`; at
`rho=-1` it is the point mass `---`.

Take two independent vectors

```text
R=(r_0,...,r_(n-1)),       C=(c_0,...,c_(n-1))
 iid with law nu_(n,rho).                             (1.6)
```

Then (1.4) immediately gives

```text
product_i r_i=s^n=product_j c_j,
E r_i=E c_j=rho,
E(r_i c_j)=E r_i E c_j=rho^2                       (1.7)
```

simultaneously for all `n^2` anchors.  This already proves positive
feasibility at the syndrome level.

---

## 2. The explicit cell lift

Independently of `(R,C)`, sample fair signs

```text
A_ij,                 0<=i,j<=n-2,                  (2.1)
```

iid.  Define the grid by

```text
X_ij=A_ij,                                      i,j<n-1,

X_(i,n-1)=r_i product_(j<n-1) A_ij,             i<n-1,

X_(n-1,j)=c_j product_(i<n-1) A_ij,             j<n-1,

X_(n-1,n-1)
 =r_(n-1) product_(j<n-1)X_(n-1,j)
 =r_(n-1)[product_(j<n-1)c_j]
    [product_(i,j<n-1)A_ij].                         (2.2)
```

The first line of (2.2) proves the iid open-corner assertion literally.
The first `n-1` row products are `r_i`, the first `n-1` column products are
`c_j`, and the last row product is `r_(n-1)` by definition.  The last
column product is

```text
[product_(i<n-1)r_i]
[product_(i,j<n-1)A_ij]
X_(n-1,n-1)

 =[product_i r_i][product_(j<n-1)c_j]
 =c_(n-1),                                            (2.3)
```

where every open sign squares away and (1.7) is used in the last equality.
Thus the syndromes recovered from the actual cell grid are exactly the
sampled vectors `(R,C)`.

For the requested `3 by 3` case, writing the open corner as

```text
A=X_00, B=X_01, C_0=X_10, D=X_11,                   (2.4)
```

the formulas are

```text
X_02=r_0 AB,             X_12=r_1 C_0D,
X_20=c_0 AC_0,           X_21=c_1 BD,

X_22=r_2 c_0c_1 ABC_0D.                              (2.5)
```

Equations (2.4)--(2.5) remove any ambiguity about the row/column indexing.

---

## 3. Every full line has the pure-top law

Condition on `(R,C)`.  On each of the first `n-1` rows, the first `n-1`
cells are iid fair and the last cell is their product times the prescribed
row syndrome.  The same statement holds for the first `n-1` columns.

On the last row, the first `n-1` cells are

```text
c_j product_(i<n-1)A_ij,              j<n-1.        (3.1)
```

The column blocks in (3.1) are disjoint, so these signs are iid fair even
after conditioning on `(R,C)`.  The corner is their product times
`r_(n-1)`.  Similarly, the first `n-1` cells of the last column use the
disjoint row blocks

```text
r_i product_(j<n-1)A_ij,              i<n-1,        (3.2)
```

and the corner completes them with syndrome `c_(n-1)`.

Consequently, for any line syndrome `S` and any sign vector `x`,

```text
P(X_line=x)
 =2^(-(n-1)) P(S=product_k x_k)
 =2^(-n)[1+rho product_k x_k],                       (3.3)
```

because every syndrome coordinate has mean `rho`.  This proves (0.2), not
merely its top moment.  Walsh inversion in (3.3) shows that every nonempty
proper line moment is zero.  Hence all proper line marginals are fair
product for every softness, including the hard endpoints.

---

## 4. The deleted cross is one binary circuit

The pure-top assertion (0.6) has an exact linear-algebra proof.  Ignore the
syndrome multipliers in (2.2) and record only which open signs occur in a
cell.  In `F_2^(n-1)`, put

```text
v_i=e_i                    for i<n-1,
v_(n-1)=e_0+...+e_(n-2).                              (4.1)
```

The open-cell mask of `X_ij` is

```text
v_i tensor v_j.                                      (4.2)
```

The `n` vectors in (4.1) form a circuit: their sum is zero and any `n-1`
of them are a basis.

Fix an anchor `(a,b)`.  Its deleted cross has the `2(n-1)` masks

```text
{v_a tensor v_j:j!=b}
 union
{v_i tensor v_b:i!=a}.                              (4.3)
```

Their full sum is zero.  It is their only nonempty dependence.  Indeed, a
dependence in (4.3) has the form

```text
v_a tensor x = y tensor v_b,                         (4.4)
```

where `x` is in the basis generated by `{v_j:j!=b}` and `y` is in the basis
generated by `{v_i:i!=a}`.  Either both sides vanish, giving the empty
selection, or equality of nonzero rank-one tensors over `F_2` forces

```text
x=v_b,                 y=v_a.                        (4.5)
```

In the two displayed bases, the unique expansions in (4.5) use every
available vector, because the full sums in (4.1) vanish.  Hence the only
nonempty dependence is the whole cross.

Average now over the iid fair open corner.  Every nonempty proper product
of cross cells contains a nonzero open mask and has expectation zero.  The
full product cancels the anchor twice and equals

```text
[product_(k!=b)X_(a,k)]
[product_(l!=a)X_(l,b)]
 =r_a c_b.                                           (4.6)
```

By (1.7), its expectation is `rho^2`.  These are all Walsh coefficients of
the cross marginal, so inversion gives exactly (0.6).  In particular, every
proper deleted-cross marginal is also fair product.

The same mask argument shows that any two distinct cells of the whole grid
are fair independent for `n>=3`: their nonzero rank-one masks in (4.2) are
distinct and hence linearly independent over `F_2`.

---

## 5. The `3 by 3` all-anchor ledger

At `n=3`, every deleted cross has four cells.  For all nine anchors,

```text
E product(X_cross)=E(r_i c_j)=rho^2,                 (5.1)
```

and all its other nonconstant Walsh coefficients vanish.  Thus the
construction simultaneously satisfies:

```text
six full three-cell line laws with top coefficient rho;
nine full four-cell deleted-cross laws with top coefficient rho^2;
one iid fair 2 by 2 open corner;
the pointwise row/column parity identity.             (5.2)
```

There is therefore no scalar positivity gap obtained by merely growing the
finite anchor catalogue from one moment to several or all nine moments.

---

## 6. Scope and origin firewall

The conclusion is exact but finite and static.  It proves compatibility of
the displayed cell and syndrome laws.  It does not prove that the nine
crosses arise from nine licensed conditional relative products with common
disintegrations.  In the physical R-510 chronology, same-anchor squares and
mixed-anchor moments have different typing; equality of their scalar
marginals does not identify their full kernels.

More specifically, in the `3 by 3` physical catalogue only the three
diagonal row/column intersections are literal same-anchor R-510 squares.
The other six entries are mixed-anchor moments.  Calling all nine entries a
deleted-square moment catalogue is shorthand for their common scalar form,
not a claim that all nine have the same conditional-kernel provenance.

Likewise, nothing in (1.3) or (2.2) represents the cells as powers of one
fixed mixing transformation, preserves an escaping off-diagonal row, or
implements infinitely many moving operations in one source.  A theorem may
still use such origin data, a forced recurrence of one marked row, or an
infinite/moving catalogue.  What this construction excludes is only the
following finite inference:

```text
R-099 parity identity
+ iid open corner
+ all line pure-top laws
+ finitely many, even all, deleted-cross scalar laws
=> contradiction from positivity alone.             (6.1)
```

No such contradiction exists for any `rho in [-1,1]`.

---

## 7. Reproducibility

The companion checker

```text
verify_r723_all_anchor_syndrome_grid.py
```

uses exact rational arithmetic.  It verifies the syndrome probabilities,
all signed endpoints, the explicit `3 by 3` cell formulas, iid open corner,
all six full line laws, every proper line and cross marginal, all nine
deleted-square identities, and the row/column parity equation.  It also
constructs the `F_2` masks for `3<=n<=8`, checks every line circuit and every
anchor-cross circuit, and verifies the all-arity formulas on exact rational
softness probes.
