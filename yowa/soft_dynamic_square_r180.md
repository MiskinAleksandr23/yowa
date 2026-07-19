# R-180: a positive soft square satisfying every first-level face channel

## 0. Scope

R-172 proves, from the same-source graph recursion, that at every outer
face the complete response of a one-cell observable remains in the tensor
power of that face.  R-176 shows that one isolated response channel can
have a nonzero diagonal coefficient.  The next natural local test is
whether all face reductions, for every choice of target role, are already
inconsistent in the first `3 by 3` square.

They are not.  This note gives an explicit full-support law for every
`0<|rho|<1/3` which simultaneously has:

* noisy-parity law `P_rho` on every row and every column;
* product law on every proper family of complete columns;
* the exact conditional response
  `E[X_(a,j)|all other columns]=rho product_(k!=j)X_(a,k)`
  for every row `a` and target column `j`;
* consequently, both R-151 face-channel identities on the whole
  one-dimensional centered base space, at every face and target role;
* the exact R-172 axis-only cell tensor.

Thus positivity plus all first-level arbitrary-face identities does not
force the soft coefficient to vanish.  A contradiction, if available,
must use the action of the next channel on a genuinely non-cell component
of `L^2(P_rho)`, or compatibility through unboundedly many outer levels.

---

## 1. The density

Let `(x_(a,j))_(0<=a,j<=2)` be the coordinates of `{+-1}^(3 times 3)`.
Define row and column parities

```text
R_a=product_(j=0)^2 x_(a,j),
C_j=product_(a=0)^2 x_(a,j).                          (1.1)
```

They obey the pointwise identity

```text
R_0R_1R_2=C_0C_1C_2.                                  (1.2)
```

For `|rho|<=1/3`, put

```text
Q(C)=1+rho(C_0+C_1+C_2)
       +rho^2(C_0C_1+C_0C_2+C_1C_2),                 (1.3)
L(R)=1+rho(R_0+R_1+R_2),                              (1.4)
D_rho(x)=Q(C)L(R),                                    (1.5)
nu_rho(x)=2^(-9)D_rho(x).                             (1.6)
```

### Lemma 1.1 (positivity and normalization)

`nu_rho` is a probability measure.  It has full support when
`|rho|<1/3`.

#### Proof

Clearly `L(R)>=1-3|rho|`.  Write `t=|rho|`.  As the three signs `C_j`
vary, the four possible values of `Q`, up to reversing all signs when
`rho<0`, are

```text
1+3t+3t^2,
1+t-t^2,
1-t-t^2,
1-3t+3t^2.                                            (1.7)
```

They are positive for `0<=t<=1/3`.  Hence `D_rho>=0`, strictly when
`t<1/3`.

Every nonconstant term in the Walsh expansion (1.5) is a nonempty
character.  Indeed the terms are `C_J`, `1<=|J|<=2`, and `R_aC_J`,
`0<=|J|<=2`; none has empty support.  Their uniform means vanish, so
`2^(-9)sum_xD_rho(x)=1`.  QED.

---

## 2. Complete column privacy and all line laws

Let

```text
P_rho(y_0,y_1,y_2)=2^(-3)(1+rho y_0y_1y_2).           (2.1)
```

### Lemma 2.1 (proper complete-column product)

The marginal of any two columns under `nu_rho` is
`P_rho tensor P_rho`.  In particular every column has law `P_rho`.

#### Proof

Integrate out a column `j`.  From `Q`, precisely the characters `C_J`
with `j notin J` survive, giving the product of the factors
`1+rho C_k` over the retained columns.  Every term `R_aC_J` contains
either one or two cells in the omitted column, according as
`j notin J` or `j in J`; none survives.  Therefore the two-column density
relative to uniform measure is exactly

```text
(1+rho C_k)(1+rho C_l).                               (2.2)
```

This is the claimed product law.  QED.

### Lemma 2.2 (row laws and the axis-only cell tensor)

Every row has law `P_rho`.  Moreover, for arbitrary row labels
`a_0,a_1,a_2`,

```text
E_nu product_(j=0)^2 X_(a_j,j)
 =rho 1_(a_0=a_1=a_2).                                (2.3)
```

#### Proof

Every one- and two-cell row marginal is fair product by Lemma 2.1.
In the Walsh expansion of `D_rho`, a character selecting exactly one cell
from every column appears only as `R_a`, with coefficient `rho`, and only
when all three selected row labels equal `a`.  This proves (2.3), whose
diagonal case is precisely the remaining row moment.  Fourier inversion
on three fair signs gives the row law (2.1).  QED.

---

## 3. Exact arbitrary-face conditional expectation

### Theorem 3.1 (all first-level face channels)

For every target column `j` and row `a`,

```text
E_nu[X_(a,j) | (X_(*,k))_(k!=j)]
 =rho product_(k!=j)X_(a,k).                          (3.1)
```

#### Proof

It is enough to integrate the Walsh density over the target column after
multiplying by `x_(a,j)`.  No term `C_J` has exactly the singleton
`{(a,j)}` as its target-column support.  A term `R_bC_J` has target-column
support:

* the singleton `{(b,j)}` if `j notin J`;
* its two-point complement if `j in J`.

Thus precisely the terms `R_aC_J` with `J` contained in the two remote
columns survive.  Their sum is

```text
rho product_(k!=j)x_(a,k) product_(k!=j)(1+rho C_k).  (3.2)
```

By Lemma 2.1 the remote-column marginal density is
`product_(k!=j)(1+rho C_k)`.  Dividing (3.2) by this strictly positive
density proves (3.1) for `|rho|<1/3`; the endpoint follows on the support
by the same integral identity.  QED.

Let `H_0=L^2_0({+-1},uniform)=span{e}`, `e(x)=x`, and let

```text
C_0e=rho e tensor e                                   (3.3)
```

be the cochannel of `P_rho`.  Distinguish any target column in `nu_rho`,
write its cochannel as `C_1`, and let
`J_a:H_0->L^2_0(P_rho)` be the row-`a` cell embedding.  Equation (3.1) is
exactly

```text
C_1J_a=(J_a tensor J_a)C_0                            (3.4)
```

for every `a` and every choice of target column.  Since `H_0` is
one-dimensional, this is the full cochannel identity, not merely one
matrix coefficient.

The reverse R-151 identity also holds:

```text
A_1(J_a tensor J_a)=J_aA_0,       A_i=C_i^*.          (3.5)
```

Indeed, for arbitrary `F` of the target column and remote columns `k,l`,
apply (3.1) with `k` as target:

```text
E[F(X_(*,j))X_(a,k)X_(a,l)]
 =rho E[F(X_(*,j))X_(a,j)].                           (3.6)
```

This is (3.5) tested against `F`.

---

## 4. The first genuinely non-cell channel

The model also makes the next frontier explicit.  The parity `C_j` of a
complete column is not in any one-cell face subspace.  Directly from the
same Walsh expansion,

```text
E[C_0|X_(*,1),X_(*,2)]
 ={rho+rho^2(C_1+C_2)
   \over 1+rho(C_1+C_2)+rho^2C_1C_2}.                 (4.1)
```

The three column parities have individual means `rho`, pair moments
`rho^2`, and top moment zero.  Hence, for the normalized centered parity

```text
h(C)=(C-rho)/sqrt(1-rho^2),                           (4.2)
```

their pure top coefficient is

```text
E product_(j=0)^2 h(C_j)
 =-rho^3/(1-rho^2)^(3/2).                             (4.3)
```

Thus the non-cell synergy channel is present and computable; it is not a
second copy of the cell coefficient `rho`.  Formula (4.3) explains why a
valid next-level argument must track the actual action of `C_1` on this
synergy sector rather than treating all face copies as a direct sum.

---

## 5. Proven boundary

The construction proves a local compatibility result only.  It is not
claimed to extend to the entire ordered graph-origin hierarchy.  Its exact
consequences are:

1. no contradiction exists at the `3 by 3` level from positivity,
   proper complete-column product, all row/column noisy-parity laws, and
   every first-level arbitrary-face channel and adjoint identity;
2. the first untested constraint acts on the non-cell part of
   `L^2(P_rho)`, beginning with (4.1)--(4.3), at the next outer level;
3. any proposed proof that uses only the identities through (3.5) is
   falsified by the explicit full-support density (1.5).

No exchange of limits, graph-origin assertion, or computational
positivity check is used in this proof.
