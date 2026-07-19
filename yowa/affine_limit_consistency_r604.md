# R-604 — Two-parameter affine consistency and the diagonal-return wall

## 0. Scope and verdict

Let `T` be an invertible mixing probability-preserving transformation, and
suppose that `r>=3` is the least order at which mixing might fail. Start with
one separated bad row. This report puts all rows

```text
v_m, v_l, a v_m+b v_l,
```

and the corresponding crossed-role grids, for fixed signed integers `a,b`,
in one simultaneous two-parameter array. It retains the finite graph
identities, the synchronized restriction `m=l`, both ordered limit laws, and
all proper-product marginals.

There are four useful conclusions.

1. After one subsequence, let `lambda_a` be the cluster of the dilated row
   `a v_m`, with `lambda_0` the diagonal joining. If `a,b` are nonzero, then
   either iterated limit of the coordinatewise affine row is product. The
   same-index limit is instead `lambda_(a+b)`, and is the literal diagonal
   joining when `a+b=0`:

   ```text
   independent scales:  mu^r,
   synchronized scales: lambda_(a+b) or the diagonal.                 (0.1)
   ```

   This is an exact affine Fubini/nilpotence law, not just pairwise
   independence.

2. The full ordered `r by r` grid with times

   ```text
   a v_i(m)+b v_j(l)
   ```

   has `lambda_b` on every row, `lambda_a` on every column, product law on
   every proper rectangular core, and product law on every permutation
   transversal. In one orientation every proper family of rows is a product
   family; reversing the iterated limits gives the transposed assertion. A
   response-kernel disintegration gives a coupled stochastic interchange
   equation over an iid `(r-1) by (r-1)` interior.

3. The construction inducts for arbitrary `r` and arbitrary finite depth.
   An ordered `k`-scale affine grid has the appropriate `lambda_a` on every
   axis line and product law on every box which omits at least one role on
   every axis. Every coordinatewise affine diagonal involving at least two
   independently taken nonzero scales is product. This is an all-arity
   induction in grid depth, not an induction proving `lambda_1=mu^r`.

4. The closed equations do not force product. A single finite `F_2` code on
   shared formal affine addresses simultaneously models the `m/m`, `l/l`,
   `m/l`, and `l/m` grids. It has a nonproduct noisy-parity `lambda_1`, all
   distinct addresses pairwise independent, product independent-scale affine
   diagonals, a bad synchronized sum diagonal, and exact synchronized inverse
   collapse. It even has product proper line families in both ordered
   orientations. Its vertical iid extension is an invariant joining of a
   mixing Bernoulli shift, but it is not a separated graph cluster of that
   shift.

The route does not settle Rokhlin's multiple-mixing problem. It isolates a
one-line closing statement. Stability of

```text
Delta_(2v_m) -> lambda_2
```

under the moving coordinate action `R_(-v_m)` would give

```text
lambda_1
 =lim_m R_(-v_m)Delta_(2v_m)
 =lim_m R_(-v_m)lambda_2
 =mu^r.                                                            (0.2)
```

The algebraic stress violates exactly this diagonal-return stability. No
ordinary weak convergence or lower-order mixing estimate supplies it.

---

## 1. Least-order normalization and all integer dilates

Put `d=r-1`. Normalize the bad row by a common time translation:

```text
v(m)=(v_0(m),...,v_d(m)),
v_0(m)=0,
min_(i!=j)|v_i(m)-v_j(m)| -> infinity.                         (1.1)
```

No ordering and no common sign of the times is assumed. Write

```text
Delta_w=(x |-> (T^(w_i)x)_(i=0)^d)_*mu,
delta=Delta_0,
pi=mu^r.                                                       (1.2)
```

After a countable diagonal extraction, retain for every integer `a`

```text
Delta_(a v(m)) -> lambda_a.                                  (1.3)
```

Here

```text
lambda_0=delta,              lambda_1=lambda!=pi.             (1.4)
```

For `a!=0`, the row `a v(m)` is still separated. Minimality of `r` gives

```text
(lambda_a)_I=mu^I             for every proper I subset [r]. (1.5)
```

The joinings `lambda_a` need not be equal. In particular, reflection of a
general set of times is not a translate and permutation of that set, so
`lambda_(-1)` is not silently identified with `lambda_1`.

For `w in Z^r`, let the coordinate action on diagonal-invariant joinings be

```text
R_w nu=((T^(w_i))_(i=0)^d)_*nu.                              (1.6)
```

Common constants in `w` disappear by diagonal invariance. At every finite
stage,

```text
R_u R_w=R_(u+w)=R_w R_u,       R_w^(-1)=R_(-w).              (1.7)
```

The following annihilation fact will be used repeatedly.

### Lemma 1.1 (proper-product directional annihilation)

Suppose that the marginal of `nu` on coordinates `1,...,d` is `mu^d`. If

```text
min_(i>=1)|c_i(m)-c_0(m)| -> infinity,                       (1.8)
```

then

```text
R_(c(m))nu -> pi.                                            (1.9)
```

#### Proof

Subtract `c_0(m)`. Disintegration over the product remote marginal gives a
contraction

```text
V_nu:L2(mu^d)->L2(mu),
V_nu F(x_0)=E_nu(F(x_1,...,x_d)|x_0).                        (1.10)
```

For an elementary tensor, the remote vector is

```text
tensor_(i=1)^d U^(c_i(m)-c_0(m))f_i.                         (1.11)
```

After constants are split off, every nonconstant elementary summand has a
centered factor translated to infinity. Mixing makes (1.11) converge weakly
to the tensor of the means. Apply the fixed contraction `V_nu`, use density,
and expand the root test into its mean and centered part. This gives (1.9).
`square`

Pairwise separation among all the `c_i` is stronger than Lemma 1.1 needs.
It will be available for permutation transversals.

---

## 2. One simultaneous signed two-parameter array

For `a,b in Z`, `m,l in N`, and `i,j in [r]`, define

```text
X_(a,b;i,j)^(m,l)
   =T^(a v_i(m)+b v_j(l))x.                                 (2.1)
```

For a finite coefficient catalogue, all variables in (2.1) use the same
source point `x`. Taking the union over the countable set of catalogues gives
one countable random field. Extract first all one-scale finite affine laws,
then all outer cluster laws. This can be done on the subsequence already used
in (1.3), simultaneously for

```text
m first and l second,
l first and m second,
the synchronized arrays m=l.                                (2.2)
```

No equality between the three resulting limits is asserted.

### 2.1 Exact finite-stage ledger

The strongest graph identity is the following. For any two displayed
addresses,

```text
X_(a,b;i,j)^(m,l)
 =T^[a v_i(m)+b v_j(l)-c v_k(m)-e v_h(l)]
    X_(c,e;k,h)^(m,l).                                      (2.3)
```

Consequently all these special identities hold before any limit:

```text
X_(a,0;i,j) does not depend on j,
X_(0,b;i,j) does not depend on i,                            (2.4)

t_(ij)-t_(i'j)=a(v_i(m)-v_i'(m)),
t_(ij)-t_(ij')=b(v_j(l)-v_j'(l)),                           (2.5)

t_(ij)+t_(i'j')=t_(ij')+t_(i'j),                           (2.6)

X_(a,b;i,j)^(m,l)=X_(b,a;j,i)^(l,m).                       (2.7)
```

Equation (2.6) is an equality of time exponents. It is not an algebraic
operation on the state space `X`.

In joining notation, the coordinatewise diagonal of the grid is

```text
Law((X_(a,b;i,i)^(m,l))_(i<r))
 =Delta_(a v(m)+b v(l)).                                   (2.8)
```

On the synchronized restriction,

```text
X_(a,b;i,i)^(m,m)=T^((a+b)v_i(m))x,                         (2.9)
X_(a,-a;i,i)^(m,m)=x.                                      (2.10)
```

Equivalently,

```text
R_(a v(m))R_(b v(l))delta=R_(a v(m)+b v(l))delta,           (2.11)
R_(a v(m))R_(b v(m))delta=R_((a+b)v(m))delta.               (2.12)
```

Equations (2.11) and (2.12) look identical algebraically. They have
different limits because (2.11) takes two independent indices and (2.12)
restricts to the diagonal first.

There is no identity involving the sequence-indexed row `v_(m+l)`. The
valid addition is addition of time vectors, not addition of their labels.

---

## 3. Ordered affine grid laws

Let `G_(a,b)^(m,l)` be the law of the `r by r` grid in (2.1). Denote by
`eta_(a,b)^rightarrow` an `m`-then-`l` limit and by
`eta_(a,b)^leftarrow` the reverse ordered limit.

### Theorem 3.1 (ordered signed affine square)

Let `a,b` be nonzero. Under `eta_(a,b)^rightarrow`:

1. every row has law `lambda_b`;
2. every column has law `lambda_a`;
3. every proper family `I` of rows has joint law

   ```text
   lambda_b^(tensor I);                                    (3.1)
   ```

4. if `I,J` are both proper subsets of `[r]`, then

   ```text
   Law((X_ij)_(i in I,j in J))=mu^(I times J);              (3.2)
   ```

5. for every permutation `sigma` of `[r]`,

   ```text
   Law((X_(i,sigma(i)))_(i<r))=pi.                          (3.3)
   ```

The reverse ordered law satisfies

```text
eta_(a,b)^leftarrow
 =transpose_* eta_(b,a)^rightarrow.                         (3.4)
```

Thus its proper column families, rather than its proper row families, have
the corresponding product law.

#### Proof

Fix `l` and let `m` tend to infinity. The inner limit has the form

```text
X_ij=T^(b v_j(l))Y_i,             (Y_0,...,Y_d)~lambda_a.
                                                                    (3.5)
```

For fixed `i`, the base `Y_i` has law `mu`, so the row in (3.5) has finite
graph law `Delta_(b v(l))`, which tends to `lambda_b`. A fixed column is a
common diagonal translate of `lambda_a`, hence has law exactly `lambda_a`.

If `I` is proper, `(Y_i)_(i in I)` has law `mu^I` by (1.5). The graph rows
generated from these independent bases are independent at every remaining
stage. This proves (3.1), and restriction of each `lambda_b` to a proper set
`J` proves (3.2).

The `sigma`-transversal in (3.5) is obtained from `lambda_a` by the
coordinate powers `b v_(sigma(i))(l)`. Their pairwise differences escape.
Re-root at any coordinate and apply Lemma 1.1 to obtain (3.3). Finally,
(3.4) is the limit of the exact transpose identity (2.7). `square`

If one coefficient is zero, Theorem 3.1 is false in the stated form: the
corresponding axis is repeated. Those degenerate grids are exactly described
by (2.4).

### Corollary 3.2 (affine Fubini law)

For nonzero `a,b`, both ordered limits of the coordinatewise affine row are

```text
lim_l lim_m Delta_(a v(m)+b v(l))=pi,
lim_m lim_l Delta_(a v(m)+b v(l))=pi.                       (3.6)
```

The row is the identity-permutation transversal. More directly, after the
first limit it is `R_(b v(l))lambda_a`, and Lemma 1.1 applies.

This equality of the two selected marginal limits does not identify the two
full grid laws in (3.4).

---

## 4. Synchronized laws and the complete diagonal table

Retain a cluster law

```text
G_(a,b)^(m,m) -> zeta_(a,b)                               (4.1)
```

on the same subsequence.

### Proposition 4.1 (synchronized signed affine square)

For nonzero `a,b`, every row of `zeta_(a,b)` has law `lambda_b`, every
column has law `lambda_a`, and

```text
diag_* zeta_(a,b)=lambda_(a+b)       if a+b!=0,
diag_* zeta_(a,-a)=delta.                                  (4.2)
```

Also

```text
transpose_*zeta_(a,b)=zeta_(b,a).                          (4.3)
```

#### Proof

A synchronized row is `Delta_(b v(m))` after the base point is changed by
`T^(a v_i(m))`; a column is analogous. Equations (2.9)-(2.10) give the
diagonal, and finite transposition gives (4.3). `square`

Combining (3.6) and (4.2) gives the exact ledger

```text
                     independent m,l       synchronized m=l

a,b both nonzero     pi                    lambda_(a+b), a+b!=0
                                           delta,          a+b=0

b=0                  lambda_a              lambda_a
a=0                  lambda_b              lambda_b.       (4.4)
```

The inverse entry is the sharpest warning:

```text
lim_l lim_m Delta_(a v(m)-a v(l))=pi,
Delta_(a v(m)-a v(m))=delta at every m.                     (4.5)
```

No compactness argument can replace one side by the other.

Arbitrary off-diagonal cells of a synchronized grid require an additional
audit. The difference between cells `(i,j)` and `(i',j')` is

```text
a(v_i-v_i')+b(v_j-v_j').                                  (4.6)
```

For a general bad row, (4.6) may be bounded because of a persistent affine
relation. Only the row, column, and coordinate-diagonal assertions above are
unconditional. In the relation-free branch, all distinct formal addresses
are pairwise product; in the general branch one must first quotient the
stabilized relation lattice and retain its fixed graph cocycle.

---

## 5. Partial semigroup, operator, and response-kernel equations

The conclusions above can be recorded more sharply than as a list of
marginals.

### 5.1 A two-step affine remainder table

For `a!=0`, the maps `R_(a v(m))` have the following pointwise limits on the
states needed here:

```text
p_a(delta)=lambda_a,
p_a(nu)=pi       for every fixed nu whose remote marginal is mu^d,
p_a(pi)=pi.                                                   (5.1)
```

The second line is Lemma 1.1. Hence, for nonzero `a,b`,

```text
p_b p_a(delta)=pi.                                          (5.2)
```

At the finite same index, however,

```text
R_(b v(m))R_(a v(m))delta=R_((a+b)v(m))delta
   ->lambda_(a+b) or delta.                                 (5.3)
```

Thus every nonzero directional remainder kills the whole proper-product
stratum, while its value on the singular diagonal may be nonproduct. This is
a two-step nilpotent table with a nontrivial first level. Positivity, affinity,
commutativity of the approximating maps, and the exact inverse law do not make
(5.2) equal (5.3); multiplication in the pointwise compactification does not
evaluate a synchronized diagonal.

### 5.2 The fixed joining operator equation

For a joining `nu` with product remote marginal, use the contraction `V_nu`
from (1.10), and put

```text
W_(a,m)=tensor_(i=1)^d U^(a v_i(m)).                        (5.4)
```

Then, exactly,

```text
V_(R_(a v(m))nu)=V_nu W_(a,m).                             (5.5)
```

For `a!=0`,

```text
W_(a,m) -> P_constants                 weakly,
V_nu W_(a,m) -> P_constants            weakly.              (5.6)
```

For every `lambda_a`, diagonal invariance also gives

```text
U V_(lambda_a)=V_(lambda_a) U^(tensor d),                   (5.7)
```

and proper-product marginals give

```text
V_(lambda_a)F=integral F dmu^d
whenever F omits at least one remote coordinate.            (5.8)
```

Equations (5.5)-(5.8) are honest bounded-operator equations. There is no
bounded operator identity expressing `V_(lambda_(a+b))` as a composition of
`V_(lambda_a)` and `V_(lambda_b)`: the finite graph states before the first
limit do not have product remote marginals, and the multiplication map on
their singular support has no fixed Hilbert-space realization.

### 5.3 A coupled stochastic-interchange kernel

Let

```text
Q_a(dx_0|x_1,...,x_d)                                    (5.9)
```

be a regular conditional distribution for the root coordinate of
`lambda_a`, for `a!=0`. In `eta_(a,b)^rightarrow`, write

```text
B_ij=X_ij,             1<=i,j<=d,
Y_i=X_(i0),            1<=i<=d,
Z_j=X_(0j),            1<=j<=d,
C=X_(00).                                                     (5.10)
```

Then these equations hold simultaneously:

```text
B~mu^(d^2),                                                (5.11)

Law(dY|B)
 =tensor_(i=1)^d Q_b(dY_i|B_(i1),...,B_(id)),              (5.12)

Law(Z_j|B_(1j),...,B_(dj))
 =Q_a(dZ_j|B_(1j),...,B_(dj)),                             (5.13)

Law(C|Y_1,...,Y_d)=Q_a(dC|Y_1,...,Y_d),                    (5.14)

Law(C|Z_1,...,Z_d)=Q_b(dC|Z_1,...,Z_d).                    (5.15)
```

Equation (5.12) follows from the product law of the `d` proper rows. Only the
one-column conditional statement (5.13) is licensed in this orientation;
the `Z_j` need not be conditionally independent given the whole interior.
The reverse iterated limit swaps the two sides.

Thus a genuine off-diagonal limit supplies a coupled completion of the two
response kernels over one iid interior. It does not supply fresh independent
kernel noise at every completion node.

For signs, a pure noisy-parity joining has

```text
Q_rho(y|x_1,...,x_d)
 =1/2(1+rho y product_i x_i).                              (5.16)
```

The pointwise finite-grid syndrome equation is

```text
product_i (product_j X_ij)
 =product_j (product_i X_ij).                              (5.17)
```

It survives every limit. It constrains the joint law of all line syndromes,
but does not give an equation between their individual means: their full
`r`-fold moments remain available to enforce (5.17).

---

## 6. Arbitrary-depth affine induction

The two-parameter construction is not special to squares or triples. Let
`k>=1`, choose nonzero integers `a_1,...,a_k`, and use independently indexed
rows `v(m_1),...,v(m_k)`. Define

```text
X_(i_1,...,i_k)^(m_1,...,m_k)
 =T^[sum_(s=1)^k a_s v_(i_s)(m_s)]x.                       (6.1)
```

Take ordinary limits in any one fixed order.

### Theorem 6.1 (proper-box induction at every least failed order)

There are projectively consistent ordered cluster laws of (6.1) such that:

1. every axis-`s` line has law `lambda_(a_s)`;
2. if every `I_s` is a proper subset of `[r]`, then

   ```text
   Law((X_i)_(i in product_s I_s))
      =mu^(product_s I_s);                                 (6.2)
   ```

3. if `k>=2`, the coordinatewise diagonal

   ```text
   (X_(i,...,i))_(i<r)                                     (6.3)
   ```

   has law `pi`;
4. if instead all scale indices are synchronized, the diagonal in (6.3)
   has law

   ```text
   lambda_(sum_s a_s)       if sum_s a_s!=0,
   delta                    if sum_s a_s=0.                (6.4)
   ```

#### Proof

Take the innermost limit and group cylinder tests by its role index. A proper
set of slices uses a proper marginal of `lambda_(a_s)`, hence independent
`mu` bases. Induct on `k`; independence of those bases makes the proper boxes
in the slices independent. This proves (6.2), while one fixed base gives the
axis-line assertion.

For (6.3), after the first scale limit the diagonal has law `lambda_(a_s)`
for one nonzero coefficient. The next independently taken coordinatewise row
acts directionally on that proper-product joining, so Lemma 1.1 makes it
`pi`. Further coordinate shifts fix `pi`. Equation (6.4) is the finite
exponent identity on the synchronized diagonal. `square`

The theorem is valid for signed, non-AP, and arbitrarily interlaced original
rows. It proves a depth induction for every `r`; it does not reduce the failed
order. Tensor parity codes `W^(tensor k)` satisfy even stronger versions of
(6.2) at every finite depth, so projective affine-grid extendibility alone
cannot close the argument.

---

## 7. One simultaneous finite algebraic stress

This section tests all the closed two-scale equations in one shared model,
rather than assigning a separate parity array to each grid.

### 7.1 Shared formal addresses

Work over `F_2`, and let `M,L` be two formal copies of `Z^d`. Put
`e_0^M=e_0^L=0`. For

```text
B,C in {M,L},       a,b in {-1,+1},       i,j in [r],
```

form the address

```text
g(B,C,a,b,i,j)=a e_i^B+b e_j^C.                         (7.1)
```

The four choices `(B,C)=(M,M),(L,L),(M,L),(L,M)` are the synchronized
`m/m`, synchronized `l/l`, ordered `m/l`, and reversed `l/m` catalogues.
Equal formal expressions in (7.1) are identified as one variable. Thus all
parallelograms, transposes, axis overlaps, and inverse diagonal collisions
are exact address identities.

Let `Omega_r` be the finite set of addresses in (7.1). Define a binary
linear code `C_r` by imposing the even-simplex equation on every displayed
line whose varying coefficient is `+1`:

```text
sum_(j=0)^d H_(a e_i^B+e_j^C)=0,                       (7.2)

sum_(i=0)^d H_(e_i^B+b e_j^C)=0.                       (7.3)
```

No reflected `-1` line equation is imposed. Let `H` be Haar-uniform on
`C_r`.

Direct elimination, pivoting first on the new private cells when a role is
added, gives

```text
|Omega_r|=8d^2+4d+1,
rank(checks)=8r-7,
dim C_r=4d(2d-1).                                      (7.4)
```

For completeness, after the last role is deleted the recurrences are

```text
|Omega_d|-|Omega_(d-1)|=16d-4,
rank_d-rank_(d-1)=8,
dim_d-dim_(d-1)=16d-12.                                (7.4a)
```

The eight new checks have private pivots; every other new cell is free after
those pivots are removed. Starting from `d=2` proves (7.4). Applying the same
deletion to a requested line, proper line family, or transversal gives the
projection ledger below for every `r>=3`.

### Proposition 7.1 (simultaneous affine code ledger)

1. Every two distinct addresses in `Omega_r` are independent fair bits.
2. A `+1` line is uniform on the even-parity space; every proper subset of
   it is iid. A `-1` line is fully iid.
3. In either independent-scale grid `M/L` or `L/M`, every proper family of
   lines has the product of its canonical line laws, and every permutation
   transversal is iid.
4. Every independent-scale coordinatewise sum or difference diagonal is
   iid.
5. In an `M/M` or `L/L` grid, the `(+1,+1)` main diagonal is an even-parity
   line, the `(-1,-1)` main diagonal is iid, and either inverse main diagonal
   consists of one repeated root bit.

The verifier below performs elimination on the full shared address set, not
on separately generated grids.

### 7.2 Full-support noisy parity

Let `E_g` be iid signs, independent of `H`, with

```text
E E_g=theta,          0<|theta|<1,                         (7.5)
```

and put, in sign notation,

```text
X_g=(-1)^(H_g) E_g.                                      (7.6)
```

On a positive line, Haar parity has no nontrivial Fourier coefficient except
the full character. Hence the line law is

```text
2^(-r)(1+rho product_i x_i),       rho=theta^r!=0.       (7.7)
```

A reflected line remains iid. The synchronized positive sum diagonal has
the same law (7.7), every independent-scale affine diagonal is iid, and an
inverse synchronized diagonal remains one repeated variable because its
formal addresses are identical before noise is attached. Since every noise
assignment has positive probability, the law on all distinct sites has full
support.

Thus this one model realizes the closed affine table with, for example,

```text
lambda_1=lambda_2=lambda_rho!=pi,
lambda_(-1)=lambda_(-2)=pi.                              (7.8)
```

It retains no lower-order defect: all genuinely distinct displayed sites are
pairwise independent. It also satisfies stronger proper-line-family laws in
both ordered orientations than Theorem 3.1 proves.

### 7.3 Exact checker

The file

```text
verify_r604_affine_models.py                              (7.9)
```

uses exact bit Gaussian elimination. It verifies

```text
all formal transpose, parallelogram, and synchronized-diagonal identities;
the ranks in (7.4);
all distinct-site pair projections;
every proper line subset and every proper cross-grid line family;
every permutation transversal;
all ordered and synchronized affine diagonals.           (7.10)
```

The checked values `r=3,...,7` are

```text
r     sites     check rank     code dimension
3       41          17              24
4       85          25              60
5      145          33             112
6      221          41             180
7      313          49             264.                 (7.11)
```

The implementation uses the general construction, not tables specialized to
those values.

---

## 8. A real hard-character boundary, and why it does not solve the problem

There is one positive rigidity effect worth separating from the soft joining
equations.

For a triple, write the positive hard simplex polynomial as

```text
f(u,v)=1+u+v.                                            (8.1)
```

If the same stationary binary field has both the positive and reflected
hard relations, then it is annihilated by both

```text
1+u+v,
uv+u+v.                                                  (8.2)
```

Their sum over `F_2` is

```text
1+uv.                                                     (8.3)
```

Thus `H_z=H_(z+(1,1))`, a two-site defect incompatible with pairwise
independence. The checker repeats the construction with both signed line
constraints and detects forced equality classes at `r=3`.

Two qualifications are decisive.

1. A bad joining need not be hard parity. Full-support noisy parity has no
   polynomial annihilator, so (8.2) cannot be inferred from a nonzero top
   coefficient.
2. Even in the hard sector, `lambda_(-1)` need not carry the same hard
   relation as `lambda_1`. Reflection is an independently extracted joining.
   For `r>=4`, the reciprocal simplex combination has more than two terms;
   exact elimination finds no forced pair equality in the same finite signed
   catalogue for `r=4,...,7`.

The positive relation alone propagates by Frobenius:

```text
(1+u_1+...+u_d)^(2^k)
 =1+u_1^(2^k)+...+u_d^(2^k).                            (8.4)
```

This explains why the stress has a hard `lambda_2` whenever it has hard
`lambda_1`. Tensor-simplex/Ledrappier fields satisfy (8.4) without a
lower-order defect. The triple two-sided-hard shortcut is therefore a
special case, not an arbitrary-`r` induction.

---

## 9. Which stresses can come from one fixed transformation?

There are three distinct provenance questions.

### 9.1 Invariant joining provenance

Take iid copies of the finite algebraic array at vertical coordinates
`k in Z`. Every displayed cell is then a fair Bernoulli process, and the
common vertical shift is mixing. All affine address identities and all line
laws hold coordinatewise. Hence the stress is an invariant array of
self-joinings of one mixing marginal system.

### 9.2 Off-diagonal provenance for that Bernoulli shift

For `rho!=0`, the noisy-parity line is not a separated off-diagonal cluster
of the Bernoulli shift. Widely separated shifts of fixed cylinder tests use
disjoint coordinates and are exactly independent; approximation gives
mixing of every order. Verticalization therefore does not supply the
required graph origin.

At a finite stage, an off-diagonal graph array also has the deterministic
identity (2.3): any one full `X`-valued coordinate determines every other by
a power of `T`. The algebraic joining has independent distinct full
coordinates and cannot be a finite graph array. That deterministic property
is not closed under weak limits, which is precisely why the stress can model
the limit equations.

### 9.3 One fixed unknown mixing `T`

Finite affine catalogues of tensor-simplex fields can be approximated by
finite-state mixing orbit diagrams when the approximating system and the
sampling homomorphism are allowed to depend on the catalogue. This does not
give one fixed generator for all growing catalogues.

A single fixed mixing `T` whose powers along the original row realize the
full noisy model would have `lambda_1!=pi` and would itself be a failure of
multiple mixing. No such realization is constructed here. Conversely,
excluding the model from all fixed-`T` graph cluster limits is the original
origin-sensitive problem, not a consequence of its closed joining laws.

### 9.4 Audit of a simultaneous finite-dilation lift

Suppose a separate product/polarization construction produces one mixing
system and one fixed typed observable with nonzero coefficients on every
dilated row

```text
v_m,2v_m,...,M v_m.                                      (9.1)
```

This is compatible with the present ledger. It merely says that

```text
lambda_1,...,lambda_M
```

are all nonproduct for the new system. For every nonzero `s,t<=M`, the
ordered `(s,t)` affine diagonal is still `pi`, while the synchronized
diagonal is `lambda_(s+t)` when that dilation has been retained. The response
kernels `Q_s,Q_t` receive a coupled square as in (5.11)-(5.15), but no
composition equation or inequality between their nonzero top coefficients
follows.

There is a direct static stress for every fixed `M`. Take `M` independent
typed algebraic channels. In channel `s`, place a simplex parity/noisy-parity
defect on the formal `s`-dilated line and use product laws on the other typed
lines. The common typed observable

```text
F=sum_(s=1)^M epsilon_s chi_s                            (9.2)
```

has a nonzero pure-channel contribution on every target dilation. Mixed
channel terms vanish by independence and proper-product marginals. Tensor
the corresponding finite ordered-grid codes to retain all proper boxes.
This is the static analogue of the product lift; it is not a one-orbit
realization.

Accordingly, the affine grid neither refutes nor independently validates the
analytic polarization/rounding step in such a lift. Once that step is proved,
R-604 adds no new cross-`s` equation. A contradiction can arise from several
dilations only if one derives either:

```text
a hard common character annihilator at those dilations, or
moving diagonal-return stability comparing s v_m+t v_m with independent
scales.                                                       (9.3)
```

Uniformly positive soft coefficients supply neither. In particular, the
hard reciprocal-polynomial obstruction in Section 8 cannot be applied to
soft coefficients obtained by polarization or rounding.

---

## 10. The exact diagonal-return subproblem

The affine coefficients `(2,-1)` return directly to the original row:

```text
2v_m-v_m=v_m.                                             (10.1)
```

After (1.3), ordinary convergence gives

```text
Delta_(2v_m)->lambda_2.                                   (10.2)
```

If this convergence were stable under the moving coordinate action
`R_(-v_m)`, namely if

```text
R_(-v_m)Delta_(2v_m)-R_(-v_m)lambda_2 ->0                 (10.3)
```

in the joining topology, then

```text
first term  =Delta_(v_m) ->lambda_1,
second term ->pi                 by Lemma 1.1,              (10.4)
```

and the conjectured order-`r` mixing conclusion would follow.

Equation (10.3) is not ordinary continuity. Testing it on a rectangle moves
that test by the same unbounded row which generated the weak convergence in
(10.2). Lower-order mixing controls every fixed proper block but not this
full moving `r`-role test. The routine third-axis tensor extension of the
simultaneous algebraic stress has a bad synchronized `(+1,+1,-1)` return and
a product independent-scale affine diagonal, so the stress family fails
(10.3) while satisfying all closed equations proved above.

One may weaken (10.3) to the single fixed witness which detects
`lambda_1-pi`; even that is a theorem-strength uniformity statement. It is
the first unresolved step for this route.

---

## 11. Adversarial audit and final status

The following distinctions were enforced throughout.

1. `v_m+v_l` is time-vector addition. It is not the unrelated sequence row
   `v_(m+l)`.
2. Both coefficients in (3.6) must be nonzero. A zero coefficient leaves a
   one-scale cluster.
3. The two iterated affine-diagonal limits are product, but the two full grid
   limits need only be transposed as in (3.4).
4. The synchronized restriction is taken before the limit. It is never
   inferred from an iterated limit.
5. For `a+b=0`, the synchronized diagonal is the literal diagonal joining,
   not a proper-product joining and not `lambda_0` treated as though (1.5)
   applied.
6. `lambda_a`, `lambda_b`, and `lambda_(a+b)` are separate cluster joinings.
   No reflection, dilation, or permutation identification is assumed.
7. Synchronized off-axis cells can have persistent affine coincidences; the
   quotient relation lattice must be audited before declaring them pairwise
   independent.
8. The operator equation (5.5) applies after the starting joining has a
   product remote marginal. It cannot be applied to the singular finite graph
   state to derive (5.3).
9. The kernel completion (5.11)-(5.15) couples its boundary noises. Fresh
   independent stochastic composition is not asserted.
10. The depth induction proves proper boxes and affine diagonals, not the
    product law of the complete boundary.
11. The finite algebraic code satisfies the closed limit identities and
    exact formal-address equalities. It does not satisfy finite-stage
    one-generator graph provenance.
12. The two-sided hard triple obstruction is an additional hard-character
    hypothesis and does not extend to soft defects or automatically to
    arbitrary `r`.
13. Simultaneous nonproduct dilates add bad line marginals but no
    cross-dilation composition law; the finite-dilation lift does not replace
    the moving-return gap.

**Status.** The simultaneous extraction, exact graph ledger, signed affine
Fubini table, both ordered laws, synchronized laws, partial remainder and
operator equations, response-kernel completion, arbitrary-depth induction,
and shared-address algebraic stress are proved. They do not force product or
a lower-order defect. The route is blocked exactly at the moving
diagonal-return estimate (10.3), or at a strictly weaker fixed-witness
version strong enough to distinguish one fixed generator from the affine
code.
