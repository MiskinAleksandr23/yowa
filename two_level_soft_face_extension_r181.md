# R-181: a soft square with orthogonal complete faces and its exact second-level extension

## 0. Outcome

R-180 gives a positive `3 by 3` soft square satisfying every first-level
cell-face channel identity, but its complete outer rows are correlated.
Those correlations are not forced.  Adding only three pair-parity
characters and the all-row character makes every pair of complete outer
rows independent without changing any conclusion of R-180.

For sufficiently small nonzero `rho`, this modified square has an explicit
positive `3 by 3 by 3` extension satisfying the **full** R-151 cochannel and
adjoint identities on every outer face, now for all of `L2_0(P_rho)` rather
than only the one-cell subspace.  Hence the first genuinely non-cell
synergy sector does not force `rho=0` at the next level either.

The construction is a finite probability stress.  It is not the graph
cluster of one fixed mixing source and is not asserted to extend at one
fixed `rho` through unbounded depth.

## 1. Orthogonalizing the complete outer rows

Use the notation of R-180.  Thus

```text
R_a=product_j x_(a,j),        C_j=product_a x_(a,j),
D_rho=Q(C)[1+rho(R_0+R_1+R_2)].                       (1.1)
```

Put

```text
Dtilde_rho
 =D_rho+rho^2(R_0R_1+R_0R_2+R_1R_2)+rho^3R_0R_1R_2. (1.2)
```

### Proposition 1.1

For all sufficiently small `|rho|>0`, `2^(-9)Dtilde_rho` is a full-support
probability law, denoted `eta_2`, with the following properties.

1. Every row and every column has law
   `P_rho(x)=2^(-3)(1+rho x_0x_1x_2)`.
2. Every pair of complete columns is independent, as in R-180.
3. Every pair of complete rows is independent and has law
   `P_rho tensor P_rho`.
4. For every row `a` and target column `j`,

   ```text
   E[X_(a,j)|all other columns]
      =rho product_(k!=j)X_(a,k).                     (1.3)
   ```

   The reverse channel identity of R-180 also remains valid.

#### Proof

At `rho=0` the density in (1.2) is one.  An explicit bound is also useful.
For `t=|rho|<=1/6`, the estimates from R-180 give

```text
Dtilde_rho
 >=(1-3t-3t^2)(1-3t)-(3t^2+t^3)>0;                  (1.2a)
```

at `t=1/6` the displayed lower bound is `26/216`.  Thus the density is
strictly positive throughout that interval.  Every added term is a
nonempty Walsh character, so normalization is unchanged.

An added pair-row character contains two cells in every column, and the
all-row character contains all three cells in every column.  Therefore
integrating out any one column kills every added term.  All proper-column
marginals, and hence all row and column line laws from R-180, are
unchanged.

The same support count shows that the added terms do not enter the
numerator in the proof of (1.3): after multiplication by one target cell,
their support in the target column still contains respectively one or two
cells.  Nor do they enter the remote-column denominator.  Thus (1.3) and
its adjoint identity remain exact.

Finally, integrate out the third complete row.  R-180's density has
two-row marginal

```text
1+rho R_a+rho R_b.                                    (1.4)
```

Of the new terms only `rho^2R_aR_b` survives.  The result is

```text
(1+rho R_a)(1+rho R_b),                               (1.5)
```

the density of `P_rho tensor P_rho`.  QED.

Let `eta_1=P_rho`, `H_1=L2_0(eta_1)`, and let
`J_a:H_1->L2_0(eta_2)` be pullback from complete row `a`.  Proposition 1.1
gives the useful exact orthogonality

```text
J_a^*J_b=0                         (a!=b).             (1.6)
```

This is orthogonality of the complete centered face spaces, not merely of
one-cell functions.

## 2. The top kernel of the square

View `eta_2` as a joining of its three complete columns.  Their common law
is `eta_1` and every proper family is product.  Relative to
`eta_1^(tensor 3)` write

```text
d eta_2/d eta_1^3=1+k.                                (2.1)
```

Because the state space is finite and `eta_1` has full support, `k` is
bounded.  More explicitly, if

```text
B(C)=product_j(1+rho C_j),
```

then `B=Q+rho^3R_0R_1R_2` and

```text
k={rho Q sum_a R_a+rho^2 sum_(a<b)R_aR_b}/B.         (2.1a)
```

Proper-column product means exactly

```text
k in H_1 tensor H_1 tensor H_1.                       (2.2)
```

Moreover

```text
||k||_infinity ->0                    as rho->0,       (2.3)
```

since both numerator and denominator in (2.1) converge uniformly to one.
For `t=|rho|` one also has the concrete estimate

```text
||k||_infinity
 <=(3t+12t^2+9t^3)/(1-t)^3.                          (2.3a)
```
Let `C_1:H_1->H_1 tensor H_1` be the cochannel represented by `k`:

```text
<C_1f,g tensor h>=int f(z_0)g(z_1)h(z_2)d eta_2.      (2.4)
```

## 3. Exact positive second-level extension

Take three source slabs `z_0,z_1,z_2`, each with law `eta_2`, under the
reference product `eta_2^3`.  For every outer face `a` define

```text
k_a(z_0,z_1,z_2)
 =k(J_a z_0,J_a z_1,J_a z_2),                         (3.1)
```

where the notation means restriction of every slab to its complete row
`a`.  Define

```text
d eta_3/d eta_2^3=1+k_0+k_1+k_2.                     (3.2)
```

### Theorem 3.1

For every sufficiently small nonzero `rho`, after possibly shrinking the
neighborhood used in Proposition 1.1, (3.2) is a full-support probability
law and:

1. every proper family of the three innermost slabs has law given by the
   corresponding product of `eta_2`;
2. every outer face has law `eta_2`;
3. if `C_2:L2_0(eta_2)->L2_0(eta_2)^(tensor 2)` is the cochannel between
   the innermost slabs, then for every outer face `a`,

   ```text
   C_2J_a=(J_a tensor J_a)C_1,                        (3.3)
   C_2^*(J_a tensor J_a)=J_aC_1^*.                    (3.4)
   ```

   These identities hold on the whole space `H_1`.

#### Proof

By (2.3), for small enough `|rho|` one has
`3||k||_infinity<1`; hence (3.2) is strictly positive.  For example,
(2.3a) makes the left side less than `0.862` when `|rho|<=1/16`.
Every `k_a` is an
element of `L2_0(eta_2)^(tensor 3)`: each of its three role factors is a
centered function pulled back by `J_a`.  Thus its integral and every
proper role marginal vanish.  This proves normalization and item 1.

Project all three slabs to outer face `a`.  The term `k_a` becomes `k`.
For `b!=a`, every elementary tensor in `k_b` has in each role a centered
`J_bH_1` factor, whose conditional expectation to `J_aH_1` is zero by
(1.6).  Hence all `k_b` disappear.  The projected density is `1+k`, which
is exactly `eta_2` by (2.1).  This proves item 2.

For `f,g,h in H_1`, contraction of (3.2) gives

```text
<C_2J_af,J_bg tensor J_ch>
 =<C_1f,(J_a^*J_b)g tensor (J_a^*J_c)h>.              (3.5)
```

Indeed the `k_a` term gives the right side and every other term is killed
in the target role by (1.6).  More directly, contract the finite-state
kernel `k_0+k_1+k_2` in its target role against `J_af`: only `k_a`
survives, and all of its remote factors lie in `J_aH_1`.  Thus no density
claim about the span of the three face spaces is needed.  The response is
exactly `(J_a tensor J_a)C_1f`, proving (3.3).  Contracting in either
remote role against two `J_aH_1` factors gives (3.4).  QED.

Every new-axis cell line also has law `P_rho`: project (3.2) further to
one cell in each slab.  The surviving projection of `k_a` is the top
kernel `rho x_0x_1x_2` and all other face terms vanish by (1.6).

## 4. Exact frontier

The tempting second-level scalar equation `q=q^2` from R-180's centered
row-parity mode uses its accidental nonzero complete-row cross operator
`q=-rho^2/(1-rho^2)`.  Proposition 1.1 shows that this cross operator can
be made identically zero on the **entire** centered face space while all
first-level dynamic channel identities remain exact.  Theorem 3.1 then
extends those identities through the next outer level.

Thus neither the first non-cell mode nor two consecutive full face-channel
reductions forces the soft line coefficient to vanish.  A continuation
must use an identity stronger than the finite R-151 reductions--in
particular the fact that `eta_(d+1)` is the off-diagonal graph cluster of
`eta_d` along the same row, not merely a positive joining with the stated
face channels.
