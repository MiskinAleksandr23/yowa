# Independent hostile audit of R-724

Frozen primary artifacts:

```text
all_anchor_sum_grid_provenance_r724.md
SHA-256 4b8ffec96993bfa67616871ecc7052bedcbc4b0c24d012c6c76c8f80377b6e2c

verify_r724_all_anchor_sum_grid_provenance.py
SHA-256 e52606ec057853b8366b602acf28a361d24b4a7dde9fd296ef4f7f5304315af6
```

The frozen checker passed before this audit was written.

## Verdict: ACCEPT in the stated real-sign provenance scope

R-724 correctly computes the nine row/column crossings in one licensed
ordered R-099 grid.  With the first grid coordinate carried by the outer
row index `m` and the second by the inner index `n`, the crossing at `(a,b)`
has

```text
column remote arm = outer row rerooted at a,
row remote arm    = inner row rerooted at b.                         (0.1)
```

After the common center is translated to time zero, the intersection sign
appears twice in `r_a c_b` and cancels because the observable is a real
sign.  The remaining finite expression is exactly

```text
E[r_a^(m,n)c_b^(m,n)]=<F_a^[m],F_b^[n]>.                            (0.2)
```

Taking `n` to infinity with `m` fixed and only then taking `m` to infinity
gives

```text
M_(ab)=<h_a,h_b>.                                                   (0.3)
```

No WOT product continuity or exchange of the two row limits is used.  The
same diagonal can handle the full grid law and all nine extra scalar tests,
and the inner-gap-dominates-outer-span choice makes all nine physical sum
times pairwise separated.

The conditional-kernel statement is also correct.  Product tests first
give

```text
mu(dx) kappa_x^[a](dy_column) kappa_x^[b](dy_row),                   (0.4)
```

so the two arms are independent over the full state `x`, with generally
different rerooted kernels.  Coarsening `x` to the one sign `g(x)` need not
preserve that independence.

Finally, `E(g h_i)=rho` gives the orthogonal decomposition

```text
h_i=rho g+v_i,             v_i perpendicular g,                     (0.5)
```

and hence the exact identity

```text
M-rho^2J=Gram(v_0,v_1,v_2)>=0.                                     (0.6)
```

The diagonal and equality conclusions in the primary follow with no lost
case, including negative `rho`.  The complex and global-scope firewalls are
appropriately narrow.  No mathematical falsification was found.

---

## 1. Role convention and finite support identity

Write

```text
Z_(ij)^(m,n)=g(T^(p_i(m)+p_j(n))x),
r_a=product_j Z_(aj),
c_b=product_i Z_(ib).                                               (1.1)
```

The symmetric difference of row `a` and column `b` consists of

```text
{(a,j):j!=b} union {(i,b):i!=a}.                                   (1.2)
```

After translation by `-p_a(m)-p_b(n)`, the first set has times

```text
p_j(n)-p_b(n),              j!=b,                                  (1.3)
```

and is therefore the **inner row arm rerooted at `b`**.  The second has

```text
p_i(m)-p_a(m),              i!=a,                                  (1.4)
```

and is the **outer column arm rerooted at `a`**.  Thus the surviving
product is `F_a^[m]F_b^[n]`, exactly as in primary (2.1).  The independent
checker verifies this orientation for all nine `(a,b)`, rather than only
on the three diagonal cells.

There is no hidden permutation symmetry of `lambda` here.  Each response
`h_i` is taken from the joining genuinely rerooted at role `i`; the proof
allows all three kernels to differ.

## 2. Conditional law and chronology

For bounded product tests `A,C,R`, the centered finite star integral has
the form

```text
int A(x) C((T^(q_i^[a](m))x)_(i!=a))
         R((T^(q_j^[b](n))x)_(j!=b)) dmu(x).                        (2.1)
```

With `m` fixed, the first two factors are one fixed bounded function of
`x`.  The inner graph convergence therefore changes (2.1) into

```text
int A(x) C_m(x) [int R(y) dkappa_x^[b](y)] dmu(x).                  (2.2)
```

Only after this limit has been taken is outer convergence applied, giving

```text
int A(x)
    [int C(y) dkappa_x^[a](y)]
    [int R(z) dkappa_x^[b](z)] dmu(x).                              (2.3)
```

Product tests determine (0.4).  This proves the full conditional-star law,
not merely its parity moment.  Since there are only nine kernel pairs and
nine crossing moments, they may be appended to one countable determining
class before diagonalization.

The physical separation ledger is valid.  At stage `N`, let

```text
G_m=max_(i,j)|p_i(m)-p_j(m)|.                                     (2.4)
```

Choose the inner row so its minimum role gap exceeds `G_m+N`.  If two grid
cells differ on both axes, the reverse triangle inequality gives

```text
|(outer gap)+(inner gap)|
 >=|inner gap|-|outer gap|>N.                                     (2.5)
```

If only one axis differs, its own gap is already greater than `N`.  This
works for signed and interlaced times.

The audit checker also records a hostile chronology stress.  Two weakly
null orthonormal residual sequences can have unit same-index inner product
while every fixed-outer, inner-then-outer product tends to zero.  Thus the
ordered calculation proves exactly (0.3) and does not accidentally prove a
same-index or opposite-order identity.

## 3. Gram residual and equality cases

For every role,

```text
<g,h_i>
 =E_lambda product_(k=0)^2 g(x_k)
 =rho.                                                               (3.1)
```

The sign assumption gives `||g||_2=1`.  Therefore `v_i=h_i-rho g` is
orthogonal to `g`, and

```text
M_(ab)=rho^2+<v_a,v_b>.                                             (3.2)
```

For real `t_0,t_1,t_2`,

```text
t^T(M-rho^2J)t=||sum_i t_i v_i||_2^2>=0.                           (3.3)
```

This proves the matrix claim for either sign of `rho`.  It also gives the
complete equality ledger:

```text
M_(ab)=rho^2       iff <v_a,v_b>=0,
M_(aa)=rho^2       iff v_a=0,
one diagonal equality -> its whole row and column are rho^2,
all nine are rho^2 iff v_0=v_1=v_2=0.                              (3.4)
```

An off-diagonal equality alone is deliberately weaker.  Three nonzero
pairwise orthogonal residuals give

```text
M=(1-rho^2)I+rho^2J                                             (3.5)
```

when the responses have unit norm.  This is exactly the shared-edge
syndrome pattern: all six mixed crossings equal the baseline, while all
three same-anchor squares retain excess.  Conversely, the all-nine
finite-law completion with `M=rho^2J` passes this necessary scalar test but
does not derive response purity from one-`T` provenance.

## 4. Conditional-kernel stress

The independent checker constructs a finite latent full state carrying one
sign `g` and three residual Walsh signs.  For small rational `rho,tau`, put

```text
h_i=rho g+tau e_i.                                                   (4.1)
```

For each rerooted arm use two fair remote signs with conditional density

```text
kappa_x^[i](y_1,y_2)
 =1/4 [1+h_i(x)y_1y_2].                                             (4.2)
```

Every one-coordinate remote marginal is fair, its complete parity has
conditional mean `h_i(x)`, and two selected arms are independent over the
full latent state.  Exhaustive enumeration gives

```text
E[(gY_a)(gY_b)]=E[h_a h_b]
 =rho^2+tau^2 1_(a=b).                                              (4.3)
```

This confirms both the mixed-kernel formula and the failure of
sign-coarsened conditional independence.  It is used only as a finite
implication stress, not as a claimed off-diagonal cluster.

## 5. Real, complex, and global scope

The proof needs the real-sign identity `g^2=1` at the crossing.  Negative
`rho` causes no change because the baseline is the real number `rho^2`.

For genuinely complex phases, the un-conjugated crossing is bilinear and
the repeated center does not cancel in the same way.  Even an abstract
bilinear matrix `int h_a h_b` can be symmetric without being Hermitian or
positive.  The checker gives an explicit complex two-vector example.  A
Hermitian statement would require a separately conjugated crossing and a
consistent definition of the conjugated responses.  The primary correctly
does not claim that extension.

The accepted result is therefore only

```text
ordered real-sign R099 provenance
 -> nine mixed-anchor Gram entries
 -> the residual PSD/equality ledger.                                (5.1)
```

It does not prove `h_i=rho g`, does not identify the two opposite full grid
laws, does not construct or exclude a bad off-diagonal row, and does not
close B0 or multiple mixing.  The frozen primary contains one duplicated
sentence in Section 3; this is editorial and does not affect the theorem.

Status: ACCEPT.  No repair of the frozen primary is required.
