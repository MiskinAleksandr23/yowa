# R-459: independent audit of the physical moment range through `2r-1`

## 0. Scope and verdict

This note independently audits R-446.  Fix `r=s+1>=5`, put

```text
W_d=[r]^d,                 N=|W_d|=r^d,
A_dh=N^(-1/2)sum_(u in W_d)J_uh,                     (0.1)
```

and use the literal ordered hierarchy associated with one separated row
whose limiting `r`-joining has product proper marginals.

The bounded-observable conclusion of R-446 survives the audit:

```text
all joint moments of total degree at most 2r-1
converge to the joint Gaussian moments.              (0.2)
```

In particular, the aggregate Bessel estimate is correctly oriented, the
Leonov--Shiryaev-type grouping has no missing partition, and the
heavy-role use of R-442 needs at most `r+1` nonconstant factors.  The
least even Holder exponent required there is at most `2r-2`, so the
argument is not circular.

Two qualifications should remain explicit.

1. The arbitrary-function version of the axis-only cell statement is
   most cleanly licensed by the full cochannel identities of R-442, rather
   than by citing only the fair-sign formulation in R-172.
2. R-446 proves (0.2) for bounded observables.  A bare `L^p` density
   argument does not automatically extend it to every unbounded
   `L^(2r-1)` observable, because fixed-depth truncation gives no
   depth-uniform operator bound at the next even moment.  This does not
   affect indicator functions or the multiple-mixing application.

The first unresolved fiber pattern remains `(2,...,2)` at degree `2r`.
The pair-Hoeffding spaces are mutually orthogonal, and an origin-specific
two-cell diagonal-support theorem would close that pattern with the decay
`O(N^(2-r))`.  A finite full-support sign model below shows that such a
support theorem is not a consequence of proper slabs, subcritical cell
independence, R-442's one-cell support, and the R-438 fourth law alone.

---

## 1. Exact cumulant grouping below twice the arity

Let `c:{1,...,k}->I`, `I={0,...,r-1}`, be a surjective label map and set

```text
Z_j=z_j(x_(c(j))),                                    (1.1)
```

where each `z_j` is centered.  Write `lambda` for the proper-product
`r`-joining and `nu=mu^(tensor r)`.  For a block `B` of a set partition,
put

```text
m_lambda(B)=E_lambda product_(j in B)Z_j,
m_nu(B)=E_nu product_(j in B)Z_j.                     (1.2)
```

If `B` omits one role, proper-marginal productness gives
`m_lambda(B)=m_nu(B)`.  The moment--cumulant formula is

```text
kappa_lambda(Z_1,...,Z_k)
 =sum_(pi in Pi_k)(-1)^(|pi|-1)(|pi|-1)!
       product_(B in pi)m_lambda(B).                  (1.3)
```

Under `nu`, the variables split into the `r` nonempty independent role
groups, so their joint cumulant is zero.  If `k<2r`, a partition contains
at most one block meeting every role.  Subtracting the `nu` version of
(1.3) therefore gives the exact identity

```text
kappa_lambda(Z_1,...,Z_k)
 =sum_(pi,B: B is the unique full-role block of pi)
    (-1)^(|pi|-1)(|pi|-1)!
    [m_lambda(B)-m_nu(B)]
    product_(C in pi, C!=B)m_nu(C).                  (1.4)
```

For

```text
g_i=product_(j in B, c(j)=i)z_j,                     (1.5)
```

the bracket in (1.4) is exactly

```text
Delta_lambda(g_0,...,g_(r-1)).                       (1.6)
```

Centering every `g_i` leaves (1.6) unchanged.  In particular, if the
fiber `c^(-1)(i)` is a singleton, then that singleton must lie in `B` and
the `i`-th entry of (1.6) remains linear.  This verifies the precise
grouping used in R-446, including the scalar lower-block moments.  There
is neither a second full block nor an omitted covariance term when
`k<=2r-1`.

For `k<r`, every nonconstant label map has proper image and hence zero
cumulant.  For `k=r`, the only additional maps are permutations.  This
recovers the low-order multiplier and the order-`r` triangular injection
without any exchange of ordered limits.

---

## 2. One-cell influence and the aggregate Bessel estimate

The persistent cell maps satisfy

```text
J_u^*J_v=1_(u=v)I.                                   (2.1)
```

Every family of fewer than `r` cells is product.  Consequently, for a
bounded centered `h` and `1<=n<=r-2`, the conditional polynomial
`J_u^*((A_dh)^n)` is term-by-term the same polynomial as for an iid
normalized sum.  Its centered `L2` norm is `O(N^(-1/2))`.

At `n=r-1`, the only extra terms contain `u` and `r-1` further distinct
cells.  The full multilinear form of the persistent cochannel identities
annihilates such a term unless those `r` cells form one coordinate-axis
line.  There are `d` lines through `u` and `(r-1)!` orderings on each.
Their total normalized contribution is bounded by

```text
d(r-1)!||h||_infinity^(r-1)N^(-(r-1)/2)
 =O_(r,h)(N^(-1/2)).                                 (2.2)
```

This proves the R-446 low-power influence estimate.  R-442 supplies a
direct arbitrary-function justification of the axis-only assertion: a
remote persistent word mismatch is annihilated after rerooting, while a
constant remote tuple lands in the matching target cell range.  Thus no
polarization from one preferred sign is being assumed.

Now fix one linear target role `b`.  With `y=C_(b,0)h_b`, the physical
forward identity and the common-word adjoint give

```text
Delta_(eta_(d+1))(A_dh_b,(P_i)_(i!=b))
 =<y,B_(b,d)^* tensor_(i!=b)P_i>,                    (2.3)

B_(b,d)^*=N^(-1/2)sum_(u in W_d)
               tensor_(i!=b)J_u^*.                  (2.4)
```

For centered `P_i in L2(eta_d)`, set

```text
a_i(u)=||J_u^*P_i||_2.                               (2.5)
```

Bessel and (2.1) give

```text
sum_u a_i(u)^2<=||P_i||_2^2.                         (2.6)
```

Since `s=r-1>=2`, apply Cauchy--Schwarz to two sequences in
`sum_u product_i a_i(u)` and use `||a_i||_infinity<=||a_i||_2` for all
remaining sequences.  Equations (2.3)--(2.6) give exactly

```text
|Delta_(eta_(d+1))(A_dh_b,(P_i)_(i!=b))|
 <=N^(-1/2)||C_(b,0)h_b||_2 product_(i!=b)||P_i||_2. (2.7)
```

Thus the aggregate Bessel bound has the claimed `N^(-1/2)` and uses the
oldest/innermost persistent word maps, not uncertified newest-face
orthogonality.

If every remote `P_i` has cell degree at most `r-1`, the sharper
individual influence estimate supplies

```text
N^(-1/2) N (N^(-1/2))^(r-1)
 =N^((2-r)/2)=r^(d(1-r/2)).                          (2.8)
```

This verifies both estimates and their distinct hypotheses.

---

## 3. The heavy-role closure at degree `2r-1`

A positive composition of `2r-1` into `r` fibers which has a part at
least `r` is necessarily

```text
(r,1,...,1).                                         (3.1)
```

Indeed the other `r-1` positive parts already contribute `r-1`.
In (1.4), a full-role block contains all singleton arguments and between
one and `r` of the heavy-role arguments.  After removing scalar
lower-block moments, every top term is therefore

```text
Delta_(eta_(d+1))(P_d,A_dh_1,...,A_dh_(r-1)),        (3.2)
```

where `P_d` is the centered product of `ell<=r` complete-grid averages.

Reroot at the heavy role.  The exact R-442 identity is

```text
C_(0,d)^*D_(0,d)=beta_d A_d C_(0,0)^*,
beta_d=N^((2-r)/2).                                  (3.3)
```

For

```text
q=C_(0,0)^*(h_1 tensor ... tensor h_(r-1)),          (3.4)
```

boundedness of the `h_i` makes `q` bounded, and (3.2) becomes

```text
beta_d <P_d,A_dq>.                                   (3.5)
```

The centering constant in `P_d` disappears in (3.5), because `A_dq` is
centered.  Hence the integrand in the remaining inner product has exactly

```text
ell+1<=r+1                                           (3.6)
```

nonconstant factors, not `2r` factors.  Let

```text
v=the least even integer >=r+1.
```

Then

```text
v={r+1, r odd; r+2, r even},
v<=2r-2                                               (3.7)
```

for every `r>=5`.  The already established moment range through
`2r-2` gives a depth-uniform `L^v` bound for each factor.  Holder, using
`L^v subset L^(ell+1)` on a probability space, makes the inner product in
(3.5) uniformly bounded.  Multiplication by `beta_d` makes it tend to
zero.  This use of the `2r-2` theorem is therefore logically prior to,
and not circular with, the `2r-1` step.

All scalar lower-block factors in (1.4) use at most `r-1` remaining
heavy-role arguments and are bounded by the already established lower
moments.  This completes the factor-count audit.

---

## 4. Joint moments, polarization, and the boundedness boundary

Every step above is multilinear in the original observables.  Alternatively,
the scalar cumulant of `A_d(sum_j t_jh_j)` is a polynomial in the real
parameters `t_j`; comparison of coefficients gives the symmetric joint
cumulants.  Covariances are preserved exactly, means remain zero, and all
joint cumulants of orders `3,...,2r-1` tend to zero.  The ordinary
moment--cumulant formula then gives the joint Gaussian moments in (0.2).

Complex observables reduce to their real and imaginary parts.  Measurable
sets require only bounded indicator functions, followed by centering, so
the result has the full set-level scope needed wherever R-446 is used.

One must not append an automatic unbounded `L^p` extension.  Truncating
`h` proves convergence at each fixed depth, but to pass the truncation
uniformly through `d->infinity` one needs a bound of the form

```text
sup_d||A_dg||_p<=C_(p,r)||g||_p.                     (4.1)
```

R-446 does not prove (4.1) at `p=2r-1`, and the deterministic norm bound
grows with depth.  The bounded theorem is unaffected; (4.1) is simply an
additional statement which should not be supplied by the word
"density" alone.

---

## 5. The exact two-cell reduction at degree `2r`

For bounded centered `f,g`, the centered quadratic complete-grid product
splits exactly as

```text
A_df A_dg-<f,g>
 =Q_d(f,g)+N^(-1/2)A_d(fg-<f,g>),                    (5.1)

Q_d(f,g)=N^(-1)sum_(u!=v)J_uf J_vg.                 (5.2)
```

The second term in (5.1) has `L2` norm `O(N^(-1/2))`.  The already proved
fourth-moment bound makes every other quadratic role uniformly `L2`, so
every multilinear term containing this diagonal-cell part tends to zero.
Thus the genuinely new `(2,...,2)` object is the interaction with
`Q_d(f_i,g_i)` in every role.

For an unordered two-cell set `E={u,v}`, let `K_E` be the Hoeffding pair
space spanned by

```text
J_uf J_vg,                Ef=Eg=0.                   (5.3)
```

If `E!=F`, then `|E union F|<=4<r`.  Subcritical cell independence and a
cell which occurs only once show

```text
K_E orthogonal K_F.                                  (5.4)
```

This is a rigorous new structural fact, but by itself it is only a
pair-sector Bessel decomposition.

Here is a sufficient support statement.  Suppose the physical pair
response vanished unless the `r` rolewise pair addresses were all equal,
or more generally unless they belonged to at most `O_r(1)` admissible
tuples for each target pair.  There are `O(N^2)` target pairs, whereas
each role in (5.2) has coefficient `N^(-1)`.  Contractivity would then
give

```text
|Delta(Q_d(f_0,g_0),...,Q_d(f_(r-1),g_(r-1)))|
 =O_r(N^2 N^(-r))=O_r(N^(2-r))->0.                  (5.5)
```

Consequently such a two-cell support theorem would close the
`(2,...,2)` pattern.  It would have to be a genuinely new consequence of
one-`T` off-diagonal origin: R-442 proves its one-cell analogue but does
not say that a cochannel is multiplicative on products of two persistent
cell functions.

---

## 6. Finite full-support obstruction to a formal two-cell theorem

Let `x_(ij) in {+1,-1}`, `i,j in Z/rZ`, under uniform counting measure,
and put

```text
R_i=product_j x_(ij),
Q_j=product_i x_(ij),
E=product_j x_(j,j)x_(j+1,j).                        (6.1)
```

For real `rho,delta` satisfying

```text
r|rho|+|delta|<=(1-|rho|)^r,                         (6.2)
```

the function

```text
D(x)=product_j(1+rho Q_j)+rho sum_i R_i+delta E       (6.3)
```

is a nonnegative probability density relative to uniform measure.  This
follows from

```text
product_j(1+rho Q_j)>=(1-|rho|)^r                    (6.4)
```

and Fourier orthogonality.

Treat the columns as the `r` innermost roles and the rows as persistent
cells.  Direct Fourier integration gives all of the following.

1. Every proper family of columns has the product of its noisy-parity
   column laws.  Omitting one column kills every `R_i` and kills `E`.
2. Every family of fewer than `r` individual cells is iid fair.
3. A one-cell-per-column top coefficient is `rho` when all selected cells
   have the same row address and is zero otherwise.  Thus the exact
   one-cell diagonal support used by R-442 is satisfied on these cell
   sectors.
4. The normalized sum of all `r^2` cells has fourth moment

   ```text
   3-2/r^2,                                           (6.5)
   ```

   because every nonconstant Fourier character in (6.3) has degree at
   least `r>4`.  This is precisely the R-438 depth-two fourth identity for
   a fair sign.
5. The perturbation `delta E` is invisible to every moment of total
   degree at most `2r-1`.

Nevertheless, for

```text
Z_j=r^(-1/2)sum_i x_(ij),
P_j=Z_j^2-1=(2/r)sum_(a<b)x_(aj)x_(bj),               (6.6)
```

proper-column productness and Fourier orthogonality give

```text
Delta(P_0,...,P_(r-1))=delta(2/r)^r.                 (6.7)
```

The selected pair in column `j` is `{j,j+1}`, so these pair addresses are
not aligned.  This falsifies the proposed two-cell support theorem under
the currently certified static axioms while leaving every degree below
`2r` unchanged.

The model is deliberately only a finite static stress.  It is not claimed
to be the ordered graph hierarchy of one mixing automorphism.  Its role is
to locate the missing hypothesis exactly: any proof of (5.5) must exploit
additional one-`T` off-diagonal compatibility, not merely proper slabs,
subcritical independence, the one-cell R-442 identity, or the fourth law.

---

## 7. Final audit classification

* **Certified:** scalar and joint physical Gaussian moments through total
  degree `2r-1` for every fixed finite family of bounded centered
  observables.
* **Certified exponent:** the heavy-role term is
  `O(N^((2-r)/2))`; Holder uses at most `r+1` factors and an even exponent
  no larger than `2r-2`.
* **Certified pair fact:** distinct two-cell Hoeffding spaces are
  orthogonal when `r>=5`.
* **Exact unresolved step:** control of the all-off-diagonal pair response
  in every role, equivalently an origin-specific substitute for the
  sufficient support estimate (5.5).
* **Static adversary:** (6.3) shows that the sufficient support theorem is
  strictly stronger than all presently used finite cell identities.
* **No overclaim:** no full CLT, no order descent, and no unrestricted
  multiple-mixing conclusion is obtained here.
