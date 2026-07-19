# R-176: the noisy-parity Walsh channel as a nonlinear axis-only stress

## 0. Purpose

R-172 proves an exact axis-only theorem for the cell sector of every
ordered off-diagonal grid: after constants are removed, the only nonzero
cell word has exactly one permutation letter.  R-171 also allows a
different linear filter in every role.  A tempting next step is to hope
that positivity, all role-dependent filters, or the full nonlinear
response channel forces the remaining scalar `Phi` to vanish.

This note gives an exact stress against that inference.  For every
`r>=3` and every `rho in [-1,1]` there is a genuine probability joining
with:

* product marginal on every proper set of roles;
* the exact axis-only degree-one tensor
  `rho 1_(u_0=...=u_(r-1))`;
* positivity for every choice of bounded nonlinear tests;
* an explicit full Walsh response channel
  `C chi_A=rho^|A| chi_A^(tensor(r-1))`;
* a stationary Bernoulli realization whose diagonal action is mixing of
  all orders and whose response channel is noncompact.

Thus no argument using only one stationary proper-product joining,
positivity, arbitrary role-dependent linear filters, or even its entire
single-stage response operator can force `rho=0`.  An actual proof must
use an additional compatibility peculiar to graph-origin off-diagonal
limits, necessarily coupling different outer stages or different graph
configurations.  The model below is not asserted to have that origin.

---

## 1. The finite noisy-parity joining

Let `I` be a finite or countable set and put

```text
Omega={-1,1}^I,       mu=(one-half(delta_-1+delta_1))^I.       (1.1)
```

For every `i in I`, independently choose an `r`-tuple
`(X_(0,i),...,X_(r-1,i))` with law

```text
P_rho(x_0,...,x_(r-1))
 =2^(-r)(1+rho product_(j=0)^(r-1)x_j).                       (1.2)
```

The density in (1.2) is nonnegative exactly when `|rho|<=1`.
Denote the resulting law of `(X_0,...,X_(r-1)) in Omega^r` by
`lambda_rho`.

### Lemma 1.1 (all proper role marginals are product)

For every proper subset `J subsetneq {0,...,r-1}`, the `J`-marginal of
`lambda_rho` is `mu^(tensor J)`.

#### Proof

At one coordinate `i`, sum (1.2) over any omitted sign.  The parity term
has sum zero, leaving the uniform law on the retained signs.  Coordinates
`i` were chosen independently, so the same statement holds on all of
`I`.  QED.

In particular every pair of roles is independent, and the remote block
`(X_1,...,X_(r-1))` has law `mu^(tensor(r-1))`.

---

## 2. Exact Walsh formula and response operator

For a finite set `A subset I`, write

```text
chi_A(x)=product_(i in A)x_i,       chi_emptyset=1.            (2.1)
```

The Walsh characters form an orthonormal basis of `L^2(mu)`.  At one
coordinate, (1.2) gives

```text
E[X_(0,i) | X_(1,i),...,X_(r-1,i)]
 =rho product_(j=1)^(r-1)X_(j,i).                             (2.2)
```

Independence between coordinates therefore gives the exact conditional
expectation

```text
E[chi_A(X_0) | X_1,...,X_(r-1)]
 =rho^|A| product_(j=1)^(r-1)chi_A(X_j).                      (2.3)
```

Define the response operator

```text
C_rho:L^2(mu) -> L^2(mu^(tensor(r-1))),
C_rho h=E[h(X_0)|X_1,...,X_(r-1)].                            (2.4)
```

Then (2.3) is the diagonalization

```text
C_rho chi_A=rho^|A| chi_A^(tensor(r-1)).                      (2.5)
```

Consequently, if `F_j in L^2(mu)` and
`hat F_j(A)=<F_j,chi_A>`, then

```text
int product_(j=0)^(r-1)F_j(X_j) d lambda_rho
 =sum_(A finite subset I) rho^|A| product_(j=0)^(r-1)hat F_j(A).  (2.6)
```

The series is absolutely convergent.  Indeed generalized Holder on the
counting space of finite subsets gives

```text
sum_A product_j |hat F_j(A)|
 <=product_j ||hat F_j||_(ell^r)
 <=product_j ||hat F_j||_(ell^2),                              (2.7)
```

because `r>=2`.  Formula (2.6) follows first for Walsh polynomials and
then by (2.7).

This is a fully nonlinear positive channel identity, not merely a list
of low-degree moments.

---

## 3. The exact role-filter and axis-only identities

Take arbitrary real vectors `a_j=(a_(j,i))_(i in I) in ell^2(I)` and set

```text
L_j(X_j)=sum_(i in I)a_(j,i)X_(j,i).                           (3.1)
```

Only singleton Walsh sets occur, so (2.6) gives

```text
E product_(j=0)^(r-1)L_j(X_j)
 =rho sum_(i in I) product_(j=0)^(r-1)a_(j,i).                 (3.2)
```

In particular, for the coordinate cells `e_i(x)=x_i`,

```text
E product_(j=0)^(r-1)e_(i_j)(X_j)
 =rho 1_(i_0=i_1=...=i_(r-1)).                                (3.3)
```

Thus (3.3) is exactly the R-172 axis-only response tensor with
`Phi=rho`, while (3.2) tests every different role-dependent linear
filter at once.  Since (1.2) is a genuine probability density, every
polynomial or operator positivity inequality that follows solely from a
single joining is automatically satisfied for every `rho in [-1,1]`.

This also shows why permanent or Laurent-filter inequalities cannot, on
their own, close the argument: the whole family of such inequalities is
compatible with an arbitrary nonzero axis coefficient.

---

## 4. Stationary mixing and noncompact versions

Let

```text
I=Z times N
```

for a nonempty finite or countable track set `N`, and let `S` shift the
`Z` coordinate.  Apply (1.2) independently at every `(n,u) in I`.
Then `lambda_rho` is invariant under the diagonal action
`S^(tensor r)`.  Grouping coordinates by `n` realizes this action as a
two-sided Bernoulli shift (with a standard, possibly countable product
alphabet), hence it is mixing of all orders.  Every one-role marginal is
the Bernoulli system `(Omega,mu,S)`.

If `I` is infinite and `0<|rho|<=1`, the response operator is not compact:
the singleton characters `(chi_{ {i} })_(i in I)` are orthonormal and

```text
||C_rho chi_{ {i} }||_2=|rho|                                 (4.1)
```

for every `i`.  Therefore their images have no norm-convergent
subsequence.

One may also assign a track-dependent number `rho_u in (-1,1)` in (1.2).
The same proof gives

```text
C chi_A=(product_((n,u) in A)rho_u) chi_A^(tensor(r-1)).       (4.2)
```

Taking `rho_u ->1` produces infinitely many almost norm-one nonlinear
directions, while the diagonal joining system remains Bernoulli and has
no nontrivial compact factor.  Hence neither compactness of the response
operator nor a compact-secret conclusion follows from finite local
alphabet, stationarity, mixing of the joining, and proper-product role
marginals.

---

## 5. Exact provenance boundary

The construction above is a stationary pairwise-independent
self-joining of a Bernoulli shift.  It is **not** an off-diagonal cluster
joining of that Bernoulli shift along pairwise-separated times: Bernoulli
mixing of all orders makes every such cluster the product joining.

Accordingly, this note does not construct a counterexample to multiple
mixing and does not contradict R-151 or R-172.  It separates precisely
what has and has not yet been used:

* proper role marginals, positivity, stationarity, even mixing of the
  joining, and the entire one-stage response operator allow `rho!=0`;
* R-172 uses graph-origin recursions to kill all transverse **cell**
  sectors, but leaves the one-axis scalar `Phi` untouched;
* the next valid mechanism must impose a further identity across graph
  origins, outer stages, or rerooted configurations.  Rephrasing that
  identity as positivity of one response channel cannot suffice.

The formula (2.5) is a useful adversarial test for any proposed
full-`L^2` amplification lemma: unless the lemma invokes a property that
fails for this stationary Walsh channel and is proved directly from the
off-diagonal graph construction, it cannot imply `Phi=0`.
