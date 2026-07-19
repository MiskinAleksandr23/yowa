# R-566: origin-preserving homogeneous witnesses and the Fourier-square normal form

## 0. Result and scope

This note gives a second, product-based proof of the homogeneous-witness
reduction of R-141 and strengthens its output.  If mixing first fails at
order `r`, then after passing to a fixed finite Cartesian/Bernoulli
extension there is one **fair sign** `G`, used in every role, whose
correlation along the original separated tuple has a nonzero limit.
After one additional Cartesian square and coordinatewise multiplication,
the entire stationary sign process may be assumed to have nonnegative
Walsh-Fourier coefficients:

```text
E product_(k in A)G_k >=0       for every finite A subset Z.   (0.1)
```

All extensions are mixing through every order through which the original
system is mixing, and the bad tuple remains an ordinary unweighted
off-diagonal tuple of powers of one transformation.

The strengthened normal form does not by itself prove order descent.  A
canonical biased linear-recurrence stress has (0.1), a fixed soft parity
bias, and binomial endpoint biases that decay exponentially in certificate
weight.  Thus global Fourier nonnegativity still does not harden an
unbounded Laurent certificate.

## 1. Least-order joining

Assume `T` mixes through order `r-1` and that centered bounded real
functions `f_0,...,f_(r-1)` and a separated tuple `n(m)` satisfy

```text
int product_i U^(n_i(m))f_i dmu -> c!=0.                       (1.1)
```

Normalize one time to zero and take an ordinary weak limit

```text
lambda=lim_m (x |->(T^(n_i(m))x)_i)_*mu.                       (1.2)
```

Minimality gives

```text
(pi_I)_*lambda=mu^I              for every proper I.           (1.3)
```

No density of `lambda` with respect to `mu^r` is assumed.

## 2. Cartesian square and analytic symmetrization

Put `Y=X times X`, `nu=mu times mu`, and `S=T times T`.  Along the same
time tuple the graph joinings of `S` converge ordinarily to

```text
eta=lambda times lambda,                                      (2.1)
```

where the two copies are regrouped by roles.  Equation (1.3) implies that
every proper marginal of `eta` is `nu^I`.

For `F_i(x,x')=f_i(x)f_i(x')`,

```text
int product_i F_i(y_i)deta = c^2>0,                            (2.2)
int F_i dnu=0.                                                 (2.3)
```

Let

```text
bar eta=(1/r!)sum_(pi in S_r) pi_*eta.                         (2.4)
```

This symmetrization is used only as a bounded multilinear form; it is not
claimed to be a graph-cluster point.  Its proper marginals are product, and

```text
int product_i F_i(y_i)d(bar eta)
 =(1/r!)sum_pi [int product_i f_i(x_(pi(i)))dlambda]^2>0,      (2.5)
```

because every term is a real square and the identity term is `c^2`.
Consequently the symmetric `r`-linear form

```text
B(H_0,...,H_(r-1))
 =int product_i H_i d(bar eta)-product_i int H_i dnu           (2.6)
```

is nonzero.  Real polarization supplies one bounded real `H` with

```text
B(H,...,H)!=0.                                                 (2.7)
```

Since every proper marginal of `bar eta-nu^r` is zero, subtracting
`int H dnu` from `H` leaves (2.7) unchanged.  Scale so that

```text
int H dnu=0,                |H|<=1.                            (2.8)
```

The integrand `H^(tensor r)` is permutation invariant.  Therefore the
analytic symmetrization disappears from the conclusion:

```text
int product_i H(y_i)deta
 =int product_i H(y_i)d(bar eta)!=0.                           (2.9)
```

This is the origin-preserving point of the construction: `eta`, not
`bar eta`, is the actual off-diagonal cluster.

## 3. One literal balanced set/sign

Let `Omega=[0,1]^Z` with its iid shift `sigma`, and set

```text
R=S times sigma,
G(y,omega)=2 1_(omega_0<=(1+H(y))/2)-1.                       (3.1)
```

Then `G` is a fair sign and

```text
E(G|y)=H(y).                                                   (3.2)
```

For every tuple of distinct integers, the auxiliary coordinates used by
the roles are independent, so the exact identity

```text
int product_i G o R^(n_i)d(nu times Leb^Z)
 =int product_i H o S^(n_i)dnu                                (3.3)
```

holds before taking a limit.  Hence (2.9) gives a nonzero homogeneous sign
defect along the same separated rows.  Every proper limiting role law is
product-fair by (1.3) and (3.2).  Thus, under the limiting off-diagonal
cluster joining, its complete binary row law is

```text
P_lim(G_i=epsilon_i, i<r)
 =2^(-r)(1+rho product_i epsilon_i),       rho!=0.             (3.4)
```

This also rewrites the conclusion as a failure for one literal measurable
set of measure `1/2`, used in every role.

Products preserve the already-known lower mixing orders: check rectangles,
factor the correlations in the Cartesian and Bernoulli coordinates, and
extend by uniform symmetric-difference approximation.  Invertibility and
negative times are unchanged.

## 4. Fourier-square normal form

Take two independent copies of the system in Section 3 and define the one
site sign

```text
Z_n=G_n G'_n.                                                  (4.1)
```

For every finite `A subset Z`, independence gives

```text
E product_(n in A)Z_n
 =[E product_(n in A)G_n]^2>=0.                               (4.2)
```

The bad coefficient becomes `rho^2>0`, `EZ_0=0`, all proper separated
limits remain product, and the acting transformation is still one mixing
Cartesian product automorphism.  Therefore a proof of the conjecture may,
without loss at a least failed order, work in the following normal form:

```text
phi(a)=E C_a(Z)>=0                       (all finite a),
phi(1)=0,
phi(1+u^N)->0                            (|N|->infinity),
phi(P_m)->rho>0                          (separated wt(P_m)=r),
phi(Q_m)->0                              (separated wt(Q_m)<r). (4.3)
```

Here `C_a` is the orbit Walsh character and `phi` is both shift invariant
and positive definite on the discrete Boolean Laurent group.

## 5. What positivity adds, and what it does not

For arbitrary translations `h_1,...,h_M`, put

```text
X_j=C_(u^(h_j)P)(Z),          E X_j=phi(P)=rho.                (5.1)
```

Cauchy--Schwarz applied to `sum_jX_j` gives the exact Bochner bound

```text
(1/(M(M-1)))sum_(i!=j)
 phi((u^(h_i)+u^(h_j))P)
 >=(M rho^2-1)/(M-1).                                        (5.2)
```

In the Fourier-square form every summand on the left is already
nonnegative.  Thus a positive defect propagates to some doubled support,
but the support order rises.

Let `Pq=1+u^L` be the scalar binomial certificate of R-562/R-564.  Nothing
in positive definiteness supplies a certificate-length-free lower bound on

```text
phi(Pq)=phi(1+u^L).                                           (5.3)
```

The sharp stress is the canonical biased syndrome recurrence for one fixed
normalized nonmonomial finite `P` and `0<rho<1`: its stationary Walsh law is

```text
phi_P(a)=0                    if a notin (P),
phi_P(Pq)=rho^wt(q)           if a=Pq.                        (5.4)
```

Every coefficient is nonnegative and `phi_P(P)=rho`, while binomial
quotients of diverging weight have endpoint correlation tending to zero.
The corresponding finite-register realization is primitive and mixing;
it is used only as a stagewise stress because changing `P` changes the
process.  Formula (5.4) proves that (0.1), stationarity, and scalar
divisibility alone do not pay the unbounded certificate weight.

## 6. Cyclic-gap audit in the homogeneous normal form

Using one observable removes the underlying role *types* only after the
gap-dependent potentials have been fully expanded.  Before that expansion
the two base cyclic bijections still assign different functions
`g_(N,h_i)` and `g_(N,h_(i-1))` to a role, because those functions depend on
the moving gaps.  Thus homogeneity does not identify the two base terms and
does not remove the internal-shift cloud.  For

```text
s_i(q)=n_i+q_i(n_(i+1)-n_i),       q_i in {0,...,N-1},         (6.1)
```

the collapsed coboundary coefficient is

```text
product_i d_(q_i),       d_0=(N-1)/N, d_q=-1/N (q>0).         (6.2)
```

After expansion the supports `{s_i(q):i<r}` depend on the whole gap vector.
Even on a row chosen with an explicit generic-distinctness condition, the
noncollision supports give different unknown values of `phi`; no
unquantified ``superlacunary implies uniqueness'' assertion is needed.
For arbitrary separated rows, the collision faces are exactly those
covered by the coefficient audit of R-563.  Same-observable symmetry does
not identify the remaining terms, and Fourier nonnegativity does not fix
the alternating signs in (6.2).  The original term retains coefficient
tending to one and the top absolute mass tends to `2^r`, exactly as in
R-563.

## 7. Frontier

The product/square construction rigorously removes role typing, alternating
top tensors, sign ambiguity, and negative Fourier coefficients while
retaining literal one-`Z` origin.  What survives is the soft homogeneous
problem already visible in (4.3): convert a persistent positive coefficient
on changing separated supports into a bounded-weight binomial coefficient,
or otherwise use the compatibility of all those supports in the one fixed
process.  Equation (5.4) excludes any argument based only on one support at
a time.  No unrestricted order descent is claimed here.
