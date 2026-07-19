# R-483: Walsh localization of the disjoint-edge endpoint

## 0. Scope and verdict

R-478 and its independent audit R-482 show that, in the quadratic
pair-sector expansion of the physical complete-grid hierarchy, every
incidence union with fewer than `2r` source addresses decays.  The only
remaining term has one pair edge in each of the `r` joining roles and all
`2r` edge endpoints distinct.

This note puts that endpoint in an exact Boolean-polynomial form.  The
result is useful localization, but the standard noise and influence
inequalities do not force decay at the distinguished all-plus coefficient
vector.

1. After attaching one sign to every persistent source address, the sole
   endpoint is exactly the degree-`2r` homogeneous Walsh part of a uniformly
   bounded polynomial.  No colliding incidence contributes to that degree.
2. Parseval, total-influence, noise, and random-restriction identities are
   therefore uniform in depth.  Biased address noise multiplies the endpoint
   at all plus by `rho^(2r)`.
3. These facts do not descend the physical arity.  A single monomial is a
   concentrated stress, while the normalized elementary symmetric
   polynomial is a diffuse, vanishing-influence stress with value one at all
   plus.  Both obey every derived bound.  The central rank-one PSD stress of
   R-479 supplies the corresponding incidence-class warning.
4. An origin-specific conclusion would have to prove more than average
   coefficient control: it must exclude concentration at, or coherent
   diffuse alignment with, the all-plus physical word.  Neither pairwise
   mixing nor the presently certified cochannel identities give such an
   estimate.

No order descent is claimed.

## 1. Signed quadratic pair vectors

Fix `r=s+1>=5`, depth `d`,

```text
W_d=[r]^d,             N=|W_d|,             M=binom(N,2),       (1.1)
```

and a bounded real centered base observable `h`.  Put

```text
sigma^2=||h||_2^2.
```

For an address sign vector `epsilon in {+1,-1}^W_d`, define

```text
S_d^epsilon=N^(-1/2)sum_u epsilon_uJ_uh.                       (1.2)
```

The quadratic Hoeffding expansion is

```text
(S_d^epsilon)^2-sigma^2
 =N^(-1)sum_u J_u(h^2-sigma^2)+E_d^epsilon,

E_d^epsilon=(2/N)sum_({u,v} in binom(W_d,2))
                  epsilon_uepsilon_vK_{u,v}(h tensor h).       (1.3)
```

The persistent unordered pair spaces are mutually orthogonal, so

```text
||E_d^epsilon||_2^2
 =4M sigma^4/N^2=2(1-N^(-1))sigma^4                         (1.4)
```

for every sign vector.  This uses only the product law of fewer than `r`
persistent cells.

Let `C_d` be the relevant pair cochannel and put

```text
F_d(epsilon)=<C_dE_d^epsilon,(E_d^epsilon)^(tensor s)>.         (1.5)
```

Contractivity and (1.4) give the depth- and sign-uniform bound

```text
||F_d||_(L-infinity({+1,-1}^N))
 <=[2(1-N^(-1))sigma^4]^(r/2).                                 (1.6)
```

Expanding (1.5), one pair edge is chosen in each of the `r` roles.  If the
edge tuple is `(e_0,...,e_(r-1))`, its sign is

```text
chi_(e_0,...,e_(r-1))(epsilon)
 =product_i product_(u in e_i)epsilon_u.                       (1.7)
```

Repeated vertices cancel modulo two.  Hence the Walsh degree of (1.7) is
the number of source vertices of odd incidence degree.

### Proposition 1.1 (exact top-degree identification)

The homogeneous degree-`2r` Walsh projection

```text
P_d=Proj_(2r)F_d                                             (1.8)
```

is precisely the sum of the pair coefficients whose `r` edges are mutually
vertex-disjoint.  Moreover, up to the fixed scalar conversion between
`(2/N)^r` and `M^(-r/2)`,

```text
P_d(1,...,1)=b_(d,2r).                                        (1.9)
```

#### Proof

There are exactly `2r` edge occurrences.  Their Walsh degree is `2r` iff
every occurrence belongs to a different source vertex.  This is exactly
the disjoint-edge condition.  Conversely a disjoint tuple gives the
squarefree monomial on its union.  Evaluation at all plus removes the signs
and sums the same coefficients as R-478's `v=2r` sector.  Finally

```text
(2/N)^r M^(r/2)=2^(r/2)(1-N^(-1))^(r/2),                       (1.10)
```

so the two normalizations differ only by a bounded nonzero scalar depending
on `r` (and tending to `2^(r/2)`).  QED.

For a polynomial of degree at most `D`, every homogeneous projection is a
fixed linear combination of `D+1` Boolean noise operators (choose distinct
noise parameters and invert the Vandermonde matrix).  Since noise operators
are `L-infinity` contractions, (1.6) implies

```text
||P_d||_infinity<=C_(r,h)                                    (1.11)
```

uniformly in `d`.

## 2. Exact Fourier and influence ledger

Write

```text
P_d(epsilon)=sum_(|A|=2r)a_(d,A)chi_A(epsilon).                 (2.1)
```

Parseval and (1.11) give

```text
sum_A|a_(d,A)|^2=||P_d||_2^2<=C_(r,h)^2.                       (2.2)
```

For the discrete derivative

```text
partial_uP_d=sum_(A contains u)a_(d,A)chi_(A\{u}),             (2.3)
```

one has the exact total-influence identity

```text
sum_u||partial_uP_d||_2^2
 =2r||P_d||_2^2<=2rC_(r,h)^2.                                  (2.4)
```

Multilinear homogeneity also gives Euler's identity at the distinguished
physical point:

```text
sum_upartial_uP_d(1)=2rP_d(1).                                 (2.5)
```

Equation (2.4) is average coefficient control; it gives no upper bound
which makes the right side of (2.5) vanish.

Let `xi_u` be independent signs with `E xi_u=rho`.  Then

```text
E_xi P_d(xi)=rho^(2r)P_d(1).                                  (2.6)
```

Equivalently, for the Boolean noise semigroup,

```text
(T_rhoP_d)(1)=rho^(2r)P_d(1).                                  (2.7)
```

Vertex Bernoulli retention gives the identical formula with `rho^(2r)`
for the disjoint-address sector.  Thus positive thinning attenuates the
endpoint but does not create a nonzero lower union sector.  Expanding a
biased restriction in centered bits does produce formal lower-degree
Hoeffding pieces, but their norms need not stay nonzero as `N` grows.

## 3. Two sharp Boolean stresses

Put `k=2r`.

### 3.1 Concentrated endpoint

For every `N>=k`,

```text
P_N(epsilon)=epsilon_1...epsilon_k                              (3.1)
```

has `||P_N||_infinity=1`, `P_N(1)=1`, Parseval energy one, total
influence `k`, and noise response `rho^k`.  Hence random coefficient mean
zero at `rho=0` says nothing about all-plus evaluation.

### 3.2 Diffuse endpoint

Let

```text
Q_N(epsilon)=binom(N,k)^(-1)sum_(|A|=k)chi_A(epsilon).           (3.2)
```

Then

```text
||Q_N||_infinity<=1,
Q_N(1)=1,
||Q_N||_2^2=binom(N,k)^(-1),
sum_u||partial_uQ_N||_2^2=k/binom(N,k)->0.                      (3.3)
```

For every fixed `rho`, (2.6) gives `E Q_N(xi)=rho^k`.  All centered
lower-degree fluctuations under the biased law may vanish even though the
all-plus endpoint stays one.  Thus neither a large influence nor nonzero
unbiased Fourier energy can be inferred from (1.9).

The stresses (3.1)--(3.3) are Boolean implication tests, not claimed
physical hierarchies.  R-479's rank-one Perron PSD model adds all certified
central class, inversion, transpose, and positivity symmetries while
retaining a nonzero endpoint.  Hence those symmetries do not remove the
diffuse alternative.

Hard/noisy parity in the actual physical tensor grid has endpoint
`O(N^(2-r))`; it verifies that the desired decay is compatible with all
identities but cannot prove it for a general response.  The stationary
abstract parity tower of R-468 shows separately that Hilbert direct-limit
regression and positivity alone can retain a same-depth quadratic response.

## 4. Dynamical legality of coefficient noise

Independent or biased signs can be supplied by a fixed Bernoulli product
extension of `T`.  The extension remains invertible and mixing, and at a
finite physical grid its sign coordinates at distinct times are independent.
If the original order-`r` coefficient is nonzero, biased signs merely
multiply it by the corresponding fixed power of their mean.  Thus this
operation creates another order-`r` witness in an extension; it does not
produce a lower-order witness in the original system.

Unbiased external signs prove the quenched results R-480/R-481 and kill the
mean of (2.1), but selecting a sign realization with small coefficient does
not control the distinguished all-plus realization.  Dividing by
`rho^(2r)` as `rho->0`, or conditioning on a rare sign pattern, is not a
uniform positive Markov operation.  The clipping audit R-476 shows the same
problem in `L2`: value-dependent rejection is not a deterministic orbit
coordinate.

## 5. Exact remaining assertion

The strongest proved lemma is the uniform bounded-degree representation

```text
b_(d,2r)=constant_(r,N) P_d(1),
deg(P_d)=2r,
sup_d||P_d||_infinity<infinity,                               (5.1)
```

together with (2.2)--(2.7).  The missing conclusion `P_d(1)->0` is false
for general bounded homogeneous Walsh polynomials, even with vanishing
total influence and every standard noise identity.

A continuation must therefore use a further one-`T` origin identity on the
coefficient array—one which excludes both the monomial and elementary-
symmetric stresses—or bypass the quadratic endpoint.  Merely invoking
hypercontractivity, KKL, biased restriction, random signs, coefficient
energy, or central PSD symmetry restates average control and does not prove
the required all-plus decay.

