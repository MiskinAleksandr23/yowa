# R-480: quenched Rademacher Gaussianization and the address-rank boundary

## 0. Scope and outcome

This note corrects one deliberately conservative sentence in R-475.  For
**centered** bounded observables, coefficient averaging gives more than an
annealed central limit theorem: the characteristic function concentrates in
`L2` of the coefficient signs.  Consequently one may choose deterministic
sign arrays, simultaneously for every fixed finite family of observables and
signed sums, for which the complete-grid laws are Gaussian.

The correction is genuine but does not identify aligned and independently
rematched addresses.  The precise conclusions are:

1. Pairwise independence of the persistent cells is enough for a quenched
   finite-dimensional Rademacher CLT.  No four-cell law is used: the second
   coefficient moment lives on two independent copies of the whole cell
   array, and the relevant squared differences are again pairwise
   independent across addresses.
2. The same statement holds for the common-word cells and for a fixed finite
   random sign matrix.  A deterministic diagonal choice can therefore make
   the source and aligned target signed sums jointly Gaussian while
   preserving the exact physical cochannel identity.
3. If a hard response makes the cochannel isometric, every such finite signed
   subspace lies in its multiplicative domain.  With a full-rank finite sign
   matrix this recovers the individual **aligned** cell responses, which were
   already in the multiplicative domain; it does not manufacture the
   independently rematched word array.
4. Passing from every fixed number of signs to address rank `N` is invalid.
   The uniform parity law on `{x: product_u x_u=1}` is pairwise independent,
   satisfies the quenched CLT in every fixed delocalized direction, and keeps
   one exact top Walsh constraint.  An invertible `N by N` Hadamard transform
   merely transports that constraint.  Thus no fixed-dimensional Gaussian
   conclusion can erase the disjoint-address endpoint isolated in R-478.

The strongest surviving frontier is a growing-rank, origin-specific theorem
which controls the top Walsh sector.  Such a theorem is not supplied here.

## 1. Abstract pairwise-independent array

For every `N`, let `(Omega_N,eta_N)` carry random variables

```text
X_(N,u):Omega_N -> X,             1<=u<=N,             (1.1)
```

such that every `X_(N,u)` has law `mu` and every two distinct variables have
law `mu tensor mu`.  No joint independence of three cells is assumed.  Let
`epsilon_(k,u)`, `1<=k<=K`, be iid fair signs, independent of `eta_N`.

Fix centered real `g_1,...,g_K in L-infinity(mu)` and define

```text
S_(N,k)^epsilon
 =N^(-1/2)sum_(u=1)^N epsilon_(k,u)g_k(X_(N,u)).       (1.2)
```

For `t=(t_1,...,t_K)` put

```text
phi_N(epsilon;t)
 =int exp(i sum_k t_k S_(N,k)^epsilon)deta_N,

gamma(t)=exp[-(1/2)sum_k t_k^2||g_k||_2^2].           (1.3)
```

### Theorem 1.1 (quenched coefficient concentration)

For every fixed `K`, bounded centered `g_1,...,g_K`, and `t in R^K`,

```text
E_epsilon |phi_N(epsilon;t)-gamma(t)|^2 ->0.          (1.4)
```

Hence there are deterministic sign matrices `epsilon^(N)` such that

```text
(S_(N,1)^(epsilon^(N)),...,S_(N,K)^(epsilon^(N)))
 => (||g_1||_2G_1,...,||g_K||_2G_K),                 (1.5)
```

where the `G_k` are independent standard Gaussians.

#### Proof

Conditioning first on the cell array gives

```text
E_epsilon phi_N(epsilon;t)
 =int product_(u,k)
    cos[t_kg_k(X_(N,u))/sqrt(N)]deta_N.               (1.6)
```

For fixed bounded `g_k` and fixed `t`, uniformly in the cell values,

```text
sum_(u,k) log cos[t_kg_k(X_u)/sqrt(N)]
 =-(1/(2N))sum_(u,k)t_k^2g_k(X_u)^2+O_(t,g)(N^(-1)). (1.7)
```

Pairwise cell independence implies

```text
Var_eta[N^(-1)sum_u g_k(X_u)^2]
 =N^(-1)Var_mu(g_k^2),                               (1.8)
```

and the analogous covariance estimate for different `k`.  Thus (1.6)
converges to `gamma(t)`.

For the coefficient second moment take two independent cell arrays `x,x'`:

```text
E_epsilon |phi_N(epsilon;t)|^2
 =int int product_(u,k)
   cos[t_k(g_k(x_u)-g_k(x'_u))/sqrt(N)]
      deta_N(x)deta_N(x').                            (1.9)
```

The pairs `(x_u,x'_u)` have common law `mu tensor mu` and are pairwise
independent as `u` varies.  Since `int g_kdmu=0`,

```text
int int(g_k(x)-g_k(x'))^2dmu(x)dmu(x')=2||g_k||_2^2. (1.10)
```

The same logarithmic expansion and the same pairwise variance calculation
therefore give

```text
E_epsilon |phi_N(epsilon;t)|^2
 ->exp[-sum_k t_k^2||g_k||_2^2]=|gamma(t)|^2.         (1.11)
```

Equations (1.6) and (1.11) prove (1.4).  Apply (1.4) on a countable dense
set of `t`, use a finite diagonal choice at stage `N`, and then use
equicontinuity of characteristic functions to obtain one deterministic
matrix with (1.5).  This is the Cramer--Wold theorem in quenched form.  QED.

### Remark 1.2 (why centering is essential)

If `int g dmu=m!=0`, then the conditional mean of the signed sum is

```text
mN^(-1/2)sum_u epsilon_u,                             (1.12)
```

which does not concentrate over the signs.  In (1.9) the squared difference
has mean `2 Var_mu(g)`, not `2||g||_2^2`.  R-475's warning is therefore
correct for arbitrary noncentered observables but unnecessarily strong on
the centered Koopman sector used in the hierarchy.

## 2. Common-word arrays and the physical cochannel

In the ordered complete-grid hierarchy let `W_d=[r]^d`, `N=r^d`, and let
`J_u` be the persistent cell maps.  Distinct persistent cells have product
law.  The same is true of two distinct common-word cells

```text
J_u^(tensor s)y,       u in W_d,                     (2.1)
```

on the `s` role product, for every centered top payload `y`.  Theorem 1.1
therefore applies verbatim both to

```text
A_d^(epsilon_k)f_k
 =N^(-1/2)sum_u epsilon_(k,u)J_uf_k                  (2.2)
```

and to

```text
B_d^(epsilon_k)y_k
 =N^(-1/2)sum_u epsilon_(k,u)J_u^(tensor s)y_k.       (2.3)
```

For every deterministic coefficient row the physical cochannel satisfies
the exact finite identity

```text
C_d A_d^(epsilon_k)f_k
 =B_d^(epsilon_k)(C_0f_k).                           (2.4)
```

Apply the second-moment argument simultaneously to the finite lists of
source and target marginal characteristic functions.  A union bound over
the two lists shows that, for every fixed `K`, one may choose a single
deterministic sign matrix for which all those Gaussian limits hold and
(2.4) remains exact.  No unproved joint cell law and no coefficient
randomness inside the dynamical system is used.

This improves the auxiliary annealed statement of R-475, but (2.4) still
uses one common address `u` in all target roles.  Independent role signs
produce the complete rematched statistic and a decoupled Gaussian chaos;
they do not satisfy (2.4).

## 3. Multiplicative-domain audit

Let `P:L2(nu)->L2(xi)` be a state-preserving positive unital operator.  If a
real bounded `f` satisfies `||Pf||_2=||f||_2`, Kadison's inequality gives

```text
P(f^2)-(Pf)^2>=0.                                    (3.1)
```

Its integral is zero, so equality holds almost surely.  Polarization shows
that if `P` is isometric on a real linear subspace `E`, then

```text
P(fg)=(Pf)(Pg),              f,g in E.               (3.2)
```

Suppose posterior hardening has supplied a nontrivial hard response on which
`C_0`, and hence every aligned cell response of `C_d`, is isometric.  If a
finite sign matrix has rank `K`, (3.2) places the span of its `K` signed sums
in the multiplicative domain.  If at one finite depth a square `N by N` sign
matrix is invertible, its span contains every individual cell response, so
(3.2) recovers the already known aligned identities

```text
C_d(J_uf J_vg)
 =(J_u^(tensor s)C_0f)(J_v^(tensor s)C_0g).           (3.3)
```

Equation (3.3) neither separates the `s` role addresses nor changes `u` into
an address tuple `(u_1,...,u_s)`.  The multiplicative domain is an algebra of
matched hyperedges.  Gaussianity of every fixed-dimensional signed subspace
does not enlarge it to the complete rematching frame.

## 4. Growing-rank and parity stress

Let `N>=3` and let `eta_N` be the uniform law on

```text
{x in {+1,-1}^N: product_(u=1)^N x_u=1}.             (4.1)
```

Every proper coordinate marginal is fair product; in particular the cells
are pairwise independent.  The only nonzero full centered Walsh coefficient
is

```text
int product_(u=1)^N x_udeta_N=1.                     (4.2)
```

Theorem 1.1 applies to (4.1), so every fixed number of randomly signed
normalized sums has a quenched iid Gaussian limit.  Nevertheless the entropy
is exactly `(N-1)log 2`, and (4.2) never decays.  If `H_N` is an invertible
Hadamard sign matrix, the vector of all `N` normalized signed sums is an
invertible linear image of `x`; it retains (4.2) exactly.  Fixed-dimensional
convergence cannot be promoted to convergence of the whole `N`-dimensional
law.

For the disjoint-edge sector of R-478, attach an independent sign `epsilon_u`
to each source address.  Every surviving monomial uses `2r` distinct
addresses and is therefore a squarefree Walsh monomial of degree `2r`.
Coefficient averaging kills it, and biased noise multiplies its all-plus
sum by the scalar `rho^(2r)`.  Neither fact bounds its value at the all-plus
coefficient vector: a single squarefree monomial already has random mean zero
and value one at all plus.  Hypercontractivity controls average coefficient
norms, not this distinguished evaluation, without an additional influence or
origin estimate.

Thus the quenched correction removes no address-rank quantifier.  It is a
fully rigorous deterministic Gaussianization theorem at every fixed rank,
while the first uncontrolled physical term remains exactly the growing
top-address sector.

## 5. Status

The proved lemma is strictly stronger than R-475's annealed CLT and is valid
for the literal complete-grid arrays of one `T`.  The remaining assertion
needed for multiple mixing would have to control a number of coefficient
directions comparable with the full physical address rank, or positively
turn aligned word addresses into independent role addresses.  The parity
model (4.1) shows that such a conclusion does not follow from pairwise cell
independence, quenched fixed-dimensional Gaussianity, invertible finite sign
changes, or multiplicative-domain identities alone.

The independent quantitative audit R-481 proves the scalar bound
`(81/4)t^4||h||_infinity^4/N`, gives almost-sure coefficient selection along
`N=r^d`, and identifies the sharp uniform partial-Hadamard regime `K=o(N)`.
It also proves, in the hard tensor-parity model, that even the sigma-algebra
of all aligned sketches captures only `N^(1-s)` of the rematched chaos
energy.  These refinements agree with every conclusion above.
