# Independent adversarial audit of R-679

Date: 2026-07-16 UTC.

Audited files:

* `correspondence_fusion_r679.md`;
* `verify_r679_correspondence_fusion.py`.

Registry comparisons were restricted to the entries expressly cited by
R-679: R-014, R-077, R-117, R-374, R-390, R-405, and R-605.  Neither
`registry.md` nor `RESERVATIONS.md` was edited.  The independent checker is
`verify_audit_r679_fusion.py`.

## 0. Verdict

**Accept the mathematical result at its stated strength.**

The marked ultrapower embedding, including its faithfulness and signed
covariance, is correct for an arbitrary ordinary weak off-diagonal cluster.
The relative `D=L(Z)` Connes-fusion normal form is correct.  The proper-face
Jones projections obey the claimed Boolean law, and the full-face map is
indeed the identity on one common algebraic Fourier core from the product
crossed-product `L2` space to the joining crossed-product `L2` space.  Its
closability criterion is exactly

```text
lambda << mu^r.
```

For a diagonal-invariant joining of a mixing transformation this is
equivalent to `lambda=mu^r`, including the mixed case
`lambda=c mu^r+(1-c)sigma`.  The moving-vector diagonal and the final
target-equivalence claim have the right quantifiers.  None of these facts
proves the missing order descent, and the report does not claim otherwise.

No theorem statement needs mathematical repair.  The two local exposition
repairs identified in the first audit pass have now been applied and are
accepted:

1. Formula (1.2) now uses the type-correct point map
   `x |-> (T^(n_0(m))x,...,T^(n_(r-1)(m))x)`.  Equivalently, its moments are

   ```text
   integral product_i a_i(x_i) d lambda_m
     =tau_A(product_i alpha^(n_i(m))(a_i)).
   ```

2. Before (5.2), the report now states the finite-tensor null-relation
   lemma: the canonical product-measure map

   ```text
   A algebraic_tensor ... algebraic_tensor A -> L0(mu^r)
   ```

   is injective.  Consequently, a finite rectangle sum which is zero
   `mu^r`-almost everywhere is sent to zero by every coupling representation
   with coordinate marginals `mu`.  The repaired paragraph correctly notes
   that a singular `lambda` may impose additional relations (a diagonal
   joining is the basic example); such an additional target kernel does not
   make the map from the product core ambiguous.

These were notation/proof-clarity repairs, not changes to the result.

## 1. Cluster extraction and the marked ultrapower

Let `nu=mu^r`.  Common translation by `-n_0(m)` leaves each graph law
unchanged, so normalization to `n_0(m)=0` is valid even when the original
integers have mixed signs.  Pairwise separation is also unchanged.

On a standard probability space, choose a countable generating algebra and
diagonalize the graph laws on its rectangle products.  Approximation of a
bounded `a_i` in `L2(mu)`, followed by the uniform telescoping estimate,
extends convergence to every fixed bounded rectangle.  Thus an ordinary
cluster `lambda` gives, for every finite coordinate polynomial `F`,

```text
lim_m integral F(T^(n_0(m))x,...,T^(n_(r-1)(m))x) dmu(x)
  =integral F d lambda.                                      (1.1)
```

This is ordinary convergence; the ultrafilter only packages the already
selected limit.

In the tracial ultrapower put

```text
v_i=(u^(n_i(m)))_omega,
pi_i(a)=(alpha^(n_i(m))(a))_omega.
```

Every `v_i` is a unitary in `D^omega`, including for negative `n_i(m)`, and

```text
pi_i(a)=v_i a v_i^*,
u pi_i(a)u^*=pi_i(alpha(a)).                              (1.2)
```

The powers commute with the constant `u` and with one another.  Therefore

```text
v_ij=v_i^*v_j=(u^(n_j(m)-n_i(m)))_omega,
v_ij v_jk=v_ik                                             (1.3)
```

holds coordinatewise, not merely in trace or in a limit.

The joint trace identity (1.1) makes the coordinate polynomial map an
`L2` isometry from `L2(lambda)` into `L2(A^omega)`.  Conditional expectations
onto finite rectangle algebras provide uniformly bounded `L2`
approximations to every element of `L-infinity(lambda)`.  Hence the map
extends to a trace-preserving normal star isomorphism onto
`B_lambda=W^*(pi_i(A))`.  Trace preservation gives faithfulness: a positive
element with zero image has zero faithful trace.

The constant `u` implements the diagonal action on `B_lambda`.  For a finite
Fourier sum the integrated representation satisfies

```text
||sum_k pi(b_k)u^k||_2^2=sum_k||b_k||_(L2(lambda))^2.       (1.4)
```

Indeed, each representative of `pi(b_k)` lies in `A`, and every nonzero
constant Fourier degree has trace zero in `M`.  Equation (1.4) proves both
faithfulness and normal trace preservation of `Psi`; it does not require the
hypermonomials themselves to lie in the smaller standard crossed product.
Since `v_i` commutes with `u`, the restriction to the `i`th coordinate copy
is exactly `Ad(v_i)` on all of `M`.

The coordinatewise maps `E_D` descend to the trace-preserving expectation
`E_(D^omega):M^omega->D^omega` because they are `L2` contractions.  For
`x_l=a_lu^(k_l)` and `q_l=sum_(h<l)k_h`, direct multiplication gives

```text
product_l iota_(i_l)(x_l)
 =[product_l alpha^(n_(i_l)(m)+q_l)(a_l)]_omega
   u^(sum_l k_l).                                          (1.5)
```

The plus sign in `n_(i_l)(m)+q_l` agrees with
`u a u^*=alpha(a)`.  Fixed prefix offsets preserve pairwise escape for an
arbitrarily signed row.  Lower-order mixing then gives (3.2).  Finite
Fourier approximation with uniform operator bounds extends the identity
from monomials to arbitrary fixed `x_l in M`.  Repeated roles are correctly
excluded.

## 2. Relative Connes fusion and the Jones Boolean law

For `H={}_D L2(M)_D`, every algebraic fusion tensor can be balanced into

```text
a_1 tensor_D ... tensor_D a_s u^k,       a_j in A.         (2.1)
```

The recursive `D`-valued inner product is

```text
<a_1 tensor ... tensor a_su^k,
 b_1 tensor ... tensor b_su^l>
 =1_(k=l) product_j tau_A(a_j^*b_j).                       (2.2)
```

In the product diagonal crossed product, the ordered multiplication image
has exactly (2.2) as its trace inner product.  Rectangle Fourier monomials
are dense, so `Gamma_s` is onto and isometric.  The order of the displayed
legs matters, as R-679 says; reassociation does not, because all parenthesized
maps agree with the same algebraic product.

For a proper role set `J`, its marginal is product by the least-order
hypothesis.  The restriction of `Psi` therefore identifies `M_J` with the
product diagonal crossed product on those roles, and `W_J` is a unitary.

If `I union J` is proper, the coefficientwise expectations in that product
crossed product integrate precisely the coordinates outside `I` or `J`.
They commute and compose to the expectation onto `I intersection J`.  The
ambient projection causes no extra issue: for `x in M_(I union J)`, the
expectation from `M^omega` to `M_I` equals the internal expectation, by its
trace characterization.  Hence, for arbitrary `xi in L2(M^omega)`,

```text
e_Ie_Jxi=e_(I intersection J)e_Jxi=e_(I intersection J)xi. (2.3)
```

Thus the Boolean law and singleton conjugacy are correct.  Possible extra
ultrapower elements outside the generated face algebra do not change (2.3).

For `R={1,...,r-1}`, relative independence of `M_0` and `M_R` over `D` is
equivalent, in the zero Fourier corner, to independence of the anchor from
the remote coordinates.  Since the remote marginal is product, this is
equivalent to `lambda=nu`.  Also `e_D<=e_0,e_R`, so

```text
Delta_R=e_Re_0e_R-e_D=e_R(e_0-e_D)e_R>=0,              (2.4)
<xi,Delta_Rxi>=||(e_0-e_D)e_Rxi||_2^2.
```

No commutation of the two top projections is assumed.  The finite soft
parity audit in the independent checker finds exactly one nonzero top
eigenvalue `rho^2`, while every proper-union Boolean identity remains exact.

## 3. The full-face operator

Let `A_alg` be the image of the algebraic tensor product of the coordinate
copies of `A`.  Besides independence of coordinate representatives, one
needs the following elementary fact.  If

```text
F=sum_(j=1)^N a_(0,j)(x_0)...a_(r-1,j)(x_(r-1))
```

is zero `nu`-almost everywhere, then its algebraic tensor is zero.  To see
this for two factors, first choose a linearly independent spanning family
among the first-factor functions; Fubini then forces every second-factor
coefficient to vanish almost everywhere.  Induction proves the statement
for `r` factors.  After removing null sets in the individual coordinates,
`F` therefore vanishes on a product of conull sets, which has full measure
for every joining with marginals `mu`.  This proves that `J_lambda` is
well-defined on the stated common core even when `lambda` is singular.

Balancing all Fourier powers to the final Connes-fusion leg identifies that
core with

```text
scrC={sum_k F_kw^k:F_k in A_alg, finitely many k}.          (3.1)
```

Under `Gamma_r` on the source and `Psi` on the target, algebraic
multiplication of the `r` coordinate copies is exactly

```text
J_lambda: scrC subset L2(N_nu) -> L2(N_lambda),
J_lambda(sum_kF_kw^k)=sum_kF_kw^k.                         (3.2)
```

This is the precise full-face operator.  No bounded map or weak limit of
finite-stage multiplication maps is smuggled into its definition.

## 4. Closability and invariant absolute continuity

Fourier sectors are orthogonal on both sides of (3.2), so it suffices to
audit the zero sector.

If `lambda=h nu`, the isometry

```text
U:L2(lambda)->L2(nu),       Uf=sqrt(h)f
```

turns `J_lambda` into the restriction of the closed multiplication operator
`M_(sqrt(h))`.  This proves closability even when `h` is unbounded.  In fact,
the rectangle algebra is dense in
`L2((1+h)nu)=L2(nu+lambda)`, so it is a graph core and the closure is the
full multiplication operator.  Taking the Hilbert direct sum over Fourier
degrees gives the closure of (3.2).

Conversely, let `lambda=hnu+lambda_s` with nonzero singular part and choose
a carrier `S` with `nu(S)=0` and
`lambda_s(S)=lambda_s(X^r)`.  Rectangle-simple functions are dense in
`L2(nu+lambda)`, and finite-algebra conditional expectations followed by
clipping give `0<=F_q<=1` with

```text
F_q -> 1_S in L2(nu+lambda).                              (4.1)
```

Therefore `F_q->0` in `L2(nu)` while
`J_lambda F_q->1_S!=0` in `L2(lambda)`.  This is precisely a failure of
closability, already in Fourier degree zero.  Hence

```text
J_lambda closable  iff  lambda << nu.                     (4.2)
```

Now suppose `lambda` is invariant under the diagonal action and `T` is
mixing.  The product action on `(X^r,nu)` is ergodic.  Uniqueness of the
Lebesgue decomposition makes both components invariant, so the density
`h` is invariant and hence constant, say `c`.  Thus

```text
lambda=c nu+(1-c)sigma,       sigma perpendicular nu.     (4.3)
```

This argument does not assume `lambda` itself is ergodic.  It follows that
`lambda<<nu` exactly when `c=1`, namely when `lambda=nu`.  The mixed range
`0<c<1` is therefore covered, not silently collapsed to the purely singular
case.

## 5. Explicit counterstress models

### 5.1 Finite absolutely-continuous PI laws

On the finite sign cube let

```text
lambda_rho(x)=2^(-r)(1+rho product_i x_i),   |rho|<=1.    (5.1)
```

Every proper marginal is uniform and the top moment is `rho`.  Relative to
the uniform product measure,

```text
d lambda_rho/d nu=1+rho product_i x_i.                  (5.2)
```

Thus even hard parity (`|rho|=1`) is absolutely continuous on this finite
space, and `J` is bounded with norm `sqrt(1+|rho|)`.  This is not a
counterexample to (5.6): a finite identity action is not a mixing action
with ergodic Cartesian powers.  It is an exact countermodel to any attempted
proof of `AC=>product` which omits invariance plus product-action ergodicity.

The weighted conditional-expectation matrices also give

```text
P_I P_J=P_(I intersection J)       (I union J proper),
Delta_R^2=rho^2 Delta_R,
rank(Delta_R)=1                    (rho!=0).             (5.3)
```

Consequently positivity, CP, associativity, and the proper Jones faces do
not force the top coefficient to vanish.

### 5.2 Stationary singular and mixed PI laws

Take iid `F_2^(r-1)` variables independently at every time, and use the
`r` forms consisting of the coordinate bits and their sum.  This produces
an invariant joining `sigma` of `r` copies of the fair Bernoulli shift.
Every proper collection of coordinate processes is product.  If `S_L` is
the event that the first `L` timewise parity equations hold, then

```text
nu(S_L)=2^(-L),        sigma(S_L)=1.                    (5.4)
```

The decreasing intersection is a `nu`-null, `sigma`-conull carrier, so
`sigma perpendicular nu`.  For every `0<=c<1`,

```text
lambda_c=c nu+(1-c)sigma                              (5.5)
```

is invariant and has all proper marginals product, with exactly the mixed
Lebesgue decomposition in (4.3).  The cylinder vectors give

```text
||1_(S_L)||_(L2(nu))^2=2^(-L),
||1_(S_L)||_(L2(lambda_c))^2=(1-c)+c2^(-L).             (5.6)
```

This is an explicit mixed-AC/singular nonclosability sequence.  It also
shows why the static and stationary abstract PI tests are compatible with
all of R-679's conclusions: the stationary law lacks the marked
off-diagonal monomial provenance.

### 5.3 Literal moving Bernoulli graph vectors

At one signed graph stage, choose `L(r-1)` independent target Bernoulli
sites.  The first `r-1` role readers select one target per parity equation,
and the last role reader selects their product; translate each reader back
by its role time.  After graph substitution every one of the `L` parity
equations is an identity.  Under the product role law the equations are
independent.  The corresponding rectangle-simple event therefore has

```text
product L2 norm=2^(-L/2),       graph-stage L2 norm=1.    (5.7)
```

This works for negative and interlaced role times.  The readers move with
the tuple and with `L`, so it is not a fixed-observable counterexample to
Bernoulli multiple mixing.  It sharply rules out a uniform boundedness
argument for the finite-stage multiplication maps, even when their ordinary
cluster is product.

## 6. The cluster escape and its quantifiers

For (4.3), let `s=1-c>0` and take the functions in (4.1).  Faithfulness of
`Psi` gives

```text
m_lambda(F_q)->Psi(1_S),       ||Psi(1_S)||_2=sqrt(s).   (6.1)
```

For fixed `q`, `|F_q|^2` is a rectangle-simple test, so ordinary graph-law
convergence yields

```text
||m_m(F_q)||_2^2 -> ||F_q||_(L2(lambda))^2.             (6.2)
```

Choose increasing thresholds `M_q` after which the left side of (6.2) is
within a prescribed error of its limit, and put
`q(m)=max{q:M_q<=m}` after making `M_q` strictly increasing.  Then
`q(m)->infinity`, the product norms tend to zero, and eventually the graph
norms are at least `sqrt(s)/2`.  This is the standard slow diagonal; it does
not interchange the `q` and `m` limits.  The primary report's liminf claim
is therefore valid.

The tuple-fitted vectors in (5.7) and the cluster-carrier diagonal are
logically different stresses.  The former exist at every Bernoulli graph
stage but need not converge from a fixed carrier.  The latter follow from a
hypothetical nonproduct ordinary cluster by first fixing `q`, taking the
graph limit, and only then diagonalizing.  R-679 keeps this distinction.

## 7. Prior-art and novelty audit

The registry comparisons support the report's scope classification.

* R-014 supplies fixed crossed-product coefficients and the monothetic
  mixing-masa boundary, not the simultaneous multi-copy embedding or Jones
  diagram.
* R-077 already proves generic raw `D`-fusion multiplication nonclosable and
  paired graph fusion discontinuous.  R-679 does not claim that generic
  obstruction as new.  Its addition is the cluster-specific operator
  (3.2), its exact measure-class criterion, and its placement in the marked
  simplex.
* R-117 already supplies the invariant product-plus-singular decomposition.
  R-679 correctly imports it and adds the exact operator-domain consequence.
* R-374 already supplies the arbitrary-signed crossed word and warns that
  moving outer coefficients prevent iteration.  Equation (1.5) is a
  compatible simultaneous-copy organization, not a renamed mixing-masa
  estimate.
* R-390 already shows that coassociativity and an antipode do not create a
  positive counit for soft parity.  R-679 makes no counit claim.
* R-405 already isolates a common-label/product-label singular comparison,
  conditionally on its stated abstract full-space hypothesis.  It does not
  construct the present graph-row crossed-product embedding.
* R-605 is the closest overlap: it has the anchor/remote algebras in
  `A^omega`, the Bayes CP pair, multiplicative domains, hyperpower
  implementers, and the synchronized singular multiplication boundary.  It
  does not register the faithful full crossed-product embedding, every
  coordinate crossed product as a simultaneous monomial-inner conjugate,
  the square-free `D`-word identity, the canonical `D`-fusion normal form,
  or the complete proper-face Boolean Jones family.

Relative to those entries, the new package is accurately described.  It is
a new provenance/boundary theorem, not a new proof that raw multiplication
can be nonclosable.

## 8. Target equivalence

For any ordinary graph cluster, not only a least-order one, (4.2) and
diagonal product ergodicity give

```text
full-face map closable  iff  cluster is product.          (8.1)
```

If every separated row has only closable ordinary cluster boundaries, every
cluster is product.  Compact metrizability of the joining space then forces
the whole graph-law sequence to converge to product, which is mixing of
that order.  Starting from order two and applying this at each least failed
order yields all finite orders.  Conversely, all-order mixing makes every
cluster product and the map an isometry.  Thus the unresolved assertion
(9.1) is exactly target-equivalent, as the report says; it is not a weaker
operator lemma.

## 9. Checker audit and reproducibility

The primary checker passes and its frozen ledger hash agrees with the
report.  It correctly tests hard/soft parity, hard Jones matrices, signed
Walsh compilation, fixed-reader separation, prefix offsets, hard singular
escape, and a finite Laurent-domain sample.

The independent checker adds:

1. exact finite cyclic crossed-product multiplication for negative and
   positive exponents, common translations, covariance, prefix offsets, and
   zero holonomy;
2. weighted soft-parity conditional-expectation matrices, all proper Boolean
   Jones products, and the exact rank-one `rho^2` top defect;
3. finite AC nonproduct parity, guarding the ergodicity hypothesis;
4. stationary hard-parity rank ledgers and every mixed weight
   `c in {0,1/3,3/4,1}` through block length sixteen;
5. signed tuple-fitted Bernoulli graph events with vanishing product norm and
   graph norm one;
6. the fixed-`q`/slow-diagonal quantifier pattern; and
7. the Fourier `L2` isometry underlying faithfulness of `Psi`.

Run:

```text
python3 verify_r679_correspondence_fusion.py
python3 verify_audit_r679_fusion.py
```

Frozen audited-input SHA-256 values at this audit were:

```text
correspondence_fusion_r679.md (post-repair)
  b0fca46ee8f06e9d59131da9db2c178fd8eac034a4166b79a780541ad363c945
verify_r679_correspondence_fusion.py
  72930f4ba8ec95010cbcc4176e70aadb801a7d2bb3bde15cd2d035512dd50ab6
```

The primary deterministic ledger SHA-256 is

```text
116961f5df1299e12dc47135921448d62eb99518e81893f1aa3ab94e35152773
```

The independent checker prints its own source and ledger hashes.  The audit
Markdown hash is reported externally after final freeze to avoid
self-reference.
