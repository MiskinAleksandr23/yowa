# R-529 — Cartesian CLT/Fock descent, projective attenuation, and the escaping tail

## 0. Scope and verdict

Let `r=s+1>=3`, and let `lambda` be an `r`-fold joining of copies of
`(X,mu,T)` such that every proper role marginal is the corresponding
product measure.  Mark role zero, disintegrate over the other `s` roles,
and let

```text
C:L2(mu)->L2(mu^s),
Cf=E_lambda(f(X_0)|X_1,...,X_s)                              (0.1)
```

be the target-to-remote cochannel.  If `lambda` is nonproduct, choose a
bounded centered real `f` with

```text
y=Cf!=0.                                                     (0.2)
```

This report asks whether all Cartesian powers can be coupled and
Gaussianized in one standard Fock factor in such a way that the same
nonzero response is forced into homogeneous chaoses of orders tending to
infinity, or into a zero coordinate-tail intersection.

The exact answer is as follows.

1. All finite Cartesian powers are projectively consistent and coexist in
   the one standard joining `lambda^Natural`.  If `lambda` is an
   off-diagonal cluster of one mixing `Z`-automorphism, then
   `lambda^Natural` retains that literal one-generator graph origin for the
   single mixing automorphism `T^tensor Natural`.

2. There is one standard joint Gaussian/Fock **law** for every countable
   family of source, common-row, individual-role, and complete-grid
   averages.  In this law the common response is

   ```text
   W_top(y),                                                  (0.3)
   ```

   an extra first-chaos Gaussian direction, whereas the complete-grid
   statistic is

   ```text
   I_s(y),                                                    (0.4)
   ```

   the decoupled homogeneous chaos of order `s` in the individual-role
   Gaussian fields.  The two variables are independent.  Moreover

   ```text
   E(W_0(f)|the full matched remote Gaussian field)=W_top(Cf), (0.5)
   ```

   so the original response identity survives in (0.3), not in (0.4).

3. At finite copy number `N`, the common and complete-grid embeddings have
   exact overlap

   ```text
   <B_Nz,D_Nw>=N^((1-s)/2)<z,w>.                              (0.6)
   ```

   Hence their squared distance at `z=w=y` tends to
   `2||y||_2^2`.  More strongly, the limiting laws in (0.3)--(0.4) have a
   strictly positive quadratic Wasserstein distance: the first is
   Gaussian, while every nonzero decoupled chaos of order `s>=2` has a
   strict fourth-moment gap.  Thus no coupling, projective or otherwise,
   can identify the two limits in `L2`.

4. The natural projective coupling itself attenuates.  For `M>=N`,

   ```text
   E(B_Mz|F_N)=(N/M)^(1/2)B_Nz,
   E(D_Mz|F_N)=(N/M)^(s/2)D_Nz.                              (0.7)
   ```

   Neither family has a probability-convergent unbounded subsequence in
   the fixed countable product.  Both converge weakly to zero in its
   `L2`, although their laws have nondegenerate limits.

5. In the tracial `L2` ultrapower, the classes `[B_Ny]` and `[D_Ny]` are
   nonzero and belong to every lifted coordinate-tail algebra.  On the
   ordinary countable product, the intersection of those tails is trivial.
   Thus

   ```text
   (intersection_K Tail_K)^omega
       != intersection_K (Tail_K)^omega.                      (0.8)
   ```

   The countably generated Gaussian algebra in the right side is standard
   as an abstract probability algebra, but it is an escaping factor of the
   ultrapower and is independent of the diagonal original system.  It is
   not an actual factor supplied by the CLT on `X^Natural`.

6. Repeating Cartesian complete-grid symmetrization does not raise the
   Wiener order.  Under the canonical flattening of an `M`-by-`N` array,

   ```text
   D_M^(block) D_N=D_(MN).                                    (0.9)
   ```

   Its Fock limit is still order `s`, not order `s^2`.  Iterated external
   Hilbert isometries may place *different* vectors in orders
   `s,s^2,...`; graph origin supplies no equality between those vectors.

7. A standard projective Gaussian tree can retain a normalized root in
   every deeper level.  Its tail is nontrivial (indeed the sigma-field of
   all descendants at any level already recovers every ancestor).  Thus
   taking a CLT first and a projective limit second does not restore a
   zero-tail argument; it constructs a different, dependent standard
   coupling with a nontrivial renormalization tail.

Hard and noisy parity realize all finite projection, overlap, fourth-law,
and semigroup formulas explicitly.  This route therefore yields a complete
standardness and limit-exchange audit.  Cartesian CLT/Fock symmetrization
does not give order descent: its proposed increasing-chaos identification
is false before any unresolved mixing theorem is invoked.

---

## 1. Proper-product response and the Cartesian projective system

Put

```text
H=L2_0(mu),             H_R=L2_0(mu^s).                       (1.1)
```

For `1<=j<=s`, let `E_j` integrate the `j`th remote coordinate.  The
remote Hoeffding-top space is

```text
K=intersection_(j=1)^s ker E_j
  =H tensor_2 ... tensor_2 H.                                (1.2)
```

Because the marginal on `{0} union J` is product for every
`J subsetneq [s]`, the tower property gives, for centered `f`,

```text
E(Cf|X_j,j in J)=0.                                          (1.3)
```

Consequently `y=Cf` belongs to `K`.  Conditional Jensen also gives
`||y||_infinity<=||f||_infinity`.

Take countably many iid copies of `lambda`, indexed by `ell in Natural`,
on

```text
Omega_lambda=(X^(s+1))^Natural,
Lambda=lambda^Natural.                                      (1.4)
```

On the remote marginal the coordinates

```text
X_(j,ell),       1<=j<=s, ell>=1,                             (1.5)
```

are mutually independent with law `mu`.  For `N>=1`, define

```text
A_Nf=N^(-1/2)sum_(ell<=N)f(X_(0,ell)),                        (1.6)

B_Nz=N^(-1/2)sum_(ell<=N)
       z(X_(1,ell),...,X_(s,ell)),                            (1.7)

G_(j,N)h=N^(-1/2)sum_(ell<=N)h(X_(j,ell)),                    (1.8)

D_Nz=N^(-s/2)sum_((ell_1,...,ell_s) in [N]^s)
       z(X_(1,ell_1),...,X_(s,ell_s)).                        (1.9)
```

The last definition is used for `z in K`.  Product disintegration gives
the exact cochannel identity

```text
E_Lambda(A_Nf|all remote coordinates)=B_NCf.                 (1.10)
```

Both `B_N:K->L2` and `D_N:K->L2` are isometries.  For `D_N`, after
expanding its squared norm, top centering makes a summand vanish whenever
one role uses two different copy indices.  Exactly the equal-index terms
remain.

The laws `lambda^N` form the ordinary projective family obtained by
forgetting the last copies, and (1.4) is its Kolmogorov extension.  The
normalized observables (1.6)--(1.9), however, are not projective random
variables.  Section 2 quantifies this distinction.

### 1.1 Literal graph origin

Suppose

```text
lambda_m=Law(x,T^(p_1(m))x,...,T^(p_s(m))x)->lambda            (1.11)
```

along a pairwise-separated row.  For each `N`,

```text
lambda_m^N
 =Law(x_vec,T_N^(p_1(m))x_vec,...,T_N^(p_s(m))x_vec),
       T_N=T^tensor N,
 ->lambda^N.                                                  (1.12)
```

Here `T_N` is the Cartesian power, not a time power.  On every finite
cylinder the same statement holds with `N=Natural`; hence

```text
lambda_m^Natural->lambda^Natural                              (1.13)
```

as joinings of the single standard automorphism
`T_infty=T^tensor Natural`.  If `T` is mixing, then `T_infty` is mixing:
first check cylinders using finite Cartesian products and then approximate
arbitrary measurable sets in symmetric difference.  Thus no origin tag is
lost in the results below.

---

## 2. Exact projective attenuation and failure of an actual CLT variable

Let

```text
F_N=sigma(X_(j,ell):1<=j<=s,1<=ell<=N).                       (2.1)
```

### Proposition 2.1 (projective conditional expectations)

For `M>=N`, centered `z in H_R`, and `w in K`,

```text
E(B_Mz|F_N)=(N/M)^(1/2)B_Nz,                                 (2.2)
E(D_Mw|F_N)=(N/M)^(s/2)D_Nw.                                 (2.3)
```

Consequently, for `z,w in K`,

```text
<B_Mz,B_Nw>=(N/M)^(1/2)<z,w>,                                (2.4)
<D_Mz,D_Nw>=(N/M)^(s/2)<z,w>.                                (2.5)
```

#### Proof

In (2.2), all row summands with index greater than `N` have conditional
mean zero.  In (2.3), a grid summand has conditional mean zero as soon as
one of its role indices is greater than `N`, because integrating that role
annihilates a top payload.  The remaining `N^s` terms have normalization
`M^(-s/2)`, which gives (2.3).  Pairing with the appropriate
`F_N`-measurable isometry gives (2.4)--(2.5).  QED

For `M>=N`, therefore,

```text
||B_Mz-B_Nz||_2^2
 =2(1-(N/M)^(1/2))||z||_2^2,                                 (2.6)

||D_Mz-D_Nz||_2^2
 =2(1-(N/M)^(s/2))||z||_2^2.                                 (2.7)
```

Every unbounded integer sequence contains pairs with `M/N` arbitrarily
large.  Hence neither family has an `L2`-convergent unbounded subsequence
when `z!=0`.

### Proposition 2.2 (weak zero, nondegenerate law, and no probability limit)

For every nonzero bounded centered `z`,

```text
B_Nz ->0 weakly in L2(Omega_lambda),                           (2.8)
```

while `Law(B_Nz)` converges to `N(0,||z||_2^2)`.  If `z in K`, then also

```text
D_Nz ->0 weakly in L2(Omega_lambda),                           (2.9)
```

while its law converges to the nondegenerate decoupled chaos `I_s(z)`.
Neither sequence has a probability-convergent unbounded subsequence.

#### Proof

For a fixed `K` and `F in L2(F_K)`, (2.2)--(2.3) show that the inner
products with `B_Nz` and `D_Nz` tend to zero.  The union of the finite
coordinate sigma-fields is dense in `L2`, and the two sequences have fixed
`L2` norm, proving (2.8)--(2.9).

The first distributional assertion is the scalar iid CLT.  The second is
proved in Section 3.  For the last assertion, suppose for example that
`B_(N_k)z` converged in probability.  For every finite permutation of the
iid row labels, `B_(N_k)z` is fixed once `N_k` contains the support of the
permutation.  Its probability limit would therefore be invariant under all
finite row permutations and hence constant by the Hewitt--Savage zero-one
law.  Its limiting Gaussian law is nondegenerate, a contradiction.  The
same argument for `D_Nz` uses the independent finite permutation groups in
the `s` roles.  QED

Thus the CLT provides a weak limit of laws, not a random variable obtained
as a limit inside the fixed standard Cartesian product.

---

## 3. One standard joint Gaussian/Fock law

The positive result of this route is a simultaneous standard realization
of all limiting laws.

Regard `H` in role `j` as the one-coordinate subspace

```text
H_j={h(x_j):h in H} subset H_R.                               (3.1)
```

The product remote law gives the orthogonal Hoeffding decomposition of
`H_R`; in particular,

```text
H_ind=H_1 direct-sum ... direct-sum H_s
```

is orthogonal to `K`.

Let `(W_0(f),W_R(z))`, `f in H`, `z in H_R`, be the centered jointly
Gaussian family with covariances

```text
E W_0(f)W_0(g)=<f,g>,
E W_R(z)W_R(w)=<z,w>,
E W_0(f)W_R(z)=<Cf,z>.                                      (3.2)
```

Positivity follows by realizing `H` and `H_R` as the corresponding
one-row subspaces of `L2(lambda)`.  Since the spaces are separable, this
Gaussian family is carried by a standard probability space.  Write

```text
W_j(h)=W_R(h(x_j)).                                           (3.3)
```

The `W_j` are independent isonormal processes on `H`.  For
`z in K=H^tensor_2 s`, define by Hilbert completion

```text
I_s(z) in the (1,...,1) decoupled homogeneous chaos          (3.4)
```

so that, on a finite tensor,

```text
I_s(h_1 tensor ... tensor h_s)=product_(j=1)^s W_j(h_j),
||I_s(z)||_2=||z||_2.                                        (3.5)
```

### Theorem 3.1 (simultaneous Fock limit)

For every finite, and hence every countable projectively interpreted,
family of bounded tests, the joint laws of

```text
(A_Nf, B_Nz, (G_(j,N)h), D_Nw)                               (3.6)
```

converge to the corresponding joint laws of

```text
(W_0(f), W_R(z), (W_j(h)), I_s(w)).                           (3.7)
```

For `y=Cf in K`,

```text
E(W_0(f)|sigma(W_R(z):z in H_R))=W_R(y),                     (3.8)

W_R(y) independent sigma(W_j(h):j<=s,h in H),                (3.9)

I_s(y) measurable with respect to that individual field.     (3.10)
```

#### Proof

The variables `(A_Nf,B_Nz,G_(j,N)h)` are normalized iid sums over the
common row label.  The multivariate CLT and (3.2) give their joint Gaussian
limit.  If

```text
w=sum_a c_a h_(1,a) tensor ... tensor h_(s,a)                 (3.11)
```

has finite tensor rank, then the identity

```text
D_Nw=sum_a c_a product_(j=1)^s G_(j,N)h_(j,a)                 (3.12)
```

and the continuous mapping theorem give (3.7).  Finite tensors are dense
in `K`, while `D_N` and `I_s` are `L2` isometries uniformly in `N`.
Approximation proves the assertion for arbitrary `w` and for countably many
tests by the usual diagonal finite-dimensional interpretation.

For a jointly Gaussian family, conditional expectation onto a Gaussian
field is orthogonal projection in the first chaos.  The last covariance in
(3.2) identifies that projection with `W_R(Cf)`, proving (3.8).
Equations (3.9)--(3.10) follow from the orthogonality `K perpendicular
H_ind` and Gaussian independence.  QED

The common response has not become an individual-role Fock observable.
It has become an extra Gaussian innovation in the matched-row Hilbert
space.

### 3.2 The strict law obstruction

For `0!=z in K` and `s>=2`, the decoupled-chaos fourth-moment inequality is

```text
E I_s(z)^4>3||z||_2^4.                                      (3.13)
```

This follows by conditioning successively on the independent isonormal
fields: the final conditional law is Gaussian with a nonconstant random
variance; equality in conditional Cauchy--Schwarz would force the
nonzero Hilbert tensor to vanish.  Equivalently, it is the strict
decoupled-chaos lemma proved by the Hilbert--Schmidt flattening argument.
In contrast,

```text
E W_R(z)^4=3||z||_2^4.                                      (3.14)
```

Hence the two laws are different.  For the bounded payloads used here,
both (3.6) sequences converge in the
quadratic Wasserstein metric: weak convergence holds by Theorem 3.1 and
the second moments are identically `||z||_2^2` (uniform fourth bounds give
uniform integrability).  Therefore

```text
delta_z:=W_2(Law(W_R(z)),Law(I_s(z)))>0,                      (3.15)

lim_N W_2(Law(B_Nz),Law(D_Nz))=delta_z.                       (3.16)
```

No change of coupling can make the two statistics asymptotically equal in
`L2`.

---

## 4. Exact common-versus-grid overlap and the full empirical sigma-field

### Proposition 4.1 (overlap)

For `z,w in K`,

```text
B_N^*D_N=N^((1-s)/2)I_K,                                    (4.1)
<B_Nz,D_Nw>=N^((1-s)/2)<z,w>.                               (4.2)
```

#### Proof

Expand (1.7) against (1.9).  A term can survive integration in role `j`
only when the common row index in `B_N` equals the `j`th grid index in
`D_N`.  Thus only the `N` constant grid tuples remain.  Their normalization
is `N^(-1/2-s/2)`, giving (4.2).  QED

In particular, with `beta_N=N^((1-s)/2)`,

```text
||B_Ny-D_Ny||_2^2=2(1-beta_N)||y||_2^2
  ->2||y||_2^2.                                             (4.3)
```

Let `S_N` be the sigma-field recording the empirical measure separately
in every remote role.  Equivalently, on a standard space it is generated
by `G_(j,N)h` for a countable determining family of bounded `h`.  Independent
permutation averaging in the roles gives the exact formula

```text
E(B_Ny|S_N)=beta_ND_Ny.                                     (4.4)
```

Thus

```text
dist(B_Ny,L2(S_N))^2=(1-beta_N^2)||y||_2^2
  ->||y||_2^2.                                              (4.5)
```

The limit individual Gaussian sigma-field contains every finite Wiener
chaos, not only the degree-`s` image (3.4).  Equation (3.9) says the common
response is independent of that entire sigma-field.  Increasing the
allowed polynomial degree therefore cannot recover it.

---

## 5. Cartesian iteration preserves, rather than raises, chaos order

Let

```text
E_N:H->L2_0(mu^N),
E_Nh=N^(-1/2)sum_(a=1)^N h(x_a).                              (5.1)
```

Then on the top tensor space

```text
D_N=E_N^tensor s.                                            (5.2)
```

Group `MN` coordinates as `M` blocks of `N` coordinates and use the
canonical flattening `[M] times [N]=[MN]`.  The empirical embeddings obey

```text
E_M^(block) E_N=E_(MN).                                      (5.3)
```

Therefore

```text
D_M^(block) D_N
 =(E_M^(block)E_N)^tensor s
 =D_(MN).                                                    (5.4)
```

Likewise, repeated common-row averaging gives `B_M^(block)B_N=B_(MN)`.
Thus a second Cartesian symmetrization increases the sample size and does
not replace an order-`s` Fock tensor by order `s^2`.

One can instead apply a new Gaussian functor to the whole old `L2` space.
Then `I_s(y)` becomes an index of a **new first-chaos field**.  There is no
canonical probability-space identity between that new first-chaos
variable and the old `I_s(y)`.  Alternatively, external Hilbert
isometries can be chosen to send `y` successively to chaoses of degrees
`s,s^2,...`.  Their images are different random variables.  In a single
fixed Fock grading the subspaces

```text
direct-sum_(q>=n) Chaos_q
```

do have zero intersection as `n->infinity`, but no nonzero common response
has been shown to belong to more than one of them.  Already the first
proposed equality

```text
W_R(y)=I_s(y)                                               (5.5)
```

is impossible by (3.13)--(3.14), and even arbitrary couplings are separated
by (3.15).

---

## 6. The actual tail and the ultrapower tail do not commute

Work on the remote iid array and put

```text
Tail_K=sigma(X_(j,ell):1<=j<=s,ell>K).                        (6.1)
```

Kolmogorov zero-one gives

```text
intersection_(K>=1)Tail_K={emptyset,Omega} modulo null sets. (6.2)
```

For fixed `K<N`, define tail-supported versions

```text
B_N^(>K)z=N^(-1/2)sum_(ell=K+1)^N
 z(X_(1,ell),...,X_(s,ell)),                                 (6.3)

D_N^(>K)z=N^(-s/2)sum_((ell_1,...,ell_s) in {K+1,...,N}^s)
 z(X_(1,ell_1),...,X_(s,ell_s)).                             (6.4)
```

Then

```text
||B_Nz-B_N^(>K)z||_2^2=(K/N)||z||_2^2->0,                    (6.5)

||D_Nz-D_N^(>K)z||_2^2
 =[1-(1-K/N)^s]||z||_2^2->0.                                (6.6)
```

The second identity uses the overlap of the full and restricted empirical
isometries.  Fix a nonprincipal ultrafilter `omega` and take the tracial
`L2` ultraproduct.  The classes

```text
b_z=[B_Nz]_omega,            d_z=[D_Nz]_omega                (6.7)
```

have norm `||z||_2`.  Equations (6.3)--(6.6) show that for every fixed
`K`,

```text
b_z,d_z in L2(Tail_K^omega).                                 (6.8)
```

Hence the intersection on the right side of

```text
(intersection_K Tail_K)^omega
   subsetneq intersection_K Tail_K^omega                     (6.9)
```

is nontrivial.  The normalized fluctuation has escaped every fixed finite
coordinate set before the ultralimit is taken.

### 6.1 The standard Gaussian algebra is not an actual factor

Choose countable dense test families and let `G_omega` be the separable
probability algebra generated in the ultraproduct by bounded functions of
all empirical classes in Theorem 3.1 and by their standard time translates.
It is isomorphic to a standard Gaussian/Fock probability algebra.  It is
invariant under the coordinatewise `T_infty` action because

```text
T_infty B_Nz=B_N(z circle T^(-1 tensor s)),                   (6.10)
```

and similarly for all other fields.

Nevertheless `G_omega` is independent of the diagonal copy of the
original countable product.  Indeed, let `F` be a bounded cylinder using
only the first `K` Cartesian coordinates.  Replace every empirical
statistic by its tail-supported version (6.3)--(6.4).  The replacement
error tends to zero in probability, while the tail-supported vector is
independent of `F`.  Theorem 3.1 then gives, for bounded continuous `Phi`,

```text
E[F Phi(empirical vector_N)]
 ->E[F] E[Phi(Fock limit)].                                  (6.11)
```

Approximation extends (6.11) to every bounded diagonal observable and
every bounded observable in `G_omega`.  If this nontrivial Gaussian algebra
were contained in the diagonal algebra, it would be independent of itself
and therefore trivial.  Thus it is a standard factor of an ultrapower, not
a factor of the original standard system produced by the CLT.

Literal one-`Z` graph origin in (1.11)--(1.13) is compatible with every
formula above.  It controls the joining limit at each fixed Cartesian
power; it does not turn the moving sequences (1.6)--(1.9) into diagonal
observables.  Interchanging those two statements is precisely the invalid
actual-factor step.

---

## 7. A standard projective Gaussian tree has a nontrivial tail

There is a second possible limit order: take the CLT at every finite tree
depth first and only then form the projective limit.  It also fails to give
a zero-tail contradiction, for a different exact reason.

Fix `b>=2` and a nonzero separable real Hilbert space `L`.  For every depth
`d`, take independent isonormal fields

```text
(W_v:L->L2)_(|v|=d),       v in [b]^d,                        (7.1)
```

and define ancestors by

```text
W_u(h)=b^(-(d-|u|)/2)sum_(v extends u, |v|=d)W_v(h).          (7.2)
```

At every fixed level the fields are iid isonormal.  The finite-tree laws
are projectively consistent, because the normalized average of `b`
independent isonormal fields is again isonormal.  Kolmogorov extension on
a countable basis of `L` yields one standard Gaussian probability space
carrying the infinite tree and satisfying

```text
W_empty(h)=b^(-d/2)sum_(|v|=d)W_v(h)                         (7.3)
```

for every `d`.

The root is therefore measurable from every level and from every
descendant tail.  In fact

```text
sigma(W_v:|v|>=d)
```

recovers every ancestor by finite sums, so it equals the full tree
sigma-field for every `d`.  Standardness alone does not make this tail
trivial: the descendant levels are linked by the deterministic smoothing
relations (7.2), not independent.

Finite versions of (7.2) are exactly what one obtains by averaging large
independent leaf blocks and taking the CLT at a fixed tree depth.  The
projective Gaussian tree is therefore a legitimate limit of all finite
CLT diagrams.  It is not the almost-sure or probability limit of normalized
sums in one fixed iid leaf sequence, which Proposition 2.2 excludes.  The
two orders of limits are different:

```text
fixed iid product -> depth infinity:       no nonzero CLT variable;
CLT at each finite depth -> projective limit: nontrivial Gaussian tail.
                                                                    (7.4)
```

Neither order places a nonzero response in a tail already known to be
zero.

---

## 8. Hard and noisy parity stress

Let `R_1,...,R_s` be independent fair signs, let `E` be an independent
sign with `E E=rho`, `0<|rho|<=1`, and put

```text
X_0=E product_(j=1)^s R_j.                                  (8.1)
```

Every proper role marginal is product.  For `f(x)=x`,

```text
y(R_1,...,R_s)=Cf=rho product_(j=1)^sR_j.                    (8.2)
```

In `N` Cartesian copies write

```text
Z_(j,N)=N^(-1/2)sum_(ell<=N)R_(j,ell).                        (8.3)
```

Then

```text
B_Ny=rho N^(-1/2)sum_(ell<=N)product_jR_(j,ell),              (8.4)
D_Ny=rho product_(j=1)^s Z_(j,N).                             (8.5)
```

All identities are explicit:

```text
E(B_Ny|S_N)=N^((1-s)/2)D_Ny,                                 (8.6)
<B_Ny,D_Ny>=N^((1-s)/2)rho^2,                                (8.7)

E(B_Ny)^4=rho^4(3-2/N),                                     (8.8)
E(D_Ny)^4=rho^4(3-2/N)^s.                                   (8.9)
```

Thus the joint Fock limit is

```text
(rho G_0, rho product_(j=1)^sG_j),                           (8.10)
```

where all displayed Gaussians are independent.  Hard parity is `rho=1`;
noisy parity is `0<|rho|<1`.  Reblocking gives (5.4) exactly, so iterating
Cartesian powers never changes the second variable from order `s` to
order `s^2`.

This probability model is not asserted to be an off-diagonal cluster of a
mixing automorphism.  Its role is narrower: it realizes every formal input
used by a Cartesian projective/CLT/Fock identification except an additional
origin property, while an arbitrary hypothetical off-diagonal PI cluster
already satisfies Sections 1--7 verbatim.  Therefore any successful use of
one-generator origin must supply new information not invariant under the
Cartesian constructions above.

---

## 9. Quantifier, standardness, and circularity audit

1. The countable product is standard, and graph origin is checked first on
   each finite cylinder.  No `Z^d` action or noninvertible system is used.
2. The integer time row is unchanged by Cartesian copying.  Negative and
   interlaced times cause no change in (1.11)--(1.13).
3. Every cochannel identity is exact at fixed `N`.  The limit `N->infinity`
   is a copy-number limit of moving observables and is never substituted for
   a fixed-set mixing limit.
4. The full individual empirical sigma-field, rather than only a finite
   polynomial algebra, is handled by (4.4)--(4.5).
5. The Fock realization is standard but external to the original system;
   Section 6 proves this by independence, not merely by observing that CLT
   convergence is weak.
6. The coordinate-tail intersection is trivial before the ultralimit and
   nontrivial after lifting the tails separately.  Equation (6.9) records
   the exact failed exchange of intersection and ultralimit.
7. The projective Gaussian tree is also standard.  Its tail is nontrivial,
   so no standardness-based zero-one law applies to its dependent levels.
8. The proposed increasing-chaos step is not a missing technical lemma.
   The canonical Cartesian iteration obeys the contrary identity (5.4),
   and identifying the first two purported levels contradicts the strict
   fourth-law (3.13)--(3.14).

## 10. Mechanism registry

- **Family.** Cartesian symmetrization, empirical CLT, Gaussian/Fock
  response, and coordinate-tail descent.
- **Precise proposed mechanism.** Preserve a PI off-diagonal defect in all
  Cartesian powers, take simultaneous empirical CLT limits, identify the
  common response with successively rematched homogeneous chaoses, and use
  the zero intersection of high Wiener chaoses or iid coordinate tails.
- **Strongest proved theorem.** Theorem 3.1 gives the full standard joint
  Fock law and the exact limiting Gaussian cochannel; Propositions 2.1 and
  4.1 give all projective and common/grid overlaps; Sections 5--7 give the
  semigroup, actual-factor, ultrapower-tail, and projective-tree audits.
- **Exact failed step.** The common response `W_R(y)` and complete-grid
  image `I_s(y)` are distinct independent variables with different laws.
  Repetition gives `D_M D_N=D_(MN)`, not growing chaos order.  On the fixed
  product there is no nonzero CLT limit; in the ultrapower or projective
  Gaussian coupling the relevant tail is nontrivial.
- **Strength classification.** A norm-one positive identification of the
  two variables is not merely unproved; it is incompatible with (3.13),
  (4.3), and (4.4).  A different origin-sensitive statistic would be
  required.  Proving directly that graph origin forbids the initial
  nonzero `y` is the original conjecture-strength endpoint, not progress
  supplied by Cartesian CLT.
- **Concrete tests.** Hard parity, noisy parity, arbitrary nonzero
  Hilbert-top payloads, finite- and infinite-rank tensors, the natural
  increasing-prefix coupling, the ultrapower tail, and the standard
  Gaussian smoothing tree.
- **Remaining adversarial objection.** One-generator origin may possess an
  additional property not stable under arbitrary PI joinings.  Sections
  1.1 and 6.1 show that the usual product-stable graph tag alone does not
  upgrade the Fock law to an actual factor or change any exact attenuation
  coefficient.

**Status.** Completed.  This is a rigorous no-go theorem for the specified
Cartesian CLT/Fock tail mechanism, not a counterexample to multiple mixing
and not an order-descent proof.
