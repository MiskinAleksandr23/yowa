# R-247: least-order cumulants, transient spikes, and the absence of connected descent

## 0. Scope and verdict

Let `(X,mu,T)` be an invertible probability-preserving system which is
mixing of every order `<r`, where `r>=3`.  Let
`f_0,...,f_(r-1)` be fixed bounded real finite-alphabet observables.  After
centering and ordering an arbitrary pairwise-separated row, write

```text
n_(0,m)=0,
min_(i!=j)|n_(i,m)-n_(j,m)| -> infinity.                        (1)
```

Assume that the order-`r` correlation stays nonzero along this row.  The
proposed mechanism is to replace that correlation by the top joint
cumulant/Ursell function, use stationarity, positivity, finite differences,
and cumulant-of-products identities, and force a lower cumulant, a bad IP
family, or a fixed spectral obstruction.

The exact outcome is as follows.

1. Centering is legitimate, and the bad moment differs from the top
   cumulant by `o(1)`.  Every proper separated cumulant tends to zero.  In a
   cluster law with product proper marginals the top moment and top cumulant
   agree exactly.
2. Cumulants obey exact Möbius, stationarity, multilinearity,
   finite-difference, and indecomposable-partition product formulas.  The
   resulting order-`>2` cumulant arrays are not positive-definite kernels.
   Gram positivity applies to moments of row monomials; after the
   product-cumulant expansion its energy may sit entirely in connected
   cumulants of the same or larger total degree.
3. A least-order spike does force one genuine fixed spectral object: a weak
   limit `V` of the remote `(r-1)`-fold products has
   `<f_0,V>!=0`, and

   ```text
   mu_V <= mu_(f_1)*...*mu_(f_(r-1)).                           (2)
   ```

   Thus the anchor spectrum overlaps the remote convolution.  This is a
   spectral shadow of the weak remote product, not a polyspectral measure
   representing the full cumulant function, and it gives no two-point
   coefficient when the spectral types already overlap.
4. The bad top-cumulant level set contains no proper separated IP set.
   Along the WAP/ultrafilter product a nonzero bad cluster is a transient:
   its square is product and has zero top cumulant.  An arbitrary sparse bad
   sequence need not approach an idempotent, so there is no contradiction.
5. The one genuinely origin-specific sign identity is Frobenius/Walsh
   squaring.  It writes a doubled row check as a product of translated
   original checks.  The primitive noisy recurrence makes those checks iid,
   so the coefficient attenuates from `rho` to `rho^r` (to `rho^3` for the
   mandatory trinomial model) rather than descending to a lower cumulant.

Abstract noisy parity, iid Walsh hypergraphs, finite-range primitive models,
and regenerative Bernoulli chirps realize all of the proposed local
positivity and cumulant patterns while missing exactly the infinite common
one-`Z`-orbit bad sequence.  No multiple-mixing counterexample is claimed.

## 1. Centering at a least failed order

Start with bounded finite-alphabet observables `g_i`.  Expanding

```text
g_i = int g_i dmu + f_i,
int f_i dmu=0,                                                  (3)
```

expresses the order-`r` defect as a sum over subsets of roles.  Every
nonempty proper subset has size `<r` and its times remain separated, so its
centered correlation tends to zero by the lower mixing hypotheses.  The
constant term is the product limit.  Therefore a failure has a subsequence
and centered `f_i` for which

```text
M_m:=int product_(i=0)^(r-1) U^(n_(i,m))f_i dmu -> rho != 0.    (4)
```

This reduction handles different alphabets and different role functions;
it does not assume a homogeneous observable.

For a nonempty role set `A`, put

```text
m_m(A)=int product_(i in A)U^(n_(i,m))f_i dmu.                  (5)
```

Then

```text
m_m({i})=0,
m_m(A)->0 for every nonempty proper A subsetneq [r].            (6)
```

Here `[r]={0,...,r-1}`.

## 2. Möbius partition identities

Let `Pi(A)` be the lattice of set partitions of `A`.  For random variables
`X_i`, define

```text
kappa(X_i:i in A)
 =sum_(pi in Pi(A)) mu(pi) product_(B in pi) E product_(i in B)X_i,
mu(pi)=(-1)^(|pi|-1)(|pi|-1)!.                                 (7)
```

Möbius inversion gives the exact inverse formula

```text
E product_(i in A)X_i
 =sum_(pi in Pi(A)) product_(B in pi) kappa(X_i:i in B).        (8)
```

For the translated row, write `K_m(A)` for (7).  The one-block term in (7)
is `m_m(A)`.  Every other partition of `[r]` consists of proper blocks, so
(6) yields

```text
K_m([r])-M_m ->0,
K_m([r])->rho.                                                  (9)
```

More quantitatively, if

```text
epsilon_m=max_(empty!=A proper subset [r]) |m_m(A)|,
L=max_i max(1,||f_i||_infinity),                                (10)
```

then the finite partition sum gives

```text
|K_m([r])-M_m| <= C_r L^r epsilon_m,                            (11)
```

for a constant depending only on `r`.  No limiting interchange is hidden
here.

If a row law converges to `nu`, every proper marginal of `nu` is product.
For centered coordinate observables all proper block moments in (7) vanish
exactly, hence

```text
kappa_nu(f_0,...,f_(r-1))=int product_i f_i dnu=rho.            (12)
```

Thus cumulants isolate the pure top interaction correctly.  Isolation is
not annihilation.

## 3. Stationarity and finite differences

For labeled roles define on `Z^r`

```text
K(n_0,...,n_(r-1))
 =kappa(U^(n_0)f_0,...,U^(n_(r-1))f_(r-1)).                    (13)
```

Stationarity is the exact diagonal identity

```text
K(n_0+t,...,n_(r-1)+t)=K(n_0,...,n_(r-1)).                     (14)
```

Cumulants are symmetric under simultaneous permutation of the labeled
pairs `(f_i,n_i)`, but not under a permutation of time coordinates while
the functions are held fixed.

Multilinearity gives every finite-difference identity.  If

```text
Delta_h^(j)K(n)=K(...,n_j+h,...)-K(...,n_j,...),                (15)
```

then

```text
Delta_h^(j)K(n)
 =kappa(...,U^(n_j)(U^h-I)f_j,...).                            (16)
```

For distinct roles `J`,

```text
product_(j in J)Delta_(h_j)^(j)K
 =kappa(g_0,...,g_(r-1)),                                      (17)
```

where `g_j=U^(n_j)(U^(h_j)-I)f_j` for `j in J` and
`g_j=U^(n_j)f_j` otherwise.  More generally, for Laurent filters
`P_j(u)=sum_h c_(j,h)u^h`,

```text
kappa(U^(n_j)P_j(U)f_j:j in [r])
 =sum_(h_0,...,h_(r-1)) product_j c_(j,h_j)
      K(n_0+h_0,...,n_(r-1)+h_(r-1)).                          (18)
```

These identities conserve cumulant arity.  A difference replaces a role by
a coboundary; it does not delete a role.  Telescoping (15) over an interval
controls an average boundary term, not a prescribed sparse value.  Without
summability or bounded variation there is no inverse estimate returning a
spike of `K` to a lower cumulant.

## 4. Cumulants of products: the exact connected-partition formula

Let the underlying labeled variables be `{X_i:i in I}` and let
`A_1,...,A_s` be a partition of `I`.  Set

```text
Y_j=product_(i in A_j)X_i.                                     (19)
```

Let `alpha={A_1,...,A_s}` be the grouping partition.  Substituting (8) into
(7) and applying Möbius cancellation gives the Leonov--Shiryaev formula

```text
kappa(Y_1,...,Y_s)
 =sum_(pi in Pi(I): pi join alpha = {I})
      product_(B in pi) kappa(X_i:i in B).                     (20)
```

Only partitions `pi` which connect all product groups survive.  Formula
(20) remains valid with repeated random variables if their occurrences are
kept as distinct labels.

For two row monomials

```text
C=product_(i=1)^r X_i,       D=product_(j=1)^r Z_j,             (21)
```

their covariance is therefore

```text
Cov(C,D)
 =sum_(pi connecting the X-row to the Z-row)
      product_(B in pi) kappa(variables in B).                 (22)
```

This is the precise reason product/Gram iteration does not lower order.
The energy in (22) may lie in one `2r`-point cumulant, in several crossing
blocks, or in cumulants whose sizes are all at least the old critical size.
The within-row top cumulants do not appear by themselves because that
partition is disconnected relative to the two product groups.

## 5. What positivity controls, and what it does not

For any row monomials `C_1,...,C_N`,

```text
(E conjugate(C_i)C_j)_(i,j) >=0.                               (23)
```

After adjoining the constant, their covariance matrix is PSD.  This is a
moment statement.  Cumulant arrays of order `>2` are not PSD kernels.  The
simplest warning is a fair sign `X`:

```text
kappa_4(X,X,X,X)=E X^4-3(E X^2)^2=-2.                          (24)
```

There is no positive diagonal from which to run a Gram argument.

Even nonzero row means are harmless.  If signs `C_j` are independent with
`E C_j=rho`, their raw Gram matrix is

```text
(1-rho^2)I_N+rho^2J_N,                                        (25)
```

and the covariance matrix is `(1-rho^2)I_N`.  Formula (20) says exactly
that all cross-row connected cumulants vanish.  Positivity is saturated
without producing any lower cumulant.

In a scalar orbit, aligning two rows at one coordinate makes their product
a larger moving word (or, for signs, a symmetric difference of supports).
The PSD extraction can force a fixed row to correlate with another moving
row, but (22) places that coefficient in higher connected partitions.  Two
fixed observables at one escaping shift arise only from an additional
bounded cancellation certificate or two-coordinate overlap.

## 6. The exact noisy-parity cumulant table

For `|rho|<=1`, put on `r` fair signs the law

```text
P_rho(x_0,...,x_(r-1))
 =2^(-r)(1+rho product_i x_i).                                 (26)
```

Every proper marginal is fair product.  Its Walsh moments are

```text
E product_(i in A)X_i
 =1 if A=empty,
 =rho if A=[r],
 =0 otherwise.                                                 (27)
```

Hence every cumulant involving a nonempty proper set of distinct roles is
zero, while

```text
kappa(X_0,...,X_(r-1))=rho.                                    (28)
```

This is hard XOR at `|rho|=1` and full-support noisy parity at
`|rho|<1`.

The full Walsh-monomial moment matrix is also explicit.  Index it by subsets
`A,B subset [r]`; its entry is the moment of `A triangle B`.  Pair every
`A` with its complement.  The matrix is the direct sum of `2^(r-1)` copies
of

```text
[ 1    rho ]
[ rho   1  ],                                                   (29)
```

with eigenvalues `1+rho` and `1-rho`.  Thus all finite positivity constraints coexist
with a pure top cumulant.

## 7. Stationary iid Walsh-hypergraph adversaries

Take iid copies of (26) at every `t in Z`.  The common time shift is a
Bernoulli automorphism, hence mixing of all orders.  Each proper collection
of role lanes is an independent Bernoulli process, and the aligned
order-`r` cumulant at every `t` is `rho`.  The check

```text
E_t=product_i X_(i,t)                                          (30)
```

is an iid biased sign process.

More generally, for a finite vertex set and distinct Walsh hyperedges
`e`, the density

```text
2^(-|V|)(1+sum_e rho_e chi_e(x))                               (31)
```

is positive whenever `sum_e|rho_e|<=1`; it prescribes the listed edge
moments and makes every unlisted nonconstant Walsh moment zero.  With a
private vertex per edge, the product density

```text
2^(-|V|) product_e(1+rho_e chi_e(x))                           (32)
```

gives arbitrarily many fixed-size noisy parity constraints.  Taking iid
time copies produces one genuine stationary mixing hypergraph process with
all moment and cumulant identities literal.

These are not scalar off-diagonal counterexamples.  Scalar origin would
require every role lane to be a moving translate of one coordinate process,

```text
X_(i,t)=G_(t+n_(i,m)),                                         (33)
```

and would impose row-dependent lane identifications at moving time lags.
The iid hypergraph lanes are independent where (33) requires equality.  A
fixed-window cumulant table does not retain this one-orbit tag.

## 8. A fixed spectral shadow really is forced

Normalize the bad row as in (1) and put

```text
V_m=product_(i=1)^(r-1) U^(n_(i,m))f_i.                        (34)
```

By (9), after a subsequence

```text
<f_0,V_m> -> rho.                                              (35)
```

The sequence is bounded in `L^2`, so take `V_m->V` weakly.  Then

```text
<f_0,V>=rho,
||V||_2>=|rho|/||f_0||_2.                                     (36)
```

For each fixed `k`,

```text
<V_m,U^kV_m>
 =int product_(i=1)^(r-1)
      U^(n_(i,m))(f_i U^k f_i) dmu
 -> product_(i=1)^(r-1)<f_i,U^k f_i>.                          (37)
```

The last step uses mixing of order `r-1` on the `r-1` separated fixed-shape
blocks.  For complex observables replace the first `f_i` in each block by
its conjugate.

Let `mu_i` be the spectral measure of `f_i` and

```text
tau=mu_1*...*mu_(r-1).                                        (38)
```

For every trigonometric polynomial `P`, weak lower semicontinuity and (37)
give

```text
||P(U)V||_2^2 <= int |P|^2 dtau.                               (39)
```

Equivalently,

```text
mu_V<=tau.                                                      (40)
```

Let `gamma` be the cross-spectral measure of `(f_0,V)`.  Its total mass is
`rho`.  Positivity of the `2 by 2` spectral-measure matrix gives, with
`lambda=mu_0+tau`,

```text
|rho|
 <=int sqrt((dmu_0/dlambda)(dtau/dlambda)) dlambda.             (41)
```

Thus `mu_0` and `tau` have a nonzero common part.  This is the strongest
fixed spectral conclusion supplied by the spike.  It rules out a defect
when the anchor spectrum is singular to the remote convolution.

It does not force a two-point coefficient.  If all spectra are Haar, then
`tau` and `mu_0` are Haar and (41) permits a soft nonzero `rho`.  No atom,
eigenfunction, compact factor, or finite binomial follows from overlap.

## 9. Why the cumulant function has no general polyspectral measure

The full root-lattice cumulant is

```text
K(n_1,...,n_(r-1))
 =kappa(f_0,U^(n_1)f_1,...,U^(n_(r-1))f_(r-1)).                (42)
```

If `K in l^1(Z^(r-1))`, its Fourier series is a continuous polyspectral
density and `K(n)->0`.  This summability is far stronger than mixing and is
not available: even two-point correlations of finite-alphabet mixing
processes can decay arbitrarily slowly.

A finite complex polyspectral measure would put `K` in the
Fourier--Stieltjes algebra `B(Z^(r-1))`.  This also fails in genuine mixing
systems.  At `r=3`, centeredness makes the third cumulant exactly the third
moment.  The regenerative-chirp construction of R-230 gives one fixed
two-sided Bernoulli shift and fixed centered bounded observables whose
cumulant satisfies

```text
K in c_0(Z^2) but K notin B(Z^2).                               (43)
```

It glues damped chirps

```text
q_k^(diam{0,n,m}) 1_(n-k=2m)e(alpha m^2)                       (44)
```

on disjoint oblique cosets, with weights chosen so the component
`B`-norms diverge while the total correlation tends to zero at infinity.
Thus even an actual all-orders-mixing cumulant need not be the Fourier
transform of a finite measure.

There is no conflict between (40) and (43).  Equation (40) concerns the
ordinary one-dimensional spectral measure of one weak remote-product
shadow `V` inside the original Koopman system.  Equation (43) denies a
global `(r-1)`-dimensional measure representing every value of `K`.

## 10. WAP transience and the IP boundary

At a least failed order, the lower mixing hypotheses imply that `K` is a
WAP function on the root lattice.  The proof uses Grothendieck's
double-limit criterion: thin each of two configuration sequences until all
pairwise time differences are fixed or escaping; proper block partitions
factor by lower-order mixing, while two fully separated clusters compose to
the product law.  The finite Möbius combination (7) stays in the WAP
algebra.

This does not make a bad cluster idempotent.  If a separated ultrafilter
`p` is idempotent and `lambda=R_pDelta`, then all proper marginals of
`lambda` are product.  Applying `R_p` again makes `lambda` fully product,
whereas idempotency says `R_p lambda=lambda`.  Hence `lambda=mu^r` and the
top cumulant is zero.

Consequently:

> **No-bad-IP theorem for cumulants.**  For every `eta>0`, the level set
> `{n:|K(n)|>=eta}` contains no root-proper IP set.

Hindman's finite-sums theorem therefore selects, inside the FS hull of any
separated sequence, a block-IP subsystem on which `|K|<eta`.  It does not
select the bad color.  An arbitrary superlacunary bad generator set can be
sum-free and need not belong to any idempotent ultrafilter.

If `q` is merely a cluster of the original bad sequence, it may have

```text
K(q)=rho !=0,       K(q^2)=0.                                  (45)
```

Here `q^2` is an iterated limit over coordinatewise sums of two independent
indices.  It is not the original diagonal limit and not the coupled sequence
`K(2n_m)`.  The nonzero cumulant is a permitted square-zero transient.

## 11. The genuinely origin-specific Frobenius identity

Let a scalar sign process `(X_t)` and a finite shape `S subset Z` be given.
Write

```text
C_S(t)=product_(s in S)X_(t+s).                                (46)
```

Since multiplication of sign monomials is symmetric difference, the
characteristic-two polynomial identity `p(u)^2=p(u^2)` gives

```text
C_(2S)(t)=product_(s in S) C_S(t+s).                            (47)
```

Every off-diagonal sum `s+s'` occurs twice and cancels; only `2s` remains.
This uses literal scalar-orbit coordinate equality and is therefore a
genuine origin-specific identity.

Taking expectations and applying (8) to the check variables gives

```text
E C_(2S)
 =sum_(pi in Pi(S)) product_(B in pi)
      kappa(C_S(t+s):s in B).                                  (48)
```

Formula (48) does not privilege connected partitions.  Its value can come
entirely from the singleton partition, i.e. from the product of check
means.

### 11.1 Primitive noisy recurrence

Take `S={0=a_0<a_1<...<a_(r-1)=b}` and define

```text
X_(n+b)=epsilon_n product_(s in S without {b})X_(n+s),
E epsilon_n=rho,       |rho|<1.                                (49)
```

The uniform law on `b` consecutive signs is invariant: in the transition
probability, averaging over the dropped sign `X_n` kills the biased term.
Both appended signs have positive probability, the de Bruijn transition
graph is irreducible and aperiodic, and the scalar process is a primitive
mixing finite-state chain.  Its full translated check process is

```text
C_S(n)=epsilon_n,                                               (50)
```

so the checks are iid and

```text
E C_S=rho,       E C_(2S)=rho^r.                               (51)
```

All connected cumulants between distinct checks vanish; (48) is carried
only by singleton means.

For the mandatory trinomial `S={0,a,b}`, with
`f_0=f_1=f_2=X_0`, centeredness gives

```text
kappa_3(X_0,X_a,X_b)=rho,
kappa_3(X_0,X_(2a),X_(2b))=rho^3.                              (52)
```

Choosing `rho^3<eta<rho` makes the original filter bad and its double good.
At `|rho|=1` the state update is a finite permutation and is not mixing.
Thus the only exact one-orbit cumulant identity found here attenuates a soft
spike or becomes nonmixing at the hard endpoint; it does not lower order.

An arbitrary bad schedule need not contain `S` together with `2S`, so even
(47) cannot be imposed on the given sequence without an additional closure
argument.

## 12. Ordinary, density, and Cesàro convergence

The target ordinary assertion is

```text
K(n_m)->0 for every sequence with minimum pair gap ->infinity. (53)
```

It is strictly stronger than each of the following:

```text
average_(n in F_N) K(n)->0,                                    (54)
the bad level set has density zero,                            (55)
there exists a density-one set along which K(n)->0.            (56)
```

Take a superlacunary schedule, for example

```text
S_m=(h_(2m),h_(2m+1)),
h_(j+1)>10 sum_(i<=j)h_i.                                     (57)
```

The set `{S_m}` is globally sum-free, has zero density in every standard
Følner box, and is invisible to Cesàro averages, while a function can equal
`rho` on every `S_m`.  Its finite differences also have zero density and
retain pointwise spikes.  No telescoping or density theorem yields (53)
without a new uniform estimate.

Finite-alphabet does not imply cumulant summability.  Qualitative mixing
supplies convergence for each fixed pair of observables, not a uniform rate
over row products whose diameter grows with `m`.

## 13. Signed times and arbitrary separated schedules

There are finitely many orders of the `r` time labels.  Pass to one ordering
subsequence and translate its least time to zero.  Cumulant symmetry permits
the labeled functions to be reordered with their times.  All pairwise gaps
remain divergent.  Every proof above uses only those gaps; AP structure is
never assumed.

For finite sums, fix the sign of every root difference after a further
subsequence.  Root magnitudes then add, so negative and mixed-sign rows stay
separated under block sums.  A globally Sidon/superlacunary row remains
sum-free in any such cone.  Reflection changes neither Möbius coefficients
nor the product-cumulant formula.

The Frobenius identity is special to sign characters and homothetic
doubling.  It cannot be used as a closure property of an arbitrary signed
schedule.

## 14. Exact failure ledger

The higher-cumulant route proves

```text
least-order spike
  => pure top cumulant along the row
  => nonzero weak remote-product shadow
  => fixed anchor/convolution spectral overlap;

bad root-proper IP family
  => idempotent pure-top cluster
  => product after a second application
  => contradiction;

one fixed sign filter
  => exact Frobenius product of translated checks
  => rho maps to rho^r in the primitive model.
```

It does not prove

```text
sparse top-cumulant spikes
  -/-> lower cumulant or pair coefficient,
  -/-> bad IP family,
  -/-> global polyspectral measure,
  -/-> ordinary convergence from Cesaro/density convergence.
```

A successful continuation would require an identity specific to one scalar
`Z`-orbit which does at least one of the following:

* converts an indecomposable partition in (20) to a bounded proper block;
* keeps a fixed nonzero threshold under unbounded block sums;
* promotes the fixed spectral overlap (41) to an atom or a fixed spatial
  lower-order observable; or
* turns the Frobenius product (47) into a connected cumulant rather than the
  disconnected singleton contribution realized by (49).

Abstract noisy parity and iid Walsh hypergraphs fail only scalar moving-lag
origin.  Primitive Markov checks have scalar origin and mixing but only one
fixed filter.  Regenerative chirps have one scalar Bernoulli origin and all
orders mixing but no bad spike, while proving that a global spectral lift is
false.  Combining all three missing features in one process is exactly the
unresolved theorem, not a consequence of cumulant algebra.

## 15. Claims deliberately not made

* A cumulant of order greater than two is not treated as a PSD kernel.
* The weak-shadow spectral measure is not called a polyspectrum for `K`.
* No summability or uniform mixing rate is assumed.
* A Cesàro- or density-one conclusion is not promoted to ordinary
  convergence.
* A bad sparse sequence is not assumed IP-large or closed under doubling.
* The iid role/hypergraph laws are not called one-orbit processes.
* The primitive recurrence is not called an infinite escaping
  counterexample.
* Negative times are normalized only by legitimate common translations and
  labeled permutations.

The exact surviving obstruction is a nonzero, spectrally visible, WAP
transient.  Möbius inversion names it as the top connected interaction, but
neither positivity nor the product-cumulant calculus makes that transient
recurrent or lowers its order.
