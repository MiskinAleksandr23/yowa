# R-302 — Separation-cone idempotents and loss of the top defect

## 0. Scope and result

Let `r=s+1>=3` be a least possibly failed mixing order.  Normalize a
root-proper row by a common translation and a fixed ordering subsequence:

```text
0<a_1(m)<...<a_s(m),
min(a_1(m),a_2(m)-a_1(m),...,a_s(m)-a_(s-1)(m))->infinity. (0.1)
```

The ordered position vectors form an additive separation cone.  This note
tests the following proposed route:

```text
arbitrary bad cluster
   -> recurrent or idempotent cluster preserving the defect
   -> use p+p=p and two-step mixing to force product.             (0.2)
```

The second arrow in (0.2), not the idempotent calculation, is the exact
failure.  The conclusions are as follows.

1. For **every** pair of separation-cone ultrafilters `p,q`, not merely
   idempotents,

   ```text
   lambda_(p+q)=mu^r.                                    (0.3)
   ```

   The first cluster has all proper marginals product.  For the second
   step its response operator is fixed on `L2(mu^s)`, while
   `tensor_i U^(a_i)` converges weakly to the constants tensor by ordinary
   twofold mixing.  Consequently every directional idempotent gives the
   product joining.
2. If a bad sequence is thinned so that every simple gap in its `m`th row
   is at least `m`, then every free ultrafilter on its generated semigroup is
   directional.  A bad ultrafilter on this semigroup lies outside
   `closure(S*+S*)`, contains a sparse set, and cannot belong to a minimal
   ideal.  Every minimal idempotent and every element of its minimal left
   ideal gives product.  Hindman's theorem selects block sums on which the
   original defect is uniformly small, even when every original generator
   is bad.
3. Nonnegativity, modulus squaring, maximal defect, minimal norm, convex
   averaging, and Ellis recurrence do not preserve the defect.  The product
   is the attracting tail point.  The response norm stays constant on every
   finite translate of a nonproduct pure-top joining but drops to zero at
   its directional limit, so its positive level set is not compact.
4. Genuine positive definiteness would be strong enough.  If a scalar
   positive-definite function `phi` had the two-step law
   `phi^(p*+p)=0`, then a GNS calculation gives
   `phi^(p*+p)=||A_p v||^2` and forces `phi^(p)=0`.  A higher correlation is
   not positive definite.  Its tensor Gram kernel is Toeplitz but loses the
   top defect; its physical-product Gram kernel retains the defect but is
   not Toeplitz.  The pointwise multiplication map separating the two is
   unbounded on the relevant `L2` tensor product.
5. A nonnegative idempotent-valued WAP marker on the same positive cone has
   value one on `2^m v`, zero on the independent sums `2^m v+2^n v`, and
   value one on synchronized doubles.  Its invariant mean is zero.  It can
   be lifted to strictly positive proper-product parity laws.  Hence scalar
   positivity, WAP, proper marginals, and synchronized dilation recurrence
   do not supply the missing promotion.

Thus all new identities peculiar to an arbitrary bad ultrafilter point in
the same direction: it is a transient square-zero element at the diagonal
joining.  A defect-preserving passage to an idempotent would have to rule
out sparse top-correlation spikes using an additional fixed-`T`,
fixed-observable graph identity.  It cannot be obtained from abstract Ellis
theory or positivity.

All limits are ordinary ultrafilter limits on compact metrizable joining
spaces.  Negative and interlaced original rows are covered by the initial
finite ordering subsequence; no global positivity assumption on the
original time tuples is made.

---

## 1. The ordered separation cone

Put

```text
C={a=(a_1,...,a_s) in Z^s:0<a_1<...<a_s}.              (1.1)
```

Its simple roots are

```text
d_1(a)=a_1,
d_i(a)=a_i-a_(i-1),                 2<=i<=s,            (1.2)
sep(a)=min_i d_i(a).
```

The cone is an additive semigroup and

```text
d_i(a+b)=d_i(a)+d_i(b),
sep(a+b)>=sep(a)+sep(b).                               (1.3)
```

Every arbitrary signed root-proper sequence admits the normalization
(0.1): subtract one time, pass to a subsequence on which the order of the
`r` labels is fixed, and relabel.  The final assertion for the original
labels is recovered by the inverse fixed permutation.  Since mixing is
defined using absolute differences, no information is lost.

For `R>=1`, set

```text
C_R={a in C:sep(a)>=R}.                                (1.4)
```

An ultrafilter `p` on `C` is **directional** if `C_R in p` for every `R`.
The Fubini sum is

```text
A in p+q
 iff {a:{b:a+b in A} in q} in p.                      (1.5)
```

Equation (1.3) shows that directional ultrafilters are closed under ordered
sums.  The same conclusion holds in the full root group after replacing
one factor by its negative: for fixed outer `a`, a sufficiently separated
inner row defeats every fixed cancellation.

---

## 2. Off-diagonal joining action

Let `J_r(T)` be the compact space of diagonally invariant `r`-fold
self-joinings of `mu`.  For `a in C`, define

```text
B_a eta=(Id,T^(a_1),...,T^(a_s))_*eta.                 (2.1)
```

Then

```text
B_aB_b=B_(a+b),       B_a Delta=Delta_a,
B_a Pi=Pi,                                               (2.2)
```

where `Delta` and `Pi=mu^r` are the diagonal and product joinings.  For an
ultrafilter `p`, compactness defines

```text
E_p eta=p-lim_a B_a eta,                               (2.3)
```

and (1.5) gives

```text
E_(p+q)=E_pE_q.                                        (2.4)
```

Put

```text
lambda_p=E_pDelta.                                     (2.5)
```

If `p` is directional, mixing through order `s` gives

```text
(lambda_p)_I=mu^I                 for every proper I.  (2.6)
```

Indeed, every proper rectangle moment uses at most `s` separated fixed
observables.

---

## 3. The arbitrary-ultrafilter square law

The main calculation needs no idempotency.

### Theorem 3.1 (two directional steps give product)

For every pair of directional ultrafilters `p,q`,

```text
E_p lambda_q=Pi,
lambda_(p+q)=Pi.                                       (3.1)
```

The same conclusion holds when the outer direction is the negative of a
directional ultrafilter in the full root group.

#### Proof

The remote marginal of `lambda_q` on coordinates `1,...,s` is `mu^s` by
(2.6).  Conditional expectation defines a fixed contraction

```text
K_q:L2(mu^s)->L2(mu),
K_qF(x_0)=E_(lambda_q)(F(x_1,...,x_s)|x_0).            (3.2)
```

For bounded rectangle functions,

```text
int f_0(x_0) product_(i=1)^s f_i(T^(a_i)x_i) dlambda_q
 =<conj(f_0),K_q(tensor_(i=1)^s U^(a_i)f_i)>.          (3.3)
```

For each `i`, directionality gives `a_i->+infinity` along `p`.  Ordinary
twofold mixing says

```text
U^(a_i)f_i ->(int f_i)1             weakly in L2(mu). (3.4)
```

Testing on elementary tensors and using their density gives

```text
tensor_i U^(a_i)f_i
 ->tensor_i (int f_i)1              weakly in L2(mu^s). (3.5)
```

The fixed bounded operator `K_q` preserves weak convergence, and
`K_q1=1`.  Thus (3.3) tends to `product_i int f_i`.  Rectangle density
proves `E_p lambda_q=Pi`; (2.4) proves the second identity.  If the outer
times tend to negative infinity, the same two-sided mixing argument applies.
QED.

### Corollary 3.2 (idempotents are product)

If `e` is a directional idempotent, then

```text
lambda_e=lambda_(e+e)=Pi.                              (3.6)
```

More generally, every Fubini word of length at least two in directional
ultrafilters sends `Delta` to `Pi`.

### Corollary 3.3 (all independent second derivatives vanish)

Let centered bounded `f_0,...,f_s` and put

```text
c(a)=int f_0 product_(i=1)^s U^(a_i)f_i dmu.           (3.7)
```

For all directional `p,q`,

```text
c^(p+q)=0.                                             (3.8)
```

If `c^(q)!=0`, the first directional translate

```text
c_q(a)=q-lim_b c(a+b)                                  (3.9)
```

may be nonzero at finite `a`, but

```text
p-lim_a c_q(a)=0                                       (3.10)
```

for every directional `p`.  Thus one directional clustering turns the top
defect into a function which vanishes at every further directional end.

The synchronized value `p-lim_a c(2a)` is not (3.8); it uses the diagonal
self-coupling of the index.  No conclusion about it follows from Theorem
3.1.

---

## 4. A generated semigroup in which every free ultrafilter is directional

Thin the bad sequence in (0.1) so that

```text
d_i(a(m))>=m                  for every i<=s.           (4.1)
```

If badness is initially stated as `|c(a(m))|>=epsilon`, first pass to a
fixed complex phase sector and then to a convergent scalar subsequence.
The resulting ultrafilter `p` containing the generator rows satisfies
`c^(p)!=0`, and hence `lambda_p!=Pi`.  This ordinary thinning does not
alter (4.1).

Let `S` be the additive semigroup generated by the rows `a(m)`, allowing
finite nonempty sums with positive integer multiplicities.

### Lemma 4.1

For every `R` and every simple root `d_i`, the set

```text
{x in S:d_i(x)<=R}                                     (4.2)
```

is finite.  Consequently every free ultrafilter on `S` is directional.

#### Proof

An element of (4.2) cannot use a generator with index larger than `R`, by
(4.1).  Only the first `R` generators remain, and positivity of every
simple root bounds each multiplicity by `R`.  There are only finitely many
such sums.  A free ultrafilter contains the complement of each finite
sublevel set; intersect over the finitely many roots.  QED.

Let `S*=beta S minus S`.  Theorem 3.1 gives

```text
lambda_(p+q)=Pi                    for every p,q in S*. (4.3)
```

The map `p |->lambda_p` is continuous from `beta S` to `J_r(T)`.  Therefore

```text
lambda_p=Pi          for every p in closure(S*+S*).     (4.4)
```

### Proposition 4.2 (a bad ultrafilter is strongly prime)

If `lambda_p!=Pi`, then `p` lies outside `closure(S*+S*)` and contains a
sparse subset of `S`.  Here `A subset S` is sparse if, for every infinite
`X subset S`, some finite nonempty `F subset X` has

```text
intersection_(x in F)(-x+A) finite.                    (4.5)
```

#### Proof

The first statement is (4.4).  For completeness, the standard sparse-set
criterion is proved directly.  If sparse `A` belonged to `u+v` with
`u,v in S*`, then

```text
X={x:-x+A in v} in u
```

would be infinite, and every finite intersection in (4.5) would belong to
the free ultrafilter `v`, a contradiction.  Conversely, if a clopen
neighborhood `bar A` of `p` misses `closure(S*+S*)` and `A` were not sparse,
choose infinite `X` for which all finite intersections in (4.5) are
infinite.  Extend those intersections to `v in S*` and take `u in S*`
containing `X`; then `A in u+v`, contradiction.  QED.

Thus a bad cluster ultrafilter is not merely non-idempotent.  It lives in
the strongly prime, sparse part of `beta S` which every product of two free
directions misses.

---

## 5. Minimal ideals, recurrence, and block sums

### Proposition 5.1 (minimal ideals are product at the graph origin)

Every idempotent `e in S*` gives `lambda_e=Pi`.  If `e` is minimal and
`L=beta S+e` is its minimal left ideal, then

```text
lambda_q=Pi                       for every q in L.      (5.1)
```

#### Proof

The idempotent statement is Corollary 3.2.  If `q=h+e`, then

```text
lambda_q=E_h(E_eDelta)=E_hPi=Pi.                       (5.2)
```

QED.

The monogenic compact semigroup generated by one bad `p` has the pointed
orbit

```text
Delta --p--> lambda_p --p--> Pi --p--> Pi.             (5.3)
```

Every idempotent obtained from powers of `p`, every minimal-ideal limit,
and every invariant mean sees only the last state.

There is an ordinary block-sum version.

### Theorem 5.2 (Hindman selects a product-colored IP subsystem)

Let `(a(m))` satisfy (4.1), let `c` be (3.7), and fix `epsilon>0`.  There
are disjoint successive finite index blocks

```text
F_1<F_2<...,
b_j=sum_(m in F_j)a(m),                                (5.4)
```

such that

```text
|c(sum_(j in J)b_j)|<epsilon                           (5.5)
```

for every finite nonempty `J`.

#### Proof

Color an element of the finite-sums semigroup red if `|c|>=epsilon` and
blue otherwise.  Hindman's finite-sums theorem gives a block sequence whose
whole finite-sums set is monochromatic.  If it were red, the IP/idempotent
lemma would give an idempotent ultrafilter containing all finite-sums tails.
It is directional by (4.1), so Corollary 3.2 would make its `c`-limit zero,
contradicting the red threshold.  Hence the color is blue.  QED.

This theorem can hold while every singleton generator `a(m)` is red.  It
does not produce a good subsequence of the original rows; it says exactly
that recurrence formed by block addition is attracted to product.

---

## 6. Response norm and the failure of extremal/minimal-norm selection

For a pure-top joining `eta` let

```text
K_eta:L2(mu^s)->L2(mu)                                 (6.1)
```

be its conditional response operator as in (3.2), and restrict it to the
complete centered Hoeffding sector

```text
H_top=L2_0(mu)^(tensor s).
```

Put

```text
beta(eta)=||K_eta|H_top||.                              (6.2)
```

Proper marginals give

```text
eta!=Pi iff beta(eta)>0.                               (6.3)
```

For a fixed `a`,

```text
K_(B_a eta)=K_eta V_a,
V_a=U^(a_1) tensor...tensor U^(a_s),                   (6.4)
```

so `V_a` is unitary on `H_top` and

```text
beta(B_a eta)=beta(eta).                               (6.5)
```

If `eta!=Pi` and `a` tends directionally to infinity, Theorem 3.1 gives

```text
B_a eta ->Pi,
beta(B_a eta)=beta(eta)>0,
beta(Pi)=0.                                            (6.6)
```

Thus `beta` is lower semicontinuous, not upper semicontinuous, on the
joining compactum.  A positive norm level is not closed.  Maximizing the
response norm does not give a compact invariant set from which an
idempotent can be selected; minimizing it selects the product.  Convex
averaging can only decrease the norm, so it supplies no positive lower
bound; invariant tail averaging selects the absorbing product state.

The same escape defeats a fixed norm-attaining vector.  If `K_eta` attains
its norm at `F`, then `K_(B_aeta)` attains it at `V_a^*F`, a vector moving
with the row.  Compactness supplies no fixed observable witnessing all
translates.

---

## 7. What genuine positive definiteness would prove

Let `G=Z^s` and let `phi:G->C` be positive definite.  In its GNS
representation,

```text
phi(g)=<v,pi(g)v>.                                      (7.1)
```

For an ultrafilter `p`, let

```text
A=p-WOT-lim_g pi(g).                                    (7.2)
```

The inverse ultrafilter `p*` has WOT image `A*`.

### Proposition 7.1 (positive-definite involutive square)

One has

```text
phi^(p)=<v,Av>,
phi^(p*+p)=||Av||^2.                                   (7.3)
```

Consequently

```text
phi^(p*+p)=0  ==>  phi^(p)=0.                          (7.4)
```

#### Proof

The first identity is the definition of `A`.  In the ordered Fubini limit,

```text
phi^(p*+p)
 =p-lim_g p-lim_h <v,pi(-g+h)v>
 =p-lim_g <pi(g)v,Av>
 =<Av,Av>.                                             (7.5)
```

QED.

For an actual centered top correlation, Theorem 3.1 supplies the scalar
zero at `p*+p`.  Hence positive definiteness of that same scalar function
would immediately rule out a bad `p`.

Pointwise nonnegativity is much weaker.  The function `|c(g)|^2` is
nonnegative but need not be positive definite.  Polarization of the
multilinear top form does not create a unitary orbit representation; it
only replaces the fixed role observables by a finite family of other top
correlations.

---

## 8. The two Gram objects and the unbounded multiplication boundary

The exact reason Gram positivity does not give Proposition 7.1 can be seen
without an abstract counterexample.  Put `H=L2(mu)` and, for bounded remote
observables `f_1,...,f_s`, define

```text
v_a=tensor_(i=1)^s U^(a_i)f_i       in H^(tensor s),
h_a=product_(i=1)^s U^(a_i)f_i      in H.              (8.1)
```

The tensor vectors form a genuine unitary semigroup orbit:

```text
v_(a+b)=V_a v_b.                                       (8.2)
```

Their Gram kernel is Toeplitz and positive definite,

```text
G_ten(a,b)=<v_a,v_b>
 =product_i <U^(a_i)f_i,U^(b_i)f_i>.                   (8.3)
```

Twofold mixing evaluates its directional limits.  In the complete centered
sector, the weak directional limit of `v_a` is zero.  Thus this legitimate
positive-definite object has already discarded the higher-order defect.

The physical product vectors may have a nonzero weak shadow

```text
h_a ->q weakly in L2(mu),              q!=0,            (8.4)
```

which is exactly how a fixed anchor observable can detect a bad row.  Their
kernel

```text
G_phys(a,b)=<h_a,h_b>                                  (8.5)
```

is positive as a two-variable Gram kernel, and an iterated `p,p` limit is

```text
p-lim_a p-lim_b G_phys(a,b)=||q||_2^2.                 (8.6)
```

But it is not Toeplitz in the gap semigroup: there is no fixed unitary
representation `R_a` on `L2(mu)` with `h_(a+b)=R_a h_b` for general
separate role shifts.  The R-286 hereditary affine-forest thinning shows
that its cross-row coefficients cannot be evaluated from the known mixing
order by finitely many affine alignments.

The map connecting (8.1) is pointwise multiplication,

```text
M(f_1 tensor...tensor f_s)=f_1...f_s.                  (8.7)
```

It has no bounded extension from `H^(tensor s)` to `H` when `s>=2`.  If
`A` has measure `epsilon` and

```text
f_i=1_A/sqrt(epsilon),
```

then the tensor norm in (8.7) is one while

```text
||f_1...f_s||_2=epsilon^((1-s)/2)->infinity.           (8.8)
```

Thus weak convergence of the unitary tensor orbit cannot be passed through
`M`.  A theorem making this passage uniformly bounded on the specific
fixed-observable graph orbit would be a genuine new higher-order estimate,
not ordinary Gram positivity.

---

## 9. Conditional squares use a different multiplication

For a nonproduct cluster `lambda_p`, the positive operator

```text
K_p* K_p                                               (9.1)
```

on `L2(mu^s)` is nonzero.  Its finite powers remain nonzero, and its strong
spectral idempotent at eigenvalue one records deterministic common data if
such data exist.  This does not contradict

```text
lambda_(p*+p)=Pi.                                      (9.2)
```

The operations are different:

* (9.2) independently indexes two coordinate-power rows and uses Ellis
  addition;
* (9.1) takes two conditionally independent remote replicas over one common
  anchor after the limiting remote marginal has become `mu^s`.

At a finite graph row the remote marginal is the singular graph law

```text
(x |->(T^(a_1)x,...,T^(a_s)x))_*mu,                    (9.3)
```

not `mu^s`.  Its channel lives on a changing Hilbert space and is
deterministic.  Passing first to the cluster and then forming (9.1) is not
the limit of the finite graph correspondences.  Hence conditional-square
positivity preserves a defect only by leaving the coordinate-sum category
in which idempotency has ordinary one-generator provenance.

---

## 10. A positive WAP stress inside the ordered cone

Fix `v in C` and put

```text
x_m=2^m v,
A={x_m:m>=1},
F=1_A on Z^s.                                          (10.1)
```

For every nonzero `d in Z^s`,

```text
A intersection (A-d)                                  (10.2)
```

is finite: the equation `(2^m-2^n)v=d` has only finitely many solutions.
It follows from Grothendieck's double-limit criterion that `F` is WAP.  It
is nonnegative and pointwise idempotent, `F^2=F`.

Let `p` be a nonprincipal ultrafilter limit of `(x_m)`.  Then

```text
F^(p)=1,
F^(p+p)=0,                                             (10.3)
```

because `2^m+2^n` is a power of two only when `m=n`, a diagonal set ignored
by the Fubini product.  In contrast,

```text
F(2x_m)=F(x_(m+1))=1.                                  (10.4)
```

Thus synchronized doubling retains the defect while every independent
second step loses it.  The set `A` has value zero under every translation-
invariant mean.  Indeed, it has arbitrarily many translates with pairwise
finite intersections by (10.2), so finite additivity gives
`N m(A)<=1` for all `N`.

There is a probability-law lift.  For `|rho|<1`, let

```text
nu_t(z_0,...,z_s)=2^(-r)(1+t product_(i=0)^s z_i),
t=rho F(a).                                            (10.5)
```

Every `nu_t` is strictly positive and every proper marginal is fair
product.  The top moment is exactly `rho F(a)`.  Taking the compact orbit
hull of `F` and extending (10.5) affinely gives a positive joining-shaped
WAP system with all identities (10.3)--(10.4).  It is not asserted to be
the off-diagonal graph hull of powers of one mixing automorphism.  It shows
that scalar nonnegativity, strict positivity of the finite laws, proper
product marginals, WAP, and dilation recurrence do not transport a defect
to an idempotent.

---

## 11. Exact frontier and strength classification

### Proposed mechanism

Place a bad cluster in the ordered additive separation cone, pass to a
recurrent or idempotent ultrafilter, and use `p+p=p` together with tensor
weak mixing to force product.

### Strongest proved statements

1. The arbitrary-ultrafilter identity `lambda_(p+q)=Pi`, Theorem 3.1.
2. Productness of every directional idempotent and every finite Fubini word
   of length at least two, Corollary 3.2.
3. Strong-prime/sparse localization of every bad ultrafilter on its
   generated semigroup, Proposition 4.2.
4. Productness of all minimal ideals and the ordinary good block-IP theorem,
   Proposition 5.1 and Theorem 5.2.
5. The exact response-norm escape (6.4)--(6.6).
6. The positive-definite sufficient lemma, Proposition 7.1, and the exact
   tensor/physical Gram type separation in Section 8.
7. The strictly positive WAP marker retaining synchronized but not Fubini
   defect, Section 10.

### Exact unresolved step

Starting only from `c^(p)!=0` for the fixed top correlation of one mixing
`Z`-automorphism, prove that `p` cannot lie in the strongly prime sparse
part of the generated separation semigroup, or construct a type-correct
positive-definite/Hilbert coefficient which retains that same defect and
whose involutive Fubini square is the physical one.

The first formulation is an origin-sensitive anti-sparsity theorem; the
second is an adjointable fixed-Hilbert-space theorem across the singular
graph boundary.  Either would be new and strong enough to eliminate the
bad cluster.  Nonnegativity, WAP, all proper marginals, synchronized
doubling, ordinary Gram positivity, conditional squares, response-norm
extremality, Ellis minimal ideals, and block sums do not prove either one.

### Quantifier audit

* One fixed order permutation is chosen only after taking a bad subsequence.
* Every original pairwise gap becomes a sum of positive simple gaps; finite
  sums remain separated without cancellation.
* Fubini sums use independent indices.  Synchronized doubles are never
  identified with them.
* The product law uses mixing of orders below `r` only for the first proper
  marginals and ordinary twofold mixing for the second tensor step.
* The block-IP conclusion is ordinary and universal over all nonempty
  finite block sums, but it is not a subsequence conclusion.
* The WAP/parity stress is an abstract fixed-marginal model, not a claimed
  counterexample for a `Z`-automorphism.

The route is blocked at the defect-preserving recurrence promotion.  In
the actual semigroup dynamics, product is attracting and the defect is
supported precisely on the nonrecurrent sparse layer.
