# R-276: convex blocks and Ramsey spreading do not remove the full-coalition scale

## 0. Scope and verdict

Fix a least failed order `r=s+1>=3`, normalize a bad row by

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)| -> infinity,
```

and use the R-109 ordered sum-grid hierarchy.  This note tests a possible
upgrade based on Mazur convex blocks, Banach--Saks averaging, and Ramsey
uniformization of the scale indices.

There is one useful exact positive result.  If a uniformly bounded operator
sequence has a weak-operator limit, then one can choose **one common sequence
of tail convex blocks** which converges strongly not only at the first level,
but simultaneously for every prescribed finite list of diagonal tensor
powers.  Consequently

```text
sum_m alpha_m V_m^(tensor q)
       - (sum_m alpha_m V_m)^(tensor q) -> 0 strongly             (0.1)
```

for every fixed `q` included in the construction.  There is an analogous
finite-coded graph-kernel statement: on `q` genuinely independent anchor
states, a common random scale can be replaced, in every fixed finite
quotient, by `q` independently sampled scales.

This exactly handles a **proper** family of complete slabs, because at a
least failed order at most `s=r-1` such slabs have product law.  It does not
handle the target slab together with all `s` input slabs.  That last
replacement is a full `r`-coalition assertion.  The error is invisible on
every proper marginal and is precisely where the conditional noise of the
target channel may remain shared.

Two fixed-system stresses make the boundary sharp.

1. A pairwise/properly independent invariant joining of `r` copies of one
   Bernoulli shift has a frozen top character `H` which is independent of
   every proper coordinate coalition.  For the same time index the product
   of the `r` shifted coordinate characters is identically `H`; for
   independently averaged time indices it tends strongly to zero.  Thus the
   full-coalition common-index/independent-index gap tends to one although
   every proper marginal is an exact product of mixing systems.
2. A rotating version has a top eigenfunction of order `s`.  Cesaro blocks
   kill the eigenfunction at the first level, while the diagonal `s`-th
   tensor block fixes its `s`-fold tensor.  This gives an exact norm-one
   countercheck to using Banach--Saks only before tensoring.  Simultaneous
   tensor Mazur blocks avoid the logical error, but only by retaining the
   cyclic top sector along a weakly convergent residue subsequence.

Topological Ramsey extraction gives uniform limits on each order chamber.
It gives order-indiscernibility, not equality of the chamber limits and not
axis exchangeability.  Averaging the chamber laws makes them
axis-exchangeable, but introduces one common hidden chamber label across all
slabs:

```text
sum_o w_o nu_o^(tensor q)   versus
       (sum_o w_o nu_o)^(tensor q).                              (0.2)
```

Their difference is already a variance for `q=2`.  Sampling the chamber
label independently in different slabs repairs (0.2), but destroys the
single global assignment of one physical scale to each axis.  Hence neither
convex blocking nor Ramsey symmetrization produces the fresh-noise medial
law.  The surviving step is an origin-sensitive theorem on the full
coalition, not a further compactness selection.

---

## 1. A simultaneous tensor Mazur theorem

The following lemma is the correct form of the diagonal-average argument.
It is useful because it states exactly what can, and what cannot, be obtained
from weak operator convergence.

### Theorem 1.1 (one block sequence for all prescribed tensor words)

Let `H_a,K_a`, `a in N`, be separable Hilbert spaces.  For each `a`, let

```text
V_m^a:H_a->K_a,       sup_m ||V_m^a|| <= C_a,
V_m^a -> V^a                         in WOT.           (1.1)
```

Let `W` be a countable collection of finite words
`w=(a_1,...,a_q)`.  There are finitely supported probability vectors
`alpha_N=(alpha_(N,m))_m`, with pairwise disjoint supports tending to
infinity, such that, putting

```text
B_N^a=sum_m alpha_(N,m)V_m^a,
D_N^w=sum_m alpha_(N,m)
                  (V_m^(a_1) tensor ... tensor V_m^(a_q)),       (1.2)
```

one has simultaneously

```text
B_N^a -> V^a                                      in SOT,
D_N^w -> V^(a_1) tensor ... tensor V^(a_q)        in SOT          (1.3)
```

for every letter and word which occurs in `W`.  Consequently

```text
D_N^w-(B_N^(a_1) tensor ... tensor B_N^(a_q)) ->0 in SOT.        (1.4)
```

The supports may be required to lie beyond any prescribed increasing
sequence of lower cutoffs.

#### Proof

First, for every fixed word `w`,

```text
V_m^(a_1) tensor ... tensor V_m^(a_q)
 -> V^(a_1) tensor ... tensor V^(a_q)               in WOT.      (1.5)
```

Indeed, a matrix coefficient between elementary tensors is the product of
the corresponding matrix coefficients in (1.1).  It therefore converges to
the required product.  Elementary tensors are dense and the operator norms
in (1.5) are bounded by `product_j C_(a_j)`, so the conclusion extends to
all matrix coefficients.

Enumerate dense sets in every source Hilbert space in (1.1) and (1.5).
At stage `N`, retain the first `N` operator/word conditions and the first
`N` source vectors for each of them.  Form the finite Hilbert direct sum of
the error vectors

```text
(V_m^a-V^a)x,
[(tensor_j V_m^(a_j))-(tensor_j V^(a_j))]xi.          (1.6)
```

By (1.1) and (1.5), the vector sequence (1.6) converges weakly to zero.
Mazur's lemma says that zero belongs to the norm closure of the convex hull
of every tail.  Choose one finite convex combination of a tail which makes
the norm of the whole direct-sum vector less than `1/N`.  Start the next
tail after the largest index just used.  This gives disjoint supports and
proves (1.3) on dense sets.  The uniform operator bounds extend it to every
source vector.

Finally, strong convergence and uniform boundedness are stable under finite
tensor products.  On an elementary tensor the relevant estimate is the
telescoping bound

```text
||(tensor_j B_N^(a_j)-tensor_j V^(a_j))(tensor_j x_j)||
 <= sum_t ||(B_N^(a_t)-V^(a_t))x_t||
       product_(j<t) C_(a_j)||x_j||
       product_(j>t) C_(a_j)||x_j||.                 (1.7)
```

Together with the second part of (1.3), this proves (1.4).  QED.

### 1.1 What (1.4) means probabilistically

Expanding the tensor of the convex average gives

```text
tensor_(j=1)^q B_N^(a_j)
 =sum_(m_1,...,m_q) product_j alpha_(N,m_j)
       tensor_j V_(m_j)^(a_j).                       (1.8)
```

Thus (1.4) compares one **common** random index `m` in all `q` factors
with `q` independent indices `m_1,...,m_q`.  The conclusion is valid only
after the tensor words themselves have been included in the Mazur direct
sum.  Strong convergence of `B_N` alone does not imply convergence of
`D_N`; Section 5 gives an exact norm-one stress.

If `(V_m)` has only a WOT cluster point, separability and boundedness allow
one first to select a WOT-convergent subsequence and then apply the theorem.
This selection may retain a unitary or compact top sector.  Convex averaging
does not prove that the selected limit is the product projection.

---

## 2. The graph-kernel form on independent anchors

The pullback by a multi-coordinate graph need not be a bounded map from
`L^2(mu^s)` to `L^2(mu)`: its finite-stage remote marginal can be singular.
For fixed bounded tests one can nevertheless use the vector form of Mazur's
lemma without making an illegitimate `L^2` operator assertion.

Let `phi_m:X->Y` be measurable maps and suppose

```text
(id,phi_m)_*mu -> lambda(dx,dy)=mu(dx)kappa_x(dy)     (2.1)
```

on a countable determining algebra, hence on all fixed bounded rectangular
tests after the usual approximation.  For bounded `psi` put

```text
v_(m,psi)(x)=psi(phi_m(x)),
Kpsi(x)=int psi(y)dkappa_x(y).                        (2.2)
```

Then

```text
v_(m,psi) -> Kpsi weakly in L^2(mu).                  (2.3)
```

The uniform `L^infty` bound supplies the required `L^2` boundedness.

### Proposition 2.1 (common versus independent randomized graph scales)

Fix `q`, a countable collection of bounded tests on `Y`, and a countable
collection of finite measurable partitions of `Y`.  There are tail convex
blocks `alpha_N` such that, simultaneously for all fixed selected tests,

```text
b_(N,psi)(x)=sum_m alpha_(N,m)psi(phi_m(x))
                    ->Kpsi(x)                         in L^2(mu), (2.4)

d_N(x_1,...,x_q)
 =sum_m alpha_(N,m) product_(a=1)^q psi_a(phi_m(x_a))
                    ->product_a Kpsi_a(x_a)       in L^2(mu^q). (2.5)
```

Consequently

```text
d_N-product_a b_(N,psi_a)(x_a) ->0 in L^2(mu^q).     (2.6)
```

Equivalently, let

```text
Q_N^diag(x_1,...,x_q)
 =sum_m alpha_(N,m)
       delta_(phi_m(x_1),...,phi_m(x_q)),             (2.7)

Q_N^ind(x_1,...,x_q)
 =tensor_(a=1)^q [sum_m alpha_(N,m)delta_(phi_m(x_a))]. (2.8)
```

For every fixed finite partition `P` of `Y`,

```text
int ||P^q_*Q_N^diag-P^q_*Q_N^ind||_TV dmu^q ->0.      (2.9)
```

#### Proof

For fixed `psi_1,...,psi_q`, the tensor vector

```text
v_(m,psi_1) tensor ... tensor v_(m,psi_q)             (2.10)
```

converges weakly in `L^2(mu^q)` to
`tensor_a Kpsi_a`: test first against elementary tensors and use (2.3),
then use density and the uniform `L^infty` bounds.  Apply Mazur's lemma to
one finite direct sum containing the vectors in (2.3) and (2.10), and use
a diagonal construction over the countable list.  This proves (2.4)--(2.5).
The product in (2.6) converges in `L^2` by bounded telescoping.

For (2.9), apply (2.6) to the indicators of all atoms of `P`.  Pointwise
total variation on the finite quotient is half the sum of the absolute
cell-probability differences.  Therefore

```text
int TV <= (1/2) sum_((A_1,...,A_q) in P^q)
 ||d_N(1_(A_1),...,1_(A_q))
       -product_a b_(N,1_(A_a))||_1,                 (2.11)
```

and every term tends to zero by (2.6).  QED.

### 2.1 Application to proper slabs

At any fixed level of the R-109 hierarchy, every proper family of the
distinguished complete slabs has product law.  Proposition 2.1 therefore
allows the common scale index used on any fixed `q<=s` such slabs to be
replaced by independently sampled indices, after finite coding and convex
blocking.  The choice is rate-free: first fix the finite tests and desired
error, then choose a sufficiently late block.

This is stronger than an informal Banach--Saks claim and weaker than fresh
noise.  Fresh generation of the target slab conditional on all `s` input
slabs is tested by a function of **all `r=s+1` slabs**.  Their law is the
nonproduct joining itself, not a product measure, so neither (1.5) nor
(2.10) applies.

---

## 3. The exact full-coalition remainder

Let `Lambda` be a proper-product joining of `r` copies of a state space
`(Z,nu)`.  Thus every proper marginal is `nu^J`.  For bounded arrays of
functions `f_(a,m)` and a probability vector `alpha`, define

```text
Delta_alpha(f_0,...,f_s)
 =int [sum_m alpha_m product_(a=0)^s f_(a,m)(z_a)
       -product_(a=0)^s(sum_m alpha_m f_(a,m)(z_a))]
       dLambda(z).                                    (3.1)
```

The first term uses one common scale; the second expands into independent
scale indices.  If one factor is identically one, (3.1) is an integral over
a proper product marginal and Proposition 2.1 controls it after the
appropriate block choice.  There is no such reduction when every factor is
present.  The multilinear functional (3.1) is a pure full-coalition term.

In a sum-grid argument, Bayes reversal from the anchor-to-arms kernel to
the target-given-inputs channel requires exactly these `r`-factor tests.
Knowing (3.1) after deleting any one factor gives every proper marginal of
the desired conditional coupling, but does not determine its target noise.
Replacing that noise by independent copies is the fresh-noise assumption
identified in R-109.

There is also an analytic reason the proper-product Hilbert argument stops
here.  Multiplication of coordinate functions defines an isometry on the
product law,

```text
tensor_a L^2(nu) -> L^2(nu^r),                        (3.2)
```

but need not extend to a bounded map into `L^2(Lambda)` when `Lambda` is
singular.  For a nontrivial mixing transformation the underlying measure is
nonatomic, and every finite convex combination of graph joinings remains
supported on a finite union of product-null graphs.  Finite partitions hide
this singularity, but their operator bounds need not be uniform as the
partition is refined.

In fact, invariance makes the boundary sharper.  Since mixing implies that
`T^(times r)` is ergodic on `mu^r`, the absolutely continuous part of any
invariant joining has constant Radon--Nikodym density.  Thus

```text
Lambda=c mu^r+(1-c)Lambda_s,                          (3.3)
```

where `Lambda_s` is singular (when `c<1`).  A nonproduct top defect must
live in the singular component.  Strong convergence in the product Hilbert
space therefore cannot simply be integrated against the bad part of the
joining.

---

## 4. A fixed Bernoulli joining with an exact norm-one coalition gap

This example uses one fixed mixing transformation and fixed coordinate
observables.  It is not asserted to be an off-diagonal limit; it tests the
proposed inference from proper-product slabs and common-scale averaging.

Let `G` be a nontrivial finite abelian group, let

```text
X=G^Z,       mu=Haar,       (Tx)_n=x_(n+1),           (4.1)
```

and choose a nontrivial character `chi` of `G`.  The Bernoulli shift `T` is
mixing of all orders.  Choose independently

```text
A uniform on G,
Y_0,...,Y_(r-2) iid with law mu,                       (4.2)
```

and define the last process by

```text
Y_(r-1)(n)=A-sum_(i=0)^(r-2)Y_i(n).                   (4.3)
```

Let `Lambda` be the law of `(Y_0,...,Y_(r-1))`.

### Lemma 4.1

`Lambda` is invariant under `T^(times r)`, and every proper coordinate
marginal is `mu^J`.

#### Proof

The relation

```text
sum_(i=0)^(r-1)Y_i(n)=A                               (4.4)
```

is unchanged by the diagonal shift, while the iid Haar source processes
are shift invariant; hence `Lambda` is invariant.  A marginal omitting the
last process is visibly product Haar.  If the marginal contains the last
process but omits `Y_j`, then, conditional on `A` and all the other source
processes, the map

```text
Y_j -> A-sum_(i!=r-1)Y_i                              (4.5)
```

is a Haar-preserving affine bijection of `G^Z`.  Thus the last process is
Haar and independent of all retained processes.  The same argument works
after omitting more coordinates.  QED.

Put

```text
f(x)=chi(x_0),
H(Y)=product_(i=0)^(r-1)f(Y_i)=chi(A).                (4.6)
```

Then `|H|=1`, `E H=0`, and

```text
E(H | any proper coordinate coalition)=0.            (4.7)
```

Moreover, for every integer `n`,

```text
product_(i=0)^(r-1) f(T^nY_i)=H.                     (4.8)
```

Let `alpha_N` be uniform on `n=0,...,N-1` and write

```text
c_N(x)=N^(-1)sum_(n<N)f(T^n x).                      (4.9)
```

The characters in (4.9) are orthonormal, so

```text
||c_N||_(L2(mu))=N^(-1/2).                           (4.10)
```

The common-index and independent-index full-coalition expressions are

```text
D_N=N^(-1)sum_(n<N)product_i f(T^nY_i)=H,
I_N=product_i c_N(Y_i).                               (4.11)
```

Since every factor in `I_N` has modulus at most one,

```text
||I_N||_(L2(Lambda))<=||c_N(Y_0)||_2=N^(-1/2),
||D_N-I_N||_2 >=1-N^(-1/2).                          (4.12)
```

Thus the gap tends to one.  On every proper coordinate marginal, by
contrast, the shifted product characters form an orthonormal sequence and
both the common-index average and the independently averaged expression
tend to zero.  The defect in (4.12) is literally invisible to every proper
slab.

This example is a properly independent self-joining of one mixing system,
not an abstract XOR table.  What it lacks is the assertion that `Lambda`
arises as the separated off-diagonal limit of that Bernoulli shift (it does
not).  Therefore it is not a counterexample to multiple mixing.  It proves
that a convex-block proof must use a new property of off-diagonal origin
which excludes or descends the frozen top character; proper slabs,
invariance, and mixing of every coordinate factor do not do so.

---

## 5. Why first-level Banach--Saks averaging cannot be tensorized afterward

There is a separate logical trap in choosing convex blocks only for
`V_m` and then asserting the same conclusion for diagonal tensor powers.
The next fixed joining makes the failure exact.

Take `G=Z/sZ`, `s>=2`, and modify (4.3) to

```text
sum_(i=0)^(r-1)Y_i(n)=A+n mod s.                     (5.1)
```

The law is invariant under the diagonal shift because the shift sends
`A` to `A+1`; every proper coordinate marginal remains product Bernoulli
by the proof of Lemma 4.1.  With

```text
zeta=exp(2 pi i/s),       H=zeta^A,                   (5.2)
```

the Koopman operator `U` of the diagonal joining system satisfies

```text
UH=zeta H.                                            (5.3)
```

For `N` divisible by `s`, let

```text
B_N=N^(-1)sum_(n<N)U^n,
D_N=N^(-1)sum_(n<N)(U^n)^(tensor s).                  (5.4)
```

Then

```text
B_NH=0,
D_N(H^(tensor s))=H^(tensor s),
B_N^(tensor s)(H^(tensor s))=0.                       (5.5)
```

Hence

```text
||(D_N-B_N^(tensor s))H^(tensor s)||=1.               (5.6)
```

All objects and observables in (5.1)--(5.6) are fixed; no moving coding is
used.

There is no conflict with Theorem 1.1.  The raw sequence `U^n` does not
converge weakly on `H`; its matrix coefficient cycles through the `s` roots
of unity.  A Ramsey/WOT subsequence with constant residue modulo `s`
retains a unit-modulus action on `H`, and its diagonal tensors are then
compatible.  Averaging all residues kills `H` at the first level but cannot
kill `H^(tensor s)`.  Thus a correct Mazur construction must include all
needed tensor words from the outset.  Doing so prevents the false step, but
does not remove the top cyclic sector: it selects a compatible cluster in
which that sector survives.

---

## 6. What topological Ramsey extraction actually gives

The compactness statement useful here is the following standard fusion
form of infinite Ramsey.

### Proposition 6.1 (uniform order-chamber spreading)

For every `d>=1`, let `K_d` be compact metrizable and let

```text
F_d:{injective d-tuples of natural numbers}->K_d.     (6.1)
```

There is an infinite set `M={m_1<m_2<...}` such that, for every fixed `d`
and every permutation `pi in S_d`, a limit `L_(d,pi)` exists with

```text
F_d(m_(k_(pi(1))),...,m_(k_(pi(d)))) -> L_(d,pi)     (6.2)
```

uniformly over all `k_1<...<k_d` whose minimum tends to infinity.

#### Proof

For an unordered `d`-set `A={a_1<...<a_d}`, use the compact vector color

```text
C_d(A)=(F_d(a_(pi(1)),...,a_(pi(d))))_(pi in S_d)
       in K_d^(d!).                                   (6.3)
```

At accuracy `1/j`, color by a finite `1/j`-net in the product compactum.
Apply infinite Ramsey successively to the finitely many dimensions and
accuracies considered up to stage `j`, taking nested infinite homogeneous
sets.  A diagonal fusion chooses `m_j` from the `j`-th set.  For every fixed
`d`, the tail oscillation of (6.3) tends to zero, so it is Cauchy uniformly
on tail `d`-sets.  Compactness gives the vector limit, whose components are
(6.2).  QED.

For sum grids, take `K_d` to be the compact space of coded grid laws for a
countable determining family and diagonalize over the codings.  Finite time
addition gives the exact covariance

```text
F_d(m_(pi(1)),...,m_(pi(d)))
   =P_pi*F_d(m_1,...,m_d),                            (6.4)
```

where `P_pi` relabels the grid axes.  Proposition 6.1 therefore gives

```text
L_(d,pi)=P_pi*L_(d,id).                               (6.5)
```

It does **not** give

```text
P_pi*L_(d,id)=L_(d,id).                               (6.6)
```

Statement (6.5) is order-indiscernibility/covariance; (6.6) is axis
exchangeability and is a limit-interchange assertion.  The elementary
color `1_(i<j)` has two different order-chamber values on every infinite
subsequence, so Ramsey selection alone can never identify the chambers.

### 6.1 Symmetrizing the chambers reintroduces a diagonal mixture

One can force (6.6) formally by averaging:

```text
bar(eta_d)=1/(d!) sum_(pi in S_d) P_pi*eta_d.          (6.7)
```

But the same global order label `pi` is used in every complete slab.  If a
proper family of `q` slabs has, conditional on `pi`, product law
`nu_pi^(tensor q)`, then after (6.7) its law is

```text
sum_pi w_pi nu_pi^(tensor q),                         (6.8)
```

whereas product slabs with the symmetrized marginal would require

```text
(sum_pi w_pi nu_pi)^(tensor q).                       (6.9)
```

For `q=2` and a bounded real slab test `f`, put
`a_pi=int f dnu_pi`.  The difference between the two `f tensor f` moments
is exactly

```text
sum_pi w_pi a_pi^2-(sum_pi w_pi a_pi)^2
   =Var_w(a_pi).                                      (6.10)
```

Thus symmetrization preserves product slabs only after the chamber laws
have already been proved equal on every test.  Sampling `pi` independently
in different slabs changes (6.8) into (6.9), but no longer assigns a single
scale vector to an axis across the whole grid.  The literal identity

```text
T^(p_i(m)+p_j(n))=T^(p_j(n)+p_i(m))                  (6.11)
```

uses one global `m` and one global `n`; independently permuting or sampling
them in different slabs destroys the grid whose commutativity was meant to
be exploited.

Even an independently supplied axis-exchangeable hierarchy with genuine
proper product slabs would not finish the route: R-249 gives an explicit
all-depth hard tensor hierarchy with axis exchangeability, all conditional
stars, all zero-face channel reductions, and a nonproduct line.  The missing
datum there, as here, is the same-row dynamic graph origin on the full
coalition.

---

## 7. Quantifier and circularity audit

1. The convex blocks are finite probability mixtures of arbitrarily late
   indices.  They require no mixing rate and work for signed or unordered
   physical times.  They do not themselves produce one unweighted physical
   row.
2. Theorem 1.1 must be applied only to uniformly bounded operators on fixed
   Hilbert spaces.  A singular graph pullback from `L^2(mu^s)` is not such an
   operator.  Proposition 2.1 is the legitimate bounded-test replacement.
3. Proposition 2.1 proves common-to-independent replacement on product
   anchor law `mu^q`.  In the hierarchy this licenses `q<=r-1` proper slabs,
   never all `r` slabs.
4. Conditioning on finite partitions does not add the missing slab.  The
   target-given-inputs kernel is tested by one target event and all input
   events, hence by the full coalition.  Taking adjoints before controlling
   this joint law silently assumes the desired Bayes factorization.
5. Strong convergence of the first convex average does not imply (0.1).
   Either include the diagonal tensor words in Mazur's direct sum or face
   the exact failure (5.6).
6. Ramsey uniformization is within each order chamber.  Replacing (6.5) by
   (6.6) is precisely an exchange of ordered weak limits.
7. The Bernoulli constructions in Sections 4--5 are invariant
   proper-product self-joinings of a mixing transformation, not claimed
   off-diagonal limits.  They falsify only the proposed intermediate
   implications and are not candidate counterexamples.
8. If one postulates the full-coalition replacement (3.1) for every level
   of the genuine graph hierarchy, a further argument is still required to
   turn the resulting fresh-noise law into a deterministic common factor or
   a lower-order defect; soft stochastic medial kernels exist.  Thus the
   missing replacement is weaker than the whole conjecture, but it is
   theorem-strength within this route and is not supplied by convexity or
   Ramsey theory.  The combined replacement-plus-endpoint descent would be
   exactly the minimal-failed-order contradiction.

## 8. Strongest lemma and registry status

The strongest unconditional lemma is Theorem 1.1 and its graph-kernel
Corollary 2.1: after a genuine WOT limit, one can choose common tail convex
blocks which make common-index and independent-index sampling strongly
equivalent on every prescribed finite collection of **proper product**
slabs.

The exact unresolved step is to extend this equivalence to the target plus
all `r-1` input slabs while retaining the one-global-scale graph origin.
Section 4 shows that proper-product marginals, diagonal invariance, and
mixing coordinate factors leave a norm-one full-coalition obstruction.
Section 6 shows that Ramsey order homogenization and axis symmetrization do
not remove it.  Reopen the branch only with a new off-diagonal-origin
identity which acts on the singular top coalition itself, rather than with
another convex selection or order-spreading argument.
