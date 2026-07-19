# R-121: ergodic-component recovery by slow invariant selectors

## 0. Outcome

Let `T` be mixing, let

```text
Phi_m(x)=(T^(n_0(m))x,...,T^(n_(r-1)(m))x),
Delta_m=(Phi_m)_*mu,
delta_m=min_(i!=j)|n_i(m)-n_j(m)| -> infinity,               (0.1)
```

and suppose `Delta_m -> lambda`.  R-117 gives, at a least failed
order, the invariant Lebesgue decomposition

```text
lambda=c Pi+(1-c)lambda_perp,       Pi=mu^r,
lambda_perp perpendicular Pi,       0<=c<1.                  (0.2)
```

The singular component does have a precise finite-stage recovery, but it
is a conditioned rather than an unweighted recovery.

**Component-recovery theorem.**  There are measurable sets `B_m subset X`
such that

```text
mu(B_m) -> 1-c,
mu(B_m triangle T^(-k)B_m) -> 0       for every fixed k,       (0.3)
```

and

```text
(Phi_m)_*(mu(.|B_m)) -> lambda_perp.                           (0.4)
```

The selectors can be chosen from finite orbit windows of finite
rectangular tests on the row.  More precisely, for integers `L_m->infinity`
with `L_m<delta_m`, a pre-threshold weight has the form

```text
w_m(x)=1/L_m sum_(k=0)^(L_m-1)
             h_m(T^(n_0(m)+k)x,...,T^(n_(r-1)(m)+k)x),         (0.5)
```

where `0<=h_m<=1` is simple on a finite rectangular algebra, and
`B_m={w_m>1/2}`.  Thus all `r` role windows in (0.5) are pairwise disjoint;
no positivity, ordering, or affine form of the signed times is used.

This is the strongest general recovery available from invariant tests.
The price is exact: the source law in (0.4) is `mu(.|B_m)`, not `mu`.
Although the selectors become invisible to every fixed source test, they
can retain the complete moving-row coefficient.  Ergodicity does not make
an amenable `Z`-action strongly ergodic.

There is also a sharp counterexample to the tempting assertion that a weak
limit of graph joinings, each isomorphic to one fixed mixing system, must
be ergodic.  For one Bernoulli shift we construct commuting involutions
`C_m` such that every graph joining `(Id,C_m)_*mu` is itself mixing, while

```text
(Id,C_m)_*mu -> 1/2 Delta_Id+1/2 Delta_F,                       (0.6)
```

where the two graph measures on the right are distinct invariant ergodic
components.  The component label is pulled back to an explicit
nontrivial almost-invariant majority selector.  The example is stronger
than an abstract convex countermodel: the finite maps are measure-preserving
automorphisms in the centralizer of the same Bernoulli transformation.
They are not powers of that transformation.  Hence the only unused input
in (0.6), exactly as in (0.2), is the common cyclic-power origin.

Extreme-cluster selection, fixed-window deconditioning, tensor powers,
permutation ergodicity, convex blocks, common shifts, and subsequences are
audited below.  None turns (0.4) into an unweighted separated graph limit.

## 1. Setup and invariant separating sets

All measure spaces below are standard probability spaces, completed only
after choosing Borel representatives.  Put

```text
S=T x ... x T  on X^r.                                       (1.1)
```

Every `Delta_m` is `S`-invariant, since

```text
Phi_m(Tx)=S Phi_m(x).                                         (1.2)
```

It is in fact measure-theoretically isomorphic to `(X,mu,T)`: projection
onto any one coordinate is an inverse modulo null sets.  Thus every
`(X^r,Delta_m,S)` is mixing.  This observation alone gives no uniform
mixing rate in `m`.

We first record a standard measurable detail needed for component
selection.

**Lemma 1.1 (invariant singular separator).**  Let `sigma,tau` be mutually
singular `S`-invariant probabilities for an invertible measurable
transformation `S`.  There is an `S`-invariant set `E` modulo both measures
such that

```text
sigma(E)=1,                 tau(E)=0.                           (1.3)
```

**Proof.**  Put `q=sigma+tau` and `f=d sigma/dq`.  Invariance of both
measures and uniqueness of Radon--Nikodym derivatives give
`f o S=f` `q`-almost everywhere.  Mutual singularity says that `f` is the
indicator of a set modulo `q`.  Taking `E={f=1}` and modifying it on the
countable union of the exceptional sets of all integer iterates gives an
invariant representative modulo `q`.  This proves (1.3).  QED.

Apply the lemma to `sigma=lambda_perp`, `tau=Pi`.  Then

```text
lambda(E)=1-c=:a,       lambda_perp(E)=1,       Pi(E)=0.        (1.4)
```

The proof below works more generally for either side of any invariant
two-component singular decomposition

```text
lambda=a sigma+(1-a)tau,       sigma perpendicular tau,        (1.5)
```

with `0<a<1`.

## 2. Exact recovery by finite orbit-window weights

Choose finite algebras `P_j` on `X`, increasing and generating the Borel
sigma-algebra.  Let `Q_j=P_j^(tensor r)` be the finite rectangular algebra
on `X^r`.  Conditional expectations

```text
h_j=E_lambda(1_E|Q_j)                                          (2.1)
```

have versions which are `Q_j`-simple, lie in `[0,1]`, and satisfy

```text
||h_j-1_E||_(L1(lambda)) -> 0.                                 (2.2)
```

For positive integers `L`, define the diagonal orbit average

```text
g_(j,L)=1/L sum_(k=0)^(L-1) h_j o S^k.                         (2.3)
```

Since `E` is invariant,

```text
||g_(j,L)-1_E||_1 <= ||h_j-1_E||_1       for every L,          (2.4)
|g_(j,L) o S-g_(j,L)| <= 2/L              pointwise.           (2.5)
```

The uniformity in `L` in (2.4) is the useful part.  It permits `L` to grow
slowly with the graph index without exchanging two unproved limits.

Fix a countable bounded rectangular determining algebra
`{f_1,f_2,...}` for probabilities on `X^r`, with `|f_l|<=1`.  Choose
integers `j(q)->infinity` so that the right side of (2.4) is at most
`q^(-2)`, and choose any `L_q->infinity`.  For each fixed `q`, convergence
`Delta_m->lambda` applies to the finite rectangular simple functions

```text
g_(j(q),L_q),
f_l g_(j(q),L_q)       (1<=l<=q),
g_(j(q),L_q)(1-g_(j(q),L_q)).                                  (2.6)
```

Indeed every translate of a rectangular atom is again a rectangle.
Therefore there is `M_q`, increasing in `q`, such that for `m>=M_q` all
the corresponding integrals differ from their `lambda` integrals by at
most `q^(-2)`.  Increase `M_q` further so that

```text
delta_m>3L_q               whenever m>=M_q.                    (2.7)
```

Let `q(m)` increase to infinity sufficiently slowly, with
`M_(q(m))<=m`, and put

```text
w_m=g_(j(q(m)),L_(q(m))) o Phi_m.                              (2.8)
```

Equations (1.2), (2.5), and (2.7) give

```text
0<=w_m<=1,
||w_m o T-w_m||_infinity <=2/L_(q(m)) ->0,                     (2.9)
```

and the displayed formula is exactly (0.5).  In particular, all role
windows are disjoint because every two starting times differ by more than
`3L_(q(m))`.  This uses absolute differences only and so retains arbitrary
negative and interlaced times.

The diagonal choice and (2.4)--(2.6) yield

```text
Z_m:=integral w_m dmu -> lambda(E)=a,                           (2.10)
integral f_l(Phi_m x)w_m(x)dmu(x)
       -> integral f_l 1_E dlambda=a integral f_l dsigma,      (2.11)
integral w_m(1-w_m)dmu ->0.                                   (2.12)
```

Thus the normalized weighted graph probabilities

```text
rho_m=(Phi_m)_*(w_m mu/Z_m)                                   (2.13)
```

converge to `sigma`.

The weights can be made literal conditioning events without changing the
limit.  Put

```text
B_m={w_m>1/2}.                                                 (2.14)
```

For `0<=u<=1`,

```text
|1_{u>1/2}-u| <=2u(1-u).                                      (2.15)
```

Hence (2.12) implies

```text
||1_(B_m)-w_m||_1 ->0.                                        (2.16)
```

It follows from (2.9) and invariance of `mu` that

```text
mu(B_m triangle T^(-1)B_m)
 <=2||1_(B_m)-w_m||_1+||w_m-w_m o T||_1 ->0.                  (2.17)
```

Telescoping gives the same assertion for every fixed signed `k`.  Equations
(2.10), (2.11), and (2.16) now prove the announced theorem:

**Theorem 2.1 (conditioned graph recovery).**  Under (1.5), the component
`sigma` is an ordinary weak limit

```text
(Phi_m)_*(mu(.|B_m)) ->sigma,                                  (2.18)
```

where `B_m` satisfies (0.3) and has the separated finite-window form
(0.5), (2.14).  In the R-117 decomposition, `sigma=lambda_perp` and
`a=1-c`.  Consequently every proper coordinate marginal of the limit in
(2.18) is the corresponding product marginal, exactly as in R-117.

The theorem does not assert that the finite conditional source measures
are `T`-invariant or that their graph marginals are self-joinings.  They
are not, in general.

## 3. What ergodicity does and does not decondition

Almost-invariant selectors in an ergodic `Z`-system are weakly trivial but
need not be norm-trivial.

**Lemma 3.1 (weak invisibility of a selector).**  Let `T` be ergodic and
let `0<=u_m<=C` satisfy

```text
||u_m o T-u_m||_1 ->0,             integral u_m dmu ->a.       (3.1)
```

Then, for every `f in L1(mu)`,

```text
integral f u_m dmu ->a integral f dmu.                         (3.2)
```

**Proof.**  It is enough first to take bounded `f`.  Every weak-star cluster
point `u` of `(u_m)` in `L^infinity` is `T`-invariant by (3.1), hence is
the constant `a` by ergodicity.  Thus every subnet has the same weak-star
limit and (3.2) follows.  Truncation gives the `L1` statement.  QED.

For Theorem 2.1 this says

```text
mu(A|B_m)->mu(A)                 for every fixed A.             (3.3)
```

So the conditioning is invisible at every fixed source scale.  But the
test in (2.11) moves with all `r` separated role blocks.  Replacing it by
a fixed `f` is precisely the forbidden exchange of quantifiers.  In the
near-Boolean case,

```text
||1_(B_m)-a||_2^2 ->a(1-a),                                   (3.4)
```

which is positive when `0<a<1`; there is no strong-ergodicity conclusion.

The orbit averages also display the exact double-limit obstruction.  For
fixed `m,j`, equivariance (1.2) and the mean ergodic theorem for `T` give

```text
1/L sum_(k=0)^(L-1) h_j(S^k Phi_m x)
 -> Delta_m(h_j)                 in L2(mu) as L->infinity.      (3.5)
```

Thus a sufficiently fast choice of `L=L(m)` erases the selector and makes
the weighted graph asymptotic to the original unweighted `Delta_m`.  In
contrast, the slow diagonal used in Section 2 takes the graph limit on
each fixed finite window first; (2.4) then retains the invariant component
for arbitrarily large `L_q`.  No rate of (3.5) uniform in the moving row is
provided by twofold mixing.  Both choices are legitimate diagonals, with
different limits.

This answers the proposed ``fixed finite orbit-window weight, then
decondition'' route.  At every fixed stage ergodic averaging eventually
deconditions, but doing so uniformly over the separated graph sequence is
the same missing uniformity as multiple mixing.

### 3.1 A pure-top separated-window selector already exists in Bernoulli

The window shape and privacy of the selector, without its retention of the
given bad coefficient, are not restrictive.  Let `T` be the fair-sign
Bernoulli shift.  Choose disjoint integer intervals
`I_(1,L),...,I_(r,L)`, all of the same odd length `L`, whose mutual
distances tend to infinity, and put

```text
M_(i,L)=sign(sum_(t in I_(i,L)) xi_t),
B_L={product_(i=1)^r M_(i,L)=1}.                               (3.6)
```

The signs `M_(i,L)` are independent and fair.  Hence `mu(B_L)=1/2`, and
`B_L` is independent of the full sigma-algebra generated by any proper
collection of the `r` blocks: after those blocks are revealed, one omitted
fair majority sign remains a one-time pad.  Shifting every interval by one
changes its majority only if its old sum lies within two of zero.  The
binomial maximum-atom bound and a union bound give

```text
mu(B_L triangle T^(-1)B_L)=O(r/sqrt(L)),                       (3.7)
```

and telescoping gives approximate invariance for every fixed signed shift.
Thus a nontrivial, almost-invariant, pure-top selector on pairwise-separated
windows occurs inside an all-order mixing system.  What is special in
Theorem 2.1 is not merely the shape or proper-coalition privacy, but (2.11):
the selector retains the particular limiting full-row coefficient.

## 4. A fixed Bernoulli counterexample to closedness of graph ergodicity

Let

```text
X=({0,1}^Z)^2,            mu=(fair Bernoulli)^2,                (4.1)
```

write points as `(a,b)`, and let `T` be the simultaneous left shift.  For
`m>=1` and `t in Z`, let

```text
s_t^(m)(b)=1{sum_(j=-m)^m b_(t+j)>m}.                           (4.2)
```

The window has odd size, so `s_t^(m)` is a fair bit.  Define

```text
C_m(a,b)=(a xor s^(m)(b),b),                                  (4.3)
F(a,b)=(1-a,b),                                                (4.4)
```

where the xor and complement are coordinatewise.

**Lemma 4.1.**  Every `C_m` is a measure-preserving involution commuting
with `T`.

**Proof.**  Conditional on `b`, (4.3) translates the Haar Bernoulli group
`{0,1}^Z` in the `a` coordinate, hence preserves its law.  It leaves `b`
fixed and applying it twice cancels the same xor mask.  Formula (4.2) is
shift-equivariant, so `C_mT=TC_m`.  QED.

Put

```text
Gamma_m=(Id,C_m)_*mu.                                         (4.5)
```

Projection to the first coordinate is an inverse to the graph
parametrization.  Therefore `(X^2,Gamma_m,T x T)` is isomorphic to the
fixed Bernoulli shift `(X,mu,T)`, and in particular is mixing.

**Lemma 4.2 (slow majority becomes an independent global coin).**  For
every finite `K subset Z`,

```text
(b|_K,(s_t^(m))_(t in K))
 -> (b|_K,(C)_(t in K)),                                      (4.6)
```

where `C` is a fair bit independent of `b|_K`.

**Proof.**  Let `R=max{|t|:t in K}`.  The symmetric difference between
the windows centered at `0` and at `t` has at most `2R` sites.  If their
majorities differ, the sum on their common part lies within `2R` of its
midpoint.  The maximum atom of a binomial distribution with order
`2m+1-O(R)` is `O_R(m^(-1/2))`; summing over the `O_R(1)` possible values
gives

```text
P{there exist t in K:s_t^(m)!=s_0^(m)}=O_R(m^(-1/2)).          (4.7)
```

Conditioning on the finitely many bits `b|_K` shifts the majority threshold
by at most `|K|`.  The same maximum-atom bound shows, uniformly in their
values,

```text
P{s_0^(m)=1|b|_K}=1/2+O_K(m^(-1/2)).                           (4.8)
```

Equations (4.7)--(4.8) prove (4.6).  QED.

Since `a` is independent of `b`, cylinder convergence now gives the exact
limit

```text
Gamma_m ->Gamma:=1/2 Delta_Id+1/2 Delta_F.                     (4.9)
```

The graph measures `Delta_Id` and `Delta_F` are distinct, invariant, and
each isomorphic to the Bernoulli shift.  Hence `Gamma` is not ergodic under
`T x T` although every `Gamma_m` is mixing.

The invariant component label in the limit is the common value of

```text
a'_t xor a_t,                  t in Z.                          (4.10)
```

The one-site cylinder test

```text
h((a,b),(a',b'))=1{a'_0!=a_0}                                 (4.11)
```

pulls back along the finite graph to

```text
B_m={s_0^(m)=1}.                                               (4.12)
```

These sets have measure `1/2` and, by (4.7),

```text
mu(B_m triangle T^(-k)B_m)->0       for every fixed k.         (4.13)
```

Conditioning (4.5) on `B_m` converges to `Delta_F`, while conditioning on
its complement converges to `Delta_Id`.  Thus the selector construction of
Section 2 is sharp even for centralizer graphs of one fixed mixing system.

The maps `C_m` are not powers of `T`, and (4.9) is not a counterexample to
twofold mixing.  Rather, it proves that all of the following statements are
false without the literal cyclic-power condition:

* weak limits of mixing graph joinings are ergodic;
* graph joinings in one fixed centralizer have ergodic weak limits;
* a component may be obtained merely by choosing an extreme cluster point;
* approximate invariant component selectors must be norm-trivial.

## 5. Extreme points and diagonal selection

Suppose first, as one always may after extraction, that the full sequence
`Delta_m` converges to `lambda`.  Then every subsequence and every convex
combination supported on a tail also converges to `lambda`.  Common
diagonal shifts do literally nothing:

```text
S^k_*Delta_m=Delta_m            for all k,m.                    (5.1)
```

Consequently no subsequence, convex block, or common-shift diagonal can
converge to a proper component of `lambda`.

Passing to an extreme point of the compact tail cluster set does not fix
this.  In the Bernoulli construction (4.9), the cluster set is the singleton
`{Gamma}`.  Its only point is trivially extreme in that compact set and in
its closed convex hull, but it is not extreme in the simplex of invariant
measures.  Extremality in a tail hull therefore has no implication for
diagonal ergodicity.  To use invariant-measure extremality one would first
have to prove that the component measures themselves lie in the tail hull;
that is exactly the missing provenance assertion.

There is a related valid but insufficient fact.  If one has not yet fixed
a convergent subsequence and a continuous top witness `ell`, an extreme
point of the closed convex hull of the cluster set may be chosen in the
face maximizing `Re ell`.  This can preserve a defect.  It still need not
be an ergodic invariant measure: the singleton example already has this
form for suitable affine functionals.  Convex extremality in a restricted
orbit hull cannot replace extremality in the full invariant simplex.

## 6. Tensor powers and permutation operations

Write abstractly

```text
lambda=(1-a)tau+a sigma.                                      (6.1)
```

For every fixed `N`,

```text
Delta_m^N ->lambda^N
 =sum_(epsilon in {0,1}^N)
   a^(|epsilon|)(1-a)^(N-|epsilon|)
   tensor_(j=1)^N nu_(epsilon_j),                              (6.2)
```

where `nu_1=sigma`, `nu_0=tau`.  Coordinate permutations merely permute
the branch word `epsilon`; symmetrization replaces it by its Hamming
weight.  It does not select the all-`sigma` word.

The finite-stage conditioned event

```text
B_m^N=B_m x ... x B_m                                        (6.3)
```

does recover `sigma^N`, but has probability tending to `a^N` and is again
an almost-invariant source conditioning.  Conditioning on exactly one or
on a prescribed number of successes produces the corresponding binomial
mixture in (6.2), not an unweighted graph limit.  To choose a uniformly
random successful coordinate one must observe the labels `1_(B_m)`; this
is still label-dependent conditioning.

Passing to infinitely many replicas does not help.  Under `lambda^infinity`
the branch labels are iid Bernoulli(`a`).  The finite-permutation invariant
sigma-algebra is trivial, while the empirical frequency is the deterministic
number `a`.  Thus permutation ergodicity erases rather than synchronizes a
common component label.  The event that every replica is in the singular
component has probability `a^N` at level `N` and tends to zero; normalizing
it requires densities `a^(-N)`, which are not uniformly bounded.  Tensor
powers therefore amplify the cost of selection without restoring the
source measure.

All statements remain valid if `tau=Pi`, `sigma=lambda_perp`, and every
proper role marginal is product.  Tensoring and permuting preserve those
proper marginal identities, but they do not lower the number of roles
needed to see the component label.

## 7. Quantifier and provenance audit

1. **Arbitrary signed configurations.**  Only `delta_m` in (0.1) is used.
   Common shifts by `0,...,L_m-1` leave every pairwise difference unchanged,
   and (2.7) makes the entire role windows disjoint.  The times need not be
   ordered or positive.
2. **Ordinary convergence.**  The slow diagonal is chosen against one
   countable determining algebra.  Equations (2.10)--(2.13) give ordinary
   convergence of the resulting conditioned probabilities, not Cesaro or
   density-one convergence.
3. **No continuity of Lebesgue decomposition.**  The decomposition is made
   only after `lambda` exists.  Its component is pulled back by explicit
   finite simple tests and a diagonal argument; no componentwise weak
   continuity is asserted.
4. **Finite algebra extension.**  The determining-algebra diagonal gives a
   probability limit; uniform boundedness and a monotone-class argument
   extend the equality to all measurable sets.  Threshold replacement is
   controlled by (2.15), uniformly for all bounded tests.
5. **Proper marginals.**  They are inherited by `lambda_perp` from R-117.
   No product marginal is claimed for a finite conditioned graph measure.
6. **Ergodicity versus strong ergodicity.**  Lemma 3.1 proves precisely the
   weak conclusion available from ergodicity.  Equation (3.4) and the
   explicit majority selectors prevent an illicit norm conclusion.
7. **Graph versus cyclic graph.**  The stress example uses genuine
   measure-preserving centralizer automorphisms and mixing graph systems,
   but not powers `T^n`.  It therefore invalidates general graph-compactness
   lemmas without purporting to realize a separated off-diagonal limit.
8. **No component-to-proof circularity.**  Theorem 2.1 recovers the
   component only after changing the source measure.  Turning (2.18) into
   `(Phi'_m)_*mu` for new unweighted separated power rows would be an
   origin-sensitive component-selection theorem.  No such step is used or
   called routine.

## 8. Status and exact remaining assertion

The invariant-separator lemma, slow-window conditioned recovery, Boolean
thresholding, weak-invisibility theorem, double-limit ledger, Bernoulli
centralizer counterexample, and tensor/permutation audit are complete.
They give a positive answer to the limited question of how much of the
singular component can be recovered at finite stages:

```text
unweighted graph + nontrivial almost-invariant source conditioning.        (8.1)
```

They also prove that mixing of every finite graph system, centralizer
origin, extremality in the tail hull, finite tensor powers, and permutation
ergodicity do not remove that conditioning.

For the actual Rokhlin problem, the remaining assertion is a specifically
cyclic deconditioning theorem: use that every role map in (0.1) is a power
of the same generator to replace the almost-invariant full-row selectors
`B_m` by new **unweighted** separated power rows while retaining a
nonproduct coefficient, or else prove directly that selectors of the
special form (0.5) cannot satisfy (2.11).  Either formulation eliminates
the R-117 singular residual and is therefore equivalent in theorem strength
to the least-order multiple-mixing step.  The results here isolate its
precise missing input; they do not prove it.
