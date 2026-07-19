# R-338 — Extremal graph clusters versus diagonal singular components

## 0. Scope and comparison with the existing component route

Let `r>=3` be a least failed order and let

```text
Phi_m(x)=(T^(n_0(m))x,...,T^(n_(r-1)(m))x),
Delta_m=(Phi_m)_*mu ->lambda!=Pi,
Pi=mu^r,
min_(i!=j)|n_i(m)-n_j(m)|->infinity.                       (0.1)
```

Write `S=T^(times r)`.  This note does **not** repeat the following already
registered results.

* R-117 proves the canonical invariant Lebesgue split

  ```text
  lambda=c Pi+(1-c)lambda_perp,
  lambda_perp perpendicular Pi,       0<=c<1,              (0.2)
  ```

  with every proper marginal of `lambda_perp` product, and proves the exact
  tensor common mass `c^N`.
* R-121 proves that finite common-shift orbit averages recover
  `lambda_perp` only after conditioning the source on almost invariant sets
  `B_m`; it also gives the Bernoulli-centralizer sequence of mixing graph
  systems with a nonergodic graph limit.  That sequence is not made from
  powers of one generator.
* R-323 proves compact graph-hull extremization and shows, using stationary
  noisy parity, that tensor hypothesis testing and ambient ergodic
  extremality do not force a multiplicative-domain or hard rectangular
  endpoint.

The additional content here is deliberately narrow.

1. The two relevant extreme boundaries are identified and compared
   exactly.  In the full invariant all-proper-product class, extreme means
   diagonally ergodic.  In the closed convex graph hull, a nonproduct
   extreme retains ordinary graph provenance, but its canonical singular
   split yields a sharp alternative: it is already singular, or its
   normalized singular residual lies outside the graph hull.  If it is
   singular but nonergodic, a positive set of its ergodic components lies
   outside the graph hull.  Thus component saturation is precisely the
   extra theorem needed to combine graph provenance with diagonal
   ergodicity/singularity.
2. The product-overlap coefficient is upper semicontinuous, in the wrong
   direction for minimizing the product part.  Literal separated power
   graphs of one Bernoulli shift give the sharp jump from overlap zero to
   overlap one.  Those same graphs have perfect singular-support tests at
   every stage, and every fixed tensor power preserves their cyclic graph
   provenance, yet all fixed rectangular tests converge to product.  This
   is a cyclic-power stress showing why hypothesis testing cannot furnish a
   fixed rectangular/unit-modulus witness.

No new cyclic deconditioning identity is obtained.  The exact surviving
gap remains the one in R-121: pass a diagonal ergodic/singular component,
or its almost invariant selector, back to an **unweighted** ordinary limit
of powers of the same `T`.  Even after that, R-323's soft-parity stress says
that singular ergodicity alone is not a hard endpoint.

All times below are signed.  Only absolute pairwise separation is used.

---

## 1. The two convex boundaries

Let `C=C_r(T)` be the compact set of ordinary weak limits in (0.1), and put

```text
K=closed convex hull C.                                      (1.1)
```

Let

```text
P={eta:S_*eta=eta and
       (pi_I)_*eta=mu^I for every proper I subset [r]}.       (1.2)
```

At a least failed order, `C subset P`.  The set `P` is compact convex.
The product `Pi` lies in `C`: for each finite family of rectangles, choose
the row entries successively, taking the next signed time outside a
prescribed finite set and using twofold mixing against the already fixed
product of translates; diagonalize over a countable determining family.

R-117 gives, for every `eta in P`,

```text
eta=c(eta)Pi+(1-c(eta))eta_perp,                         (1.3)
```

where the second term is omitted at `c=1`, and otherwise `eta_perp` is
invariant, singular to `Pi`, and again belongs to `P`.

### Theorem 1.1 (ambient extreme boundary)

```text
Ext(P)={eta in P:(X^r,eta,S) is ergodic}.               (1.4)
```

Every nonproduct member of `Ext(P)` is singular to `Pi`.

#### Proof

An `S`-ergodic probability is extreme in the full invariant-measure
simplex.  Conversely, project the diagonal ergodic decomposition of
`eta in P` to any proper role set `I`.  Its barycenter is `mu^I`, which is
ergodic for `T^(times I)` and hence extreme.  Thus almost every diagonal
ergodic component again has marginal `mu^I`; intersecting the finitely many
conull sets puts almost every component back in `P`.  A nonergodic `eta`
therefore has a nontrivial convex decomposition inside `P`.

If an ergodic `eta!=Pi` had `c(eta)>0`, (1.3) would be a nontrivial
invariant convex decomposition.  Hence `c(eta)=0`.  QED.

This proves the ambient statement asked for in the component route: any
nonproduct `lambda` has positive ergodic-decomposition mass on nonproduct
elements of `Ext(P)`, and each such element is singular to `Pi`.  It does
not give graph provenance.

R-323 and Milman's converse to Krein--Milman give

```text
Ext(K) subset C.                                           (1.5)
```

Moreover `K` has a nonproduct extreme point whenever `C` has a nonproduct
point: maximize a continuous affine rectangle functional which separates
that point from `Pi`, and take an extreme point of the maximizing face.

### Theorem 1.2 (exact graph-hull extreme dichotomy)

Let `eta in Ext(K)` be nonproduct and use (1.3).  Then

```text
c(eta)=0,
```

or

```text
eta_perp notin K.                                          (1.6)
```

If `c(eta)=0` but `eta` is not diagonally ergodic, then its diagonal
ergodic-component distribution gives positive mass to `P setminus K`.

#### Proof

If `0<c(eta)<1` and `eta_perp in K`, then (1.3), with `Pi in K`, is a
nontrivial convex decomposition of `eta` inside `K`, contradicting
`eta in Ext(K)`.  This proves (1.6).

Now suppose `c(eta)=0` and let `theta` be its nontrivial diagonal ergodic
decomposition.  By Theorem 1.1, `theta` is supported on `P`.  If it were
supported on `K`, it would express the extreme point `eta` as a barycenter
of points of `K`; extremality would force `theta=delta_eta`, contrary to
nonergodicity.  QED.

Theorem 1.2 is the strongest safe combination of R-117 and R-323.  It
identifies exactly what a graph-hull maximizer can force, without calling
restricted convex extremality diagonal ergodicity.

### Corollary 1.3 (component saturation would close the extremal mismatch)

If `K` satisfied

```text
eta in K => almost every diagonal ergodic component of eta lies in K,
                                                               (1.7)
```

then `Ext(K) subset Ext(P)`.  Hence a nonproduct graph-hull extreme would
be an ordinary graph cluster which is diagonally ergodic and singular to
`Pi`.

Condition (1.7) is not known.  R-121 supplies only conditioned graph
recovery of a positive-mass invariant component.  Turning that conditioned
recovery into (1.7) is the cyclic-power deconditioning problem, not a
formal consequence of compactness.

---

## 2. Why overlap cannot be minimized by compactness

Define the product-overlap coefficient on invariant probabilities by

```text
c(eta)=sup{a in [0,1]:eta>=a Pi}.                        (2.1)
```

For `eta in P`, this is exactly the coefficient in (1.3).

### Lemma 2.1 (upper semicontinuity, sharp)

The function `c` is upper semicontinuous in the weak joining topology.
It is not lower semicontinuous, even along literal separated cyclic power
graphs of one fixed Bernoulli shift.

#### Proof

Suppose `eta_j->eta` and pass to a subsequence on which
`c(eta_j)->a=limsup_j c(eta_j)`.  The positive measures

```text
eta_j-c(eta_j)Pi
```

converge weakly to `eta-aPi`, which is positive.  Hence `c(eta)>=a`.

For sharpness, let `T` be an atomless Bernoulli shift and, for any fixed
`r>=2`, put

```text
Delta_m=(Id,T^m,...,T^((r-1)m))_*mu.                    (2.2)
```

Each `Delta_m` is supported on a measurable graph of one source point and
is singular to `Pi`, so `c(Delta_m)=0`.  Bernoulli mixing of all orders
gives `Delta_m->Pi`, while `c(Pi)=1`.  QED.

Thus the singular mass `1-c` is lower semicontinuous.  Compactness
therefore supplies minima of singular mass, not maxima, and supplies
maxima of the product overlap, whose trivial maximizer is `Pi`.  It cannot
be used to select `c=0` from the existence of one nonproduct point.

---

## 3. Literal power-graph stress against fixed hypothesis witnesses

Continue with (2.2).  Put

```text
G_m={(x_0,...,x_(r-1)):x_i=T^(im)x_0 for every i}.       (3.1)
```

Projection to the first coordinate identifies `(X^r,Delta_m,S)` with the
mixing system `(X,mu,T)`.  Atomlessness and Fubini give

```text
Delta_m(G_m)=1,              Pi(G_m)=0.                  (3.2)
```

Hence the equal-prior Bayes error for testing `Delta_m` against `Pi` is
zero at every graph stage.  Nevertheless

```text
Delta_m->Pi,                                                (3.3)
```

so every fixed finite rectangular test has expectation converging to its
product expectation.  The perfect invariant support test `1_(G_m)` must
move with the graph stage.

For every fixed `N`, regrouping independent copies into `r` superroles
gives

```text
Delta_m^N in graph{(T^(times N))^(im):0<=i<r},
Delta_m^N->Pi^N.                                           (3.4)
```

Every left-hand law is still singular and has a zero-error graph-support
test, while every fixed finite-copy rectangular test converges to product.
The same statement on a countable tensor product means convergence on
each fixed finite-copy cylinder.  Thus tensor powers do preserve exact
unweighted cyclic graph provenance, but perfect hypothesis tests still do
not yield one fixed rectangular witness, much less a balanced unit-modulus
one with expectation of modulus one.

This stress is complementary to R-117.  For the limiting bad law in
R-117, the exact Bayes error between `lambda^N` and `Pi^N` is `c^N/2`.
Using its separating event to isolate the residual is conditioning.  At
the finite graph stages here the Bayes error is already zero, showing that
even perfect testing before the limit contains no continuous fixed-witness
information.  Tensor testing therefore cannot decondition R-121's
selectors.

R-323's stationary noisy-parity model supplies the other half of the
audit: after the limit, diagonal ergodicity, singularity of the countable
product law, every proper product marginal, and asymptotically perfect
testing are compatible with centered maximal correlation strictly below
one.  Hence those ambient properties do not imply a nontrivial rectangular
modulus-one relation.  That model is not an off-diagonal cluster of the
Bernoulli shift, so an affirmative hardening theorem would have to use a
new identity specific to the powers in (0.1).

---

## 4. What common-shift selection does and does not add

R-121 already proves the strongest finite-stage support theorem.  For the
singular residual in (0.2), it constructs finite-rectangular orbit averages

```text
w_m(x)=1/L_m sum_(k=0)^(L_m-1)
 h_m(T^(n_0(m)+k)x,...,T^(n_(r-1)(m)+k)x),              (4.1)
```

with `L_m->infinity`, `3L_m<min_(i!=j)|n_i(m)-n_j(m)|`, and thresholds
`B_m={w_m>1/2}` satisfying

```text
mu(B_m)->1-c,
mu(B_m triangle T^(-k)B_m)->0       (each fixed signed k),
(Phi_m)_*(mu(.|B_m))->lambda_perp.                        (4.2)
```

There is no unweighted conclusion hidden in (4.1).  Indeed,

```text
Phi_m(T^k x)=S^k Phi_m(x),
S^k_*Delta_m=Delta_m.                                    (4.3)
```

Thus averaging or selecting common shifts of the unweighted graph measure
does exactly nothing.  An exactly invariant finite-stage graph event pulls
back to a `T`-invariant source event and is trivial by ergodicity.  The
nontrivial `B_m` are necessarily approximate selectors and change the
source law.

For fixed graph stage, the mean ergodic theorem sends (4.1), as
`L_m->infinity`, to a constant and erases the selector.  R-121 chooses the
finite rectangular test and window first and the graph stage afterward,
then lets the window grow slowly.  The two limit orders differ whenever
the limiting invariant selector is nontrivial.  Twofold mixing gives no
uniform rate in the moving row with which to exchange them.

The Bernoulli centralizer example in R-121 is the required warning that
ergodicity is not closed: mixing graph joinings `(Id,C_m)_*mu` converge to
`(Delta_Id+Delta_F)/2`.  Since the `C_m` are not powers of `T`, it is not a
cyclic counterexample.  Together with Theorem 1.2 it shows exactly why one
may not call an extreme point of `K` diagonally ergodic or insert an
ergodic component back into `C` without proving (1.7).

---

## 5. Exact strongest result and gap

From a bad least-order cluster one can make either of the following safe
choices.

```text
(A) eta in Ext(K) intersection C:
    eta is nonproduct and has ordinary separated graph provenance;
    either eta is singular or its singular residual is outside K.

(B) nu in Ext(P):
    nu is nonproduct, diagonally ergodic, singular to Pi,
    and has every proper marginal product;
    ordinary graph provenance is not known.
```                                                               (5.1)

There is no proved choice satisfying both lines.  Component saturation
(1.7) would combine them.  R-121's almost invariant conditioning is the
strongest current approximation and is not an unweighted graph law.

Tensor powers do not bridge the mismatch.  They preserve ordinary graph
provenance on `T^(times N)` and make the external joint-versus-product
hypothesis test exponentially accurate, but the separating tests are
joint, grow with `N`, and become conditioned densities if used to select a
component.  Literal Bernoulli power graphs show that even zero-error tests
at every finite stage can converge to product with no fixed rectangle
surviving.

Therefore the next valid theorem must use the single cyclic-power origin
to do one of the following:

1. decondition (4.2) into new unweighted separated power rows;
2. prove the graph hull is saturated under diagonal ergodic components;
3. turn the moving joint tests into one fixed balanced role rectangle of
   modulus-one expectation by an identity special to common powers.

No such identity is proved here.  Without it, the requested
ergodic/singular graph-cluster choice and the fixed hard witness remain
exactly open.

---

## 6. Signed-time and quantifier audit

1. Common normalization may subtract `n_0(m)` from every entry, but no
   remaining time is assumed positive or ordered.
2. R-121's window condition uses only absolute pairwise separation.
   Adding the same `k in [0,L_m)` to every role preserves within-row
   differences; `3L_m<delta_m` separates the role windows for signed and
   interlaced rows.
3. Every graph limit is ordinary on one fixed countable determining
   algebra.  No Cesaro, density-one, or ultrafilter limit is substituted.
4. The Lebesgue split is taken only after `lambda` exists.  Neither its
   singular support nor its ergodic components are passed through weak
   convergence by continuity.
5. In the tensor statement, `N` is fixed before `m->infinity`.  Countable
   tensor convergence means convergence on every fixed finite-copy
   cylinder.  No freely growing `N=N(m)` is turned into a fixed test.
6. The graph-support test `G_m` depends on `m`.  A fixed rectangular test
   is chosen before the graph limit and converges to product in (3.3).
7. Finite graph systems are ergodic, but ergodicity is never assumed closed.
   R-121's centralizer sequence explicitly refutes that assumption outside
   literal powers.
8. Theorem 1.2 uses only extremality in `K`; Theorem 1.1 uses extremality in
   `P`.  These notions are not interchanged.
9. Proper product marginals are retained by ambient ergodic components
   because each projected product action is ergodic.  They are not claimed
   for R-121's finite conditioned graph laws.
10. The missing component-saturation/cyclic-deconditioning assertion is
    stated as the gap, not invoked as a compactness or ergodicity lemma.

## 7. Status

The new exact results are Theorem 1.2, Corollary 1.3, Lemma 2.1, and the
literal cyclic power-graph support/test stress (3.1)--(3.4).  They sharpen
the interface among R-117, R-121, and R-323 without duplicating their
component recovery or tensor calculations.

No new cyclic deconditioning identity or hard rectangular endpoint is
found.  The route is registered as blocked precisely at component
saturation/unweighted selector deconditioning; tensor hypothesis testing
does not alter that boundary.
