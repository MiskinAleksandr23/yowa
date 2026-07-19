# R-390 — Two-sided sum grids, Hopf counits, and inverse rows

## 0. Question and normalization

Assume first that a threefold defect has been normalized to rows

```text
(0,a_m,b_m),  |a_m|,|b_m|,|a_m-b_m| -> infinity,
```

and that the graph laws converge to a diagonal-`T`-invariant joining
`lambda` on `X^3`.  Twofold mixing makes every two-coordinate marginal
`mu^2`.  The canonical response is the normal unital positive contraction

```text
C:L-infinity(X)->L-infinity(X^2),
C f(y,z)=E_lambda[f(x)|y,z].                         (0.1)
```

On `L2`, `C U=(U tensor U)C`.  Its adjoint is the conditional product
channel

```text
<C f,g tensor h>=int f(x)g(y)h(z) d lambda.          (0.2)
```

The proposed mechanism is to use rows containing `a_m,-a_m,b_m,-b_m`
and their sum grids.  At finite stage the corresponding powers cancel
exactly.  If those inverse identities yielded a positive counit and an
antipode for (0.1), then soft response channels would be excluded and the
remaining multiplicative response could be attacked by the hard-factor
classification.

The point of the audit is to determine in which operator category the
finite inverse identities actually live.

## 1. The sharp two-point soft test

Let `X={-1,1}` with uniform measure and write `e(x)=x`.  The proper-product
law

```text
lambda_rho(x,y,z)=2^(-3)(1+rho xyz),  0<|rho|<1,       (1.1)
```

has response

```text
C 1=1 tensor 1,             C e=rho e tensor e.       (1.2)
```

It is coassociative:

```text
(C tensor I)C=(I tensor C)C.                           (1.3)
```

The adjoint product is associative and commutative.  Thus
coassociativity, all role symmetries, and the Frobenius identities do not
force hardness.

If a counit `epsilon` on the two-dimensional commutative algebra were to
satisfy

```text
(epsilon tensor id)C=id=(id tensor epsilon)C,          (1.4)
```

then (1.2) would give

```text
epsilon(1)=1,                 epsilon(e)=rho^(-1).      (1.5)
```

Every positive unital functional has `|epsilon(e)|<=1`; hence (1.4) is
impossible for `0<|rho|<1`.  The algebraic counit exists but is not
positive.  This is the exact property that a two-sided graph argument
would have to supply.  An antipode alone does not help: `S(e)=e` is
compatible with (1.2) for every `rho`.

The same calculation applies character by character to a finite abelian
noisy quasigroup response:

```text
C chi=hat(nu)(chi) chi tensor chi.                     (1.6)
```

A positive counit forces either `hat(nu)(chi)=0` with no response on that
character or `|hat(nu)(chi)|=1` on every responding character.

## 2. Where the finite inverse identity lives

At stage `m`, put

```text
Y=T^(a_m)X,                   Z=T^(b_m)X.               (2.1)
```

The law of `(Y,Z)` is supported on the graph

```text
G_m={(y,z):z=T^(b_m-a_m)y}.                             (2.2)
```

On this singular probability space, `X=T^(-a_m)Y=T^(-b_m)Z` exactly.
This gives a deterministic inverse correspondence on `G_m`.  It does not
give a positive map

```text
Delta_m:L-infinity(X)->L-infinity(X^2,mu^2)             (2.3)
```

with a counit: values away from `G_m` are completely undetermined, while
`mu^2(G_m)=0` in the nonatomic case.  Even in an atomic approximation the
reference measure of the response target is the moving graph marginal,
not the limiting product marginal.

For a fixed finite partition `P`, one may compress the graph law to a
finite conditional channel `C_(m,P)`.  Then

```text
C_(m,P) -> C_P                                             (2.4)
```

in every finite-dimensional norm.  But the deterministic inverse uses the
full point `Y`, not its `P`-name.  In general

```text
E[ Var(f(X) | P(Y),P(Z)) ]>0,                            (2.5)
```

and no exact compressed recovery channel exists.  Refining `P` by the
moving pullbacks needed to recover `f` changes the finite-dimensional
space with `m`, so (2.4) no longer supplies a common compact target.

This failure already occurs in an ordinary Bernoulli shift.  If `P` reads
the zero coordinate and `a_m,b_m` lie outside its finite window, then the
three compressed names are exactly independent although the full graph
coordinates determine one another.  Thus the loss is not caused by a
hypothetical multiple-mixing defect.

## 3. Same-index inversion versus independent-index composition

On `L2_0`, mixing gives

```text
U^(a_m) -> 0 weakly,           U^(-a_m) -> 0 weakly,     (3.1)
```

while

```text
U^(-a_m)U^(a_m)=I.                                      (3.2)
```

Replacing the same index in (3.2) by two independently selected indices
gives `U^(-a_k)U^(a_m)->0` whenever `|a_m-a_k|->infinity`.
Consequently:

* the literal inverse row retains a singular diagonal state;
* Bayesian/relative-independent composition after taking the product
  pair marginal uses two indices and loses the inverse;
* weak operator convergence cannot pass the product in (3.2).

This is precisely the counit discontinuity in (2.2)--(2.5).  Positivity,
complete positivity, and coassociativity of the separately obtained limit
do not repair multiplication of the two moving weak limits.

A useful Bessel restatement is the following.  If, on one fixed
finite-dimensional response target, there were contractions `R_m` with

```text
R_m C_P f -> f                                                   (3.3)
```

and if the vectors `R_m^*f` were asymptotically orthogonal, then Bessel's
inequality would contradict (3.3) for nonzero `f`.  Graph determinism
supplies instead `R_m C_(m,P_m)f=f` on moving refinements `P_m`; it does
not supply (3.3).  Therefore this reformulation isolates, rather than
proves, the required uniform recovery statement.

## 4. Two-sided sum grids

Finite grids built from signed sums of `a_m,b_m` have exact zero faces
whenever the integer coefficients cancel.  A collision face is measured
on a diagonal graph marginal.  A noncollision face whose coefficients
separate is measured on a product marginal.  Passing a Hopf identity
through the grid would require contracting a collision face and a product
face in one common relative tensor product.  They are mutually singular
in the nonatomic case.

Keeping the collision face gives a same-index identity such as (3.2), but
then the purported counit is a moving correspondence.  Replacing it by the
product face gives a normal Markov map on the fixed standard algebra, but
then the counit equation becomes the independently resampled composition
and is false in the soft model (1.1).  No arrangement of signs changes
this type mismatch: negative exponents provide the inverse only on the
same singular graph support.

At higher order, every exact cancellation similarly lowers the number of
distinct physical time sites by grouping coefficients at one time.  It
does not turn the remaining moving graph correspondence into a fixed
positive functional.  If no cancellation is used, the proposed identity
is itself an `r`-or-higher correlation limit and cannot be justified by
the induction hypothesis at orders below `r`.

## 5. Exact sufficient endpoint

The audit leaves a clean sufficient statement.  Suppose an actual
least-order cluster produced, on a nonzero finite response algebra,

1. a coassociative normal Markov response `C`;
2. a positive unital left and right counit on that same fixed algebra;
3. compatibility of the counit with the literal role identifications; and
4. enough multiplicativity (or equality in Schwarz) to put the responding
   algebra in the multiplicative domain.

Then every nonzero noisy-group response eigenvalue has modulus one by
(1.5)--(1.6).  In the general finite algebra, equality in the Schwarz
inequality makes the counital responding sector deterministic.  Existing
hard-response arguments may then be applied, with their separate typed
Latin/shared-rectangle audit.

The unproved item is exactly the positive counit on the fixed limiting
product-marginal category.  Finite graph inverses give it only on moving
singular categories.  Proving that these categories can be identified
without loss is a norm-retention/order-descent assertion, not a formal
consequence of having both positive and negative powers.

## 6. Quantifier and stress audit

* Common translation normalizes one time to zero and is valid for signed
  tuples; all statements use pairwise differences.
* No convergence of moving partition refinements is inferred from mixing.
* Same-index and ordered independent-index limits are kept distinct.
* The Bernoulli finite-window example shows the singular-category loss in
  a genuine one-`Z` graph family.
* The soft parity and finite noisy-quasigroup laws pass coassociativity and
  antipode tests but fail positivity of the counit exactly.
* The hard Latin endpoint is not declared solved: typed external division
  still requires its own shared-rectangle provenance.
* For `r>3`, a counit on one response leg would still need an explicit
  induction reducing all arbitrary separated configurations, not merely
  arithmetic or sum-grid configurations.

## 7. Registry ledger

**Mechanism.** Promote exact inverse identities in positive/negative
sum-grid graph rows to a positive counit and antipode for the limiting
coassociative Markov response.

**Strongest rigorous lemma.** Soft parity and finite noisy-group responses
have all the coassociative/antipode structure but their unique algebraic
counit on a responding character has value `hat(nu)(chi)^(-1)` and is
positive only at the hard endpoint.  Finite graph inversion lives on the
singular moving pair graph and therefore does not define this counit on
the fixed product-marginal response algebra.

**Exact unresolved step.** A uniform same-index recovery theorem which
identifies the moving graph category with the limiting product category
while retaining positivity and ordinary (not averaged) convergence.

**Strength.** Such a theorem would be an origin-sensitive order descent.
Coassociativity plus a positive counit would be weaker than the full
conjecture only after the response algebra and all-order induction were
constructed; deriving the counit from twofold mixing is not presently
proved.

**Tests.** Soft parity, finite noisy quasigroups, hard Latin endpoints,
Bernoulli cylinder graphs, weakly orthogonal powers, signed sum grids, and
arbitrarily slow mixing.

**Status.** Completed audit of the two-sided Hopf/counit mechanism.  No
unrestricted order descent is claimed.
