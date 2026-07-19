# R-214: hypergraph exchangeable amplification and the uniform-integrability boundary

## 0. Question and exact outcome

Let `r>=3` and let `lambda` be an `r`-fold joining whose every proper
marginal is product, but for bounded centered real functions `f_i` one has

```
rho = integral product_(i<r) f_i(x_i) dlambda != 0.          (0.1)
```

This note tests whether independent tensor copies of `lambda` can turn the
single bad row into arbitrarily long finitely exchangeable, pairwise
independent vertex variables with a fixed nonproduct `r`-marginal.  If the
vertex variables could be kept in one uniformly bounded state space, a
finite de Finetti/moment estimate would force the defect to zero.

There is an exact symmetric hypergraph construction which preserves the
defect at the level of positive mean-one densities.  However its one-vertex
second moment grows exponentially in the vertex degree, and the densities
converge to zero in probability while retaining mean one in rare spikes.
The same escape is unavoidable for any number of independent layers in the
natural weak-coupling scaling.  Thus tensor hypergraph symmetrization does
not itself supply the bounded, uniformly integrable finite extension needed
for de Finetti.

The positive result is nevertheless sharper than a generic XOR objection:
it gives an exact formula for every face moment, an exact exchangeability
action, and a quantitative criterion for the one missing step.  A valid
completion of this route would have to exploit cyclic off-diagonal origin to
produce bounded local decoders with a defect bounded below uniformly in
`q`; arbitrary PI joinings do not provide them.

## 1. Input and role symmetrization

Let `(X_i,B_i,mu_i)`, `i<r`, be standard probability spaces and let
`lambda` have marginal `mu_i` in role `i`.  Assume that for every proper
`I proper [r]`,

```
lambda_I = tensor_(i in I) mu_i.                            (1.1)
```

Choose centered `f_i in L-infinity(mu_i)`.  By multiplying one function by
`-1`, suppose `rho>0`.  Rescale so `|f_i|<=1`.  Fix
`0<epsilon<1`, so all factors `1+epsilon f_i` are positive.

For an integer `q>=r`, put `V=[q]` and let `E_q` be the set of all
`r`-subsets of `V`.  For every pair `(e,pi)`, where `e in E_q` and
`pi:e -> [r]` is a bijection, take an independent sample

```
x^(e,pi)=(x_i^(e,pi))_(i<r) with law lambda.                (1.2)
```

All `(e,pi)` samples are independent.  For `v in V`, define

```
Z_v = product_(e contains v) product_(pi:e~->[r])
        (1+epsilon f_(pi(v))(x_(pi(v))^(e,pi))).            (1.3)
```

Including every bijection, rather than choosing one random role assignment,
is important.  It makes the vertex law exactly symmetric even when the
roles or the distributions of the `f_i` differ, and it introduces no shared
role-label random variable which could spoil pair independence.

## 2. Exact face-moment theorem

### Theorem 2.1

The vector `(Z_v)_(v in V)` is exchangeable, every `Z_v` is positive with
mean one, and for every `S subset V`,

```
E product_(v in S) Z_v
 = (1+epsilon^r rho)^(r! * C(|S|,r)).                       (2.1)
```

In particular, every proper collection of fewer than `r` variables has the
same displayed product moment as independent mean-one variables, while for
every `r` distinct vertices

```
E product_(v in S) Z_v = (1+epsilon^r rho)^(r!) > 1.        (2.2)
```

Moreover, every pair `(Z_v,Z_w)`, `v!=w`, is independent, not merely
uncorrelated.

#### Proof

A permutation `sigma` of `V` sends `(e,pi)` to
`(sigma(e),pi o sigma^(-1))`.  This permutes the independent samples in
(1.2) and sends `Z_v` to `Z_(sigma(v))`; hence the vector is exchangeable.

Fix `S subset V`.  Independence across `(e,pi)` gives

```
E product_(v in S) Z_v
 = product_(e in E_q) product_(pi:e~->[r])
     E_lambda product_(v in S intersection e)
       (1+epsilon f_(pi(v))(x_(pi(v)))).                    (2.3)
```

If `S intersection e` is proper in `e`, expand the product.  Every nonempty
term is a product of centered functions on a proper role set and is zero by
(1.1).  The factor is therefore one.  If `e subset S`, the same expansion
leaves only the empty and full terms, giving `1+epsilon^r rho`.  There are
`C(|S|,r)` contained edges and `r!` bijections per edge, proving (2.1).

For pair independence, consider the complete input arrays used by `Z_v`
and `Z_w`.  Inputs attached to different `(e,pi)` are independent.  In a
shared `(e,pi)` sample the two selected role coordinates have product law by
(1.1).  Consequently the entire input array seen at `v` is independent of
the entire array seen at `w`; their measurable functions `Z_v,Z_w` are
independent.  Taking `|S|=1` in (2.1) gives `E Z_v=1`.  QED.

### 2.2 Why this does not contradict de Finetti

The law of a single `Z_v` depends on `q`.  It is not a projectively
consistent family of laws on one fixed vertex space.  More decisively, it
has no uniform-integrability bound, as quantified next.

## 3. Exact norm growth and escape of mass

Let

```
d_q = C(q-1,r-1),
a_i(epsilon)=integral (1+epsilon f_i)^2 dmu_i
             =1+epsilon^2 ||f_i||_2^2.                     (3.1)
```

For each edge containing a fixed vertex, that vertex receives exactly
`(r-1)!` copies of every role.  All those inputs are independent.  Hence

```
E Z_v^2
 = product_(i<r) a_i(epsilon)^((r-1)! d_q).                 (3.2)
```

If at least one `f_i` is nonzero, (0.1) implies in fact that all are
nonzero, and (3.2) grows exponentially in `d_q asymp q^(r-1)`.

There is also literal escape to zero.  Put

```
m_i(epsilon)=integral log(1+epsilon f_i) dmu_i.              (3.3)
```

Strict concavity of `log`, centering, and nonconstancy give
`m_i(epsilon)<0`.  The logarithm of `Z_v` is a sum of independent bounded
variables with mean

```
E log Z_v = (r-1)! d_q sum_(i<r) m_i(epsilon) -> -infinity. (3.4)
```

Its variance is `O(d_q)`, whereas the magnitude of the mean is
`Theta(d_q)`.  Chebyshev therefore gives

```
Z_v -> 0 in probability as q->infinity.                     (3.5)
```

Since `E Z_v=1`, the unit mean lives in increasingly rare spikes.  In
particular, for every fixed `M<infinity`,

```
E min(Z_v,M) -> 0,                                          (3.6)
```

by bounded convergence in probability.  Thus truncation destroys rather
than preserves the mean-one density and its face defect.

## 4. Several layers and weak coupling do not repair tightness

Take `L_q>=1` independent copies of the entire construction and multiply
their vertex densities.  Allow a coupling `epsilon_q`.  The logarithm of
the `r`-face density ratio is

```
Delta_q = r! L_q log(1+rho epsilon_q^r).                    (4.1)
```

For `epsilon_q<=epsilon_0<1`, retaining a nonzero face defect means, up to
constants depending only on `rho,epsilon_0`,

```
L_q epsilon_q^r >= c>0.                                    (4.2)
```

The one-vertex logarithmic drift and quadratic fluctuation scale are both
controlled from below, again up to constants depending on the fixed input,
by

```
L_q d_q epsilon_q^2.
```

From (4.2),

```
L_q d_q epsilon_q^2
 = d_q (L_q epsilon_q^r)^(2/r) L_q^(1-2/r)
 >= c' d_q -> infinity                                     (4.3)
```

because `r>=3` and `L_q>=1`.  Thus adding layers cannot keep a fixed top
defect while making the vertex likelihoods tight.  The exponent
`1-2/r>0` shows that more layers make this particular signal-to-noise
balance worse.

This calculation is specific to the exact local likelihood construction;
it is not a universal impossibility theorem for every nonlinear decoder.
It does, however, rule out the most direct tensor/weak-coupling repair.

## 5. Finite exchangeability estimate for bounded decoders

The desired endpoint can be stated without invoking the full de Finetti
theorem.

### Proposition 5.1

Let `(Y_1,...,Y_q)` be exchangeable and pairwise independent.  Let
`h` be real, centered under their common marginal, and `|h|<=1`.  For every
fixed `r>=3` and `q>=r`,

```
|E product_(j=1)^r h(Y_j)| <= C_r/q,                        (5.1)
```

where `C_r` depends only on `r`.

#### Proof

Put `H_j=h(Y_j)` and `S_q=sum_j H_j`.  Pair independence gives

```
E S_q^2 = q E H_1^2 <= q.                                  (5.2)
```

Since `|S_q|<=q`,

```
|E S_q^r| <= E |S_q|^r <= q^(r-2) E S_q^2 <= q^(r-1).      (5.3)
```

Expand `S_q^r`.  The terms with all indices distinct have common
expectation `c_q=E product_(j=1)^r H_j` and number
`(q)_r=q(q-1)...(q-r+1)`.  Every remaining term has absolute expectation at
most one, and the number of such ordered index tuples is
`q^r-(q)_r <= C'_r q^(r-1)`.  Therefore

```
(q)_r |c_q| <= q^(r-1)+C'_r q^(r-1),                       (5.4)
```

which gives (5.1), enlarging `C_r` for `r<=q<2r`.  QED.

The same proof applies to a bounded symmetric `r`-linear vertex statistic
after polarization, with a constant depending on the finite number of
polarization terms.  Consequently, if the hypergraph package admitted
bounded local maps `D_q` such that the resulting exchangeable pairwise
independent variables had one fixed centered `r`-moment bounded away from
zero, (5.1) would give a contradiction.

## 6. Dynamic provenance ledger

For a least-order bad mixing row, an off-diagonal limit supplies a `lambda`
with (1.1), so Sections 1--4 can be carried out in the Cartesian power
system `T^N`.  This operation preserves the information that each
`lambda`-sample is a weak limit of a graph row only one edge at a time.
It does **not** produce one `q`-tuple of fixed powers whose every `r`-subset
simultaneously realizes the corresponding edge sample.  Those simultaneous
time equations are overdetermined for an arbitrary bad shape.

There are therefore two separate requirements for completing this route:

1. **bounded decoding:** replace the non-uniform densities `Z_v` by bounded
   local functions while retaining a uniform `r`-face defect;
2. **one-orbit synchronization:** realize the finitely exchangeable package
   by a single family of powers of one fixed Cartesian power, with all
   relevant gaps tending to infinity.

Arbitrary PI joinings fail the first requirement by the explicit mass
escape above; arbitrary independent edge copies also lack the second.
Neither requirement follows from pairwise product marginals.  Any new lemma
must use an additional identity special to compatible off-diagonal limits,
and Proposition 5.1 then supplies the final contradiction without an
unproved appeal to de Finetti.

## 7. Quantifier and scope audit

* The construction is finite for each fixed `q`; no exchange of `q` and row
  limits is used.
* Formula (2.1) covers every subset, not only arithmetic configurations.
* Pair independence is independence of the complete input sigma-algebras
  at two vertices, not merely vanishing covariance of the displayed
  densities.
* The family is exchangeable for each `q`, but its one-vertex law changes
  with `q`; no infinite exchangeable extension is claimed.
* The positive densities are not indicator functions and are not uniformly
  bounded.  Proposition 5.1 becomes applicable only after a genuinely
  uniform bounded decoder has been proved.
* No finite tensor construction here is a counterexample to the mixing
  conjecture: the edge samples need not be simultaneous powers of one
  automorphism.

