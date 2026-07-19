# R-473: Audit of the rare-marker/ID gate dichotomy

**Object audited:** R-471, `rare_marker_id_descent_r471.md`.

**Final status:** passed after corrections.  The audit found no legal
fixed-system, fixed-bounded-observable ID descent.  It did find and repair
four quantifier/integrability issues: signs of real amplitudes in two
displayed equalities; a missing bounded-variance hypothesis in the
compensated Bernoulli trichotomy; an imprecise bounded-support ID argument;
and missing moment/integrability qualifications for general scalar gates
and the Poisson exponent formula.

---

## 1. Independent-gate calculation

Let `lambda` be a proper-product law of a centered bounded vector
`X=(X_i)_(i<r)`, with

```text
kappa=E product_i X_i,
sigma_i^2=E X_i^2>0.                                (1.1)
```

For independent role gates `G_(i,k)` and

```text
S_i=a_i sum_(k=1)^N G_(i,k)X_i^(k),                 (1.2)
```

the arrays used by two distinct roles are not independent in full, but
every **proper** role family is independent because the corresponding
projection of `lambda` is product.  This is exactly the quantifier needed.
Convolution over `k` preserves that product law.

All proper mixed first-power moments vanish.  Thus

```text
cum(S_0,...,S_(r-1))
 =kappa N product_i(a_i E G_i).                      (1.3)
```

With `V_i=N a_i^2 E(G_i^2)sigma_i^2`, Cauchy--Schwarz gives

```text
|cum(S_0,...,S_(r-1))|
 <=|kappa|N^(1-r/2)product_i(sqrt(V_i)/sigma_i).     (1.4)
```

The first draft wrote the variance form as a signed equality and thereby
lost `product_i sgn(a_i)`.  R-471 now states the signed identity separately
and uses an absolute equality/inequality in every variance-only display.
Finite second gate moments suffice in this independent-role calculation,
because each gate occurs only to its first power in the mixed moment.

For independent Bernoulli gates, direct active-set expansion gives

```text
psi(t)=product_i[1-q_i+q_i phi_i(a_it_i)]
       +(product_i q_i)D(a*t),                       (1.5)
```

so every proper characteristic marginal is exactly product.  Formula
(1.5) and its `Nth` power were checked without a Taylor approximation.

---

## 2. Common-gate square calculation

Conditioning on a common gate vector `G=(G_k)_(k<=N)` makes the two role
arrays independent and gives

```text
E(S_i^2|G)=a_i^2 sigma_i^2 sum_k G_k^2.              (2.1)
```

Therefore total covariance yields exactly

```text
Cov(S_i^2,S_j^2)
 =a_i^2a_j^2sigma_i^2sigma_j^2 N Var(G_1^2).         (2.2)
```

No independence assumption stronger than the pair projection of
`lambda` is used.  Because `X` is bounded, the corrected assumption
`E|G|^max(r,4)<infinity` licenses both (2.2) and the `r`fold cumulant

```text
cum(S_0,...,S_(r-1))
 =kappa N E(G^r)product_i a_i.                       (2.3)
```

If a pair of coordinates in (1.2) is independent, (2.2) forces `G^2` to
be constant.  Then `|EG^r|<=(EG^2)^(r/2)` and the attenuation (1.4)
returns.  Deterministic magnitude is necessary, not asserted sufficient:
a common sign can still couple nonsymmetric marginals.

For a common Bernoulli gate, direct multiplication verifies

```text
[1-q+quv]-[1-q+qu][1-q+qv]
 =q(1-q)(1-u)(1-v),                                 (2.4)
```

and

```text
Cov(S_i^2,S_j^2)/(V_iV_j)=(1-q)/(Nq).               (2.5)
```

Thus the pair-independence claim is about the complete pair law, not zero
linear covariance.  For nondegenerate marginals one can choose frequencies
with `u!=1` and `v!=1`, so (2.4) is nonzero.

---

## 3. Bernoulli regime audit and the non-UI stress

Let `L_N=Nq_N` for a common uncentered Bernoulli gate.  After subsequence
extraction, `L_N` tends to zero, a finite positive number, or infinity.
Under bounded marginal variances these give, respectively:

```text
L_N->0:          weak point mass at zero;
L_N->theta>0:    common compound Poisson, pair dependent;
L_N->infinity:  diagonal Gaussian, hence product.   (3.1)
```

The first claim needs no amplitude bound because the probability of any
firing is at most `L_N`.  The last claim uses
`a_i^2 L_N=O(1)`, hence Lindeberg for bounded `X`.

For a compensated gate `G=B-q`, the no-firing event still contains the
background

```text
-q a_i sum_(k=1)^N X_i^(k).                         (3.2)
```

The first draft asserted (3.1) for (3.2) without saying that the marginal
variances were bounded.  This is false.  For example, take

```text
q_N=N^(-2),       a_N=N^(3/2).                       (3.3)
```

Then `Nq_N->0`, but the background coefficient is `q_Na_N=N^(-1/2)`
and (3.2) has a nondegenerate Gaussian weak limit, while extremely rare
active spikes make the second moments diverge.  This is a concrete tight
non-uniform-integrability stress.

R-471 now explicitly assumes bounded marginal variances in the compensated
trichotomy.  Under that assumption,

```text
Nq_N^2a_N^2 sigma_i^2=O(q_N),                        (3.4)
```

so the no-firing background tends to zero in `L^2`, while the probability
of a firing is at most `Nq_N`.  The corrected claim follows.

The compensated square ledger was also checked:

```text
EG^2=q(1-q),
Var(G^2)=q(1-q)(1-2q)^2.                             (3.5)
```

At the only interior zero `q=1/2`, the magnitude is constant; odd moments
vanish and even moments obey the variance-normalized attenuation.

---

## 4. Infinite-divisibility audit

The infinitesimal-array theorem in R-471 is now stated with its exact
uniform-asymptotic-negligibility quantifier:

```text
for every epsilon>0,
max_(k<=N_m)Pr(||Y_(m,k)||>epsilon)->0               (4.1)
```

after deterministic centerings.  Tight weak clusters are Euclidean ID.
If every pair marginal tends to the product of its limiting marginals,
uniqueness of projected Levy triplets gives

```text
Q_(ij)=0,
nu({x:x_i!=0 and x_j!=0})=0.                         (4.2)
```

Hence `Q` is diagonal, `nu` is axis-supported, and the full exponent is a
sum of one-coordinate exponents.  Every cluster is product.  Passing an
unbounded top cumulant additionally requires uniform integrability of all
monomials in the cumulant formula.  The audit confirms that R-471 does not
silently pass a rare-spike moment through weak convergence.

The bounded-support ID proof was corrected as follows.  If a real ID law
has support diameter `D`, a `q`th convolution root has diameter at most
`D/q`, hence variance at most `D^2/(4q^2)`.  Variance additivity makes the
original variance at most `D^2/(4q)`, which tends to zero.  Applying this
coordinatewise proves that a bounded Euclidean ID vector is a point mass.

Compact-group convolution was checked separately.  The parity laws
`lambda_rho` satisfy `lambda_rho*lambda_eta=lambda_(rho eta)` under sign
multiplication and can be divisible while proper-product nonproduct.  They
do not satisfy the Euclidean additive hypothesis and therefore cannot be
inserted into (4.2).

---

## 5. Fixed-observable and same-system quantifiers

The construction-level claims in R-471 have the following exact scope.

1. All gate formulas in Sections 2--3 are statements about one fixed
   cluster law `lambda` and iid copies of it.  When `N` is fixed, the same
   law is the literal cluster of the fixed Cartesian extension `T^N`.
   Sending `N` to infinity while changing the normalized sum observable is
   not claimed to be a legal mixing argument.

2. In one fixed Bernoulli extension `T times W`, fixed cylinder gates
   shifted by pairwise-separated role times eventually use disjoint noise
   coordinates.  Thus their cluster gates are independent.  Making all
   roles read one literal gate requires the row-dependent observable
   `g o W^(-p_i(m))`, or a nonconstant invariant gate; the first is moving
   and the second contradicts mixing.

3. In the fixed countable Cartesian product, fixed absolutely summable
   coefficients give fixed bounded observables.  Their retained defect is
   `kappa sum_k product_i a_(i,k)`.  For triangular infinitesimal
   coefficients, Holder's inequality forces that sum to zero.  A retained
   fixed defect therefore lies in a noninfinitesimal coefficient head.

4. In a fixed disjoint-tag Poisson compiler, a tag of mass `p_m` contributes
   at most `2^r p_m` to the bounded Mobius characteristic exponent.  The
   Poisson formula is now qualified by its natural integrability condition.
   Retaining the raw cumulant with amplitude `p_m^(-1/r)` is explicitly
   classified as non-uniformly integrable.

5. Common signed/stable jumps cannot cancel their off-axis support: the
   Levy measure is positive and the pair energy

   ```text
   2 integral(1-cos(sx_i))(1-cos(tx_j))nu(dx)        (5.1)
   ```

   is nonnegative.  Compensation changes drift, not (5.1).

These points verify that the note never substitutes row-dependent gates,
moving truncations, varying extensions, or abstract pairwise-independent
joinings for fixed observables of one mixing transformation.

---

## 6. Audit verdict

After the corrections above, every theorem in R-471 has the advertised
quantifiers.  The exact surviving dichotomy is:

```text
independent gates + bounded variances
    => top cumulant O(N^(1-r/2));

common random magnitude
    => positive pair-square dependence;

common deterministic magnitude + bounded variances
    => top cumulant O(N^(1-r/2));

tight infinitesimal ID cluster + product pair limits
    => full product for every bounded continuous read;

rare unbounded compensation
    => possible persistent/divergent moments, but only without uniform
       integrability and with no persistent bounded top read.          (6.1)
```

No step proves multiple mixing, and no theorem-strength conclusion is
hidden in a phrase such as “standard uniformity.”  The branch is a closed
no-go for the specified rare-marker/ID mechanisms, not a reduction of the
original conjecture to an unproved ID statement.

**R-473 verdict:** completed/registered.
