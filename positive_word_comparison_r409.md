# R-409: positive common-word comparison, external Latin retraction, and
# forgetful attenuation

## 0. Outcome

Put `s=r-1>=2`.  R-405 compares two depth-`d` word laws.  The response
uses one common word in `W_d=[r]^d`, whereas the ordinary tensor target uses
`s` independent words.  If `N=|W_d|=r^d`, the diagonal law has likelihood
ratio `N^(s-1)=r^(d(r-2))` with respect to product word law.

There are four exact conclusions.

1. Likelihood singularity alone does **not** rule out a positive unital
   multiplicative comparison.  Identify `[r]` with `G=Z/rZ` and define

   ```text
   phi_d(v_1,...,v_s)=-sum_i v_i                 (coordinatewise in G^d).
   ```

   It is measure preserving from independent uniform words to one uniform
   word, prefix coherent, and satisfies

   ```text
   phi_d(w,...,w)=w.
   ```

   Pullback by `phi_d` is a positive unital multiplicative isometry.  A
   nontrivial word character is sent to a pure `s`-fold tensor character,
   with no norm loss.
2. This map lives on an **external disjoint label algebra**.  On each
   certified face range it is compatible with both the forward and adjoint
   same-marked-row recursion.  Thus those recursions do not eliminate it.
   They also do not make the external word a measurable selector of the
   physical face subalgebras.
3. Forget the external label and implement comparison only by physical face
   pullbacks and conditional expectations.  For every stochastic choice of
   a common input face conditional on the independent output faces, the
   resulting positive unital channel has the exact pure-top coefficient

   ```text
   N^(-(s+1)/2)=r^(-dr/2).
   ```

   This includes the Latin choice above and is independent of the stochastic
   kernel.  Forward and adjoint response identities merely transport the
   same coefficient.
4. There is a literal one-`T`, all-orders-mixing stress.  In one Bernoulli
   shift, let `F_d` be the normalized common-word sum of products of `s`
   independent Rademacher tracks and let `G_d` be the product of the `s`
   independent normalized word sums.  Both have `L2` norm one, but

   ```text
   ||F_d||_infinity=N^(1/2),
   ||G_d||_infinity=N^(s/2).
   ```

   Hence every positive unital operator satisfying

   ```text
   K_d F_d=c_d G_d
   ```

   obeys

   ```text
   |c_d|<=N^(-(s-1)/2)=r^(-d(r-2)/2).
   ```

   This is exactly the Hellinger scale.  A measure-preserving multiplicative
   comparison with `c_d=1` is also excluded by an explicit fourth-moment
   mismatch.

The theorem proved here is deliberately a **forgetful attenuation theorem**,
not a no-go theorem for all positive maps.  A data-dependent physical tail
selector could lie outside the conditional-expectation class below.  Finite
Bernoulli diagrams can even manufacture top-secret label variables.  What is
not supplied is a selector which identifies the deterministic face address,
is coherent through every marked depth, and comes from the fixed bad
off-diagonal sequence.  Producing that object is the remaining one-`T`
compatibility problem.

---

## 1. The two word laws and their reverse martingale

Let

```text
W_d=G^d,                 N=r^d.
```

On `W_d^s` let `p_d` be uniform product measure and let

```text
E_d={(v_1,...,v_s):v_1=...=v_s}.
```

The common-word law, viewed on the diagonal, is

```text
q_d=p_d(.|E_d),
p_d(E_d)=N^(-(s-1)),
dq_d/dp_d=N^(s-1)1_(E_d).                            (1.1)
```

On the infinite product boundary, with `F_d` the sigma-algebra of the first
`d` letters in every role, put

```text
R_d=r^(d(s-1))1_(E_d).                               (1.2)
```

### Proposition 1.1

`(R_d,F_d)` is a nonnegative mean-one martingale under product word law,
and

```text
R_d->0                         p-a.s.,
E_p sqrt(R_d)=r^(-d(s-1)/2),
||sqrt(R_d)||_2=1.                                  (1.3)
```

It is not uniformly integrable.

#### Proof

Conditional on equal prefixes of length `d`, the `s` new letters agree with
probability `r^(-(s-1))`; off that event equality can never be restored.
This proves the martingale identity.  Independent infinite paths are not all
equal, so the decreasing events `E_d` have null intersection.  The remaining
formulas follow directly from (1.1).  A mean-one nonnegative martingale with
almost-sure limit zero is not uniformly integrable.  QED.

The Hellinger affinity in (1.3) is the canonical Hilbert overlap from R-405.
It rules out a uniformly absolutely continuous identity comparison, but it
does not rule out a different multiplicative map between the two word
spaces.

---

## 2. A nonattenuating external Latin comparison

For `v_i=(v_(i,1),...,v_(i,d)) in G^d`, define

```text
phi_d(v_1,...,v_s)
 =(-sum_i v_(i,1),...,-sum_i v_(i,d)).               (2.1)
```

The minus sign is important because `s=r-1`.

### Proposition 2.1 (exact word retraction)

The maps `phi_d` have all of the following properties.

```text
(a) (phi_d)_*(uniform^(tensor s))=uniform on W_d;
(b) phi_d(w,...,w)=w;
(c) pref_d phi_(d+1)=phi_d(pref_d,...,pref_d);
(d) every one-role section of phi_d is a bijection.
```

#### Proof

For one letter, the sum of independent Haar variables on the finite group
`G` is Haar; negation preserves Haar.  Given the other `s-1` letters, the
coefficient of the remaining letter is `-1`, a unit in `G`, proving (a) and
(d).  On the diagonal,

```text
-sum_(i=1)^s w=-(r-1)w=w mod r,
```

which proves (b).  Formula (2.1) is coordinatewise, so truncating a word
commutes with it, proving (c).  QED.

Let `Z` be any probability space and consider

```text
Phi_d:W_d^s times Z -> W_d times Z,
Phi_d(v_1,...,v_s,z)=(phi_d(v_1,...,v_s),z).          (2.2)
```

Pullback

```text
U_dF=F o Phi_d                                      (2.3)
```

is positive, unital, multiplicative, integral preserving, and an `L^p`
isometry for every `1<=p<=infinity`.  It is coherent under all prefix maps.

If `chi` is a nontrivial character of `G` and

```text
Chi_d(w)=product_(k=1)^d chi(w_k),                   (2.4)
```

then

```text
U_d Chi_d(v_1,...,v_s)
 =product_(i=1)^s overline(Chi_d(v_i)).              (2.5)
```

Every factor in (2.5) is centered, so a common centered character becomes a
pure top Hoeffding tensor with exact norm one.  Therefore the divergent
likelihood ratio (1.1) is not by itself a positivity or multiplicativity
obstruction.  The map has changed the comparison: it uses a Latin retraction,
not literal conditioning on `E_d`.

---

## 3. Compatibility with forward and adjoint face recursion

Use uncentered probability Hilbert spaces `calH_d=L2(eta_d)`.  For one face
level let

```text
J_a:calH_(d-1)->calH_d,                 a in G,
L_a=J_a^(tensor s),
M_v=J_(v_1) tensor ... tensor J_(v_s),  v in G^s.    (3.1)
```

Every `J_a` is a unital multiplicative pullback and `J_a^*` is conditional
expectation to that face.  On centered spaces, the complete-face product law
gives

```text
J_a^*J_b=0                    (a!=b),                 (3.2)
```

where zero means the constants projection restricted to `L2_0`.  Hence on
the pure top sector `H_(d-1)^(tensor s)`,

```text
L_a^*L_b=1_(a=b)I.                                  (3.3)
```

For `v in G^s`, put `a=phi_1(v)` and define the branch transport

```text
V_v=M_vL_a^*.                                       (3.4)
```

It is positive and unital on the full uncentered `L2` space.  On the range
of `L_a` it is the multiplicative identification

```text
V_vL_a=M_v.                                         (3.5)
```

Let the response channels obey both certified face identities

```text
C_dJ_a=L_aC_(d-1),
C_d^*L_a=J_aC_(d-1)^*.                              (3.6)
```

### Proposition 3.1 (both recursion directions survive externally)

For every `v`, `a=phi_1(v)`, and appropriate `f,y`,

```text
V_v C_dJ_af=M_vC_(d-1)f,                            (3.7)

J_a^*C_d^*V_v^*M_vy=C_(d-1)^*y.                    (3.8)
```

The same identities hold for depth-`d` words with `phi_d`.

#### Proof

Use (3.6), then (3.5), for (3.7).  For (3.8), first
`V_v^*M_v=L_a`, then use the adjoint identity in (3.6), and finally
`J_a^*J_a=I`.  Word identities follow by iteration; Proposition 2.1(c)
keeps the selected prefixes consistent.  QED.

Thus simultaneous forward and adjoint same-marked-row recursion does not
exclude the external Latin comparison.  The issue is descent from the
disjoint label dilation to the original physical probability algebra.

---

## 4. Exact forgetful attenuation

At word depth `d`, write `J_u` for the composite face embedding,

```text
L_u=J_u^(tensor s),
M_v=J_(v_1) tensor ... tensor J_(v_s),               (4.1)
```

where `u in W_d` and `v=(v_1,...,v_s) in W_d^s`.  Define the normalized
common and product isometries on the pure top sector by

```text
B_[d]y=N^(-1/2)sum_(u in W_d)L_uy,
D_[d]y=N^(-s/2)sum_(v in W_d^s)M_vy.                (4.2)
```

Let `kappa(u|v)` be an arbitrary stochastic kernel from `W_d^s` to `W_d`.
The label-blind physical comparison obtained by selecting a common face,
conditionally expecting to it, and pulling back to the product faces is

```text
K_(d,kappa)
 =N^(-s)sum_v sum_u kappa(u|v) M_vL_u^*.             (4.3)
```

### Theorem 4.1 (forgetful attenuation theorem)

`K_(d,kappa)` is positive, unital, and contractive on every `L^p`.  For
every pure-top vector `y`,

```text
K_(d,kappa)B_[d]y=N^(-(s+1)/2)D_[d]y.                (4.4)
```

The coefficient is independent of `kappa`.  In original parameters it is

```text
N^(-(s+1)/2)=r^(-d(s+1)/2)=r^(-dr/2).               (4.5)
```

#### Proof

Each `L_u^*` is a conditional expectation, each `M_v` is a probability-space
pullback, and each composition `M_vL_u^*` is positive and unital.  The
weights in (4.3) sum to one, proving the Markov assertions.

By word orthogonality, `L_u^*L_wy=1_(u=w)y` on the pure top sector.  Hence

```text
K_(d,kappa)B_[d]y
 =N^(-s-1/2)sum_v sum_u kappa(u|v)M_vy
 =N^(-s-1/2)sum_vM_vy
 =N^(-(s+1)/2)D_[d]y.                               (4.6)
```

Only `sum_u kappa(u|v)=1` was used.  QED.

For the Latin comparison take

```text
kappa(u|v)=1_(u=phi_d(v)).                           (4.7)
```

Before labels are forgotten, Proposition 2.1 gives an isometry.  After
forgetting them, (4.4) gives exactly the loss found for the natural positive
extension in R-405.  The missing `N`-fold factor is the posterior weight of
the selected common face when its external label is unavailable.

If `C_dA_[d]=B_[d]C_0` is the forward averaged response identity, (4.4)
gives

```text
K_(d,kappa)C_dA_[d]f
 =N^(-(s+1)/2)D_[d]C_0f.                            (4.8)
```

Taking adjoints gives the corresponding adjoint square with the same
coefficient.  Same-marked-row recursion transports the loss; it does not
recover the forgotten selector.

The hypotheses of Theorem 4.1 are intentionally exact.  It covers positive
comparisons assembled from the certified physical operations: face
conditional expectations, face pullbacks, and stochastic mixing of their
branches.  It does not assert that every positive map on the ambient
probability algebra has this form.

---

## 5. A one-`T`, all-orders-mixing positivity stress

Let `T` be the two-sided Bernoulli shift.  It is invertible and mixing of all
orders.  At depth `d`, use the `N=r^d` distinct orbit coordinates indexed by
base-`r` words,

```text
t(w_1,...,w_d)=sum_(k=1)^d w_k r^(k-1).              (5.1)
```

Use `s` independent Bernoulli tracks, or equivalently the prescribed
`s`-fold product of the scalar Bernoulli system.  Let

```text
Z_(i,w) in {-1,1},       1<=i<=s, w in W_d,          (5.2)
```

be the resulting iid Rademacher coordinates.  Define

```text
F_d=N^(-1/2)sum_w product_i Z_(i,w),                 (5.3)

G_d=product_(i=1)^s (N^(-1/2)sum_w Z_(i,w)).         (5.4)
```

These are exactly the common-word and independent-word images of the base
pure tensor `z^(tensor s)`.  Independence gives

```text
||F_d||_2=||G_d||_2=1.                               (5.5)
```

Their essential suprema are attained on positive-probability atoms:

```text
||F_d||_infinity=N^(1/2),
||G_d||_infinity=N^(s/2).                            (5.6)
```

### Theorem 5.1 (universal positive alignment bound in the stress)

Let `P_d` be any positive unital linear operator on the finite Bernoulli
`L^infinity` algebra.  If

```text
P_dF_d=c_dG_d,                                      (5.7)
```

then

```text
|c_d|<=N^(-(s-1)/2)=r^(-d(r-2)/2).                  (5.8)
```

#### Proof

A positive unital map is an `L^infinity` contraction: from
`-||h||_infinity 1<=h<=||h||_infinity 1`, positivity and unitality give the
same inequalities for `P_dh`.  Apply this to (5.7) and use (5.6).  QED.

The right side of (5.8) is the Hellinger affinity in (1.3).  Thus even
outside the conditional-expectation class, every positive unital comparison
which exactly aligns this physical common-word statistic with the product
statistic attenuates exponentially.  This is a stress theorem for exact
alignment, not for an arbitrary matrix coefficient of an arbitrary positive
map.

There is also a multiplicative moment audit.  Direct Rademacher counting
gives

```text
E F_d^4=3-2/N,
E G_d^4=(3-2/N)^s.                                  (5.9)
```

For `s>=2` these differ.  Therefore an integral-preserving multiplicative
map cannot send `F_d` to `G_d`, since such a map preserves the distribution
and all moments.  More generally, if a Markov operator sends
`F_d` to `cG_d`, convexity of `x^4` yields the weaker but independent bound

```text
|c|<=(3-2/N)^(-(s-1)/4)<1.                           (5.10)
```

The sup-norm estimate (5.8) is sharper at large depth.

Every coordinate in (5.2) is a fixed Bernoulli observable evaluated at a
power of this one `T`; all depth diagrams coexist in the same system.  The
stress has no bad off-diagonal cluster, precisely because `T` is mixing of
all orders.  Its role is narrower: it disproves any proposed theorem saying
that one-`T` face origin alone furnishes a nonattenuating positive alignment.
Such a theorem would have to use the persistent fixed-observable defect, not
only the finite marked face identities.

---

## 6. Can the word labels be internal?

At a finite level, the answer depends on what `internal` means.

* A random label can certainly be manufactured inside a rich one-`T`
  diagram.  In a Bernoulli diagram take independent uniform
  `G`-valued role variables `V_1,...,V_s` and put

  ```text
  A=-sum_iV_i.
  ```

  Then `A` is uniform and is independent of every proper role coalition.
  Applying this coordinatewise gives prefix-coherent labels at every finite
  depth.  Hence no finite entropy, finite diagram, or abstract one-`T`
  argument can rule out measurable top-secret labels.
* This `A` is not the deterministic address of a physical face.  To descend
  the external comparison, one needs a family of measurable selector atoms
  which not only has the right uniform law but also identifies the ranges
  `J_uL^infinity`, obeys the prefix maps, and intertwines all response and
  adjoint maps.  The face address is an index of a sub-sigma-algebra, not a
  random variable supplied by the joining.

A sufficient internalization datum would be a coherent `r`-adic selector
`A_d` measurable in the physical marked diagram such that its atoms implement
the branch identifications (3.5) and their adjoints, with the same selector
used at every later depth.  The external construction provides this datum
only after adjoining a disjoint label coordinate.  Theorem 4.1 describes
exactly what happens when that coordinate is then forgotten.

Neither the forward nor adjoint same-row identity constructs `A_d`: by
Proposition 3.1 both identities are already satisfied branchwise in the
external model.  Conversely, finite Bernoulli secret sharing shows that
measurability of some uniform top secret is not enough.  The unproved step is
the origin-specific identification of that secret with the deterministic
face address across the entire fixed off-diagonal hierarchy.

---

## 7. Signed-time and quantifier audit

* The word and Markov calculations use no ordering of physical times.
  Complete-face orthogonality depends only on escaping pairwise differences.
* In the Bernoulli stress the displayed representatives are nonnegative;
  that one example is used only to test a universal comparison claim.  For
  the original arbitrary signed hierarchy, a common time shift normalizes
  one time without changing any correlation, and all word calculations
  depend only on pairwise face separation, not on an ordering of the times.
  No claim about arbitrary tuples is inferred from the particular stress
  configuration.
* The stress uses one fixed all-orders-mixing `T` at every depth, but it has
  no persistent bad fixed-observable row.  It tests only a proposed
  comparison theorem based on one-`T` face origin.
* The external Latin map is a genuine positive multiplicative probability
  map.  It is not silently identified with a map on the original physical
  algebra.
* Theorem 4.1 is not stated for all positive operators.  Its stochastic
  kernel hypothesis records exactly the conditional-expectation/pullback
  mechanism proved.
* Theorem 5.1 is universal for positive unital maps only under the exact
  alignment equation (5.7).  It does not bound arbitrary projections or
  allow an error depending on the depth.
