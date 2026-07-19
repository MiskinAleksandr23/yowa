# R-829 hostile audit: strict-channel amplification

## 0. Verdict

**ACCEPTED AFTER ONE REQUIRED REPAIR.**  The central R-825 conclusion is
correct.  If the one-copy pair-product conditional channel has

```text
0<rho=||K_0||<1,
```

then independent Cartesian powers have exact centered maximal-correlation
ceiling `rho`; the block in which all copies are active has norm `rho^N`.
No noninteractive deterministic or private-randomized coding, contractive
functional calculus, or well-typed post-limit channel cycle raises this
ceiling to one.

The first frozen version required one substantive correction in its
common-root discussion.  If `K_0!=0`, one may choose a bounded top test `v`
with

```text
g=K_0v!=0.
```

For the conditional-law map `D(x)=eta_x`, one has
`g(x)=int v deta_x`; hence `g` is already `sigma(D)`-measurable.  Infinitely
many conditionally iid remote replicas over the same root recover this
particular mode, and the common-root channel norms tend to one.  What need
not be `D`-measurable is a separately prescribed marked mode `f` for which
one knows only a nonzero response.  For that mode the limiting gain is
`||E(f|D)||/||f||`, possibly strictly below one.  The corrected R-825 text
makes this distinction.

This strengthens, rather than weakens, the firewall.  Common-root
replication is a genuine general amplifier whenever `K_0!=0`, but it is not
an independent Cartesian power and it violates the proper-face typing of
the least-order problem.  The audit finds no route from it to a legal
pair-product graph cluster.

No productness, norm-one conclusion for the original channel, universal
multiple-mixing theorem, or graph-origin counterexample is claimed.

---

## 1. One-copy and Cartesian block typing

Pair-productness gives the orthogonal one-copy decomposition

```text
L2(mu_y tensor mu_z)
 =C1 direct-sum (H_y tensor 1) direct-sum (1 tensor H_z)
      direct-sum (H_y tensor H_z),

K=I on C1,       K=0 on the two one-face sectors,
K=K_0 on H_y tensor H_z.                              (1.1)
```

For `N` independent copies, it is safest to decompose each local remote
coordinate before grouping the roles:

```text
L2((mu_y tensor mu_z)^N)
 =tensor_(i=1)^N [C1 direct-sum H_y direct-sum H_z
                         direct-sum (H_y tensor H_z)].       (1.2)
```

A tensor block is killed if any coordinate has type `H_y` or `H_z` alone.
The surviving nonconstant blocks are indexed by nonempty
`S subset [N]`: coordinates in `S` have local top type and all other
coordinates are constant.  On such a block,

```text
K_[N],0=K_0^(tensor |S|),                            (1.3)
```

and its image lies in the mutually orthogonal `X`-Hoeffding sector `H_S`.
Therefore

```text
||K_[N],0||
 =max_(emptyset!=S subset [N]) ||K_0||^|S|
 =rho.                                               (1.4)
```

This proves the formula both on the full centered remote-pair space and on
the grouped full-top space
`L2_0(mu_y^N) tensor L2_0(mu_z^N)`.  In the latter notation, a block
`H_E^Y tensor H_F^Z` survives exactly when `E=F=S`; the other blocks form
the explicit zero summand.  There is no hidden identification of a
one-role centered sector with the full remote top.

The equality in (1.4) does not require norm attainment.  For every
`epsilon>0`, a one-copy input with gain above `rho-epsilon`, embedded in a
singleton block and tensored with constants elsewhere, gives the lower
bound.  Tensor-product norm multiplicativity gives the upper block norms.

The graph provenance of Cartesian powering is also correctly typed.  On
the product source `T^(tensor N)`, the same exponent row has graph joining
`lambda_j^(tensor N)` and cluster `lambda^(tensor N)`.  The roots are
independent; no diagonal restriction of `X^N` is being used.

---

## 2. HGR, mean-square and sign constants

For arbitrary centered square-integrable encoders,

```text
|E conjugate(F(X^N))G(Y^N,Z^N)|
 <=rho||F||_2||G||_2.                                (2.1)
```

This is just the operator norm in (1.4), so it already includes arbitrary
nonlinear finite processing.  Private local randomness is covered by data
processing or by adjoining independent coordinates.  Shared public
randomness is not covered and would create a trivial common output; the
corrected scope says private/independent randomness.

For unit-norm outputs,

```text
E|F-G|^2
 =2-2 Re E(conjugate(F)G)
 >=2(1-rho).                                         (2.2)
```

No phase choice is needed for this inequality because
`Re z<=|z|<=rho`.  If `F,G` are centered real signs, then

```text
E(FG)=1-2P(F!=G),
P(F!=G)>=(1-rho)/2.                                  (2.3)
```

Both constants are exact consequences of HGR.  They do not assert that the
upper correlation `rho` is attained.

The noisy-parity table verifies sharpness.  In one copy,

```text
P(X=x,A=a,B=b)=1/8(1+rho xab),
K_0(AB)=rho X.                                       (2.4)
```

In independent copies the Walsh block `A_EB_F` vanishes unless `E=F`, and
then maps to `rho^|E|X_E`.  Singleton blocks retain `rho`; full parity has
gain `rho^N`.  Majority is merely another encoder and cannot exceed (2.1).

---

## 3. The corrected common-root theorem

Disintegrate one copy as

```text
lambda(dx,dw)=mu(dx)eta_x(dw),       D(x)=eta_x.      (3.1)
```

On the common-root relative power, conditionally iid observations
`W_1,W_2,...` have law `eta_X`.  For a standard probability space their
empirical law identifies `D(X)` almost surely.  The increasing conditional
expectations therefore give, for every centered `f`,

```text
sup_(||G_N||_2<=1)|E f(X)G_N(W_1,...,W_N)|
 =||E(f|W_1,...,W_N)||_2
 ->||E(f|D)||_2.                                    (3.2)
```

The first equality is conditional-expectation duality; the limit is the
martingale theorem plus identifiability of the directing law.

There are two different quantifiers.

1. If only a prescribed mark `f` has nonzero response, then (3.2) says only
   `E(f|D)!=0`.  Its limiting normalized gain may remain below one.
2. If `K_0!=0` and the mode may be chosen, bounded top tests are dense, so
   choose bounded `v` with `g=K_0v!=0`.  Then

   ```text
   g(x)=int v(w)eta_x(dw),                            (3.3)
   ```

   which is a centered `D`-measurable mode.  Applying (3.2) to `g` gives
   gain tending to one.  Thus the norms of the common-root replica channels
   tend to one in complete generality, although an individual finite
   replica channel need not attain one.

Noisy parity is the clean finite example: `D(X)` determines the root sign,
majority has sign advantage tending to one, and the posterior mean is
`tanh(arctanh(rho) sum_i C_i)`.

### 3.1 Why this amplifier is illegally typed

With expanded roles `X,A_1,B_1,...,A_N,B_N`, each triple
`(X,A_i,B_i)` is a nonproduct proper face.  With grouped roles
`X,A^N,B^N`, one has

```text
E[(A_iB_i)(A_jB_j)]=rho^2!=0
```

for `i!=j`, so `(A^N,B^N)` is not a product pair.  The exact noisy-parity
table checks both failures.

At literal graph level the replicas share the same source before the
limit.  Replacing that diagonal source with independent Cartesian roots is
a moving-base/diagonal restriction, not a bounded `L2` map.  An outer mask
might conceivably hide some lower-face defects, but that is the open R-826
problem; R-825 does not rule it out and does not count it as an available
closure operation.

---

## 4. Functional calculus and cycles

Let `A_0=K_0K_0^*`.  Since it is positive,

```text
||A_0^m||=rho^(2m),
||A_0^mK_0||<=rho^(2m+1).                            (4.1)
```

Every composition whose remaining factors are contractions and which
traverses `K_0` or `K_0^*` exactly `q` times has norm at most `rho^q`.
This includes correctly typed post-limit reroot cycles containing the
strict flattening.  A different reroot flattening can have another norm,
possibly one; that is a separate branch, not amplification of `K_0`.

For bounded Borel `phi` with `||phi||_infinity<=1`,

```text
||phi(A_0)K_0||<=rho.                                (4.2)
```

The polar partial isometry on a spectral slice is

```text
V E=K_0^*A_0^(-1/2)E.                               (4.3)
```

Because the spectrum is at most `rho^2`, every nonzero inverse slice has
gain at least `1/rho>1`; it is not a contraction.  A right inverse would
need multiplier `t^(-1)` and input gain `t^(-1/2)`.  Neither positivity,
constant preservation, bounded-function preservation nor graph provenance
is supplied by this Hilbert-space normalization.

The unequal-flattening finite perturbation in R-825 is correct.  Its three
squared coefficient-flattening norms are `2,5/4,5/4`, while a sufficiently
small pure-top density perturbation remains positive and keeps every pair
marginal product.  Thus pairwise independence and weak mixing do not force
reroot norms to agree.

The finite same-index unitary identity can still have norm one before the
limit.  Replacing its factors by their weak limits would use joint
continuity of WOT multiplication, which is false.  This is the same
synchronized/common-root escape, not polar calculus of the limiting
channel.

---

## 5. Final scope ledger

```text
one-copy HGR coefficient = ||K_0||;                         VERIFIED

Cartesian centered block norm = rho;                        VERIFIED

all-copy-active block norm = rho^N;                         VERIFIED

arbitrary deterministic/private-randomized noninteractive
coding beats rho;                                           FALSE

unit-norm MSE gap 2(1-rho) and balanced-sign error
gap (1-rho)/2;                                               VERIFIED

contractive spectral calculus amplifies to norm one;         FALSE

polar inverse is a Markov/graph contraction;                 FALSE

different reroot flattenings must have equal norms;          FALSE

K_0!=0 gives a selectable D-measurable common-root mode;      VERIFIED

common-root replica channel norms tend to one;               VERIFIED

a prescribed marked mode must be D-measurable;               FALSE

common-root amplification preserves least-order proper faces; FALSE

masked product-face-preserving common-root amplification;     OPEN R-826

strict literal graph cluster is product;                      OPEN

threefold/multiple mixing theorem;                            OPEN

graph-origin counterexample;                                  NONE.
```

Subject to the recorded common-root repair, R-825 is accepted.

---

## 6. Frozen provenance

The repaired primary hashes and the audit checker/manifest hashes are
recorded in `audit_strict_channel_amplification_r829.sha256`.
