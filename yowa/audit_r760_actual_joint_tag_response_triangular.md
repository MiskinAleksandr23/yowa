# Independent hostile audit of R-760E actual-joint response rectangles

## 0. Verdict

**ACCEPT after two material scope corrections.**  The fixed-witness
R-425 recursion, canonical prefix dilution, simultaneous finite-array
rectangle selection, one-sided response-triangular estimate, legality
firewall, and level-sorting obstruction are correct.

The original frozen draft overstated Proposition 6.1.  Individually positive
current means do not imply a direct endpoint response bounded below by one
constant.  The corrected proposition requires

```text
inf_j int Re K_j dmu_j>=c_0>0.
```

The one-point example `K_j=1/j` has tight point laws and `ell_j=0`, but no
infinite subsequence has a positive uniform response.  The primary and its
checker now include this counterexample.

The original wording around (5.5) was also too strong.  A positive best
suffix at every depth is only a necessary scalar diagnostic, not an
equivalent tight response extension.  On a countably branching tree, make
the depth-`d` response one only on branches whose first child is `d`.
The best continuation from the root is one at every depth, but each branch
is positive once.  The corrected primary requires a tight conditional
suffix family which also preserves every old response mean with vanishing
one-sided losses.

With those repairs, Route E proves precisely

```text
actual coupled finite arrays
 -> simultaneous formal response-triangular rectangles;       PROVED

formal rectangles
 -> laws on the R-730 legal natural-prefix system;             OPEN
                                                       G_legal-rect

legal triangular laws
 -> uniformly tight prefix laws;                               OPEN

legal + tight + uniform current lower bound + ell_j->0
 -> one direct DER branch after subsequence;                    PROVED.
```

It does not turn the rooted coefficient into a normalized Cartesian lower
frame and proves neither multiple mixing nor a graph counterexample.

Corrected audited snapshots:

```text
207eb2abdd7b95af166f751e25fffcb8ad3bdaf9e5313c755495567c23d14452  r760_actual_joint_tag_response_triangular.md
603df29e698efe98a34697a1fc365e62288b87c5e7d3518aa812ea8b7db13a52  verify_r760_actual_joint_tag_response_triangular.py
```

---

## 1. Scope of the inherited `beta` recursion

For one rooted proper-product cluster,

```text
beta_0=|<f_a,Q_aF_a>|>0
```

and conditional independence of the two R-425 arms gives

```text
rho(F_a tensor conjugate(F_a))
 =||Q_aF_a||_2^2>=beta_0^2.
```

After rerooting, the same calculation yields

```text
beta_(n+1)>=beta_n^2,
beta_n>=beta_0^(2^n)>0.
```

Every test used at one lift is fixed before the two ordinary row indices are
chosen.  Only finitely many lifts are used to reach one protected arity
`R>=6`, so the final payload list and all its bounds are fixed before the
later hierarchy depth moves.

This says positivity at every amplification level fixed in advance.  It is
not a lower bound uniform in the number of amplifications: for
`0<beta_0<1`, the displayed lower bound tends doubly exponentially to zero,
and noisy parity attains the squaring.  Nor is it a Cartesian-flat lower
frame.  The positive term is a rooted conditional square and repeats its
address data, exactly as the primary states.

---

## 2. Prefix dilution and its exact quantifiers

The persistent word copies `J_wq`, `w in[r]^d`, are orthogonal.  For the
unit common flat

```text
v_d=r^(-d/2)sum_wJ_wq,
```

the registered depth-`k` prefix projection contains `r^k` of the `r^d`
orthogonal directions.  Hence

```text
||E(v_d|A_(k,d))||_2^2
 =r^(-(d-k))||q||_2^2.                              (2.1)
```

If `M_d` is contained in that registered face, the tower property and
contractivity give the same upper bound for `E(v_d|M_d)`.  A reader with
`L2` budget `B` therefore has response at most

```text
sqrt(B) r^(-(d-k)/2)||q||_2.
```

A fixed positive response forces `d-k=O(1)`.  This remains true after any
nonlinear processing or finite atom refinement **inside that face**.

The containment qualifier is material.  The proposition does not say that
every conceivable inherited graph observable belongs to a fixed registered
prefix face.  It closes only the canonical prefix-factor attempt.  The
whole-depth R-749 label escapes the estimate by depending on essentially the
entire suffix; its fixed alphabet size does not change that chronology.

The deleted grouped quantity in (2.6) is also correctly scoped.  When it is
nonnegative, subtracting its nonnegative diagonal leaves it bounded above by
`||P_(M_d)v_d||_2^2`, so (2.2) applies.  No positivity of that deleted mask
is asserted unconditionally.

---

## 3. Simultaneous finite rectangles

At stage `n`, only the arrays `F_1,...,F_n` occur.  Each old array is extended
to the `2d_n` grouped variables by ignoring the unused suffix.  Its grouped
ordered limit remains `G_j`.  The finite-family rectangle lemma may therefore
choose one collection of finite coordinate sets for which every old average
has error at most `epsilon_n`.  The pointwise same-source identity between
grouped variables and coupled pairs then gives

```text
|a_(n,j)-Re G_j|<=epsilon_n,             j<=n.       (3.1)
```

No future reader is used in an earlier convergence call: once `K_j` enters
the list, it is frozen at every later stage.  Uniform boundedness of the
arrays follows from the once-fixed finite atom count, polarization list, and
retained atom-mass threshold.  The grouped means have one common lower bound
`Re G_j>=c_*`, so eventually the current means are at least `c_*/2`.

The response-triangular algebra is exact.  For nonincreasing errors,

```text
ell_j
 <=epsilon_j+sup_(n>=j)epsilon_n
 <=2epsilon_j->0.                                   (3.2)
```

For adjacent stages, both old means are compared with the same `G_j`, so

```text
sup_(j<=n)|a_(n+1,j)-a_(n,j)|
 <=epsilon_n+epsilon_(n+1).                         (3.3)
```

Thus summable `epsilon_n` gives the claimed summable incremental modulus.
This is a theorem about finite coupled scalar arrays, not yet a theorem
about endpoint laws on one legal inverse system.

---

## 4. Why `G_legal-rect` is not cosmetic

The rectangle lemma chooses the grouped variables in the order

```text
a_1,...,a_d; b_1,...,b_d.
```

R-730 legality is recursive in the physical level order

```text
(a_1,b_1),...,(a_d,b_d).
```

It requires every new signed digit-gap class separation to dominate the
entire spread generated at all previous levels.  Pairwise separation of
each displayed graph tuple and accuracy of every fixed finite moment test do
not imply this support condition for every point of a Cartesian rectangle.

The numerical sorting example is correct.  For `p(n)=(0,n,2n)`, scale
`100` creates first-level signed-gap spread `400`; scale `101` has adjacent
second-level digit-gap separation only `101`.  Reversing the scales gives
spread `404` followed by separation `100`.  Neither order is legal.  Sorting
comparable scales cannot manufacture a later dominance band.

Point-dependent sorting also destroys old response cylinders.  Although a
current whole-depth flat may be symmetric in all levels, `K_j o pi_(d_j)`
reads the originally declared first `d_j` levels.  After point-dependent
sorting those positions are a tuple-dependent subset of future levels.
Symmetry within a selected subset does not make the scalar independent of
which subset was selected.  Averaging over subsets creates a new
future-dependent reader and is not the frozen `K_j` used in (3.1).

A deterministic permutation shared by the whole rectangle is harmless only
after the coordinate sets have already been placed in compatible dominance
bands.  Constructing those bands while retaining (3.1) is exactly
`G_legal-rect`, which remains OPEN.

---

## 5. Tightness and conditional suffix scope

Even conditional on legality, the block-rich proof can place every newly
rebuilt rectangle in a later cofinal block.  If its first index is at least
`M_n->infinity`, every fixed finite subset of the first-prefix space has
eventual mass zero.  The produced family is therefore non-tight at its first
prefix.  This describes that construction, not every possible legal family.

The exact quantifier gap is

```text
for every depth and every tail, choose a late positive prefix;
```

versus

```text
choose one tight old-prefix distribution which has compatible positive
continuations at unboundedly many depths while preserving old responses.
```

The corrected treatment of (5.5) is essential.  A best positive suffix at
each depth can rotate among mutually incompatible first children.  The
rotating-child example has best response one from the root at every depth,
but no branch responds twice.  Hence (5.5) alone is neither sufficient nor
equivalent to tight response extension.

A useful conditional suffix theorem must return laws, not separate scalar
maxima: on a tight set of old prefixes it must retain a uniform current mean
and all earlier response means with `ell_j->0`.  That is just the conditional
version of the still-open tight response-triangular entrance.

---

## 6. Corrected tightness--DER equivalence

Assume actual endpoint laws on the legal prefix system, uniform tightness at
every fixed natural prefix, uniformly bounded scalars, one current lower
constant `c_0>0`, and `ell_j->0`.  R-758 Proposition 1.1 gives a compatible
branch law with old means at least `c_0-ell_j`.  A positive-measure limsup
argument then yields one branch with response bounded below along an
infinite subsequence.  This is direct DER after retaining that subsequence.

Conversely, if one branch has response at least `c>0` at all selected
depths, point masses on its finite prefixes are compatible, uniformly tight,
have current means at least `c`, and satisfy

```text
a_(n,j)=a_(j,j),       ell_j=0.
```

The two conditions are therefore equivalent after subsequence with a
uniform response constant.  Without that constant the implication is false,
as `K_j=1/j` proves.  Without `G_legal-rect`, the formal rectangle measures
do not live on the inverse system to which the equivalence applies.

---

## 7. Final audited boundary

The fixed joint tag loses neither its finite one-`T` provenance nor its
rooted coefficient.  What it lacks is normalized address spread.  R-749
restores a grouped whole-depth response by introducing a future-dependent
finite decoder.  Finite rectangle diagonalization can preserve every old
decoder simultaneously, but two origin conditions remain:

1. put those rectangles into the recursively legal R-730 support; and
2. keep their natural prefixes tight while preserving the triangular old
   response estimates and one uniform current lower bound.

Those are the exact remaining Route-E gates.  Neither was smuggled into the
corrected finite-array theorem.
