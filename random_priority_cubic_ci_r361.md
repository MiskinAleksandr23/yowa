# R-361 — Random-priority symmetrization, hidden-order covariance, and the missing cubic-coupling square

## 0. Outcome

Let `eta_(I,prec)` be the genuine ordered same-row law of R-109 on the
`[r]^I` sum grid, where `prec` is the order in which the axis limits are
taken.  Give the axes iid continuous priorities and, after forgetting the
priorities, put

```text
bar eta_I=1/|I|! sum_(prec in Ord(I)) eta_(I,prec).       (0.1)
```

The following conclusions are exact.

1. The laws in (0.1) are projectively consistent under literal coordinate
   faces and invariant under every permutation of the axes.  Hence they
   have an infinite axis-exchangeable projective limit.  Every axis line
   has law `lambda`, every two distinct cells have law `mu^2`, and diagonal
   invariance is retained.
2. This is not the full symmetry axiom of a cubic coupling.  Priority
   averaging gives axis permutations, but not role flips, diagonal cube
   embeddings, or arbitrary injective cube morphisms.  None of those
   operations is an axis-order permutation.  Even on binary restrictions,
   an axis flip changes the labelled roles in `lambda`, and no role
   symmetry of `lambda` is available.
3. Conditional independence is nonlinear under deletion of the priority
   label.  There is an exact formula: a mixture of componentwise
   conditionally independent face laws has conditional-independence defect
   equal to the covariance, under the posterior priority, of the two face
   kernels.  Matching the two **averaged** face marginals does not kill this
   covariance.  Matching both component face marginals order by order does.
4. One important conditional-independence law does survive here.  The
   complete arms through a fixed cell have, for every axis order, the same
   R-235 star law

   ```text
   mu(dx) product_(q in I) kappa_x^[c_q](dy_q).         (0.2)
   ```

   Thus the unmarked average still has conditional independence of all
   arms through one cell over that cell.  This does not give conditional
   independence of two adjacent complete faces: their remaining arms are
   coupled by an undetermined plane marginal, as in R-240.
5. Proper independence of the innermost slabs and the R-151 reducing
   channel identities remain valid only in the marked, correctly oriented
   chamber.  For a fixed visible axis, the probability of being innermost
   is `1/|I|`; averaging the other chambers supplies no product identity.
   Conditional-expectation channels do not average linearly.
6. There is a strictly positive finite stress with exactly two order
   chambers.  In each chamber two adjacent complete faces are
   conditionally independent over their intersection, the second chamber
   is the axis swap of the first, and all visible face marginals agree
   after averaging.  After deleting the order label the commuting-square
   defect is exactly a nonzero soft scalar.  A padded realization on a
   binary three-cube has every proper coordinate face product and every
   pair of cells independent.
7. Averaging that stress over the cube automorphism group gives a second
   strictly positive law which has all coordinate-face products and full
   cube-automorphism symmetry, but still fails adjacent-face conditional
   independence.  Its two face algebras have no deterministic common
   factor beyond their literal intersection.  Thus even artificially
   adding the missing automorphism symmetry does not create a hard factor.
8. At every fixed finite depth, each finite collection of chambers can be
   realized by nested ordinary subsequences on a countable determining
   algebra, as in the realization audit of R-109.  The convex average need
   not be an ordinary off-diagonal graph limit of one deterministic row,
   and graph insertion puts the new axis at one extremal rank rather than
   averaging its `|I|+1` possible ranks.  No limits are exchanged here.

Consequently the surviving axioms do not form a cubic coupling and do not
license a nilspace/cubic-coupling structure theorem.  The exact new lemma
is the posterior-priority covariance criterion below.  The finite stress
shows that deleting the priority cannot prove the missing commuting square
from projectivity, symmetry, or matching averaged face marginals.

---

## 1. Ordered laws and iid priorities

Fix a finite axis set `I`.  For a total order `prec` on `I`, construct
`eta_(I,prec)` by the R-109 same-row recursion, taking the weak limits in
the order `prec`.  R-109 uses one ultrafilter to select the later cluster
points; any fixed finite collection of these laws can instead be realized
by successively chosen nested ordinary subsequences on a countable
determining algebra.  No single ordinary realization through all depths is
being asserted.  A cell has time label

```text
sum_(q in I) p_(c_q)(m_q),                            (1.1)
```

and the limits in the scale variables `m_q` are nested in order `prec`.
No assertion here identifies two different nestings.

For `J subset I`, let

```text
R_(I,J):X^([r]^I)->X^([r]^J)                         (1.2)
```

be restriction to the face on which every axis in `I\J` has role zero.
The ordered face theorem is

```text
(R_(I,J))_* eta_(I,prec)=eta_(J,prec|J).             (1.3)
```

Let `(U_q)_(q in I)` be iid with a continuous law and let `Theta_I` be
their relative order.  The marked priority law is

```text
P_I(dtheta,dz)
 =1/|I|! sum_(prec in Ord(I))
    delta_prec(dtheta) eta_(I,prec)(dz),              (1.4)
```

and its unmarked cell law is (0.1).  Numeric iid priorities are useful
only to make restriction of orders automatic; the conditional cell law
depends on their ranks, not their values.

### Proposition 1.1 (exact projectivity and axis exchangeability)

For every `J subset I`,

```text
(R_(I,J))_* bar eta_I=bar eta_J.                     (1.5)
```

For every permutation `sigma:I->I`, relabelling the axes by `sigma` leaves
`bar eta_I` invariant.  The same statements hold for the marked laws when
the priorities are relabelled with the axes.

#### Proof

Every order on `J` has exactly

```text
|I|!/|J|!                                             (1.6)
```

extensions to an order on `I`.  Average (1.3) over all orders on `I` and
group the terms by their restriction to `J`; this gives (1.5).  Axis
relabeling bijects `Ord(I)` with itself and carries
`eta_(I,prec)` to `eta_(I,sigma prec)`.  Averaging proves invariance.  QED.

Kolmogorov extension therefore gives an infinite exchangeable-axis law.
The ordered line and proper-cell theorems pass through the finite average:

```text
Law(one axis line)=lambda,
Law(Z_v,Z_w)=mu^2                 (v!=w).             (1.7)
```

Every component is invariant under the diagonal cellwise action of `T`,
so the average is invariant as well.

### 1.1 What “full cube symmetry” does not follow

Proposition 1.1 gives the symmetric-group action on the **axes**.  A cubic
coupling asks for consistency under a larger family of cube morphisms.
Already among binary cube automorphisms are the flips

```text
epsilon_q -> 1-epsilon_q.                            (1.8)
```

Such a flip exchanges two labelled roles in every nested graph insertion.
The bad cluster `lambda` is a joining of labelled times
`p_0,...,p_(r-1)` and need not be invariant under a role permutation.  On
a binary line the selected two-role marginal is product and hence
symmetric, but no argument promotes that one-line fact to invariance of
the higher nested law.  Priority averaging never changes role labels, so
it cannot prove (1.8).

Nor does it prove consistency for an injective diagonal map such as one
which uses one source coordinate in two target coordinates.  Literal face
restriction deletes axes; it does not identify them.  Thus (1.5) plus axis
exchangeability is strictly less than cube-morphism consistency.  This
distinction remains even if every one-dimensional binary restriction is
`mu^2`.

---

## 2. Ordinary-limit provenance and the failed graph insertion

For each fixed finite set of chambers, the cluster selections defining
`eta_(I,prec)` can be represented by nested ordinary subsequences.  The
finite convexification in (0.1) is performed **after** those nested limits.
There is no general implication

```text
finite average of ordinary cluster laws
       = ordinary cluster law of one deterministic sequence.           (2.1)
```

Even for scalar sequences, a sequence with cluster values `a` and `b`
need not have `(a+b)/2` as a cluster value.  Alternating the corresponding
subsequences gives a Cesaro average, not an ordinary limit.  Adjoining a
fixed random selector realizes the convex mixture on an extension, but the
selector is a nontrivial invariant factor and that extension is not
mixing.

The dynamic mismatch is exact.  Let `G_p` denote one same-row graph
insertion.  With the convention that the new graph direction is outermost,

```text
G_p(bar eta_I)
 =1/|I|! sum_prec eta_(I union {q},prec with q outermost).   (2.2)
```

On the other hand,

```text
bar eta_(I union {q})
 =1/(|I|+1)! sum_(prec' in Ord(I union {q})) eta_(I union {q},prec').
                                                               (2.3)
```

Formula (2.3) places `q` at each of its `|I|+1` possible ranks.  Equality
of (2.2) and (2.3) is an order-chamber identity, equivalently an exchange
of nested limits not proved by twofold mixing.

The signed-time quantifiers are unchanged.  A common translation
normalizes `p_0(m)=0`; invertibility permits negative and interlaced
labels, and all uses of mixing concern escaping differences
`p_i(m)-p_j(m)`.  Priority averaging does not alter these labels and no
positive-time assumption is inserted.

---

## 3. The posterior-priority covariance lemma

The following is the exact conditional-independence ledger needed for
priority erasure.

### Lemma 3.1 (mixture of conditional-independent chambers)

Let `Theta` take finitely many values with probabilities `w_theta>0`.
For every `theta`, let `P_theta` be a probability law on standard Borel
spaces `A x B x C`, and suppose

```text
A is conditionally independent of B over C under P_theta.   (3.1)
```

Write the `C`-marginal as `gamma_theta` and choose kernels so that

```text
P_theta(da,db,dc)
 =gamma_theta(dc) K_theta(c,da)L_theta(c,db).         (3.2)
```

Put

```text
P=sum_theta w_theta P_theta,
gamma=sum_theta w_theta gamma_theta,
q_theta(c)=w_theta dgamma_theta/dgamma(c).            (3.3)
```

Then `sum_theta q_theta(c)=1` for `gamma`-almost every `c`, and for bounded
`f` on `A` and `g` on `B`,

```text
E_P(fg|C=c)-E_P(f|C=c)E_P(g|C=c)

 =sum_theta q_theta(c) K_theta f(c)L_theta g(c)
  -[sum_theta q_theta(c)K_theta f(c)]
   [sum_theta q_theta(c)L_theta g(c)].                (3.4)
```

Thus the unmarked law has `A independent of B over C` if and only if the
right side of (3.4) vanishes for every bounded `f,g`.

#### Proof

Since `gamma` is the positive weighted sum of the `gamma_theta`, every
`gamma_theta` is absolutely continuous with respect to `gamma`, and (3.3)
sums to one.  Disintegrating the mixture over `C` gives

```text
P(da,db|c)=sum_theta q_theta(c)
             K_theta(c,da)L_theta(c,db).             (3.5)
```

Its two marginals are the corresponding mixtures of `K_theta` and
`L_theta`.  Subtracting their product from (3.5), tested against `f tensor
g`, gives (3.4).  Conditional independence is characterized by those
product tests on standard Borel spaces.  QED.

The right side is the covariance, under the posterior law
`q_theta(c)`, of the two conditional response functions.  In particular,
if all `gamma_theta` equal `gamma` and there are two equally weighted
chambers, it is

```text
1/4 [K_+f-K_-f][L_+g-L_-g].                          (3.6)
```

### Corollary 3.2 (the exact matching-face criterion)

If the `(A,C)` marginal and the `(B,C)` marginal are each independent of
`theta`, component by component, then conditional independence survives
priority erasure.  It also survives if one of the two conditional kernels
is priority-independent.  Equality only of the **averaged** `(A,C)` and
`(B,C)` marginals supplies neither conclusion.

#### Proof

Componentwise equality of either face law fixes its `C` marginal and its
conditional kernel, modulo the common null set.  If both face laws are
fixed, both kernels in (3.4) are fixed and the covariance is zero.  If one
kernel is fixed, one factor can be pulled out of the priority average, with
the same result.  The final claim is witnessed in Section 5.  QED.

This lemma also gives the operator formulation.  If `F_A` and `F_B` are
the two face sigma-algebras and `F_C=F_A intersection F_B` is their literal
intersection algebra, then

```text
E_(F_A)E_(F_B)=E_(F_C)                               (3.7)
```

is exactly the vanishing of (3.4) for all face tests.  Conditional
expectation is nonlinear in the underlying measure because the posterior
priority in (3.3) changes with the observed intersection.

---

## 4. Applying the lemma to the ordered hierarchy

### 4.1 The star square survives

Fix a cell `c in [r]^I`.  For an axis `q`, let `Y_q` be the complete remote
arm of the axis line through `c`.  R-235, in the notation of R-240, gives
for every order `prec`

```text
Law_eta_(I,prec)(X_c,(Y_q)_(q in I))
 =mu(dx) product_(q in I) kappa_x^[c_q](dy_q).        (4.1)
```

The right side does not contain `prec`.  Therefore its average is itself,
and under `bar eta_I`

```text
(Y_q)_(q in I) are conditionally independent over X_c.  (4.2)
```

All Bayesian rerootings of one shared line also survive, because they are
identities of the same line joining `lambda`.

### 4.2 What projectivity does not match

For a complete face `F`, conditioning on the priority gives

```text
Law(Z_F | Theta_I=prec)=eta_(F,prec|F).               (4.3)
```

After averaging, its marginal is `bar eta_F`, but the kernels in (4.3)
can depend on the induced order.  Thus projectivity matches the average of
the face laws; it does not match them chamber by chamber as required by
Corollary 3.2.

For two adjacent complete faces `F,G` with intersection `E`, R-240 proves
only the star laws rooted at individual cells.  The two stars share one
complete line.  Their other arms are parallel lines whose joint law is an
undetermined plane marginal.  Hence even before averaging, the full
identity

```text
E_F E_G=E_E                                           (4.4)
```

has not been proved.  If (4.4) were proved separately in every chamber,
Lemma 3.1 shows that deletion of the chamber label would still require the
posterior-priority covariance to vanish.

### 4.3 Oriented slabs and response channels do not survive automatically

In a fixed order, R-109 gives product proper slabs in the innermost
direction.  For a fixed visible axis `q`, iid priorities make `q`
innermost with probability `1/|I|`.  No theorem controls the corresponding
slabs in the remaining chambers.  A convex average with one product
component is not generally product.

Likewise the R-151 identities

```text
C_d J_d=J_d^(tensor s) C_(d-1),
C_d^*J_d^(tensor s)=J_d C_(d-1)^*                    (4.5)
```

align a specified outer face with the channel across specified innermost
slabs.  Their orientations depend on the order.  After erasing the order,
the conditional expectation defining `C_d` is computed in the mixture
law, not by averaging the component `C_d`'s.  Formula (3.4) is precisely
the possible leakage term.  Only one-face moment identities and literal
isometric face embeddings follow linearly from projectivity.

In the countably infinite iid-priority order there is almost surely no
innermost axis.  Thus the infinite exchangeable extension cannot recover
the oriented slab theorem by selecting a priority minimum.

---

## 5. A two-chamber soft commuting-square stress

The next finite law models the deletion of the relative priority of two
axes exactly.  It is not asserted to have same-row graph origin.

Let `A,B,C` be signs and fix `0<t<1`.  For `theta in {+1,-1}`, put

```text
P_theta(a,b,c)
 =1/8 (1+t theta a c)(1-t theta b c).                (5.1)
```

Every atom is positive.  Conditional on `C=c` and `Theta=theta`, the signs
`A` and `B` are independent, with means

```text
E(A|C,theta)= t theta C,
E(B|C,theta)=-t theta C.                             (5.2)
```

Moreover `P_-` is the image of `P_+` under the swap `A<->B`.  Thus the two
components are literal opposite order chambers.

After forgetting the fair label `Theta`,

```text
bar P(a,b,c)=1/8(1-t^2ab).                           (5.3)
```

Both visible face marginals `(A,C)` and `(B,C)` are the product of fair
signs, and the law is invariant under `A<->B`.  Nevertheless

```text
E_barP(A|C)=E_barP(B|C)=0,
E_barP(AB|C)=-t^2.                                   (5.4)
```

Thus `A` and `B` are not conditionally independent over `C`.  The defect
is soft and exact:

```text
E(B|A,C)=-t^2 A,             E(B|C)=0.               (5.5)
```

This is the smallest sign model with a nontrivial visible intersection.

### 5.1 A three-cube lift with product proper faces

The stress can be padded so that `A` and `B` are complete-face observables,
not individual cells.  On the sign cube `{0,1}^3`, write

```text
C_k=X_(0,0,k),       A_k=X_(0,1,k),
B_k=X_(1,0,k),       D_k=X_(1,1,k),                  (5.6)

C=C_0C_1,            A=A_0A_1,       B=B_0B_1.
```

Relative to the iid fair law on all eight cells, define

```text
dP_theta/dmu_cube=(1+t theta AC)(1-t theta BC).      (5.7)
```

This is normalized and strictly positive.  Let

```text
F={first coordinate=0},
G={second coordinate=0},
E=F intersection G.                                 (5.8)
```

Given the two intersection cells in `E`, (5.7) factors into a function of
the exclusive `A` edge and a function of the exclusive `B` edge.  Hence

```text
F is conditionally independent of G over E under P_theta.   (5.9)
```

Swapping the first two axes carries `P_theta` to `P_-theta`.  The unmarked
law is

```text
dbar P/dmu_cube=1-t^2 AB.                            (5.10)
```

The four-cell support of the character `AB` is the diagonal plane
`{v:v_1!=v_2}`.  It is contained in no proper coordinate face.  Therefore
every proper coordinate face of `bar P` is iid fair; in particular every
pair of cells is independent.  But with `f=A` and `g=B`,

```text
E_barP(f|E)=E_barP(g|E)=0,
E_barP(fg|E)=-t^2.                                   (5.11)
```

Thus the complete-face commuting square fails despite product proper
faces and pairwise-independent cells.

Since (5.10) is equivalent to the full iid cube law, the completed
intersection of the two face algebras is exactly their literal common
edge algebra:

```text
sigma(X_v:v in F) intersection sigma(X_v:v in G)
 =sigma(X_v:v in E)                       mod bar P. (5.12)
```

The defect is not carried by an additional deterministic common factor.

---

## 6. Full automorphism symmetry still does not imply the square

The preceding unmarked cube is invariant under the relevant axis swap but
not under every cube automorphism.  Symmetrizing it does not repair the
commuting square.

For `1<=i<j<=3` and `b in {0,1}`, put

```text
S_(ij,b)={v in {0,1}^3 : v_i xor v_j=b},
chi_(ij,b)=product_(v in S_(ij,b)) X_v.              (6.1)
```

There are six diagonal planes.  For `0<|epsilon|<1/6`, define

```text
dQ_epsilon/dmu_cube
 =1+epsilon sum_(i<j,b) chi_(ij,b).                  (6.2)
```

The density is at least `1-6|epsilon|>0` and integrates to one.  Coordinate
permutations permute the unordered pairs `(i,j)`, while coordinate flips
toggle `b`; hence `Q_epsilon` is invariant under the full automorphism
group of the discrete three-cube.

No `S_(ij,b)` is contained in a proper coordinate face.  Integrating the
complement of any such face therefore kills every character in (6.2).
All proper coordinate faces are iid fair.

Take the adjacent faces

```text
F={v_i=0},       G={v_j=0},       E=F intersection G.   (6.3)
```

When (6.2) is marginalized to `F union G`, exactly the character on
`S_(ij,1)` survives.  If

```text
f=product_(v_i=0,v_j=1)X_v,
g=product_(v_i=1,v_j=0)X_v,                          (6.4)
```

then `chi_(ij,1)=fg` and

```text
E_Q(f|E)=E_Q(g|E)=0,
E_Q(fg|E)=epsilon.                                   (6.5)
```

Thus `E_F E_G!=E_E`.  Strict positivity again implies that the two face
algebras have no common deterministic factor beyond `E`.

The law (6.2) is a static axiom stress, not a graph-compatible hierarchy.
It proves the exact logical point needed here:

```text
full cube-automorphism symmetry + all proper face products
          does not imply adjacent-face conditional independence.       (6.6)
```

---

## 7. Cubic-coupling and hard-factor audit

For the priority-averaged genuine laws, the ledger is now:

| property | status after deleting priority | exact reason |
|---|---:|---|
| literal coordinate-face projectivity | yes | counting extensions of an order |
| axis-permutation symmetry | yes | exchangeability of iid priorities |
| diagonal `T`-invariance | yes | linear under finite mixtures |
| binary one-axis product / pairwise cell product | yes | proper marginals of `lambda` |
| all arms through one cell CI over the cell | yes | the chamber law (4.1) is order-independent |
| role flips and general cube-morphism symmetry | not proved | they do not merely reorder axis limits |
| product proper slabs in every direction | not proved | only the chamber-innermost direction is certified |
| adjacent complete-face CI | not proved | plane datum is absent, and priority covariance can remain |
| full R-151 reducing square | not proved | its orientation changes and channels do not average linearly |
| same-row graph recursion for `bar eta_d` | no established identity | extremal insertion (2.2) differs from (2.3) |
| one deterministic ordinary-limit provenance | not established | convexification is not an ordinary limit operation |

An ergodic cubic coupling requires, in particular, the missing
cube-morphism consistency and adjacent-face conditional-independence
projection identity.  The first four positive rows and the star law are
not substitutes.  Therefore no cubic-coupling or nilspace structure
theorem applies to `(bar eta_I)`.

The two soft finite stresses also block a direct hard-factor inference.
They have strictly positive densities, so the only deterministic common
information of adjacent faces is their literal intersection, while the
commuting-square defect is nonzero.  A compact/Latin factor cannot be read
off from that soft defect without an additional multiplicative-domain or
endpoint theorem.

The exact reopen criterion for this route is one of the following
origin-sensitive statements.

1. Prove that, for the genuine ordered graph chambers, one complete-face
   conditional kernel is priority-independent, or prove the covariance in
   (3.4) vanishes from same-index graph identities.
2. Prove equality of all insertion-rank barycenters in (2.2)--(2.3) by an
   ordinary-limit argument which does not exchange nested limits.
3. Prove the adjacent-face projection identity directly in the ordered
   hierarchy and then prove it survives priority erasure by the
   componentwise matching criterion, not merely by averaged face
   projectivity.

None follows from R-109, R-151, R-201, R-240, R-273, or R-288 as presently
stated.

---

## 8. Quantifier and circularity audit

1. A depth `|I|` is fixed before its finitely many chamber laws are
   averaged.  There is no growing-dimensional diagonal and no uniform
   mixing rate.
2. Every chamber is obtained by its own nested sequence of ordinary
   subsequences.  No two nested limits are interchanged, and the average is
   not called an ordinary graph limit.
3. Common translation of the time row is the only normalization.  All
   times may be negative and interlaced; only pairwise differences escape.
4. Projective consistency is a linear marginal statement.  It is never
   promoted to a conditional-expectation identity without Lemma 3.1.
5. The one-cell star law is retained because its entire joint law, not just
   its marginals, is identical in every chamber.
6. Adjacent-face conditional independence is neither inferred from
   pairwise cell independence nor from conditional independence of two
   individual stars.
7. The stresses in Sections 5--6 are finite full-support probability laws.
   They test the proposed CI implication and are not claimed to be
   off-diagonal limits, invariant dynamical joinings, or counterexamples to
   multiple mixing.
8. Full cube-automorphism symmetry in Section 6 is not called a complete
   cubic-coupling axiom; consistency under all cube morphisms is a separate
   requirement.
9. No cubic-coupling, nilspace, PID, or compact-factor theorem is invoked
   after one of its hypotheses has failed.

**Status.**  Random priorities solve the finite projectivity and
axis-exchangeability problem exactly.  The strongest new surviving lemma is
the posterior-priority covariance formula (3.4), and the cube stress
(5.7)--(5.11) shows that the missing adjacent-face commuting square can be
destroyed solely by forgetting the order label, even with matching visible
face marginals and product proper faces.  This route stops before a cubic
coupling or hard compact factor.
