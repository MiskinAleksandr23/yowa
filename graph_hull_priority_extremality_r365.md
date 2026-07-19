# R-365 — Graph-hull extremality does not erase hidden priority

## 0. Outcome

This note combines only the two independently developed mechanisms of
R-338 and R-361.

Start at a least failed order `r>=3`.  Let `C_r(T)` be the compact set of
ordinary pairwise-separated `r`-graph clusters of one mixing
transformation `T`, and let

```text
K_r(T)=closed convex hull C_r(T).
```

R-338 allows one to choose a nonproduct

```text
lambda in Ext(K_r(T)) intersection C_r(T).                 (0.1)
```

It lies in a nonproduct exposed maximizing face of `K_r(T)`, although the
point `lambda` itself need not be exposed.  If it happens to be exposed,
all the face statements below become exposed-face statements.

For every finite axis set `I` and every total priority order `prec` on
`I`, apply the ordered R-109/R-361 construction to an ordinary signed row
representing `lambda`.  This gives laws

```text
eta_(I,prec) on X^([r]^I),
bar eta_I=1/|I|! sum_(prec in Ord(I)) eta_(I,prec).          (0.2)
```

The new conclusions are as follows.

1. At each fixed depth, every ordered law in (0.2) belongs to the actual
   ordinary graph-cluster set `C_[r]^I(T)`, after an ordinary diagonal of
   its finite nested limits.  Hence `bar eta_I` belongs to the actual
   closed graph hull `K_[r]^I(T)`.  The average is not thereby an ordinary
   graph cluster.
2. Restriction to any complete axis line is a continuous affine map

   ```text
   L_ell:K_[r]^I(T) -> K_r(T).                              (0.3)
   ```

   The common-line fiber

   ```text
   F_I(lambda)=intersection_ell L_ell^(-1)({lambda})        (0.4)
   ```

   is a face of the actual cube graph hull.  It is exposed when `lambda`
   is exposed.  Every ordered chamber and their symmetric average lie in
   this same face.
3. The priority barycenter map into the actual graph hull is

   ```text
   B_I(w)=sum_prec w_prec eta_(I,prec),
   L_ell B_I(w)=lambda.                                    (0.5)
   ```

   Thus extremality of `lambda` has already spent all of its force: it
   says that a decomposition of a point in (0.4), whose components are in
   the graph hull, remains in (0.4).  It does not identify two points in
   the fiber.  If `bar eta_I` itself were extreme in (0.4), then all order
   chambers would be equal.  But that is a new cube-level assertion, not a
   consequence of line extremality; if two chambers differ, (0.2) proves
   directly that `bar eta_I` is not extreme in (0.4).
4. There is an exact graph-hull criterion which would kill the posterior
   priority covariance of R-361.  If the averaged law of either one of two
   adjacent complete faces is extreme in an actual face-constrained graph
   hull containing all of its chamber laws, then that complete-face law is
   chamber-independent.  Provided adjacent-face conditional independence
   was first proved in every marked chamber, one such fixed kernel makes
   the posterior covariance vanish.  Neither the required complete-face
   extremality nor the chamberwise conditional independence is known.
5. Disintegration into conditional kernels is not affine.  Consequently
   there is no affine map from a cube joining to its posterior-priority
   kernel on which extremality of `lambda` could act.  The only legitimate
   affine maps here are restrictions to joint face laws.
6. A stationary two-chamber sign stress makes the logical obstruction
   sharp while keeping every complete `r`-line equal to a nonproduct
   extreme point of an actual line graph hull.  It is obtained by
   tensoring the genuine ordered carrier with an iid-time version of the
   R-361 soft commuting-square stress and with a Bernoulli factor.  The
   priority kernels remain different and the unmarked adjacent-face square
   fails.  The stress is invariant but deliberately not a point of the
   higher graph hull: its Bernoulli cube marginal is nonproduct, whereas
   every separated Bernoulli graph cluster is product.  This isolates,
   rather than evades, the remaining origin-sensitive possibility.

Component saturation does not repair the argument formally.  It would
allow diagonal ergodic components to remain in the graph hull and hence
inside the line fiber, but it would not make the prescribed symmetric
average extreme, preserve axis symmetry of a selected component, or make
conditional kernels affine.  Ordinary graph provenance, diagonal
ergodicity, symmetric averaging, and priority-kernel equality remain four
separate requirements.

All times below are signed.  Only absolute pairwise escape is used.

---

## 1. Choosing the nonproduct graph-hull extreme

Let a bad least-order row be

```text
Delta_m=(T^(p_0(m)),...,T^(p_(r-1)(m)))_*mu -> lambda_0!=mu^r,
min_(i!=j)|p_i(m)-p_j(m)| -> infinity.                       (1.1)
```

As in R-338, let `C_r(T)` contain all ordinary limits of rows of this
kind, with the role labels retained, and put `K_r(T)=cl conv C_r(T)`.
At a least failed order every member of `K_r(T)` is diagonally invariant
and has every proper role marginal product.

Choose a continuous affine rectangle functional `h` with

```text
h(lambda_0)>h(mu^r).                                       (1.2)
```

Its maximizing set

```text
M={rho in K_r(T):h(rho)=max_(K_r(T)) h}                    (1.3)
```

is an exposed face not containing `mu^r`.  Choose an extreme point
`lambda` of `M`.  Since an extreme point of a face is extreme in the
whole set,

```text
lambda in Ext(K_r(T)),       lambda!=mu^r.                 (1.4)
```

Milman's converse, in the form used in R-338, gives

```text
Ext(K_r(T)) subset C_r(T),                                 (1.5)
```

so `lambda` has one ordinary separated signed graph row.  This is the
provenance needed by the ordered construction.

The distinction between an exposed face and an exposed point matters.
Nothing in R-338 guarantees that the selected extreme point of the
possibly high-dimensional face `M` is uniquely exposed by a continuous
affine functional.  Every assertion below is therefore first stated for
an extreme `lambda`; the extra exposed conclusion is explicitly
conditional.

R-338 also warns that (1.4) is extremality in the restricted graph hull,
not diagonal ergodicity.  We do not replace it by extremality in the
ambient all-proper-product joining class.

---

## 2. Actual cube graph hulls and the ordered laws

For a finite labelled cell set `V`, let `C_V(T)` be the set of ordinary
weak limits

```text
(x -> (T^(n_v(k))x)_(v in V))_*mu -> rho,
min_(v!=w)|n_v(k)-n_w(k)| -> infinity.                     (2.1)
```

Put

```text
K_V(T)=closed convex hull C_V(T).                           (2.2)
```

The usual diagonal argument shows that `C_V(T)` is compact: for a
convergent sequence of cluster laws, choose from a representing row of
the `j`th law a stage which is within `1/j` on the first `j` tests and has
minimum gap greater than `j`.  Thus (2.2) is the genuine compact graph
hull, not the ambient invariant joining polytope.

Fix a finite axis set `I`, `d=|I|`, and `V_I=[r]^I`.  For each total order
`prec` on `I`, use the R-361 ordered same-row construction based on the
fixed row representing `lambda`.  A finite approximating grid has time at
cell `v` equal to

```text
n_v=sum_(q in I) p_(v_q)(m_q),                            (2.3)
```

and the scale limits are nested according to `prec`.

### Lemma 2.1 (ordinary diagonal provenance at fixed depth)

For every fixed `I` and `prec`,

```text
eta_(I,prec) in C_(V_I)(T).                               (2.4)
```

#### Proof

There are only finitely many nested limits and the weak topology on the
probability laws is metrizable.  Successively choose a tuple of scale
indices which approximates the iterated limit on the first `k` members of
a countable determining algebra within `1/k`.  The resulting single
sequence of sum grids converges ordinarily to `eta_(I,prec)`; no two
nested limits have been exchanged.

It remains to check the separation required in (2.1), since sums in (2.3)
can in principle cancel.  R-361 gives

```text
Law_eta_(I,prec)(Z_v,Z_w)=mu^2             for v!=w.       (2.5)
```

If a time difference in the chosen diagonal were bounded infinitely
often, pass to a subsequence on which it is one fixed signed integer `a`.
The corresponding two-cell graph marginal would then converge to
`(Id,T^a)_*mu`, not to `mu^2`.  A nontrivial mixing system cannot have
`(Id,T^a)_*mu=mu^2`.  This contradicts (2.5).  Since there are finitely
many pairs, the minimum absolute gap tends to infinity.  QED.

The lemma is only finite-depth provenance.  Different orders may require
different ordinary diagonals, and no single diagonal through all depths
or all chambers is asserted.

### Lemma 2.2 (restriction is an actual graph-hull map)

For every subset `W subset V`, coordinate restriction induces a
continuous affine map

```text
R_W:K_V(T) -> K_W(T).                                     (2.6)
```

#### Proof

Restriction of a literal separated graph row on `V` is a separated graph
row on `W`, so `R_W(C_V(T)) subset C_W(T)`.  Linearity and continuity give
the assertion on the closed convex hull.  QED.

For a complete axis line `ell` in `[r]^I`, enumerate its cells by the
role on the varying axis and write `L_ell=R_ell`.  The ordered line theorem
of R-361 and Lemma 2.2 give

```text
L_ell eta_(I,prec)=lambda                                (2.7)
```

for every line and every order.  In particular all these are equalities
inside `K_r(T)`, not merely inside the ambient class `P`.

The symmetric average

```text
bar eta_I=1/d! sum_(prec in Ord(I)) eta_(I,prec)           (2.8)
```

therefore belongs to `K_(V_I)(T)`.  Proposition 1.1 of R-361 still gives
literal-face projectivity and axis-permutation symmetry.  Formula (2.8)
is a finite convex-hull statement; it does not promote `bar eta_I` from
`K_(V_I)(T)` to `C_(V_I)(T)`.

---

## 3. The exact affine fiber and barycenter map

Define the common-line constrained set

```text
F_I(lambda)
 = {rho in K_(V_I)(T):L_ell rho=lambda for every axis line ell}.
                                                               (3.1)
```

### Proposition 3.1 (line extremality creates a face, not a point)

If `lambda in Ext(K_r(T))`, then `F_I(lambda)` is a compact face of
`K_(V_I)(T)`.  If `lambda` is exposed in `K_r(T)`, then
`F_I(lambda)` is an exposed face.

#### Proof

Suppose

```text
rho=s rho_1+(1-s)rho_2 in F_I(lambda),      0<s<1,         (3.2)
```

with `rho_1,rho_2 in K_(V_I)(T)`.  For every line,

```text
lambda=s L_ell rho_1+(1-s)L_ell rho_2,                    (3.3)
```

and both terms on the right belong to the actual `K_r(T)` by Lemma 2.2.
Extremality of `lambda` forces both terms to equal `lambda`.  Hence
`rho_1,rho_2 in F_I(lambda)`.

If a continuous affine `a` uniquely exposes `lambda`, then

```text
A_I(rho)=sum_(ell) a(L_ell rho)                            (3.4)
```

is maximized exactly when every line projection is `lambda`; thus it
exposes (3.1).  QED.

If only the nonproduct exposed face `M` from (1.3) is used, the same sum
of exposing functionals exposes

```text
{rho:L_ell rho in M for every ell}.                        (3.5)
```

This weaker face does not fix the line law and supplies no extra
identification.

Let `Delta(Ord(I))` be the finite priority simplex and define

```text
B_I:Delta(Ord(I)) -> K_(V_I)(T),
B_I(w)=sum_prec w_prec eta_(I,prec).                       (3.6)
```

This is the requested exact affine barycenter map into an actual graph
hull.  Equations (2.7) give the commutative diagram

```text
Delta(Ord(I)) --B_I--> F_I(lambda) subset K_(V_I)(T)
       |                                  |
       | constant                         | L_ell
       v                                  v
    {lambda} --------------------------> K_r(T),           (3.7)
```

or, algebraically,

```text
L_ell B_I(w)=lambda             for every w and ell.       (3.8)
```

Thus the projection of the priority barycenter is the trivial
decomposition

```text
lambda=sum_prec w_prec lambda.                            (3.9)
```

Extremality proves nothing beyond the equality already present in every
summand.

### Corollary 3.2 (the exact cube-level assertion that would work)

If `bar eta_I` is extreme in `F_I(lambda)`, then

```text
eta_(I,prec)=bar eta_I       for every prec.                (3.10)
```

In particular all finite axis-order laws agree.

#### Proof

Equation (2.8) is a barycenter of points of the face.  An extreme point
cannot be a nontrivial barycenter.  QED.

This corollary does not derive its hypothesis.  Indeed, if any two order
laws differ, their finite barycenter witnesses that `bar eta_I` is not
extreme in the face.  Proving that (3.1) is a singleton, or that the
particular point (2.8) is extreme in it, is already an origin-sensitive
axis-order theorem.

Choosing some other extreme point of `F_I(lambda)` does not solve the
problem.  Such a point is extreme in `K_(V_I)(T)` and hence, by Milman,
has ordinary graph provenance, but it is not the prescribed symmetric
average and need not be axis symmetric or projectively compatible as `I`
varies.

---

## 4. Complete-face extremality and posterior kernels

Let `F` and `G` be adjacent complete coordinate faces of `V_I` and let
`E=F intersection G`.  Put

```text
rho_prec^F=(R_F)_*eta_(I,prec),
rho_prec^G=(R_G)_*eta_(I,prec),
bar rho^F=1/d! sum_prec rho_prec^F,
bar rho^G=1/d! sum_prec rho_prec^G.                        (4.1)
```

By Lemma 2.2 these laws lie in actual graph hulls `K_F(T)` and `K_G(T)`.
Because all of their complete axis lines equal `lambda`, they lie in the
corresponding line-constrained faces `F_F(lambda)` and `F_G(lambda)`.

### Proposition 4.1 (a valid extremal criterion for kernel matching)

Suppose `bar rho^F` is extreme in a compact convex subset

```text
H_F subset K_F(T)                                        (4.2)
```

which contains every `rho_prec^F`; for example one may take
`H_F=F_F(lambda)` if the required extremality there is proved.  Then

```text
rho_prec^F=bar rho^F             for every prec.           (4.3)
```

Consequently the `E` marginal and the conditional kernel from `E` to the
exclusive part of `F` are priority-independent, modulo one common null
set.  The analogous statement holds for `G`.

If adjacent-face conditional independence is known under every marked
`eta_(I,prec)`, then (4.3) for either `F` or `G` is enough to make the
posterior-priority covariance of R-361 vanish.  Hence adjacent-face
conditional independence survives deletion of the priority.

#### Proof

The first assertion is extremality applied to the first barycenter in
(4.1).  Equality of the joint face laws includes equality of their `E`
marginals; uniqueness of disintegration modulo the common marginal gives
the kernel statement.  In the covariance formula of R-361, one
priority-independent response factor pulls out of the posterior average,
so the covariance is zero.  QED.

This is a sufficient criterion, not an available theorem.  Line
extremality says only that all the laws in (4.1) lie in `H_F`; it does not
make their average extreme there.  Moreover R-361 did not establish the
premise of componentwise adjacent-face conditional independence: its
order-independent star square controls arms through one cell, not two
complete adjacent faces.

There is no legitimate shortcut through conditional kernels.  The map

```text
rho_(F union G) -> rho(dz_(F\E)|z_E)                       (4.4)
```

is a disintegration and is nonlinear in `rho`.  For a chamber mixture,
the conditional law is reweighted by the posterior chamber probability

```text
q_prec(z_E)
 = (1/d!) d(rho_prec^E)/d(bar rho^E)(z_E),                 (4.5)
```

exactly as in R-361.  Thus (4.4) is not an affine projection to any
joining hull.  Extremality may be applied to the joint face restriction
in (4.1), which is affine; it may not be applied directly to the kernels.

---

## 5. Component saturation and ordinary provenance

The finite priority decomposition (2.8) needs no component-saturation
hypothesis: Lemma 2.1 already puts every displayed summand inside the same
actual cube graph hull.  This is why Proposition 3.1 is valid.

Diagonal ergodic decomposition is different.  Let

```text
bar eta_I=int xi_omega dtheta(omega)                       (5.1)
```

be its decomposition for the cellwise action `T^(times V_I)`.  The
ambient argument of R-338 may retain proper product marginals, but it does
not put `xi_omega` in `K_(V_I)(T)`.  Without that membership, the line
laws `L_ell xi_omega` need not lie in `K_r(T)`, so extremality of `lambda`
in `K_r(T)` cannot be applied to their barycenter.

If the cube graph hull satisfied component saturation

```text
rho in K_(V_I)(T)
 => almost every diagonal ergodic component of rho is in K_(V_I)(T),
                                                               (5.2)
```

then Proposition 3.1 would imply

```text
xi_omega in F_I(lambda)       for almost every omega.       (5.3)
```

This is a genuine gain: line extremality would survive passage to an
ergodic component.  It still would not imply any of the following.

```text
xi_omega is axis symmetric;
xi_omega equals the uniform priority average;
the ordered laws eta_(I,prec) coincide;
the adjacent-face posterior kernels coincide.              (5.4)
```

A finite axis permutation generally permutes the components in (5.1), so
choosing one can lose symmetry.  Averaging its finite orbit restores
symmetry but can lose ergodicity and ordinary graph provenance.

There is a complementary convex choice.  An extreme point of
`F_I(lambda)` is extreme in the full graph hull and therefore belongs to
`C_(V_I)(T)` by Milman.  Under (5.2) it would also be diagonally ergodic.
But no argument identifies that point with `bar eta_I`, makes it
axis-symmetric, or makes choices at different depths projectively
consistent.  This is precisely the graph-provenance/component mismatch of
R-338 at cube level.

---

## 6. Stationary two-chamber stress with an extreme nonproduct line

The following stress shows that extremality of every complete line has no
purely probabilistic power to remove a hidden priority.  Unlike the
abstract finite stress of R-361, its cells are stationary processes and
its common nonproduct line is extreme in an actual line graph hull.  It is
not claimed to have higher-cube graph origin.

### 6.1 Preserving the actual extreme line under a Bernoulli product

Let `(Y,beta,sigma)` be the fair two-sided Bernoulli shift and put

```text
S=T times sigma.
```

For every separated signed `r`-row, the graph joining factors exactly as

```text
Delta_m^S=Delta_m^T tensor Delta_m^sigma,                  (6.1)
```

and Bernoulli mixing of all orders gives

```text
Delta_m^sigma -> beta^r.                                  (6.2)
```

It follows in both directions that

```text
C_r(S)={rho tensor beta^r:rho in C_r(T)},
K_r(S)={rho tensor beta^r:rho in K_r(T)}.                  (6.3)
```

The embedding in (6.3) is an affine homeomorphism.  Therefore

```text
Lambda=lambda tensor beta^r                               (6.4)
```

is a nonproduct extreme point of the actual `K_r(S)`; it is exposed if
`lambda` is exposed.

### 6.2 The finite-cell stationary priority law

Use three axes and the cell set `V=[r]^3`; only the role values `0,1` are
used in the density below.  For a sign array `z in {+1,-1}^V`, define

```text
C=z_(0,0,0) z_(0,0,1),
A=z_(0,1,0) z_(0,1,1),
B=z_(1,0,0) z_(1,0,1).                                  (6.5)
```

Fix `0<t<1`.  Relative to the uniform sign law on all `r^3` cells, put

```text
dP_theta/dm_V=(1+t theta A C)(1-t theta B C),
theta in {+1,-1}.                                         (6.6)
```

The density is positive and normalized.  Swapping the first two axes
maps `P_+` to `P_-`.  Let

```text
F={v:v_1=0},    G={v:v_2=0},    E=F intersection G.       (6.7)
```

Given all signs in `E`, the two factors in (6.6) depend separately on the
exclusive `F` and `G` variables.  Hence

```text
F is conditionally independent of G over E under P_theta. (6.8)
```

Moreover

```text
E_(P_theta)(A|E)=t theta C,
E_(P_theta)(B|E)=-t theta C.                              (6.9)
```

Every complete coordinate line has the uniform product law under each
`P_theta`.  Indeed the nonconstant characters in the expansion of (6.6)
have supports `supp(AC)`, `supp(BC)`, and `supp(AB)`, and each support
varies in at least two axes.  None is contained in a coordinate line, so
marginalizing to any line kills every nonconstant character.

Now take independent copies of the whole array (6.6) at every temporal
site `n in Z`, with one global fixed value of `theta`.  Denote the resulting
law on `Y^V` by

```text
P_hat_theta=P_theta^(tensor Z).                           (6.10)
```

It is invariant under the diagonal Bernoulli shift.  Every complete line
has law `beta^r`, and (6.8)--(6.9) hold processwise; in particular they
hold for the time-zero parity tests.

Choose two ordered carrier laws at depth three which are exchanged by the
first-two-axis swap:

```text
eta_+=eta_([3],1 prec 2 prec 3),
eta_-=eta_([3],2 prec 1 prec 3).                          (6.11)
```

Define invariant laws on `(X times Y)^V` by

```text
zeta_theta=eta_theta tensor P_hat_theta,
bar zeta=1/2(zeta_+ + zeta_-).                            (6.12)
```

Every complete line under both chambers and their average has law
`Lambda` from (6.4), hence a nonproduct extreme law in the actual line
graph hull `K_r(S)`.

The intersection face `E` is the complete third-axis line.  Ordered face
projectivity gives the same carrier marginal `lambda` under `eta_+` and
`eta_-`; the Bernoulli `E` marginal is also the same product law.  Thus
the posterior chamber probability given the full intersection is exactly
`1/2`.  Forgetting the priority and using (6.9) gives

```text
E_barzeta(A|E)=E_barzeta(B|E)=0,
E_barzeta(AB|E)=-t^2.                                    (6.13)
```

Here `A,B,C` denote the time-zero Bernoulli parities and conditioning also
includes the carrier coordinates of `E`.  Therefore the two complete
faces fail conditional independence over their intersection in the
unmarked invariant law.  The priority response kernels are visibly
different even though every complete line is the same extreme
nonproduct `Lambda`.

On the Bernoulli stress factor alone, (6.8) says that each marked chamber
has the desired adjacent-face conditional independence.  The genuine
ordered carrier is not asserted to have that full square; that is already
one of the independent missing statements in R-361.  The stress is used
only to refute the proposed implication from line extremality to kernel
matching.

### 6.3 Exact provenance boundary of the stress

The laws `zeta_theta` are invariant stationary cube joinings, but they do
not belong to `K_V(S)`.  For every literal separated `V`-graph row of
`S`, the Bernoulli marginal converges to `beta^V`.  Convexification does
not change that fixed marginal.  In contrast, the Bernoulli marginal in
(6.12) contains the nonzero characters in (6.6), or the character
`-t^2AB` after averaging.

Thus the stress does not disprove a possible theorem saying that the
specific origin tag inside `F_I(lambda)` collapses the fiber.  It proves
that such a theorem would have to use higher graph provenance; it cannot
follow from invariance, line extremality, common line laws, axis swapping,
or the posterior covariance formalism alone.

---

## 7. Exact strongest statement and reopen criterion

The safe convex conclusion is

```text
all priority chambers lie in one actual graph-hull face F_I(lambda),
and line extremality is exhausted by that membership.                   (7.1)
```

One of the following additional theorems would advance the route.

1. Prove that the particular symmetric point `bar eta_I` is extreme in
   `F_I(lambda)`, or that this face is a singleton.  Corollary 3.2 would
   then give finite axis-order equality.
2. For each adjacent pair, first prove conditional independence in every
   marked chamber and then prove that one averaged complete-face marginal
   is extreme in its actual constrained face graph hull.  Proposition 4.1
   would then kill the posterior-priority covariance.
3. Prove component saturation for the cube graph hulls and an additional
   selection theorem retaining finite-axis symmetry and projective
   compatibility.  Saturation alone gives only (5.3).
4. Prove directly, from the same signed cyclic rows, that one complete-face
   conditional kernel is independent of insertion rank.  This is an
   origin-sensitive identity and cannot be replaced by an affine
   extremality slogan.

None is obtained from R-338 plus R-361.  In particular, selecting an
extreme point somewhere in the constrained face changes the prescribed
priority average, while selecting an ambient ergodic component can lose
graph provenance.

---

## 8. Signed-time, convexity, and circularity audit

1. The initial row has arbitrary signed and interlaced entries.  A common
   translation may set one role time to zero; no role is assumed positive.
2. The sum-grid times in (2.3) can cancel.  Separation of the ordinary
   diagonal is checked from its limiting two-cell product marginals, not
   from an unproved ordering of scale magnitudes.
3. Depth and priority order are fixed before each ordinary diagonal is
   chosen.  No nested limits are exchanged and no one sequence is claimed
   to realize every chamber or every depth.
4. `bar eta_I` is put in `K_(V_I)(T)` by a finite convex combination.  It
   is never called a member of `C_(V_I)(T)` without a separate theorem.
5. Every extremality argument is made after verifying that all summands
   lie in the same actual graph hull.  Ambient membership in the class of
   invariant proper-product joinings is not substituted.
6. A nonproduct extreme point of `K_r(T)` need not be diagonally ergodic,
   singular, or exposed.  The R-338 component-saturation gap is retained.
7. The inverse image of an extreme point is a face.  It need not be a
   singleton, and membership in a face does not make the prescribed point
   extreme in that face.
8. Restriction to a joint face law is affine.  Conditional disintegration,
   posterior reweighting, and conditional-expectation channels are not.
9. Complete-face extremality can only be used after proving that every
   chamber face law belongs to the stated actual constrained graph hull.
   Lemma 2.2 supplies this membership for restrictions of the genuine
   chambers.
10. Even equality of all priority chambers would only remove the priority
    covariance.  It would not by itself prove adjacent-face conditional
    independence inside that common chamber.
11. The stationary sign stress has an actual extreme line law but is
    explicitly outside the higher cube graph hull.  It is a logical stress,
    not a counterexample to multiple mixing or to an origin-sensitive
    fiber-rigidity theorem.
12. Passing to diagonal ergodic components is not performed inside a graph
    hull without the missing saturation theorem.  Passing to a convex
    extreme point is not claimed to preserve axis symmetry or the
    projective hierarchy.

## 9. Status

The exact new statements are Lemmas 2.1--2.2, the actual graph-hull fiber
and barycenter map (3.1)--(3.8), the valid complete-face extremality
criterion in Proposition 4.1, and the invariant extreme-line stress
(6.1)--(6.13).

The proposed use of line extremality is blocked.  It confines all priority
chambers to one graph-hull face but cannot identify points inside that
face or linearize their posterior conditional kernels.  Component
saturation would preserve the line constraint under ergodic decomposition
but would not supply the missing symmetric cube extremality or
adjacent-face square.
