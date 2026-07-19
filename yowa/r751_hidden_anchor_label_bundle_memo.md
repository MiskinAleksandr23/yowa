# R-751 memo: hidden-anchor finite labels cannot be compiled as an exact graph law

## 0. Verdict

Fix one completed depth and the positive finite label of R-749.  There is an
exact probability law which carries one common label on two arms and gives
cross-FER with equality.  It cannot be the marginal of an unweighted
off-diagonal graph cluster while retaining the registered flat response.
The obstruction is already R-747's compact-invariant theorem:

```text
exact finite-label common-anchor probability compiler; CLOSED NO.       (0.1)
```

Indeed, the desired remote arm operator is `K_d^*P_dK_d`, where `P_d` is
conditional expectation onto the finite label.  It has finite rank and
positive quadratic form on the Rajchman flat.  If it had unweighted graph
origin, invariance would make it commute with the diagonal Koopman unitary;
R-747 then forces that quadratic form to be zero.

The two obvious anchor constructions land on opposite sides of the target.

1. One literal shared anchor has the correct label weights `p_gamma`, but it
   keeps the two arms coupled through the **entire** anchor.  After deleting
   the anchor it gives the bare square `K_d^*K_d`, whose off-word response is
   exactly zero.
2. Two remote anchors can be independent inside a common label, but their
   unweighted label masses are `p_gamma^2`.  Correcting them to `p_gamma`
   requires the inverse-frequency matching density `1/p_gamma`, exactly the
   weighted R-085 construction.

Adding finitely many anchor coordinates and then marginalizing them does not
alter any retained graph marginal.  Keeping many candidate arms makes arity
grow and destroys the full proper-face condition; choosing a matching pair
according to the observed labels makes the output a piecewise orbit map,
not a fixed power of `T`.  Exact collisions violate separation, fixed anchor
offsets remain word-diagonal, and escaping offsets lose the label response.

The canonical early-prefix repair still has exact response
`r^(1-d)||q||_2^2`.  A label retaining fixed positive energy must remain
dependent on almost the whole moving suffix, so the first
`b_1 <-> a_2` chronology problem is not avoided.

The closed statement (0.1) is deliberately narrow.  It does not rule out a
growing-rank diffuse bundle whose final operator is noncompact, and it does
not rule out the finite-stage marked scalar route.  Those are precisely the
open R-750 alternatives:

```text
compatible bounded physical feature factorization; G_feat OPEN
direct grouped-to-interleaved scalar transport;     G_AFS OPEN
noncompact invariant response-retaining mixer;      G_graph OPEN
normalized pair-flat entrance;                      G_split OPEN.       (0.2)
```

No multiple-mixing theorem or counterexample is obtained.

---

## 1. The exact common-label target

At a completed depth write the marked joining as

```text
lambda_d(dx,dy)=nu_d(dx)kappa_x(dy),                (1.1)
```

where `y` is one complete remote arm.  Let
`G_d={A_gamma:gamma in Gamma_d}` be the full finite label partition,

```text
p_gamma=nu_d(A_gamma)>0,
nu_gamma=p_gamma^(-1)1_(A_gamma)nu_d,
bar(kappa)_gamma=int kappa_x dnu_gamma(x),
P_d=E(.|G_d).                                       (1.2)
```

The probability extension which really carries one common label and two
independent anchors inside that label is

```text
zeta_(d,L)
 =sum_gamma p_gamma delta_gamma
    tensor[int nu_gamma(dx_0)kappa_(x_0)(dy^0)]
    tensor[int nu_gamma(dx_1)kappa_(x_1)(dy^1)].     (1.3)
```

Its two marked one-arm marginals agree.  After deleting the label and the
two anchors, its remote law is

```text
rho_(d,L)=sum_gamma p_gamma
                 bar(kappa)_gamma tensor bar(kappa)_gamma.             (1.4)
```

Thus the R-750 common-label lemma applies entry by entry.  The complete-arm
operator of (1.4) is exactly

```text
M_(d,L)=K_d^*P_dK_d.                                 (1.5)
```

R-747/R-749 prove two further facts.

```text
rank(M_(d,L))<=|Gamma_d|<infinity,                  (1.6)

<b_d,M_(d,L)b_d>
 =||P_dK_db_d||_2^2>=c_0>0                         (1.7)
```

after the quantization error is fixed sufficiently small.  The law (1.4)
has product law on every proper remote face by conditional privacy.  Hence
positivity, common-label typing, response and proper faces are all present
at the grouped probability level.  Only graph provenance is missing.

The rare-atom deletion in R-749 does not define another law of the form
(1.4).  It is a bounded marked sub-sum used for the scalar AFS route.  All
probability and proper-face statements in this section use the full label
partition.

---

## 2. Exact finite-label graph-provenance no-go

### Proposition 2.1

There is no invariant probability joining on the two complete remote arms
whose Markov operator is (1.5) and for which (1.7) holds.  In particular,
`rho_(d,L)` cannot be an unweighted off-diagonal graph cluster of the
original transformation while retaining the positive R-749 response.

#### Proof

Every off-diagonal graph cluster is invariant under the diagonal action.
Therefore its complete-arm Markov operator commutes with the remote diagonal
Koopman unitary `W_d`.  By (1.6), `M_(d,L)` is positive and compact.

The persistent flat `b_d` has the exact Rajchman spectrum of the fixed
centered payload:

```text
<W_d^h b_d,b_d> ->0                 as |h|->infinity. (2.1)
```

R-747 Proposition 4.1 says that every positive compact operator commuting
with `W_d` has zero quadratic form on `b_d`.  Hence

```text
<b_d,M_(d,L)b_d>=0,                                 (2.2)
```

contradicting (1.7).  QED.

The same proof applies if (1.3) is first presented as a larger marked graph
cluster and its label/anchor coordinates are then projected away: coordinate
projections of invariant graph clusters are invariant graph clusters.

Growing the finite number of label atoms does not evade Proposition 2.1 at
one fixed completed depth: every exact finite partition still gives a
compact operator.  A possible escape must avoid realizing any exact finite
law (1.4) as a completed cluster and instead take one moving diagonal whose
limit has an infinite-rank diffuse residual.  That is an approximate,
noncompact `G_feat/G_graph` route, not a finite-label probability compiler.

---

## 3. The exact-anchor versus matched-anchor trilemma

### 3.1 One shared anchor gives the bare square

R-425 realizes the retained two-star

```text
zeta_exact(dx,dy^0,dy^1)
 =nu_d(dx)kappa_x(dy^0)kappa_x(dy^1)                (3.1)
```

by one unweighted, pairwise-separated row of the original `T`.  Marking
`gamma=L_d(x)` does not change this law.  Deleting the anchor and its mark
gives

```text
rho_exact=int kappa_x tensor kappa_x dnu_d(x),
M_exact=K_d^*K_d.                                   (3.2)
```

It does not give (1.4).  The exact operator decomposition is

```text
K_d^*K_d
 =K_d^*P_dK_d+K_d^*(I-P_d)K_d.                     (3.3)
```

On the persistent word sector R-747 proves

```text
Phi(K_d^*K_d)=0,
Phi(K_d^*P_dK_d)>=c_0-o(1),
Phi(K_d^*(I-P_d)K_d)=-Phi(K_d^*P_dK_d).             (3.4)
```

Thus carrying the finite label on the literal anchor does not coarsen the
conditioning.  The within-label anchor residual cancels the desired deleted
response exactly.

Keeping the full anchor in the endpoint also fails the required marginal
type: the proper marginal `(x,y^0)` is the old nonproduct joining.  R-425
recovers proper faces only after deleting the anchor, at which point (3.2)
is forced.

### 3.2 Independent anchors require matching weight

Under two independent anchors, the unweighted mass of the event
`x_0,x_1 in A_gamma` is `p_gamma^2`, not `p_gamma`.  The exact kernel which
changes the independent law into (1.3) is

```text
W_d(x_0,x_1)
 =sum_gamma 1_(A_gamma)(x_0)1_(A_gamma)(x_1)/p_gamma. (3.5)
```

It has integral one and gives (1.4) after the anchors are deleted.  If the
atoms are equal, (3.5) is simply the normalized indicator of label equality.
For retained atoms with `p_gamma>=delta`, it is bounded by `delta^(-1)`.

At orbital graph stages, however, (3.5) becomes a moving source density

```text
x |-> W_d(x,T^s x).                                 (3.6)
```

This is exactly R-085's bounded matching realization.  The graph source is
`W_d(x,T^s x)nu_d(dx)`, not the invariant unweighted source `nu_d`.  Removing
the density gives independent labels and cancels the response.  R-085's
Bernoulli example shows that even a uniform `L-infinity` bound and weak-star
convergence of the density to one do not permit deletion against the moving
endpoint test.

For the full label partition, rare atoms can additionally make
`||W_d||_infinity` diverge.  Deleting those atoms restores a bounded marked
scalar but no longer gives a probability joining with the original
marginals.  Hence rare-atom truncation does not repair graph provenance.

### 3.3 No unweighted middle operation

The two lawful endpoints are therefore

```text
same exact anchor:      correct p_gamma, unwanted within-atom residual;
independent anchors:    correct independence, wrong p_gamma^2 weights.   (3.7)
```

Removing the residual in the first line is the projection `P_d`; correcting
the weights in the second is the matching density (3.5).  Both are the same
post-completion finite conditional square viewed from opposite sides.
Neither is an unweighted fixed-power graph operation.

R-549's finite-factor sibling projection does not add a third option.  It is
a lawful conditional expectation of coefficients of the genuine R-425
sibling law, but its projected coupling is not asserted to be a Koopman
graph limit.  It transports the complete exact-anchor sibling channel, not
independent anchors rematched within a finite label.

---

## 4. Finite and growing anchor bundles

### Lemma 4.1 (projection invisibility)

Let `I` be retained graph roles and `J` any auxiliary anchor bundle.  For
every finite tuple of integer times,

```text
pi_I [x |->(T^(n_i)x)_(i in I union J)]_*mu
 =[x |->(T^(n_i)x)_(i in I)]_*mu.                   (4.1)
```

Thus adjoining auxiliary graph coordinates and later marginalizing all of
them has no effect at any finite stage or in any weak limit.

This elementary identity does not say that auxiliary roles are useless in
a proof: they may expose a coefficient or guide an external diagonal
choice.  It says that they do not themselves compile a conditional law into
the retained unweighted marginal.  Any claimed change must enter through
one of the following nontrivial operations:

```text
source conditioning/weighting;
source-dependent selection among coordinate times;
a new factor or extension of the transformation;
or a direct theorem selecting retained times with the desired graph limit.
                                                                    (4.2)
```

The first three leave the required graph class.  The fourth is precisely
the open graph/AFS problem, not a consequence of having written down the
bundle.

### 4.2 Pigeonhole matching does not give a graph role

With `m` labels, `m+1` candidate anchors contain a matching pair at every
source point.  The matching indices `i(x),j(x)` depend on the observed
labels.  Consequently

```text
x |->(T^(n_(i(x)))x,T^(n_(j(x)))x)                  (4.3)
```

is a piecewise orbit map, not a graph of two fixed powers.  Adding an
independent tie-breaker coordinate does not change this typing; it produces
a selector factor or an extension, not an ordinary row of the original
`T`.

Keeping all candidates does not preserve the endpoint hypotheses.  A
deleted `N`-star with `N>=3` has a proper marginal containing two complete
dependent arms, exactly the R-425 `N`-star no-go.  More generally, if several
nonproduct candidate pairs are retained, deleting one coordinate from an
unrelated candidate leaves a full nonproduct pair in a proper marginal.
Uniformly averaging over candidate pairs is a convex/marked scalar
operation, not one unweighted graph row.

If every candidate is hidden and a fixed pair is retained, Lemma 4.1 returns
the unconditioned fixed-pair law.  This gives the exact selector trilemma:

```text
keep candidates -> growing arity and improper faces;
select by labels -> piecewise powers, not a graph row;
project candidates -> no change in the retained marginal.             (4.4)
```

### 4.3 Natural carrier size at completed depth

The label `L_d` is a nonlinear function of a completed depth-`d` flat.  Its
literal anchor consists of `N_d=r^d` base cells.  Keeping that anchor as
actual original-source graph coordinates therefore uses a growing bundle.
Compressing its finite value into one marked test is lawful for scalar
coefficients, but it is not a new coordinate of `X` and cannot drive an
unweighted conditional resampling.

Leaving the whole anchor bundle in the endpoint violates fixed arity and
retains a nonproduct anchor-plus-complete-arm proper marginal.  Deleting it
returns the bare square by Section 3 and Lemma 4.1.  Replacing it by one
actual carrier coordinate whose finite partition predicts `L_d` would be a
new fixed-arity graph synchronization theorem; if its conditional remote
kernel factored exactly through that finite carrier, Proposition 2.1 would
again rule out positive Rajchman response.

---

## 5. Collision and offset audit

Duplicating an anchor time in two graph roles enforces exact equality, not
label equality, and violates pairwise separation.  Sharing that anchor as
one role is the lawful R-425 construction and gives the bare square (3.2).

Using two anchor roles at a fixed offset `k` does not make the marked row
pairwise separated if those roles remain in the output.  After the anchors
are hidden, R-747 gives the lawful proper-face offset channel

```text
M_(d,k)=K_d^*U_d^kK_d.                               (5.1)
```

It is exactly word-diagonal:

```text
<J_uq,U_d^kJ_vq>
 =1_(u=v)<q,U_0^kq>.                                (5.2)
```

Hence every fixed offset and every fixed finite combination of offsets has
zero deleted word response.  If `|k_d|->infinity`, Rajchman/mixing decay
removes the total response.  Choosing `k` according to the finite label is
again a piecewise orbit map or a matching weight.

Arithmetic collisions among remote output times are likewise unavailable:
literal collisions violate the separated-row hypothesis, while collisions
confined to coordinates which are later projected away cannot alter the
retained marginal by Lemma 4.1.

---

## 6. Prefix chronology and response cost

The only registered way to make a label available before the future suffix
moves is to factor it through the canonical frozen prefix face
`A_(k,d)` of R-749.  Its exact response bound is

```text
||E(v_d|A_(k,d))||_2^2
 =r^(-(d-k))||q||_2^2.                              (6.1)
```

Every finite label or sequential channel factoring through that same
Markov bottleneck obeys the corresponding upper bound.  At the first swap,
`k=1`, so

```text
T_d(L)<=r^(1-d)||q||_2^2 ->0.                       (6.2)
```

Conversely, retaining a fixed lower frame through (6.1) requires
`d-k=O(1)`.  Such a label depends on all but a bounded number of the future
suffix digits and is not frozen during `b_1 <-> a_2`.  Thus the exact
tradeoff is

```text
early physical availability -> exponential response loss;
positive response            -> moving whole-depth label.              (6.3)
```

No claim is made that arbitrary joint bundles satisfy a sum of the
single-prefix bounds: secret-sharing stresses forbid such an origin-free
tensorization.  A genuinely different finite visible sigma-field could
escape (6.1), but proving that it is carried by the physical graph history
with positive response is exactly the open synchronization problem.

---

## 7. Weakest surviving construction

The exact finite-label probability-law route is closed.  The surviving
construction must avoid compact invariant provenance.  There are two
honest formulations.

### 7.1 Direct scalar route

Keep the finite label only inside the bounded retained tests of R-749 and
prove the concrete AFS inequality on one common unweighted interleaved row.
This does not claim that the marked sub-sum is a joining.  R-750 calls the
needed direct gate `G_AFS`.

### 7.2 Diffuse feature route

Construct the actual physical word kernel entrywise through a common
coupling space `H_d` as in R-750 `G_feat`, with reader energy `o(N_d)` and
positive left-right flat response.  The common space may be generated by a
growing bundle, but its completed graph operator must retain an
infinite-rank diffuse residual; otherwise Proposition 2.1 applies.  The
bundle must be a factorization of the actual fixed-power word kernel, not an
auxiliary family which disappears under projection.

Equivalently, bypass finite labels and construct the R-747 noncompact
invariant mixer with positive total response and vanishing effective word
diagonal.  This is the weakest probability-law target still compatible with
Rajchman spectrum.

These formulations preserve the exact scope:

```text
literal shared full anchor -> desired finite label square;       FALSE
two separated anchors -> finite label square without weight;     FALSE
finite auxiliary bundle + marginalization -> changed graph law;  FALSE
exact finite-rank invariant common-label law with response;      CLOSED NO
moving scalar AFS coefficient;                                  OPEN
growing/diffuse noncompact physical factorization;               OPEN.  (7.1)
```

Even either open construction would still leave the normalized
pair-flat/conditional-independence entrance `G_split`.  The classical
multiple-mixing question remains open.
