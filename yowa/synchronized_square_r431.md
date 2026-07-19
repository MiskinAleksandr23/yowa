# R-431: Namioka points, fragmentability, and the synchronized square

## 0. Outcome

Keep the notation of R-427.  After halving a positive ordered-gap row, let

```text
A_(h_i) -> p,                 p^2=c_Pi,                (0.1)
```

in the Ellis semigroup `E=E(X_gr)` of the complete graphical WAP hull.  A
cluster of the doubled row

```text
A_(2h_i) -> q                                          (0.2)
```

is the synchronized square attached to that representing row.  The first
point of this note is that it need not be a function of `p`: before a
descent theorem is proved, the honest object is the set of all such `q`.

There is a useful exact Namioka theorem.  Since `X_gr` is compact metrizable
and WAP, the Ellis action

```text
E x X_gr -> X_gr,             (a,x) |-> ax             (0.3)
```

is separately continuous.  There is a dense `G_delta` set `J subset E`
such that (0.3) is jointly continuous at every point of `J x X_gr`.  Every
`a in J` is a left joint-continuity point for Ellis multiplication against
every second factor.  Consequently, if the particular directional root
`p` in (0.1) belongs to `J`, then

```text
A_(2h_i)=A_(h_i)^2 ->p^2=c_Pi.                         (0.4)
```

An even weaker sufficient condition is enough: for a dense set of
`x in X_gr`, joint continuity of (0.3) only at `(p,px)` forces (0.4).
Tail equicontinuity of the particular maps `A_(h_i)` at those points is
also sufficient.  These are exact conditional lemmas, not an appeal to
unspecified regularity.

Namioka's generic set does not locate a prescribed directional `p`.
Multiplication by a principal unit preserves `J`, so translating a good
point reaches `p` only when it reaches it **exactly** inside the same unit
orbit.  A limit of good translates can be bad.  The dilation-fixed WAP
marker of R-150 makes this literal.  It has a compact metrizable WAP phase
and compact metrizable enveloping semigroup, with

```text
R_(2^k v)->P,          R_(2^(k+1)v)->P,
P^2=c_0,               P!=c_0.                        (0.5)
```

Every finite translation is an isolated joint-continuity point, but their
limit `P` is not.  Thus both the phase and its Ellis semigroup may be
uniform Eberlein and Rosenthal compacta while the synchronized square at
the selected boundary point differs from the Ellis square.  On the weak
Hilbert ball the same geometry is the elementary matrix
`<e_i,e_j>=delta_(ij)`: the ball is reflexive, uniformly Eberlein, and
dentable, but the inner product is not jointly weakly continuous at
`(0,0)`.  Fragmentability and dentability supply small neighborhoods at
some points, not at this named point.

Positivity and affinity do not repair the issue.  Passing the marker to
`Prob(K)` gives continuous positive affine maps and preserves (0.5).
Here `K` is countable, so `M(K)` is an `l^1` space and its probability
simplex is norm-dentable.  The failure therefore survives a compact
metrizable Bauer simplex and a genuine positive affine linearization.

There is also a sharp WOT model.  For
`Gamma=direct_sum_n Z/2Z`, the commuting regular unitaries
`U_n=lambda(e_n)` satisfy

```text
U_n ->0 WOT,                 U_n^2=I.                  (0.6)
```

The positive projections `Q_n=(I+U_n)/2` satisfy
`Q_n->I/2` WOT and `Q_n^2=Q_n`, whereas `(I/2)^2=I/4`.
WOT compactness and operator positivity are therefore insufficient.  In
the other direction, a WOT-continuous faithful semigroup representation by
contractions does force synchronized squaring when the boundary operator
is an isometry or coisometry: weak convergence then upgrades on one side
to strong convergence, so products pass to the limit.

The models must not be conflated.  The universal WAP compactification has
a canonical continuous doubling map, but it need not agree with Ellis
squaring and need not descend through a graph factor.  The WAP and WOT
markers do not have the common cyclic spatialization by powers of one
fixed Koopman unitary.  The actual graph hull has that spatialization, but
it supplies neither Namioka regularity at the named `p` nor strong operator
convergence.  Proving that this same-`U`, same-graph origin forces (0.4)
would prove the R-427 order step; it is not a consequence of the generic
topological hypotheses tested here.

Status: exact conditional Namioka, equicontinuity, translation, and WOT
lemmas are proved; Eberlein/Rosenthal, dentable, positive-affine, and
many-generator unitary stresses are sharp.  No unrestricted order descent
or target solution is claimed.

---

## 1. Three different compactifications and the honest synchronized fiber

Let `S=N_0^d` be the ordered-gap semigroup and write `A_h` for the action
corresponding to the absolute configuration `Dh`.  Let `X=X_gr` and
`E=E(X)`.  The WAP conclusion of R-427/R-250 gives:

```text
E is compact, commutative, associative, and semitopological;
every a in E is a continuous selfmap of X.             (1.1)
```

For a net `h_i` with `A_(h_i)->p`, define

```text
Sync_2(p;h_i)={cluster points of A_(2h_i)}.             (1.2)
```

If the doubled net converges, its limit will be denoted
`delta_2^[h](p)`.  This superscript is essential unless descent through the
Ellis factor has separately been proved.  The assertion needed by R-427 is

```text
Sync_2(p;h_i)={p^2}                                    (1.3)
```

for every directional half-row representing `p`.

The universal WAP compactification makes the distinction precise.  Let
`W=S^WAP`.  The semigroup endomorphism `h|->2h` extends to a continuous map

```text
D_2:W->W.                                               (1.4)
```

The WAP graph action gives a continuous semigroup epimorphism

```text
theta:W->E.                                             (1.5)
```

After taking a subnet, a representing row has a lift `h_i->u in W`, and

```text
p=theta(u),
delta_2^[h](p)=theta(D_2u),
p^2=theta(u^2).                                        (1.6)
```

Thus there are two independent questions:

1. `D_2` descends through `theta` precisely when
   `theta(u)=theta(v)` implies `theta(D_2u)=theta(D_2v)`.
2. Even when it descends, its value at `p` equals `p^2` only if an
   additional diagonal-continuity statement holds there.

Agreement on principal points does not settle the second question because
`a|->a^2` is not known to be continuous.  Formula (1.6) also shows why a
universal WAP countermarker is not automatically visible in the graph
factor: `theta` may kill the detector.  Conversely, a synchronized graph
limit is not canonical merely because its marginal Ellis limit is.

## 2. Exact continuity and equicontinuity lemmas

### Lemma 2.1 (diagonal joint continuity)

Let `E` be a compact semitopological semigroup.  If multiplication is
jointly continuous at `(p,p)`, then every net `a_i->p` satisfies

```text
a_i^2->p^2.                                             (2.1)
```

In particular, for `a_i=A_(h_i)`, every synchronized cluster equals the
Ellis square.

#### Proof

Apply joint continuity to the net `(a_i,a_i)->(p,p)`.  The finite identity
`A_(h_i)^2=A_(2h_i)` then gives the last assertion.  QED.

This elementary lemma is sufficient but stronger than necessary for the
graph problem.  The action formulation identifies the exact smaller set
of points which is used.

### Lemma 2.2 (continuity only over the image of `p`)

Let a compact semitopological semigroup `E` act separately continuously on
a compact Hausdorff space `X`, and assume every element of `E` is a
continuous map.  Suppose `D subset X` is dense and the action is jointly
continuous at

```text
(p,px) in E x X             for every x in D.          (2.2)
```

Then every net `a_i->p` satisfies `a_i^2->p^2` pointwise on `X`.

#### Proof

For `x in D`, put `y_i=a_i x`.  Pointwise convergence gives `y_i->px`.
Joint continuity at `(p,px)` gives

```text
a_i^2x=a_i y_i ->p(px)=p^2x.                           (2.3)
```

Every cluster `q` of `a_i^2` therefore agrees with `p^2` on `D`.  Both are
continuous maps, so they agree on `X`.  Compactness then makes the whole
net converge to `p^2`.  QED.

### Lemma 2.3 (rowwise asymptotic equicontinuity)

Let `X` be compact metric and let `a_i->p` pointwise inside a compact
pointwise family `E subset C(X,X)` all of whose members are continuous.
Let `D subset X` be dense.  Suppose that for every `x in D` and
`epsilon>0` there are a neighborhood `V` of `px` and an index `i_0` such
that

```text
d(a_i y,a_i(px))<epsilon
for y in V and i>=i_0.                                 (2.4)
```

Then `a_i^2->p^2` pointwise.

#### Proof

For large `i`, `a_ix in V`.  Hence

```text
d(a_i(a_ix),p(px))
 <=d(a_i(a_ix),a_i(px))+d(a_i(px),p(px))->0.           (2.5)
```

Use density and continuity exactly as in Lemma 2.2.  QED.

Lemma 2.3 is a genuine fragmentability target: it asks for small
oscillation of the **particular tail family** at the named points `pD`.
Ordinary fragmentation only guarantees such small pieces somewhere in
each closed set and does not imply (2.4).

### Corollary 2.4 (conditional order step)

Under the least-order hypotheses of R-427, let `g_i=2h_i+e` after fixing
parity and let `A_(h_i)->p`.  If any one of Lemmas 2.1--2.3 applies, then

```text
A_(g_i)=A_e A_(2h_i)->A_e p^2=A_e c_Pi=c_Pi.           (2.6)
```

Thus the original row is product.  No rate and no metrizability of `E` is
used in Lemmas 2.1--2.2.

## 3. What Namioka gives, and why it does not reach `p`

Define the universal action-continuity set

```text
J_X={a in E: E x X ->X is jointly continuous
              at every (a,x), x in X}.                (3.1)
```

### Proposition 3.1 (the Namioka strip)

If `X` is compact metrizable and the action is separately continuous, then
`J_X` contains a dense `G_delta` subset of `E`.  Moreover, for every
`a in J_X`, Ellis multiplication is jointly continuous at `(a,b)` for
every `b in E`.

#### Proof

The compact Hausdorff space `E` is Baire, `X` is compact metric, and the
range `X` is metric.  Namioka's theorem applied to (0.3) gives a dense
`G_delta` set `J subset E` on whose product with all of `X` the action is
jointly continuous.  Hence `J subset J_X`.

Let `a_i->a in J_X` and `b_i->b`.  For fixed `x`, pointwise convergence
gives `b_ix->bx`.  Joint continuity of the action at `(a,bx)` gives

```text
(a_i b_i)x=a_i(b_ix)->a(bx)=(ab)x.                     (3.2)
```

This is convergence in the pointwise topology of `E`.  QED.

Applied to the standard complete graph hull, Proposition 3.1 says that
generic Ellis elements have the desired synchronized-square behavior.
It says nothing about a directional remainder contained in a thin boundary
ideal.  A dense `G_delta` can miss an entire closed nowhere-dense set.

There is also no translation shortcut.

### Lemma 3.2 (unit-translation invariance)

If `u` is a unit of `E`, then

```text
a in J_X             iff             ua in J_X.        (3.3)
```

#### Proof

Left multiplication by `u` and `u^(-1)` are homeomorphisms of `E`, while
the corresponding maps of `X` are homeomorphisms.  If `c_i->ua` and
`x_i->x`, then `u^(-1)c_i->a` and

```text
c_ix=u[(u^(-1)c_i)x]->u(ax)=(ua)x.                    (3.4)
```

The converse uses `u^(-1)`.  QED.

Principal group translations are units.  Therefore translating a Namioka
point to `p` helps only if `p=ua` for one actual unit; membership is then
already equivalent by (3.3).  If merely `u_i a->p`, the conclusion is
invalid because `J_X` is not closed.  Nor can one translate the product
absorber backward: multiplication by a directional remainder collapses
the proper-product stratum and has no local inverse.

For a nonmetrizable phase one may apply Namioka to each scalar kernel
`f(ax)`.  Without a countable separating family there need not be one
common generic strip.  This qualification is irrelevant for the standard
graph hull, which is metrizable, but matters for the universal WAP
compactification.

## 4. Eberlein, Rosenthal, fragmentability, and dentability stresses

### Proposition 4.1 (a metrizable Ellis-semigroup marker)

Let `G` be a countable lattice, choose `v` as in R-150, and put

```text
S={2^k wv:k>=1, w in W},
x=1_S,
K=closure{R_gx:g in G}.                                (4.1)
```

Then

```text
K={R_gx:g in G} union {R_ge_0:g in G} union {0}.       (4.2)
```

It is a compact metrizable WAP flow.  Evaluation at the transitive point
`x` is a homeomorphism `E(K)->K`; in particular `E(K)` is compact
metrizable.  For `h_k=2^kv`,

```text
R_(h_k)->P,          R_(2h_k)->P,          P^2=c_0.    (4.3)
```

#### Proof

R-150's translation-finiteness lemma gives (4.2), WAP, and (4.3).  An
Ellis map is determined by its value at `x`: it commutes with every
translation, the orbit of `x` is dense, and it is continuous.  Conversely,
the three types of values in (4.2) are attained respectively by `R_g`,
`R_gP`, and `c_0`.  Thus evaluation is a continuous bijection from compact
`E(K)` to Hausdorff `K`, hence a homeomorphism.  QED.

The principal translations are isolated points of `E(K)` and hence belong
to `J_K`.  They converge along (4.3) to `P`, but `P` is not in `J_K`.
Indeed, with `a_k=R_(h_k)` and `y_k=R_(h_k)x`,

```text
a_k->P,       y_k->Px=e_0,
a_ky_k=R_(2h_k)x->e_0 !=0=P(e_0).                     (4.4)
```

This is the requested sharp failure of translating a continuity point to
the synchronized diagonal.

Every compact metrizable space embeds homeomorphically in a norm-compact
Hilbert cube.  Hence both `K` and `E(K)` are uniform Eberlein compacta;
they are also Rosenthal compacta.  Proposition 4.1 therefore refutes any
claim based only on those topological classifications.  If “Eberlein” is
intended to impose a linear compatibility rather than a topological one,
the following canonical weak-Hilbert example isolates what is still
missing.

### Proposition 4.2 (dentability does not select the diagonal point)

Let `H` be an infinite-dimensional separable real Hilbert space, `B_H` its
weak unit ball, and `(e_n)` an orthonormal sequence.  The function

```text
beta(x,y)=<x,y>                                        (4.5)
```

is separately weakly continuous, while

```text
e_n ->0 weakly,
beta(e_n,e_n)=1 !=0=beta(0,0).                         (4.6)
```

The ball is weakly compact, metrizable, uniformly Eberlein, reflexive, and
dentable.  Points of its unit sphere are joint-continuity points of (4.5),
and they are weakly dense; the specified point `0` is bad.

#### Proof

All assertions except the last two are standard Hilbert-space facts.  If
`x_i->x` weakly in the ball and `||x||=1`, weak lower semicontinuity and
the unit-ball bound force `||x_i||->1`, hence `x_i->x` in norm.  This makes
`<x_i,y_i>-><x,y>` for every weakly convergent bounded `y_i`.  The unit
sphere is weakly dense because a vector orthogonal to any prescribed
finite family of weak tests can be added to an interior point until its
norm is one.  Equation (4.6) proves failure at zero.  QED.

Thus Eberlein fragmentability, the Radon--Nikodym property, and dentability
are existential localization principles.  To prove synchronized squaring
they must be strengthened to the named-point condition (2.4).

### Proposition 4.3 (positive affine, dentable marker)

On the Bauer simplex `Prob(K)`, let `R_g#` and `P#` be pushforwards.  They
are continuous positive affine maps and

```text
R_(h_k)# ->P#,
R_(2h_k)# ->P#,
(P#)^2=c_(delta_0).                                    (4.7)
```

The simplex is compact metrizable.  Since the compactum (4.2) is
countable, every measure is atomic and `M(K)` is isometric to `l^1(K)`.
Since `l^1` has the Radon--Nikodym property, `Prob(K)` is a norm-dentable
convex set.  Pointwise
convergence in (4.7) follows from bounded convergence against each
`f in C(K)`.  Positivity, affinity, extremality of Dirac masses, and
dentability therefore all coexist with the synchronized defect.

## 5. WOT and unitary spatializations

WOT compactness gives the same semitopological, not topological,
multiplication.  The distinction is already exact in a positive model.

### Proposition 5.1 (commuting unitary and positive WOT markers)

Let `Gamma=direct_sum_(n>=1) Z/2Z`, let `H=l^2(Gamma)`, and let
`U_n=lambda(e_n)` in the left regular representation.  Then the `U_n` are
commuting self-adjoint unitaries and

```text
U_n->0 WOT,                    U_n^2=I.                (5.1)
```

Moreover the commuting positive contractions

```text
Q_n=(I+U_n)/2                                          (5.2)
```

are orthogonal projections and satisfy

```text
Q_n->I/2 WOT,
Q_n^2=Q_n->I/2,               (WOT-lim Q_n)^2=I/4.    (5.3)
```

#### Proof

For finitely supported vectors, matrix coefficients of `lambda(e_n)` are
eventually zero; density and uniform boundedness give (5.1).  The remaining
claims follow from `U_n=U_n*` and `U_n^2=I`.  QED.

On bounded subsets of `B(H)`, multiplication is separately WOT continuous.
The unit ball is WOT compact metrizable when `H` is separable.  Thus (5.1)
and (5.3) survive the same compact-metrizable/Namioka environment.  A
Bernoulli `Gamma`-action gives a probability Koopman version: on the
centered subspace its `e_n` Koopman operators converge WOT to zero and
their squares are identity.

There is a genuine sufficient WOT hypothesis.

### Proposition 5.2 (isometric boundary upgrades WOT to SOT)

Let `rho:E->B(H)_1` be a WOT-continuous injective semigroup homomorphism,
and suppose `rho(A_h)` is unitary for every principal action.  If
`A_(h_i)->p` and `rho(p)` is an isometry, then

```text
rho(A_(h_i))->rho(p) SOT,
rho(A_(2h_i))->rho(p)^2 WOT.                           (5.4)
```

Hence every synchronized cluster equals `p^2`.  The same conclusion holds
if `rho(p)` is a coisometry, using adjoints.

#### Proof

Put `V_i=rho(A_(h_i))` and `V=rho(p)`.  For every `xi`,

```text
||V_i xi-Vxi||^2
 =2||xi||^2-2 Re <V_i xi,Vxi> ->0,                    (5.5)
```

because both `V_i` and `V` are isometries.  Thus `V_i->V` strongly.  With
`V_i*eta->V*eta` weakly,

```text
<V_i^2xi,eta>=<V_i xi,V_i*eta>-><Vxi,V*eta>
 =<V^2xi,eta>.                                         (5.6)
```

If `q` is a synchronized cluster, continuity gives
`rho(q)=rho(p)^2=rho(p^2)`; injectivity gives `q=p^2`.  The coisometric case
applies the same argument to adjoints.  QED.

The isometry assumption is substantive.  Directional graph limits usually
linearize as contractions or Markov projections, not unitaries, and (5.3)
shows that positivity does not replace it.  A faithful normal
`*`-representation of the directional ideal would be another sufficient
reducedness input, but R-250 explains why the graph joining supplies only a
differently typed conditional Markov corner.

## 6. Why none of the stress models is the cyclic graph hull

The distinctions can be summarized as follows.

| setting | synchronized operation | available regularity | missing or gained fact |
|---|---|---|---|
| universal `S^WAP` | canonical continuous `D_2` | compact semitopological | `D_2u` may differ from `u^2`; `D_2` may not descend to `E(X)` |
| actual graph hull `X_gr` | same half-row `A_(2h_i)` | compact metric WAP, positive affine, common fixed `T` | membership of the named `p` in `J_X` or tail equicontinuity is unknown |
| R-150 marker | `R_(2h_k)->P` | metric Eberlein/Rosenthal; dentable positive-affine lift | no common one-`T` graph spatialization |
| regular/WOT marker | `U_n^2=I` | commuting unitaries; positive projections | many torsion generators, and doubling is not a directional positive-gap row |
| Proposition 5.2 | operator squaring | faithful WOT model plus isometric/coisometric boundary | does force equality, but this strong spatialization is not supplied by graph compactness |

For the real graph action, one fixed probability automorphism acts on every
coordinate:

```text
A_h eta=(T^((Dh)_0) x ... x T^((Dh)_(r-1)))_*eta,
A_h^2=A_(2h).                                         (6.1)
```

This is much stronger than the abstract marker actions.  It is nevertheless
only a finite-stage identity.  Weak convergence of the singular graph
joinings is not norm convergence of their conditional operators, and the
high powers in (6.1) are not equicontinuous in the weak joining topology.
Namioka supplies generic continuity points in the surrounding Ellis
semigroup but no recurrence or largeness theorem placing the prescribed
directional cluster among them.

Accordingly, “cyclic same-`U` graph spatialization forces
`delta_2(p)=p^2`” is not an additional formal lemma currently available.
Under the R-427 least-order hypotheses it is exactly the missing statement:
if true for every directional half-row, Corollary 2.4 proves the order-`r`
mixing step; a failure would have to be an actual one-generator
multiple-mixing obstruction.  Eberlein/Rosenthal fragmentability,
dentability, affine positivity, and generic Namioka regularity do not decide
that same-`U` question.

## 7. Route ledger

The hypotheses which really suffice are now explicit:

1. joint Ellis-action continuity at `(p,px)` on a dense set of graph
   points;
2. rowwise tail equicontinuity at those same points;
3. a faithful WOT semigroup model in which the directional boundary is an
   isometry or coisometry; or
4. a faithful reduced `*`-linearization of the directional ideal.

What has actually been proved for every standard graph hull is only a dense
`G_delta` set of unrelated Namioka points.  The dilation-fixed WAP marker
shows that good principal points may converge to the bad square-zero point,
and its convexification shows that neither positivity nor dentability
closes this gap.  The cyclic graph origin remains the sole untested extra
structure among the models above.

**Final status.**  R-431 gives exact positive conditional lemmas and sharp
negative topology/geometry markers.  It does not identify the synchronized
square of an arbitrary directional graph cluster with its Ellis square, and
it makes no unrestricted multiple-mixing claim.
