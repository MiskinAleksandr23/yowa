# R-359 — Sharp fiberwise cancellation: the relative-compact part collapses while the relative Pinsker part is full

## 0. Scope and outcome

Let

```text
(X,mu,R),       (Y,nu,S),       (Z,zeta,U)              (0.1)
```

be invertible mixing standard probability systems.  Let

```text
x |-> phi_x in Iso((Y,nu),(Z,zeta))                     (0.2)
```

be a Borel field with a fixed jointly measurable representative

```text
F(x,y)=phi_x(y),                                        (0.3)
```

and assume

```text
phi_(Rx) S=U phi_x                                      (0.4)
```

almost everywhere.  Suppose that, for almost every fixed `y`,

```text
x |->F(x,y)                                             (0.5)
```

is a mod-zero measure-space isomorphism from `(X,mu)` to `(Z,zeta)`,
and that every row `phi_x` is a mod-zero isomorphism from `Y` to `Z`.
Equivalently, after the usual strictification, the law

```text
mu(dx)nu(dy)delta_(F(x,y))(dz)                          (0.6)
```

is pairwise product and every pair determines the third.  The separately
stated barycenter condition

```text
integral graph(phi_x)dmu(x)=nu times zeta               (0.7)
```

is the `(y,z)` marginal of this assertion.

The question is whether relative Furstenberg--Zimmer or Pinsker theory
forces the section family into a compact Haar torsor, a fixed conjugacy
coset, or positive entropy.  The exact answer supplied by those theories is
in the opposite direction.

1. The two Latin shears are dynamical product isomorphisms over a fixed
   coordinate.  Relative to any one coordinate, the other coordinate is a
   mixing fiber.  Hence the maximal relatively compact intermediate factor
   is exactly the base coordinate.
2. There is a short quantified cancellation proof.  For a finite-rank
   invariant `L-infinity(base)` module, the unitary module cocycle cancels
   in its projection kernel.  Mixing makes that kernel constant, and the
   constant projection kernel has rank one and consists only of base
   functions.  Thus every nonconstant sharp output observable lies outside
   every relative finite-rank module.
3. If `h(R)=h(S)=h(U)=0`, the relative Pinsker algebra in the same product
   extension is the **whole** extension.  The sharp output is therefore
   simultaneously relative-Pinsker measurable and purely relatively weak
   mixing.  Standard FZ/Pinsker structure gives no compact-versus-positive-
   entropy dichotomy here.
4. Two genuine compact endpoints can nevertheless be closed:
   * if almost every section is an actual conjugacy from `S` to `U`, the
     section action is pointwise fixed, so sharpness forces the whole
     parameter system to be trivial;
   * if the section law is Haar measure on a coset `qH` of a compact
     subgroup `H<Aut(Y,nu)`, covariance makes the parameter system an
     affine compact-group automorphism.  Mixing and zero entropy then
     contradict the Rokhlin--Yuzvinskii compact-group entropy theorem.

The compact-Haar conclusion is an additional hypothesis, not an output of
FZ compactness.  A Bernoulli XOR model satisfies every sharp identity and
has a compact Haar section law, while its relative FZ compact part is still
only the base; its entropy is positive.  A `3`-adic affine model has entropy
zero and the same sharp compact geometry, but is not mixing.  No mixing
zero-entropy abstract stress satisfying all hypotheses is produced: such a
stress is precisely the unfilled sharp atomless endpoint of R-327.

Neither stress has separated off-diagonal graph origin.  None of the
relative-structure arguments below creates that tag.

---

## 1. Strict sharp maps and the three product presentations

All identities are interpreted in completed probability algebras.  Point
evaluation of an abstract mod-zero isomorphism is never used: evaluation
always means the fixed representative (0.3).  The row divisions and the
column inverse supplied by (0.5) can be chosen jointly measurable after
discarding product-null sets.

Define

```text
L_X:X times Y -> X times Z,       L_X(x,y)=(x,F(x,y)), (1.1)
L_Y:X times Y -> Y times Z,       L_Y(x,y)=(y,F(x,y)). (1.2)
```

### Proposition 1.1 (two relative product conjugacies)

The maps in (1.1)--(1.2) are mod-zero probability isomorphisms and

```text
L_X (R times S)=(R times U)L_X,                         (1.3)
L_Y (R times S)=(S times U)L_Y.                         (1.4)
```

The first is an isomorphism over the `X` coordinate and the second is an
isomorphism over the `Y` coordinate.  The divisions give the analogous
presentations over `Z`.

#### Proof

For almost every `x`, the row `phi_x` and its inverse preserve the fiber
measures, so (1.1) is an isomorphism from `mu times nu` to
`mu times zeta`.  For almost every `y`, (0.5) and its inverse preserve the
fiber measures, so (1.2) is an isomorphism from `mu times nu` to
`nu times zeta`.  Equation (0.4), evaluated at `y`, is

```text
F(Rx,Sy)=U F(x,y),                                      (1.5)
```

which proves both intertwining identities.  Measurable divisions give the
third orientation.  QED.

Let

```text
Phi:X->Iso(Y,Z),       Phi(x)=phi_x,       rho=Phi_*mu. (1.6)
```

Exactly as in R-327, (0.5) implies that `Phi` is a mod-zero isomorphism
from `X` onto its law.  The rigorous argument does **not** evaluate two
abstract section classes at one prescribed point.  Measurable currying
makes `F(x,y)` measurable with respect to
`sigma(Phi(x)) join sigma(y)`.  The jointly measurable column inverse then
makes `x` measurable with respect to that same algebra.  Since
`sigma(Phi(x)) subset sigma(x)` and `x` is independent of `y`, the product-
algebra identity

```text
sigma(x) intersect (sigma(Phi(x)) join sigma(y))
   =sigma(Phi(x))                                       (1.6a)
```

removes the auxiliary `y`.  Hence `sigma(Phi)=sigma(x)` modulo null sets,
and a generating factor map between standard spaces is a mod-zero
isomorphism.  Thus

```text
(X,mu,R) congruent (Iso(Y,Z),rho,C),
C(phi)=U phi S^(-1).                                   (1.7)
```

This fact will be used only in the compact-coset endpoint.  The relative
module theorem below works directly on `X times Y`.

---

## 2. The finite-module kernel cancellation theorem

We first state a product-extension lemma independently of the Latin map.

Let `(A,alpha,P)` be mixing and `(B,beta,Q)` be ergodic.  On
`A times B`, let

```text
pi_B:(A times B,P times Q)->(B,Q)                       (2.1)
```

be the second-coordinate factor.  An invariant rank-`d`
`L-infinity(B)` module has a conditional orthonormal basis

```text
f_1,...,f_d in L2(A times B)                            (2.2)
```

and a measurable unitary cocycle `M:B->U(d)` such that, in column notation,

```text
f(Pa,Qb)=M(b)f(a,b).                                    (2.3)
```

If rank is initially allowed to vary, ergodicity of `Q` makes it constant
on each nonzero invariant component.

### Theorem 2.1 (unitary-cocycle kernel cancellation)

Every finite-rank invariant `L-infinity(B)` module in the product extension
(2.1) is contained in the base algebra `L2(B)`.  More precisely, every
nonzero constant-rank module has rank one and equals the module generated
by a base-measurable unit-modulus function.

#### Proof

Form the conditional projection kernel

```text
K(a,a',b)=sum_(j=1)^d f_j(a,b) conjugate(f_j(a',b)).   (2.4)
```

Conditional orthonormality gives

```text
integral_(A times A)|K(a,a',b)|^2 dalpha(a)dalpha(a')=d (2.5)
```

for almost every `b`, so `K` is an honest `L2` function.  Substitution of
(2.3) in (2.4) cancels the unitary matrix:

```text
K(Pa,Pa',Qb)=K(a,a',b).                                 (2.6)
```

Because `P` is mixing, `P times P` is mixing; its product with the ergodic
`Q` is ergodic.  Hence (2.6) makes `K` a scalar constant `c` almost
everywhere.

For almost every `b`, the integral operator with kernel `K(.,.,b)` is the
orthogonal projection onto the span of the conditional basis (2.2).  A
constant kernel acts by

```text
g |-> c integral_A g dalpha.                            (2.7)
```

Self-adjoint idempotence makes `c=0` or `c=1`.  The module is nonzero, so
`c=1`.  Equation (2.5) now gives `d=1`.  Finally

```text
f_1(a,b)conjugate(f_1(a',b))=1                         (2.8)
```

for almost every `(a,a',b)`, so `f_1(a,b)=u(b)` for a
base-measurable unit-modulus `u`.  Its `L-infinity(B)` module is exactly
the base module.  QED.

### Corollary 2.2 (the maximal relative compact factor is the base)

The maximal Furstenberg--Zimmer relatively compact intermediate factor of
(2.1) is `B` itself.  Equivalently, the product extension is relatively
weak mixing.

#### Proof

The relatively compact algebra is generated by its finite-rank invariant
modules.  Theorem 2.1 puts all of them in the base.  This is also the
standard product proof that a weakly mixing fiber gives a relatively weakly
mixing product extension.  QED.

The proof is quantified in the relevant sense: it identifies the exact
rank, the exact projection kernel, and the precise base sigma-algebra.  It
does not use section convolution, independent stationarity, or topology on
`Iso`.

---

## 3. Applying cancellation to the sharp output

Apply Theorem 2.1 to

```text
(X times Y,R times S)->(Y,S).                           (3.1)
```

The base sigma-algebra is exactly

```text
B_Y=1_X tensor B(Y).                                    (3.2)
```

By Proposition 1.1, the same statement on the target presentation is

```text
(Y times Z,S times U)->(Y,S),                           (3.3)
```

whose base is `B(Y) tensor 1_Z`.  Thus the shear transports the base to
the base and the relatively weak-mixing complement to the relatively
weak-mixing complement.

### Corollary 3.1 (no sharp output observable lies in a compact module)

Let `h in L2_0(Z,zeta)` be nonzero.  Then

```text
G_h(x,y)=h(F(x,y))                                      (3.4)
```

does not belong to any finite-rank invariant `L-infinity(Y)` module in
`L2(X times Y)`.  In particular it is not measurable with respect to the
maximal relatively compact factor over `Y`.

#### Proof

If it belonged to such a module, Theorem 2.1 would make it
`B_Y`-measurable.  But for almost every `y`, (0.5) is measure preserving,
so

```text
E(G_h|B_Y)(y)=integral_Z h dzeta=0,
E(|G_h|^2|B_Y)(y)=||h||_2^2>0.                         (3.5)
```

A `B_Y`-measurable function equals its first conditional expectation,
contradicting (3.5).  QED.

The row and division presentations give the same assertion over `X` and
over `Z`.  Hence the nontrivial information of every role is in the
relatively weak-mixing part in every directed pair presentation.

This is the precise reason that a proposed FZ cancellation cannot put the
section field into a compact layer.  Relative compactness here refers to
finite-rank modules over a coordinate base.  It is not the assertion that
the support of `rho` is compact in the weak topology of `Iso`, and it is
not compactness of a separately constructed displacement group.

---

## 4. The relative Pinsker algebra is the other extreme

Now assume

```text
h(R)=h(S)=h(U)=0.                                       (4.1)
```

For the product extension (3.1), entropy addition gives

```text
h(R times S | B_Y)=h(R)=0.                              (4.2)
```

Therefore the largest intermediate algebra of zero relative entropy is
the complete algebra:

```text
Pi(R times S | B_Y)=B(X) tensor B(Y).                   (4.3)
```

The same holds in every other product presentation.  Combining (3.5) and
(4.3) yields the exact ledger

```text
nonconstant sharp output
  belongs to the full relative Pinsker algebra,
  belongs to no nontrivial relative compact module.     (4.4)
```

There is no conflict between (4.3) and relative weak mixing.  For example,
the product of any two mixing zero-entropy transformations is a
zero-relative-entropy relatively weakly mixing extension over either
coordinate.  The sharp shear is an isomorphism between two such product
extensions; it adds a deterministic complementary coordinate but does not
alter their FZ or Pinsker class.

Consequently standard relative structure does not yield any of the
following:

```text
precompactness of the section support,
uniform tightness of displacement convolution powers,
independent section stationarity,
a compact group acting on a role space,
positive entropy.                                      (4.5)
```

This conclusion does not restate R-337's missing convolution identity.
It identifies why the FZ and relative-Pinsker functors cannot manufacture
such an identity: the first functor deletes all sharp output information,
whereas the second retains the entire product extension.

---

## 5. The actual-conjugacy sector collapses

Let

```text
J(S,U)={phi in Iso(Y,Z):phi S=U phi}.                   (5.1)
```

If nonempty, this is a coset of the centralizer of `S`.  Every point of
this coset is fixed by the left-right action `C`:

```text
C(phi)=U phi S^(-1)=phi.                                (5.2)
```

### Proposition 5.1 (constant-conjugacy cancellation)

If `rho(J(S,U))=1`, then `Phi(Rx)=Phi(x)` almost everywhere.  If evaluation
is sharp and `R` is ergodic, then `X` and `Z` are trivial probability
spaces.  In particular, a nontrivial sharp family cannot be a random coset
of genuine conjugacies from `S` to `U`.

#### Proof

Equations (0.4) and (5.2) give `Phi o R=Phi`.  Ergodicity makes `Phi`
constant.  By the mod-zero isomorphism (1.7), `X` is a point.  For a good
`y`, evaluation (0.5) then identifies `Z` with a point as well.  QED.

Thus the individual sections in a nontrivial example must be moving
intertwiners: only the field as a whole is covariant.  Treating each
`phi_x` as a conjugacy is a genuine strengthening and immediately destroys
sharpness.

---

## 6. A compact Haar torsor would force positive entropy

This section closes the compact-Haar sector without assuming the
independent convolution stationarity of R-337.

Choose one `q in Iso(Y,Z)` and let `H<Aut(Y,nu)` be a compact metrizable
subgroup in the weak topology.  Assume

```text
rho=(h |->q h)_*m_H,                                    (6.1)
```

where `m_H` is normalized Haar measure.  Thus the essential section support
is the full right coset `qH`.

### Theorem 6.1 (compact-Haar sharp cancellation)

Under (6.1), the parameter system `(X,mu,R)` is isomorphic to an affine
automorphism

```text
theta(h)=k alpha(h)                                     (6.2)
```

of `(H,m_H)`, where `k in H` and `alpha in Aut(H)` is continuous.  If `R`
is mixing, has entropy zero, and `X` is nontrivial, this is impossible.

#### Proof

The map `C(phi)=U phi S^(-1)` is a homeomorphism of the isomorphism torsor.
Invariance of `rho` makes it a homeomorphism of the support `qH`.  Put

```text
A=q^(-1)Uq in Aut(Y,nu).                                (6.3)
```

Define `theta` by

```text
C(qh)=q theta(h).
```

Then

```text
theta(h)=A h S^(-1).                                    (6.4)
```

At the identity,

```text
k=theta(e)=A S^(-1) in H,                               (6.5)
```

so `A=kS`.  Substitution gives

```text
theta(h)=k(S h S^(-1)).                                 (6.6)
```

Since `theta` maps `H` onto `H`, conjugation by `S` normalizes `H`.  Hence

```text
alpha(h)=S h S^(-1)                                    (6.7)
```

is a continuous compact-group automorphism and (6.2) holds.  Sharpness
makes `Phi:X->qH` a mod-zero isomorphism by (1.7), so covariance identifies
`R` with `theta`.

It remains to use both mixing and zero entropy.  On `H times H`, the
difference map

```text
D(h_1,h_2)=h_1^(-1)h_2                                 (6.8)
```

pushes `m_H times m_H` to `m_H` and obeys

```text
D(theta h_1,theta h_2)=alpha(D(h_1,h_2)).              (6.9)
```

Thus `(H,m_H,alpha)` is a factor of `(theta times theta)`.  Mixing of
`theta` makes `alpha` ergodic (indeed mixing), while

```text
h(alpha)<=h(theta times theta)=2h(theta)=0.             (6.10)
```

The Rokhlin--Yuzvinskii compact-group theorem states that an ergodic
automorphism of a nontrivial compact metrizable group has positive
Kolmogorov--Sinai entropy (the classical abelian theorem is Rokhlin's;
Yuzvinskii gives the compact-group extension).  Hence `H` is trivial.
Equation (6.1) then makes `rho` a point mass, and (1.7) makes `X` trivial,
contrary to hypothesis.  QED.

Theorem 6.1 is conditional on the full Haar-coset statement (6.1).  FZ
compactness does not supply (6.1); Sections 2--3 show that its compact
factor over every role coordinate is instead trivial.  Topological
precompactness of a sharply transitive Latin family also does not supply a
group law: finite nonassociative Latin tables are the elementary warning.

---

## 7. Exact stresses for the two closed boundaries

### 7.1 Mixing and sharp compact Haar geometry, with positive entropy

Let

```text
K=(Z/2Z)^Z,             A=the bilateral shift,          (7.1)
```

with Haar product measure.  Put `X=Y=Z=K`,
`R=S=U=A`, and

```text
phi_x(y)=x+y.                                           (7.2)
```

Then

```text
phi_(Ax) A=A phi_x,                                     (7.3)
```

every row and every evaluation in the other variable is a Haar-preserving
isomorphism, and `(y,x+y)` is product Haar.  The section law is Haar on the
compact translation subgroup of `Aut(K)`.  The parameter action is the
Bernoulli shift and

```text
h(R)=h(S)=h(U)=log 2.                                   (7.4)
```

Despite the compact Haar section geometry, Theorem 2.1 says that the FZ
compact part of `(X times Y,R times S)->(Y,S)` is only `Y`.  This is an
exact stress against identifying compact section support with a relatively
compact product extension.

### 7.2 Zero entropy and sharp compact geometry, without mixing

Let `K=Z_3` be the compact group of `3`-adic integers with Haar measure and
let

```text
T x=x+1.                                                (7.5)
```

Set `R=S=U=T` and

```text
F(x,y)=2x-y.                                            (7.6)
```

Multiplication by `2` and negation are automorphisms of `Z_3`, so every
row and column is a Haar-preserving isomorphism.  Moreover

```text
F(x+1,y+1)=F(x,y)+1,                                    (7.7)
```

and the graph law is pairwise product and sharp.  The section maps form a
compact coset of the translation group (translations followed by
inversion).  The system has entropy zero and is ergodic with discrete
spectrum, but it is not mixing.

The two stresses give the sharp ledger

| sharp evaluation | compact Haar/coset | mixing | zero entropy |
|---|---|---|---|
| yes | yes | yes | no (binary Bernoulli XOR) |
| yes | yes | no | yes (`3`-adic affine model) |

Theorem 6.1 excludes the remaining compact-Haar corner with both final
entries `yes`.  It does not exclude a noncompact or non-group sharply
transitive family.

---

## 8. Off-diagonal graph-origin audit

The Bernoulli XOR joining in Section 7.1 is invariant, but it is not a
separated off-diagonal cluster of the Bernoulli shift.  That shift is
mixing of all orders, so every pairwise-separated three-time graph law
converges to product Haar, not to

```text
Law(X,Y,X+Y).                                           (8.1)
```

The `3`-adic model is not mixing.  Arithmetic-progression orbit triples do
satisfy affine point identities, but their two-coordinate laws are graph
joinings of rotations rather than product laws; ordinary convergence does
not produce the independent-input graph (0.6).

More generally, Proposition 1.1 and Theorem 2.1 depend only on the limiting
invariant sharp law.  Passing to the relative self-product, projection
kernel, compact factor, or relative Pinsker algebra records no finite-stage
integers.  Therefore none of these operations proves that a derived
joining is another unweighted separated graph limit.

If one already has a homogeneous operation on one system and its very same
graph law has ordinary off-diagonal origin, R-336 supplies additional
coordinatewise identities and closes that special sector.  In the typed
three-system formulation here, identifying the role spaces or their
factor maps is an extra step.  No stress in Section 7 supplies it.

Constructing a mixing zero-entropy abstract example satisfying (0.1)--
(0.7) would settle the unfilled sharp family row of R-327, but would still
not by itself construct an off-diagonal counterexample.  No such example
is asserted here.

---

## 9. Registry ledger

### Proposed mechanism

Use the fiberwise product conjugacies (1.1)--(1.2), then apply relative
Furstenberg--Zimmer and Pinsker structure to cancel the common coordinate
and classify the section family.

### Strongest rigorously proved statements

- Theorem 2.1 gives an explicit projection-kernel proof that every
  finite-rank relative module collapses to the exact base sigma-algebra.
- Corollary 3.1 places every nonconstant sharp output outside the entire
  relatively compact factor, in all role orientations.
- Equation (4.3) shows that at zero entropy the relative Pinsker algebra is
  the complete product algebra.
- Proposition 5.1 excludes a section law supported on actual conjugacies.
- Theorem 6.1 excludes a compact Haar section coset under simultaneous
  mixing and zero entropy.

### Exact boundary

The sharp section information is a zero-relative-entropy, relatively
weakly mixing complement.  Standard relative theory neither makes its
weak-`Iso` support precompact nor closes the section set under independent
composition.  A noncompact/non-group sharply transitive mixing
zero-entropy family is not excluded.

### Strength classification

The finite-module collapse is strictly weaker than the multiple-mixing
conjecture and follows from product mixing alone.  The compact-Haar theorem
fully closes that additional sector.  Promoting an arbitrary sharp family
to a Haar coset would be a new theorem at the unresolved hard endpoint and
is not attributed to FZ or Pinsker theory.

### Concrete tests

The binary Bernoulli XOR compact Haar family; the `3`-adic zero-entropy
affine family; arbitrary products of mixing zero-entropy systems as
relative-Pinsker/relative-RWM tests; and the finite nonassociative Latin
warning against inferring a group from precompact sharp support.

### Quantifier and null-set audit

1. All maps use the fixed jointly measurable representative `F`; no
   evaluation of an abstract mod-zero class at a prescribed point occurs.
2. Sharp evaluation is invoked only after choosing a common conull set by
   disintegration over a countable generating algebra.
3. The base in Theorem 2.1 is exactly the completed second-coordinate
   algebra, not an unspecified factor.
4. The projection kernel is in `L2` by the exact conditional orthonormality
   identity (2.5); ergodicity is applied to one fixed scalar function.
5. Rank one is deduced from the constant **orthogonal-projection** kernel,
   not from a pointwise diagonal value.
6. The compact-Haar theorem assumes a genuine compact subgroup and Haar
   coset.  Neither weak support compactness nor tightness of one law is
   substituted for that assumption.
7. The graph-origin discussion keeps ordinary convergence and full
   pairwise separation distinct from invariance of the limiting law.

**Status:** completed/registered relative-module cancellation and compact-
Haar endpoint audit.  The compact and actual-conjugacy sectors are closed;
the general relatively weak-mixing sharp family is not classified by
Furstenberg--Zimmer or Pinsker theory.
