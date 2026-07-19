# R-830: finite-rank section laws give ellipsoids, not a lacunary matrix autotopy

## 0. Verdict

**TWO STRICT POSITIVE SUBCASES / EXACT RANK-TWO FIREWALL / RESIDUAL OPEN.**

Work in the zero-entropy attained-decoder branch left by R-823.  Thus `T` is
an invertible mixing probability-preserving transformation, `h(T)=0`,

```text
|a_j|, |b_j|, |a_j-b_j| -> infinity,                       (0.1)
```

and, for a bounded admissible top tensor of minimal Schmidt rank `R>=2`,

```text
0!=v in (L-infinity intersect L2_0) algebraic-tensor
          (L-infinity intersect L2_0),
0!=f in L2_0,
||v(T^(a_j)x,T^(b_j)x)-f(x)||_2 ->0.                        (0.2)
```

R-823 turns (0.2) into a complete equivariant perfect-secret factor.  This
report tests whether finite rank, starting at rank two, closes the residual
lacunary branch.  It obtains the following exact conclusions.

1. In a minimal decomposition

   ```text
   v(y,z)=G(y)^* H(z),          G,H in C^R,                 (0.3)
   ```

   privacy makes the law of every scalar section `G(y)^*H(Z)` independent
   of `y`, and dually independent of `z`.  The assertion holds for the
   **complete orbit process**, not only at time zero.  All bounded mixed
   section moments are consequently constant.  At second order,

   ```text
   G(y)^* C_H G(y)=||f||_2^2,
   H(z)^* C_G H(z)=||f||_2^2,                              (0.4)
   ```

   where both covariance matrices are positive definite.  After whitening,
   both coefficient fields lie on finite-dimensional spheres.
2. Equal scalar section laws do **not** in general imply that the section
   directions lie in one orbit of the linear symmetry group of the vector
   law.  An exact centered four-point rank-two example below has two equal
   projection laws and a trivial full linear symmetry group.  Even
   two-sided balanced section laws can have a compact homogeneous static
   model: the rank-two matrix from R-823 has coefficient supports on two
   finite dihedral orbits.  Neither fact supplies a fixed dynamical action,
   reverse reader, or compact algebraic factor.
3. There is a sharp positive matrix-autotopy theorem on the **product
   carrier**.  If for one `(p,q)!=(0,0)`

   ```text
   v(T^p y,T^q z)=v(y,z)                         mu^2-a.e., (0.5)
   ```

   uniqueness of minimal tensor decompositions gives one `A in GL_R(C)`:

   ```text
   G(T^p y)=A G(y),       H(T^q z)=A^(-*)H(z).              (0.6)
   ```

   Hence a nonzero finite-dimensional centered Koopman packet is invariant
   under a nonzero power of `T`, contradicting weak mixing.  More generally,
   the Grassmann orbit of every nonzero finite-dimensional centered packet
   is not norm-precompact under a mixing transformation.  Thus any argument
   which really produces a fixed matrix action or a compact packet orbit
   wins immediately; no entropy input is needed at that point.
4. The lacunary same-row identity of R-823 lives only on the moving singular
   graph carrier `nu_k`, so (0.6) cannot be inferred from it.  This is not a
   technical omission.  Two explicit centered symmetric `4 by 4` kernels
   below both have Schmidt rank two, agree pointwise on the diagonal graph,
   but have different left and right Schmidt spaces and positive product
   distance.  Minimal-decomposition uniqueness is a product-measure
   theorem; it fails after graph restriction.

The exact remaining gate is therefore

### `G_finite-rank-moving-graph-identifiability`

Use the **complete process** section-law constraints together with literal
separated scalar-power graph origin to upgrade the lacunary moving-graph
identity to at least one of:

```text
(a) product-base closeness of the two kernels;
(b) precompactness or recurrence of a finite Schmidt packet;
(c) a fixed matrix autotopy;
(d) descent to a compact algebraic perfect-secret sector of R-487.          (0.7)
```

Each endpoint in (0.7) is rigid enough to finish the attained branch.  This
report proves that time-zero finite rank, ellipsoid support, static section
symmetries, and graph-restricted equality do not by themselves reach any of
them.  It does not exclude a fully lacunary attained decoder of Schmidt rank
at least two, prove threefold mixing, or construct a graph-origin
counterexample.

---

## 1. Minimal finite-rank sections and their exact laws

Let `lambda` be the pairwise-independent cluster obtained in R-823.  It has

```text
f(x)=v(y,z)                              lambda-a.s.,        (1.1)
```

and all three pair marginals are `mu^2`.  Choose a minimal decomposition,
using the conjugate-linear convention on the first coefficient vector,

```text
v(y,z)=sum_(r=1)^R conjugate(g_r(y)) h_r(z)
      =G(y)^*H(z).                                           (1.2)
```

Both families `(g_r)` and `(h_r)` are linearly independent.  They may be
chosen bounded and centered: take bases inside the finite coordinate spans
of the original bounded top-tensor presentation.  Put

```text
C_G=integral G(y)G(y)^* dmu(y),
C_H=integral H(z)H(z)^* dmu(z).                             (1.3)
```

Minimality makes both Hermitian matrices positive definite.

### Proposition 1.1 (complete section-law invariance)

For `mu`-almost every `y` and `z`, respectively,

```text
Law_Z((v(T^n y,T^n Z))_(n in Z))
 =Law((f(T^n X))_(n in Z)),

Law_Y((v(T^n Y,T^n z))_(n in Z))
 =Law((f(T^n X))_(n in Z)).                                (1.4)
```

In particular,

```text
Law_Z(G(y)^*H(Z))=Law(f),
Law_Y(G(Y)^*H(z))=Law(f).                                  (1.5)
```

**Proof.**  R-823 defines the orbit decoder

```text
D(y,z)=(v(T^n y,T^n z))_(n in Z)                           (1.6)
```

and proves that `(D,Y)` and `(D,Z)` have product laws under `mu^2`.
Disintegrating either product identity gives (1.4), and taking time zero
gives (1.5).  `QED`

Because the tensor is bounded, (1.4) can equivalently be tested by every
finite mixed moment.  For finite time lists `(n_i)` and nonnegative powers
`(r_i,s_i)`,

```text
integral product_i [v(T^(n_i)y,T^(n_i)z)^(r_i)
                    conjugate(v(T^(n_i)y,T^(n_i)z))^(s_i)] dmu(z)           (1.7)
```

is independent of `y`; the dual assertion holds after integrating in `y`.
At time zero, the second moment in (1.5) gives exactly

```text
G(y)^*C_HG(y)=||f||_2^2,          mu-a.e. y,
H(z)^*C_GH(z)=||f||_2^2,          mu-a.e. z.               (1.8)
```

Thus `C_H^(1/2)G(y)` and `C_G^(1/2)H(z)` lie on spheres of radius
`||f||_2`.  This is genuine finite-rank rigidity.  It is weaker than a
phase law: for `R>=2`, a sphere has directions, and (1.8) provides neither
a multiplication law nor a transformation relating two different
sections.

There is also an important dynamical typing distinction.  The map `G:X->C^R`
has compact essential range after whitening, but it need not satisfy

```text
G(Tx)=A G(x)                                               (1.9)
```

for a fixed matrix, or even descend to a one-step map of `G(x)`.  Its full
orbit name `(G(T^n x))_n` is a factor on a compact alphabet, but it may be
an infinite-dimensional mixing zero-entropy process.  Finite dimension at
each time is not finite-dimensional Koopman closure across time.

---

## 2. Section equality is not automatically a symmetry orbit

For a `C^R`-valued random vector `H`, define its linear symmetry group

```text
Gamma_H={A in GL_R(C): AH has the same law as H}.           (2.1)
```

If `A in Gamma_H`, then directions in the corresponding adjoint orbit have
equal scalar section laws.  The converse would be the step needed to turn
(1.5) into a homogeneous-space model, but it is false even in real rank
two.

### Proposition 2.1 (projection collision with trivial symmetry)

Let `H` be uniform on the four centered points

```text
p_0=(-11,-7),  p_1=(-7,1),  p_2=(1,17),  p_3=(17,-11).     (2.2)
```

Then

```text
Law(e_1^T H)=Law(e_2^T H),                                 (2.3)
```

but `Gamma_H={I}`.  Its covariance is nondegenerate:

```text
C_H=[115 -25; -25 115].                                   (2.4)
```

**Proof.**  Both coordinate multisets in (2.2) are
`{-11,-7,1,17}`, proving (2.3), and direct averaging gives (2.4).
Any linear symmetry permutes the four support points.  The absolute
determinants incident to the four points are, respectively,

```text
{60,180,240}, {60,60,120}, {120,180,300}, {60,240,300}.    (2.5)
```

A permutation of the support forces the multiset of all six determinants
to be multiplied by `|det A|`; taking the product shows `|det A|=1`.
The four distinct incident multisets in (2.5) are therefore preserved and
fix every point.  Two of the points are independent, so `A=I`.  `QED`

This example is only a one-sided section-law stress.  It is enough to rule
out the inference

```text
equal scalar projection laws => one orbit under Gamma_H.                  (2.6)
```

Even imposing both section directions does not by itself create dynamics.
The balanced rank-two kernel from R-823 is

```text
B=
 [ 1  1 -1 -1
  -1  1  1 -1
  -1 -1  1  1
   1 -1 -1  1 ].                                          (2.7)
```

It has the exact factorization `B(i,j)=G_i^T H_j` with

```text
G_0=(1,0), G_1=(0,1), G_2=(-1,0), G_3=(0,-1),
H_0=(1,-1), H_1=(1,1), H_2=(-1,1), H_3=(-1,-1).           (2.8)
```

Every row and column of `B` has the uniform sign law.  The two coefficient
supports are finite homogeneous orbits of a dihedral subgroup of `O(2)`.
Thus even the favorable static picture "rank two plus compact homogeneous
section sets" is compatible with a one-way hard secret and no reverse
reader.  The iid time lift in R-823 realizes complete process privacy, but
has positive entropy and is not a scalar-power graph cluster.

At zero entropy, (2.8) still would not make a finite group rotation factor.
A finite-valued time-zero observable can generate a nontrivial mixing
zero-entropy subshift.  To invoke compact-group entropy rigidity one must
first prove that the shift descends to a fixed translation or algebraic
automorphism on the homogeneous object.  Neither (1.5) nor (1.8) gives that
descent.

---

## 3. What a genuine matrix autotopy would prove

### Lemma 3.1 (uniqueness of a minimal bilinear presentation)

Suppose two rank-`R` presentations are minimal and agree in `L2(mu^2)`:

```text
G_1(y)^*H_1(z)=G_2(y)^*H_2(z).                            (3.1)
```

Then there is a unique `A in GL_R(C)` such that

```text
G_2=A G_1,                 H_2=A^(-*)H_1.                 (3.2)
```

**Proof.**  With the convention (1.2), the left slice span of the kernel is
the span of the components of `conjugate(G_i)`, while the right slice span
is the span of the components of `H_i`.  Minimality makes both dimensions
`R`; equality of the kernels makes the corresponding slice spans equal.
Hence there is a unique `B in GL_R(C)` such that

```text
conjugate(G_2)=B conjugate(G_1).                           (3.2a)
```

Set `A=conjugate(B)`, so `G_2=A G_1`.  Substitution in (3.1) gives

```text
G_1^* A^* H_2=G_1^*H_1.                                  (3.2b)
```

Linear independence of the components of `conjugate(G_1)` now forces
`A^*H_2=H_1`, hence `H_2=A^(-*)H_1`.  Uniqueness of `B`, and therefore of
`A`, follows because the left components form a basis of their slice span.
`QED`

### Theorem 3.2 (product-base autotopies are impossible)

Under the standing mixing hypothesis, if (0.5) holds for fixed integers
`p,q`, not both zero, then `v=0`.

**Proof.**  Apply Lemma 3.1 to

```text
G_2=G o T^p,                 H_2=H o T^q.                 (3.3)
```

This gives (0.6).  If `p!=0`, the nonzero centered finite-dimensional space

```text
E_G=span{g_1,...,g_R}                                      (3.4)
```

is invariant under `U^p`, impossible for the weakly mixing power `T^p`.
If `p=0`, then `q!=0` and the identical argument applies to `E_H`.  `QED`

This reproves the fixed-difference endpoint of R-823 in coordinates and
shows precisely why a matrix autotopy would finish the finite-rank branch.
There is a useful compactness strengthening.

### Proposition 3.3 (finite Koopman packets escape in the Grassmannian)

Let `E` be a nonzero `R`-dimensional subspace of `L2_0(mu)`.  If `T` is
mixing and `P_E` denotes orthogonal projection, then

```text
Tr(P_E P_(U^nE)) ->0,                                    (3.5)
||P_E-P_(U^nE)||_HS^2 ->2R.                              (3.6)
```

Consequently `{U^nE:n in Z}` is not norm-precompact in the Grassmannian.

**Proof.**  For an orthonormal basis `(e_r)` of `E`,

```text
Tr(P_EP_(U^nE))=sum_(r,s)|<e_r,U^n e_s>|^2 ->0            (3.7)
```

by mixing, proving (3.5)--(3.6).  If the orbit were totally bounded,
arbitrarily distant integers `m,n` would put `U^mE,U^nE` in one sufficiently
small ball.  Unitary translation would then put `E,U^(n-m)E` close,
contradicting (3.6).  `QED`

Therefore a successful compact-homogeneous argument must compactify the
**Koopman packet orbit**, or descend the dynamics to a fixed algebraic
action.  Compactness of the pointwise coefficient range in (1.8) is a
different statement.  Put `tilde G=C_H^(1/2)G`.  One can even choose a
measurable point-dependent unitary `A(x)` with

```text
tilde G(Tx)=A(x) tilde G(x),                               (3.8)
```

but this is only a cocycle.  It neither preserves `E_G` nor supplies the
fixed `A` in (0.6).

---

## 4. The moving graph does not identify Schmidt spaces

For two attained rows `j,k`, R-823 sets

```text
nu_k=(T^(a_k),T^(b_k))_*mu,
p=a_j-a_k,                    q=b_j-b_k                    (4.1)
```

and proves

```text
||v o(T^p times T^q)-v||_(L2(nu_k))
 <=||e_j||_2+||e_k||_2.                                   (4.2)
```

For fully lacunary row pairs, the left side tends to zero while its
`L2(mu^2)` norm tends to `sqrt(2)||v||_2`.  Lemma 3.1 cannot be applied in
`L2(nu_k)`: the carrier is the deterministic graph

```text
z=T^(b_k-a_k)y,                                            (4.3)
```

not the product carrier.

The following finite calculation isolates the exact algebraic failure.
On the uniform four-point space, consider

```text
M=
 [ 1  1  1 -3
   1  0  0 -1
   1  0  0 -1
  -3 -1 -1  5 ],

N=
 [ 1  2  0 -3
   2  0  0 -2
   0  0  0  0
  -3 -2  0  5 ].                                         (4.4)
```

Both matrices are symmetric, every row and column sum is zero, and

```text
rank(M)=rank(N)=2,
diag(M)=diag(N)=(1,0,0,5).                                (4.5)
```

Thus they are centered top kernels of minimal Schmidt rank two and agree
pointwise on the diagonal graph.  Nevertheless

```text
rank([M N])=3,                                             (4.6)
```

so their left Schmidt spaces differ; symmetry gives the same conclusion
for their right spaces.  Moreover

```text
||M-N||_(L2(mu^2))^2=(1/16)sum_(r,s)|M_rs-N_rs|^2=1/2,    (4.7)
```

while their graph-restriction distance is exactly zero.

Any invertible graph `z=pi(y)` reduces to the diagonal after relabelling
the second coordinate.  Hence (4.4) is an exact firewall against deriving
a shared Schmidt space or a matrix autotopy from graph equality alone.
It is not a mixing zero-entropy example and is **not a graph-origin counterexample**;
it tests the injectivity of the proposed proof step.  In particular, `M,N`
are not claimed to be two Koopman translates of one fixed kernel or to
satisfy complete process privacy; they test only noninjectivity of singular
graph restriction.

The full process constraints (1.4) are stronger than this one-time matrix
stress.  Exploiting them to defeat (4.4) along a **moving** family of graphs
would be new content.  Ordinary weak convergence `nu_k->mu^2` cannot do so,
because the compared kernels move with the same index as the carrier.

---

## 5. Why the compact/entropy route stops before entropy

The rank-one proof in R-823 reaches a compact path group because a scalar
section is multiplication by a phase.  Equality of translated laws then
produces a common Haar-coset stabilizer.  At rank at least two, three
separate gaps appear before that theorem can be invoked.

1. A scalar projection forgets vector information.  Proposition 2.1 shows
   that equal projected laws need not be generated by any symmetry of the
   vector law.
2. Even when all section directions form compact homogeneous orbits, as in
   (2.7)--(2.8), this is a time-zero statement.  The time shift can move
   through those directions according to a general zero-entropy process,
   rather than one fixed group translation or automorphism.
3. The lacunary row comparison is an equality after restriction to a
   singular moving graph.  The matrices (4.4) show that such a restriction
   need not remember the coefficient packets on which a group action would
   have to live.

If an additional argument produced a fixed matrix action, Theorem 3.2
would already contradict weak mixing.  If it produced a compact algebraic
path factor, the mixing zero-entropy theorem frozen in R-487 would exclude
it.  The present hypotheses have not been shown to produce either object;
there is no entropy contradiction merely from the compact ellipsoids in
(1.8).

---

## 6. Exact residual and scope ledger

### Proved here

1. A finite-rank attained decoder has complete process section-law
   invariance, hence all finite mixed section moments are constant.
2. Minimal rank gives positive-definite covariance ellipsoids (1.8).
3. Equal scalar section laws need not be orbits of the full linear symmetry
   group, even in centered real rank two.
4. Static two-sided rank-two privacy can coexist with finite compact
   homogeneous coefficient supports and no reverse reader.
5. A product-base kernel autotopy forces one fixed change-of-basis matrix
   and is impossible under weak mixing.
6. Every nonzero finite centered Koopman packet has a nonprecompact
   Grassmann orbit under mixing.
7. Graph restriction is noninjective among centered rank-two kernels and
   need not preserve either Schmidt space.

### Not proved here

1. Exclusion of an attained Schmidt-rank-`R` decoder for `R>=2` on a fully
   lacunary zero-entropy graph row.
2. `G_finite-rank-moving-graph-identifiability`, moving-base release,
   product-base closeness, packet recurrence, a fixed matrix autotopy, or
   compact algebraic descent from the standing assumptions.
3. A reverse reader, Latin division, finite symbolic width, or same-process
   PIJ structure.
4. Productness of the threefold cluster, threefold/multiple mixing, or a
   separated scalar-power graph counterexample.

Thus R-830 narrows the finite-rank attack to one precise issue: the missing
step is not finite-dimensional linear algebra after product equality; that
part is rigid.  It is the origin-sensitive recovery of product or packet
information from a sequence of equalities living on moving singular graph
carriers.
