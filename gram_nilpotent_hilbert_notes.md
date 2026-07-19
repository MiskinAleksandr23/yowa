# R-073: Gram symmetrization and the nilpotent/Hilbert mismatch

## 1. Proposed mechanism

At a least failed order, write `c` for the product joining and let a
directional cluster map have remainder `N=P-c`.  The proved iterated-limit
identity is

```text
N^2=0                                                     (1.1)
```

on the affine span on which the two directional limits are defined.  If
`N` were a weak-operator limit of a sequence in one abelian unitary
representation, (1.1) would force `N=0`.  R-070's two-copy symmetrization
suggests replacing the possibly signed bad direction by a positive Gram
object and trying to obtain precisely such a representation.

The purpose of this note is to keep the types in this argument explicit.

## 2. The semisimplicity lemma

**Lemma 2.1.**  Let `pi:G->U(H)` be a unitary representation of an abelian
group and suppose `pi(g_j)->A` in the weak operator topology.  Then `A`
belongs to the abelian von Neumann algebra `pi(G)''`; in particular `A` is
normal.  If `A^2=0`, then `A=0`.

**Proof.**  The weak-operator closure of the unital star algebra generated
by `pi(G)` is `pi(G)''`.  It is abelian because the generators and their
adjoints commute.  Hence `A` is normal.  The spectral theorem gives
`||A xi||^2=<A* A xi,xi>` and the spectrum of `A` is contained in `{0}`
when `A^2=0`; a normal quasinilpotent operator is zero.  Equivalently,
represent the algebra as multiplication by `L^infinity` functions and use
`a^2=0` almost everywhere.  QED.

Thus the route would be complete if both the bad directional limit and its
iterated composition survived in a single type-correct Hilbert lift.

## 3. A finite positive square-zero remainder

The Gram operation does not preserve (1.1), even for positive Markov
operators.  Let `(Omega,mu)` be any finite probability space carrying
bounded, real, centered, nonzero functions `h,g` with
`<g,h>=0`.  For sufficiently small `epsilon>0`,

```text
k(x,y)=1+epsilon h(x)g(y) >= 0.                           (3.1)
```

Define

```text
(Pf)(x)=int k(x,y)f(y)dmu(y)
       =Theta f+epsilon h(x)<g,f>.                        (3.2)
```

Then `P` is a unital, integral-preserving positive contraction.  Its
centered remainder is

```text
N=epsilon h tensor g,       N^2=0,       N!=0.            (3.3)
```

But

```text
N* N=epsilon^2 ||h||_2^2 (g tensor g) !=0,
(N* N)^q!=0 for every q>=1.                               (3.4)
```

after the harmless normalization of `g`.  The two-copy Gram direction is
therefore nonzero exactly when the oriented square-zero composition has
already been erased.  This example has fixed marginals, positivity, and a
genuine Markov kernel; it is not an off-diagonal limit and is used only to
audit the proposed formal implication.

The same mismatch appears in a selfadjoint block dilation.  The canonical
Hermitian matrix

```text
D=[[0,N],[N*,0]]
```

has `D^2=diag(NN*,N*N)`, not zero.  A normal or unitary dilation cannot have
compression powers equal to powers of the compression unless the relevant
subspace is reducing.  That reducing property is precisely what the
singular graph limit does not provide.

## 4. What the two-copy joining actually proves

For a finite observable, let `delta_s` be the top centered tensor of its
`r`-fold law at configuration `s`.  Squaring and symmetrizing gives the
positive operator on the finite role-law space

```text
Gamma_s=(1/r!) sum_sigma
             |delta_s^sigma><delta_s^sigma|.              (4.1)
```

If `delta_(s_m)->delta!=0`, then `Gamma_(s_m)` has the nonzero limit
`Gamma`.  Equation (4.1) is positivity in the finite-dimensional **role**
tensor.  It does not say that the scalar function
`s -> <Gamma_s,v>` is positive definite on the configuration group, nor
does it provide operators `A_s` with `A_(s+t)=A_s A_t`.

Indeed the group addition identity acts before taking the singular
off-diagonal graph limit.  The proved two-step relation pairs two oriented
remainders as `NN`.  If `delta=vec(N)`, the two natural partial traces of
`|delta><delta|` are `N*N` and `NN*` (the convention only swaps them).
Thus every positive GNS/Gram contraction inserts an adjoint.  Equations
(3.3)--(3.4) show that no positive polarization recovers `NN` from those
partial traces.

An indefinite pairing can retain orientation but loses the conclusion of
Lemma 2.1.  For example, with

```text
N=[[0,1],[0,0]],       J=[[0,1],[1,0]],
A^sharp=J A* J,
```

one has `N^sharp=N!=0` and `N^2=0`.  Thus a Krein-selfadjoint nilpotent can
be nonzero; replacing the positive Gram form by the bilinear form needed for
`NN` removes precisely the Hilbert semisimplicity on which the proof relies.

## 5. Why the obvious Hilbert spaces do not repair the type

1. **Measures on the joining compactum.**  The coordinate action is linear
   and commuting on signed measures with the total-variation norm, but graph
   joinings at different configurations are normally mutually singular.
   A dominating invariant probability giving their point masses nonzero
   `L^2` norm need not exist.  An invariant mean on the orbit closure makes
   the distinguished graph point a null vector in the non-atomic case.

2. **Finite partitions and Banach--Saks.**  Fix a finite partition and let
   `d=r-1`.  For functions on its finite product alphabet,

   ```text
   J_sF(x)=F(T^(s_1)x,...,T^(s_d)x).
   ```

   Lower-order mixing makes the `d`-coordinate marginal tend to product,
   so on this fixed finite-dimensional domain the maps `J_(s_m)` are
   uniformly bounded and asymptotically isometric.  This does not complete
   the Hilbert lift.  A Banach--Saks norm cross term

   ```text
   <J_(s_i)F,J_(s_j)G>
   ```

   is a `2d=2r-2` point correlation at the union of two moving blocks.  It
   is not controlled by mixing through order `r-1`.  Moreover
   `J_(s_i)^*J_(s_j)` is a Gram/relative-square contraction, not
   `J_(s_j-s_i)`: already for `r=3` its coefficients involve the four-time
   shape

   ```text
   (0, b_i-a_i, a_j-a_i, b_j-a_i),
   ```

   rather than only the componentwise difference.  Thus convex strong
   convergence would prove convergence of `J*J`, not the oriented
   `J compose J`/root-addition law.  A noisy finite observation still puts
   each individual `delta_s` in one Euclidean space, but changing `s` is not
   a representation on that space.  An equivariant finite-rank smoothing
   operator on the base would be compact and commute with Koopman; it is
   zero on the continuous centered spectrum of a mixing transformation.

3. **Tensor Hilbert space.**  The map
   `f_1 tensor ... tensor f_d -> product_i f_i` restricted to the diagonal
   is not bounded for the Hilbert tensor norm on a nonatomic probability
   space.  Projective `L^p` tensor norms make multiplication continuous but
   lose reflexivity/normal Hilbert functional calculus.  This is the same
   two-block capacity obstruction as R-065.

4. **Invariant positive-definite kernels.**  A continuous injective
   `G`-invariant Hilbertian kernel on the weak orbit compactum would turn the
   action into an equicontinuous unitary action in the induced metric.  The
   weak graph orbit of a mixing action has the opposite singular behavior;
   averaging a separating kernel over `G` can collapse it to the product
   component.  Existence of a kernel that both separates the bad limit and
   preserves group addition is an additional theorem, not a generic GNS
   construction.

## 6. Quantifier audit

The original cluster is a diagonal limit

```text
lim_m R_(s_m) Delta=lambda,                               (6.1)
```

whereas square-zero is an ordered limit

```text
lim_i lim_j R_(s_i+s_j)(Delta-c)=0.                       (6.2)
```

Lemma 2.1 would apply to a WOT limit `A=lim pi(s_m)` and would identify
`A^2` with the ordered limit automatically.  Formula (4.1) supplies only a
pointwise Gram limit of (6.1); it supplies neither the representation law
nor the identification of its square with (6.2).  Replacing (6.2) by a
simultaneous diagonal limit is exactly the prohibited exchange of limits.

Nothing here depends on signs of the times: normalization by a common shift
and a fixed permutation puts the tuple in increasing order, and the group
calculus uses unitary negative powers as well.  The mismatch occurs for
every `r>=3`.

## 7. Exact frontier

The surviving useful statement is Lemma 2.1: a type-correct abelian Hilbert
lift of the directional remainder, retaining composition, would annihilate
the obstruction immediately.  R-070 Gram symmetrization retains the bad
direction, but its partial traces change oriented composition `NN` into
`N*N` or `NN*`; the positive kernel (3.1) proves this loss is genuine.

A reopening must construct, from the singular graph origin itself, either

- a positive-definite configuration kernel whose WOT multiplication is the
  actual ordered off-diagonal limit, or
- a reducing Hilbert dilation in which compression commutes with both
  directional limits.

Asserting either property without construction is the missing
diagonal/iterated-limit compatibility, not a consequence of positivity or
two-copy symmetrization.
