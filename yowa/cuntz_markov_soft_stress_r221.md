# R-221: a fixed-soft Markov stress for the all-depth face/Cuntz identities

## 0. Exact verdict

The all-depth Hilbert identities do **not** become endpoint-rigid after one
adds positivity, genuine conditional-probability origin, projective finite
models, and all three target orientations.

For every `-1<rho<1` there is a standard Bernoulli probability algebra
with three independent face factor maps.  Their centered pullbacks are
orthogonal isometries `J_0,J_1,J_2`.  There is also a symmetric pairwise-
independent threefold probability joining whose genuine conditional
expectation cochannel `C` and reverse channel `A=C^*` satisfy

```
C J_a = (J_a tensor J_a) C,
A (J_a tensor J_a) = J_a A                              (0.1)
```

for every `a`, on the whole `L2` space.  All iterated word versions of
(0.1) hold.  A unit vector `e` has

```
C e = rho e tensor e.                                   (0.2)
```

Every finite restriction has a strictly positive density, and the finite
laws form a projective system.  Thus this is a probability/Markov upgrade
of the formal Hilbert stress `rho` times diagonal copying; it is not merely
a solution of abstract Cuntz equations.

The construction is not the still stronger R-189 binary Cartesian tower:
its cochannel is an external self-joining of a product marginal algebra,
whereas R-189 recursively identifies the next joining law itself with the
next marginal space.  This distinction is exact.  Consequently R-221
rules out any proof that tries to deduce `|rho| in {0,1}` from positivity,
Markovness, all target orientations, and (0.1) alone.  A valid rigidity
theorem must additionally use the recursive internal-density
identification, binary finite-state geometry, or off-diagonal graph origin.

## 1. The Bernoulli probability algebra and its faces

Let `A={0,1,2}` and let

```
I=A^*                                                    (1.1)
```

be the set of finite words, including the empty word `empty`.  Put

```
Omega={-1,1}^I,       mu=(fair sign)^I.                    (1.2)
```

For a finite set `F subset I`, write

```
chi_F(x)=product_(w in F)x_w.                             (1.3)
```

The Walsh characters form an orthonormal basis of `L2(mu)`.  For `a in A`
let `p_a:Omega->Omega` be the prefix factor

```
(p_a x)_w=x_(aw),                                        (1.4)
```

and define the positive unital isometry

```
J_a f=f o p_a.                                           (1.5)
```

Equivalently,

```
J_a chi_F=chi_(aF),       aF={aw:w in F}.                (1.6)
```

The three prefix coordinate sets `aI` are disjoint.  Hence their complete
sigma-algebras are mutually independent.  On

```
H=L2_0(mu)                                               (1.7)
```

this gives the exact Cuntz--Toeplitz relations

```
J_a^*J_b=delta_(ab) Id_H.                                (1.8)
```

There is a nonzero orthogonal complement to the three ranges, containing
the empty-word coordinate and cross-block Walsh products; no unjustified
coisometry relation is imposed.

For a word `v=a_1...a_d`, put `J_v=J_(a_1)...J_(a_d)`.
At each fixed depth the ranges `(J_v H)_(|v|=d)` are mutually orthogonal,
and the corresponding probability subalgebras are mutually independent.

## 2. A symmetric PI joining with a soft coefficient

On three signs use the law

```
P_rho(x_0,x_1,x_2)=2^(-3)(1+rho x_0x_1x_2).              (2.1)
```

It is a probability law for `|rho|<=1`, is invariant under every
permutation of the three roles, and every two-coordinate marginal is fair
product.  For the soft range `|rho|<1` it has full support.

Independently for every `w in I`, sample a triple with law (2.1).  The
resulting Kolmogorov product measure

```
Lambda_rho = tensor_(w in I) P_rho                       (2.2)
```

is a symmetric threefold joining of `(Omega,mu)`.  Every pair of its
coordinate systems has law `mu tensor mu`.  In particular all three
conditional channels below have the same formula after the canonical
permutation of the two remote roles.

Fix a target role, say zero.  The genuine conditional-expectation
cochannel is

```
C:L2(mu)->L2(mu tensor mu),
(Cf)(y,z)=E_Lambda[f(X^0)|X^1=y,X^2=z].                   (2.3)
```

Since the remote pair has product law, this is an ordinary contraction
between the displayed `L2` spaces.  Coordinatewise conditioning gives

```
E[X_w^0|X_w^1=y_w,X_w^2=z_w]=rho y_wz_w.                 (2.4)
```

Independence over `w` therefore proves the exact Walsh formula

```
C chi_F = rho^|F| chi_F tensor chi_F                     (2.5)
```

for every finite `F`, including `C1=1` when `F` is empty.

The adjoint `A=C^*` is itself the reverse conditional channel

```
A g(x)=E_Lambda[g(X^1,X^2)|X^0=x].                       (2.6)
```

On the product Walsh basis it is

```
A(chi_F tensor chi_G)
 = rho^|F| chi_F,       F=G,
 = 0,                   F!=G.                            (2.7)
```

Indeed (2.7) follows immediately by taking its matrix coefficients against
(2.5).  Thus both maps have literal probability/Markov origin; positivity
is not being inferred from a formal diagonal operator.

## 3. Forward and adjoint intertwiners in all orientations

Prefixing preserves cardinality: `|aF|=|F|`.  Equations (1.6) and (2.5)
give, on every Walsh character,

```
C J_a chi_F
 =rho^|F| chi_(aF) tensor chi_(aF)
 =(J_a tensor J_a)C chi_F.                              (3.1)
```

For the adjoint identity, (2.7) gives

```
A(chi_(aF) tensor chi_(aG))
 =J_a A(chi_F tensor chi_G),                            (3.2)
```

both when `F=G` and when `F!=G`.  Density of the Walsh bases and boundedness
of the maps extend (3.1)--(3.2) to the whole spaces.  Iteration yields, for
every word `v`,

```
CJ_v=(J_v tensor J_v)C,
A(J_v tensor J_v)=J_vA.                                (3.3)
```

The law (2.1) is fully symmetric, so choosing role one or role two as the
target gives the identical formulas.  Hence (3.1)--(3.3) hold in every
target orientation, rather than only for one favored cochannel.

Let

```
e=chi_{ {empty} }.                                     (3.4)
```

Then `e` is centered and has norm one, and (2.5) gives

```
Ce=rho e tensor e,
CJ_v e=rho J_v e tensor J_v e                         (3.5)
```

at every depth.  Thus every fixed soft coefficient occurs.

## 4. Finite positive projective models

For `D>=0` put

```
I_D={w in I:|w|<=D},       N_D=|I_D|=(3^(D+1)-1)/2.       (4.1)
```

Let `mu_D` be fair product measure on `{-1,1}^(I_D)`, and let `Lambda_D`
be the restriction of (2.2).  Relative to `mu_D^3`, its exact density is

```
dLambda_D/d(mu_D^3)
 =product_(w in I_D)(1+rho x_w^0x_w^1x_w^2).             (4.2)
```

For `|rho|<1`, (4.2) is strictly positive on every atom.  It integrates to
one, is symmetric in the roles, and integrating out any role gives the
product law on the other two.  Restriction from `I_D` to `I_(D-1)` sends
`Lambda_D` to `Lambda_(D-1)`, so the family is projective.

Prefixing maps `I_(D-1)` into each of the three disjoint depth-`D` blocks.
The finite pullbacks

```
J_(D,a):L2(mu_(D-1))->L2(mu_D)                          (4.3)
```

are positive unital isometries, have independent ranges, and satisfy the
finite versions of both identities in (0.1).  These finite identities are
compatible with all restriction maps.  Their inductive/projective limit is
exactly Sections 1--3.

This also quantifies how the model evades every uniform `L2` compactness
argument.  From (4.2),

```
1+chi_D
 := integral (dLambda_D/d(mu_D^3))^2 d(mu_D^3)
 =(1+rho^2)^N_D,                                        (4.4)
```

and, since `N_D=1+3N_(D-1)`,

```
1+chi_D=(1+rho^2)(1+chi_(D-1))^3.                       (4.5)
```

Thus the exact R-189 type information amplification is present rather than
violated.  The finite densities leave every uniform chi-square ball.  The
Hellinger affinity with `mu_D^3` is likewise

```
B_D=b(rho)^N_D,
b(rho)=(sqrt(1+rho)+sqrt(1-rho))/2 <1                  (4.6)
```

for `rho!=0`, and hence tends to zero.  In the infinite product,
`Lambda_rho` is singular to `mu^3` for every nonzero `rho`; nevertheless
its conditional-expectation maps remain well-defined contractions because
all one- and two-role marginals are exactly the required product measures.

## 5. Exact boundary versus the R-189 tower

The stress proves the following fully quantified negative classification.

### Theorem 5.1

For every `rho in (-1,1)` there exist a standard probability algebra,
three independent factor embeddings with orthogonal centered `L2` ranges,
and a symmetric pairwise-independent threefold joining such that its three
genuine Markov cochannels and adjoints satisfy every all-depth word
intertwiner (3.3), while (3.5) has coefficient `rho`.

Therefore positivity, Markov origin, pairwise product marginals, all target
orientations, projective finite full-support approximants, and the complete
forward/adjoint Cuntz intertwiner package do not imply
`|rho| in {0,1}`.

What is absent is the recursive internal-law identification in R-189.  In
that tower, `eta_(d+1)` is a law on three slabs each having the *previous
nonproduct law* `eta_d`, and the same `eta_d` supplies both the marginal
Hilbert space and the next density kernel.  Here `mu_D` is a product
Bernoulli marginal algebra and `Lambda_D` is an external self-joining of
it.  Although the external joinings restrict projectively to every prefix
face and obey all operator intertwiners, one does not set

```
mu_(D+1)=Lambda_D.                                      (5.1)
```

Doing so would change the marginal algebra at the next stage and the
coordinatewise construction would no longer establish (2.5).  Thus R-221
is not a fixed-soft binary array satisfying every proper-slab and
pair-face hypothesis of R-189, and it is not an off-diagonal graph tower.

The remaining compatibility is consequently sharper than a Cuntz or
Markov classification problem: it asks whether the cochannel can be
iterated while its own nonproduct joining law becomes the next marginal
state, with all transverse face identifications retained.  R-187 proves
this for every fixed finite depth after shrinking `rho`; R-221 proves that
no endpoint theorem can come from the inductive Hilbert/Markov identities
after forgetting that recursive law identification.

## 6. Quantifier and adversarial audit

* The parameter `rho` is fixed once and for all and may be any number in
  `(-1,1)`; it does not shrink with depth.
* Every finite density is strictly positive and every displayed operator is
  an actual conditional expectation under that density.
* The adjoint identity is checked on a complete product Walsh basis; it is
  not inferred from the forward identity by compressing ranges.
* All three choices of target role are included by the exact `S_3`
  symmetry of (2.1).
* The three face ranges are independent as probability algebras, which is
  stronger than merely being orthogonal in `L2_0`.
* The information norms diverge at the explicit rate (4.4), so R-189's
  amplification inequalities do not contradict the construction.
* The model is a projective probability stress for the proposed
  inductive-limit classification, not a claimed solution of the stronger
  recursive binary Cartesian tower or of the original mixing problem.
