# Cube, affine-limit, exchangeability, and cocycle route

This note records only consequences that follow from the off-diagonal
construction.  Throughout, `T` is an invertible mixing automorphism of the
standard probability space `(X,B,mu)`, and (after translating the three
times) a putative bad sequence is written

```
|a_m|, |b_m|, |a_m-b_m| -> infinity,
lambda_m = Law_mu(x,T^{a_m}x,T^{b_m}x) -> lambda.
```

The first three two-coordinate marginals of `lambda` are `mu x mu`.  No
product conclusion is used below.

## 1. The simultaneous affine-limit field

### Proposition 1 (exact affine extension)

After passage to a subsequence there is a probability measure `nu` on
`X^{Z^2}` such that, for every finite `F subset Z^2`, its `F`-marginal is the
limit of

```
Law_mu((T^{p a_m+q b_m}x)_{(p,q) in F}).                 (1)
```

It has the following properties.

1. `nu` is invariant under every translation of the `Z^2` index set.
2. It is invariant under applying `T` simultaneously to every coordinate.
   The diagonal `T` commutes with the two index shifts.
3. Its marginal on `{(0,0),(1,0),(0,1)}` is `lambda`.
4. After a further subsequence, for every `v=(p,q) in Z^2` the integer
   `p a_m+q b_m` is either eventually a fixed integer `kappa(v)`, or its
   absolute value tends to infinity.  The vectors of the first kind form a
   subgroup `L <= Z^2`, and `kappa:L -> Z` is a homomorphism.  If
   `u-v notin L`, then the `(u,v)`-marginal of `nu` is `mu x mu`.  If
   `u-v in L`, then `x_u=T^{kappa(u-v)}x_v` almost surely (with the sign fixed
   by the convention in (1)).

In particular `0,e_1,e_2` are three distinct cosets modulo `L` and their
coordinates are pairwise independent.  The subgroup `L` can be nonzero: for
example `b_m=2a_m` gives the fixed relation `e_2-2e_1 in L`.  Thus one may not
silently assume a relation-free `Z^2` limit.

**Proof.** Put a compact Polish model on the standard probability space.
Couplings with all one-coordinate marginals `mu` are tight.  Prokhorov
compactness, a diagonal extraction over the countably many finite subsets and
a countable convergence-determining algebra, and Kolmogorov consistency give
`nu`.  Translating every element of `F` by `h` adds the common integer
`h_1a_m+h_2b_m`; invariance of `mu` proves index stationarity at every finite
stage.  A common application of `T` is handled in the same way.  For each of
the countably many `v`, extract so that the integer sequence is constant if
it has a bounded subsequence and otherwise tends to infinity in modulus.
Closure under addition and subtraction proves the subgroup and homomorphism
claims.  The last two assertions follow respectively from twofold mixing and
from the exact graph identity at every finite stage.  The original separation
hypothesis excludes `e_1,e_2,e_1-e_2` from `L`.  QED.

The same construction may be phrased without a topology on `X` by using the
compact space of probability-algebra joinings and a countable generating
Boolean algebra.

### What cube consistency this proves

Restricting `nu` to affine cubes

```
z + {sum_i epsilon_i v_i : epsilon_i in {0,1}}
```

gives projectively consistent cube distributions.  Matching opposite faces
by the translation `v_i` gives equal face laws.  These are just consequences
of `Z^2` stationarity.  The construction does **not** prove invariance under
`GL(2,Z)`, reflections of an arbitrary cube, permutations of its directions,
or conditional independence of adjacent faces.  Applying a matrix
`M in GL(2,Z)` produces the affine field associated to the transformed time
sequences; it need not reproduce `nu`.

In particular these are not automatically Host--Kra cube measures.  The
relative-independence step in the Host--Kra construction comes from an
average/conditional expectation and is absent for a prescribed pointwise
sequence `(a_m,b_m)`.

## 2. Independent prism extensions add no constraint on the bad face

### Proposition 2 (adaptive independent doubling)

Fix a simultaneous affine limit `nu`.  For every finite `d` one can choose,
after further diagonal extraction, additional integer sequences
`c_{1,m},...,c_{d,m}` so that the joint limit at times

```
p a_m+q b_m + sum_{j=1}^d epsilon_j c_{j,m}
```

is

```
nu^{tensor 2^d}
```

when viewed as `2^d` slices indexed by `epsilon in {0,1}^d`.  All unwanted
pairwise time differences can simultaneously be made divergent.

**Proof.** Use a countable determining algebra.  At a fixed stage `m`, every
cylinder observable from the already constructed finite cluster is one fixed
bounded measurable function `F_m(x)`.  For each finite list of pairs
`F_m,G_m`, twofold mixing gives

```
int F_m(x) G_m(T^c x) dmu -> int F_m dmu int G_m dmu
```

as `|c| -> infinity`.  Choose `c_{j,m}` beyond the finitely many thresholds
for the first `m` tests and outside the finitely many forbidden differences.
This makes the new half asymptotically independent of the old half.  Induct
on `j` and diagonalize.  Notice that mixing is invoked only with `m` fixed;
no uniform moving-set estimate has been inserted.  QED.

Thus arbitrarily many independent, exchangeable copies of the entire bad
face can be placed in extra cube directions.  De Finetti then describes the
sequence of **faces/blocks**, not the coordinates inside one face, and gives
no product conclusion for `lambda`.  Exchanging one of the special directions
`a_m,b_m` with a newly chosen direction is not a forced symmetry.

## 3. A sharp algebraic test model for all the preceding axioms

Let

```
K = F_2^Z,        mu = Haar measure,        T = the two-sided shift.
```

For independent Haar `K`-valued variables `A,B`, set `C=A+B`.  Then

```
lambda_XOR = Law(A,B,C)                                  (2)
```

has all three pair marginals `mu x mu`, is not product, is invariant under
diagonal `T`, and the diagonal system is the mixing Bernoulli system
`(K^2,mu^2,T x T)`.  It is even invariant under all permutations of its three
coordinates.  For any nontrivial finite-coordinate character `chi`,

```
E chi(A)=E chi(B)=E chi(C)=0,
E chi(A) chi(B) chi(C)=1.                                (3)
```

There is a fully stationary affine-field extension.  Let `H` be the compact
subgroup of `F_2^{Z^2}` defined by

```
y_{p,q}+y_{p+1,q}+y_{p,q+1}=0 for every (p,q),           (4)
```

and give it Haar measure.  Take an independent copy of this Haar field for
every temporal coordinate `j in Z`, and put

```
x_{p,q}=(y^{(j)}_{p,q})_{j in Z} in K.
```

The resulting law on `K^{Z^2}` is invariant under the two spatial shifts and
under diagonal `T`.  Every two distinct `K`-valued sites are independent and
every translated elementary triangle has law (2).

For completeness, pairwise independence follows from Pontryagin duality.
The dual module is

```
F_2[u^{+-1},v^{+-1}] / (1+u+v).
```

A two-site character relation would say that `1+u+v` divides a binomial.
After substituting `v=1+u`, valuations at `u=0` and `u=1` show that a monomial
identity `u^r(1+u)^s=1` has only `r=s=0`.  Hence no nontrivial two-site
relation exists.  On `{0,e_1,e_2}`, (4) is precisely the single XOR relation.

This model satisfies:

- projective affine/cube consistency;
- equality of translated/opposite face laws;
- all proper marginals of the elementary triangle being product;
- diagonal invariance, and even mixing, for the prescribed Bernoulli `T`;
- the finite triangle symmetries coming from the symmetry group of the
  Newton triangle of `1+u+v`.

It is not asserted to be an off-diagonal limit for the Bernoulli shift (it is
not, since that shift is mixing of all orders).  Its role is exact: none of
the listed affine, face, diagonal-dynamic, or finite-symmetry axioms can be
the missing one-generator constraint.

## 4. Even full array exchangeability is too weak

Let `(U_i)_{i>=1}` be iid Haar `K` variables and label the edges of the
complete graph by

```
E_{ij}=U_i+U_j.
```

The edge array is jointly exchangeable and any two distinct edges are
independent, but the three edges of every triangle satisfy

```
E_{ij}+E_{jk}+E_{ik}=0.
```

The simultaneous shift `T` is mixing.  This is an Aldous--Hoover-compatible
countermodel to the claim that exchangeability of a direction/edge array plus
pairwise independence forces triangle independence.

By contrast, if the **coordinate variables themselves** formed an infinite
exchangeable sequence, pairwise independence would force iid.  Indeed, in
the de Finetti representation with directing random measure `Q`, pairwise
independence gives

```
E Q(A)^2 = (E Q(A))^2
```

for every set in a countable generator, hence `Q=mu` almost surely.  The
off-diagonal construction above supplies only stationarity of lattice
vertices and, after adaptive doubling, exchangeability of whole slices.  It
does not supply this individual-coordinate exchangeability while retaining
the prescribed bad triangle.

## 5. Compact/quasigroup and relative weak-mixing alternatives

The cube axioms do not force a deterministic quasigroup representation.
Graph joinings are deterministic at each finite stage, but disintegration is
not continuous under weak convergence.  For example, graph laws of rapidly
moving measure-preserving maps on an atomless space can converge to a product
law, whose conditional kernel is completely nondeterministic.

There are also explicit pairwise-independent self-joinings in both structural
extremes.  Let `eta_p` be Bernoulli(`p`) measure on `K`, with `p != 1/2`, and
take independent

```
A,B ~ mu,       N ~ eta_p,       C=A+B+N.                (5)
```

Every pair among `A,B,C` has law `mu x mu`, but

```
E[(-1)^{A_0}(-1)^{B_0}(-1)^{C_0}] = 1-2p != 0.
```

The law is invariant under every coordinate permutation because it depends
only on the symmetric parity variable `A+B+C`.  As an extension over the
`(A,B)` coordinates it is isomorphic to the direct product with the mixing
noise system `(K,eta_p,T)`, and hence is relatively weak mixing.  At `p=0`
one recovers the deterministic XOR/quasigroup joining.  Consequently neither
pairwise independence, ergodicity/mixing of the diagonal action, finite
symmetry, nor choosing the relatively weak-mixing side of a
Furstenberg--Zimmer dichotomy forces product.  A proof would have to establish
and exploit an additional property of the actual off-diagonal limit.

## 6. Why `H^2(Z,.)=0` does not presently close the route

At stage `m`, the two large directions are powers of one generator through

```
phi_m: Z^2 -> Z,       phi_m(p,q)=p a_m+q b_m.           (6)
```

If there is no fixed short relation, the marked cyclic groups
`(Z;a_m,b_m)` converge locally to `Z^2`: the only exact relation is generated
by `(b_m/g_m,-a_m/g_m)`, where `g_m=gcd(a_m,b_m)`, and its word length tends
to infinity.  Thus cohomological dimension can jump from one to two in this
marked-group limit.  Vanishing of `H^2(Z,M)` is not a local/uniform statement
and supplies no bounded primitive that survives (6).  In the ultraproduct,
the two hyperpowers generate a genuine `Z^2` action on all standard finite
windows, where two-dimensional cocycles can persist.

Even a proved coboundary representation would not alone give independence:
the exchangeable model `E_{ij}=U_i+U_j` above is already a coboundary and has
nonproduct triangle laws.  What would be needed is a quantitative, uniformly
controlled trivialization that also eliminates the latent vertex variable;
ordinary twofold mixing gives no such estimate in the arguments above.

The exact ultraproduct provenance retained from the original sequence is as
follows.  In the probability-algebra ultrapower let `U=[T]`, let
`alpha=[a_m]` and `beta=[b_m]`, and let `A` be the constant copy of the
original probability algebra.  Then

```
A_{p,q}=U^{p alpha+q beta} A
```

are translates by two commuting **internal hyperpowers of the same internal
automorphism**.  Their finite joint laws are those of `nu`, and distinct
cosets modulo `L` give pairwise independent algebras.  This monothetic
ultraproduct tag is genuinely forced.  The affine/cube projection forgets
it, and no argument above turns internal monotheticity into a product theorem.

## 7. Finite cyclic local-realizability lemma

There is a useful adversarial boundary on any proposed finite cube identity.

### Proposition 3

Let `rho` be an ergodic stationary `Z^2` process on a finite alphabet.  For
every finite window and every `epsilon>0`, its window law can be approximated
within `epsilon` by a labeled finite cyclic system sampled at two powers of
the cycle.

**Proof.** Choose large coprime `P,Q` and a `rho`-generic labeling of a
`P x Q` rectangle; make it periodic on the torus.  Boundary-crossing windows
have density `O(R/P+R/Q)`, while the remaining empirical window frequencies
are close to `rho`.  By the Chinese remainder theorem
`Z/(PQ)Z` is identified with `Z/PZ x Z/QZ`.  Addition by `1` is the vector
`(1,1)` and is one cycle.  Choose powers `A,B` solving

```
A=(1,0),       B=(0,1)     modulo (P,Q).
```

Then the required two-dimensional window is exactly read at the powers
`pA+qB`.  Representatives may be altered by multiples of `PQ`, so `A,B` and
`A-B` may also be made arbitrarily large as integers.  QED.

The same statement for a nonergodic process follows after approximation by a
finite convex combination, allowing a finite disjoint union of cycles.
Thus no identity involving only finitely many affine/cube distributions and
the fact that the two directions are powers of one (varying) cyclic action
can exclude the Ledrappier/XOR field.  A successful route must use coherence
inside the one fixed mixing transformation across all stages, not merely
finite cyclic or marked-group compatibility.

## 8. Current route classification

- **Strongest proved lemma:** Propositions 1 and 2, including the relation
  subgroup `L`, together with the exact ultraproduct monothetic tag.
- **First unresolved assertion that would matter:** derive from *fixed-system
  internal hyperpower provenance plus ordinary twofold mixing* an identity
  not shared by the stationary XOR field, and use it to force the elementary
  triangle marginal to be product.
- **Strength:** if the asserted identity directly says that the elementary
  marginal is product, it is equivalent to threefold mixing and is not
  progress.  A candidate must be independently stated, proved from twofold
  mixing, and tested on the models above.
- **Reopen conditions for exchangeability:** prove individual-vertex
  spreadability/exchangeability retaining `0,e_1,e_2`, not merely block or
  edge exchangeability.
- **Reopen conditions for cohomology:** prove compact/quasigroup structure (it
  is not supplied by weak convergence), or a uniform primitive/closed-range
  estimate specific to the hyperpowers.  `H^2(Z,.)=0` without that uniformity
  is insufficient.

