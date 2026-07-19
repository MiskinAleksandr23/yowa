# Factors, extensions, extremal joinings, and secret-sharing structure

Let `r>=3` be the least failed order and let `lambda` be a nonproduct cluster
point of separated `r`-fold off-diagonal joinings.  Then every proper
coordinate marginal of `lambda` is the corresponding product measure.  This
round asks whether factors, extremality, relative products, or the
Furstenberg--Zimmer structure theorem turn that fact into a lower-order
off-diagonal obstruction.

## 1. Ergodic decomposition: what is preserved and what is not

### Lemma 1.1

In the ergodic decomposition

```
lambda = int lambda_omega dtheta(omega)                 (1)
```

for the diagonal action `T^r`, almost every `lambda_omega` still has every
proper coordinate marginal equal to product measure.  If `lambda` is
nonproduct, a positive set of these components is nonproduct.

**Proof.** Mixing implies weak mixing, hence every finite Cartesian power of
`T` is ergodic.  Project (1) to a proper coordinate set `I`.  This gives an
invariant-measure decomposition of the ergodic measure `mu^I`; therefore the
projected component is `mu^I` almost everywhere.  There are only finitely
many `I`.  If all components were `mu^r`, so would their integral be.  QED.

This does **not** prove that an ergodic component is itself an off-diagonal
cluster point.  Ergodic decomposition is a convex disintegration, while a
cluster point is an ordinary subsequential limit of single graph joinings.
The class of ergodic invariant measures is not weakly closed, and no
operation on the original time tuples selects a component of (1).
Consequently one may use an ergodic component for structural analysis, but
may not silently retain the off-diagonal-origin tag.

Let `J_r^PI(T)` be the compact convex set of diagonal-invariant `r`-fold
joinings whose proper marginals are product.  The same proof shows that its
extreme points are ergodic.  A nonproduct element has nonproduct ergodic
extreme components.  Again, passing to such an extreme point need not
preserve membership in the (generally nonconvex) set of off-diagonal cluster
points.  Taking the closed convex hull only produces randomized/Cesaro
mixtures, not the required ordinary limit along one time tuple.

## 2. Coordinate sigma-algebras and irreducibly `r`-ary common factors

On `(X^r,lambda)` write

```
A_i = sigma(x_i),       A_-i = join_(j != i) A_j.        (2)
```

If `I` has at most `r-1` coordinates, `join_(i in I)A_i` is a product
sigma-algebra.  In particular,

```
A_i intersect join_(j in J)A_j is trivial
whenever i notin J and |J|<=r-2.                         (3)
```

Indeed the two algebras in (3) are independent; an event measurable in both
is independent of itself.

The only possible deterministic reconstruction of coordinate `i` therefore
lives in

```
D_i = A_i intersect A_-i.                               (4)
```

It is a `T^r`-invariant common factor.  A nonconstant element of `D_i` is an
exact secret-sharing relation: it is recoverable from coordinate `i` alone
and from all of the other `r-1` coordinates together, but from no proper
subcollection of the latter.  Such a factor does not give a lower-order
correlation, precisely because of (3).

The deterministic parity joining illustrates the point.  On
`K=F_2^Z` with Haar measure and shift, take independent `A_1,...,A_(r-1)` and

```
A_r=A_1+...+A_(r-1).                                    (5)
```

Every proper marginal is product and every coordinate is determined by all
the others.  The diagonal joining system is the mixing Bernoulli system on
`r-1` independent inputs.  Thus even diagonal mixing, ergodicity, extremality,
and a maximal deterministic/quasigroup factor do not lower the failed order.

## 3. The conditional channel and its exact relative square

Disintegrate over all coordinates except `i`:

```
lambda(dz,dx)=mu^(r-1)(dz) K_z(dx).                      (6)
```

The conditional-expectation operator

```
J_i f(z)=int f(x)K_z(dx)                                (7)
```

is a positive unital contraction intertwining `U` with `U^(tensor(r-1))`.
For centered `f`, every proper marginal being product gives

```
E(J_i f | coordinates in I)=0
for every proper I subset {-i}.                          (8)
```

Thus its centered range lies in the top Hoeffding component
`H_0^(tensor(r-1))`.  Nonproductness of `lambda` is equivalent to `J_i`
being nonzero on `H_0` (indeed this holds for every `i` after choosing an
all-centered nonzero correlation).

The relative independent square over the remote coordinates projects to the
two-fold self-joining

```
kappa_i(dx,dx')=int K_z(dx)K_z(dx')dmu^(r-1)(z).          (9)
```

Its Markov operator is `P_i=J_i^*J_i`.  It is nonproduct whenever `lambda`
is nonproduct: if `J_i f !=0`, then

```
int f(x) conjugate(f(x')) dkappa_i = ||J_i f||_2^2 >0.   (10)
```

This is a genuine lower-order **invariant joining**, but not a lower-order
off-diagonal limit.  A mixing transformation may have many nonproduct
self-joinings, including its diagonal and graph joinings, so (9) does not
contradict twofold mixing.

The fixed space of `P_i` has an exact interpretation:

```
P_i f=f  iff  ||J_i f||_2=||f||_2
           iff f(x_i) is A_-i-measurable.                (11)
```

It is `L^2(D_i)`.  Hence there is a complete deterministic-channel split:

- if `P_i` has a nonconstant fixed vector, (4) is nontrivial;
- otherwise the channel has no deterministic common factor.

The second case need not have `||P_i||_(H_0)<1`; one can have approximate
eigenvalue one with no fixed vector.  Thus even this split has a third
possible ``approximately deterministic'' spectral behavior unless a gap is
proved separately.

## 4. Noisy XOR: an ergodic extreme stochastic channel with trivial
##    deterministic intersection

Let `G` be a nontrivial finite abelian group,

```
K=G^Z,       mu=Haar product measure,       T=the shift.
```

Choose independent Haar variables `A_1,...,A_(r-1)` and an independent noise
process `N` with shift-invariant law `eta`, and set

```
A_r=A_1+...+A_(r-1)+N.                                  (12)
```

Every proper coordinate marginal is `mu`-product: if one Haar input is
omitted, it acts as a one-time pad and makes `A_r` Haar independent of all
the displayed variables.  The full joining is nonproduct whenever `eta` is
not Haar.

For a character `chi` of `K`, the channel over the first `r-1` coordinates
satisfies

```
J_r chi(A_1,...,A_(r-1))
 = eta_hat(chi) product_(j<r) chi(A_j),
P_r chi=|eta_hat(chi)|^2 chi.                            (13)
```

Take `eta=nu^Z`, where `nu` has full support on `G`, is nonuniform, and has
some nonzero nontrivial Fourier coefficient.  Then

```
rho=max_(chi != 1)|nu_hat(chi)| <1.                      (14)
```

The finite-support characters form an orthonormal basis, so (13)--(14) give
`||P_r||_(H_0)<=rho^2<1`.  Therefore

```
sigma(A_r) intersect sigma(A_1,...,A_(r-1))
```

is trivial by (11), while the channel is nonzero.  The diagonal joining
system is isomorphic to the product of the `r-1` Haar Bernoulli shifts and
the noise shift (recover `N` by summing all coordinates), hence is mixing and
ergodic.  It is therefore an extreme point of `J_r^PI(T)`.  This proves that
ergodic extremality and trivial deterministic intersections do not force
product.

At `eta=delta_0`, (12) is the deterministic quasigroup model (5) and
`P_r=1`.  At Haar noise, all nontrivial coefficients vanish and the joining
is product.  Nonuniform full-support noise gives every strict intermediate
channel, including arbitrarily small but nonzero dependence.

These models are not asserted to be off-diagonal limits of the Bernoulli
shift, which is mixing of all orders.  They test exactly the structural
claims that forget off-diagonal provenance.

## 5. Furstenberg--Zimmer structure does not give a two-branch conclusion

Assume now that the joining system is ergodic and view

```
pi_-i:(X^r,lambda,T^r) -> (X^(r-1),mu^(r-1),T^(r-1))     (15)
```

as an extension.  The Furstenberg--Zimmer theorem supplies a maximal
intermediate compact/isometric extension over the base, above which the
remaining extension is relatively weak mixing.  In general this is a tower

```
base  <--  maximal compact intermediate  <--  full joining,              (16)
```

not a dichotomy saying that the entire extension must be either compact or
relatively weak mixing.  Both stages may be nontrivial.

The models above test the endpoints.

- In deterministic XOR, the coordinate omitted by (15) is already a
  function of the base.  This is the deterministic/compact endpoint and is
  nonproduct despite diagonal mixing.
- In noisy XOR, the full joining is isomorphic over the first `r-1`
  coordinates to the direct product with `(K,eta,T)`.  If the noise shift is
  weakly mixing (in particular Bernoulli), this is a relatively weak-mixing
  extension, yet the coordinate channel (13) is nonzero.
- Taking the noise to be any mixing zero-entropy symbolic process gives the
  same relatively weak-mixing endpoint with zero relative entropy.  Thus the
  relatively weak-mixing branch cannot be closed by an entropy increment.
  If the closed subgroup generated by `supp(eta)-supp(eta)` is all of `K`,
  convolution has no norm-preserved nonconstant functions and the
  deterministic intersection is also trivial.
- A noise system with both an isometric component and a relatively
  weak-mixing component realizes a genuine nontrivial intermediate in (16).

Relative weak mixing controls relatively independent averages/powers over
the base; it does not say that the single joining equals the relatively
independent product over the base.  Compactness supplies finite-rank relative
modules, not a lower-coordinate off-diagonal limit.  Consequently neither
endpoint of (16), nor the mixed case, closes without new information from the
particular off-diagonal sequence.

## 6. Relative products are not continuous under the needed weak limits

The obstruction to turning (9) into an off-diagonal joining is already
visible for graph joinings.  Let

```
rho_n=Law_mu(x,T^n x).
```

For a mixing `T`, `rho_n -> mu tensor mu`.  The relative square over the first
coordinate is

```
rho_n tensor_X rho_n = Law_mu(x,T^n x,T^n x),            (17)
```

and hence converges to

```
mu(dx)mu(dy)delta_y(dy').                                (18)
```

But the relative square of the weak limit is

```
(mu tensor mu) tensor_X (mu tensor mu)=mu^3.             (19)
```

Thus disintegration and relative independent product are not weakly
continuous even along the most elementary mixing graph sequence.

At a finite off-diagonal `r`-joining, one remote graph coordinate determines
the original point, so the corresponding conditional square is diagonal.
After the remote marginal converges to product, its limiting conditional
kernel may be the strict noisy channel (13).  Passing from the finite
diagonals to `J_i^*J_i` therefore requires exactly the false continuity step
exhibited by (17)--(19).

Relative weak mixing can realize a relative product through Cesaro averages
or through a newly selected generic sequence.  That gives averaged or
existential configurations, not the ordinary limit along the prescribed
separated tuple, and so does not repair the provenance loss.

## 7. Minimal factors do not force minimal structural extensions

Given fixed witnesses in (1), the factor

```
F=sigma(T^n f_i : n in Z, 0<=i<r)                       (20)
```

is the smallest invariant factor containing those witnesses.  It is mixing,
has zero entropy after Pinsker localization, and retains the failure.  This
exact symbolic reduction is useful but gives no minimality among all bad
factors with different witnesses.

A Zorn argument over bad factors is invalid without a uniform obstruction:
along a descending chain the witnesses and lower bounds may change, and the
intersection factor may be good.  Martingale convergence applies to one
fixed observable, not to a sequence of newly chosen witnesses.  Similarly,
quotienting by successive deterministic or compact pieces may make the
chosen correlation disappear without producing a lower-order one.

Coordinatewise factors do preserve genuine off-diagonal provenance: the
pushforward of a graph joining is the corresponding graph joining of the
factor.  The difficulty is that the common factors `D_i` and the intermediate
factors in (16) live in the joining system and need not be the same
coordinatewise factor of `T` in every coordinate.

## 8. Finite secret-sharing kernels and the quasigroup limitation

For a finite uniform alphabet, an `r`-variable law with product proper
marginals is equivalently a nonnegative multi-stochastic array.  With respect
to product measure its density has the Hoeffding form

```
1+h,       h in H_0 tensor ... tensor H_0.               (21)
```

Deterministic secret-sharing laws are graphs of Latin hypercubes/quasigroup
operations and are special extreme-looking points of this set.  For binary
`r=3`, (21) is one-dimensional and every law is

```
2^{-3}(1+theta xyz),                                    (22)
```

a mixture of the two parity quasigroups.

For larger alphabets or higher-dimensional multi-stochastic arrays, the
ordinary Birkhoff theorem for matrices does not apply; a claim that every
extreme kernel is a Latin hypercube would require a separate multiway
theorem and cannot be imported from the two-index case.  More importantly
for the dynamical problem, no such finite-polytope claim would suffice:
noisy XOR is itself an ergodic extreme **invariant joining** while its
conditional kernel is stochastic.  Thus extremality in the relevant
invariant joining compactum cannot be replaced by pointwise extremality of a
finite coupling polytope.

## 9. Strongest surviving statements and exact reopening condition

The route proves the following structural facts without extra hypotheses.

1. Ergodic components preserve all proper product marginals, but not known
   off-diagonal provenance.
2. Every nonproduct component yields a nonzero top-Hoeffding channel `J_i`
   and a nonproduct two-fold invariant self-joining `J_i^*J_i`.
3. The eigenvalue-one part of `J_i^*J_i` is exactly the maximal deterministic
   secret-sharing factor `D_i`.
4. Furstenberg--Zimmer gives the tower (16), and deterministic XOR, noisy
   XOR, zero-entropy noise, and mixed noise realize all relevant structural
   behaviors without forcing product.

The first unresolved step is to show that either `J_i^*J_i`, a common factor,
or a relative compact/weak-mixing construction remains an ordinary
lower-order **off-diagonal** limit of the same one-generator action.  Relative
products and ergodic decomposition do not preserve that tag, as proved by
(17)--(19).

Merely asserting this preservation, or asserting that an extreme
pairwise-independent joining is deterministic/product, is false or circular.
The route can be reopened only with a new continuity/selection theorem
specific to separated graph joinings, with hypotheses proved from ordinary
twofold mixing rather than PID, minimal self-joinings, finite rank, or a
uniform mixing rate.
