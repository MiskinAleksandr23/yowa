# R-152: symmetrized scale hierarchies and the common-order covariance

## 0. Question and verdict

R-148 gives orthonormal zero-face martingale differences `e_d` and
orthonormal tensor witnesses `v_d` with

```text
<C_infty e_d,v_d>=rho!=0.                              (0.1)
```

This note tests whether random ordering, finite exchangeable sampling,
Ramsey thinning, or Følner averaging of the scale variables can add axis
symmetry while preserving all of:

```text
(a) projective zero faces;
(b) proper-product slabs;
(c) a fixed-source one-orbit graph identity;
(d) ordinary, rather than averaged, final quantifiers. (0.2)
```

Two exact obstructions survive.

1. A common random scale order is a latent variable shared by all slabs.
   Conditional products average as `E(nu_theta^tensor k)`, whereas product
   slabs require `(E nu_theta)^tensor k`.  Their difference is an explicit
   order-covariance term.  Giving the slabs independent order labels removes
   this covariance but destroys the common sum-grid and its line law.
2. Even a hypothetical axis-exchangeable hierarchy does not align the
   witnesses in (0.1): an axis permutation sends `e_d` and `v_d`
   simultaneously.  Bessel would require a remote-only reindexing fixing
   the root, and no such symmetry follows from a one-orbit grid.

The sharp moving-limit term is written in Sections 4--5.  No Cesaro or
randomized law obtained below is substituted for an ordinary off-diagonal
sequence.

## 1. Finite distinct-scale sum grids

For a depth `d` ordered tuple `M=(m_1,...,m_d)`, let

```text
kappa_M=Law_mu(
  (T^(sum_(q=1)^d p_(i_q)(m_q))x)_(i in [r]^d)).       (1.1)
```

If `sigma in S_d`, then commutativity of integer addition gives the exact
finite identity

```text
sigma_*kappa_(m_1,...,m_d)
 =kappa_(m_(sigma^(-1)(1)),...,m_(sigma^(-1)(d))).     (1.2)
```

It does not say that either measure on (1.2) is invariant under `sigma`.
If all `m_q` are set equal, pointwise axis symmetry results, but cells
related by an axis permutation literally coincide.  Two distinct proper
slabs then share cells, so they cannot be independent when `mu` is
nontrivial.  This is the common-scale symmetry/product fork of R-129.

Distinct scales avoid these forced collisions.  Projection to a zero face
deletes the corresponding scale because `p_0=0`, and every axis line is a
common translate of the original row.  Thus (1.1) is the correct finite
object to symmetrize.

## 2. Uniform random orders: exact symmetry and projectivity

For every total order `tau` of the `d` scale variables, let `eta_d^tau` be
the corresponding iterated cluster law of (1.1).  Deleting an axis deletes
its scale variable and restricts the total order:

```text
(pi_(q,0))_*eta_d^tau=eta_(d-1)^(tau without q).        (2.1)
```

Define the uniform-order mixture

```text
bar eta_d=(1/d!) sum_(tau in S_d) eta_d^tau.            (2.2)
```

Then:

* `bar eta_d` is invariant in law under every axis permutation;
* every zero face has law `bar eta_(d-1)`;
* every axis line has law `lambda`;
* the open core has its iid cell law, since every ordered component has the
  same iid open-core marginal.

The uniform total orders are coherent under deletion, so (2.2) even gives
a projective exchangeable random-order hierarchy.  These statements are
exact.  Proper-product slabs are not.

## 3. The common-order covariance

Fix an axis `q` and a proper set `J` of at least two roles.  Even restrict
temporarily to those order components in which `q` is the distinguished
product-slab direction.  Conditional on the remaining order `sigma`, the
`J` slabs have law

```text
(eta_(d-1)^sigma)^(tensor J).                           (3.1)
```

Averaging the common order label therefore gives

```text
theta_(q,J)=E_sigma[(eta_(d-1)^sigma)^(tensor J)],      (3.2)
```

whereas product slabs with marginal `bar eta_(d-1)` require

```text
(bar eta_(d-1))^(tensor J)
 =(E_sigma eta_(d-1)^sigma)^(tensor J).                 (3.3)
```

For two roles and one bounded test `F`, put

```text
a_sigma=int F d eta_(d-1)^sigma.                       (3.4)
```

The difference between (3.2) and (3.3), tested by `F tensor F`, is

```text
E_sigma a_sigma^2-(E_sigma a_sigma)^2
 =Var_sigma(a_sigma).                                  (3.5)
```

Thus a shared random order disappears from proper marginals only after one
proves that all ordered lower-depth laws agree on every test.  That is
exactly the missing interchange of nested limits.  Moreover, (2.2) also
contains components in which `q` is not the product direction; their slab
law is not controlled even conditionally.

Sampling an independent `sigma` in each slab changes (3.2) into (3.3), but
then different innermost roles use different pairings of axes with scales.
At a cell `u`, the role-`a` time becomes

```text
p_a(m_inner)+sum_q p_(u_(sigma_a(q)))(m_q),            (3.6)
```

with a role-dependent `sigma_a`.  The `r` times in (3.6) are no longer one
common translate of `(p_a(m_inner))_a`.  Hence the axis line need not have
law `lambda`, and (3.6) is not the image of one common graph map.  Independent
order labels repair privacy precisely by discarding graph origin.

## 4. Finite exchangeable sampling of scales

Let `B_N` be a finite batch of scale indices and sample
`M_1,...,M_d` uniformly without replacement.  Put

```text
xi_(d,N)=E[kappa_(M_1,...,M_d)].                        (4.1)
```

This law is exactly axis exchangeable.  Deleting one sampled coordinate
leaves the uniform sample without replacement of size `d-1`, so

```text
(pi_(q,0))_*xi_(d,N)=xi_(d-1,N).                       (4.2)
```

The recursion is only an averaged moving-source identity.  If
`xi_(d,N)^(-m)` denotes the size-`d` average from `B_N minus {m}`, then

```text
xi_(d+1,N)
 =1/|B_N| sum_(m in B_N)
      (Gamma_m^(d))_*xi_(d,N)^(-m).                    (4.3)
```

The total-variation difference between `xi_(d,N)^(-m)` and
`xi_(d,N)` is `O(d/|B_N|)` for the sampling labels.  This does not justify
replacing the moving source by a weak limit inside `(Gamma_m)_*`: the
pulled-back test depends on `m`.  Even after that replacement, (4.3) is a
convex average of graph joinings, not one graph joining.

The same common-label covariance appears in proper slabs.  Conditional on
the other sampled scales `M'`, lower-order mixing can make the selected
slabs approximately product with common marginal `kappa_(M')`.  Averaging
gives

```text
E_(M')[(kappa_(M'))^(tensor J)],                        (4.4)
```

not

```text
(E_(M') kappa_(M'))^(tensor J).                         (4.5)
```

The difference is again covariance of the moving complete-slab law.
Eliminating it requires concentration of `kappa_(M')` around one fixed law,
uniformly over the batch.  A subsequence can freeze one nested order; it
does not make all order types coincide.

### 4.1 Ramsey thinning and the rate-free cross term

For a fixed choice of the other scales and fixed slab tests, letting the
distinguished scale tend to infinity does give proper-slab factorization
by mixing at orders below `r`.  A recursive thinning can therefore make a
new largest scale good relative to every previously named finite tuple.
What is needed in (4.4), however, is small oscillation of the complete
moving law over *all* order types in a large exchangeable batch.

Pointwise vanishing in every coordinate does not supply a square-average
rate.  The scalar symmetric kernel which is one on disjoint finite blocks
`B_k times B_k` and zero elsewhere has every fixed row tending to zero,
while its square averages at the endpoints of rapidly growing blocks tend
to one.  Ramsey can select one point per block and kill this kernel, but
then it selects one order-sensitive sparse regime; it does not retain the
exchangeable batch barycenter.  This is the scalar form of the missing
uniform moving-test estimate.

### 4.2 Why a Ramsey spreading model is not automatically exchangeable

One can color every finite increasing set of scale indices by finitely many
cube correlations and use Ramsey plus a countable diagonal argument.  The
resulting limit is invariant under increasing injections of the **axis
order**.  This is an ordered-indiscernible, or spreadable, cubical array.
It need not be invariant under finite permutations of axes.

The classical theorem that a spreadable sequence of standard-Borel-valued
random variables is exchangeable cannot be applied by calling each scale
an axis variable.  A cube cell is a joint relation of several axes; there
is no fixed standard row state containing all of its future incidences.
For relational arrays, order-spreadability is strictly weaker.  The
deterministic directed array

```text
D_(ij)=1_(i<j)                                         (4.6)
```

is invariant under every increasing injection of `N` and is not invariant
under the transposition of `i,j`.  Ordered limits of (1.1) can retain the
same kind of orientation tag.  Packaging one axis together with its entire
future row makes the state depend on the cutoff and reintroduces precisely
the moving full-row observable.

Ramsey thinning can therefore stabilize every permutation **type** at
once, but it produces a vector of up to `d!` limiting laws.  It does not
prove that the entries of this vector agree.  Uniformly randomizing the
types returns to the common-order covariance (3.5).

## 5. Failure of ordinary de-averaging

Suppose an averaged hierarchy has a desired correlation vector.  A convex
average of signed vectors need not be approximated by any constituent:
the average of `+1` and `-1` is zero although neither value is near zero.
Consequently (2.2) or (4.3) cannot be converted to one ordinary sequence
of graph tuples merely by choosing a favorable summand.

Nonnegative squared errors would permit such a choice only after proving
that their average tends to zero.  For permutation symmetry, that squared
error is precisely an order-variance such as (3.5).  For fixed-source
dynamic origin it contains the moving-test difference

```text
int Phi(Gamma_m z) d xi_(d,N)(z)
 -int Phi(Gamma_m z) d bar eta_d(z).                   (5.1)
```

Weak convergence of `xi_(d,N)` to `bar eta_d` does not control (5.1)
because `Phi o Gamma_m` moves with `m`.  Proving that (3.5) and (5.1)
vanish is not a bookkeeping refinement; it is the missing symmetric versus
dynamic compatibility theorem.

Uniform random insertion makes the same point in order language.  To keep
the new axis exchangeable, its rank among the preceding `d` axes must be
uniform.  Only the outermost insertion is the R-109 fixed-source limit.
Insertion at rank `k` requires moving the new limit past `k` already-taken
limits.  The missing summands are literal cross-limit interchanges.

## 6. Bessel audit: simultaneous symmetry is insufficient

Assume, even more strongly, that an axis-exchangeable projective hierarchy
with proper-product slabs and a compatible channel has somehow been built.
Let `R_sigma` be the unitary induced by an axis permutation.  Channel
equivariance has the simultaneous form

```text
C R_sigma=R_sigma^(tensor s) C.                         (6.1)
```

If `sigma_d` sends the cell of layer `d` to one fixed cell, then

```text
R_(sigma_d)e_d=e_fixed,
R_(sigma_d)^(tensor s)v_d=v_fixed.                      (6.2)
```

Both sides move.  Equation (6.1) merely turns the diagonal family
`<Ce_d,v_d>=rho` into the same single coefficient.  It does not give
`<Ce_d,v_fixed>=rho` for orthogonal `e_d`, so Bessel does not apply.

This is not a technical weakness.  On countably many iid site labels `u`,
take independent noisy-parity private channels and write

```text
C e_u=rho v_u.                                         (6.3)
```

The two families are orthonormal and the channel is equivariant under every
simultaneous finite permutation of the site labels.  It is the identity
matrix times `rho` between two copies of `ell^2`, and is a positive
stationary mixing probability model.  Thus full simultaneous permutation
symmetry coexists with (0.1).

A Bessel contradiction would require a **remote-only** symmetry `Q_d`
satisfying

```text
C e_d paired with Q_d^(tensor s)v_d=rho,
Q_d^(tensor s)v_d=v_fixed,
Q_d does not move e_d.                                  (6.4)
```

Independent remote reindexing is not a symmetry of a matched line: it
changes the remote cell but not the root cell.  Formula (3.6) is its
finite-grid time ledger.  Deriving (6.4) from graph powers would already
annihilate the sitewise model's local defect and is a genuinely stronger
origin theorem than axis exchangeability.

## 7. Quantifier audit and strongest conclusion

1. Finite permutation mixtures and finite scale batches are labeled as
   convex averages.  They are never called ordinary off-diagonal limits.
2. Without-replacement sampling is exactly projective at fixed batch size,
   but the fixed-source recursion is (4.3), with a moving conditional
   source.
3. Proper-slab factorization conditional on a scale order is not silently
   upgraded to unconditional factorization; (3.5) records the missing
   covariance.
4. A Ramsey or Følner density conclusion would still need de-averaging for
   the arbitrary original separated sequence.  Signed cancellation is not
   enough.
5. Pointwise common-scale symmetry has literal cell collisions; symmetry
   in distribution avoids collisions but retains the common order label.
6. Even ideal simultaneous axis symmetry does not align only the tensor
   witnesses.  The missing action is remote-only and is absent from the
   one-orbit sum grid.

The strongest exact constructions are therefore (2.2) and (4.1): they
give axis symmetry and projective zero faces.  Their exact failed terms are
the common-order covariance (3.5), the moving-source graph term (5.1), and
the simultaneous-versus-remote-only symmetry distinction (6.1)--(6.4).
