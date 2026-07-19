# Hostile audit of R-813: finite-color cluster ergodicity reduction

## 0. Verdict

**PASS / GATE OPEN.**  The frozen R-813 report, checker, and manifest have
their advertised hashes.  The universal quantifiers in `E_r <=> WM_r`, the
same-time Cartesian graph construction, the minimax order, the spectral
self-convolution formula, and the independent/synchronized replica ledger
are all correct.  The cycle, Ellis-square, dynamic-parity, and iid
noisy-parity examples remain within their stated scopes.

No primary repair is required.  R-813 proves a structural equivalence and
several no-go identities; it does not prove the literal cluster gate,
productness of ergodic clusters, multiple mixing, or a graph-origin
counterexample.

---

## 1. Universal product closure and `E_r <=> WM_r`

Let

```text
lambda_j=(T^(n_(1,j)),...,T^(n_(r,j)))_*mu ->lambda.
```

On the product source `S=T times T`, use exactly the same integer row:

```text
(x,y) -> ((T^(n_(1,j))x,T^(n_(1,j))y),...,
          (T^(n_(r,j))x,T^(n_(r,j))y)).            (1.1)
```

After rolewise regrouping, (1.1) is precisely `lambda_j tensor lambda_j`.
There is no independently chosen replica row and no changed graph time.
Product convergence on the fixed rectangle catalogue gives
`lambda_j tensor lambda_j ->lambda tensor lambda`.

If a strict role face of `lambda` is `mu^J`, the corresponding regrouped
face of the square is

```text
mu^J tensor mu^J=(mu tensor mu)^J.                 (1.2)
```

Pairwise time separation is unchanged, and `T times T` is mixing.  Thus
the Cartesian square belongs to `C_r^pf(T times T)` exactly as claimed.

The forward implication in Theorem 2.2 needs the universal quantifier:
assume `E_r` for **every** mixing transformation, apply it to the different
mixing source `T times T`, and conclude that `lambda tensor lambda` is
ergodic.  This is the standard criterion that `lambda` is weakly mixing.
Conversely weak mixing implies ergodicity for each member.  Hence

```text
universal E_r over the product-closed class
 <=> universal WM_r.                              (1.3)
```

Ergodicity for one isolated source, without permission to apply the same
theorem to its product source, would not imply weak mixing.  R-813 states
this caveat explicitly.  Nor does (1.3) imply that an ergodic or weakly
mixing qualifying cluster is product.

---

## 2. The finite-weight minimax order

For a fixed finitely supported probability `nu`, expansion of

```text
||sum_k nu(k)U_T^k H_j||_2^2                       (2.1)
```

uses only finitely many fixed-lag rectangle correlations.  Therefore graph
convergence may be applied with `nu` frozen and gives the cluster norm.
Taking the infimum only afterward is legal:

```text
inf_nu lim_j ||A_nu^T H_j||_2^2
 =inf_nu ||A_nu^W(h-lambda(h))||_2^2
 =||P_inv(h-lambda(h))||_2^2=beta.                (2.2)
```

The last equality is the least-norm point of the closed convex orbit hull;
ordinary consecutive Cesaro weights already attain its infimum.

For each fixed `j`, however, `H_j` is centered in the ergodic mixing source.
Its invariant projection is zero, so row-dependent finite Cesaro weights
give

```text
inf_nu ||A_nu^T H_j||_2^2=0.                       (2.3)
```

Consequently the second quantity in R-813 is actually zero for every `j`,
not merely along a subsequence.  The displayed minimax gap is exact.  The
report never exchanges `inf_nu` with `lim_j`; it identifies that exchange
as the missing uniform Blum--Hanson theorem.

---

## 3. Conjugate self-convolution

With the Fourier convention of R-813, the conjugate vector has reflected
spectral measure `check(sigma_j)`.  Therefore

```text
K_j=H_j tensor conjugate(H_j)
```

has spectral measure

```text
tau_j=sigma_j*check(sigma_j),
hat(tau_j)(k)=|hat(sigma_j)(k)|^2.                 (3.1)
```

Convolution of bounded finite measures is weakly continuous on the compact
circle.  Hence `sigma_j=>sigma` implies
`tau_j=>sigma*check(sigma)`.

The identity atom is computed exactly by the diagonal `z=w`:

```text
(sigma*check(sigma))({1})
 =sum_(z an atom of sigma) sigma({z})sigma({z})
 =sum_z sigma({z})^2
 >=sigma({1})^2=beta^2.                           (3.2)
```

This holds for arbitrary finite positive spectral measures, not only
probabilities.  Since every prelimit `sigma_j` is Rajchman,
`|hat(sigma_j)(k)|^2->0`; thus every `tau_j` is also Rajchman and atomless.
There is no contradiction: weak limits of these moving continuous measures
can acquire the atom (3.2).  Self-convolution preserves the obstruction
rather than smoothing it.

---

## 4. Independent and synchronized replicas

The independent product is

```text
lambda tensor lambda
 =integral lambda_omega tensor lambda_(omega')
          dtheta(omega)dtheta(omega'),             (4.1)
```

and is licensed by the literal same-time construction in Section 1.  It
uses independent component labels.

The synchronized relative square is

```text
eta=integral lambda_omega tensor lambda_omega dtheta(omega). (4.2)
```

It has equal component labels.  Because every component has the same
strict face `mu^J`, its regrouped strict faces are still product.  This
typing fact does not give literal graph origin for (4.2).

For

```text
rho_(j,d)=(Gamma_j,Gamma_j o T^d)_*mu,
```

the two orders are different:

```text
fixed d, then j, then Cesaro d
 -> eta;

fixed j, then d->infinity, then j
 -> lambda tensor lambda.                          (4.3)
```

The first line uses mean ergodicity in the limiting joining and synchronizes
its invariant component.  The second uses mixing of each finite graph row,
which is isomorphic to the source, and makes the replicas independent.
R-813 never identifies these limits.

Slow diagonal selection from the first order can yield an ordinary
unweighted `2r`-time covariance, as R-461 proves.  At arity `2r`, either
complete `r`-row is already a nonproduct proper marginal.  Rolewise pairing
would put the finite row over the moving base `(Id,T^d)_*mu`; replacing
that base by `mu tensor mu` against the simultaneously moving row is exactly
the forbidden exchange.  Thus synchronized `Q^*Q`-type replicas are not
silently promoted to same-time product-source graph clusters.

---

## 5. Reroots, cycles, and the Ellis square

Fixed reroots, fixed role permutations, and fixed rolewise translations
preserve literal power origin and merely transport the invariant algebra.
Finite averaging can cancel one chosen representation of a witness, but
the unaveraged transported witness remains.  No hypothesis forces the
invariant algebra into the trivial representation of the finite cycle.

The elementary finite-cycle stress is correctly interpreted: a nontrivial
cycle is ergodic, while its Cartesian square has the invariant coordinate
difference and is not ergodic.  It checks the distinction between
ergodicity and weak mixing; it is not offered as a mixing graph cluster.

R-111's ordered directional operation has

```text
P Delta=lambda,
P^2 Delta=mu^r.                                    (5.1)
```

This does not force the invariant variance of `lambda` to vanish.  The
second application of `P` is an ordered outer/inner graph limit, whereas
`beta(lambda)` is an infimum over unbounded orbit averages after the first
limit.  Finite colors make every fixed average continuous, not the
infinite infimum.  R-813 therefore uses the Ellis square only as a scope
audit and does not claim joint continuity.

---

## 6. Ambient firewalls

All three ambient examples are correctly tagged.

1. Commuting Bernoulli centralizer graphs can converge from mixing graph
   systems to a nonergodic finite-color mixture, but the graph maps are not
   powers of the one generator.
2. Dynamic parity gives fixed finite colors, product strict process faces,
   and a centered invariant full-top secret, but is not a separated power-
   graph cluster.
3. For `0<delta<1`, the one-time law with density

   ```text
   1+delta product_i x_i
   ```

   relative to independent fair signs has every strict marginal product,
   nonzero top moment `delta`, and full support.  Taking this law iid in
   time gives a Bernoulli, hence mixing and weakly mixing, nonproduct
   joining.  It proves that weak mixing plus proper product faces does not
   imply productness in the ambient joining category.  It is not claimed
   to have literal separated power origin.

Realizing either parity example as a literal qualifying cluster would be
theorem-strength.  The report explicitly refuses that inference and makes
no negative graph counterexample claim.

---

## 7. Audit ledger

```text
primary hashes and primary checker;                         PASS
same-time Cartesian graph closure;                          PASS
universal E_r <=> WM_r quantifiers;                         PASS
finite-weight minimax order;                                PASS
spectral self-convolution and atom beta^2;                  PASS
independent versus synchronized double limit;               PASS
complete-row/moving-base scope;                             PASS
reroot/cycle/Ellis scope;                                   PASS
dynamic and iid noisy-parity scope;                         PASS

G_finite-color-off-diagonal-cluster-ergodicity;             OPEN
WM_r -> productness / multiple mixing;                      NOT PROVED
material flaw requiring primary repair;                    NONE.
```

## Frozen primary bundle

```text
r813_finite_color_cluster_ergodicity_direct_attack.md
verify_r813_finite_color_cluster_ergodicity_direct_attack.py
finite_color_cluster_ergodicity_direct_attack_r813.sha256
```
