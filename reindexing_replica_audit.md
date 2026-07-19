# Independent audit of R-108: the fixed-anchor replica extraction

## 1. Verdict and exact scope

The fixed-point lemma `(A_F)^{Sym(N)}=D` and the fixed-anchor replica
extraction in Theorem 4.1 survive the audit.  The latter is an ordinary
subsequence theorem, not a Cesaro conclusion: the Cesaro averages occur only
in the proof that the directing measure of a Ramsey spreading limit is a
point mass.  A tail-uniform Ramsey extraction then gives ordinary convergence
for consecutive far-out replicas.

Two details which were implicit in the first version of R-108 are essential.

1. The Ramsey colouring must contain a countable `L^2(mu)`-dense family of
   anchor tests, as well as a countable convergence-determining family of row
   tests.  This makes the limiting spreadability conditional over the actual
   fixed anchor, rather than merely unconditional.
2. The Banach--Saks extraction must be hereditary: every further subsequence
   has the same strong Cesaro limit.  This property is preserved by the later
   Ramsey thinning.

Neither point adds a hypothesis.  Standardness makes `L^2(X,mu)` separable,
and the finite symbolic row space is compact metrizable.

The theorem does **not** say that all reindexings have the iid coupling.  It
selects one countable coherent family of reindexings with that coupling.  It
also does not say that the within-row kernel `eta_x` is product.

## 2. Audited abstract statement

Let `(X,B,mu)` be a standard probability space, let `E` be compact metrizable,
and let `Z_n:X->E` be measurable.  Suppose that, for every `phi` in a fixed
countable uniformly dense real subalgebra `Phi` of `C(E)`,

```text
phi(Z_n) -> q_phi weakly in L^2(mu).                         (2.1)
```

Assume in addition that each `Z_n` carries finitely many integer marks and
that every mark in row `n` escapes every fixed integer.  Then there is an
increasing sequence of row indices `m_j` with any prescribed finite
gliding-hump separations between distinct selected rows, and there is a
measurable kernel `x->eta_x in Prob(E)`, characterized by

```text
int phi d eta_x=q_phi(x),                                     (2.2)
```

such that, for every fixed `k`,

```text
Law(x,Z_(m_(n+1))(x),...,Z_(m_(n+k))(x))
 -> int mu(dx) delta_x tensor eta_x^tensor(k)                  (2.3)
```

as an ordinary limit `n->infinity`.  Convergence means convergence against
every bounded anchor test and every continuous finite-row test.  It is enough
to establish it first on countable dense test families.

R-108 applies this with `E=Y^s` and `Z_n=R_n`.  Its least-order argument gives
all the additional proper-face, barycentre, and equivariance identities of
`eta_x`; none of those identities is used to manufacture iid replicas.

## 3. Hereditary Hilbert-space extraction

Enumerate a real convergence-determining algebra as
`Phi={phi_1,phi_2,...}` and put

```text
f_n^ell=phi_ell(Z_n)-q_(phi_ell) in L^2(mu).                   (3.1)
```

These sequences are weakly null and uniformly bounded for each `ell`.  Choose
positive weights `c_ell` so rapidly decreasing that

```text
g_n=(c_ell f_n^ell)_ell
```

is a bounded weakly-null sequence in the Hilbert direct sum
`H=direct_sum_ell L^2(mu)`.  Coordinatewise weak convergence plus the uniform
tail bound proves weak convergence in `H`.

Inductively select `m_j`.  Having selected `m_1,...,m_(j-1)`, weak nullity
allows `m_j` to be taken so large that

```text
|<g_(m_j),g_(m_i)>_H| <=2^(-j)             (i<j).              (3.2)
```

At the same stage impose the finitely many gliding-hump inequalities on the
integer marks.  They can be imposed because each mark of a new row escapes
each of the finitely many already selected integer values.

For every further subsequence `j_1<j_2<...`, boundedness and (3.2) give

```text
||N^-1 sum_(a=1)^N g_(m_(j_a))||_H^2
 <= C/N + (2/N^2)sum_(1<=a<b<=N)2^(-j_b) ->0.                 (3.3)
```

Consequently, for every `ell` and every further subsequence,

```text
N^-1 sum_(a=1)^N phi_ell(Z_(m_(j_a))) ->q_(phi_ell)
strongly in L^2(mu).                                           (3.4)
```

This proves the exact hereditary Banach--Saks assertion needed later.  There
is one subsequence for the whole countable family; no diagonal family of
incompatible subsequences is being used.

## 4. Tail-uniform Ramsey extraction with the anchor retained

Choose a countable real algebra `B_0` of bounded functions dense in
`L^2(X,mu)`.  For each `k`, encode the law

```text
Law(x,Z_(m_(j_1)),...,Z_(m_(j_k))),       j_1<...<j_k,          (4.1)
```

by all moments

```text
int b(x) product_(a=1)^k phi_a(Z_(m_(j_a))(x)) dmu(x),          (4.2)
```

where `b in B_0` and `phi_a in Phi`.  The moment vectors lie in a compact
metrizable product of bounded intervals.  The compact infinite Ramsey
lemma gives a further subsequence for which, simultaneously for every `k`,
the vectors (4.2) converge to a common limit whenever `j_1->infinity`.

For completeness, this version of the Ramsey lemma follows by colouring
`[N]^k` with a finite `epsilon`-net of the compact target, applying the
ordinary infinite Ramsey theorem, repeating over `epsilon=1,1/2,...` and
`k=1,2,...`, and taking a diagonal nested subsequence.  Its tail after the
`N`th diagonal choice lies in the `N`th homogeneous set.  Thus the conclusion
is tail-uniform; it is not merely convergence along one chosen sequence of
`k`-tuples.

The limiting finite-dimensional laws are consistent and define a law
`Lambda` on `X times E^N`.  It is invariant under every increasing injection
of the `E`-coordinate labels while fixing `x`.  After disintegration

```text
Lambda=int mu(dx) delta_x tensor Lambda_x,                      (4.3)
```

uniqueness of disintegration and the countability of finite-coordinate
order embeddings show that `Lambda_x` is spreadable for almost every `x`.
The conditional
Ryll--Nardzewski/de Finetti theorem therefore gives a measurable kernel

```text
x -> kappa_x in Prob(Prob(E))
```

such that

```text
Lambda_x=int eta^tensor(infinity) d kappa_x(eta).               (4.4)
```

Measurability may be seen directly: under an exchangeable law the empirical
measure limit is a measurable `Prob(E)`-valued random variable, and `kappa_x`
is its conditional law given `x`.

## 5. Why the directing mixture is a point mass

Fix a real `phi in Phi`, write `z_j=phi(Z_(m_j))`, and let
`q=q_phi`.  The one-replica limit gives, for almost every `x`,

```text
int eta(phi)d kappa_x(eta)=q(x).                               (5.1)
```

Let `b in B_0` and `A_N=N^-1 sum_(j=1)^N z_j`.  Hereditary strong Cesaro
convergence gives `A_N->q` in `L^2`, and hence

```text
int b A_N^2 dmu ->int b q^2 dmu.                               (5.2)
```

The diagonal terms in the expansion of `A_N^2` are `O(1/N)`.  The
tail-uniform two-row Ramsey limit identifies the average of the off-diagonal
terms: pairs with their smaller index below a fixed `J` have density
`O(J/N)`, while all remaining pair moments are uniformly close to the
two-replica limiting moment.  Therefore

```text
int b(x)[int eta(phi)^2 d kappa_x(eta)]dmu(x)
 =int b(x)q(x)^2dmu(x).                                        (5.3)
```

Density of `B_0` implies the conditional identity

```text
int eta(phi)^2 d kappa_x(eta)=q(x)^2             a.e.           (5.4)
```

Together with (5.1), this says that the conditional variance of `eta(phi)`
is zero.  Intersecting the full-measure sets for the countable real family
`Phi` shows that, for almost every `x`, every measure in the support of
`kappa_x` has all the moments (2.2).  Since `Phi` determines probability
measures on `E`, there is a unique such measure `eta_x`, and

```text
kappa_x=delta_(eta_x).                                         (5.5)
```

This is the only use of Cesaro averages.  On the final Ramsey subsequence set

```text
sigma_a(n)=m_(n+a).                                             (5.6)
```

Tail-uniform Ramsey convergence now gives (2.3) as an ordinary limit for
each fixed `k`; the gliding-hump inequalities give full cross-replica
pairwise separation.  Approximation by `B_0` and `Phi`, with uniformly
bounded observables, extends the convergence from the countable test algebra
to all bounded anchor tests and continuous row tests.

## 6. Quantifier audit

* **One subsequence:** the Hilbert direct-sum extraction treats all row tests
  at once, and the nested Ramsey diagonal treats all finite replica numbers
  and all anchor/row tests at once.
* **Ordinary versus Cesaro:** (2.3) is an ordinary limit along the explicit
  deterministic reindexings (5.6).  Cesaro appears only in (3.4) and (5.2)
  to identify the already existing Ramsey limit.
* **Anchor:** the anchor remains the literal first coordinate `x`.  The
  countable dense anchor algebra in (4.2) ensures that conditional identities
  are identities over the full original sigma-algebra.
* **Separation:** gliding-hump selection uses absolute integer differences,
  so negative and interlaced times cause no change.  It separates every pair
  of marked times in every fixed finite collection of distinct replicas.
* **No uniform mixing:** only a subsequence of the originally bad rows is
  selected.  This is legitimate for analysing a fixed failure subsequence,
  but it gives no uniform conclusion over all separated tuples.
* **All measurable sets:** on a standard probability space choose an
  increasing countable family of finite partitions generating the completed
  probability algebra.  Perform the preceding countable extraction jointly.
  Symmetric-difference errors are invariant under every time shift, so the
  extension is uniform in all moving integer marks.

## 7. Attempted abstract countermodels

Three natural countertests do not violate the theorem.

1. A hidden-variable sunflower has a non-product `eta_x`, but its petals are
   already iid conditional on the hidden anchor; it realizes the theorem and
   shows why `eta_x` cannot be declared product.
2. A sequence with a nondegenerate exchangeable directing mixture survives
   Ramsey, but then its empirical averages converge to the random directing
   moment, not strongly to the fixed weak limit `q_phi`.  It violates the
   hereditary Banach--Saks conclusion and is removed by Section 3.
3. A sequence whose pair couplings oscillate can have the right one-row weak
   limit, but compact Ramsey selects a tail-uniform spreading coupling.  If
   that coupling retained a nondegenerate mixture, equation (5.3) would
   contradict strong Cesaro convergence.

Thus an abstract probability model satisfying (2.1), the hereditary
extraction, and the tail-uniform Ramsey conclusion cannot violate (2.3).
The noisy sunflower in R-108 remains the sharp model for the surviving
conclusion.

## 8. Audit of the other two components

For the fixed-point lemma, if `[(x_n)]` is fixed by every coordinate
permutation and `(x_n)` is not `L^2`-Cauchy, choose disjoint pairs
`p_j,q_j->infinity` with `||x_(p_j)-x_(q_j)||_2>=epsilon` and use the single
permutation swapping every pair.  Equality in the Frechet quotient would
force those differences to tend to zero, a contradiction.  A uniformly
`L^infinity`-bounded `L^2`-Cauchy sequence has an `L^infinity`-bounded limit,
so its class is constant.  The proof is valid.

The algebraic soft model was checked at the named-coordinate level.  The
condition `p|r=s+1` is exactly what makes every constant configuration obey
the star relation, so the affine twists preserve the compact group.  In the
dual localization, a named linear relation has coefficients
`c_(a,i)=c_(a,s)` and `c_0=sum_a c_(a,s)`; hence the claimed lower-face
independence and conditional iid row law follow.  The permutation fixed
algebra assertion is correctly read inside the sigma-algebra generated by
the origin and the named row processes.  The model has extra commuting
`Z^(infinity)` directions and therefore is not a counterexample for powers of
one `Z`-automorphism.

## 9. Final classification

R-108 is valid at the stated strength.  Its strongest new lemma is the
existence, after thinning a fixed bad sequence, of ordinary conditionally iid
replica limits over the literal anchor.  The exact unresolved step is still
top-channel vanishing for the within-row kernel.  The theorem does not prove
or assume that step, and the soft models show that it cannot follow from
conditional iid replication alone.
