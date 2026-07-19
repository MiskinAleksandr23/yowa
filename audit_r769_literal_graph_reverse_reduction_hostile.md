# Independent hostile audit of R-769D literal-graph reverse reduction

## 0. Verdict

The frozen R-769D primary is **ACCEPTED at its stated negative scope**, with
one essential quantifier qualification recorded below.  For a fixed
diagonally invariant joining `kappa` with product proper marginals and a
fixed nonzero bounded centered multiplier `d`, the unrestricted statement is
exact:

```text
kappa nonproduct
 <=> V_kappa P_top !=0
 <=> K_d=P_0M_dV_kappa P_top is noncompact
 <=> some bounded weakly-null x_n,h_n have
       limsup |<x_n,K_dh_n>|>0.                    (0.1)
```

The witness in the last line is allowed to depend on `K_d`; it is not a
fixed-color physical root orbit.  For the canonical remote orbit
`h_n=mathcal R^[k_n]h`, every root of the restricted form
`x_n=U^[k_n]y` instead gives a coefficient tending to zero.  The signs,
projections, and mixing argument in the primary are correct.

The physical converse has a different order of quantifiers.  Its incidence,
occurrence colors, side multiplier, and all finite offsets must be frozen
before the active row moves; the remote vector must be the centered tensor
of the `r-1` split-quadratic edge payloads of one surjective loopless
incidence map.  Under that inherited R-766--R-768 meaning of **permitted**,
the primary proves only

```text
some permitted coefficient does not decay
 -> K_d noncompact -> kappa nonproduct.            (0.2)
```

The reverse implication is precisely the newly named
`G_reverse-incidence-norming` and remains **OPEN**.  Consequently the word
"equivalent" in R-769D is valid for the unrestricted Hilbert-space gate and
valid for the physical gate only conditionally on proving that new lemma.
The primary states both limitations explicitly and never registers the
conditional arrow as a theorem.

The parity calculation is also correctly retyped.  It supplies a
nonproduct invariant joining for which the unrestricted special-coboundary
stress survives, but every exact surjective loopless split-quadratic
incidence payload is annihilated asymptotically when `r>=5`.  The parity
joining is not a literal separated graph cluster of its Bernoulli marginal.
Thus it proves strictness of the two dictionaries in the abstract joining
class, not a counterexample to the origin-sensitive gate.

Finite-row pullback multiplicativity gives neither norm convergence on the
fixed product Hilbert space nor a common/finite-rank packet for moving
branch tails.  The primary's corresponding no-arrow is justified.

No nonproduct literal graph cluster, no counterexample, and no proof of
multiple mixing is contained in R-769D.

The audited frozen primary is

```text
r769_literal_graph_reverse_reduction_attack.md
  b53fb6f3644fcedcca3f168e4e729444e64ccf9fef3f6ac5261b65d1b5ca1deb
verify_r769_literal_graph_reverse_reduction_attack.py
  53a4a02b203b88126ece712cd7a276192a1a2e97c0ff3b022f78560b999581ed
literal_graph_reverse_reduction_attack_r769.sha256
  3040a35a037b94eb6be77be553b5a1ac4edfc9ab01f2d1dffc698f338f2c386f
```

---

## 1. Unrestricted noncompactness: exact quantifiers

Fix `kappa` and `d` first, where

```text
0!=d in L_infinity(mu) intersect L2_0(mu),
V=V_kappa P_top,
K_d=P_0M_dV,
mathcal R=U_0^[tensor(r-1)].                       (1.1)
```

Product proper marginals leave only the full centered tensor as a possible
defect, so

```text
kappa=mu^[r] iff V=0.                              (1.2)
```

If `Vh=v!=0`, choose any integers `k_n` with `|k_n|->infinity` and put

```text
h_n=mathcal R^[k_n]h.                              (1.3)
```

The remote top representation is mixing, hence `h_n->0` weakly.  The
intertwining relation gives `Vh_n=U^[k_n]v`, and therefore

```text
||K_dh_n||_2^2
 =int |d|^2 U^[k_n]|v|^2 dmu
  -|int d U^[k_n]v dmu|^2
 ->||d||_2^2||v||_2^2>0.                          (1.4)
```

The first limit follows by truncating `|v|^2 in L1`; the second is the
ordinary mixing coefficient.  Thus `K_d` is noncompact.  Conversely `V=0`
makes `K_d=0`; equivalently, the R-766 compactness-collapse result gives
the same equivalence directly.

After (1.3) is chosen, define

```text
x_n=K_dh_n/||K_dh_n||_2.                           (1.5)
```

A bounded operator preserves weak convergence and the denominator has a
positive limit, so `x_n->0` weakly and

```text
<x_n,K_dh_n>=||K_dh_n||_2.                         (1.6)
```

This proves the last equivalence in (0.1).  Conversely, compactness of
`K_d` makes `||K_dh_n||_2->0` for every bounded weakly-null `h_n`, so every
such scalar vanishes.  Notice the quantifier order:

```text
for each nonproduct kappa and fixed nonzero d,
there exist h, k_n, and then x_n defined from K_d. (1.7)
```

Nothing in (1.7) says that `x_n` is an orbit of one color, or that `h_n`
comes from a finite incidence dictionary.

---

## 2. The canonical co-moving root really decays

Let `y in L2_0(mu)` be fixed.  Since the first vector is centered, `P_0`
may be deleted inside its pairing.  For (1.3),

```text
<U^[k_n]y,K_dmathcal R^[k_n]h>
 =int d U^[k_n](conjugate(y)v)dmu.                 (2.1)
```

Here `conjugate(y)v in L1`.  Approximate it in `L1` by bounded functions,
apply mixing, and use `int d dmu=0`; (2.1) tends to zero.  This is uniform
only over norm-precompact sets of desynchronized payloads.  It does not
apply to a branch-adaptive sequence whose desynchronized tail escapes in
norm.

The unrestricted root (1.5) has the modulated form

```text
P_0[d U^[k_n]v]/||P_0[dU^[k_n]v]||_2,             (2.2)
```

and generally is not `U^[k_n]y` for one fixed `y`.  Hence the primary has
not derived a contradiction between (1.6) and (2.1); it has located the
precise loss of physical typing.

---

## 3. Audit of the permitted split-quadratic family

The physical phrase must be read with all inherited tags.  Let
`O=[r] times {0,1}` be the occurrence set, let `A` pair the two occurrences
belonging to each graph coordinate, and let

```text
theta:O->[r]
```

be one fixed surjective loopless incidence map.  Choose one distinguished
edge `a_*`.  With fixed bounded centered occurrence colors and fixed finite
offsets absorbed into those colors, every remote edge has the form

```text
g_(a,n)=
 U^[q_(theta(a,0))(n)]f_(a,0)
 U^[q_(theta(a,1))(n)]f_(a,1),

h_n=tensor_(a!=a_*)[g_(a,n)-int g_(a,n)dmu].       (3.1)
```

The active row satisfies all required pairwise gap escape.  The physical
root is one fixed-color orbit `x_n=U^[q_w(n)]y`; in the side-corner branch
the multiplier is the fixed special coboundary
`d=U^Lf-U^Rf`, with its occurrence and outer-history provenance retained.
Singleton and telescoped root-cycle charts impose their additional inherited
incidence tags.  None of these data may be selected after seeing `n`.

For this family, compactness would imply coefficient decay because `h_n`
is bounded and weakly null.  Therefore a nondecaying permitted coefficient
proves `K_d` noncompact and hence proves `kappa` nonproduct.  This is (0.2).

The converse assertion has the exact logical form

```text
for every nonproduct literal graph cluster kappa,
there exist one permitted frozen incidence package and one legal
separated active row for which the associated coefficient has
nonzero limsup.                                    (3.2)
```

Equation (3.2) is `G_reverse-incidence-norming`.  It is not obtained from
the arbitrary vector (1.5), from finite-row multiplicativity, or from
post-test diagonal tracking.  The primary's use of “same-cluster reverse
equivalence” is therefore a name for the open implication (3.2), not a
proved equivalence.  Any later invocation must carry the full typing above;
weakening “permitted” to an arbitrary weak-null remote tensor would silently
replace (3.2) by the already proved unrestricted statement.

---

## 4. Typed parity annihilation

For the coordinatewise Bernoulli parity joining,

```text
z_0(k)=product_(a=1)^(r-1)z_a(k),                 (4.1)
```

the conditional Fourier rule is

```text
V_par(tensor_(a=1)^(r-1)chi_(A_a))
 =chi_A if A_1=...=A_(r-1)=A,
 =0 otherwise.                                    (4.2)
```

For finite-cylinder colors, make the active `Q`-windows disjoint.  Every
Walsh monomial in a remote edge factor in (3.1) has a nonempty component in
each of that edge's two endpoint windows: centeredness removes the empty
character and looplessness plus window separation prevents cancellation
between endpoints.  If all `r-1` remote supports in (4.2) were equal, all
remote edges would have the same unordered endpoint pair.  Adding the two
endpoints of the distinguished edge would make the whole incidence use at
most four `Q` labels.  This contradicts surjectivity when `r>=5`.

Thus `V_par h_n=0` eventually for cylinder colors.  Centered bounded
cylinder conditional expectations approximate each fixed occurrence color
in `L2`; bounded-product and tensor telescoping are uniform in the shifts,
and `V_par` is a contraction.  Hence

```text
||V_par h_n||_2->0                                (4.3)
```

for arbitrary bounded centered occurrence colors.  Since the root and
multiplier have fixed norms, every coefficient built from (3.1) tends to
zero.

On the other hand, the repeated-support tensor

```text
h_n=tensor_(a=1)^(r-1)chi_({L,q_n})               (4.4)
```

survives (4.2) and gives the R-768 unrestricted coefficient one.  It cannot
be (3.1): equality of all remote endpoint supports would violate the same
surjectivity count.  This proves a genuine dictionary separation for
abstract invariant joinings.  Because the Bernoulli parity joining is not a
literal graph cluster, it proves neither direction of the unresolved
origin-sensitive theorem.

---

## 5. Literal graph multiplicativity and moving tests

For one finite graph row, the pullback

```text
V_m^alg(tensor_(a>0)h_a)
 =product_(a>0)U^[s_a(m)]h_a                      (5.1)
```

is multiplicative and isometric for the **actual moving remote marginal**.
Its domain norm is not the norm of the limiting product Hilbert space.
Graph convergence supplies matrix-coefficient convergence for each fixed
test, but no uniformity over branch-adaptive tests.

The typewriter identity `U^n chi_0->0` weakly while
`(U^n chi_0)^2=1` verifies that multiplication is not WOT-continuous.
Consequently one cannot pass a product of two moving conditional limits, a
Gram matrix, or a common low-rank tail packet through fixed-test graph
convergence.  A post-test diagonal can track any already selected finite
branch family, but that selection order is the opposite of the uniform
outer-history statement needed for `G_reverse-incidence-norming`.

The norm-precompact conditional lemma in the primary is correct: after
desynchronizing by the root shift, norm precompactness gives a finite
`L1` net and therefore uniform mixing.  The physical tails have no proved
norm-precompactness or finite-rank substitute.

---

## 6. Final audit ledger

```text
nonproduct kappa with product proper marginals
 -> K_d noncompact for every fixed nonzero bounded d;          PROVED

K_d noncompact
 -> an unrestricted weak--weak nondecaying scalar;             PROVED

canonical remote orbit + co-moving fixed-color root
 -> scalar decays;                                             PROVED

permitted split-quadratic scalar does not decay
 -> same kappa is nonproduct;                                  PROVED

same kappa nonproduct
 -> some permitted split-quadratic scalar does not decay;      OPEN as
                                      G_reverse-incidence-norming

parity unrestricted stress
 -> physical incidence stress;                                FALSE for
                                  surjective loopless r>=5 syntax

literal finite-row multiplicativity
 -> common/norm-precompact outer packet;                        NO ARROW.
```

Accordingly R-769D is a valid barrier and reverse-reduction audit.  It does
not close `G_PG-synchronized-root`, and it does not reduce the remaining
theorem to ordinary operator noncompactness alone.
