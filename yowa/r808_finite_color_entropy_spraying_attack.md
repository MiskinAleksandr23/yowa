# R-808: finite colors turn spectral escape into a full-top cluster atom, but do not remove it

## 0. Verdict

**PARTIAL POSITIVE / OPEN.**  Frozen finite colors give a genuine uniform
Fejer lemma in an independent finite-cylinder model, and more generally
under a uniform alpha-mixing estimate for the frozen partition.  They do
not, by finite range, VC dimension, or ordinary qualitative mixing alone,
prove the literal R-803 cofinal gate.

There are three exact conclusions.

1. **Bernoulli cylinder spraying works.**  A product of fixed degree uses a
   uniformly bounded number of coordinate sites.  Its translate can
   correlate with itself only at a uniformly bounded difference set.  The
   centered Fejer energy is therefore `O(1/M)`, uniformly over all choices
   of the moving orbit positions.
2. **Finite range is not finite entropy.**  Even the orbit of one binary
   coordinate in a Bernoulli shift has infinite VC dimension and an
   infinite fixed-scale `L2` packing.  No finite-net argument follows from
   a finite palette.
3. **Fixed colors sharpen the general obstruction.**  If literal
   fixed-color rows have `||A_(M_j)H_j^0||_2>=delta`, then after passing to
   an ordinary weak limit of their graph joinings, the one fixed endpoint
   tensor has a nonzero invariant projection.  With proper-face graph
   separation, every strict face of that limit is product, so this
   invariant is a genuine full-top joining secret.  Conversely, such an
   invariant in a cofinal graph cluster reproduces the Fejer failure.

Thus the fixed-color version is equivalent to a precise cluster statement:
literal same-sequence off-diagonal clusters with all proper faces product
must have no invariant full-top component on the frozen finite algebra.
That is not a consequence of two-fold mixing.  A dynamic parity joining of
one Bernoulli mixing transformation has fixed binary colors, all strict
marginals product, and a centered invariant full-top character.  It is not
an off-diagonal graph cluster of the Bernoulli shift.  Realizing it, or an
analogue, as such a cluster would be exactly the missing theorem-strength
step rather than a generic entropy construction.

No one-transformation fixed-color graph counterexample is constructed.
No universal multiple-mixing theorem is proved.  R-799/R-801 still handle
only the crossed residual after the centered interchange, and the R-793
packet chronology remains separate.

---

## 1. Uniform spraying for frozen Bernoulli cylinders

Let `T` be a Bernoulli shift over a finite alphabet.  Freeze bounded cylinder
colors

```text
phi_1,...,phi_D,
phi_i measurable on a finite coordinate set S_i.   (1.1)
```

The degree `D`, the sets `S_i`, and the `L_infinity` bounds are fixed.  For
arbitrary orbit positions `n=(n_1,...,n_D)`, put

```text
H_n=product_(i=1)^D phi_i o T^(n_i),
H_n^0=H_n-int H_n dmu.                             (1.2)
```

The coordinate support is

```text
S(n)=union_i (S_i+n_i),
|S(n)|<=L:=sum_i |S_i|.                            (1.3)
```

If `k` is not in the difference set `S(n)-S(n)`, then `S(n)` and
`S(n)+k` are disjoint.  Bernoulli independence and centering give

```text
<T^kH_n^0,H_n^0>=0.                                (1.4)
```

There are at most `L^2` positive exceptional lags.  If
`||H_n^0||_2<=B`, the exact Fejer identity yields

```text
||A_MH_n^0||_2^2
 <=B^2/M + 2B^2 |(S(n)-S(n)) intersect [1,M)|/M
 <=B^2(1+2L^2)/M.                                 (1.5)
```

The bound is uniform in every moving position `n_i`.  A fixed finite sum of
polarized products is handled by replacing `S(n)` by the union of its
finitely many supports; the new `L` is still frozen.

Consequently the stronger norm-Fejer route in R-803 is proved for fixed
Bernoulli cylinder colors.  This is a genuine fixed-color, fixed-degree
lemma, not a moving-majority or moving-tower firewall.

The same proof has a quantitative alpha-mixing version.  Enlarge `B`, once
and for all, so that it bounds both `||H_n^0||_2` and `||H_n^0||_infinity`.
Let `alpha_P(R)` bound correlations of bounded functions of arbitrary frozen-
partition coordinate sets whose mutual distance exceeds `R`.  A lag is
`R`-bad only if

```text
|k-(s-t)|<=R for some s,t in S(n),                 (1.6)
```

so there are at most `L^2(2R+1)` bad positive lags.  With a harmless
universal normalization of `alpha_P`,

```text
sup_n ||A_MH_n^0||_2^2
 <=B^2[1+2L^2(2R+1)]/M + 8B^2 alpha_P(R).          (1.7)
```

First send `M->infinity` and then `R->infinity`.  Thus a uniform
alpha-mixing coefficient for the frozen finite process is another licensed
sufficient input.  Ordinary ergodic-theoretic mixing controls each fixed
pair of tests; it does not provide the supremum in `alpha_P(R)` over the
moving product catalogue.

### A structured Riesz contraction: only torsion can survive

There is a second genuine positive lemma for fixed-block models whose
multipliers have the form

```text
R_N(z)=product_(i=0)^(N-1) |(1+z^(g_i))/2|,
g_i=c_i q^i,   q>=2,   c_i in C,                  (1.8)
```

where `C` is a fixed finite set of nonzero integers.

**Lemma 1.2.** If `R_N(z)` has a nonzero limit, then `z` is a root of
unity.  Consequently `R_N(z)->0` for every nontorsion `z`; by dominated
convergence these structured fixed-block Riesz multipliers contract every
spectral measure with no torsion atoms.

Indeed, write `z=e^(2 pi i theta)`.  A positive infinite product forces

```text
distance(c_i q^i theta,Z)->0.                     (1.9)
```

Thus the expanding orbit `q^i theta mod 1` approaches the finite rational
set

```text
D_C={a/|c| mod 1: c in C, 0<=a<|c|}.              (1.10)
```

Choose `d_i in D_C` with `q^i theta-d_i->0` on the circle.  Because `D_C`
is finite and `q(q^i theta)=q^(i+1)theta`, for all sufficiently large `i`
the nearest finite states satisfy exactly

```text
d_(i+1)=q d_i mod 1.                              (1.11)
```

For small signed errors `e_i=q^i theta-d_i`, (1.11) then gives
`e_(i+1)=q e_i` exactly.  Since `e_i->0` and `q>=2`, the errors are
eventually zero.  Hence some `q^i theta` is rational, so `theta` is
rational and `z` is torsion.

This closes diffuse spectral escape for that special complement-block
geometry.  It does not close (4.1): graph-cluster compactification can
create precisely a torsion atom at `z=1`, namely the invariant full-top
component isolated below.  Thus the Riesz lemma reaches the same sharp
firewall rather than bypassing it.

---

## 2. A finite palette has infinite VC and metric entropy

Let `Omega={-1,1}^Z` and consider the binary orbit class

```text
mathcal C={x -> x(n): n in Z}.                     (2.1)
```

For every `m`, enumerate the `2^m` sign patterns by distinct times `n_b`.
Choose sample sequences `x^(1),...,x^(m)` so that

```text
x^(i)(n_b)=b_i.                                    (2.2)
```

The traces of (2.1) on these `m` points realize all binary patterns.
Therefore `mathcal C` has infinite VC dimension although it uses one
two-valued color.

Its `L2` metric entropy is also infinite at a fixed scale.  Distinct
coordinates are independent and

```text
||x(n)-x(m)||_2^2=2,             n!=m.             (2.3)
```

Thus no finite epsilon-net exists for `epsilon<sqrt(2)/2`.  Products of
fixed degree inherit an infinite orbit packing.  Finite algebra cardinality
does not imply norm precompactness or a common Blum--Hanson modulus.

The positive result (1.5) comes from independence and the finite difference
set, not from small VC dimension.  Replacing Bernoulli independence by
qualitative mixing removes exactly the uniform step in (1.4).

---

## 3. Fixed-color spectral atom extraction

The frozen colors nevertheless improve the compactness analysis.  They
force any Fejer failure to survive in an ordinary cluster joining rather
than only in an ultrapower.

Let `lambda_j` be a cofinal sequence of literal `q`-coordinate graph
joinings,

```text
lambda_j=(T^(n_(1,j)),...,T^(n_(q,j)))_*mu,         (3.1)
```

with all provenance and bounded collision groupings already frozen.  Pass
to a cluster in the usual joining weak-star topology, meaning convergence
of every fixed bounded rectangle correlation,

```text
lambda_j -> lambda.                                (3.2)
```

Every `lambda_j` and `lambda` is invariant under the diagonal action
`T^[q]`.  Let `F` be one fixed bounded finite-algebra tensor obtained from
the complete finite polarization, put

```text
c_j=int F dlambda_j,
c=int F dlambda,
H_j^0=(F-c_j) o Gamma_j.                           (3.3)
```

For every fixed lag `k`, the spectral Fourier coefficient of `H_j^0` is

```text
int (F-c_j)o(T^[q])^k conjugate(F-c_j) dlambda_j.  (3.4)
```

By (3.2), (3.4) converges to the corresponding coefficient of `F-c` in
`L2(lambda)`.  This rectangle-correlation topology avoids any boundary
issue for the frozen measurable colors.  Hence the spectral measures
`sigma_j` converge weakly to the spectral measure `sigma_lambda` of that
one fixed vector.

### Lemma 3.1 (shrinking mass becomes a cluster atom)

If `M_j->infinity` and

```text
||A_(M_j)H_j^0||_2>=delta,                         (3.5)
```

then

```text
sigma_lambda({1})
 =||P_inv^lambda(F-c)||_2^2>=delta^2.              (3.6)
```

**Proof.**  For every fixed `R`, the Cesaro multiplier satisfies
`|D_(M_j)(e^(it))|<=pi/R` outside `|t|<R/M_j`.  Therefore (3.5) places at
least `delta^2-pi^2B^2/R^2` spectral mass in that shrinking arc, where
`B` uniformly bounds `||F-c_j||_2`.  Weak convergence and closed shrinking
neighborhoods put the same lower bound on the atom of `sigma_lambda` at
`1`: for each fixed closed arc around `1`, the shrinking arcs are
eventually inside it, and the portmanteau inequality puts the displayed
lower bound on its `sigma_lambda` mass.  Intersect the closed arcs and then
send `R->infinity`.  `QED`

This conclusion is stronger than the generic moving-color firewall of
R-806: the vector `F` is fixed, so its low-frequency mass becomes an actual
invariant component in the standard limiting joining.

The converse is also exact.  If a cofinal cluster `lambda` has

```text
||P_inv^lambda(F-c)||_2=beta>0,                    (3.7)
```

then, for each sufficiently large `M`, choose a graph row sufficiently late
to approximate the finite `|k|<M` correlation catalogue after the
`lambda`-Cesaro norm is close to `beta`.  Taking increasing `M_l` and
increasing cofinal row indices `j_l` gives

```text
||A_(M_l)H_(j_l)^0||_2>=beta/2.                    (3.8)
```

The row can be taken beyond every prescribed initial cutoff because the
cluster is cofinal.

Thus the fixed-color norm gate is equivalent to exclusion of (3.7) in all
literal cofinal graph clusters relevant to the frozen catalogue.

---

## 4. Proper faces type the atom but do not kill it

Under the inherited induction, every strict original-role face of
`lambda` is the corresponding product joining.  Since `T` is mixing, every
finite product action on such a face is mixing and hence ergodic.  A
centered diagonal-invariant function measurable on a strict face must
therefore be zero.

Let `V=P_inv^lambda(F-c)`.  For a strict face `E`, its conditional
expectation `E(V|E)` is invariant on the product face, hence constant; since
`V` is centered, that constant is zero.  Consequently the nonzero
projection in (3.6), if present, is a genuine all-role invariant component,
orthogonal to every strict-face subspace.  It is not an invariant of one
source coordinate and it cannot be registered as a deleted-role factor.

The fixed-lag incidence calculation agrees exactly.  One moving half has
four endpoint groups.  Its lagged double has eight groups before bounded-
lag pairing and four composite group vertices afterward; every original
remote role remains.  Finite colors restrict the values of the paired
colors, not the incidence projection.  The surviving coefficient still
tests the complete full top.

This identifies the exact remaining assertion:

### `G_finite-color-off-diagonal-cluster-ergodicity`

Every cofinal literal same-sequence graph cluster with the frozen proper
faces product has

```text
P_inv^lambda(F-int F dlambda)=0                   (4.1)
```

for every fixed tensor `F` in the required finite full-top algebra.

By Lemma 3.1 and its converse, (4.1) is precisely the fixed-color spectral
dispersion needed by the stronger R-803 norm route.  It is not supplied by
finite range, finite degree, or two-fold mixing.

---

## 5. Exact abstract firewall: a dynamic finite-color full-top secret

The proper-face joining axioms alone cannot prove (4.1).  Let `T` be the
fair Bernoulli shift, choose a global fair sign `C`, and choose `q-1`
independent Bernoulli sign processes.  Define

```text
X^(q)_t=C product_(i=1)^(q-1)X^(i)_t.              (5.1)
```

The resulting invariant `q`-fold self-joining `lambda_q` has the product
Bernoulli law on every strict coordinate subcollection.  The fixed binary
tensor

```text
F_top(x_1,...,x_q)=product_(i=1)^q x_i(0)=C        (5.2)
```

is centered and invariant under the diagonal action.  Hence

```text
||P_inv^(lambda_q)F_top||_2=1.                     (5.3)
```

This uses one fixed mixing marginal transformation, one fixed two-valued
color, and fixed degree `q`.  It proves that finite entropy and all proper
product marginals do not algebraically kill the cluster atom.

The joining `lambda_q` is not a separated off-diagonal graph cluster of the
Bernoulli shift.  Bernoulli cylinder spraying (1.5) forbids that.  Therefore
(5.1)--(5.3) are not a one-transformation graph counterexample.  They show
exactly why the literal off-diagonal-origin clause in (4.1) carries all the
remaining force.

Conversely, realizing a joining with (5.3) as a cofinal off-diagonal cluster
of some mixing `T` would, by Section 3, produce the requested fixed-color
shifted-product near invariants.  No such realization is obtained here.

---

## 6. Why qualitative Blum--Hanson spraying stops

For one fixed row product, source mixing makes its correlations tend to
zero and ordinary mean ergodicity kills its Cesaro average.  Uniform
spraying would require a common lag threshold for every moving product.

At lag `k`, the doubled four-row product is grouped as `8 -> 4`, with all
roles retained.  Its colors belong to a finite palette of bounded products,
but their physical placements and complete full-top joining change with the
row.  Two-fold mixing supplies a rate only after the entire pair of tests is
fixed.  It gives no supremum over this moving full-top family.

Finite degree bounds the number of difference forms, as in (1.6).  It does
not make a nonexceptional full-top correlation small unless disjoint
coordinate independence or a uniform alpha-mixing coefficient is already
available.  Proper-face factorization cannot replace that estimate because
no role is absent from the grouped coefficient.

Hence neither a VC net nor a qualitative Blum--Hanson diagonal closes the
circular row/translation thresholds.  The only positive estimates found
are (1.5) and (1.7), both of which add a genuine uniform source property.

---

## 7. Final ledger

```text
fixed Bernoulli cylinder colors + fixed product degree
 -> uniform Fejer energy O(1/M);                              PROVED

uniform alpha-mixing of the frozen finite process
 -> uniform Fejer decay by difference-set spraying;           PROVED

fixed complement blocks g_i=c_i q^i, finite nonzero C
 -> Riesz survival only at roots of unity;                     PROVED
 -> exclusion of the cluster atom at z=1;                     NO

finite-valued palette
 -> finite VC dimension / finite L2 metric entropy;            FALSE

ordinary two-fold mixing
 -> uniform alpha-mixing over moving full-top products;        NO

fixed-color Fejer failure along graph rows
 -> invariant atom in an ordinary cluster joining;             PROVED

cofinal cluster invariant atom
 -> fixed-color Fejer failure along a diagonal;                 PROVED

proper-face productness
 -> that invariant atom lies on a deleted face;                 FALSE
                                      it is a genuine full top

one Bernoulli mixing marginal + fixed binary colors
 + all strict joining marginals product
 -> no invariant full-top secret;                              FALSE
                                      dynamic parity joining

same dynamic parity joining
 -> literal off-diagonal graph counterexample;                 NOT CLAIMED

G_finite-color-off-diagonal-cluster-ergodicity;                 OPEN

R-808
 -> G_centered-four-row-cofinal-Fejer-fusion;                   NOT PROVED
 -> fixed-color graph counterexample or multiple mixing;       NOT OBTAINED.
```

## Frozen inputs

```text
r798_uniform_spectral_exclusion_graph_origin_attack.md
r803_centered_four_row_cesaro_interchange_attack.md
r806_fixed_complexity_near_invariant_descent_attack.md
fixed_complexity_near_invariant_descent_attack_r806.sha256
```
