# R-798: centered graph rows have no invariant atom, but may have moving near-invariant mass

## 0. Verdict

For every fixed centered four-group moving-half row function from R-795,
source
ergodicity removes the spectral atom at `1`.  This is not the uniform
spectral exclusion required by R-797.  A sequence of continuous spectral
measures can have no atom at `1` individually while concentrating
arbitrarily close to `1` as the graph rows move.

Let `H_(mathbf j,ell)^0` be the finite centered moving-half catalogue for a
literal late graph tuple `mathbf j`, and let its matrix spectral measure be

```text
hat Sigma_(mathbf j;ell,m)(k)
 =<V^kH_(mathbf j,ell)^0,H_(mathbf j,m)^0>.          (0.1)
```

Then

```text
Sigma_(mathbf j)({1})=0                             (0.2)
```

entrywise, because the source is mixing and hence ergodic.  What would
close the **centered common-translation/interchange half** isolated in
R-797 is the much stronger moving-catalogue estimate

```text
sup_(mathbf j in late catalogue)
 ||A_M H_(mathbf j,ell)^0||_2 ->0,
A_M=M^(-1)sum_(a=1)^M V^a,                         (0.3)
```

uniformly over the fixed finite index `ell`.  Spectrally,

```text
||A_MH||_2^2=int |D_M(z)|^2 dsigma_H(z),
D_M(z)=M^(-1)sum_(a=1)^M z^a.                      (0.4)
```

Thus (0.3) requires uniform exclusion of continuous mass from shrinking
arcs about `1`, not merely (0.2).

Even (0.3) would not by itself close R-794.  After the centered part is
killed, the fixed-row Cesaro limit factors according to the moving-half
partition `D|E` under the common-anchor law `eta`.  The comparison term
under `m` factors according to two independent-anchor blocks.  Those are
different crossed `4+4` partitions of the same eight endpoint groups, and
proper-face productness does not identify their complete full-top moments.
The finite `Z/3Z` audit gives the exact post-interchange stress `36` versus
`16`, leaving residual `20`.  Thus centered spectral interchange alone does
not give finite-depth cancellation.  R-799 later proves that this residual
decays across any growing distinct packet; that is an additional
source-tensor argument, not a consequence of spectral exclusion itself.

Literal graph gaps and proper-face productness do not currently imply that
exclusion.  At a fixed nonzero lag `k`, the coefficient in (0.1) is a
doubled physical row.  Each occurrence at time `n_(p,j_v)+e` is paired with
one at `n_(p,j_v)+e+k`.  After bounded-gap grouping, the anchor pair remains
and every original remote role remains.  The resulting monomial is still a
complete order-`r` four-group full top with new paired colors.  Before that
grouping it has eight endpoint groups.  No proper role has been deleted.
The gap ledger removes accidental cross-collisions; it does not lower this
incidence type.

Proper-face terms do cancel in the complete `eta-m` difference when an
original role is genuinely absent.  They cannot be subtracted as positive
pieces of each individual spectral measure: spectral measures contain
cross terms, and the doubled full-top coefficient is exactly the surviving
signed remainder.  Collision lags form finite moving difference catalogues
at a fixed row; they are not invariant atoms and give no control of
continuous mass near `1`.

There is a sharp bounded mixing firewall.  In a fair Bernoulli shift let

```text
H_L=sign(sum_(t=1)^L xi_t),             L odd.       (0.5)
```

These functions are centered, bounded by one, and have no invariant atom.
Nevertheless

```text
||UH_L-H_L||_2^2
 =2 binom(L-1,(L-1)/2)/2^(L-1) ->0.                (0.6)
```

Hence their continuous spectral measures concentrate at `1`, and
`sup_L||A_MH_L||_2` stays arbitrarily close to one for every fixed `M`.
On an independent Bernoulli lane take a fixed centered mark `m` and put

```text
Y_L=delta m+beta H_L.                               (0.7)
```

Then `<m,Y_L>=delta` for every `L`, all `Y_L` are uniformly bounded, and
the `beta H_L` spectral mass still concentrates near `1`.  Thus mixing,
boundedness, centering, and persistence of one fixed mark do not imply a
uniform spectral gap for an arbitrary moving catalogue.

The majority windows are not literal fixed-complexity graph-row products.
They are a functional-analytic firewall, not a graph-origin counterexample.
The graph-specific question is exactly whether fixed finite multiplicative
orbit complexity plus all proper cluster faces excludes this phenomenon.
No frozen lemma proves that.

One clean graph statement sufficient for this centered half is a
metastable Fejer bound: after
the entire finite translation catalogue `|a|<=M` is frozen, there must be
one later literal row tuple, still approximating all required graph moments,
for which every relevant integral in (0.4) is small.  A stronger clean
version is uniform shrinking-arc exclusion for the matrix measures in
(0.1).  Both are open and are named
`G_graph-full-top-uniform-spectral-exclusion`.  This is only a subgate: it
does not itself control the residual factored cross-partitions (R-799 uses
a separate across-depth source-tensor estimate).  No uniform
mixing estimate for moving tests is used.  No universal multiple-mixing
theorem is proved, and no graph-origin counterexample is claimed.

---

## 1. Matrix spectral ledger

Fix one finite R-795 polarized catalogue.  For every admissible nested row
tuple `mathbf j`, collect the centered moving-half pullbacks into

```text
mathcal H_(mathbf j)
 =(H_(mathbf j,1)^0,...,H_(mathbf j,q)^0).           (1.1)
```

The positive semidefinite matrix measure `Sigma_(mathbf j)` is determined
by (0.1).  For coefficients `c in C^q`,

```text
sigma_(mathbf j,c)
 =sum_(ell,m)c_ell conjugate(c_m)
   Sigma_(mathbf j;ell,m)                           (1.2)
```

is the scalar spectral measure of `sum c_ell H_(mathbf j,ell)^0`.

Since every entry is centered and `Fix(V)` consists of constants,

```text
Sigma_(mathbf j;ell,m)({1})
 =<P_inv H_(mathbf j,ell)^0,
    P_inv H_(mathbf j,m)^0>=0.                      (1.3)
```

This proves the exact invariant-atom deletion.  It is pointwise in
`mathbf j`.  It gives no modulus for

```text
Sigma_(mathbf j,c)({z:|z-1|<theta})                 (1.4)
```

as `theta` shrinks and `mathbf j` moves.

The Cesaro multiplier satisfies, for a universal constant `C`,

```text
|D_M(e^(it))|<=min(1,C/(M|t|)).                    (1.5)
```

Consequently the uniform shrinking-arc condition

```text
lim_(theta downarrow 0) sup_(mathbf j,c:||c||<=1)
 Sigma_(mathbf j,c)({|z-1|<theta})=0               (1.6)
```

implies (0.3) for the whole finite catalogue.  Conversely, concentration
of unit spectral mass in arcs of width `o(1/M)` makes the corresponding
Cesaro norm close to one.  This is the correct scale of the obstruction.

---

## 2. Collision, proper-face, and invariant sectors

At a fixed row tuple, write the physical occurrence times as

```text
t_(p,v,s)=n_(p,j_v)+e_s,                            (2.1)
```

where `p` is an original remote role, `v` a conditional replica, and `s`
one of the finitely many endpoint groups.  The lag-`k` spectral coefficient
adds the translated copy

```text
t_(p,v,s)+k.                                       (2.2)
```

The exact ledger is as follows.

1. **Invariant atom.**  Centering proves (1.3).  There is no hidden point
   mass at `1` for any fixed row vector.
2. **Literal collisions.**  If (2.2) equals another occurrence time, the
   two colors are multiplied.  For fixed `mathbf j` these exceptional `k`
   lie in a finite difference set.  Graph separation sends unintended
   cross-row differences away from every fixed finite lag catalogue.
   Collision grouping does not estimate nearby noncollision lags and does
   not create a spectral atom decomposition.
3. **Proper original faces.**  If the complete expansion omits an original
   role, its common-anchor and disconnected moments factor by the frozen
   proper-product marginals.  Such terms cancel in the complete R-794
   invariant difference.  They need not have small individual positive
   spectral measures before that subtraction, and this cancellation says
   nothing about the complete crossed `4+4` full-top moment.
4. **Doubled full top.**  For generic fixed `k`, each original occurrence
   is merely paired with its `k`-translate.  Grouping the bounded internal
   pair leaves the anchor and all `r-1` remote roles.  Every role is still
   present, so the least-order induction supplies no factorization.

Only the fourth sector can carry the unresolved continuous near-invariant
mass.  Calling it a collision because the two copies have the same shape,
or a proper face because `k` is fixed, is a typing error.

---

## 3. Fixed-lag graph limit remains full top

For an elementary rectangular term, the coefficient

```text
<V^kH_(mathbf j)^0,H_(mathbf j)^0>                (3.1)
```

expands into the product of the R-795 four moving-half endpoint groups and
a second copy shifted by `k`.  Before grouping it has eight endpoint groups.
For each occurrence, bounded-gap grouping replaces

```text
f(T^t z) conjugate(g(T^(t+k)z))                    (3.2)
```

by one bounded `k`-dependent color at the same original-role vertex.  The
incidence graph after grouping is the original four-group full top with
new colors; no vertex is deleted.

For every fixed finite set of lags, the same-sequence graph rows may be
chosen later so that all other physical gaps escape.  This yields a legal
limit coefficient for each fixed `k`, but it is an order-`r` top coefficient
of the new colors in (3.2).  Proper-face productness controls all strict
role deletions, not this coefficient.  Qualitative source mixing controls
(3.1) as `|k|->infinity` **after `mathbf j` is fixed**.  It supplies no
uniform bound when `mathbf j` is selected after the lag window.

Thus even the seemingly weaker assertion

```text
for every fixed k!=0,
 lim_(mathbf j) <V^kH_(mathbf j)^0,H_(mathbf j)^0>=0           (3.3)
```

is not registered by the proper-face ledger.  If (3.3) and its finite
matrix analogue were proved, a diagonal choice after `|k|<M` would already
give the metastable Fejer bound.  Proving (3.3) is therefore another exact
form of the surviving full-top gate, not a consequence of existing mixing.

---

## 4. Bounded mixing and fixed-mark stress

Let `(xi_t)` be iid fair signs and take odd `L`.  The two majority windows
in `H_L` and `UH_L` share `L-1` signs.  Their signs differ exactly when the
shared even sum is zero and the two boundary signs are opposite.  Hence

```text
P(UH_L!=H_L)
 =1/2 binom(L-1,(L-1)/2)/2^(L-1),                 (4.1)
```

which proves (0.6).  Spectrally,

```text
int |z-1|^2 dsigma_(H_L)(z)=||UH_L-H_L||_2^2->0.  (4.2)
```

Every `H_L` is centered and the Bernoulli shift is mixing, so
`sigma_(H_L)({1})=0`.  Equations (4.1)--(4.2) therefore give continuous,
not atomic, concentration at `1`.

For every fixed `M`, the telescoping estimate

```text
||V^aH_L-H_L||_2<=a||VH_L-H_L||_2                 (4.3)
```

implies

```text
||A_MH_L-H_L||_2
 <=(M+1)/2 ||VH_L-H_L||_2.                         (4.4)
```

Choosing `L` after `M` makes the right side arbitrarily small; hence
`sup_L||A_MH_L||_2=1` in the limiting sense.

Now use two independent Bernoulli lanes.  Let `m` be a time-zero sign on
the first lane and let `H_L` use the second.  For fixed nonzero
`delta,beta`, (0.7) satisfies

```text
<m,Y_L>=delta,
sigma_(Y_L)=delta^2 sigma_m+beta^2 sigma_(H_L),     (4.5)
```

because every cross spectral coefficient between the independent lanes is
zero.  Thus a fixed retained mark coexists with moving near-invariant
continuous mass.

This stress deliberately lacks the literal fixed-complexity graph-product
tag.  Its purpose is to show that any successful exclusion must use that
tag quantitatively; mixing, boundedness, and the mark alone are insufficient.

---

## 5. Clean graph-specific bounds for the centered half

One clean direct sufficient spectral statement for the centered
common-translation part of one R-794 stage is:

### `G_graph-full-top-metastable-Fejer`

For every `epsilon>0`, `L`, and initial row-tail cutoff `J_0`, there are
`M>=L` and one admissible nested row tuple whose every component is beyond
both `J_0` and the graph-approximation threshold `N(M,epsilon)` for the
complete `|a|<M` catalogue such that, simultaneously for every coefficient
vector in the fixed finite polarization list,

```text
int |D_M(z)|^2 dsigma_(mathbf j,c)(z)<epsilon.       (5.1)
```

This is the spectral form of R-797's cofinal-intersection property.  It is
weaker than a uniform estimate over all late rows.  It exchanges the
centered double-Cesaro limits only; it does not prove that the remaining
`eta` factorization equals the `m` factorization.

A clean stronger statement is (1.6), equivalently the required uniform
exclusion for the finite matrix measures.  A still more concrete sufficient
bound would control the fixed-lag doubled tops:

```text
max_(1<=|k|<M)
 |<V^kH_(mathbf j,ell)^0,H_(mathbf j,m)^0>|
 <=epsilon_M,                                      (5.2)
```

with `epsilon_M->0` after a row tuple which also approximates the whole
lag catalogue.  Expanding the Fejer kernel then leaves only the diagonal
`O(1/M)` term.

None of (5.1), (1.6), or (5.2) follows from the frozen proper-face
statements.  Each asks for control of the complete doubled full top.  A
valid proof must exploit a new fixed-complexity same-row identity, a
uniform spectral theorem for literal graph products, or a registered
release before the graph WOT split.

Even if one of these estimates is supplied, the residual crossed `4+4`
full-top partitions need separate control.  Uniform spectral exclusion
alone therefore cannot force `E_d^inv=0` at one fixed depth and is not by
itself a proof of R-794.  R-799 supplies a different across-depth argument:
the complete residual is a source-tensor variance which tends to zero for
every growing distinct packet.  Combined with the weakened R-794 premise
`E_d^inv->0`, this removes the need for an exact finite-depth
cross-partition identity, but it still assumes the centered interchange
audited here.

---

## 6. Final ledger

```text
one fixed centered graph-row vector
 -> no invariant spectral atom at 1;                           PROVED

no invariant atom for every row separately
 -> uniform shrinking-arc exclusion;                          FALSE
                                      majority-window stress

graph gap separation
 -> finite collision ledger for each fixed lag catalogue;     PROVED

proper-face productness
 -> cancellation after a genuine original-role deletion;      PROVED

fixed-lag doubled four-group moving half
 -> a proper original face;                                   FALSE
                                      every role remains

source mixing
 -> fixed-row spectral coefficients vanish as |k|->infinity;  PROVED

source mixing
 -> uniform vanishing for moving graph rows;                   FALSE
                                      no uniform moving-test rate

bounded moving tests + persistent fixed mark
 -> uniform spectral exclusion near 1;                         FALSE
                                      stress (4.1)--(4.5)

literal fixed-complexity graph origin
 -> metastable Fejer bound (5.1);                               OPEN

uniform spectral exclusion / metastable Fejer bound
 -> centered common-translation double-limit interchange;      SUFFICIENT

centered double-limit interchange
 -> eta and m residual factorizations agree;                    FALSE
                                      crossed 4+4 stress: 36-16=20

centered-half subgate
 -> G_graph-full-top-uniform-spectral-exclusion;                 OPEN

growing distinct packet after centered interchange
 -> crossed residual tends to zero;                             PROVED
                                      R-799 source-tensor variance

full adaptive R-794 route
 -> centered interchange plus licensed persistent continuation; OPEN.
```

## Frozen inputs

```text
r795_literal_graph_invariant_release_attack.md
r799_crossed_partition_gram_variance_attack.md
crossed_partition_gram_variance_attack_r799.sha256
r789_same_sequence_full_top_equivalence_audit.md
```

R-797 is the audited target of the centered-interchange discussion, not a
closure input: its composite scope is repaired separately after this
spectral subgate audit.
