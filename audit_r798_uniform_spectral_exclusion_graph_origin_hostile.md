# Hostile audit of R-798: uniform spectral exclusion for graph-origin rows

## 0. Verdict

**PASS AFTER REPAIR.**  The repaired primary now passes every earlier
hostile finding as well as the original spectral and scope checks.

1. The endpoint-group ledger now starts from one four-group moving half.  In
   the R-795 notation the complete coefficient

   ```text
   int K_(mathbf j)(z) H_(mathbf j)(T^a z) dmu(z)
   ```

   has eight endpoint groups, while each half `K_(mathbf j)` or
   `H_(mathbf j)` has four.  A spectral coefficient of the moving half
   therefore has eight endpoint groups before bounded-lag grouping and the
   original four group vertices afterward.  The repaired checker constructs
   exactly `4 -> 8 -> 4`, retaining every remote role.
2. Section 5 now quantifies over `epsilon`, the translation lower bound `L`,
   **and every initial row-tail cutoff `J_0`**, and puts every component of
   the selected tuple beyond both `J_0` and `N(M,epsilon)`.
3. The norm-Fejer condition is now called a clean direct **sufficient**
   spectral statement.  The repaired text no longer claims literal
   minimality: finitely many scalar pairings may vanish while the whole
   averaged moving-half norm does not.
4. The repaired scope keeps the finite-depth `36-16=20` stress, then cites
   R-799 only for the separate across-depth source-tensor decay along every
   growing distinct packet.  Centered interchange and licensed packet
   continuation remain open.

The spectral atom calculation, the atom-versus-shrinking-arcs distinction,
the majority-window firewall, and the fixed-mark stress also re-pass.  No
primary file was modified by this re-audit.

---

## 1. Frozen bundle and matrix spectral calculation

The audited primary bundle is frozen at

```text
694685203326f62d4e4f3c924fb4d1e286187f14231b84f562d19cb0063ea8ff
  r798_uniform_spectral_exclusion_graph_origin_attack.md

ae96c3c741dfd44e28855d2b2b5a013316afdd935df5184c6d8da60e1b708d3c
  verify_r798_uniform_spectral_exclusion_graph_origin_attack.py

45011414e13b53f313c8358e7e707f62961bfaddf8f9ba0497c56492384b0fb1
  uniform_spectral_exclusion_graph_origin_attack_r798.sha256
```

For a fixed row tuple, let

```text
hat Sigma_(ell,m)(k)=<V^k H_ell^0,H_m^0>.
```

For any coefficient vector `c`, the scalar combination is the positive
spectral measure of `sum_ell c_ell H_ell^0`.  The spectral theorem gives

```text
Sigma_(ell,m)({1})
 =<P_Fix H_ell^0,P_Fix H_m^0>.
```

Source mixing implies ergodicity, and every `H_ell^0` is centered, so this
matrix atom is zero entrywise.  This statement is pointwise in the moving
row tuple.

For

```text
D_M(z)=M^(-1) sum_(a=1)^M z^a,
```

one has exactly

```text
||A_M H||_2^2=int |D_M(z)|^2 dsigma_H(z).
```

Splitting the circle into `|z-1|<theta` and its complement, using
`|D_M|<=1` on the first set and
`|D_M(e^(it))|<=C/(M|t|)` on the second, proves that uniform shrinking-arc
exclusion plus a uniform mass bound implies uniform Cesaro decay.  Taking
the limit for one row first only gives

```text
sigma_(mathbf j)({1})=0 for every fixed row tuple `mathbf j`;
```

it does not permit the supremum over `mathbf j` to pass through the limit
in `theta`.  The primary's atom-versus-uniform-arcs firewall is therefore
correct.

---

## 2. Exact endpoint ledger for the doubled coefficient

R-794 defines

```text
D_(i,j)=K_i(A) conjugate(K_j(A')),
E_(i,j)=H_i(A) conjugate(H_j(A')).
```

The two variables `A,A'` each carry two conditional graph replicas.  Hence
`D_(i,j)` and `E_(i,j)` each contribute four endpoint groups.  R-795 then
pulls them back as the unshifted and moving source functions
`K_(mathbf j)` and `H_(mathbf j)`.  The exact count is

```text
one K or H half:                    4 groups, 4(r-1) occurrences;
K(z) H(T^a z):                     8 groups, 8(r-1) occurrences;
H_ell(T^k z) conjugate(H_m(z)):    8 groups, 8(r-1) occurrences;
after bounded-k pair grouping:     4 old group vertices with paired colors.
```

Centering replaces the last line's raw moment by the corresponding
covariance, so the spectral coefficient is a signed common-anchor minus
product expression; it is not a new positive proper-face component.

The repaired primary now says

```text
centered H row -> four groups;
doubled H correlation -> eight groups;
bounded-k grouping -> the original four groups.
```

The repaired primary checker starts from `groups = tuple(range(4))`, adds
the two lagged copies, and groups them back to the four old vertices.  Its
finite incidence test also checks that every original role remains.

The important arity conclusion is nevertheless valid.  Before and after
bounded-gap grouping, every one of the `r-1` original remote roles occurs.
If a paired color becomes constant, that particular expansion term is a
registered proper face; otherwise the surviving covariance is still a
complete original-role top.  Fixed `k`, collision grouping, or the mere
fact that two copies have the same shape deletes no role by itself.

Thus the repaired implication is

```text
fixed-lag doubled moving half
 -> eight pre-group endpoint groups / four paired group vertices
 -> complete original-role top can remain;                     VERIFIED
```

The obsolete `16 -> 8` ledger occurs neither in the repaired report nor in
its checker.

---

## 3. Majority-window and fixed-mark firewall

Let `L` be odd and let the two length-`L` windows share the even sum `S` of
their `L-1` common signs.  They disagree exactly when

```text
S=0 and the two boundary signs are opposite.
```

Therefore

```text
P(UH_L!=H_L)
 =1/2 * binom(L-1,(L-1)/2)/2^(L-1),
```

and, because the difference of two opposite signs has square `4`,

```text
||UH_L-H_L||_2^2
 =2 * binom(L-1,(L-1)/2)/2^(L-1) ->0.
```

The functions are centered and have unit norm.  Telescoping gives

```text
||A_MH_L-H_L||_2
 <=M^(-1)sum_(a=1)^M a ||UH_L-H_L||_2
 =(M+1)/2 ||UH_L-H_L||_2.
```

For every fixed `M`, choosing `L` afterwards makes `||A_MH_L||_2` tend to
one.  Since the Bernoulli shift is mixing, each individual centered
`H_L` has no invariant atom.  This exactly separates individual atom
deletion from a uniform spectral modulus.

On an independent Bernoulli lane choose a real normalized centered mark
`m` and real fixed `delta,beta`, and put

```text
Y_L=delta m+beta H_L.
```

Independence and centering kill every cross-lane spectral coefficient, so

```text
<m,Y_L>=delta,
sigma_(Y_L)=delta^2 sigma_m+beta^2 sigma_(H_L).
```

The family is uniformly bounded and retains a fixed nonzero mark while a
fixed positive amount of continuous mass moves toward `1`.  This is a
valid functional-analytic firewall.  As the primary correctly stresses,
the growing majority windows are not literal fixed-complexity graph-row
products and hence are not a graph-origin counterexample.

---

## 4. Repaired cofinal Fejer quantifiers

The repaired primary's Section 5 statement says, schematically,

```text
for every epsilon,L,J_0 there exist M>=L and one row beyond
max(J_0,N(M,epsilon))
with int |D_M|^2 dsigma_(mathbf j,c)<epsilon.       (4.1)
```

The new `J_0` quantifier closes the earlier cofinality defect.  Its necessity
is witnessed by the old firewall: a predicate may have one good row beyond
`N(M,epsilon)` while all good rows remain in a fixed prefix, but it cannot
then satisfy (4.1) for arbitrary `J_0`.

The sufficient spectral subgate matching R-797's cofinal type is now stated
in the primary as:

### `G_graph-full-top-metastable-Fejer`

For every `epsilon>0`, translation lower bound `L`, and initial nested
row-tail cutoff `J_0`, there exist `M>=L` and one admissible literal row
tuple `mathbf j`, with every component beyond
`max(J_0,N(M,epsilon))`, such that for the whole fixed finite polarization
list

```text
int |D_M(z)|^2 dsigma_(mathbf j,c)(z)<epsilon.       (4.2)
```

The graph-approximation threshold must refer to all moments required on the
complete finite lag/translation catalogue.  Then uniform boundedness of
the companion `K^0` catalogue and Cauchy--Schwarz make every centered
pairing `<K^0,A_MH^0>` small.

Condition (4.2) is explicitly called a clean sufficient **spectral** gate,
not a proved weakest premise.  Direct smallness of the finitely many
required scalar pairings is logically weaker than smallness of the entire
`A_MH^0` norm.

The stronger uniform shrinking-arc condition in the primary does quantify
over the whole late catalogue and therefore has no analogous cofinal
defect.  If proved, it implies (4.2) for arbitrary `J_0`.

---

## 5. Centered scope versus the crossed partition

The spectral measure controls the centered decomposition

```text
C_(mathbf j,a)
 =C_(mathbf j,a)^0+R_(mathbf j),
C^0=sum <K_(mathbf j)^0,V^aH_(mathbf j)^0>.
```

A Fejer estimate makes the Cesaro average of `C^0` small.  It has no action
on the constant

```text
R_(mathbf j)
 =sum[(int D deta_j)(int E deta_j)
      -(int D dm_j)(int E dm_j)].
```

The first product partitions the eight complete endpoint groups as the
translated halves `D|E`; the second partitions them by the independent
anchor blocks `A|A'`.  These are crossed `4+4` partitions.  For the frozen
`Z/3Z` pure-top table `h=(2,-1,-1)`, one has

```text
E h^2=2,             E h^4=6,
(E h^4)^2-(E h^2)^4=36-16=20.
```

Thus even perfect centered spectral exclusion can leave residual `20` at
one fixed depth.  The repaired primary correctly separates this fact from
R-799: after the centered interchange is licensed, R-799 represents the
residual as a source-tensor variance and proves its decay across every
growing distinct packet.  This does not prove the centered interchange or
the R-793 persistent continuation.  The repaired report claims neither
R-794 nor the universal theorem, so its R-799 scope passes hostile audit.

---

## 6. Final hostile ledger

```text
fixed centered row
 -> matrix spectral atom at 1 vanishes;                         PASS

rowwise atom deletion
 -> uniform shrinking-arc exclusion;                           FALSE
                                      majority-window firewall

majority disagreement probability and L2 norm
 -> formulas (4.1)/(0.6) of the primary;                        PASS

independent fixed mark
 -> persistent scalar plus near-invariant continuous mass;     PASS

one moving half / doubled spectral coefficient / paired colors
 -> four groups / eight groups / four group vertices;           PASS AFTER REPAIR
                                      every original role remains

metastable Fejer statement (4.2)
 -> quantifies over every epsilon,L,J_0 and full row tail;       PASS AFTER REPAIR

cofinal norm-Fejer statement (4.2)
 -> centered common-translation subgate;                        SUFFICIENT

centered Fejer subgate
 -> crossed D|E and A|A' constants agree;                       FALSE
                                      exact stress 36-16=20

centered interchange plus R-799 source-tensor decay
 -> complete invariant decays across packet depth;              CONDITIONAL

good adaptive continuation
 -> prescribed inherited packet continuation;                  OPEN R-793

R-798
 -> repaired centered spectral subgate audit;                   PASS AFTER REPAIR
 -> universal multiple mixing;                                 NOT CERTIFIED.
```
