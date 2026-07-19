# R-806: fixed multiplicative complexity does not by itself force near-invariant descent

## 0. Verdict

**OPEN.**  The R-803 centered four-row cofinal Fejer gate is not proved.
The fixed number of endpoint factors gives useful incidence control, but it
does not turn the approximate invariant supplied by a failed Fejer estimate
into a deleted-role term or a nonzero invariant vector in the source.

There are two independent stops.

1. If `||A_(M_j)H_j^0||_2>=delta`, the approximate invariant is the
   normalized Cesaro smoothing `A_(M_j)H_j^0`, not the literal product
   `H_j^0`.  That smoothing is a sum of `M_j` full-top monomials and no
   longer has fixed additive graph complexity.  Since `delta` need not be
   close to `||H_j^0||_2`, this is not an equality case forcing the
   translates of `H_j^0` to be collinear.
2. A fixed-lag correlation of one four-group moving half has eight endpoint
   groups before bounded-lag pairing and four composite group vertices
   afterward.  Every original remote role remains.  Proper-face productness
   therefore has no registered action on the surviving term.

Two rigorous firewalls show why neither stop is formal.

* In one fixed mixing transformation, uniformly bounded pure-top products
  of fixed multiplicative degree `D=4(r-1)` can be almost invariant if their
  factor colors are allowed to move.  This follows from Rokhlin half-towers,
  not majority windows.
* One Bernoulli mixing transformation has an invariant self-joining with
  every proper coordinate marginal product but with a centered invariant
  fixed-degree full-top parity character.  Thus an equality-case limit in a
  joining need not expose a proper face or an invariant of one source
  coordinate.

The first firewall is not a literal fixed-color graph row.  The second is
not asserted to be an off-diagonal graph cluster of the Bernoulli shift.
Together they show that a successful proof must use both tags at once:
the finite colors must be fixed before the rows move, and the candidate
full-top joining must retain its literal same-sequence graph origin.  No
frozen theorem exploits that conjunction quantitatively.

R-799/R-801 still remove the crossed post-interchange residual.  R-806
therefore leaves the same analytic frontier as R-803 and the separate
R-793 packet-persistence frontier.  It proves neither multiple mixing nor a
graph-origin counterexample.

---

## 1. What failure of the norm-Fejer route actually gives

Freeze one inherited depth, the complete finite polarization, all four
same-sequence rows, endpoint colors and collision groupings.  Write one
extracted centered moving-half term as `H_j^0`, where `j` abbreviates the
compound late-row tuple.  Uniform boundedness gives

```text
||H_j^0||_2<=B.                                      (1.1)
```

Failure of the stronger norm version of the R-803 gate yields, after finite
polarization and extraction, scales `M_j->infinity` with

```text
||A_(M_j)H_j^0||_2>=delta>0,
A_M=M^(-1)sum_(a=1)^M V^a.                          (1.2)
```

Put

```text
w_j=A_(M_j)H_j^0,
v_j=w_j/||w_j||_2.                                  (1.3)
```

The endpoint telescoping identity is exact:

```text
Vw_j-w_j=M_j^(-1)(V^(M_j+1)H_j^0-VH_j^0),
||Vv_j-v_j||_2<=2B/(delta M_j)->0.                  (1.4)
```

Every `v_j` is centered.  Any weak cluster point is therefore both
`V`-invariant and orthogonal to the constants, hence zero.  Mixing source
systems can and do have such weakly-null approximate invariant sequences;
(1.4) contradicts neither mixing nor ergodicity.

The spectral form is equally precise.  If `sigma_j` is the spectral measure
of `H_j^0`, then

```text
delta^2<=int |D_(M_j)(z)|^2 dsigma_j(z),
D_M(z)=M^(-1)sum_(a=1)^M z^a.                       (1.5)
```

For `z=e^(it)` and `|t|>=C/M`,
`|D_M(e^(it))|<=pi/C`.  Choosing
`C>=sqrt(2)pi B/delta` in (1.5) gives, for all large `j`,

```text
sigma_j({e^(it):|t|<C/M_j})>=delta^2/2.             (1.6)
```

Thus failure means a fixed positive amount of spectral mass moves into
shrinking arcs.  It does not create an invariant atom in any one row.

The direct scalar R-803 gate is weaker than this norm gate.  The present
attack grants (1.2), so failure to derive a contradiction here is already a
failure of the stronger proposed route, not a disproof of the scalar gate.

---

## 2. Why this is not an equality case at fixed complexity

The lower bound in (1.2) may be much smaller than `||H_j^0||_2`.  Uniform
convexity therefore does not imply

```text
||V^aH_j^0-H_j^0||_2->0                            (2.1)
```

for most `a<=M_j`.  It only says that the orbit segment has a nonzero
low-frequency component.  Extracting that component by Fejer or Cesaro
smoothing produces `w_j`, which is the sum of `M_j` translated literal
products.  Even though every summand has fixed multiplicative degree, the
number of summands tends to infinity.  Convexifying or spectrally projecting
`w_j` back to one constituent is exactly the unlicensed row-selection step
already isolated in R-797/R-803.

If the stronger hypothesis `||A_(M_j)H_j^0||_2/||H_j^0||_2->1` were
available, Hilbert-space equality would force most translates to be close.
That hypothesis is absent.  The theorem needs decay below every fixed
`delta`, not merely exclusion of near-maximal equality.

Even granting (2.1) would not by itself delete a role.  The quotient between
the lagged and unlagged full products can be a joint all-role phase whose
individual role phases are invisible on every proper marginal.  Section 4
gives an exact dynamical joining model of this full-top secret.

---

## 3. Exact `4 -> 8 -> 4` incidence ledger

Let `m=r-1` be the number of protected remote roles.  One centered moving
half has four endpoint groups.  Before centering, its complete top contains
the occurrence labels

```text
(g,p),              1<=g<=4, 1<=p<=m,              (3.1)
```

so there are `4m` role occurrences.  A fixed-lag matrix coefficient

```text
<V^kH_(j,ell)^0,H_(j,s)^0>                         (3.2)
```

has the doubled labels `(g,p,c)` with `c in {0,1}`.  Hence it has eight
endpoint groups and `8m` occurrences before bounded-`k` grouping.

The two copies on the same `(g,p)` track have a bounded time difference.
Multiplying them into one `k`-dependent color sends

```text
(g,p,0),(g,p,1) -> (g,p).                           (3.3)
```

There are then four composite group vertices and `4m` grouped
role-occurrences.  The projection of the grouped incidence set to `p` is
still all of `{1,...,m}`.  Cross-polarizations `ell!=s`, conjugations and
centering change the paired colors and coefficients, not this projection.

Centering subtracts a product of means.  It does not turn the surviving
covariance into a positive joining with one role absent.  Thus the exact
typing is

```text
four-group full top
 -> eight pre-group lagged groups
 -> four paired group vertices, every original role retained. (3.4)
```

A second van der Corput step repeats bounded copies at the same vertices;
it supplies no typed map from (3.4) to a proper original-role face.

---

## 4. Fixed-degree full-top invariant in a joining of one mixing `T`

This construction makes the equality-case obstruction dynamic while using
only one marginal transformation.

Let `T` be the fair Bernoulli shift on sign sequences.  Fix `q>=3`.  Choose
a fair sign `C`, invariant under time shift, and choose `q-1` independent
Bernoulli sign sequences

```text
X^(1),...,X^(q-1).
```

Define the last sequence coordinatewise by

```text
X^(q)_t=C product_(i=1)^(q-1) X^(i)_t.             (4.1)
```

Let `lambda_q` be the resulting invariant `q`-fold self-joining of copies
of `(T,mu)`.

Every strict subcollection of the `q` coordinate processes has the product
Bernoulli law.  Indeed, after any one coordinate is omitted, (4.1) is a
coordinatewise bijection from independent fair signs; the resulting law is
independent of `C`.  Nevertheless the fixed-degree top character

```text
F_top(x_1,...,x_q)=product_(i=1)^q x_i(0)=C         (4.2)
```

is centered, has norm one, and is invariant under the diagonal action:

```text
F_top(Tx_1,...,Tx_q)=product_i x_i(1)=C.            (4.3)
```

Integrating out any coordinate kills (4.2), so `F_top` is a pure full top.
It is not an invariant function of any one source coordinate.  It lives in
the invariant sigma-field of the nonergodic joining `lambda_q`, whose every
marginal transformation is the same mixing Bernoulli `T`.

Taking `q=4m` is stronger than the R-806 face requirement: even deleting
one endpoint track gives a product marginal, whereas the literal induction
only deletes an original role bundle.  Thus mixing of the marginals,
fixed bounded colors, fixed multiplicative degree and all proper-face
product identities do not algebraically imply

```text
invariant full top -> deleted role or source invariant.         (4.4)
```

For the Bernoulli shift this joining is not an off-diagonal graph limit;
Bernoulli cylinder independence excludes it along separated literal times.
The point is narrower and exact: any equality-case proof must use the
off-diagonal graph-origin tag, not only the invariant-joining and
proper-face axioms.

---

## 5. A one-`T`, uniformly bounded, fixed-degree moving-color firewall

Fixed multiplicative degree alone also gives no uniform Fejer modulus,
even in a mixing source and even with exact proper-face cancellation.

Let `S` be one fixed Bernoulli shift.  For every even height `L`, the
Rokhlin lemma gives a base `B_L` such that

```text
B_L,SB_L,...,S^(L-1)B_L are disjoint,
mu(union_(t=0)^(L-1)S^tB_L)>1-epsilon_L,            (5.1)
```

where `epsilon_L->0`.  Put

```text
A_L=union_(t=0)^(L/2-1)S^tB_L,
h_L=1_(A_L)-mu(A_L).                                (5.2)
```

For all large `L`, writing `alpha_L=mu(A_L)`,

```text
1/4<=alpha_L<=1/2,
||h_L||_2^2=alpha_L(1-alpha_L)>=1/8,
||Sh_L-h_L||_2^2=mu(SA_L triangle A_L)<=2/L.        (5.3)
```

Now fix `D=4m` once and for all and let

```text
T=S tensor ... tensor S                (D lanes),
H_L=product_(s=1)^D h_L(x_s).                       (5.4)
```

This one `T` is mixing.  Every `H_L` is centered, `||H_L||_infinity<=1`,
and has the same fixed multiplicative degree `D`.  Independence of the
lanes gives

```text
||H_L||_2>=eta_D:=8^(-D/2),
||TH_L-H_L||_2<=D sqrt(2/L).                        (5.5)
```

Consequently

```text
||A_MH_L-H_L||_2
 <=(M+1)D sqrt(2/L)/2.                              (5.6)
```

Choosing `L` after `M`, with
`L` much larger than `D^2(M+1)^2 eta_D^(-2)`, yields

```text
||A_MH_L||_2>=eta_D/2.                              (5.7)
```

Index the `D` lanes as `(g,p)`, `1<=g<=4`, `1<=p<=m`.  If any original
role `p` is deleted, integration over its four independent centered lane
factors makes the corresponding face zero.  Thus (5.4) is a uniformly
bounded pure full top with the exact four-group role ledger.

This is a rigorous fixed-degree firewall in one mixing transformation and
uses no majority function.  Its limitation is decisive: the factor color
`h_L` changes with `L`.  A literal R-803 catalogue instead freezes a finite
set of endpoint colors and moves only their same-sequence orbit locations.
Therefore (5.1)--(5.7) disprove every argument based only on boundedness,
multiplicative degree and proper faces, but they do not refute the literal
fixed-color graph gate.

---

## 6. What fixed colors buy in a completely product model

The missing extra tag is effective in a Bernoulli coordinate model.  If a
centered literal product is one Walsh character `chi_S` for a finite
nonempty set `S` of at most `D` coordinates, then

```text
<T^a chi_S,T^b chi_S>=1_(S+a=S+b).                  (6.1)
```

A finite nonempty subset of `Z` has no nonzero translation period, so the
`M` characters in its Cesaro orbit are orthonormal and

```text
||A_M chi_S||_2^2=1/M                              (6.2)
```

uniformly in the positions of `S`.  The same counting handles a fixed
finite Walsh expansion, up to a constant depending on that expansion.

This positive model uses full coordinate independence, not only
proper-original-role productness.  In the general mixing problem the
fixed-lag doubled character is replaced by the complete grouped full top
in (3.4).  Giving it the orthogonality in (6.1) would amount to excluding
exactly the full-top self-joining sector illustrated by Section 4.  No
frozen lower-order hypothesis supplies that exclusion.

---

## 7. Exact remaining fixed-complexity statement

The possible new input can be isolated as

### `G_literal-fixed-color-full-top-spectral-dispersion`

For every frozen finite four-row color/polarization catalogue, every
`delta>0`, and every cofinal sequence of admissible literal same-sequence
row tuples, the centered moving halves have no sequence `M_j->infinity`
with

```text
||A_(M_j)H_j^0||_2>=delta.                          (7.1)
```

Equivalently, their spectral measures cannot retain positive mass in arcs
of width `O(1/M_j)` about `1`.  It is enough to prove the corresponding
cofinal existential form required by R-803; the uniform formulation above
is a clean stronger target.

Sections 4 and 5 show what a proof must use:

```text
fixed degree + boundedness + proper faces;                    INSUFFICIENT
fixed colors + proper-face joining axioms;                    INSUFFICIENT
fixed colors + literal off-diagonal graph origin together;    OPEN. (7.2)
```

Proving (7.1) would close the stronger norm-Fejer route to the R-803
centered gate.  R-799/R-801 would then remove the crossed residual across
packet depth.  The selected continuation would still have to pass the
R-793 marked-packet bridge.

---

## 8. Final ledger

```text
failed norm-Fejer estimate
 -> weakly-null approximate invariants v_j;                    PROVED

same failure
 -> invariant atom in one fixed row;                           FALSE

||A_M H||>=delta
 -> near-equality / most translates of H collinear;            FALSE

Cesaro smoothing of a fixed-degree literal H
 -> one fixed-degree literal row;                              FALSE
                                      additive complexity grows with M

one moving half / fixed-lag double / bounded-lag grouping
 -> 4 groups / 8 groups / 4 composite group vertices;          PROVED
                                      every remote role remains

proper-face productness
 -> grouped complete full top becomes a proper face;           FALSE

one mixing Bernoulli marginal T + all proper joining faces
 -> no invariant fixed-degree full-top secret;                 FALSE
                                      dynamic parity joining (4.1)--(4.3)

one mixing T + uniform L_infinity + fixed degree + proper faces
 -> uniform Fejer decay for moving colors;                     FALSE
                                      Rokhlin tower product (5.1)--(5.7)

fixed finite Walsh colors in a product Bernoulli model
 -> uniform Fejer decay;                                       PROVED

literal fixed colors + same-sequence off-diagonal graph origin
 -> G_literal-fixed-color-full-top-spectral-dispersion;         OPEN

R-806
 -> G_centered-four-row-cofinal-Fejer-fusion;                   NOT PROVED
 -> graph-origin counterexample or multiple mixing;            NOT OBTAINED.
```

## Frozen inputs

```text
r795_literal_graph_invariant_release_attack.md
r797_metastable_double_cesaro_fusion_attack.md
r798_uniform_spectral_exclusion_graph_origin_attack.md
r799_crossed_partition_gram_variance_attack.md
r801_crossed_partition_source_tensor_decay_audit.md
r803_centered_four_row_cesaro_interchange_attack.md
centered_four_row_cesaro_interchange_attack_r803.sha256
```
