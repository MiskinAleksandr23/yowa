# R-772: ordered root-neutral fans and response-triangular transfer

## 0. Verdict

There is a useful missing implication, but it is conditional on a stricter
chronology than the words "a finite fan and a common completion" by
themselves express.

Suppose a root-neutral fan is obtained by varying one genuine coordinate of
one already frozen nested response table, that coordinate occurs **before**
the remaining common suffix, and all the resulting histories are pointwise
R-730 legal.  If the natural (pre-transpose) table has a positive iterated
limit, then for every finite `M` one may choose `M` late fan values and one
common later suffix for which **every** natural response is positive.  This
is only a finite maximum-of-thresholds argument, but its quantifier order is
binding.

There is then an exact response-triangular gain which was not used in the
standalone Bessel selection statement of R-771C.  Write, on branch `j`,

```text
A_j = natural marked response,
B_j = exactly transported physical marked response,
A_j-B_j=Delta_j.                                  (0.1)
```

R-767A gives `Delta_j` as one fixed finite response-weighted sum of
one-coboundary insertion coefficients.  If the root-neutral fan gives the
R-771 path-Bessel estimate for every member of that frozen finite sum, with
its reader common across the fan, then

```text
sum_(j<=M)|Delta_j|^2 <= C_*                       (0.2)
```

with `C_*` independent of `M`.  Consequently, if
`Re A_j>=c>0` on the fan, at most `4C_*/c^2` branches can have
`Re B_j<c/2`.  Thus the transported signed cross response is retained on a
fraction

```text
1-O(1/M),                                          (0.3)
```

not merely on an unspecified positive-density subfamily.  This uses the
actual signed identity (0.1); it does not replace a physical cross response
by a grouped self-square.

Accordingly, in the genuinely ordered/free branch, response retention is
not an additional axiom.  It follows from the positive natural iterated
limit plus the common-root Bessel bound.  The remaining geometric gate is

```text
G_ordered-legal-root-fan:
  arbitrarily large root-neutral, fully cross-separated fans occur as
  one cofinal coordinate before a common admissible suffix in the same
  frozen R-767 response chart.                         (0.4)
```

Neither transverse incidence nor R-767's finite-family quantizer proves
(0.4).  A nominal free digit may lie on the wrong side of an already frozen
R-730 band, may change the root reader in another hierarchy level, or may
produce only separate branchwise completions.  In those cases the new
argument does not apply.

Two proposed ways of manufacturing (0.4) were also audited.

1. Passing to `T times Bernoulli` is legitimate: twofold mixing and the
   least failed mixing order are preserved.  An auxiliary uniform randomizer
   gives a **universal boundary-null stochastic quantizer** and retains the
   R-749 grouped lower frame on every exact orthogonal completed flat.  This
   is a real regularity improvement.
2. It does not create a previsible common physical label.  The sampled label
   still reads the completed flat; randomizers at separated physical times
   are independent; and reusing one randomizer keeps a common anchor or
   requires row-dependent colors.  The binary stochastic kernel has the
   same exact `+1,0,-1` cross-chart stress as R-762, even with equal masses
   and exact inverse weights.
3. Ryzhikov's Choice Lemma would give a weighted majority if the grouped
   protected law were already an affine barycenter of almost invariant
   root-neutral branch laws.  No such barycenter is available.  Conditional
   squaring is quadratic, the atom polarizations are signed, and the only
   immediately available same-history graph approximants have the common
   weak component/Gram floor of R-771C.

The exact ledger is

```text
one frozen ordered response table + positive iterated value
+ M cofinal fan values before one common suffix
 -> all M natural responses positive;                            PROVED

uniform common-root Bessel bounds for the exact finite R-767 defect
 -> l2 branch bound (0.2);                                      PROVED

the two preceding lines + A_j-B_j=Delta_j
 -> transported response on 1-O(1/M) branches;                  PROVED

root-neutral incidence + an unspecified common completion
 -> the ordered-table premise;                                  NO ARROW

T -> T times Bernoulli
 -> preservation of the least failed mixing order;              PROVED

fixed stochastic quantizer on the Bernoulli extension
 -> universal boundary-nullity and grouped lower-frame retention;
                                                                  PROVED

that stochastic quantizer + finite binning of p_gamma
 -> positive physical cross response;                            FALSE
                                                     binary +1/0/-1 stress

Choice Lemma/extremality
 -> response majority;                                          CONDITIONAL
                                      on an absent affine almost-invariant
                                      branch barycenter

G_ordered-legal-root-fan;                                       OPEN
root-address lock -> protected response collision;              OPEN.
```

No nonproduct graph cluster, counterexample, or proof of universal multiple
mixing is constructed.

---

## 1. A common-completion lemma with the correct quantifiers

The basic point is elementary enough that it is easy to use it in the wrong
order.

### Lemma 1.1 (finite fan inside one nested table)

Let

```text
F(t,s_1,...,s_k)                                   (1.1)
```

be a bounded complex array on countable directed tails.  Assume every
successive inner limit exists and

```text
g(t)=lim_(s_1) ... lim_(s_k) F(t,s_1,...,s_k),
lim_t g(t)=G.                                      (1.2)
```

For every `epsilon>0`, `M<infinity`, and lower tail bound `H`, there are
distinct `t_1,...,t_M>=H` and **one** suffix
`(s_1,...,s_k)` such that

```text
|F(t_j,s_1,...,s_k)-G|<epsilon,       1<=j<=M.     (1.3)
```

The same conclusion holds for a frozen finite catalogue of arrays.  At each
suffix choice one may additionally impose finitely many **eventual-tail**
legality/determining conditions, or restrict to one explicitly supplied
jointly cofinal admissible set.  Mere separate cofinality of several sets is
not enough: two cofinal subsets of a directed set can have empty
intersection.

#### Proof

Choose the `t_j` beyond the outer threshold in (1.2).  For this finite list,
choose `s_1` beyond the maximum of the `M` convergence thresholds for the
first inner limit and the finitely many current eventual-tail legality
thresholds (or choose it in the declared jointly cofinal admissible set).
With that `s_1` fixed, choose `s_2` in the same way, and continue.  Split the
error budget among the `k+1` choices.  A frozen finite catalogue merely
enlarges each finite maximum.  QED.

The lemma remains valid if the fan values themselves are selected
recursively to impose complete cross-history separation: at the `j`-th
selection there are only finitely many old histories and finitely many
occurrence windows to avoid.  What is not automatic is that the R-730 legal
set is cofinal in this coordinate while the old prefix is fixed.  That is a
hypothesis of the application, not a consequence of Lemma 1.1.

### 1.1 Interface with the R-767 quantizer chronology

At fixed depth, the candidate fan indices and all of their inner row/column
limit laws form a countable family.  R-767C's grid lemma may therefore be
applied in the order

```text
extract all countably many unmarked fiber laws
 -> choose one boundary-null grid
 -> freeze atoms, weights and the polynomial catalogue
 -> choose the finite late fan and its still later common suffix.       (1.4)
```

This repairs the invalid order

```text
choose finite physical rows
 -> choose a grid from their limiting laws
 -> claim the new hard grid already approximated those old rows.        (1.5)
```

After (1.4), Lemma 1.1 applies to the actual frozen hard response, because
Portmanteau is licensed at every inner and outer law in the countable
family.  If the positive natural response has

```text
Re G>=2c>0,                                        (1.6)
```

then the fan may be chosen with `Re A_j>=c` for every `j`.

This conclusion uses one table.  If changing `t` changes which variable is
sent first, changes the root atom/reader, or rebuilds a different response
array with a branch-dependent completion, (1.2) is absent.  Merely calling
the final indices a "common later scale" does not supply it.

---

## 2. Exact phase and weighted-majority lemmas

The finite pigeonhole step has a precise useful form once a positive
barycenter is actually known.

### Lemma 2.1 (bounded signed barycenter majority)

Let `w_j>=0`, `sum_j w_j=1`, `|z_j|<=B`, and suppose that for one fixed
phase `theta`

```text
Re[e^(-i theta) sum_j w_j z_j]>=c>0.               (2.1)
```

For every `0<=tau<c`, the set

```text
J_tau={j:Re[e^(-i theta)z_j]>=tau}                 (2.2)
```

has weight

```text
sum_(j in J_tau)w_j >=(c-tau)/(B-tau).             (2.3)
```

If additionally `max_j w_j<=C/M`, then

```text
|J_tau|/M >=(c-tau)/[C(B-tau)].                    (2.4)
```

#### Proof

If `rho` is the weight in (2.2), then the left side of (2.1) is at most

```text
rho B+(1-rho)tau=tau+rho(B-tau).
```

Rearrange.  The atom bound gives `rho<=C|J_tau|/M`.  QED.

Thus a positive convex barycenter plus diffuse weights really would give
the desired density.  A single branch of weight one, or no barycenter
identity, gives nothing.

### Lemma 2.2 (finite phase sector)

If a set of total weight at least `rho` satisfies `|z_j|>=a`, partition the
circle into `K>=3` equal sectors.  One sector has weight at least `rho/K`;
after rotating by its center phase, every response in that sector has real
part at least

```text
a cos(pi/K).                                       (2.5)
```

This is useful only when a common phase rotation is licensed in the frozen
polarization catalogue.  It cannot turn zero cross responses into nonzero
ones, and it does not align the chosen sector with the sign of the original
physical endpoint unless that sign has already been related to the fan.

---

## 3. Response-triangular Bessel fusion

The natural and exactly transported catalogues are not unrelated scalars.
Their difference is the exact R-767A defect.

### Proposition 3.1 (finite-catalogue triangular transfer)

Fix a finite response index set `mathcal A`.  On `M` histories suppose

```text
A_j-B_j=Delta_j,
Delta_j=sum_(alpha in mathcal A)c_alpha D_(alpha,j),              (3.1)
```

where `A_j,B_j` are the actual natural and transported signed marked
responses.  Suppose, for each `alpha`,

```text
D_(alpha,j)=<y_alpha,h_(alpha,j)>,
||Gram(h_(alpha,1),...,h_(alpha,M))||_op<=C_alpha,
||y_alpha||_2<=R_alpha,                            (3.2)
```

with the same `y_alpha` for all branches.  Put

```text
C_*=[sum_alpha |c_alpha| sqrt(C_alpha)R_alpha]^2.  (3.3)
```

Then

```text
sum_(j<=M)|Delta_j|^2<=C_*.                        (3.4)
```

If a set `J_0` of at least `rho M` branches satisfies, for one fixed phase,

```text
Re[e^(-i theta)A_j]>=c,                            (3.5)
```

then all but at most `4C_*/c^2` members of `J_0` satisfy

```text
Re[e^(-i theta)B_j]>=c/2.                          (3.6)
```

#### Proof

The analysis-map bound in (3.2) gives

```text
sum_j|D_(alpha,j)|^2<=C_alpha R_alpha^2.           (3.7)
```

Minkowski's inequality in `ell^2({1,...,M})` proves (3.4).  If (3.5)
holds but (3.6) fails, then

```text
|Delta_j|>=Re[e^(-i theta)Delta_j]>c/2.            (3.8)
```

Each such branch consumes more than `c^2/4` of (3.4).  QED.

For fixed `rho>0`, the retained density is `rho-O(1/M)`.  Under Lemma 1.1,
`rho=1`.

### 3.1 Why this is exactly typed for the R-767/R-771 interface

For one frozen hard atom/polynomial catalogue, R-767A gives (3.1) by the
commutative product telescope.  Every `D_(alpha,j)` has one special leaf

```text
d_alpha=U^[L_alpha]f_alpha-U^[R_alpha]f_alpha       (3.9)
```

and one transverse-cycle tail.  If the fan is root-neutral for that term,
the side leaf, root orbit color, atom weight, arm, phase, and reader are
fixed across `j`.  R-771A/C then gives (3.2) when the complete off-diagonal
edge windows are simultaneously separated.  Since the catalogue is fixed
and finite, the histories can be thinned for all `alpha` at once, and the
constant (3.3) is independent of `M`.

No positivity was inserted into `Delta_j`.  The conclusion uses only the
signed equality `B_j=A_j-Delta_j`.  The abstract R-771 stress

```text
R_j=D_j=1_(j=1)                                   (3.10)
```

does not contradict Proposition 3.1: if one tried to set a common positive
baseline `A_j=1`, then its required defects would be `1-R_j`, whose squared
sum is `M-1`, violating (3.4).

### 3.2 The smaller coboundary triangle

The special leaf also has the pointwise identity

```text
d(L,R)=d(L,t)+d(t,R).                              (3.11)
```

With one unchanged reader and tail this yields

```text
D(L,R)=D(L,t)+D(t,R).                              (3.12)
```

For every intermediary `t`, a positive real part on the left forces one of
the two right terms to have at least half that real part; a two-color
pigeonhole makes the same orientation occur on at least half the fan.

Equation (3.12) alone is not a decay proof.  Both coboundaries on the right
move with `t`, so neither family has the fixed `d` required by (3.2), and a
chain telescope can concentrate its entire value on one edge.  The useful
triangle is (3.1): the Bessel-controlled full defect is subtracted from a
separately retained natural response.

---

## 4. The Bernoulli randomizer proposal

### 4.1 Passing to an auxiliary Bernoulli factor is licensed

Let `S=T times B`, where `B` is a Bernoulli shift.  If `T` is mixing, so is
`S`.  If `T` is mixing through order `r-1`, then so is `S`, by checking
simple tensor tests and using multiple mixing of `B`.  If `T` fails order
`r` along a pairwise-separated signed time array, the same tests tensored
with `1` show that `S` fails along exactly that array.  Hence the least
failed order, including the full signed separation quantifier, is
preserved.

It is therefore legitimate to audit an auxiliary iid randomizer on the
product extension of a hypothetical counterexample.

### 4.2 Universal stochastic continuity quantizer

Let `Z` take values in a compact metric box.  Choose a finite continuous
partition of unity

```text
phi_gamma(Z)>=0,       sum_gamma phi_gamma(Z)=1,   (4.1)
```

subordinate to balls of radius `h` around representatives `c_gamma`.  Let
`U` be uniform on `[0,1]`, independent of `Z`, and define `L=gamma` by the
usual cumulative intervals of lengths `phi_gamma(Z)`.  Then

```text
E(|Z-c_L|^2 | Z)<=h^2.                             (4.2)
```

Every atom boundary is contained in finitely many graphs

```text
U=sum_(delta<=gamma)phi_delta(Z).                  (4.3)
```

Conditional Lebesgue measure of each graph is zero.  Thus the atoms are
continuity sets for **every** law whose `U` coordinate remains independent
uniform, without choosing a grid translate after the limiting laws.
Moreover, an `epsilon`-strip about all boundaries has probability
`O(m epsilon)` uniformly over the law of `Z`; continuous cutoffs therefore
give a law-uniform hard-to-soft approximation.

If `v` is the reconstructed coordinate, (4.2) and the best-approximation
property give

```text
||v-E(v|L)||_2<=h.                                 (4.4)
```

On an exact R-749 orthogonal word flat with `N` word vectors and `m` labels,

```text
T=||P_Lv||_2^2>=||v||_2^2-h^2,
D=N^(-1)sum_w||P_LX_w||_2^2<=m||q||_2^2/N.        (4.5)
```

The old fourth-moment rare-atom deletion is unchanged.  Hence the
stochastic label gives a uniform grouped lower frame on the exact completed
flat.  This genuinely removes the fixed-hard-boundary stress of R-767 for
this newly chosen label.

### 4.3 It is not previsible input and does not fix the cross chart

The sampling rule is fixed before the history, but `L` still reads `Z`.
When `Z` is the completed moving flat, the output label is not measurable
before the future scale which enters that flat.  A randomized algorithm
chosen before its input is not an output known before its input.

At distinct physical graph times the Bernoulli randomizers are independent.
After integrating them out, two arm labels have the matching kernel

```text
K(z,w)=sum_gamma phi_gamma(z)phi_gamma(w)/p_gamma. (4.6)
```

This is a canonical soft cross chart, but it need not be positive on the
physical response directions.  In the exact binary case put

```text
phi_+(z)=(1+z)/2,       phi_-(z)=(1-z)/2,
p_+=p_-=1/2.                                      (4.7)
```

Then

```text
K(z,w)=1+zw.                                      (4.8)
```

The centered response is therefore `E[ZW]`.  Identical fair signs give
`+1`, independent fair signs give `0`, and opposite signs give `-1`.
All three cases have the same two atom masses, the same fixed stochastic
rule, exact boundary-nullity, and the same inverse weights `2`.  Finite
binning of the `p_gamma` cannot distinguish them.

To reuse one common `U` on both arms, one must either keep an explicit
shared anchor or pull a remote randomizer back by a branch-dependent shift.
The first option reintroduces R-762's shared-anchor residual/nonproper face;
the second makes the occurrence color depend on the row and has the exact
adaptive shift cancellation of R-770.  Neither supplies a common fixed
root reader on a Bessel fan.

Thus the randomizer is a useful universal continuity device.  It does not
prove (0.4) or a positive interleaved response.

---

## 5. Choice Lemma and extremality

Ryzhikov's Choice Lemma, as used in the rank-one spraying proof, has the
right conclusion but stronger premises.  A weighted average of almost
invariant positive measures which approaches one ergodic invariant measure
has a weighted majority of components approaching that measure.  See
[Ryzhikov, *Around Kalikow's theorem on multiple mixing*, Section 1](https://arxiv.org/html/2607.11852).

If the present fan supplied positive branch laws `nu_(M,j)` and weights
`w_(M,j)` such that

```text
bar nu_M=sum_j w_(M,j)nu_(M,j) -> rho,
average invariance defect ->0,
rho ergodic,                                          (5.1)
```

then the Choice Lemma, followed by Lemma 2.1 for a frozen response test,
would indeed give a weighted response majority.  Diffuse weights would turn
it into a cardinal-density statement.

Three exact failures prevent applying it here.

### 5.1 The grouped protected square is not an available affine branch law

If a conditional kernel were formally decomposed as

```text
kappa_x=sum_j w_j kappa_(x,j),                     (5.2)
```

then its conditional square would be

```text
kappa_x tensor kappa_x
 =sum_(i,j)w_iw_j kappa_(x,i) tensor kappa_(x,j),  (5.3)
```

not the same-index barycenter

```text
sum_j w_j kappa_(x,j) tensor kappa_(x,j).          (5.4)
```

The missing `i!=j` terms are exactly cross-chart data.  The R-749 law

```text
sum_gamma p_gamma bar(kappa)_gamma
                    tensor bar(kappa)_gamma       (5.5)
```

is a positive barycenter over atom-conditioned kernels, but those
conditioned measures are weighted objects, not unweighted legal
root-neutral graph histories.  Conditioning on the completed label also
does not make the components almost invariant.

At the scalar level the corresponding identity is

```text
|sum_j w_j a_j|^2
 =sum_j w_j|a_j|^2
  -(1/2)sum_(i,j)w_iw_j|a_i-a_j|^2.               (5.6)
```

It gives a useful Jensen inequality for genuine self-squares, but the
physical atom response is a signed cross pairing.  Polarization writes that
pairing as a signed combination of positive squares; the signed combination
is not a probability barycenter to which extremality applies.

### 5.2 Randomizer fibers are not almost invariant

On a Bernoulli shift, the event `C={U_0<1/2}` and its unit translate are
independent and

```text
mu(C triangle T^(-1)C)=1/2.                       (5.7)
```

Conditioning on a stochastic-label fiber therefore produces no
almost-invariant fiber family.  Averaging the fibers reconstructs the
invariant product law, but ergodicity cannot select a typical noninvariant
fiber close to that law.  Rank-one tower dust supplies almost invariance;
an iid anchor does not.

### 5.3 The available ergodic approximation has the wrong Gram geometry

Many graph approximants of one fixed history may all approach the same
ergodic cluster and hence retain every fixed response test.  For their
conditional tails, however,

```text
Z_j -> V_kappa h             weakly,
lim_i lim_j <Z_i,Z_j>=||V_kappa h||_2^2.           (5.8)
```

If the response is nonzero, the common weak component is nonzero.  These
are precisely the branches ruled out as a Bessel packet by R-771C.  Genuinely
different root-neutral histories can have the desired Bessel geometry, but
no affine barycenter (5.1) relating them to the grouped protected law is
known.

Choice/extremality therefore reproduces the rank-one route only after the
missing spatialization/barycenter theorem has already been supplied.

---

## 6. Exact one-`T` concentration stress

The distinction between a common completion and an ordered retained table
has an exact Bernoulli-Walsh model which also keeps the special coboundary.

Let `(xi_k)_(k in Z)` be independent fair signs.  Choose distinct integers

```text
L,R,N,q_1,...,q_M                                  (6.1)
```

as far apart as desired, and put

```text
d=xi_L-xi_R,
x=xi_(q_1)xi_N,
h_j=xi_L xi_(q_j)xi_N.                            (6.2)
```

The factor `xi_N` is one common later completion attached to every branch.
Walsh orthogonality gives

```text
<x,d h_j>=1_(j=1),
<h_i,h_j>=1_(i=j).                                (6.3)
```

Thus the root reader and special coboundary are common, the remote packet is
perfectly Bessel, all displayed colors are fixed translates on one
Bernoulli source, and the completion is literally common, yet only one of
`M` branches has response.  Multiplying the matching branch by `-1` gives
the opposite sign without changing any one-arm marginal.

This is not a proper-product nonproduct graph cluster and not a typed
R-767 response table.  Its purpose is exact: root-neutral/Bessel syntax plus
a common factor does not imply (1.2), an affine barycenter, or response
retention.  Proposition 3.1 escapes the stress only because it additionally
uses the exact natural-minus-transported identity and a positive natural
response on every selected branch.

---

## 7. Remaining gate

The free branch of `G_root-fiber-release` can now be sharpened.

### `G_ordered-legal-root-fan`

For arbitrarily large `M`, produce one fan inside one frozen R-767 nested
table such that

1. the fan coordinate occurs before a common later suffix and its natural
   response has the positive grouped iterated limit;
2. all `M` physical histories with one common suffix, including the exact
   transported adjacent-swap chart being evaluated, are pointwise R-730
   legal;
3. the two root occurrences, hard atom, arm, phase, side coboundary and root
   reader, conditional graph operator and response chart are common for
   every R-767 insertion term; and
4. after grouping every persistent endpoint collision, the complete remote
   edge windows are simultaneously cross-history separated for every term.

Lemmas 1.1 and Proposition 3.1 then give a `1-O(1/M)` transported
response-retaining family, and the R-771 Bessel selection gives a branch
with arbitrarily small corner defect and positive physical response.

The gate is narrower than the previous formulation because it removes
response density as an independent premise.  It is stronger geometrically:
the free digit must have the correct position in the actual response
chronology, not merely be an algebraically root-neutral address variation.

If no such ordered fan exists, the response is root-address locked.  Turning
that lock into a protected collision of positive response mass remains the
other half of `G_root-fiber-release`/`G_row-release` and is not proved here.
