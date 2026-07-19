# R-701: even-flip orbit reduction, the honest transport LP, and a density wall

## 0. Verdict

Fix `r>=3`, let `O={0,...,2r-1}`, and retain the edge-disjoint
alternating matchings

```text
P={{0,1},{2,3},...,{2r-2,2r-1}},
Q={{1,2},{3,4},...,{2r-1,0}}.                       (0.1)
```

This round does **not** determine the supremum of the full R-696 positive
common-square program.  It gives an exact symmetry reduction, a finite
multi-marginal primal/dual formulation, and a uniform obstruction which
closes all low-density nonlinear completions.  It also identifies exactly
which diffuse sector remains after a hard pair-character line is excluded.

There are six conclusions.

1. Write `beta` for fair product measure on the honest R-696 signs

   ```text
   z_(x,w),        x in O, w in [r]^2.              (0.2)
   ```

   If `p=d lambda/d beta`, the crossed polynomial `W` is a sum of
   `|H_P||H_Q|` distinct Walsh characters.  Hence

   ```text
   ||W||_2^2=|H_P||H_Q|.                            (0.3)
   ```

   For the standard `P,Q`, the two cardinalities agree; write their common
   value as `h_r`.  Every positive atom law, with or without the additional
   face equations, satisfies the exact Parseval bound

   ```text
   |L(lambda)| <= h_r r^(-2r) sqrt(chi^2(lambda|beta)). (0.4)
   ```

2. Consequently a value-one completion needs

   ```text
   chi^2(lambda|beta) >= (r^(2r)/h_r)^2.             (0.5)
   ```

   At `r=3,4,5`, the exact thresholds are respectively

   ```text
   59049/3136,       4194304/363609,
   3814697265625/393058779136.                       (0.6)
   ```

   The last number is `9.7051572642...`.  In particular, if `0<=p<=M`,
   value one at `r=5` requires

   ```text
   M >= 4207756044761/393058779136
     =10.7051572642... .                             (0.7)
   ```

   Thus an honest single Boolean parity/quasigroup constraint (`p=0` or
   `2`), an arbitrary semibent Boolean decoder, and every mixture whose
   density stays below this threshold are uniformly excluded.  This uses
   the full orthogonal address Gram, not the rank-one proxy of R-696.

3. More generally, an honest uniform `q`-fold constraint has density
   `p=q 1_E`, `beta(E)=1/q`, and `chi^2=q-1`.  Therefore every such
   completion is strictly below one for

   ```text
   r=3: q<=19;       r=4: q<=12;       r=5: q<=10.  (0.8)
   ```

   For an elementary binary alphabet this leaves first the sizes
   `32,16,16`.  The surviving `q>=11` case at `r=5` is not declared
   feasible; (0.8) is a necessary density/rank threshold.

4. Averaging over the even occurrence-flip group is lossless and gives an
   exact positive orbit reduction.  Fix one reference address `w_*` and put

   ```text
   y_(x,w)=z_(x,w)z_(x,w_*),       g=product_x z_(x,w_*). (0.9)
   ```

   Every averaged density has the unique form

   ```text
   p(y,g)=a(y)+g b(y),       a(y)>=|b(y)|, E a=1,   (0.10)
   ```

   and

   ```text
   W(z)=g V(y),              E_lambda W=E[bV].      (0.11)
   ```

   Fair proper-product marginals after deleting any `P`- or `Q`-edge
   constrain only `a`:

   ```text
   E_(y_e) a(y)=1,           e in P union Q.        (0.12)
   ```

   The function `b` is invisible to every such deletion.  Thus the honest
   program retains arbitrary diffuse, high-rank all-odd payloads; it does
   not reduce to a hard pair character.

5. If the face equations on `b` are temporarily relaxed, positivity makes
   the remaining problem a standard finite hypergraph transport LP:

   ```text
   OPT_rel = r^(-2r) sup E[a(y)|V(y)|],
     a>=0, E_(y_e)a=1 for every e in P union Q,       (0.13)

   OPT_rel = r^(-2r) inf sum_e E phi_e,
     sum_e phi_e(y_(O\e)) >= |V(y)| pointwise.       (0.14)
   ```

   Finite LP duality gives equality.  The actual face-square optimum is at
   most `OPT_rel`.  A dual cover in (0.14) below `r^(2r)` would prove the
   desired soft gap; a high-density primal law still has to choose
   `b<=a` in the licensed face Fourier subspace.  Neither certificate is
   obtained here.

6. The feasible set is nonempty in the fully honest, uncollapsed model.
   The parity coloring `theta(x)=eta(x)=x mod 2` lies in both history masks.
   The law

   ```text
   p=1+product_x z_(x,(theta(x),eta(x)))             (0.15)
   ```

   is positive, has every proper role marginal fair for every matching,
   retains the orthogonal address arrays, and is transverse to the required
   `P` row and `Q` column faces.  Its crossed value is exactly

   ```text
   L=r^(-2r).                                       (0.16)
   ```

   This is only a normalization witness.  It is far below one.

The first unresolved finite assertion is therefore narrower than R-696's
raw atom list but still genuinely nonlinear: solve (0.10)--(0.14) after
restoring all row/column face equations in the all-even and all-odd Fourier
sectors, at density at least (0.7).  Excluding a hard pair-character equality
does not exclude this diffuse sector.  Conversely, a soft solution of this
finite LP would not repair the earlier bad-row-to-one-fixed-response gap.

---

## 1. Fourier form of the honest atom program

Put

```text
A=[r]^2,       Omega={+-1}^(O times A),
beta=uniform measure on Omega.                      (1.1)
```

Every probability law `lambda` on `Omega` has a density `p` relative to
`beta`, including laws with zero atomic weights.  For a matching `M`, let

```text
H_M={theta:O->[r]:
       theta(x)!=theta(y) for every {x,y} in M,
       (|theta^(-1){j}|)_(j<r)!=(2,...,2)}.          (1.2)
```

For `(theta,eta) in H_P times H_Q`, set

```text
chi_(theta,eta)(z)=product_(x in O)
                     z_(x,(theta(x),eta(x))),
W=sum_(theta,eta) chi_(theta,eta).                  (1.3)
```

### Proposition 1.1 (exact crossed Gram)

The characters in (1.3) are distinct nonconstant Walsh characters and

```text
E_beta W=0,
E_beta W^2=|H_P||H_Q|.                              (1.4)
```

#### Proof

Two pairs `(theta,eta)` and `(theta',eta')` select the same Walsh coordinate
at every occurrence exactly when both component maps agree at every
occurrence.  Thus the pairs are identical.  Distinct Walsh characters are
orthogonal under product measure.  Every displayed character has weight
`2r>0`, so it is centered.  Summing their squared norms proves (1.4).  QED.

For the alternating matchings, relabeling occurrences sends `P` to `Q`, so
`|H_P|=|H_Q|=:h_r`.  A small dynamic program gives

```text
r       transverse maps        balanced maps       h_r
3             216                   48              168
4           20736                 1440            19296
5         3200000                65280          3134720. (1.5)
```

Here `transverse maps=[r(r-1)]^r`; the balanced column counts ordered
different-color pairs whose total color multiplicities are all two.

Since `L=r^(-2r)E_lambda W` and `E_beta W=0`, Cauchy--Schwarz gives

```text
|L|=r^(-2r)|E_beta[(p-1)W]|
   <=r^(-2r)||p-1||_2 ||W||_2,
```

which is (0.4).  Notice what is and is not used.  Atom positivity is used
to interpret `p`; orthogonal address coordinates give (1.4).  No hard-line,
cut realignment, affine-code, or face assumption is inserted.  Adding those
constraints only shrinks the feasible set.

### Corollary 1.2 (bounded-density wall)

If `0<=p<=M` and `E p=1`, then

```text
chi^2(lambda|beta)=E p^2-1<=M-1.                   (1.6)
```

Hence

```text
|L|<=h_r r^(-2r)sqrt(M-1).                         (1.7)
```

Indeed `p^2<=Mp`.  Substitution of (1.5) gives (0.6)--(0.8).

The crude all-`r` estimate

```text
h_r<=[r(r-1)]^r
```

also yields

```text
|L|<=((r-1)/r)^r sqrt(M-1).                        (1.8)
```

Thus the strict obstruction is not a small-arity numerical accident.

---

## 2. Exact even-flip symmetry reduction

Let

```text
E={epsilon in {+-1}^O:product_x epsilon_x=1}        (2.1)
```

act by

```text
(epsilon z)_(x,w)=epsilon_x z_(x,w).                (2.2)
```

Every history character in (1.3) is multiplied by `product_x epsilon_x=1`.
The objective is therefore `E`-invariant.  Positivity, all fair role
marginals, literal row/column restriction, and the forward and adjoint face
equations are also invariant.  Averaging a feasible density over `E`
preserves feasibility and value.

Fix `w_* in A` and use (0.9), with `y_(x,w_*)=1`.  Product measure becomes
the product of:

```text
the independent uniform shapes y_x in {+-1}^(A\{w_*});
the independent base signs z_(x,w_*).               (2.3)
```

For fixed `y`, the group `E` is transitive on base-sign vectors with a fixed
value of `g`.  Hence an invariant density depends only on `(y,g)`.  The two
values in `g` have the unique expansion (0.10).  Positivity at both values
of `g` is exactly `a>=|b|`; normalization is `E a=1`.

For a history address `w_x=(theta(x),eta(x))`,

```text
product_x z_(x,w_x)
 =g product_x y_(x,w_x).                            (2.4)
```

Summing gives (0.11).

### Proposition 2.1 (proper marginals live only in `a`)

For an edge `e={x,x'}`, the marginal on all occurrence blocks outside `e`
is fair product if and only if

```text
E_(y_x,y_x') a(y)=1.                               (2.5)
```

The function `b` contributes zero to that marginal.

#### Proof

In the `a` term, summing the two omitted shape variables gives the density
seen outside `e`; the omitted base signs do not occur.  In the `gb` term,
`g` contains each omitted base sign to the first power.  Summing either one
of these fair signs makes the term zero, independently of `b`.  Thus the
outside density is exactly `E_(y_e)a`, proving the equivalence.  QED.

Applying Proposition 2.1 to all edges of `P` and `Q` proves (0.12).  Every
smaller proper role marginal follows by further marginalization.

This reduction answers an important typing question.  A hard pair phase is
one very small Fourier line inside `b`.  In contrast, `b` may be an arbitrary
function of all `2r(r^2-1)` shape bits, subject only to positivity and the
linear face equations.  Its Fourier rank can grow to the full atom-algebra
dimension.  Semibent, threshold, diffuse Boolean, and non-Boolean payloads
are all still present.

### 2.1 The all-odd face sector

The even-flip average leaves precisely two local parity types in the
original Walsh expansion:

```text
a-sector: every occurrence has even local Walsh degree;
b-sector: every occurrence has odd local Walsh degree.             (2.6)
```

On the `b`-sector, the forward and adjoint `P`-row identities have a simple
support consequence.  For a nonzero Walsh word `S=(S_x)_(x in O)`, either

```text
all S_x lie in one common address row a,
```

in which case its coefficient is linked to the lower row law, or

```text
for every {x,y} in P, the union S_x union S_y uses at least two rows. (2.7)
```

Indeed, if the target edge of one orientation lies in row `a`, the forward
identity forces every remote edge into row `a`; the adjoint identity gives
the converse.  Rerooting over all `P`-edges proves the dichotomy.  The
`Q`-column equations give the analogous statement with columns and
`Q`-edges.  Objective words lie in the fully transverse alternative in
both axes because `theta in H_P` and `eta in H_Q`.

If the finite program licenses additional matching/axis orientations, they
add further linear zeros and lower-face linkages.  They never turn the
arbitrary `b`-sector into one pair character.

---

## 3. The relaxed hypergraph transport primal and dual

Let

```text
Y_x={+-1}^(A\{w_*}),       Y=product_x Y_x,         (3.1)
```

with uniform product reference measure, and define `V` by (0.11).  Drop,
only for this section, the linear face restrictions on `a,b`.  For fixed
`a`, positivity permits `|b|<=a`, so the pointwise optimal choice for the
crossed objective is

```text
b(y)=a(y) sign(V(y))                                (3.2)
```

(with either sign at zeros).  Proposition 2.1 then gives the relaxed primal
(0.13).  It is still an honest positive-atom relaxation: no address signs
have been identified and no Gram rank has been dropped.

For each `e in P union Q`, introduce a real function `phi_e` of the shapes
outside `e`.  The finite Lagrangian is

```text
sum_e E phi_e
 +E a(y)[|V(y)|-sum_e phi_e(y_(O\e))].              (3.3)
```

The supremum over `a>=0` is finite precisely when the pointwise cover in
(0.14) holds.  Standard finite LP duality therefore proves equality of
(0.13) and (0.14).  No regularity or limiting theorem is involved.

The following symmetries can be imposed on primal or dual optimizers by
averaging:

```text
global permutations of the r row labels;
global permutations of the r column labels;
color-preserving automorphisms of the alternating P/Q cycle;
row-column transposition together with P/Q interchange.             (3.4)
```

Together with the even-flip quotient, (3.4) is the exact natural orbit
reduction.  It does not produce a small moment LP: one vertex shape still
has `2^(r^2-1)` states.  Replacing it by one bit is exactly the rank-one
collapse rejected in R-696.

Equation (0.14) is a concrete route to a strict theorem.  It is enough to
exhibit rational `phi_e` with

```text
sum_e E phi_e < r^(2r).                             (3.5)
```

Conversely, a relaxed primal value at least `r^(2r)` does not yet give a
licensed endpoint: its maximizing `b=a sign V` may violate (2.7) and the
lower-face coefficient linkages.

---

## 4. Honest nonlinear parity and quasigroup families

### 4.1 One full Boolean interaction

Let `F:Omega->{+-1}` be centered and suppose every forbidden proper-role
and face Fourier coefficient of `F` is zero.  Then

```text
p=1+tF,             |t|<=1                          (4.1)
```

is a positive honest atom law with all those linear constraints.  It can
be arbitrarily nonlinear and have a diffuse Walsh spectrum.  Nevertheless
`chi^2=t^2<=1`, so (0.4) gives

```text
|L|<=h_r/r^(2r)<1.                                  (4.2)
```

Thus a single diffuse Boolean hard constraint cannot be the missing soft
completion.  This is uniform in its Fourier rank.

### 4.2 Conditionally balanced two-end decoders

There is a particularly natural honest family which makes the distinction
from the collapsed OA explicit.  For every `P`-edge `e={x,y}`, let

```text
f_e:{+-1}^A times {+-1}^A -> {+-1}                  (4.3)
```

be balanced after conditioning on either endpoint.  Under `beta` put

```text
F=product_(e in P) f_e(z_x,z_y),       p=1+tF.      (4.4)
```

Deleting a `P`-role removes one centered decoder.  Deleting a `Q`-edge
integrates one endpoint from each of its two neighboring `P` decoders, and
conditional balance kills them.  Hence (4.4) has honest fair `P` and `Q`
proper-role marginals and the full independent sign arrays inside every
role.  Its face equations are not automatic; imposing them only selects a
subfamily.

Let `n=r^2`, and let

```text
A_e(u,v)=E[f_e(X,Y)X_uY_v].                          (4.5)
```

For every Boolean `f_e`, even without conditional balance,

```text
sum_(u,v)|A_e(u,v)|
 <= n-2^(1-4n)/n < n.                               (4.6)
```

To prove it, choose the sign matrix `B_uv=sign A_e(u,v)`.  Then

```text
sum|A_e| <= E|X^T B Y|,
E(X^T B Y)^2=n^2.                                   (4.7)
```

For `n>=3`, `|X^TBY|` is nonconstant.  Otherwise for every fixed `Y`, the
Rademacher sum `X dot (BY)` would have constant magnitude, forcing `BY` to
be one-sparse.  Flipping one coordinate of `Y` makes the difference of two
one-sparse vectors equal to twice a sign column of `B`, which has support
`n>=3`, a contradiction.  The uniform atom mass is `2^(-2n)` and distinct
values differ by at least two, so

```text
Var(|X^TBY|)>=2^(2-4n).                              (4.8)
```

Equations (4.7)--(4.8) and `sqrt(n^2-d)<=n-d/(2n)` give (4.6).

For a history character, the coefficient of (4.4) factors over `P`-edges
as the product of entries (4.5).  Summing even over **all** address choices,
instead of only `H_P times H_Q`, gives

```text
|L| <= [1-2^(1-4n)/n^2]^r <1.                       (4.9)
```

This is an exact rank-uniform strict gap for the two-end Boolean decoder
family.  The much stronger numerical bound (4.2) also applies because its
density is at most two.  Formula (4.9) is useful structurally: the strictness
comes from the honest pair-character Gram, while the collapsed R-696 proxy
replaced all `n^2` entries by aliases and escaped (4.7).

### 4.3 A `q`-fold constraint

If a finite quasigroup/orthogonal-array construction is uniform on an event
of product probability `1/q`, its density is

```text
p=q 1_E,       chi^2=q-1.                           (4.10)
```

This statement does not assume that its decoder is linear, affine,
coordinatewise, or low rank.  Combining (4.10) with (0.4) proves (0.8).
It also applies to convex mixtures whose pointwise density remains bounded
by the same `q`.

At `r=5`, a group-valued nonlinear proposal must therefore use at least
eleven density levels in this uniform-event sense; a binary group needs at
least four independent syndrome bits.  Such a high-density construction
can have enough `L2` budget, but positivity, both face filtrations, and the
transport dual (0.14) remain unverified.

---

## 5. A fully honest feasible normalization point

Let

```text
theta(x)=eta(x)=x mod 2.                             (5.1)
```

Every edge of `P union Q` joins opposite parity vertices, so both maps
split both matchings.  Their multiplicity vector is `(r,r,0,...,0)`, not
`(2,...,2)` for `r>=3`.  Hence

```text
(theta,eta) in H_P times H_Q.                       (5.2)
```

Let `chi_0=chi_(theta,eta)` and use (0.15).  It is nonnegative and has
mean one.  Every marginal omitting even one occurrence is fair product,
because integrating the selected sign at that occurrence kills `chi_0`.
In particular every proper role family for every perfect matching is fair,
so all corresponding conditional expectations are positive contractions
and every address pair character has the required orthogonal Gram.

For a `P`-row target edge, the two selected row labels in `chi_0` are
different; the same holds on every remote `P`-edge.  Therefore the top
interaction is invisible to an embedded single row on either side of the
forward/adjoint identity.  The `Q`-column statement is identical.  Since
the atom restrictions themselves commute, the literal square is retained.
The choice (5.1) is transverse even if both `P/Q` orientations are imposed
in both axes.

Walsh orthogonality gives

```text
E_lambda chi_0=1,
E_lambda chi_(theta',eta')=0 for every other history pair. (5.3)
```

Thus (0.16) follows.  This endpoint verifies that the reduced LP is not
empty, but supplies no large response.

---

## 6. What remains, including diffuse payloads

The hierarchy of finite obstructions is now:

```text
one honest history parity:                   L=r^(-2r);
any one bounded Boolean/semibent constraint: L<=h_r/r^(2r)<1;
any uniform q-fold constraint at r=5, q<=10: L<1;
full positive program at density >=10.705...: unresolved.             (6.1)
```

The last line includes laws with:

```text
arbitrary all-even shape density a satisfying the cycle deletion marginals;
an arbitrary all-odd, face-compatible b with |b|<=a;
Fourier rank growing through the full address atom algebra;
many simultaneous nonlinear syndromes or semibent payloads.          (6.2)
```

Therefore a theorem excluding a genuinely hard pair-character equality is
compatible with this report but does not solve its remaining branch.  A
hard line is a rank-one extremal statement; (6.2) can distribute the crossed
mass over unboundedly many small pair coefficients while keeping no
norm-preserved pair phase.  Bounds (0.4) and (4.9) are uniform in decoder
rank at fixed honest address alphabet, but (0.4) necessarily loses all force
when `chi^2` is allowed to grow without bound.  No rank-independent strict
gap for the unrestricted high-density program is proved.

There are two exact next targets:

```text
(A) construct a rational dual cover (0.14) with cost <r^(2r), preferably
    already at r=5, then restore the lower-face linkages;

(B) construct a high-density a,b pair meeting (0.10)--(0.12), all face
    Fourier equations, and E[bV]>=r^(2r), then audit every physical cut.
                                                                    (6.3)
```

Either is a finite result.  Neither by itself extracts one fixed response
from the original arbitrary signed bad row.

---

## 7. Checker and proposed registry entry

The exact checker is

```text
verify_r701_nonlinear_soft_lp.py.                    (7.1)
```

It independently verifies the history counts in (1.5), all rational
thresholds and `q` cutoffs, the even-flip invariant-character dichotomy,
the parity history (5.1), and the exact value of the honest normalization
law.  It uses no floating eigensolver or optimization package.

**Proposed registry entry.**

```text
R-701 (completed finite reduction; full soft optimum unresolved):
even occurrence-flip symmetrization writes every honest atom density as
p(y,g)=a(y)+g b(y), with a>=|b|; P/Q edge-deleted product marginals constrain
only a, while the crossed objective is E[bV].  Relaxing face equations gives
an exact cycle multi-marginal transport primal and pointwise-cover dual.
Orthogonal-address Parseval forces chi^2 >=(r^(2r)/h_r)^2 for value one; at
r=5 this is 9.705..., excluding every density <=10.705..., every single
Boolean/semibent constraint, and every uniform q-fold OA with q<=10.  A
conditionally balanced honest two-end Boolean decoder has a separate exact
rank-uniform gap.  The surviving branch is a high-density diffuse all-odd
face-compatible payload; no dual gap or value-one completion is proved, and
bad-row extraction remains earlier.
```

**R-701 status.**  Exact symmetry/transport reduction and low-density no-go
completed.  No licensed value-one law and no strict bound for arbitrary
high-density positive laws is obtained.
