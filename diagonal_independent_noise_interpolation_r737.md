# R-737: diagonal-to-independent address noise with physical typing

## 0. Verdict

There is an exact conditional diagonal-to-independent theorem, but ordinary
noise stability is only one of its inputs.  It does not by itself overcome
the physical address normalization.

At an even amplified arity `R`, let

```text
W_d=[R]^d,       N=|W_d|,
E_d=binom(W_d,2),       M=|E_d|=N(N-1)/2.             (0.1)
```

The unit all-role common-edge diagonal and the unit independent edge-flat
vector are

```text
b_(M,R)=M^(-1/2)sum_(e in E_d)delta_e^(tensor R),
z_(M,R)=M^(-R/2)sum_(e_1,...,e_R)delta_(e_1) tensor...
                                      tensor delta_(e_R). (0.2)
```

They satisfy

```text
<b_(M,R),z_(M,R)>=M^((1-R)/2),                       (0.3)
Proj_CI b_(M,R)=0.                                   (0.4)
```

Here `CI` means that the `2R` endpoints of the `R` edges are all distinct.
Thus the canonical coordinatewise uniform-resampling projection pays the
dimension loss (0.3), while the direct support of the common-edge vector is
disjoint from the desired sector.  No statement about an arbitrary
contraction is made.  Any successful interpolation must contain a new
physical intertwining statement, not merely a bound on Boolean degree.

The conditional theorem proved below uses three separately typed hypotheses.

1. **Cell-noise tightness.**  The moving R-445 response has a uniform
   Efron--Stein/Bonami noise-stability modulus, or a uniform influence tail,
   in a specified common product-address representation.  This gives a fixed
   cell-degree truncation.
2. **Fixed base tensor provenance.**  The truncated response is compiled by
   one finite canonical-flat R-519 pair-local catalogue from finitely many
   copies of the fixed base cochannel payload `y=Cf`, with a global component
   `ell1` bound and fixed cuts.  A fixed bounded algebraic-tensor approximation
   to `y` then gives depth-independent local projective rank, coefficient
   mass, and factor bounds.
3. **Normalized rematching stability.**  For the literal chronological
   coefficient field, the unit-normalized hybrid coefficient changes by
   `o(1)` when one more physical role edge is split from the common edge.  All
   hybrids retain their correct partition normalization.

Under these hypotheses, a positive unit-normalized coefficient on one
explicit initial address partition transfers along a declared refinement
chain to the fully independent edge-flat coefficient.  At the last hybrid the
exact scale is

```text
(c_N sigma^2)^R M^(-R/2)=(2 sigma^2/N)^R,
c_N=2sqrt(M)/N=sqrt(2(N-1)/N).                       (0.5)
```

R-478 removes every cross-role endpoint collision, leaving the globally
complete-injective `N^(-R)` endpoint.  The fixed payload approximation puts it
inside the uniform R-733 class, so R-506/R-516 force it to zero.  This
contradicts the transferred positive lower bound.

The actual one-`T` identities do not supply hypothesis 1, the pair-compiler
clause of hypothesis 2, or hypothesis 3.  R-425 conditional squaring
duplicates a completed remote configuration; it does not
independently resample its address coordinates and does not intertwine the
normalized partition hybrids.  The generic R-519 protected Gram diagonal is
a `t`-block ket/bra matching, not the all-role common-edge vector in (0.2), and
no positive unit-normalized aggregate on either partition is presently
derived from `beta`.  Noisy parity has exact common-versus-grid overlap
`N^((1-s)/2)`, and high Walsh modes have noise eigenvalue `rho^N`.
The R-736 product-majority tests are almost invariant under every finite set
of genuine Koopman shifts while their address-noise stability fails
maximally as their lower degree tends to infinity.  Hence stationarity,
ordinary mixing, and the conditional-square identity do not imply the needed
address-noise theorem.

The sharp sufficient new statement isolated by R-737 is therefore:

> Starting from the marked R-445 coefficient, construct in one chronological
> hierarchy a positive unit-normalized response on one explicitly typed
> initial edge partition, with a uniformly tight finite canonical-flat
> R-519 pair-local compiler, and prove that its normalized
> partition-refinement influences to the discrete partition have total
> `o(1)`.

This lemma is sufficient by the theorem below and is open.  R-737 proves no
full origin bridge and no counterexample to multiple mixing.

---

## 1. The normalized address partition lattice

Let the `R` slots index the pair occurrences in the two arms of the R-519
quadratic coefficient: there are `t=R/2` edge slots in the ket arm and `t` in
the bra arm.  For a partition `pi` of `[R]`, define its unit address vector

```text
v_(N,pi)
 =M^(-|pi|/2)
   sum_((e_B)_(B in pi) in E_d^|pi|)
       tensor_(i=1)^R delta_(e_(B_pi(i))).            (1.1)
```

The summands are orthonormal, so

```text
||v_(N,pi)||_2=1.                                    (1.2)
```

Let

```text
pi_k={{1},...,{k-1},{k,k+1,...,R}},       1<=k<=R.   (1.3)
```

Then `pi_1` is the extreme all-role common-edge partition and `pi_R` is the
discrete partition,

```text
v_(N,pi_1)=b_(M,R),       v_(N,pi_R)=z_(M,R).        (1.4)
```

Equation (0.3) follows because exactly `M` common-edge tensors occur in both
sums:

```text
<v_(N,pi_1),v_(N,pi_R)>
 =M M^(-1/2)M^(-R/2)=M^((1-R)/2).                   (1.5)
```

More locally, exactly `M^k` tensors match between two adjacent nodes, so

```text
<v_(N,pi_k),v_(N,pi_(k+1))>=M^(-1/2).               (1.6)
```

The ordinary R-519 protected Gram diagonal has a different partition.  With
the first `t` slots in the ket arm and the next `t` in the bra arm, it is

```text
pi_pair={{i,i+t}:1<=i<=t},             |pi_pair|=t.  (1.7)
```

The `t` matched edges in (1.7) may be mutually endpoint-disjoint; only each
ket edge is tied to its corresponding bra edge.  Neither R-425 nor R-519
identifies (1.7) with the one-block `pi_1`.

More generally, fix any explicitly typed initial partition `pi_0` and any
chain

```text
pi^(0)=pi_0 prec pi^(1) prec ... prec pi^(L)=pi_R,   (1.8)
```

where every step splits one block.  The conditional theorem below applies to
this declared chain.  The extreme chain (1.3) is only the simplest notation.

Every tensor in `v_(N,pi_1)` repeats the same two endpoints in all roles, so
it has only two distinct endpoints among `2R`; this proves (0.4).
More generally, every nondiscrete partition repeats an edge in at least two
role slots and has zero literal CI support.  At the discrete node,

```text
||Proj_CI v_(N,pi_R)||_2^2
 =(N)_(2R)/(2^R M^R) ->1                             (1.9)
```

for fixed `R`, where `(N)_(2R)` is the falling factorial.

For comparison, let

```text
P_z=|z_M><z_M|,
z_M=M^(-1/2)sum_e delta_e.                          (1.10)
```

The coordinatewise resampling projection satisfies

```text
P_z^(tensor R)b_(M,R)=M^((1-R)/2)z_(M,R).           (1.11)
```

Thus the canonical tensor product of coordinatewise uniform-resampling
projections sends the unit common-edge vector to an attenuated independent
flat vector.  This is not a claim about every contraction: the abstract
rank-one contraction `|z_(M,R)><b_(M,R)|` has no physical coordinatewise
resampling provenance.  Renormalizing (1.11) by `M^((R-1)/2)` is precisely the
unbounded canonical-resampling compensation that must be replaced by physical
origin information.

Generic positivity supplies no substitute.  For the positive contraction

```text
P=|v_(N,pi_1)><v_(N,pi_1)|,
```

the energy on the `k`-block hybrid is exactly

```text
<v_(N,pi_k),P v_(N,pi_k)>=M^(-(k-1)).               (1.12)
```

Thus unit diagonal energy can decay by a factor `M^(-1)` at the very first
refinement.  The `o(1)` total influence required later is a substantive
normalization-compensating intertwining hypothesis, not a consequence of
positive semidefiniteness.

---

## 2. Cell-noise stability gives bounded degree, and only bounded degree

This section is conditional on a genuine product-address representation.
Let

```text
H_d=direct_sum_(A subset C_d) H_(d,A),
P_(d,A):H_d->H_(d,A)                                 (2.1)
```

be an orthogonal Efron--Stein decomposition by finite physical cell sets.
Define the Bonami noise operator

```text
T_(d,rho)=sum_(A subset C_d)rho^|A| P_(d,A),
0<rho<1,                                             (2.2)
```

and the degree truncation

```text
P_(d,<=K)=sum_(|A|<=K)P_(d,A).                       (2.3)
```

### Lemma 2.1 (uniform noise stability implies degree tightness)

Let `h_d in H_d`, `||h_d||<=1`, and suppose

```text
alpha(rho):=sup_d||h_d-T_(d,rho)h_d||_2 ->0
                                      as rho up 1.   (2.4)
```

Then

```text
lim_(K->infinity)sup_d||(I-P_(d,<=K))h_d||_2=0.      (2.5)
```

More quantitatively,

```text
||(I-P_(d,<=K))h_d||_2
 <=alpha(rho)/(1-rho^(K+1)).                         (2.6)
```

#### Proof

Orthogonality gives

```text
||h_d-T_(d,rho)h_d||_2^2
 =sum_A(1-rho^|A|)^2||P_(d,A)h_d||_2^2.             (2.7)
```

On `|A|>=K+1`, the scalar is at least `1-rho^(K+1)`.  Remove the lower
degrees from the sum and take square roots.  Choose `rho` uniformly close to
one and then `K` so that the denominator is bounded away from zero.  QED.

There is an influence alternative.  If

```text
I(h_d)=sum_A |A| ||P_(d,A)h_d||_2^2<=I_*             (2.8)
```

uniformly, then

```text
||(I-P_(d,<=K))h_d||_2^2<=I_*/(K+1).                 (2.9)
```

These conclusions are exactly degree tightness.  They do not identify which
address-incidence partition supports the low-degree mass.  In particular the
entire truncation may lie in the collision diagonal (1.4), where its CI
projection is zero.

The hypothesis itself is not currently available in the physical hierarchy.
The completed slab law `eta_d` is not a product over all word cells, so there
is no licensed operator (2.2) on arbitrary slab functions merely from proper
low-cell marginals.  Any use of Lemma 2.1 must first construct the product-
address noise or a typed substitute.

---

## 3. Fixed base tensor approximation gives uniform local complexity

Let the fixed base cochannel payload lie in the remote top tensor space

```text
y=Cf in tensor_(j=1)^s L2_0(mu).                     (3.1)
```

Bounded centered algebraic tensors are dense there.  Hence for every
`delta>0` there are a fixed `J`, centered bounded factors, and coefficients

```text
y^(J)=sum_(a=1)^J c_a tensor_(j=1)^s h_(j,a),
||y-y^(J)||_2<=delta,
sum_a|c_a|<=L,
max_(j,a)||h_(j,a)||_infinity<=B.                    (3.2)
```

All of `J,L,B` are fixed before hierarchy depth moves.

For a conditional square, the role-`j` two-cell payloads generated from
(3.2) are finite sums of

```text
xi_(j,a,b)(x,x')
 =[h_(j,a)(x)h_(j,b)(x')
   +h_(j,b)(x)h_(j,a)(x')]/2.                        (3.3)
```

They are centered in each cell, have at most `J^2` elementary terms before
collecting symmetries, coefficient `ell1` mass at most `L^2`, and factor
`L-infinity` bound `B`.  Thus they lie in one R-733 payload class.

If a degree-`K` compiler uses at most `K` copies of the fixed base payload,
then expansion of (3.2) has at most `J^K` choices per unsquared compiler and
at most `J^(2K)` after one square.  Its coefficient mass is bounded by
`L^(2K)` and its factor bounds by a constant depending only on `B,K`.  The
numbers may be large, but they are independent of `d`.  This count controls
an R-733 endpoint only when the retained compiler is already a finite linear
combination of canonical-flat **R-519 pair-local** compilers with a global
component `ell1` bound.  A generic degree-`K` term may use `K` cells per role
and is outside the two-cell endpoint.

The approximation error is also uniform.  If `||y||,||y^(J)||<=A`, then

```text
||y^(tensor k)-(y^(J))^(tensor k)||_2
 <=k A^(k-1)delta                                    (3.4)
```

after replacing `A` by the larger of the two norms.  Every conditional
expectation, pair synthesis, and completed physical cochannel used here is a
contraction.  A finite degree/polarization catalogue therefore changes by at
most `C_(R,K,A)delta`.

This proves a useful but conditional statement:

```text
fixed cell degree + finite canonical-flat R519 pair-local compiler from y
  -> uniformly bounded local projective complexity.             (3.5)
```

Degree tightness alone implies neither pair degree two nor a bound on the
number/`ell1` mass of compiler components or address weights.  The complete
pair-local/canonical-flat provenance in (3.5) must be kept as a separate
hypothesis.

---

## 4. Exact normalized hybrid coefficients

Fix normalized symmetric pure two-cell payloads in the class (3.3), and let
`sigma^2>0` be the fixed inherited R-519 pair scale.  Let

```text
Gamma_d(e_1,...,e_R)                                 (4.1)
```

be the literal chronological coefficient obtained by putting the pair
payload of role slot `i` in the two cells of the unordered edge `e_i`.  The
ordering of the `R` slots remembers the two R-519 arms and every physical
role/cut label.  No row limit is exchanged.

For any partition `pi`, define

```text
Q_d(pi)
 =(c_N sigma^2)^R M^(-|pi|/2)
   sum_((e_B)_(B in pi) in E_d^|pi|)
    Gamma_d((e_(B_pi(i)))_(i=1)^R).                  (4.2)
```

For the extreme chain (1.3), this specializes to the earlier notation
`Q_(d,k)=Q_d(pi_k)`: there are `R-k+1` copies of `e_k` in the summand.  For a
general declared chain (1.8), put

```text
Q_d^(ell)=Q_d(pi^(ell)),             0<=ell<=L.       (4.3)
```

The initial node is whichever physical partition `pi_0` is explicitly
licensed; it may be the protected `pi_pair`, the stronger all-role
common-edge partition, or another fixed partition.  No identification among
them is made.  The last node `Q_d^(L)=Q_d(pi_R)` is the fully rolewise-
independent pair-flat response.

The normalization at the last node is exact:

```text
Q_d(pi_R)
 =(c_N sigma^2)^R M^(-R/2)
   sum_(e_1,...,e_R)Gamma_d(e_1,...,e_R)

 =(2 sigma^2/N)^R
   sum_(e_1,...,e_R)Gamma_d(e_1,...,e_R).             (4.4)
```

This is the R-519 `N^(-R)` scale, including the constant `2^R sigma^(2R)`.
The earlier nodes use their own unit partition normalization
`M^(-|pi|/2)`.
Replacing it everywhere by `M^(-R/2)` would make the diagonal node vanish by
the dimension factor and would conceal the actual question.

Define the normalized partition-refinement influence

```text
iota_(d,ell)=|Q_d^(ell+1)-Q_d^(ell)|,
I_d^rem=sum_(ell=0)^(L-1)iota_(d,ell).               (4.5)
```

This is not a Boolean influence supplied by (2.8).  It measures the physical
response cost of splitting one more role-edge block while renormalizing the
resulting unit partition vector.  Equations (1.6), (1.11), and (1.12) show why
canonical independent resampling or positivity cannot bound it without an
extra intertwining theorem.

---

## 5. Conditional diagonal-to-CI theorem

### Theorem 5.1 (normalized noise/rematching closure)

Fix an even `R=2t>=6`, a finite physical cut/state catalogue, and one fixed
base payload `y`.  Suppose that on an infinite depth set `J` the following
hold.

1. **Origin partition lower bound.**  After one fixed conditional-square and
   polarization compiler, one cut and one explicitly declared initial
   partition `pi_0` have an original normalized coefficient satisfying

   ```text
   Re Q_d^orig(pi_0)>=epsilon>0.                       (5.1)
   ```

   This is an additional origin hypothesis.  In particular, generic R-519
   protected-diagonal positivity does not itself give a positive normalized
   aggregate on `pi_pair`, and it certainly does not give the stronger
   one-block `pi_1` coefficient.

2. **Noise/projective tightness and canonical-flat pair compiler.**  For this
   `epsilon`, (2.4) or (2.8) selects one fixed degree `K`, and there is one
   fixed finite linear combination of **R-519 pair-local compilers** from the
   approximation (3.2), with a global component `ell1` bound, a fixed finite
   cut catalogue, and no address weight beyond the canonical partition flats
   in (4.2).  Its role-pair payloads lie in one R-733 class.  At the initial
   partition its normalized coefficient approximates the original response
   as in (5.2); no original hybrid at the later partitions is assumed to
   exist.  The hybrids used in hypothesis 3 are the compiled coefficients
   (4.2).  (A subcritical all-cut R-734 weight would be a different sufficient
   endpoint, not used in this theorem.)  Namely,

   ```text
   |Q_d(pi_0)-Q_d^orig(pi_0)|<=epsilon/16.            (5.2)
   ```
3. **Normalized rematching stability.**

   ```text
   I_d^rem ->0.                                       (5.3)
   ```

Then the exact complete-injective R-519/R-733 endpoint is bounded away from
zero along a subsequence, contradicting R-478/R-506/R-516.  Hence no marked
bad row can satisfy all three hypotheses.

#### Proof

By Lemma 2.1 or (2.9), choose the degree in hypothesis 2 before `d` moves.
Choose the fixed approximation (3.2) and the finite canonical-flat pair
compiler supplied by hypothesis 2.  Its error (5.2) is an epsilon-dependent
fixed error, not an `o_d(1)` assertion.  By the explicit pair-local/global-
`ell1` clause, its payloads (3.3) have fixed R-733 complexity bounds and no
growing address catalogue is hidden in the compiler.

Telescoping (4.5) gives

```text
|Q_d(pi_R)-Q_d(pi_0)|<=I_d^rem=o(1).                (5.4)
```

After allowing the fixed compiler error, (5.1) yields, for all large
`d in J`,

```text
Re Q_d(pi_R)>=3epsilon/4.                            (5.5)
```

Use (4.4) and partition the ordered `R`-tuple of unordered edges by the
number `v` of distinct endpoints.  Every edge already has two distinct
endpoints, so `2<=v<=2R`.  With the exact scale untouched,

```text
Q_d(pi_R)=sum_(v=2)^(2R) Q_(d,pi_R,v).              (5.6)
```

The uniform bounded-payload collision theorem R-478/R-733 gives

```text
sum_(v<2R)|Q_(d,pi_R,v)| ->0.                        (5.7)
```

The sole `v=2R` term is the globally complete-injective occurrence selector.
Thus (5.5)--(5.7) imply

```text
limsup_(d in J)|Q_(d,pi_R,2R)|>=3epsilon/4.           (5.8)
```

up to an arbitrarily smaller fixed margin.

But the payloads (3.3) have fixed centered cell-projective rank, coefficient
mass, and factor bounds.  The R-733 uniform extension of R-506/R-516 therefore
gives

```text
Q_(d,pi_R,2R)->0,                                    (5.9)
```

a contradiction.  Every step used the literal `N^(-R)` normalization in
(4.4).  QED.

The theorem is genuinely conditional.  In particular, (2.4) alone gives
neither the canonical-flat pair compiler nor (5.3), and a low-degree
collision response does not imply (5.8).

---

## 6. Do the actual one-`T` identities supply the hypotheses?

### 6.1 Conditional square keeps the common address

R-425 disintegrates at one anchor and takes two conditionally independent
copies of the **entire completed remote configuration**.  Its exact positive
coefficient is

```text
beta_(n+1)=||Q_(n,a_n)F_n||_2^2>=beta_n^2.           (6.1)
```

At the protected-arm address level this duplicates the ket configuration in
the bra arm role by role.  Its generic Gram diagonal therefore has the
`t`-block partition `pi_pair`, whose different role edges remain free.  An
all-role common-word constraint would instead give the stronger one-block
`pi_1`.  Neither R-425 nor R-519 supplies a depth-uniform positive
unit-normalized aggregate `Q_d^orig(pi_0)` on either partition.  This is why
(5.1) is an explicit strong origin hypothesis.

Conditional squaring does not split one role edge while retaining the other
role edges and the same chronology.  Repeating it reroots the row and creates
a new grouped square; R-519/R-726 show that this is not an arbitrary declared
interleaved refinement chain (1.8).

Consequently no identity among the registered conditional squares states

```text
Q_d(pi^(ell+1))=Q_d(pi^(ell))+o(1),                  (6.2)
```

or an operator intertwining from which (6.2) follows.  Stationarity moves all
integer times together and therefore preserves equality partitions.  It
cannot split an address block.  Ordinary mixing controls fixed separated
tests, not a normalized moving partition response.

### 6.2 Noisy parity has the exact dimension loss

In the R-434/R-445/R-529 noisy-parity Cartesian model with `s` remote roles,

```text
B_Ny=rho N^(-1/2)sum_(ell<=N)product_j R_(j,ell),
D_Ny=rho product_j[N^(-1/2)sum_(ell<=N)R_(j,ell)].   (6.3)
```

Both embeddings are isometries on the top payload, but

```text
<B_Ny,D_Ny>=N^((1-s)/2)||y||_2^2,                   (6.4)
E(B_Ny|S_N)=N^((1-s)/2)D_Ny.                        (6.5)
```

Both formulas also follow directly: in the common/grid inner product only
the `N` constant address tuples survive, and averaging separately over the
role permutations leaves exactly those same constant tuples.

Here `S_N` is the separately permutation-invariant rolewise empirical
sigma-field.  In the binary model it is generated by the rolewise normalized
sums, equivalently by the rolewise sign counts.  It is not the full labeled
coordinate sigma-field, which would contain `B_Ny` itself.  Thus even all
rolewise empirical/rematching information retains only the dimension factor.
This is the one-cell version of (0.3).

The pure parity character on `N` address bits obeys

```text
T_rho product_(ell=1)^N x_ell
 =rho^N product_(ell=1)^N x_ell.                    (6.6)
```

Its `L-infinity` and `L2` norms are one but it has no fixed-degree mass and no
uniform noise-stability modulus.  Noisy parity is an exact implication stress;
it is not asserted to be a nonproduct off-diagonal cluster of the original
mixing transformation.

### 6.3 Genuine time stability does not imply address-noise stability

R-736 constructs, inside one two-sided Bernoulli transformation,

```text
F_d=product_(a=1)^(q_d) Majority_(I_(d,a)),
q_d->infinity,                                       (6.7)
```

with disjoint long odd blocks such that

```text
sup_(u in W_d)||U^(s_u)F_d-U^(s_*)F_d||_2->0.        (6.8)
```

Every Walsh character in `F_d` has degree at least `q_d`.  Therefore, for
each fixed `0<rho<1`,

```text
||T_rho F_d||_2<=rho^(q_d),
||F_d-T_rho F_d||_2>=1-rho^(q_d)->1.                 (6.9)
```

So the tests are almost invariant under the whole finite set of actual
one-`T` word shifts while maximally violating the external Bernoulli product-
coordinate analogue of (2.4).  R-736 Walsh degree is degree in the Bernoulli
base-time coordinates, not automatically the physical hierarchy address-cell
degree in (2.1).  The construction therefore proves an origin-free no-arrow
from genuine time-shift stability to arbitrary product-noise stability; it is
not a typed counterexample to a licensed noise operator on `eta_d`.

### 6.4 What is available

The fixed approximation (3.2) is available because `y` is fixed.  Once a
bounded-degree typed slice is produced, its projective complexity is not the
main obstruction.  The unavailable assertions are:

```text
actual hierarchy response has a product-address noise with (2.4)/(2.8);
its low-degree mass enters one finite canonical-flat R519 pair-local compiler
with a global component ell1 bound, rather than a collision/growing-mask sector;
the normalized partition refinements satisfy (5.3).                 (6.10)
```

No registered one-`T` or conditional-square identity supplies any line of
(6.10).

---

## 7. Sufficient new lemma and firewalls

### Normalized physical address-noise lemma (open)

From a marked coefficient `beta>0`, after a fixed finite number of R-425
squares and physical polarizations, produce fixed `R,K,J,L,B,epsilon>0` and
one chronological coefficient field such that:

1. one explicitly typed initial partition `pi_0` obeys the original lower
   bound (5.1);
2. its response has a licensed product-address noise/degree filtration with
   a uniform tail, and its retained part admits one finite canonical-flat
   R-519 pair-local compiler from the fixed payload `y`, with global component
   `ell1` bound, fixed cuts, and no growing address mask;
3. the **compiled** hybrid coefficients (4.2), with their displayed
   normalizations and finite cut labels, obey `I_d^rem=o(1)`.

Theorem 5.1 then finishes Route A.  The scalar form in item 3 is exactly what
the telescoping proof needs once items 1--2 and the declared chain are fixed;
the full three-item package is not claimed to be the logically weakest
possible Route-A hypothesis.  An approximate cochannel/noise intertwining
operator would be a stronger sufficient mechanism.

Firewalls:

1. **No unnormalized rematching.**  In the extreme chain, renormalizing the
   canonical map (1.11) multiplies by `M^((R-1)/2)` and assumes the
   conclusion.  A shorter declared chain has its corresponding partition-
   overlap loss; none may be divided out by hand.
2. **Noise degree is not incidence.**  Lemma 2.1 may leave all mass on a
   repeated-address diagonal.  Item 3 of the open lemma is separate.
3. **The hierarchy cells are not iid.**  A Bonami operator exists in the
   external Cartesian model, not automatically on an `eta_d` slab.
4. **Chronology is fixed.**  Every `Gamma_d` in (4.2) is formed after the
   literal nested limits.  The interpolation never exchanges `01/10` limits.
5. **Exact physical scale.**  Only the last hybrid uses the R-519
   `(2sigma^2/N)^R` coefficient; no probability-average `N^(-2R)` or CLT
   scale is substituted.
6. **Collision before CI.**  The full independent edge sum still contains
   cross-role endpoint collisions.  R-478 removes them before R-733/R-516 is
   applied.
7. **Fixed base approximation is not provenance.**  Density of bounded pure
   tensors controls complexity only after a physical compiler from `y` has
   been identified.
8. **Stresses are not counterexamples.**  Noisy parity and the R-736
   Bernoulli family refute origin-free implications; neither is a bad
   one-`T` PI cluster.

The proof-status ledger is

```text
uniform cell-noise stability/influence bound
  -> fixed cell degree;                                      PROVED

fixed degree + finite canonical-flat R519 pair-local compiler from fixed y
  -> fixed bounded local-projective complexity;              PROVED

positive normalized typed initial-partition coefficient
+ compiled normalized rematching stability
  -> positive exact N^(-R) all-edge response
  -> collision removal -> positive CI endpoint
  -> contradiction by R-733/R-516;                           PROVED

marked beta + actual one-T conditional squares
  -> the noise/intertwining hypotheses above;                OPEN
```

R-737 is a candidate primary result pending independent audit.  It isolates a
strictly stronger and more physically typed requirement than generic
compactness or Boolean noise stability, and it makes no full-proof claim.
