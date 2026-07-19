# R-775L: post-reader finite lookahead and the self-closing-packet firewall

## 0. Verdict

Finite lookahead does **not** close `G_post-reader-raw-WAP` from the
registered qualitative inputs.  The obstruction is an exact quantifier
crossing, not a shortage of packet size.

For one post-reader raw term, write `m` for its matching graph row and `t`
for the later legal suffix coordinate (or for the finite suffix tuple after
coding it by one directed variable).  The two pointwise facts presently
available have the orders

```text
finite set T of future tests fixed
  -> choose m late enough to spatialize every test in T;          (0.1)

matching row m fixed
  -> choose t late enough for scalar accuracy, legality and
     remote-window separation.                                   (0.2)
```

To run the R-773 Bessel packet after preselecting `T`, one needs a
**crossing**: after the row in (0.1) has been chosen, at least `M` members of
the already fixed set `T` must still lie in the suffix tail in (0.2).  Neither
pointwise graph convergence nor cofinality of the legal suffix gives this.

The cutoff table

```text
H(m,t)=1_(t>=m)                                             (0.3)
```

is exact.  It has

```text
lim_m lim_t H(m,t)=1,          lim_t lim_m H(m,t)=0.         (0.4)
```

For every finite `T`, choosing `m>max T` gives perfect simultaneous
fixed-test convergence to zero and simultaneously leaves **no** candidate
of `T` in the post-reader tail.  Enlarging the packet, using a finite
interval, iterating a gliding-hump tree, or applying Ramsey does not change
this: the exact triangular array

```text
H(2i,2j-1)=1_(i<j)                                      (0.5)
```

puts graph-controlled candidates on one side of the diagonal and legal
future candidates on the other.

There are strong same-`T` stresses for this firewall.

1. In a two-sided Bernoulli shift, the normalized degree-one blocks

   ```text
   G_L=L^(-1/2)sum_(k=1)^L X_k
   ```

   obey

   ```text
   <U^mG_L,G_L>=(L-m)_+/L.                           (0.6)
   ```

   Thus actual mixing Koopman powers have the two iterated limits `1` and
   `0`.
2. Replacing `G_L` by the odd block-majority sign makes the readers centered
   and uniformly bounded by one, with the same two iterated limits.
3. On the same Bernoulli system, future-tail conditional expectations
   `P_m` converge strongly to zero on the centered space, while

   ```text
   <X_t,P_mX_t>=1_(t>=m).                            (0.7)
   ```

   Here the readers are uniformly bounded degree-one coordinates.

The three displays are implication stresses.  The first two do not identify
the moving blocks with one fixed R-767 raw term, and `P_m` in the third is
not asserted to be the literal finite graph pullback.  They prove that
one-`T` origin, mixing, bounded readers, finite degree, or even strong
operator convergence cannot separately supply the missing crossing.  They
are not bad PI clusters and are not counterexamples to multiple mixing.

Banach--Saks and Mazur averaging also stop at a sharp diagonal-trace
firewall.  With `P_m` as above, `e_t=X_t` is weakly null and its Cesaro
averages converge strongly to zero, but

```text
M^(-1)sum_(t in T)<e_t,P_me_t>=1                   (0.8)
```

when `T` lies after `m`.  Averaging the two legs first inserts cross terms
and gives only `O(1/M)`.  Equivalently, the diagonal density

```text
K_T=M^(-1)sum_(t in T)|e_t><e_t|                   (0.9)
```

has Hilbert--Schmidt norm `M^(-1/2)` but trace norm one, and
`Tr(P_mK_T)=1`.  This is the same non-Schatten diagonal issue isolated on
the R-774 thin-gap side.  Weak compactness of each Hilbert leg is not
compactness of the moving diagonal in the topology seen by the graph
operator.

Level reversal and permutation do not repair the order.  The completed word
flat is commutative in its level factors, but a fully marked raw term obeys
only

```text
F_q(z_1,...,z_d)=F_(pi q)(z_(pi 1),...,z_(pi d)),  (0.10)
```

with its insertion, side offsets, atom and reader transported.  Hence a
permutation identifies the original ordered limit with a **permuted-order,
permuted-chart** limit, not with the reader-last value in the original
chart.  R-730 dominance is itself order-sensitive; reversing a legal
increasing radix tuple is normally illegal.  Finite symmetrization merely
averages the unresolved post-reader orbit with the reader-last orbit and
does not cancel the former.

This agrees with the registered R-451/R-495 no-gos.  R-451 shows that a
uniform random priority puts any fixed level at a certified endpoint with
probability only `1/d`, while its symmetric quotient loses the labelled
coordinate factor needed by the graph hierarchy.  R-495 shows that filtered
sector covariance does not interchange chronological limits; its exact
missing input is again a filtered double-limit/WAP property.  Finite
lookahead does not supply that property.

The finite-lookahead route is therefore reduced to one exact new input:

### `G_post-reader-self-closing-packet`

For every raw post-reader term, `epsilon>0`, packet size `M` and imposed
lower tail, one can first freeze a finite family of full future branch tests,
then choose one matching graph row which spatializes that family, while at
least `M` of those same frozen branches still lie beyond all scalar,
legality and cross-window suffix thresholds for that row and retain one
common root reader/chart.

This gate would let the R-773 common-frame proof run verbatim and would kill
the raw term.  It is strictly stronger than the two separate pointwise
statements (0.1)--(0.2), and it is unproved.

A different sufficient input is a genuinely typed reflexive/WAP
factorization of the complete matching-row/future-row table.  Ordinary WOT
convergence does not provide it because both the reader and the remote tensor
move diagonally.  These are the two honest positive exits; finite lookahead
alone is not a third exit.

No universal multiple-mixing theorem, nonproduct graph cluster, or
counterexample is obtained.

---

## 1. Exact quantifiers for a post-reader raw table

Fix a completed depth, one hard mark, one polynomial surrogate, one
post-Hoeffding full-top insertion term, and all finite polarizations.  Every
empty or proper-face term is assumed already removed by the lower-order
estimates.  Suppress the frozen prefix and write its bounded scalar table as

```text
D(m,t).                                                   (1.1)
```

The variable `m` is the graph row attached to the matching block of the
insertion.  The variable `t` codes all later external free coordinates and
the remaining finite suffix in their declared nested order.  Coding a finite
tuple by one directed variable is only notation: `t>=T` means membership in
one recursively chosen product tail, not a numerical comparison of unrelated
row parameters.

Assume the ordinary iterated limits under discussion exist:

```text
ell_m=lim_t D(m,t),
L_post=lim_m ell_m,                                      (1.2)

d_t=lim_m D(m,t),
L_pre=lim_t d_t.                                        (1.3)
```

R-773 can kill the reader-last value when the graph row is chosen after the
future branch test.  In the present notation that controls (1.3), subject to
the exact common-reader and occurrence-window hypotheses.  The physical raw
term, however, is read in the post-reader order (1.2).  Equality of (1.2) and
(1.3) is exactly `G_post-reader-raw-WAP`; it is not a convention about how an
iterated limit is written.

Fix `epsilon>0` and an old lower-tail requirement `H`.  The existing
pointwise statements produce two threshold functions.

1. For every finite catalogue `T` of fully specified future branch tests,
   graph convergence gives a finite threshold

   ```text
   A_epsilon(T,H)<infinity                              (1.4)
   ```

   such that a matching row `m>=A_epsilon(T,H)`
   spatializes all tests in `T` to accuracy `epsilon`.  The catalogue is
   fixed before `m` is selected, exactly as in R-730 Lemma 2.1.
2. For every already fixed `m`, ordinary suffix convergence and R-730
   eventual-tail legality give a finite threshold

   ```text
   B_epsilon(m,H)<infinity                              (1.5)
   ```

   beyond which `D(m,t)` is within `epsilon` of `ell_m` and the required
   finite occurrence windows are legal and separated.

For a packet of size `M`, the missing crossing is

```text
there exist finite T, m>=A_epsilon(T,H), and J subset T,
|J|>=M, such that every t in J lies beyond B_epsilon(m,H),
and the J branch windows are mutually separated.                 (1.6)
```

The full physical version also keeps the insertion color, atom, arm, phase,
root reader and conditional chart common.  Those typing clauses are
orthogonal to the bare threshold issue: (1.6) can already fail for one
scalar and `M=1`.

The information in (1.4)--(1.5) is only

```text
forall finite T exists A(T),
forall m exists B(m).                                  (1.7)
```

It gives no fixed-point inequality

```text
max T >= B(A(T)),                                      (1.8)
```

nor its directed-set analogue.  Making the elements of `T` initially very
large does not help without a rate: the graph threshold `A(T)` is allowed to
outgrow the entire packet.

---

## 2. The exact cutoff obstruction

Let `b:N->N` be strictly increasing and tend to infinity.  Put

```text
H_b(m,t)=1_(t>=b(m)).                                  (2.1)
```

For each fixed `m`, the `t`-tail is identically one.  For each fixed `t`,
the `m`-tail is identically zero.  Therefore

```text
lim_m lim_t H_b(m,t)=1,
lim_t lim_m H_b(m,t)=0.                               (2.2)
```

For a finite set `T`, choose `m` with

```text
b(m)>max T.                                           (2.3)
```

Then

```text
H_b(m,t)=0                 for every t in T,          (2.4)
T intersect [b(m),infinity)=empty.                    (2.5)
```

Thus (2.4) is perfect simultaneous fixed-test graph approximation to the
reverse limit, while (2.5) says that none of the approximated tests is a
post-reader suffix for the same row.  The failure holds for any finite
cardinality, any spacing inside `T`, and any requested `M>=1`.

Taking `b(m)=m` gives the clean triangular realization

```text
m_i=2i,                 t_j=2j-1,
H_b(m_i,t_j)=1_(i<j).                                 (2.6)
```

For the row `m_i`, all earlier or current candidates `t_j`, `j<=i`, are on
the graph-controlled side.  Every later candidate `t_j`, `j>i`, is on the
post-reader side but was not part of the finite packet available when the
row was frozen.

### 2.1 Finite intervals and quantitative cutoffs

Suppose a lookahead rule presents the whole finite interval

```text
T=[N,F(N)].                                          (2.7)
```

The choice `m=F(N)+1` again gives (2.4)--(2.5).  Permitting a much faster
control function `F` merely moves the next cutoff.  A qualitative
convergence theorem supplies no upper bound on the threshold needed for the
new, larger family.

If physical legality requires `t>Cm` rather than `t>=m`, replace (2.1) by

```text
H_C(m,t)=1_(t>Cm).                                   (2.8)
```

The same proof uses `m>max(T)/C`.  In a general hierarchy the numerical
band is replaced by the directed threshold `B_epsilon(m,H)` in (1.5).

### 2.2 A gliding-hump tree has no self-closing node

At stage `i`, a gliding-hump construction may expose finitely many future
tests and then choose a row which handles all of them.  It may next append
new candidates beyond the suffix threshold of that row.  Rechoosing the row
to handle the enlarged finite set repeats the problem.  Display (2.6) is the
complete infinite ledger of that recursion.

A tree node records a finite packet already exposed before its row.  The
separate facts

```text
every node has a later graph row,
every graph row has a later legal suffix                         (2.9)
```

do not say that a node has a child which was already exposed before that
same row.  Koenig's lemma cannot manufacture a self-closing node absent
finite branching plus precisely the compatibility in (1.6).

### 2.3 Ramsey sees the orientation, not an intersection

Color `(i,j)`, `i<j`, by the two statements

```text
t_j is a legal future suffix for m_i;
t_i is a graph-controlled old test for m_j.          (2.10)
```

Both colors are perfectly homogeneous on (2.6), but on opposite
orientations of the pair.  Passing to an infinite Ramsey subset preserves
the strict order and hence preserves the obstruction.  Ramsey can stabilize
a color on an already cofinal family; it cannot make `i<j` and `j<i` hold
on the same ordered pair.

---

## 3. Why the actual radix hierarchy supplies no finite cofinal window

R-730 gives a strong **eventual-tail** theorem after a legal physical prefix
has been fixed.  At the next physical level, all finitely many old spread,
gap-class, determining-test and occurrence-window constraints may be met by
choosing the new row sufficiently late.  This is exactly the direction

```text
old row m fixed -> future legal suffix t chosen.                  (3.1)
```

It does not give an upper rate for the graph-spatialization threshold of a
test built from `t`.  R-730's finite expanding table lemma has the opposite
quantifier

```text
future finite test catalogue fixed -> graph row chosen.          (3.2)
```

The mixed-radix thinning controls integer gap multiplicity and makes the
lower bound in (3.1) more explicit.  It does not compare that lower bound
with the unknown WOT threshold in (3.2).  In particular:

1. a finite subset of an unbounded suffix tail is not cofinal;
2. a finite interval can be placed beyond any **already known** lower bound,
   but the graph threshold is discovered only after its tests are fixed;
3. superlacunary candidate values do not help, because ordinary graph
   convergence has no rate uniform in those moving tests;
4. passing to a thinner marked row preserves pointwise convergence and
   legality but does not prove (1.8).

The literal arithmetic band from R-773 makes the direction especially
clear.  Once a matching scale is fixed, a later physical scale must dominate
its finite spread.  Reversing the choice makes the admissible earlier-scale
fiber finite.  Finite lookahead tries to use both directions at once and
therefore needs the new crossing (1.6).

Nothing here proves that the actual R-767 raw table realizes the cutoff
(2.1).  The conclusion is the narrower and binding one:

```text
R730 radix hierarchy + pointwise graph convergence
 -/-> a finite cofinal future-test window.                         (3.3)
```

---

## 4. Same-`T` unitary and conditional-expectation stresses

### 4.1 Exact degree-one Koopman block

Let `(X_k)_(k in Z)` be the coordinate signs of the two-sided fair Bernoulli
shift, and let `U` be its Koopman unitary.  Put

```text
G_L=L^(-1/2)sum_(k=1)^L X_k.                         (4.1)
```

The coordinates are orthonormal, so `G_L` is centered and has `L2` norm
one.  For `m>=0`, exactly `L-m` coordinates overlap when `m<L`, and none
overlap when `m>=L`.  Hence

```text
Q(m,L)=<U^mG_L,G_L>=(L-m)_+/L.                      (4.2)
```

It follows immediately that

```text
lim_m lim_L Q(m,L)=1,
lim_L lim_m Q(m,L)=0.                               (4.3)
```

The graph row is an actual power of one mixing transformation, and the
reader has Walsh degree one and bounded `L2` norm.  Its `L-infinity` norm is
`sqrt(L)`, so (4.1) is not by itself a stress for a uniformly bounded raw
catalogue.

### 4.2 Uniformly bounded majority block

For odd `L`, define

```text
F_L=sign(sum_(k=1)^L X_k).                           (4.4)
```

Then `F_L` is a centered sign and

```text
||F_L||_2=||F_L||_infinity=1.                       (4.5)
```

For fixed `m` and `L>m`, the overlap calculation from R-736 gives

```text
P(U^mF_L!=F_L)<=(2m+1)/sqrt(L-m).                   (4.6)
```

Since two signs have product `1` on agreement and `-1` on disagreement,

```text
<U^mF_L,F_L>
 >=1-2(2m+1)/sqrt(L-m) ->1                (L->infinity). (4.7)
```

For fixed `L`, the two blocks are disjoint when `m>=L`; independence and
centering give

```text
<U^mF_L,F_L>=0.                                     (4.8)
```

Thus (4.3) also holds for the uniformly bounded family `(F_L)`.  Its Walsh
degree grows with `L`.  Equations (4.1) and (4.4) display the two separate
compactness failures already emphasized by R-736/R-737: fixed low degree
without uniform `L-infinity`, and uniform `L-infinity` without degree
tightness.

### 4.3 Strongly convergent one-`T` tail readers

Let

```text
F_m=sigma(X_k:k>=m),
P_m=E(.|F_m).                                        (4.9)
```

The reverse martingale theorem and triviality of the Bernoulli future tail
give

```text
P_m -> P_constants strongly,
P_m ->0 strongly on L2_0.                           (4.10)
```

For the centered degree-one reader `e_t=X_t`,

```text
P_me_t=e_t             if t>=m,
P_me_t=0               if t<m,                     (4.11)

<e_t,P_me_t>=1_(t>=m).                              (4.12)
```

Moreover the family is generated from one transformation:

```text
P_m=U^mP_0U^(-m)                                    (4.13)
```

up to the harmless Koopman sign convention.  Hence even strong convergence
of uniformly bounded Markov contractions is not uniform over the moving
bounded degree-one readers.

The operator `P_m` is a conditional expectation, not the R-771 finite
matching-row algebra map.  Conversely, the unitary stresses (4.2), (4.7)
are genuine Koopman powers but their readers are not identified with one
fixed raw R-767 insertion catalogue.  These scope clauses prevent any false
counterexample claim while leaving the quantifier firewall exact.

---

## 5. Banach--Saks, Mazur and the diagonal trace

The future coordinate sequence `(e_t)` in (4.11) is orthonormal.  Thus

```text
e_t ->0 weakly,
||M^(-1)sum_(j=1)^M e_(t_j)||_2=M^(-1/2)            (5.1)
```

for distinct indices.  This is already the best possible Banach--Saks
conclusion.  Suppose every `t_j>=m`.  The diagonal average is

```text
M^(-1)sum_j <e_(t_j),P_me_(t_j)>=1.                 (5.2)
```

But if the vectors are averaged before the quadratic response is evaluated,

```text
<M^(-1)sum_i e_(t_i),
  P_m M^(-1)sum_j e_(t_j)>=1/M.                     (5.3)
```

The missing `1-1/M` consists of the discarded diagonal versus inserted cross
terms.  Banach--Saks controls a linear average in one Hilbert space; the raw
reader table is diagonal in two moving legs.

The operator-ideal ledger says the same thing.  Put

```text
K_T=M^(-1)sum_(t in T)|e_t><e_t|.                   (5.4)
```

Then

```text
||K_T||_1=1,
||K_T||_2=M^(-1/2),
Tr(P_mK_T)=1                         (min T>=m).     (5.5)
```

Thus Hilbert--Schmidt smallness of a diffuse diagonal does not control its
pairing with a non-Schatten graph/conditional operator.  A valid averaging
argument would need trace-norm compactness/tightness of the actual diagonal,
compactness on one leg, or a correspondingly stronger operator ideal bound.
None follows from boundedness of the two legs.

Mazur's lemma has a different mismatch.  Convex combinations of a WOT-null
operator tail may be made small on a prescribed finite list, and in a
separable setting one may diagonalize strong convergence on every fixed
vector.  But:

1. a convex combination of graph rows is a joining average, not one literal
   graph row in the hierarchy;
2. smallness on fixed vectors is still not uniform over a subsequently
   chosen `e_t`, by (4.12);
3. without positivity or a common phase, smallness of an averaged defect
   does not select one constituent row with small absolute defect;
4. multiplying two weakly convergent moving legs is not WOT-continuous.

Consequently neither Banach--Saks nor Mazur supplies (1.6).

### 5.1 The reflexive case which really would work

There is a clean positive boundary.  Let `X` be reflexive and suppose the
complete table has a fixed typed factorization

```text
D(m,t)=x_m(y_t),
sup_m||x_m||_(X*)<infinity,
sup_t||y_t||_X<infinity.                            (5.6)
```

If both iterated limits exist, then they are equal.  Indeed, pass to weakly
convergent subnets `x_m -> x` in `X*` and `y_t -> y` in `X`.  The two
successive evaluations both equal `x(y)`.  Existing ordinary limits are
unchanged on those subnets.

A useful Hilbert special case is

```text
D(m,t)=<psi_t,A_mh_t>,                              (5.7)
```

where all objects live in one fixed Hilbert space, `A_m->A` in WOT, the
operator norms are bounded, and one of the two families `(psi_t)`, `(h_t)`
is norm precompact while the other is bounded.  Choose a suffix on which
the compact leg converges in norm and the other converges weakly.  Both
ordered limits then equal the same `<psi,Ah>`.

The actual R-771 formula has two moving future legs,

```text
D(m,t)=<psi_t,V_m^alg h_t>,                         (5.8)
```

and the finite algebra maps are naturally typed on moving remote marginals,
not automatically as uniformly bounded operators on one fixed product
Hilbert space.  Establishing (5.6), or the common-space hypotheses of (5.7),
would therefore be a genuine new origin lemma.  Weak compactness of each leg
alone gives only (5.1)--(5.5).

---

## 6. Level permutation, reversal and finite symmetrization

### 6.1 What commutativity actually preserves

For the unmarked word flat, write

```text
A(m)=r^(-1/2)sum_(i<r)U^[p_i(m)].                   (6.1)
```

All powers of the same `U` commute, so at finite row values

```text
A(m_1)...A(m_d)q
``` 

is invariant under a simultaneous permutation of the `m_j`.  This is a
true algebraic symmetry of the completed flat.

A raw R-767 insertion term contains more data: a selected matching row, a
root mate, a side coboundary, a hard atom, an arm/phase and normalized remote
labels.  Under a level permutation `pi`, the correct finite identity has the
form

```text
F_q(m_1,...,m_d)
 =F_(pi q)(m_(pi 1),...,m_(pi d)),                  (6.2)
```

where all those marks are transported.  For an ordered-limit functional
`Lambda_O`, (6.2) gives

```text
Lambda_O(q)=Lambda_(pi O)(pi q).                    (6.3)
```

It does not give `Lambda_O(q)=Lambda_O(pi q)`, and it does not identify the
post-reader value with the reader-last value of the same marked term.

A term-dependent permutation which moves its free level before its reader
therefore proves, at best, vanishing of the transported term in the
transported nested order.  This is the same quantifier loss found for the
two grouped arm orders in R-774.

### 6.2 R-730 legality is not permutation invariant

For the exact radix row

```text
p_i(n)=iB^n,                 B>2r-1,                (6.4)
```

strictly increasing exponent tuples satisfy the R-730 dominance recursion.
After a large scale has been installed, a smaller reversed scale cannot
dominate the spread already present.  Hence a legal tuple

```text
n_1<n_2<...<n_d                                     (6.5)
```

normally becomes illegal under reversal.  The completed sum in (6.1) is
unchanged, but the recursive physical construction and the occurrence-window
tails are not.

One may instead relabel the levels first and then choose new values in a
legal increasing order.  That constructs the right side of (6.3), a new
nested witness.  Equality of its ordered scalar with the original witness is
the WAP/order-exchange statement being sought, not a consequence of the
finite commutative identity.

Finite reversal has the additional natural-prefix defect recorded in R-760:
it converts old prefixes into moving suffixes.  A reader frozen at level `k`
is not carried to the same frozen reader of the original endpoint system.

### 6.3 Symmetrization does not recover the original term

For the cutoff table, away from the diagonal,

```text
H(m,t)+H(t,m)=1.                                    (6.6)
```

The symmetrized table has both iterated limits `1/2`, while the original
post-reader and reader-last values are `1` and `0`.  Symmetrization removes
the antisymmetric order defect by averaging it away; it gives no information
that either original value is zero.

For `d` levels, averaging over all permutations puts a fixed free/reader pair
in each relative order on comparable portions of the orbit.  R-773 kills the
reader-last members termwise.  The post-reader members remain unless a new
coefficient identity or signed cancellation pairs the two portions.  Neither
commutativity of (6.1) nor finite linearity supplies that identity.

R-761 gives a stronger soft firewall: its paired order indicator `O_d` is
nonnegative and invariant under every simultaneous level permutation, has
grouped ordered limit one, and is zero on every R-730-dominant physical
prefix in the displayed radix geometry.  That stress is not an actual
R-749 raw term, but it proves that positivity plus full level symmetry cannot
by themselves transfer the grouped/order value to the legal physical order.

### 6.4 Audit against the registered R-451/R-495 no-gos

R-451 distinguishes an ordinary priority chamber from its uniform
barycenter and from the quotient by depth permutations.  The distinction is
binding here.

1. A uniform random order makes a fixed axis oldest with probability `1/d`
   and newest with probability `1/d`; for `d>=2` these endpoint events are
   disjoint.  Thus a term with one usable free level receives a specified
   endpoint treatment on only a vanishing fraction.  Rescaling that fraction
   is not a state-preserving contraction.
2. The symmetric quotient erases priority but also erases the labelled axis.
   It is a postprocessing of the whole grid, not a coordinatewise factor map
   of the off-diagonal joining.  Reintroducing the matching reader and its
   free level reintroduces the order mark.
3. A priority barycenter has convex graph-hull provenance, not one ordinary
   same-row graph chamber.  Selecting a favorable component would need a
   sign or positivity statement for the fully marked raw term which is
   absent.

R-495 supplies the exact filtered two-letter analogue.  With sector letters
`H,A`, its covariant arrays

```text
F_HA(m,t)=1_(m<t),          F_AH(m,t)=1_(t<m)        (6.7)
```

have a symmetric unfiltered sum, while the two filtered ordered values are
one and zero.  Simultaneously permuting an axis and its sector letter keeps
their relative chronological position; it does not move the same `H`
through an already formed `A`.  The conditional positive theorem in R-495
assumes the Grothendieck double-limit property for every adjacent filtered
section.  Here that assumption is a local version of
`G_post-reader-raw-WAP`, or follows from the reflexive factorization in
Section 7.2.  Using permutation covariance to prove it would be circular.

Random permutation is even weaker for a word with `h` usable letters: it
places one at the specified innermost endpoint with probability `h/d`.
When `h=o(d)` there is no uniform contraction, and an all-protected word has
`h=0`.  Thus level permutation adds no positive mechanism beyond the
already registered R-451/R-495 reductions.

---

## 7. The exact positive exits

### 7.1 `G_post-reader-self-closing-packet`

Fix a raw full-top post-reader term `q`, an error `epsilon>0`, a desired
packet size `M`, and an arbitrary old lower-tail vector `H`.  The gate says
that there exist, in the following order,

```text
a finite family T of fully specified future legal branch tests;
one matching graph row m chosen after T;
a subset J subset T with |J|>=M,                    (7.1)
```

such that:

1. `m` spatializes every branch test in `J` to the common product proper
   marginal/conditional operator with error at most `epsilon`;
2. after `m` is fixed, every branch in `J` is still in the scalar tail of
   the post-reader limit and is pointwise R-730 legal;
3. all complete cross-branch occurrence windows are separated after
   persistent collisions are grouped;
4. the insertion color, atom, arm, phase, side coboundary, root reader and
   operator chart are common on `J`;
5. at least one remote path edge varies across `J` with the R-771/R-773
   Gram bound independent of `M` and `H`.

Under these clauses, the proof of R-773 Proposition 5.3 applies after the
single row `m` spatializes the preselected packet.  If `L_q` is the
post-reader ordered limit, then

```text
M(|L_q|-C epsilon)_+^2<=C_q,                        (7.2)
```

with constants independent of `M,H`.  Letting `M->infinity` and then
`epsilon->0` gives `L_q=0`.

The gate is weaker than a supremum over all future suffixes: it asks only
for arbitrarily large self-closing finite packets.  It is stronger than
pointwise WOT plus suffix cofinality, as Section 2 proves already for
`M=1`.

### 7.2 A typed reflexive/WAP factorization

Alternatively, prove for the actual raw table a finite sum of factorizations
of the form (5.6), or the typed compact-leg form (5.7), uniformly after the
frozen prefix and with the exact mark/reader chart.  Section 5.1 then gives

```text
L_post=L_pre.                                        (7.3)
```

The reader-last R-773 argument gives `L_pre=0`, hence kills the post-reader
term.  A uniform future-reader modulus of the R-756 type is a stronger
sufficient implementation.  Norm precompactness of one genuine future leg
in a common Hilbert realization is another.

The diagonal projection stress shows why merely saying "Hilbert space" or
"bounded weakly compact legs" is insufficient.  The complete scalar must
factor linearly through one reflexive variable, or one moving leg must be
strongly tight in a correctly typed common operator model.

---

## 8. Final ledger

```text
finite future catalogue fixed
 -> one later graph row handles the catalogue;                   PROVED R730

matching row fixed
 -> one later legal/scalar suffix tail;                          PROVED

those two pointwise statements
 -> one self-closing finite packet;                              FALSE
                                                     cutoff table

arbitrarily large finite interval / gliding-hump tree / Ramsey
 -> self-closing packet;                                        NO
                                                     triangular ledger

actual radix word-gap hierarchy
 -> quantitative crossing between graph and suffix thresholds; NO ARROW

mixing Koopman powers + bounded L2 moving readers
 -> equality of the two iterated limits;                         FALSE
                                                     degree-one block

mixing Koopman powers + uniformly bounded moving readers
 -> equality of the two iterated limits;                         FALSE
                                                     majority block

strong operator convergence + uniformly bounded degree-one readers
 -> uniform future-reader convergence;                           FALSE
                                                     tail projection

Banach--Saks/Mazur on the individual future legs
 -> decay of the quadratic diagonal response;                    FALSE
                                                     trace firewall

finite level permutation or reversal
 -> same-chart reader-last identity in the original order;       FALSE TYPING

finite symmetrization over levels
 -> cancellation of the post-reader orbit;                       NO

G_post-reader-self-closing-packet
 -> zero post-reader raw-term limit;                              SUFFICIENT,
                                                                OPEN

typed reflexive/WAP factorization or compact-leg common-operator model
 -> equality of ordered limits -> R773 termwise zero;            SUFFICIENT,
                                                                OPEN.
```

Finite lookahead has therefore been exhausted at the qualitative level.  A
successful continuation must prove either the self-closing crossing from
the exact graph origin, or a genuine reflexive/compact future-reader
factorization.  No universal theorem or counterexample is claimed.
