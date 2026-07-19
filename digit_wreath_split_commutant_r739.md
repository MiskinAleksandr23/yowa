# R-739: digit-wreath commutants and the normalized first-split loss

## 0. Verdict

The common/tree symmetries presently visible in the physical hierarchy do
not force R-738 Gate P1.  This remains true after granting the full Hamming
wreath/axis group and matched-slot group, substantially more symmetry than
one literal ordered one-`T` hierarchy is known to possess.  R-740 audits the
smaller group actually forced by the one-`T`/R-425 origin.

Fix the amplified even arity

```text
R=2t>=6,        W_d=[R]^d,        N=R^d,
E_d=binom(W_d,2),                 M=|E_d|.            (0.1)
```

There are four exact facts.

1. The Hamming wreath group

   ```text
   G_d=(S_R)^d semidirect S_d                              (0.2)
   ```

   is not transitive on `E_d`: unordered edges have `d` orbits, indexed by
   Hamming distance.  Ordered pairs of edges are classified by multisets of
   digitwise equality partitions of four endpoints, modulo the two global
   edge-orientation flips.  The corresponding commutant already has
   dimensions

   ```text
   3, 35, 210, 927, 3404, ...       for d=1,2,3,4,5. (0.3)
   ```

   Thus replacing the physical group by the full symmetric group on `M`
   abstract edges erases genuine orbit data.
2. Nevertheless every cumulative set-partition vector `v_pi` of R-738 is
   fixed by the common diagonal action of even the full `S_(E_d)`.  For
   `M>=R` these vectors are linearly independent.  Hence the diagonal
   commutant contains arbitrary operators on their Bell-dimensional fixed
   subspace.  Commutation alone can neither force nor forbid a transition
   between two partition nodes.
3. Let `z=M^(-1/2)sum_e delta_e`, and let

   ```text
   J delta_e=delta_e tensor delta_e.                 (0.4)
   ```

   The canonical independent-resampling projection satisfies

   ```text
   (P_z tensor P_z)Jz=M^(-1/2)(z tensor z),
   P_z=|z><z|.                                       (0.5)
   ```

   Thus its amplitude loss is exactly `M^(-1/2)` and its energy loss is
   exactly `M^(-1)`.  Multiplying this particular Markov/orthogonal channel
   by `sqrt(M)` maps the unit matched flat to the unit split flat, but its
   operator norm then equals `sqrt(M)`.
4. The positive contraction

   ```text
   P_pair=|v_(pi_pair)><v_(pi_pair)|                 (0.6)
   ```

   commutes with common edge relabelings and the full matched-pair slot
   stabilizer, yet its energy after the first split is exactly `M^(-1)`.
   The internally endpoint-disjoint R-519 start has an analogous exact
   chain with energies `M^(-j)`.  Both contractions are first-chaos
   compressions of finite positive unital conditional expectations which
   retain the stated symmetries.

Common stationarity and common address relabeling preserve the role-edge
equality partition.  Proper coordinate-face maps do the same and introduce
an additional block-count-dependent normalization.  Independent rolewise
averaging would split addresses, but is not licensed by stationarity or
proper-face projectivity; even an independently sampled full Hamming-wreath
twirl retains a common Hamming-distance class.  Classical decoupling
inequalities compare
norms after adjoining independent copies and do not supply the required
signed, normalized same-`T` coefficient identity.

The first-split alternative in R-739 is therefore negative:

```text
diagonal/tree/Hamming symmetry + positivity + conditional expectation
  -/-> Q_d(sigma_1)-Q_d(pi_pair)=o(1).               (0.7)
```

Any positive result must construct an origin-specific normalized
intertwiner on the actual chronological response.  R-739 constructs no bad
one-`T` off-diagonal cluster and proves no multiple-mixing conclusion.

---

## 1. Groups, slots, and the diagonal action

Put

```text
K_d=ell2(E_d),       z_d=M^(-1/2)sum_(e in E_d)delta_e. (1.1)
```

Every permutation `g` of `W_d` induces a permutation of its unordered
edges.  Write `rho_d(g)` for the corresponding permutation unitary on
`K_d`.  On `R` labeled edge-role slots the **common diagonal action** is

```text
rho_d^(R)(g)=rho_d(g) tensor ... tensor rho_d(g).    (1.2)
```

The abstract Hamming automorphism group used below is, with the explicit
product-action convention,

```text
G_d=(S_R)^d semidirect S_d:                          (1.3)
```

each copy of `S_R` relabels one digit and `S_d` permutes the digit axes.
An ordered physical hierarchy need not license the axis factor `S_d`; its
chronology may retain only a subgroup.  Granting all of (1.3) is therefore
a strengthening for the no-implication test, not a provenance claim.

The matched-pair slot stabilizer is

```text
H_t=(C_2)^t semidirect S_t.                          (1.4)
```

It permutes the `t` ket/bra pairs and may swap the two slots inside each
pair.  R-740 audits which part of such a slot group is actually forced by
R-425.  R-739 only shows that even granting (1.4) does not force a split.

No common action in (1.2) is an independent rolewise action.  A single `g`
sends

```text
(e,e) ->(ge,ge)                                      (1.5)
```

and therefore preserves every edge-equality partition.  A pair
`(g_0,g_1)` acting separately may destroy (1.5); that is precisely an
external rematching operation.

---

## 2. Exact Hamming-wreath edge orbits

### Lemma 2.1 (one-edge orbits)

Two unordered edges of `W_d` lie in the same `G_d` orbit if and only if
their endpoints have the same Hamming distance `h`.  The orbit size is

```text
M_h=N binom(d,h)(R-1)^h/2,            1<=h<=d,       (2.1)
sum_(h=1)^d M_h=M=N(N-1)/2.                           (2.2)
```

#### Proof

Digit relabelings and axis permutations preserve Hamming distance.  Given
two pairs at distance `h`, first match their differing axes, then choose a
digit permutation in each axis which maps the endpoint symbols to the
target symbols.  This proves transitivity on each distance class.  Choose
the first endpoint in `N` ways, the `h` differing axes in `binom(d,h)`
ways, and the second symbols in `(R-1)^h` ways, then divide by two for the
unordered edge.  The binomial theorem gives (2.2).  QED.

Let

```text
z_h=M_h^(-1/2)sum_(e:dist(e)=h)delta_e.              (2.3)
```

The invariant subspace of `K_d` is `span{z_1,...,z_d}` and

```text
z_d(global)=sum_(h=1)^d sqrt(M_h/M) z_h.             (2.4)
```

The notation `z_d(global)` distinguishes the all-edge flat from the
distance-`d` orbit vector `z_d` in (2.3).

### Lemma 2.2 (all finite edge-tuple orbits)

For an ordered `s`-tuple of unordered edges, choose temporary orientations
and label its `2s` endpoint words.  In digit `q`, let `P_q` be the equality
partition of `[2s]` induced by their digit symbols.  Two such oriented
tuples lie in the same `G_d` orbit exactly when

```text
multiset_(q<=d) P_q                                 (2.5)
```

agrees.  Every `P_q` has at most `R` blocks.  Thus, when `2s>R`, the
classification uses only the actually admissible equality partitions, not
all set partitions of `[2s]`.  For unordered edges, the complete invariant
is the orbit of (2.5)
under the **global** endpoint-flip group `(C_2)^s`, one flip for each edge.
The nondegeneracy condition is that, for every edge, its two endpoint labels
are separated by at least one `P_q`.

#### Proof

This is the R-540 ordered-tuple orbit proof applied to the `2s` endpoint
words.  Equality partitions are preserved digitwise.  Conversely, match
digits with the same partition and extend the induced bijection between
used symbols to a permutation of `[R]` in each digit.  Changing the chosen
orientation of one unordered edge swaps its two endpoint labels in every
digit simultaneously, which gives the final quotient.  QED.

The word “globally” matters.  One may not flip an edge orientation
independently in every digit; that would not be a swap of two complete
endpoint words.

### Proposition 2.3 (two-edge commutant dimension)

Let `Comm_(G_d)(K_d)` be the commutant of the permutation representation on
`K_d`.  Since commutant matrices are constant on orbits in `E_d times E_d`,
its dimension is the number of the `s=2` orbits in Lemma 2.2.  Put

```text
A_d=[x^d](1-x)^(-7)(1-x^2)^(-4),
B_d=[x^d](1-x)^(-3)(1-x^2)^(-1).                    (2.6)
```

Because `R>=6`, every partition of four endpoint labels is available, and

```text
dim Comm_(G_d)(K_d)
 =1/4[binom(d+14,14)+3A_d
      -4binom(d+4,4)-4B_d+4(d+1)].                  (2.7)
```

The first values are those in (0.3).

#### Proof

There are fifteen set partitions of four labeled endpoints.  A signature is
a count vector on these partitions with total count `d`.  The orientation
group is generated by `(12)` and `(34)`.  Its cycle ledgers on all fifteen
partitions are

```text
identity:             1^15,
each nonidentity:     1^7 2^4.                      (2.8)
```

Let `A_1` be the five partitions with `1~2`, let `A_2` be the five with
`3~4`, and let `A_12=A_1 intersection A_2`, of size two.  Signatures
supported on `A_i` make edge `i` degenerate.  On `A_1,A_2,A_12` the cycle
ledgers are respectively

```text
identity:   1^5,       1^5,       1^2;
(12):       1^5,       1^3 2,     1^2;
(34):       1^3 2,     1^5,       1^2;
(12)(34):   1^3 2,     1^3 2,     1^2.              (2.9)
```

Burnside's lemma, followed by inclusion-exclusion for the two degenerate
edges, gives (2.7).  QED.

The rapidly growing dimension in (2.7) is not itself an obstruction or a
source of a desired map.  It says that equivariance leaves many independent
posterior parameters.

---

## 3. Partition flats lie in the trivial isotypic multiplicity

For a partition `pi` of the `R` edge-role slots, recall

```text
v_pi=M^(-|pi|/2)
     sum_((e_B)_(B in pi)) tensor_(a)delta_(e_(B_pi(a))). (3.1)
```

### Proposition 3.1 (the symmetry no-arrow)

Every `v_pi` is fixed by the common diagonal action of the full `S_(E_d)`,
hence by every induced vertex, Hamming, or tree-relabeling subgroup.  If
`M>=R`, the family `(v_pi)` over all set partitions is linearly independent.
Consequently the commutant contains the full matrix algebra on their
Bell-dimensional span.

#### Proof

A common edge permutation merely renames every summation edge in (3.1).
For independence, decompose `v_pi` into the orthogonal exact edge-equality
strata `u_tau` as in R-738:

```text
v_pi=sum_(tau obtained by merging blocks of pi)
       sqrt((M)_(|tau|)/M^|pi|) u_tau.               (3.2)
```

Order partitions from finer to coarser.  The coefficient matrix in (3.2)
is triangular with nonzero diagonal because `M>=R`.  Thus the vectors are
independent.  The group acts trivially on their span, so any operator on
that span, extended by zero on its orthogonal complement, commutes with the
group.  QED.

In particular both the identity and the rank-one projection onto any one
partition flat commute.  The former retains unit energy at all nodes; the
latter may lose all but their small incidence overlap.  Symmetry does not
select between them.

---

## 4. Canonical split and independent-twirl constants

Let

```text
J:K_d->K_d tensor K_d,       J delta_e=delta_e tensor delta_e,
P_z=|z_d(global)><z_d(global)|.                      (4.1)
```

Then `J` is an isometry, `Jz_d(global)` is the unit matched-edge flat, and

```text
<Jz_d(global),z_d(global) tensor z_d(global)>=M^(-1/2). (4.2)
```

### Proposition 4.1 (full-edge independent resampling)

The symmetric two-slot projection

```text
D_full=P_z tensor P_z                                (4.3)
```

satisfies

```text
D_full Jz_d(global)
 =M^(-1/2) z_d(global) tensor z_d(global),
||D_full Jz_d(global)||^2=M^(-1).                   (4.4)
```

Thus `sqrt(M)D_full` sends this one matched unit vector to the split unit
vector and has full operator norm `sqrt(M)`.

This last norm statement is about the canonical positive resampling
projection.  It is not a lower bound for every equivariant linear map.
Indeed the rank-one partial isometry

```text
|z_d(global) tensor z_d(global)><Jz_d(global)|       (4.5)
```

has norm one and is equivariant because both vectors are fixed.  It is not
the Markov/conditional-expectation resampling (4.3), and no physical origin
for it is known.  Again, equivariance does not determine an intertwiner.

For `t` matched pairs, after a fixed slot permutation put

```text
u_0=(Jz_d(global))^(tensor t).                       (4.6)
```

Let `D_i` apply (4.3) to pair `i` and the identity elsewhere.  For a subset
`A subset [t]`, `|A|=j`, set `D_A=product_(i in A)D_i` and

```text
u_A=M^(j/2)D_Au_0.                                  (4.7)
```

Then `u_A` is the normalized partition flat in which exactly the pairs in
`A` have been split, and

```text
D_Au_0=M^(-j/2)u_A,
|<u_0,u_A>|^2=M^(-j).                               (4.8)
```

The pair-symmetrized first-split contraction

```text
D_bar=t^(-1)sum_(i=1)^t D_i                         (4.9)
```

commutes with `H_t` and the common address action.  Its exact constants are

```text
<u_0,D_bar u_0>=1/M,
||D_bar u_0||^2=(M+t-1)/(tM^2).                     (4.10)
```

Even the normalized `H_t`-symmetric superposition of all first splits has
rank-one `u_0` energy

```text
t/(M+t-1)->0.                                       (4.11)
```

### Proposition 4.2 (the Hamming-wreath, not full-edge, twirl)

Let

```text
T_G=|G_d|^(-1)sum_(g in G_d)rho_d(g)
   =sum_(h=1)^d |z_h><z_h|.                         (4.12)
```

The **common** two-slot twirl

```text
|G_d|^(-1)sum_g rho_d(g) tensor rho_d(g)             (4.13)
```

fixes `Jz_d(global)` and performs no split.  If one instead grants two
independent group elements, then

```text
(T_G tensor T_G)Jz_d(global)
 =M^(-1/2)sum_(h=1)^d z_h tensor z_h,                (4.14)
||(T_G tensor T_G)Jz_d(global)||^2=d/M,             (4.15)
<z_d(global) tensor z_d(global),
 (T_G tensor T_G)Jz_d(global)>=M^(-1/2).            (4.16)
```

On one distance orbit the sharper formula is

```text
(T_G tensor T_G)Jz_h=M_h^(-1/2) z_h tensor z_h.     (4.17)
```

Thus the Hamming-wreath twirl does not equal full edge resampling.  It
retains the common distance class `h`.  After normalizing (4.14), its
overlap with the all-edge independent flat is exactly `d^(-1/2)`.  Only an
additional operation which independently rematches the orbit label can
remove this residual correlation.

Equations (4.14)--(4.17) are an audit of the forbidden full-`S_M`
substitution.  They do not license the independent twirl: one physical
relabeling supplies (4.13), not two independently sampled group elements.

---

## 5. Equivariant positive-contraction stresses

### 5.1 Unrestricted pair flat

Let `pi_pair` be the `t`-block ket/bra matching and let `sigma_j` be a
pair-splitting chain.  Put

```text
P_pair=|v_(pi_pair)><v_(pi_pair)|.                  (5.1)
```

It is a positive orthogonal projection.  It commutes with the diagonal
full `S_(E_d)` action and with `H_t`.  R-738's exact overlap gives

```text
<v_(sigma_j),P_pair v_(sigma_j)>=M^(-j).             (5.2)
```

In particular the first loss is exactly `M^(-1)`, despite symmetry much
stronger than the physically licensed common Hamming relabelings.

### 5.2 Internally disjoint protected R-519 start

Let

```text
A_(N,t)={(e_1,...,e_t): all 2t endpoints are distinct},
D=|A_(N,t)|=(N)_(2t)/2^t,                           (5.3)

b_0=D^(-1/2)sum_(bold e in A_(N,t))
       tensor_i(delta_(e_i) ket tensor delta_(e_i) bra). (5.4)
```

The vector `b_0` is invariant under the induced common vertex group `S_N`
and under `H_t`.  It is not invariant under an arbitrary permutation of
the abstract edge set, because such a permutation need not preserve shared
endpoints.  Therefore

```text
P_disj=|b_0><b_0|                                   (5.5)
```

is an `S_N times H_t`-equivariant positive contraction.

Let `L_i` apply `P_z` to the bra slot of pair `i`, retaining every other
slot, and put `L_A=product_(i in A)L_i`.  For `|A|=j`, define

```text
b_A=M^(j/2)L_A b_0.                                 (5.6)
```

The ket tuple in every summand retains its complete internally disjoint
label, so different starting tuples remain orthogonal.  Consequently

```text
||L_A b_0||^2=M^(-j),       ||b_A||=1,
|<b_0,b_A>|^2=M^(-j),
<b_A,P_disj b_A>=M^(-j).                            (5.7)
```

The chosen `A` marks which pairs were split and the word ``bra'' fixes an
orientation.  The enlarged family obtained by allowing either arm at every
split is covariant under `H_t`; the projection `P_disj` itself is
`H_t`-invariant.  Moreover, for the unrestricted cumulative flat
`v_(sigma_A)`,

```text
<b_A,v_(sigma_A)>=sqrt(D/M^t)->1                    (5.8)
```

for fixed `t`.  Hence the internally disjoint restriction does not repair
the exact first-split loss.

### 5.3 Finite conditional-expectation realization

Both projections above occur as compressions of genuine positive unital
conditional expectations.  Let `B` be the finite complete address-basis
index set and let `A subset B` be the support of `v_(pi_pair)` or `b_0`.
On

```text
Omega={-1,1}^B                                      (5.9)
```

let `(X_alpha)_(alpha in B)` be the coordinate signs, put

```text
S_A=sum_(alpha in A)X_alpha,
C_A=E[ . | sigma(S_A)].                             (5.10)
```

Exchangeability and independence give

```text
C_A X_alpha=S_A/|A|       if alpha in A,
C_A X_alpha=0             if alpha notin A.          (5.11)
```

Thus on the full first-chaos span indexed by `B`,

```text
C_A=| |A|^(-1/2)1_A><|A|^(-1/2)1_A|.               (5.12)
```

This is exactly (5.1) or (5.5), including zero action on the complementary
address basis.  Every group which preserves `A` permutes the sign
coordinates, fixes `S_A`, and commutes with `C_A`.  The conditional
expectation has additional nonlinear range outside first chaos; only its
displayed invariant compression is asserted to equal the rank-one address
operator.

This is a finite static implication stress.  It is not claimed to be one
proper-face projective hierarchy or an off-diagonal cluster of one mixing
transformation.

---

## 6. Proper faces preserve the obstruction

Let one fixed digit face identify `W_(d-1)` with a subset of `W_d`, and let
`I_d:K_(d-1)->K_d` be its edge-space isometry.  Put

```text
theta_d=M_(d-1)/M_d.                                (6.1)
```

Then

```text
I_d^* z_d(global)=sqrt(theta_d)z_(d-1)(global).      (6.2)
```

If `pi` has `k` edge blocks, the common face embedding on all role slots
gives

```text
(I_d^*)^(tensor R)v_(d,pi)
 =theta_d^(k/2)v_(d-1,pi).                          (6.3)
```

For an adjacent split, the two compression factors differ by
`sqrt(theta_d)`, where

```text
theta_d
 =[R^(d-1)(R^(d-1)-1)]/[R^d(R^d-1)] ->R^(-2).      (6.4)
```

Thus a common coordinate-face restriction preserves `pi`; it does not turn
it into the refined partition.  It also retains, rather than compensates,
the block-count normalization mismatch.  A hypothetical identity between
the two normalized full-depth coefficients would require an additional
extension theorem tying the differently scaled face compressions together.

Proper **role** marginals give no such extension either.  In the pure top
response, deleting a role makes the centered coefficient zero.  It does
not create a new independent copy of the deleted role while preserving the
top coefficient.  The static conditional-expectation stress is not claimed
to satisfy all physical face laws; equations (6.2)--(6.4) show why the face
maps actually registered in the hierarchy do not themselves state P1.

---

## 7. Why stationarity and classical decoupling do not compensate the loss

Stationarity applies one common translation to all times in a coefficient.
It preserves which chronological occurrences share an address.  A common
Hamming relabeling does the same by (1.5).  Neither operation implements
the independent pair of group elements used in (4.14), much less the full
edge resampling in (4.4).

R-732 can align nesting orders for the same pure-power history and can swap
moving limits under an additional compact spectral envelope.  It does not
replace one repeated edge summation by two independent edge summations.
R-519 likewise shows that a grouped conditional square is not the next
interleaved physical hierarchy.  R-740 records the exact smaller symmetry
actually forced by those origin statements; R-739 does not enlarge it.

Classical decoupling inequalities are also differently typed.

1. They compare norms or moments after adjoining independent copies.  Gate
   P1 asks for a signed scalar coefficient in the same one-`T` chronology.
   A norm upper bound does not control its phase or give a lower bound.
2. Diagonal-free U-statistic decoupling deletes the equality support on
   which `Jz` and the protected Gram diagonal live.  Applied literally, it
   deletes the starting witness.
3. Even after granting independent group copies, the exact constants on the
   displayed test vectors are

   ```text
   M^(-1/2)             for full-edge amplitude,
   M^(-1)               for full-edge energy,
   sqrt(d/M)            for the wreath-twirl norm,             (7.1)
   ```

   all tending to zero.  No dimension-free reverse inequality whose
   hypotheses include these displayed diagonal vectors can hold.  Standard
   diagonal-free decoupling avoids this contradiction precisely by deleting
   the starting witness, as in item 2.

The positive conditional-expectation model in Section 5 already satisfies
the strongest generic Jensen/PSD contractions.  Its exact `M^(-1)` first
loss proves that those contractions cannot yield Gate P1.

---

## 8. The remaining normalized intertwiner

Let `Lambda_d` denote the literal chronological coefficient functional
after all payload, cut, and compiler choices have been fixed.  On the first
pair, the canonical normalized split is

```text
S_d^norm=sqrt(M)D_full                             (8.1)
```

only on the relevant matched direction; its global norm is `sqrt(M)`.  The
needed scalar assertion is

```text
Lambda_d(S_d^norm u_0)-Lambda_d(u_0)=o(1),           (8.2)
```

or, in R-738 notation,

```text
Q_d(sigma_1)-Q_d(pi_pair)=o(1).                     (8.3)
```

Neither membership of `Lambda_d` in the diagonal commutant nor invariance
of its two arguments under common relabeling implies (8.2).  Proposition
3.1 says the commutant may act arbitrarily on these fixed vectors, while
Section 5 realizes the bad rank-one choice by a conditional expectation.

A successful theorem must therefore use more than symmetry.  It must
produce, from one-`T` origin, a normalized response-specific intertwiner or
an equivalent lower-frame identity which:

```text
preserves the literal chronology and cut labels;
compensates the sqrt(M) partition normalization;
controls the Hamming-distance orbit posterior rather than erasing it;
and retains the positive pi_pair coefficient from R-738 Gate P0. (8.4)
```

No such theorem is proved here.

---

## 9. Scope ledger

```text
Hamming-wreath edge and edge-pair orbit classification;       PROVED
exact two-edge commutant dimension formula;                   PROVED
partition flats form a Bell-dimensional fixed subspace;       PROVED
full-edge and Hamming-wreath twirl constants;                  PROVED
H_t-symmetric average-split constants;                         PROVED
unrestricted and internally-disjoint M^(-j) stresses;         PROVED
finite equivariant conditional-expectation realization;       PROVED
common face compression constants;                             PROVED

common diagonal relabeling / granted H_t / induced S_N symmetry
 -> normalized first-split stability;                          FALSE
                                                               in type
classical independent-copy decoupling
 -> signed same-T normalized coefficient identity;            NOT PROVED
one-T origin -> response-specific normalized intertwiner;      OPEN
```

The stronger symmetry groups granted to the stresses are not asserted to be
physically forced.  Conversely the stresses are not asserted to satisfy the
entire ordered proper-face hierarchy.  Their role is to disprove the
symmetry/positivity/decoupling implication before any such provenance is
added.

The companion checker is `verify_r739_digit_wreath_split_commutant.py`.  It
uses exact integer and rational arithmetic for the orbit formula, Burnside
ledger, partition-flat rank, split/twirl constants, conditional expectation,
and face-compression scales.

**Status:** candidate primary report pending independent hostile audit.
