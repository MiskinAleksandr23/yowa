# Independent hostile audit of R-739

## 0. Verdict

**ACCEPT, with binding scope qualifications.**  The frozen R-739 report is
correct on the Hamming-wreath edge orbits, the full Burnside quotient for
ordered pairs of unordered edges, the partition-fixed commutant, every
displayed split and twirl constant, the restricted `b_A` chain, the finite
conditional-expectation compression, and the proper-face normalization.
No normalization error or missing orbit was found.

The acceptance is deliberately narrower than a physical origin theorem.

1. `G_d=(S_R)^d semidirect S_d`, `H_t`, the induced vertex group, and in
   places the full diagonal `S_(E_d)` are **granted stress symmetries**.  They
   are not physically forced by the ordered one-`T` hierarchy.  R-740 gives
   the smaller registered-forced group relative to its Definition 1.1.
2. The common group action preserves edge-equality incidence.  Two
   independently sampled group actions, full abstract-edge resampling, and
   rolewise address rematching are different operations.  R-739 computes
   their consequences but does not license them.
3. The conditional expectation realizes the claimed projection only on
   first chaos.  It has a nonlinear range and is a finite static implication
   stress, not a proper-face projective hierarchy, a graph-cluster hierarchy,
   or a one-transformation mixing construction.
4. Classical independent-copy decoupling controls norms or moments in an
   enlarged probability space.  It does not provide a signed normalized
   same-one-`T` coefficient identity.  Diagonal-free decoupling instead
   deletes the starting equality witness.

Consequently R-739 proves a no-arrow from generic
symmetry/positivity/decoupling to the first normalized split.  It neither
proves nor disproves an origin-specific response identity.  **Gate P1 remains
open.**

---

## 1. Frozen inputs and dependency integrity

The audited primary files are frozen at

```text
060f796cecbd0cdf7cad26166c597a66db32e783d21a65528d53608764f73022
  digit_wreath_split_commutant_r739.md

87986db333f45d5dd285bb8aa0a622ce58c74ec609cfb0061b4bd64532c74f9f
  verify_r739_digit_wreath_split_commutant.py

89c040e006e9b8e7416084163ffa886bd7da8b6efa370c529dc569527f74b785
  digit_wreath_split_commutant_r739.sha256
```

The manifest and primary checker pass without changing those files.  The
hostile checker pins the R-519 and R-540 reports directly and authenticates
the frozen primary/audit manifests for R-730, R-732, R-737, and R-738, plus
the frozen primary R-740 manifest.  It then reruns the primary checker before
performing independent enumerations.

This dependency ledger matters for scope.  R-732 does not supply an address
split; R-738 leaves P0/P1 open; and R-740 distinguishes registered-forced
symmetry from the larger groups deliberately granted in R-739.

---

## 2. Hamming edge orbits and the complete Burnside quotient

Let `W=[R]^d`, `N=R^d`, and let `E` be its unordered two-point subsets.
The product-action wreath group preserves endpoint Hamming distance.  For
distance `h`, choosing the first word, the `h` differing coordinates, and
the new symbol in each such coordinate, then dividing by the two endpoint
orientations, gives

```text
M_h=N binom(d,h)(R-1)^h/2.                          (2.1)
```

The binomial theorem gives `sum_h M_h=N(N-1)/2=M`, and coordinate and symbol
permutations are transitive inside each class.  Thus there are exactly `d`
one-edge orbits.  The independent checker constructs the actual generators
for `R=4,d=2`, computes the induced edge action, and obtains components of
sizes `48` and `72`, exactly (2.1).

For an ordered pair of unordered edges, expose four endpoint roles.  One
digit determines one of the `15` set partitions of those roles.  Axis
permutations forget digit order, so an orbit candidate is a multiset of `d`
such partitions.  Unorderedness of each entire word-edge gives the two
**global endpoint flips**, hence the quotient group

```text
H=< (01),(23) > isomorphic (C_2)^2.                 (2.2)
```

The flips in (2.2) are global across all digits.  Allowing a separate flip
in every digit would change word endpoints coordinate by coordinate and
would be the wrong quotient.

On the `15` one-digit partition types, the identity has cycle ledger
`1^15`; each of the three nonidentity flips has ledger `1^7 2^4`.
Consequently the fixed-multiset generating functions before deleting
degenerate edges are

```text
(1-x)^(-15),
(1-x)^(-7)(1-x^2)^(-4)       (three times).         (2.3)
```

Let `D_1` be the digit partitions with roles `0,1` equal and `D_2` the
analogous set for roles `2,3`.  Each has five types.  Across the four flips,
two actions have ledger `1^5` and two have ledger `1^3 2`.  Their
intersection has two types and every flip fixes both.  Inclusion-exclusion
therefore yields

```text
A_d=[x^d](1-x)^(-7)(1-x^2)^(-4),
B_d=[x^d](1-x)^(-3)(1-x^2)^(-1),

dim End_(G_d)(K_d tensor K_d)
 =1/4 [ binom(d+14,14)+3A_d
        -4binom(d+4,4)-4B_d+4(d+1) ].               (2.4)
```

The subtraction is exactly the condition that neither word-edge is
degenerate in every coordinate.  There is no omitted endpoint condition.

The checker verifies (2.3), all three restricted ledgers, and (2.4) in two
independent ways.  First it enumerates every admissible partition multiset
through depth five and takes its literal `(C_2)^2` quotient.  Second it uses
the coefficient formula.  Both give

```text
3, 35, 210, 927, 3404.                              (2.5)
```

As a further guard against a formally consistent but wrongly typed
Burnside calculation, it constructs all `14,400` ordered edge pairs for
`R=4,d=2`, closes them under adjacent symbol transpositions and the axis
swap, and gets exactly `35` actual wreath orbits.  The partition-multiset
signature is constant on each actual orbit and separates different orbits.

---

## 3. What the commutant does and does not imply

For every set partition `pi` of the role slots, the cumulative flat `v_pi`
is fixed by a common abstract edge relabeling.  The unnormalized support
Gram matrix is

```text
G_(pi,tau)=M^|pi join tau|.                          (3.1)
```

At `M>=R` these flats are independent, so their fixed space has Bell
dimension and the commutant contains its full matrix algebra.  The hostile
checker verifies exact full rank for all `15` partitions of four roles at
`M=4`.

This is an obstruction, not an intertwining theorem: the **full commutant
does not select** how a coefficient functional acts between two fixed
partition flats.  Membership in the commutant cannot by itself supply P1.
It is also important that the endpoint-disjoint vector in Section 5 is only
vertex- and matched-slot-invariant; arbitrary abstract edge permutations
need not preserve endpoint disjointness.

---

## 4. Canonical split, pair average, and wreath twirls

Write `z=M^(-1/2)sum_e delta_e`, let `J delta_e=delta_e tensor delta_e`,
and `P_z=|z><z|`.  Direct expansion gives

```text
(P_z tensor P_z)Jz=M^(-1/2)z tensor z,
||(P_z tensor P_z)Jz||^2=M^(-1).                    (4.1)
```

Thus the scalar-compensated canonical resampling map has norm `sqrt(M)`,
not one.  The equivariant norm-one rank-one partial isometry from `Jz` to
`z tensor z` is a different operator: it is neither `P_z tensor P_z` nor a
known Markov/physical transition.  R-739 states this caveat correctly.

For `t` matched pairs let `u_i` be the unit flat after splitting pair `i`.
Then

```text
<u_0,u_i>=M^(-1/2),
<u_i,u_j>=M^(-1)                    (i!=j).          (4.2)
```

Since `D_i u_0=M^(-1/2)u_i`, the average
`D_bar=t^(-1)sum_i D_i` satisfies

```text
<u_0,D_bar u_0>=M^(-1),
||D_bar u_0||^2=(M+t-1)/(tM^2).                     (4.3)
```

Normalizing `sum_i u_i` and using its Gram matrix gives the exact starting
energy `t/(M+t-1)`.  This tends to zero at fixed `t`.

For the Hamming classes, put `z_h=M_h^(-1/2)sum_(e in E_h)delta_e`.
The one-slot wreath average is the projection
`T_G=sum_h |z_h><z_h|`.  Independent application in the two slots gives

```text
(T_G tensor T_G)Jz=M^(-1/2)sum_h z_h tensor z_h,
norm squared=d/M,
<z tensor z,(T_G tensor T_G)Jz>=M^(-1/2).            (4.4)
```

Hence the normalized overlap in (4.4) is `d^(-1/2)`.  Starting in one class
instead gives `M_h^(-1/2)z_h tensor z_h`.  A common twirl fixes `Jz`; it is
not (4.4).  Even the independently granted twirl retains a shared distance
class and is not full-edge resampling.

---

## 5. Exact restricted `b_A` ledger

Let `D=(N)_(2t)/2^t` and let `b_0` be the unit flat on the `D` ordered
internally endpoint-disjoint edge tuples, repeated in ket and bra.  If
`A subset [t]`, `|A|=j`, applying `P_z` to the selected bra slots replaces
each selected edge by an arbitrary one with coefficient `M^(-1)`.  The ket
tuple retains the entire starting tuple, so no two different starts can
collide.  Therefore `L_A b_0` has

```text
support size      D M^j,
coefficient       D^(-1/2) M^(-j),
norm squared      M^(-j).                           (5.1)
```

After `b_A=M^(j/2)L_A b_0`, every support coefficient is
`(DM^j)^(-1/2)`, proving `||b_A||=1`.  Exactly the `D` choices in which each
new bra edge equals its original ket edge lie in the support of `b_0`.
Thus

```text
|<b_0,b_A>|^2=M^(-j),
<b_A,|b_0><b_0|b_A>=M^(-j).                         (5.2)
```

The cumulative split flat has `M^(t+j)` support points and contains all
`DM^j` points of `b_A`.  Its squared overlap is consequently

```text
|<b_A,v_(sigma_A)>|^2=D/M^t,                        (5.3)
```

which is independent of `j` and tends to one at fixed `t`.

The checker literally enumerates the `D=90` internally disjoint triples at
`N=6,t=3` and all supports through `j=3`, including `303,750` states at the
last step.  It verifies their uniqueness, intersections, (5.1)--(5.3), and
invariance of `b_0` under all `2^3 3!=48` matched-pair permutations/flips.
An individual oriented `b_A` need not be fixed by all of `H_t`; R-739 only
claims covariance of the enlarged split family and invariance of the
projection onto `b_0`, which is correct.

---

## 6. Conditional expectation and its exact symmetry

On `Omega={-1,1}^B`, for `A subset B`, set
`S_A=sum_(alpha in A)X_alpha` and
`C_A=E[ . | sigma(S_A)]`.  Exchangeability inside `A` gives

```text
C_A X_alpha=S_A/|A|       (alpha in A),             (6.1)
```

while independence and centering give zero for `alpha notin A`.  Therefore
the first-chaos compression is the rank-one projection onto the normalized
indicator of `A`, with zero action on its orthogonal coordinate complement.

Every coordinate permutation preserving `A` fixes `S_A`, maps each fiber of
`S_A` bijectively to itself, and hence commutes with the full conditional
expectation, not merely with its first-chaos matrix.  The independent checker
enumerates all `2^7` cube points for `|B|=7,|A|=4`, verifies (6.1), the full
first-chaos matrix, and commutation for all `4!3!=144` support-preserving
coordinate permutations on a nonlinear test function.  It also checks
unitality, mean preservation, positivity on a nonnegative test, and the
exact `L^2` contraction.

The full range contains nonlinear functions of `S_A`; only its first-chaos
compression equals the address rank-one operator.  This is the required
scope firewall: it is a **static implication stress**, not a proper-face
projective hierarchy and not a physical realization of all origin laws.

---

## 7. Proper-face normalization

Fixing one digit embeds `W_(d-1)` as a face of `W_d`.  If `M_d` is the full
edge count and `theta_d=M_(d-1)/M_d`, direct restriction of the all-edge flat
gives

```text
I_d^*z_d=sqrt(theta_d)z_(d-1).                      (7.1)
```

A partition flat with `k` independent edge blocks has `M_d^k` support
assignments; exactly `M_(d-1)^k` remain in the face.  All role slots in a
block share the same edge, so no additional role multiplicity occurs.
Consequently

```text
(I_d^*)^(tensor R)v_(d,pi)
 =theta_d^(k/2)v_(d-1,pi),

theta_d
 =[R^(d-1)(R^(d-1)-1)]/[R^d(R^d-1)] -> R^(-2).     (7.2)
```

Adjacent nodes with `k` and `k+1` blocks differ by a further
`sqrt(theta_d)`.  The face map preserves the partition; it does not split a
block.  The checker verifies the exact rational ratios for alphabet six at
depths two through four and also enumerates the literal depth-two face edge
set.

This is a restriction statement.  It does not supply the extension theorem
that would be needed to compensate the moving normalization between
partition nodes.

---

## 8. Decoupling and provenance firewalls

The negative implication in R-739 survives every generic mechanism actually
tested there, for typed reasons.

* Stationarity and a common relabeling act on all occurrences together and
  preserve the role-edge equality partition.  They do not create an
  independently resampled address.
* The independent-wreath computation (4.4) already grants more than the
  physical common action and still retains the distance class.  Replacing it
  by full `S_E` averaging would be another unlicensed enlargement.
* R-732 controls nesting order and, under a separately proved compact
  envelope, limit interchange.  It does not identify a repeated edge sum
  with two independent sums.  R-519 likewise distinguishes the grouped
  square from the next interleaved hierarchy.
* Classical independent-copy inequalities return norm or moment bounds.
  P1 is a signed, normalized scalar identity in the same-one-`T` chronology;
  an upper norm bound gives neither its phase nor a positive lower bound.
* A diagonal-free U-statistic theorem avoids the obstruction by deleting the
  equality support carrying `Jz` and the protected Gram trace.  It therefore
  deletes the witness rather than splitting it.
* The exact amplitude `M^(-1/2)`, energy `M^(-1)`, and wreath-twirl norm
  `sqrt(d/M)` all vanish.  A dimension-free reverse estimate applying to
  these vectors is impossible.

R-740 makes the provenance distinction explicit: relative to its registered
operations the universal forced group is the diagonal `Delta Z` together
with the newest global arm swap, with address-trivial `Delta Z`; old arm
swaps and digit-wreath/rolewise address groups are not universally forced.
R-739 consistently presents its larger groups as granted envelopes.

The finite stresses rule out a proposed generic implication.  They are not
asserted to be one bad off-diagonal cluster, one complete projective
hierarchy, or a counterexample to multiple mixing.  No full theorem is
claimed.

---

## 9. Final audit ledger

```text
one-edge Hamming orbit formula;                              ACCEPT
full ordered-edge-pair Burnside/orientation quotient;        ACCEPT
two-edge commutant dimensions 3,35,210,927,3404;             ACCEPT
Bell fixed-space obstruction;                                ACCEPT
full-edge, D_bar, and independent-wreath constants;          ACCEPT
restricted b_A norm/overlap/support ledger;                  ACCEPT
finite CE compression and support-preserving symmetry;       ACCEPT
proper-face theta^(k/2) normalization;                       ACCEPT

granted symmetry -> normalized first-split stability;        FALSE in type
classical decoupling -> signed same-one-T identity;           NOT PROVED
one-T origin -> response-specific normalized intertwiner;    OPEN
Gate P1;                                                     OPEN
```

The companion checker is
`verify_audit_r739_digit_wreath_split_commutant.py`.  It uses exact integer
or rational arithmetic except where no numerical approximation is needed,
and it does not edit the frozen primary artifacts.

**Status:** independent hostile audit complete; ACCEPT with the binding
scope qualifications in Section 0.
