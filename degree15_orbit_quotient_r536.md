# R-536 — Degree-fifteen pair-target spectra and the excess-three obstruction

## 0. Verdict

Fix `r=6`, `n=15`, and the three all-small recurrent profiles

```text
C=(5,2,2,2,2,2),
D=(4,3,2,2,2,2),
E=(3,3,3,2,2,2).                                    (0.1)
```

The exact pair-target orbit quotient has been computed for every placement
of a fixed physical target pair.  There are four `C`, seven `D`, and five
`E` alignment types.  The conclusions are different from the degree-fourteen
R-525 ledger.

1. For the complete active nonconstant successor language, only six of the
   sixteen one-digit masks have nuclear norm below one.  The other ten are
   rigorously supercritical.  The closest case is already on the wrong side:

   ```text
   1.000189791 < ||K_(E,same-3)||_1 < 1.000189793.  (0.2)
   ```

2. Restricting the successor to the recurrent `C/D/E` sublanguage improves
   the ledger to thirteen subcritical masks, but three remain supercritical:

   ```text
   D:distinct-2     >1.030559085,
   E:3+2            >1.001096091,
   E:distinct-2     >1.089466867.                    (0.3)
   ```

3. Averaging logarithmic losses over all physical pair roles does not repair
   (0.3).  Exact two-cycles of `C/D/E` partitions keep every fixed target in
   a supercritical alignment at every digit.  For the recurrent-small masks,
   the certified products over all physical pair roles in one digit are at
   least

   ```text
   physical C: 1.094251345...,
   physical D: 1.127954509...,
   physical E: 1.293129683....                       (0.4)
   ```

4. The realignment-safe positive support quotient is itself supercritical.
   Its smallest row sum is

   ```text
   18036316806/6^13
    =3006052801/2176782336
    =1.380961592...>1.                               (0.5)
   ```

   Consequently no positive diagonal weighting of the exact partition,
   alignment, or matching support states can give the needed pair-target
   Hilbert--Schmidt joint-spectral-radius bound.

5. R-537, independently sharpened and accepted in R-538, settles the new
   physical five-cell factor polynomially rather than uniformly:

   ```text
   ||K_(5,1)||^2<=6,
   ||K_(5,d)||^2<=1+max(d+4,7)       (d>=2),
   ||K_(5,d)||^2>=d                  in hard parity. (0.6)
   ```

   Thus `K_5=Theta(sqrt(d))` in the worst certified hierarchy.  This cost
   would be harmless after a strict exponential address gap, but the present
   degree-fifteen address language has no such certified gap.

The supercritical `M_15` support radius is therefore **not beaten by the
R-525 scalar nuclear mechanism, by target averaging, or by any positive
realignment-safe typed weighting**.  A still more global operator-valued
cancellation is not logically excluded, but it would require a new physical
origin identity or a new controlled-realignment inequality.  It does not
follow from cochannel contractivity and these local spectra.

The exact computation is reproduced by
`r536_degree15_pair_mask_spectra.py`; the fixed-target matching optimization
and explicit cycles are checked by `verify_r536_fixed_target_cycles.py`.

---

## 1. Exact one-digit masks

Let `O` be the fifteen ordered occurrences, let `T={t_0,t_1}` be a fixed
physical pair role, and put `R=O\T`.  For an exact inner partition `p` of
profile `C`, `D`, or `E`, let `F_p` contain the outer digit maps

```text
theta:O->[6]                                         (1.1)
```

which are nonconstant on every block of `p` and whose outer equality
profile is active.  As in R-525, active means either six positive fibers
with minimum at least two or maximum at least six, or two positive fibers
both of size at least six.  Define

```text
K_(p,T)=6^(-15/2) sum_(theta in F_p)
          |theta|_R><theta|_T|.                     (1.2)
```

This is a `6^13 by 6^2` zero-one mask after normalization.  If `H_(p,T)`
is its unnormalized `36 by 36` target Gram matrix, then

```text
||K_(p,T)||_1=6^(-15/2) Tr sqrt(H_(p,T)),
||K_(p,T)||_2^2=6^(-15) Tr H_(p,T).                 (1.3)
```

The support is independent of target placement.  Its exact values are

```text
profile   Tr H(active)   ||K||_2^2(active)       Tr H(C/D/E only)  ||K||_2^2(C/D/E only)

C         26778686400    15496925/272097792      18036316800       15656525/408146688
D         30722414400    17779175/272097792      20274503040       5866465/136048896
E         34579133280    4446905/60466176        22598118720       4359205/90699264.       (1.4)
```

The last language omits the six constant letters.  Adding them costs at
most

```text
6/(6^7 sqrt(6))=0.0000087501776...                  (1.5)
```

in trace norm and does not change any threshold verdict below.

### 1.1 Exhaustive alignment list

The stabilizer orbits of target pairs are

```text
C: same-5, same-2, 5+2, distinct-2;

D: same-4, same-3, same-2,
   4+3, 4+2, 3+2, distinct-2;

E: same-3, same-2, distinct-3, 3+2, distinct-2.    (1.6)
```

These `4+7+5=16` cases are exhaustive.

---

## 2. Exact `S_6` certificate

Color relabeling commutes with every target Gram.  The ordered-pair
permutation module decomposes as

```text
R^[6]^2 =2[6] +3[5,1]+[4,2]+[4,1,1],               (2.1)
```

with dimensions `2`, `3*5`, `9`, and `10`.  Let `A_0` and `A_1` be the
exact integer actions on the two-dimensional trivial multiplicity space
and the three-dimensional standard multiplicity space, and let
`lambda_42,lambda_411` be the two scalar actions.  Then

```text
Tr sqrt(H)
 =Tr sqrt(A_0)+5 Tr sqrt(A_1)
  +9 sqrt(lambda_42)+10 sqrt(lambda_411).            (2.2)
```

The following table gives the exact traces of the two action matrices,
the exact scalar sectors, and a rational bracket for the normalized trace
norm.  Every displayed terminating decimal is an exact rational number,
not a floating certificate.

| alignment | `tr A_0` | `tr A_1` | `lambda_42` | `lambda_411` | exact active `S_1` bracket |
|---|---:|---:|---:|---:|---:|
| C same-5 | 11294738784 | 2619219168 | 265316864 | 0 | `[0.878833654,0.878833657]` |
| C same-2 | 11586070080 | 2462904000 | 319788480 | 0 | `[0.753566108,0.753566110]` |
| C 5+2 | 9587613792 | 2748181584 | 313566192 | 62806896 | `[1.103909482,1.103909486]` |
| C distinct-2 | 8213205120 | 2781641520 | 365979120 | 136346160 | `[1.191164099,1.191164103]` |
| D same-4 | 12926598432 | 3000737184 | 310236672 | 0 | `[0.942179409,0.942179411]` |
| D same-3 | 12853755168 | 3000581664 | 318416768 | 0 | `[0.940952349,0.940952352]` |
| D same-2 | 13237255104 | 2827578048 | 371918784 | 0 | `[0.808654836,0.808654838]` |
| D 4+3 | 12646373280 | 3026147184 | 314450640 | 11524944 | `[1.050842522,1.050842527]` |
| D 4+2 | 10939979616 | 3155174448 | 363229776 | 73749456 | `[1.186148413,1.186148417]` |
| D 3+2 | 10802117088 | 3152576112 | 370558608 | 82238928 | `[1.196872511,1.196872514]` |
| D distinct-2 | 9388712352 | 3193865232 | 421769712 | 156844848 | `[1.277433682,1.277433685]` |
| E same-3 | 14403714768 | 3382637904 | 362469888 | 0 | `[1.000189791,1.000189793]` |
| E same-2 | 14841385056 | 3185783136 | 423203616 | 0 | `[0.859247256,0.859247257]` |
| E distinct-3 | 13977369936 | 3419591520 | 365219856 | 21682704 | `[1.144913346,1.144913350]` |
| E 3+2 | 12108945168 | 3552204384 | 419818608 | 93079872 | `[1.271710053,1.271710056]` |
| E distinct-2 | 10530812592 | 3598243236 | 476325252 | 177017724 | `[1.356685228,1.356685232]` |

Thus the active-language subcritical cases are precisely

```text
C: same-5, same-2;
D: same-4, same-3, same-2;
E: same-2.                                           (2.3)
```

### 2.1 Why the brackets are rigorous

The script prints the complete integer matrices `A_0,A_1`, their monic
integer characteristic polynomials, the fifteen orbit entries of `H`, and
one disjoint integer sign-change interval for every nonzero root.  The
actions are restrictions of a positive Gram operator written in
nonorthonormal invariant bases, so all roots are real and nonnegative.
The disjoint sign-change intervals account for the full polynomial degree
and hence isolate the complete spectra.

For every isolated eigenvalue interval, rational lower and upper square
roots with denominator `10^6` are verified by squaring.  Their weighted
sum gives rational bounds `L<=Tr sqrt(H)<=U`.  Finally an endpoint `a/10^9`
is checked by the exact integer comparison

```text
U^2 10^18 < a^2 6^15                               (2.4)
```

for an upper endpoint, with the reversed lower comparison for a lower
endpoint.  No numerical eigensolver output enters (2.3).

---

## 3. The recurrent-small restriction

To isolate the purported cancellation against `M_15^small`, impose that
the outer equality profile itself is one of `C,D,E`.  The exact sector data
and rational nuclear brackets become:

| alignment | `tr A_0` | `tr A_1` | `lambda_42` | `lambda_411` | exact `C/D/E`-only `S_1` bracket |
|---|---:|---:|---:|---:|---:|
| C same-5 | 7733382720 | 1706913600 | 196485120 | 0 | `[0.694656162,0.694656165]` |
| C same-2 | 7635189120 | 1665726720 | 230277120 | 0 | `[0.624208665,0.624208666]` |
| C 5+2 | 6421799616 | 1808240832 | 240078336 | 41260800 | `[0.878238284,0.878238289]` |
| C distinct-2 | 5341501920 | 1833881040 | 283236720 | 97627920 | `[0.970127056,0.970127060]` |
| D same-4 | 8600667840 | 1928341440 | 225792000 | 0 | `[0.739955776,0.739955779]` |
| D same-3 | 8432172480 | 1954741440 | 229847040 | 0 | `[0.748238971,0.748238975]` |
| D same-2 | 8517868416 | 1876559616 | 263759616 | 0 | `[0.663635024,0.663635026]` |
| D 4+3 | 8450842176 | 1932768000 | 234868416 | 4600512 | `[0.797627533,0.797627542]` |
| D 4+2 | 7156978272 | 2035563120 | 274215312 | 47177136 | `[0.934669516,0.934669521]` |
| D 3+2 | 7030818240 | 2034559776 | 281900640 | 53378016 | `[0.946463582,0.946463587]` |
| D distinct-2 | 5963563008 | 2064223584 | 320961888 | 110116512 | `[1.030559085,1.030559089]` |
| E same-3 | 9349781472 | 2183126112 | 259189632 | 0 | `[0.791799310,0.791799313]` |
| E same-2 | 9450347328 | 2094562368 | 297217728 | 0 | `[0.701771361,0.701771362]` |
| E distinct-3 | 9201693888 | 2167036992 | 273636288 | 9851328 | `[0.869200678,0.869200685]` |
| E 3+2 | 7799288544 | 2270736288 | 316410624 | 59745312 | `[1.001096091,1.001096096]` |
| E distinct-2 | 6620078160 | 2303541720 | 358921800 | 123003576 | `[1.089466867,1.089466871]` |

This is genuine local nuclear cancellation: thirteen of sixteen restricted
masks beat one.  It is nevertheless not a uniform digit contraction because
the last three rows in (0.3) are recurrent alignment types.

---

## 4. Fixed-target averaging fails

Suppose a physical profile has `m` pair roles.  For a fixed exact inner
partition `p`, maximize

```text
P(p)=product_(T physical pair) ||K_(p,T)||_1.        (4.1)
```

over the placement of the `m` disjoint target pairs among the blocks of
`p`.  A negative average logarithmic loss would be exactly `P(p)<1`.
The optimization is a finite capacitated matching problem on the block
sizes of `p`.  `verify_r536_fixed_target_cycles.py` performs a complete
memoized recursion.  It uses the rational upper endpoints above to prove
universal upper bounds and the lower endpoints for the maximizing matching
to prove expansion.

For the `C/D/E`-only language, the exact one-sided results are

| inner profile | physical `C` (`m=5`) | physical `D` (`m=4`) | physical `E` (`m=3`) |
|---|---:|---:|---:|
| C | `P<0.859296600` | `P<0.885756759` | `P<0.913031700` |
| D | `P<0.980452401` | `P>1.127954509` | `P>1.094507365` |
| E | `P>1.094251345` | `P>1.189541464` | `P>1.293129683` |

The maximizing alignment multisets are

```text
inner C:  m copies of C:distinct-2;

inner D:  m=3,4: m copies of D:distinct-2;
          m=5:   2(D:3+2)+3(D:distinct-2);

inner E:  m=3:   3(E:distinct-2);
          m=4:   2(E:3+2)+2(E:distinct-2);
          m=5:   4(E:3+2)+1(E:distinct-2).          (4.2)
```

For the full active language, every one of the nine entries in the same
`3 by 3` table is rigorously larger than one; the smallest certified lower
value is already `1.690109281...`.

### 4.1 Exact two-cycles: no forced compensating digit

The positive rows of the preceding table are not isolated placements that
the successor dynamics immediately destroy.  Label the occurrences
`0,...,14`.  In every display below, alternate the two exact partitions
`p,q,p,q,...`.  Direct inspection shows that `q` is nonconstant on every
block of `p` and `p` is nonconstant on every block of `q`.  Thus both digit
transitions are legal recurrent-small transitions.

For physical `C`, take target pairs

```text
(01),(23),(45),(67),(89),                            (4.3)
```

and the two profile-`E` partitions

```text
p: (02)(14)(68) (3,5,10)(7,11,12)(9,13,14),
q: (03)(15)(79) (2,6,10)(4,8,11)(12,13,14).         (4.4)
```

At both digits, `(01)` is `E:distinct-2` and the other four targets are
`E:3+2`.  The recurrent-small product is bounded below exactly by

```text
(1001096091^4 1089466867)/10^45
 =1094251345465300109290179988310228236645205187/10^45
 >1.                                                 (4.5)
```

For physical `D`, use target pairs `(01),(23),(45),(67)` and

```text
p: (02)(14)(36)(57) (8,9,10,11)(12,13,14),
q: (04)(16)(25)(37) (8,9,12,13)(10,11,14).          (4.6)
```

Every target is `D:distinct-2` at both digits, and

```text
1030559085^4/10^36
 =1127954509490782139734436479585700625/10^36
 >1.                                                 (4.7)
```

For physical `E`, use target pairs `(01),(23),(45)` and

```text
p: (02)(14)(35) (6,7,8)(9,10,11)(12,13,14),
q: (04)(13)(25) (6,9,12)(7,10,13)(8,11,14).         (4.8)
```

Every target is `E:distinct-2` at both digits, and

```text
1089466867^3/10^27
 =1293129683331269086231936363/10^27
 >1.                                                 (4.9)
```

Thus the average logarithmic loss is positive on an exact periodic history,
and each individual fixed target is itself supercritical there.  A
pigeonhole choice of one target across digits supplies no gap.

---

## 5. The realignment-safe support JSR

The recurrent profile quotient including six constant letters is exactly

```text
M_15^small=
[ 910972806   8787744000   8337600000;
 1044610560   9911687046   9318205440;
 1172931840  11067114240  10358072646].             (5.1)
```

Its row sums are

```text
18036316806,
20274503046,
22598118726,                                        (5.2)
```

whereas the pair-target support threshold is

```text
6^13=13060694016.                                   (5.3)
```

Hence

```text
M_15^small 1 >6^13 1,
rho(M_15^small)>6^13.                               (5.4)
```

Numerically, only as a guide,

```text
rho(M_15^small)/6^13=1.625156163... .               (5.5)
```

Refine a profile state by an exact set partition, the fixed-target
alignment, and any matching representative.  The target marker is passive:
for every refined state of profile `i`, the total number of successors of
profile `j` is the exact entry `(M_15^small)_(i,j)`.  Therefore the
constant-on-profile subspace is invariant and has quotient (5.1).  Any
positive vector satisfying a refined weighted support inequality

```text
A w <=6^13 w                                        (5.6)
```

would imply `rho(A)<=6^13`, contradicting the quotient eigenvalue in
(5.4).  Unlike the degree-fourteen R-525 matrix, there is no
realignment-safe Hilbert--Schmidt weight to find here.

### 5.1 Why the nuclear tables do not define another JSR

The complete continuation from an exact partition has operator-valued
blocks

```text
sum_(theta) E_(theta_T,theta_R) tensor W_(ker theta). (5.7)
```

Canonicalizing `ker theta` uses an occurrence permutation depending jointly
on the target row and remote column.  It is not generally a row unitary
times a column unitary.  Therefore the scalar trace norms in Sections 2--3
do not obey a submultiplicative typed recurrence.  Splitting (5.7) until the
realignment is harmless discards the Gram cancellation and returns the
positive support system (5.1), which is supercritical.

R-525's finite controlled-realignment stress already proves that local
trace norm below one is insufficient even when every scalar state is
subcritical.  At degree fifteen the obstruction is stronger: (4.4), (4.6),
and (4.8) are legal cycles made entirely of locally supercritical fixed
target types.  No realignment-safe weighted nuclear JSR follows from the
sixteen local spectra.

---

## 6. The physical `K_5` factor

The physical synthesis issue and the address issue are separate.  R-537
proves that every nonzero centered ten-cell correlation at `r=6` is the
symmetric difference of two intersecting coordinate-axis lines.  R-538
independently audits this endpoint, sharpens the cross incidence of a fixed
five-set to at most `d-1`, and obtains

```text
||K_(5,1)||^2<=6,
||K_(5,d)||^2<=1+max(d+4,7),       d>=2.             (6.1)
```

The hard tensor-parity hierarchy maps the `d` punctured axis lines through
one cell to the same unit sign, giving

```text
||K_(5,d)||^2>=d.                                   (6.2)
```

Thus the exact worst depth order is `Theta(sqrt(d))`; bounded `K_5` would
be false.  Profile `C` pays this polynomial factor after choosing a pair
target.  Profiles `D` and `E` contain only loads at most four and use the
depth-uniform R-535/R-528 synthesis bounds.  A polynomial loss can be
absorbed by a strict exponential address contraction, but Sections 4--5
show that no such contraction is certified at degree fifteen.

---

## 7. Quantifier and circularity checklist

1. The arity `r=6`, degree `n=15`, occurrence partition, and physical pair
   roles are fixed before the hierarchy depth tends to infinity.
2. Every target used in a mask is one fixed physical pair.  Section 4 does
   not switch targets between digits; its two-cycles keep the same listed
   target pairs for the entire history.
3. The mask enumeration uses only exact digit maps, block nonconstancy, and
   the already certified active-profile predicate.  It assumes no
   degree-fifteen moment or cumulant vanishing.
4. The `S_6` calculation is finite integer Gram algebra.  It does not use a
   five-cell synthesis estimate, a Perron bound, or a desired asymptotic
   conclusion.
5. The `C/D/E`-only computation is an explicit restriction of the active
   mask.  Its three bad alignments and the cycles show that this restricted
   address language has no forced scalar compensation.  They are not
   asserted to realize nonzero coefficients in every physical hierarchy.
6. Likewise, `M_15^small` is the exact quotient of the certified
   combinatorial successor language.  Its Perron obstruction rules out a
   proof which retains that whole language in a positive support norm; it
   does not rule out additional pruning supplied by a new physical identity.
7. The six constant letters are excluded from the nonconstant Grams and
   added only through the explicit cost (1.5).  Their inclusion changes no
   subcritical/supercritical verdict.
8. No product of local trace norms is claimed to bound a complete history.
   Section 5.1 explicitly retains the row/column-dependent controlled
   realignment obstruction.
9. The endpoint `K_5` theorem is upstream physical geometry, independently
   audited in R-538.  It neither assumes nor supplies the missing address
   contraction, and its hard-parity lower bound prevents silently replacing
   its `Theta(sqrt(d))` cost by a uniform constant.
10. The remaining possibility is narrow: a genuinely simultaneous
    physical-cochannel/operator-valued estimate would have to couple
    profiles, target alignments, and controlled occurrence permutations
    before taking trace norm.  This report neither constructs nor rules out
    such an estimate.

---

## 8. Registered boundary

The degree-fifteen exact orbit quotient is complete:

```text
all target alignments enumerated:                 yes, 16;
active local nuclear masks below one:             6/16;
C/D/E-only local nuclear masks below one:         13/16;
fixed-target average logarithmic gap:             false;
compensation forced by successor transitions:     false, exact 2-cycles;
positive typed support/HS JSR below threshold:     impossible;
local/weighted nuclear tensorization:               fails on exact cycles;
simultaneous physical operator cancellation:        unresolved;
physical K5 synthesis:                             Theta(sqrt(d)), not bounded;
degree-fifteen moment closure from this route:      not established.             (8.1)
```

The sole unresolved route inside this framework is a genuinely simultaneous
physical-cochannel/operator-valued cancellation which couples the recurrent
profiles and target alignments before, and survives, controlled realignment.
Neither support entropy, scalar orbit spectra, fixed-target averaging, nor
polynomial `K_5` synthesis supplies it; this report does not rule it out.
