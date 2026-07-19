# R-525: excess-two pair-target spectra, weighted profile contraction, and the four-cell boundary

## 0. Verdict

Fix the first unresolved excess-two address layer

```text
r=6,                     n=14,
A=(4,2,2,2,2,2),         B=(3,3,2,2,2,2).             (0.1)
```

The raw active nonconstant successor counts from R-520 are

```text
T_A=2278518720,           T_B=2551262400,              (0.2)
6^(n-2)=6^12=2176782336.                                (0.3)
```

Thus the largest-row Hilbert--Schmidt count is supercritical.  This report
finds two sharper facts and one surviving obstruction.

1.  In every placement of a physical target pair inside an inner `A`- or
    `B`-partition, the normalized one-digit active mask has trace norm
    strictly below one.  There are four `A` placements and five `B`
    placements.  An exact representation-theoretic certificate gives the
    uniform bound

    ```text
    ||K_(p,t)||_1 <=279418/279936<1.                  (0.4)
    ```

    Adding the six constant letters costs at most `6/279936`, so even the
    constant-augmented local mask is at most

    ```text
    279424/279936<1.                                  (0.5)
    ```

2.  The local bounds (0.4)--(0.5) do **not** by themselves tensorize along
    an address history.  The successor equality partition is determined
    jointly by a target row and a remote column.  Canonicalizing it requires
    a controlled occurrence permutation which generally does not split as
    a row unitary times a column unitary.  Treating (0.4) as a local nuclear
    joint-spectral-radius proof would therefore repeat the matching
    realignment error isolated in R-505/R-514.

3.  The needed address contraction nevertheless exists in the coarser,
    realignment-safe weighted Hilbert--Schmidt norm.  For the exact
    eleven-profile domination matrix `M_14` of R-520, the positive integer
    vector

    ```text
    w=(1006,1001,1001,1001,1001,1000,1001,
       11252,12378,1001,20208)^T                      (0.6)
    ```

    obeys, by exact integer multiplication,

    ```text
    M_14 w <=1902000000 w<6^12w.                     (0.7)
    ```

    The minimum componentwise slack in the first inequality is
    `18057500982`.  This weight lifts unchanged to every refinement by an
    exact set partition, target alignment, or auxiliary matching.  Hence the
    normalized refined joint spectral radius is rigorously at most

    ```text
    rho_JSR<=1902000000/2176782336
           =0.8737667375...,                          (0.8)
    ```

    and the corresponding pair-target Hilbert--Schmidt amplitude radius is
    at most `sqrt(rho_JSR)=0.9347549077...` per recurrent digit.

Consequently excess two is **not** an address-entropy wall at `r=6`.  The
surviving physical obstruction is profile `A`: a pair target leaves a
four-cell synthesis `K_(4,d)` on the remote side, and no depth-uniform bound
for `||K_(4,d)||` is presently proved.  Profile `B` uses only two remote
triple syntheses and has a fixed loss at most two.  Thus the exact boundary
has moved from entropy to four-cell Hilbert typing.

---

## 1. The normalized one-digit masks

Let `O` be the fourteen ordered occurrences, let `T={t_0,t_1}` be one
fixed physical pair role, and let `R=O\T`.  Fix a set partition `p` of `O`
with profile `A` or `B`.  Its blocks are the fibers of the inner digit.  An
outer digit map

```text
theta:O->[6]                                             (1.1)
```

is in `F_p` when

1. it is nonconstant on every block of `p`; and
2. its outer fiber-count vector is active:

   ```text
   six positive entries and [minimum at least two or maximum at least six],
   or exactly two positive entries, both at least six.   (1.2)
   ```

For an all-small inner profile, R-506's small-fiber projection says that
these are exactly the active nonconstant successors.  Define

```text
K_(p,T)=6^(-7) sum_(theta in F_p)
          |theta|_R><theta|_T|.                         (1.3)
```

It is a `6^12 by 6^2` matrix; we display its Gram matrix on the target side.
If

```text
H_(p,T)=6^14 K_(p,T)^*K_(p,T),                         (1.4)
```

then `H_(p,T)` is a `36 by 36` positive integer matrix and

```text
||K_(p,T)||_1=6^(-7)Tr sqrt(H_(p,T)),
||K_(p,T)||_2=6^(-7)sqrt(Tr H_(p,T)).                  (1.5)
```

Every complete outer map has one target row and one remote column, so

```text
Tr H_(p,T)=|F_p|=
  2278518720 for p=A,
  2551262400 for p=B.                                  (1.6)
```

This recovers both raw counts independently.

### 1.1 Target-alignment orbits

The stabilizer of the inner partition has the following orbits on target
pairs.

```text
A:  two points in the 4-block;
    the whole same 2-block;
    one point in the 4-block and one in a 2-block;
    points in two different 2-blocks.                  (1.7)

B:  two points in the same 3-block;
    the whole same 2-block;
    points in the two different 3-blocks;
    one point in a 3-block and one in a 2-block;
    points in two different 2-blocks.                  (1.8)
```

These four plus five cases are exhaustive.  In particular, the calculation
does not select a favorable alignment which a fixed physical target might
fail to have.

---

## 2. Exact blockwise Gram count

Write a target row as `x=(x_0,x_1) in [6]^2`.  For an inner block `P_i`,
let `I_i` be the set of target indices which lie in `P_i`, and put

```text
k_i=|P_i|-|I_i|.                                      (2.1)
```

For two target rows `x,y`, define the integer polynomial

```text
F_i^(x,y)(z)
 =sum_(a_1+...+a_6=k_i)
    k_i!/(a_1!...a_6!) z^a
    1_(supp(a) union x(I_i) has size at least two)
    1_(supp(a) union y(I_i) has size at least two).   (2.2)
```

Let `c(x)` be the six-vector of target color counts.  Then the exact Gram
entry is

```text
H_(p,T)(x,y)
 =sum_m [z^m] product_i F_i^(x,y)(z)
       1_(m+c(x) is active)1_(m+c(y) is active).      (2.3)
```

Only compositions of block sizes at most four occur.  Formula (2.3) is an
integer multinomial identity, not a floating-point enumeration of
`6^12` remote columns.  Simultaneous color permutations show that an entry
depends only on the restricted-growth equality pattern of

```text
(x_0,x_1,y_0,y_1).                                   (2.4)
```

There are only `Bell(4)=15` such patterns.  The complete exact calculation,
including every orbit entry and every quotient matrix, is reproduced by
`r525_pair_mask_spectra.py`.

---

## 3. The outer-color orbit quotient

The simultaneous `S_6` action on target rows commutes with every Gram
matrix.  Its permutation module decomposes as

```text
C^([6]^2)
 =2[6] + 3[5,1] + [4,2] + [4,1,1],                  (3.1)
```

where the irreducible dimensions are respectively

```text
1, 5, 9, 10.                                         (3.2)
```

Thus a Gram matrix is determined spectrally by a positive `2 by 2`
trivial multiplicity block, a positive `3 by 3` standard multiplicity
block, and one scalar on each of `[4,2]` and `[4,1,1]`.  Let

```text
tau_0 = trace of the 2 by 2 block,
tau_1 = trace of the 3 by 3 block,
lambda_42, lambda_411 = the two scalar eigenvalues.   (3.3)
```

The exact values are:

| inner/target type | `tau_0` | `tau_1` | `lambda_42` | `lambda_411` |
|---|---:|---:|---:|---:|
| A, 44 same | 704231136 | 246518112 | 37966336 | 0 |
| A, 22 same | 730147648 | 228526528 | 45082048 | 0 |
| A, 42 | 604558944 | 247577008 | 41279824 | 6455632 |
| A, 22 different | 529554912 | 243027184 | 44764432 | 13094800 |
| B, 33 same | 787183584 | 273638112 | 43987584 | 0 |
| B, 22 same | 813752640 | 255807360 | 50941440 | 0 |
| B, 33 different | 759620832 | 276496592 | 43332592 | 1916528 |
| B, 32 | 668089344 | 276130128 | 46992144 | 7959312 |
| B, 22 different | 590649840 | 272386368 | 50166000 | 14718672 |

As a check, in every row

```text
Tr H=tau_0+5tau_1+9lambda_42+10lambda_411,            (3.4)
```

and (3.4) gives the corresponding integer in (1.6).

### 3.1 The worst quotient explicitly

The largest numerical trace norm occurs for `B` with the target points in
two different 2-blocks.  In the invariant bases used by the exact script,
its two multiplicity actions are

```text
Q_0=
[ 85448880   334040400 ]
[ 66808080   505200960 ],                             (3.5)

Q_1=
[ 56772720   71416368   71416368 ]
[ 17854092  107806824   69179112 ]
[ 17854092   69179112  107806824 ].                   (3.6)
```

These bases are not orthonormal, so the displayed matrices need not look
symmetric; each is similar to the corresponding self-adjoint positive
block.  The remaining two eigenvalues are

```text
lambda_42=50166000,       lambda_411=14718672.         (3.7)
```

The normalized singular spectrum, included only as a guide, is

```text
0.013704890 (multiplicity 10),
0.021937116 (multiplicity 1),
0.022129143 (multiplicity 5),
0.022201931 (multiplicity 5),
0.025301483 (multiplicity 9),
0.049932755 (multiplicity 5),
0.084000042 (multiplicity 1).                         (3.8)
```

It sums to `0.942018554...`.  The exact proof below does not use these
decimal eigenvalues.

---

## 4. Exact trace-norm certificate

For a positive `m by m` matrix `C`, Cauchy--Schwarz gives

```text
Tr sqrt(C)<=sqrt(m Tr C).                             (4.1)
```

Apply (4.1) separately on the two multiplicity blocks in (3.1).  Equations
(1.5) and (3.3) give the exact upper bound

```text
||K_(p,T)||_1
 <=6^(-7)[sqrt(2tau_0)+5sqrt(3tau_1)
          +9sqrt(lambda_42)+10sqrt(lambda_411)].      (4.2)
```

Replacing each square root by its integer ceiling yields:

| type | numerical `S_1` guide | `S_2` | `S_infinity` guide | exact numerator in (4.2) |
|---|---:|---:|---:|---:|
| A, 44 same | 0.679934834 | 0.170516947 | 0.092207144 | 228963 |
| A, 22 same | 0.582402991 | 0.170516947 | 0.096526507 | 229569 |
| A, 42 | 0.839037567 | 0.170516947 | 0.085261037 | 254278 |
| A, 22 different | 0.889140603 | 0.170516947 | 0.079587340 | 263963 |
| B, 33 same | 0.716943594 | 0.180434181 | 0.097820087 | 242636 |
| B, 22 same | 0.617041714 | 0.180434181 | 0.101903113 | 243100 |
| B, 33 different | 0.817937618 | 0.180434181 | 0.095767202 | 256080 |
| B, 32 | 0.894346800 | 0.180434181 | 0.089629245 | 270388 |
| B, 22 different | 0.942018554 | 0.180434181 | 0.084000042 | 279418 |

Every exact numerator is divided by

```text
6^7=279936.                                           (4.3)
```

For the worst row the four ceiling terms are

```text
ceil sqrt(2tau_0)              =34371,
5 ceil sqrt(3tau_1)            =142930,
9 ceil sqrt(lambda_42)         =63747,
10 ceil sqrt(lambda_411)       =38370,                (4.4)
```

whose sum is `279418<279936`.  Each ceiling is certified by squaring the
displayed integer; for example

```text
28585^2<3tau_1=817159104<28586^2.                    (4.5)
```

This proves (0.4) without trusting a numerical singular-value computation.

The six constant maps use six additional matrix entries.  Triangle
inequality therefore gives the uniform constant-augmented estimate (0.5).
In fact their remote columns do not occur in the active mask, but the crude
six-unit triangle cost already leaves a strict gap.

The usual one-shot estimate instead gives

```text
||K_A||_1<=6||K_A||_2=1.023101681...,
||K_B||_1<=6||K_B||_2=1.082605083...,                 (4.6)
```

which explains exactly where the raw support wall loses the orbit
information.

---

## 5. Why the local nuclear gap is not yet a depth gap

Let `W_p^(k)` be the complete `k`-digit continuation mask from an exact
inner partition `p`.  Formally its next step has the operator-valued block
shape

```text
W_p^(k+1)
 =6^(-7)sum_(theta active from p)
    E_(theta_T,theta_R) tensor W_(ker theta)^(k).      (5.1)
```

If every continuation on the right were the same matrix, (5.1) would be a
Kronecker product and (0.4) would multiply.  It is not the same matrix.  To
replace `ker theta` by a canonical profile representative, one must permute
occurrences according to the blocks of `ker theta`.  When a block crosses
the target cut, this permutation depends jointly on `theta_T` and
`theta_R`.  It is not of the form

```text
U_(theta_T) X V_(theta_R).                            (5.2)
```

Nor is the selector in (5.1) one of the common-label rectangle Schur
idempotents used in the exact-kernel proof.  Thus ordinary trace norm gives
no inequality

```text
||W_p^(k+1)||_1
 <=max_q||W_q^(k)||_1 ||K_(p,T)||_1.                 (5.3)
```

### 5.1 A finite typed-real-ignment stress

The logical failure of (5.3) already appears in a `2 by 2` toy block.
Let

```text
L=epsilon [1 1;1 1],            epsilon=0.3.          (5.4)
```

Then `||L||_1=0.6<1`.  Give its four entries four successor types, and for
entry `(i,j)` choose a continuation matrix unit `E_(a_ij,b_ij)` so that all
four product row indices `(i,a_ij)` and all four product column indices
`(j,b_ij)` are distinct.  The controlled synthesis

```text
sum_(i,j)L_(i,j)E_(i,j) tensor E_(a_ij,b_ij)          (5.5)
```

is a four-entry partial matching.  It has four singular values `epsilon`
and trace norm `4epsilon=1.2>1`, although every continuation has trace norm
one and the aggregate local scalar mask has trace norm below one.

This is not asserted to be a physical counterexample to the exact `A/B`
automaton.  It proves that the desired tensorization cannot follow from the
nine local numbers alone.  A valid nuclear iteration would have to bound
the operator-valued typed synthesis in (5.1), not merely its scalar fiber.

---

## 6. The realignment-safe weighted profile contraction

The trace route is unnecessary for address entropy.  Use the exact recurrent
profile order

```text
(9,1,1,1,1,1),
(8,2,1,1,1,1),
(7,3,1,1,1,1),
(7,2,2,1,1,1),
(6,4,1,1,1,1),
(6,3,2,1,1,1),
(6,2,2,2,1,1),
A, B, (8,6), (7,7).                                  (6.1)
```

The exact domination matrix, including six constant-letter self loops, is

```text
M_14=
[90726 907200 907200 2721600 453600 3628800 2721600 0 0 2790 1080;
 40320 302406 201600 604800 50400 403200 302400 0 0 870 240;
 15120 75600 25206 75600 0 0 0 0 0 210 30;
 15120 75600 25200 75606 0 0 0 0 0 210 30;
 4320 10800 0 0 6 0 0 0 0 30 0;
 4320 10800 0 0 0 6 0 0 0 30 0;
 4320 10800 0 0 0 0 6 0 0 30 0;
 0 1382400 11750400 36403200 34905600 311500800 245721600
   354700806 1282147200 3840 2880;
 0 1555200 13478400 41472000 40936320 358594560 280350720
   394994880 1419871686 4320 4320;
 40320 302400 201600 604800 50400 403200 302400 0 0 876 240;
 1441440 32432400 86486400 259459200 151351200 1210809600
   908107200 681080400 2270268000 90090 51486].       (6.2)
```

For all-small rows, the entries are exact coefficients of the split-block
polynomial.  For a heavy row, all points outside its heavy block have one
common color.  The `(8,6)` row makes the six-block monochromatic.  The
`(7,7)` row is deliberately left unrestricted because the current axis
theorem gives no further restriction.  Hence (6.2) is an entrywise upper
matrix for the certified physical language, including that worst proper
state.

Direct multiplication with (0.6) gives (0.7).  Equivalently, for

```text
||z||_w=max_i |z_i|/w_i,                              (6.3)
```

one has

```text
||M_14 z||_w<=1902000000||z||_w.                     (6.4)
```

### 6.1 Lift to exact partitions, alignments, and matchings

Let `S` be any refinement of (6.1) which records an exact set partition,
the position of the fixed physical target pair, and any auxiliary matching
state.  Put

```text
w_tilde(s)=w_(profile(s)).                            (6.5)
```

For every refined one-digit transition matrix `T`, summing its successors
of profile `j` is bounded by the corresponding entry of (6.2).  Therefore,
componentwise,

```text
(T w_tilde)(s)
 <=sum_j M_14(profile(s),j)w_j
 <=1902000000 w_tilde(s).                            (6.6)
```

This remains true if a different canonical matching representative is
chosen after every digit.  Such a choice only permutes refined states.
Thus every product `T_k...T_1` satisfies the same weighted bound, and

```text
JSR({T/6^12})<=1902000000/6^12<1.                    (6.7)
```

This is the promised joint-spectral-radius statement.  It uses entrywise
support counts, for which deleting impossible histories is monotone, and
does not assert the false trace-norm monotonicity excluded in Section 5.

For the pair-target complete-word mask, Hilbert--Schmidt norm is exactly the
square root of normalized support and target rank contributes `6^(2k)` at
`k` digits.  Hence (6.7) gives the amplitude radius stated in (0.8).  With

```text
delta_14=log(6^12/1902000000)=0.1349418296...>0,       (6.8)
```

the early first-separation estimate of R-520 goes through with `b` replaced
by `1902000000`.

---

## 7. Exact-kernel Schur and late-suffix costs

Let `pi` be the equality partition of a common lower suffix, with

```text
v=|pi|=14-q,                  q>=1.                   (7.1)
```

Fix a physical pair target and let `c_T(pi)` be the number of `pi`-blocks
crossing its target/remote cut.  The normalized equality mask has the exact
trace norm

```text
6^(-7)6^((v+c_T)/2)=6^(-(q-c_T)/2).                  (7.2)
```

Profile `A` has five pair roles and profile `B` has four.  Summing crossing
counts over only those pair roles gives

```text
sum_T c_T(pi)<=q+t<=2q,                               (7.3)
```

where `t<=q` is the number of nonsingleton blocks.  Hence some fixed pair
target, chosen once for this `pi`, obeys

```text
c_T(pi)<=floor(2q/5) for A,
c_T(pi)<=floor(2q/4) for B,
c_T(pi)<=q-1,                                        (7.4)
```

and every common digit costs at most `6^(-1/2)`.

The one separating digit has Hilbert--Schmidt norm at most one and target
rank at most `36`, so its trace norm is at most six.  On the base equality
support, imposing the exact suffix kernel is Möbius inversion on the
`v` quotient blocks.  Every coarser equality selector is a direct sum of
common-label row/column rectangles and has Schur completely bounded norm
one.  Therefore the exact-kernel multiplier costs

```text
sum_rho |mu(hat0,rho)|=v!<=13!.                       (7.5)
```

Crucially, (7.5) is paid once for the complete suffix, not once per digit.
Thus the late mask satisfies

```text
||W_(d,ell,pi)||_1
 <=6 v! 6^(-(ell-1)/2).                              (7.6)
```

Outer matching realignments are inside the already summed unrestricted
outer mask, whose trace norm is one.  The target is not changed along the
suffix.  Hence neither (7.5) nor a matching factor enters the exponential
radius.

---

## 8. Physical synthesis typing

The address estimates above apply after a depth-uniform pair-target
cochannel has been constructed.  This final Hilbert step distinguishes the
two physical closed loads.

### 8.1 Two triples and four pairs

For physical profile `B`, target one of the four pair roles.  The remote
side contains two triple roles and three pair roles.  At `r=6`, R-520
Lemma 2.1 gives

```text
||K_(3,d)||<=sqrt(2),        ||K_(2,d)||=1.            (8.1)
```

Thus the remote synthesis norm is at most two, uniformly in depth, and the
pair-target Hilbert--Schmidt budget loses only that fixed factor.  The
ordered occurrence lift contributes

```text
sqrt((3!)^2(2!)^4)=24,                                (8.2)
```

also fixed in depth.  The weighted entropy and late nuclear bounds therefore
remove the former address obstruction for `B`.

### 8.2 One four-cell role and five pairs

For physical profile `A`, every pair target leaves the four-cell role on the
remote side.  The relevant synthesis is

```text
K_(4,d)delta_F=sigma^(-4) product_(u in F)X_u.        (8.3)
```

No current theorem proves

```text
sup_d||K_(4,d)||<infinity.                            (8.4)
```

Two distinct four-subsets may have unions of seven or eight cells, beyond
both subcritical productness and the exact six-cell axis-line dichotomy.
The ordered lift factor

```text
sqrt(4!(2!)^5)=16sqrt(3)                              (8.5)
```

is harmless, but it multiplies the unknown norm in (8.4).  Targeting the
four-cell role removes remote `K_4` only by making the cochannel domain
dimension `Theta(N_d^4)`, which lowers the entropy threshold from `6^12`
to `6^10`; the profile transfer is then supercritical.  Formally splitting
the four-cell role into two pair syntheses would assert an unproved reducing
tensor factor inside one physical role.

The trivial column bound permits `||K_(4,d)||=O(N_d^2)`, far larger than
either the certified Hilbert--Schmidt decay radius or the local nuclear gap.
Thus (0.4) cannot absorb the missing synthesis estimate.

---

## 9. Signed cumulants do not provide a universal substitute

The Gram improvement in Sections 3--4 is unsigned: the active mask has
zero-one entries.  At degree fourteen the `A` and `B` loads enter the exact
one-row cumulant expansion with positive multinomial multiplicities after
lower-load terms have been removed.  Individual marked orientations are not
identified by any proved role symmetry.

More abstractly, for any proposed signed complete-address mask `W`,

```text
sup_(||C||<=1)|Tr(C^*W)|=||W||_1.                    (9.1)
```

Choosing the polar contraction of `W` aligns every surviving sign.  Hence
cochannel contractivity alone cannot force cancellation between `A`, `B`,
or different marked orientations.  Any such cancellation would need a new
origin identity restricting the actual physical cochannel, not merely the
moment--cumulant signs.

---

## 10. Final boundary

The exact `r=6,n=14` ledger is now:

```text
raw largest-row support count:       supercritical;
all nine local pair-target S_1 masks: strictly contractive;
local S_1 tensorization:              blocked by controlled realignment;
weighted refined support JSR:         <=0.8737667376<1;
exact-kernel Schur cost:               one fixed v! factor;
physical B synthesis:                 uniformly bounded;
physical A synthesis:                 open at K_4.     (10.1)
```

Thus R-525 removes the claimed excess-two entropy wall and isolates the
first genuine typed obstruction.  A complete degree-`14` closure at the
first arity now requires the uniform/compressed four-cell synthesis estimate
(8.4), or another physical Schatten factorization which avoids `K_4`.

## 11. Registered status

Completed/registered.  The exact one-digit orbit quotients have a rigorous
uniform nuclear gap, and the exact weighted profile majorant has normalized
joint spectral radius below one even after refining by target alignment and
matching.  No local nuclear tensorization and no four-cell synthesis bound
is claimed.
