# Independent hostile audit of R-806: fixed-complexity near-invariant descent

## 0. Verdict

R-806 passes independent hostile audit without a primary repair.

The audited primary bundle is

```text
e8fbadcc1fd351674b802d0d0b70b0a61de5d72ad3e536a2d116864e81bc6598  report
253f69849b37e87620120c4f73551c76e9052857496344c23890307ff4c17269  checker
fd67efde4381f1002776821bbeba442cfc225a2161ef41ca1e9be0f31ca1fab8  manifest
```

The two firewalls have the claimed exact scope.

1. One fixed mixing Bernoulli product transformation carries uniformly
   bounded, fixed-degree, pure-full-top moving-color functions with
   arbitrarily slow Fejer decay.  The Rokhlin half-tower constants and the
   product telescoping estimate are correct.
2. One mixing Bernoulli marginal transformation has a nonergodic `q`-fold
   self-joining whose every strict coordinate marginal is the full product,
   while one centered fixed-degree full-top parity character is invariant.

Neither model is promoted to a literal fixed-color same-sequence graph row.
The first changes its factor color with the tower height; the second is not
an off-diagonal graph cluster.  Therefore the audit conclusion is exactly

```text
boundedness + fixed multiplicative degree + proper faces: INSUFFICIENT;
fixed colors + literal same-sequence off-diagonal origin: OPEN.  (0.1)
```

The normalized failed-Fejer vector is an approximate invariant, generally
weakly null, rather than a nonzero invariant source vector.  The spectral
shrinking-arc estimate has the correct constant.  The doubled moving-half
ledger is exactly `4 -> 8 -> 4`, with every original role retained.

Independent status:

```text
PASS; G_literal-fixed-color-full-top-spectral-dispersion REMAINS OPEN.
                                                               (0.2)
```

Consequently `G_centered-four-row-cofinal-Fejer-fusion` and the separate
marked-packet continuation remain open.  No multiple-mixing theorem and no
graph-origin counterexample are claimed.

---

## 1. Approximate-invariant normalization and spectral mass

Let

```text
w_j=A_(M_j)H_j^0,
v_j=w_j/||w_j||_2,
||H_j^0||_2<=B,
||w_j||_2>=delta>0.                                (1.1)
```

For `A_M=M^(-1)sum_(a=1)^M V^a`, the endpoint telescope is

```text
Vw_j-w_j=M_j^(-1)(V^(M_j+1)H_j^0-VH_j^0).         (1.2)
```

Hence

```text
||Vv_j-v_j||_2<=2B/(delta M_j)->0.                 (1.3)
```

Every `v_j` is centered and has norm one.  A weak cluster point is
`V`-invariant by (1.3).  Source ergodicity makes it constant, while
centeredness makes it zero.  Norm-one vectors can converge weakly to zero,
so no contradiction follows.  In particular, (1.3) does not say that the
literal unsmoothed `H_j^0` is almost invariant.

The spectral estimate is also exact.  Write

```text
D_M(z)=M^(-1)sum_(a=1)^M z^a.                      (1.4)
```

For `z=e^(it)`, `|t|<=pi`, the elementary sine bound gives

```text
|D_M(e^(it))|<=pi/(M|t|).                          (1.5)
```

Thus outside `|t|<C/M`, `|D_M|<=pi/C`.  Since the spectral measure of
`H_j^0` has total mass at most `B^2`, choosing

```text
C>=sqrt(2)pi B/delta                               (1.6)
```

makes the outside contribution at most `delta^2/2`.  From

```text
delta^2<=int |D_(M_j)|^2 d sigma_j                 (1.7)
```

and `|D_M|<=1` one obtains

```text
sigma_j({e^(it):|t|<C/M_j})>=delta^2/2.            (1.8)
```

This is moving spectral mass in shrinking arcs, not an atom at one in any
fixed row.

The proposed equality-case descent is unavailable because only
`||A_MH||>=delta` is known.  The ratio to `||H||` need not tend to one.
Cesaro smoothing produces a sum of `M` translated full-top products, so its
additive graph complexity grows even when every summand has fixed
multiplicative degree.

---

## 2. Exact `4 -> 8 -> 4` role ledger

With `m=r-1` protected remote roles, one moving half has occurrence labels

```text
(g,p),                 1<=g<=4, 1<=p<=m.           (2.1)
```

There are four endpoint groups and `4m` role occurrences.  A fixed-lag
coefficient doubles the labels to

```text
(g,p,c),               c in {0,1},                 (2.2)
```

giving eight endpoint groups and `8m` occurrences.  The two copies on one
track have bounded relative displacement and may be multiplied into one
lag-dependent color:

```text
(g,p,0),(g,p,1) ->(g,p).                            (2.3)
```

After grouping there are four composite group vertices and `4m`
occurrences.  Projection to the original role index `p` is still onto every
one of the `m` roles.  Conjugation, cross-polarization and centering change
colors and coefficients, not this incidence projection.

Therefore neither the first nor a repeated van der Corput step creates a
registered proper original-role face.  The corrected count is not
`4 -> 16 -> 8`; it is exactly

```text
4 groups ->8 lagged groups ->4 paired group vertices,
all original roles retained.                       (2.4)
```

---

## 3. Dynamic full-top parity self-joining

Let `T` be the fair Bernoulli shift and choose a global fair sign `C`, fixed
by the time shift.  Let `X^(1),...,X^(q-1)` be independent Bernoulli sign
processes and define

```text
X^(q)_t=C product_(i=1)^(q-1)X^(i)_t.              (3.1)
```

Each coordinate process has the Bernoulli marginal.  More strongly, every
strict coordinate subcollection has the product process law over all times.
If `X^(q)` is omitted this is immediate.  If it is retained, at least one
free Bernoulli lane is omitted; solving (3.1) for that omitted lane is a
coordinatewise measure-preserving bijection, and the product law is
independent of `C`.

The complete character is

```text
F_top(x_1,...,x_q)=product_(i=1)^q x_i(0)=C.       (3.2)
```

It is centered, has norm one, and under diagonal time shift remains equal
to `C`.  Integrating out any coordinate kills it.  Thus it is a pure
full-top invariant in a self-joining of copies of one mixing marginal
transformation, even though every strict coordinate marginal is product.

Taking `q=4m` matches the full endpoint-track degree and is stronger than
deleting one original four-track role bundle.  This proves the algebraic
implication

```text
mixing marginals + all proper joining faces
 -> no invariant fixed-degree full top                           (3.3)
```

false.

The joining itself is nonergodic because it remembers `C`.  It is not an
off-diagonal graph cluster of the Bernoulli shift; separated Bernoulli
cylinder coordinates cannot create its global time-invariant secret.  R-806
uses it only to show that an equality-case proof must use graph origin in
addition to proper-face algebra.

---

## 4. Rokhlin half-tower fixed-degree firewall

Let `S` be one fixed invertible Bernoulli shift.  For even `L`, choose a
Rokhlin base `B_L` with disjoint levels through `L-1` and tower measure
greater than `1-epsilon_L`, where `epsilon_L->0`.  Put

```text
A_L=union_(t=0)^(L/2-1)S^tB_L,
alpha_L=mu(A_L),
h_L=1_(A_L)-alpha_L.                               (4.1)
```

Disjointness gives

```text
(1-epsilon_L)/2<alpha_L<=1/2.                      (4.2)
```

For all large `L`, `1/4<=alpha_L<=1/2`, so

```text
||h_L||_2^2=alpha_L(1-alpha_L)>=1/8,
||h_L||_infinity<=1.                               (4.3)
```

The half-tower and its one-step shift differ only at the two boundary
levels.  Since `mu(B_L)<=1/L`,

```text
||Sh_L-h_L||_2^2
 =mu(SA_L triangle A_L)
 =2mu(B_L)<=2/L.                                   (4.4)
```

Fix `D=4m` and put `T=S times ... times S` on `D` independent lanes and

```text
H_L=product_(s=1)^D h_L(x_s).                      (4.5)
```

The transformation `T` is one fixed mixing Bernoulli product.  The functions
have fixed multiplicative degree `D`, are centered and uniformly bounded.
Independence and (4.3) give

```text
||H_L||_2>=eta_D:=8^(-D/2).                        (4.6)
```

Product telescoping, with every other factor bounded by one, gives

```text
||TH_L-H_L||_2<=D sqrt(2/L).                       (4.7)
```

Then

```text
||T^aH_L-H_L||_2<=aD sqrt(2/L),

||A_MH_L-H_L||_2
 <=M^(-1)sum_(a=1)^M aD sqrt(2/L)
 =(M+1)D sqrt(2/L)/2.                              (4.8)
```

Choosing `L` after `M` so that the last bound is at most `eta_D/2` proves

```text
||A_MH_L||_2>=eta_D/2.                             (4.9)
```

This supplies a cofinal failed-Fejer family with one fixed degree and one
fixed mixing action.

Indexing the lanes by `(g,p)`, `1<=g<=4`, `1<=p<=m`, gives the exact
four-group ledger.  Deleting any original role integrates out its four
independent centered factors and kills the full product.  Hence every
registered proper role face is zero.

The factor color `h_L`, however, changes with the tower height.  It is not
one of a frozen finite list of endpoint colors transported to later literal
same-sequence graph rows.  This scope distinction is essential and is stated
correctly in R-806.

---

## 5. Fixed colors and literal graph origin

The Bernoulli Walsh model confirms that fixing colors can matter.  For a
nonempty finite coordinate set `S`, the character `chi_S` satisfies

```text
<T^a chi_S,T^b chi_S>=1_(S+a=S+b).                 (5.1)
```

A finite nonempty subset of the integers has no nonzero translation period,
so the `M` translates are orthonormal and

```text
||A_M chi_S||_2^2=1/M                              (5.2)
```

uniformly over the position of `S`.  A fixed finite Walsh expansion has the
same `O(1/M)` conclusion with a fixed finite collision constant.

This positive calculation uses full Bernoulli coordinate independence.  In
the general graph problem the fixed-lag object is the grouped complete full
top from Section 2, not a controlled proper face.  Conversely, the parity
self-joining shows that fixed colors plus abstract proper-face identities do
not suffice unless literal off-diagonal origin is used.

The remaining graph-specific statement is therefore correctly isolated as

```text
G_literal-fixed-color-full-top-spectral-dispersion:
no cofinal literal same-sequence fixed-color row catalogue retains positive
spectral mass in O(1/M)-arcs about one.                         (5.3)
```

Proving its norm form would imply the stronger R-803 Fejer route.  The
direct scalar R-803 gate is weaker and remains logically possible even if
the norm form is not proved.

R-799/R-801 continue to remove the crossed residual only after centered
interchange, and R-804 still leaves the selected-continuation/current-energy
chronology separate.  None of these results supplies (5.3).

---

## 6. Final independent ledger

```text
failed norm-Fejer estimate
 -> normalized approximate invariants;                          PASS

normalized approximate invariants in a mixing source
 -> nonzero invariant source vector;                            FALSE

failed Fejer lower bound
 -> shrinking-arc spectral mass delta^2/2;                      PASS

fixed multiplicative degree of each literal summand
 -> fixed additive complexity after Cesaro smoothing;           FALSE

moving-half fixed-lag incidence
 -> 4 groups / 8 groups / 4 paired groups, all roles retained;  PASS

one Bernoulli mixing marginal + all strict product marginals
 -> no centered invariant full-top joining character;           FALSE
                                      exact parity joining

one fixed mixing T + uniform L_infinity + fixed degree
 + all proper role faces zero
 -> uniform Fejer decay for moving colors;                       FALSE
                                      exact half-tower product

fixed finite Walsh colors in a fully product model
 -> uniform Fejer decay;                                        PASS

moving-color tower firewall
 -> literal fixed-color same-sequence graph counterexample;     FALSE

parity joining firewall
 -> off-diagonal graph cluster counterexample;                   FALSE

G_literal-fixed-color-full-top-spectral-dispersion;              OPEN
G_centered-four-row-cofinal-Fejer-fusion;                         OPEN
marked-packet/current-energy continuation;                       OPEN SEPARATE

universal multiple-mixing theorem;                               OPEN
graph-origin counterexample;                                     NONE CLAIMED.
```

## Frozen primary bundle audited

```text
e8fbadcc1fd351674b802d0d0b70b0a61de5d72ad3e536a2d116864e81bc6598  r806_fixed_complexity_near_invariant_descent_attack.md
253f69849b37e87620120c4f73551c76e9052857496344c23890307ff4c17269  verify_r806_fixed_complexity_near_invariant_descent_attack.py
fd67efde4381f1002776821bbeba442cfc225a2161ef41ca1e9be0f31ca1fab8  fixed_complexity_near_invariant_descent_attack_r806.sha256
```
