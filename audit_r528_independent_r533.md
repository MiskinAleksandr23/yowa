# R-533: independent adversarial audit of the R-528 four-cell endpoint

## 0. Verdict and audit boundary

This note independently audits

```text
R-528: the first-arity four-cell synthesis and excess-two closure.
```

The audit verdict is **accepted**.  Subject to the previously certified
inputs explicitly imported by R-528, its new conclusions are proved:

```text
r=6:  sup_d ||K_(4,d)||^2 <= 7,
      the marked profiles (4,2,2,2,2,2) and
      (3,3,2,2,2,2) tend to zero,
      and joint physical Gaussian moments extend through degree 14;

r=7:  sup_d ||K_(4,d)||^2 <= 5,
      which supplies the missing type-A endpoint in R-526 and extends
      joint physical Gaussian moments through degree 16.
```

No degree-fourteen input is used in the arity-six proof.  No
degree-sixteen input is used in the arity-seven repair.  The audit found
three points which merited explicit textual clarification rather than a
change of mathematical argument:

1. every remote slab product in the all-slab case of Theorem 2.1 is
   centered, and the correctly indexed cochannel is `C_(a,d-1)`;
2. the numerical Gram bounds apply to a fixed ordered orientation, while
   symmetrization over orientations costs only a depth-independent factor;
3. the fourth Appell polynomial is centered by subtracting its scalar
   mean.

All three clarifications are present in the audited version of R-528.
They are recorded precisely in Section 12 below.

The imported results audited elsewhere and not reproved here are the
physical hierarchy identities of R-442, the arbitrary-function axis-line
dichotomy of R-478, Gaussian moments through degree thirteen from
R-516/R-520/R-523, and the exact weighted address certificate of R-525.
The present audit checks every use of those results against its stated
hypotheses.

---

## 1. The low-cardinality rerooting theorem

Let `r>=4`, let `U subset [r]^d` have `k` distinct cells, and suppose

```text
r < k <= 2r-3.                                      (1.1)
```

For bounded centered payloads `(f_u)_(u in U)`, R-528 claims

```text
int_(eta_d) product_(u in U) J_u f_u = 0.           (1.2)
```

We verify the depth induction in every slab-load case.

### 1.1 One occupied slab

If all cells have the same distinguished innermost digit, deleting that
digit maps `U` injectively into `[r]^(d-1)`.  Indeed two words with a common
deleted digit can have the same remaining word only if the original words
were equal.  The selected slab has law `eta_(d-1)`, so its correlation is
exactly the correlation at depth `d-1` with the same `k`.  Thus the
induction hypothesis is applied with unchanged cardinality and without a
change of payloads.

This verifies both the induction legality and the preservation of
distinct cells in the `q=1` case.

### 1.2 Between two and `r-1` occupied slabs

If `2<=q<r`, the occupied slabs have product law as full copies of
`eta_(d-1)`.  Since `k<2r`, at least one occupied slab has load at most
`r-1`.  Its cells are distinct and subcritical, hence their joint law is
product.  Its product of centered payloads has mean zero.  Independence of
the occupied slabs then makes the complete correlation zero.

No independence between cells in different recursively chosen directions
is inferred here: only the certified proper product law of the selected
innermost slabs is used.

### 1.3 All `r` slabs occupied

Let the positive slab loads be `(s_0,...,s_(r-1))`.  From (1.1), every
load satisfies

```text
s_i <= k-(r-1) <= r-2.                              (1.3)
```

Thus every within-slab product is centered by subcritical persistent-cell
productness.  Since `k<2r`, at least one slab is a singleton; take such a
slab `a` as target.  Since `k>r`, a remote slab `b` is heavy, with

```text
2 <= s_b <= r-2.                                    (1.4)
```

Write the target function as `J_v f`.  At depth `d`, the relevant joining
is the joining of the oldest-innermost slabs of `eta_d`, so the correctly
indexed forward cochannel is `C_(a,d-1)`.  The certified identity gives

```text
C_(a,d-1) J_v f
  = (tensor_(i!=a) J_v) C_(a,0)f.                  (1.5)
```

Consequently the response lies in `tensor_(i!=a)J_vH_0`.  In slab `b`,
Lemma 1.1 of R-528 applies to the product on `s_b` distinct cells because
`2<=s_b<=r-2`, and gives

```text
J_v^* product_(u in U_b)J_u f_u = 0.                (1.6)
```

The remote tensor is a simple tensor over slabs.  Orthogonality in the
single `b` leg therefore annihilates its pairing with (1.5).  This proves
(1.2).

The argument uses the forward cochannel in the same physical slab
orientation in which the recursion is defined.  It neither exchanges two
row limits nor replaces an innermost direction by an unlicensed outer
face.

### 1.4 Endpoint and adversarial model check

At `k=2r-2`, (1.3) weakens to `s_i<=r-1`; testing a heavy `r-1` cell
product against the forced common word can then expose exactly `r` cells
on an axis line.  The proof therefore stops at the claimed endpoint.

The hard recursive parity hierarchy supplies the expected stress.  Its
dual code contains every axis line of weight `r`; the symmetric difference
of two axis lines meeting at one cell has weight `2r-2`.  Conversely, a
direct enumeration of the two-dimensional line-code spans gives no dual
word in the forbidden interval:

```text
r=4: no weight 5;
r=5: no weights 6 or 7;
r=6: no weights 7, 8, or 9;
r=7: no weights 8, 9, 10, or 11.
```

This is not used as a proof, but it tests both the theorem and the claimed
sharpness.  More general abstract proper-product secret-sharing laws also
cannot violate (1.2) while retaining (1.5), because the proof above uses
only exact Hilbert-space identities.  A higher-cardinality correlation can
be inserted only after dropping the forward common-word identity; such a
model is not a physical-hierarchy countermodel.

---

## 2. Four-cell Gram support at arity six

For distinct four-sets `F,G`, put `s=|F intersect G|`.  Expand the product
of the two payloads at every shared cell into its scalar mean and centered
part.  All statements below hold for different bounded centered payloads
in every occurrence.

### 2.1 Intersection three

The symmetric difference has two cells, each carrying a centered factor.
Every expansion term uses at most five distinct cells.  Subcritical
productness leaves a centered exclusive cell, hence every term is zero.

### 2.2 Intersection two

The four symmetric-difference cells are centered.  Terms having zero or
one centered shared-cell component use four or five centered cells and
vanish.  The only possible term has both shared-cell components centered
and uses six cells.  R-478 makes it zero unless

```text
F union G = L
```

for one six-point coordinate-axis line `L`.

For a fixed four-subset `F subset L`, every neighbor is

```text
G=(L\F) union E,             E in binom(F,2).        (2.1)
```

There are exactly six choices.  The fifteen four-subsets of `L` form the
corresponding finite component.

### 2.3 Intersection one

The scalar part at the shared cell leaves the six cells of `F triangle G`.
It can be nonzero only when that set is an axis line `L`.  The centered
part uses seven distinct centered cells and is zero by Theorem 2.1.  Thus
one must have

```text
F={z} union A,
G={z} union (L\A),
A in binom(L,3),             z notin L.              (2.2)
```

For a fixed vertex this gives exactly one neighbor.  A four-set cannot
contain axis triples belonging to two distinct lines: such triples would
share two points, whereas distinct coordinate-axis lines meet in at most
one point.  These components are therefore matchings.

### 2.4 Intersection zero and component separation

Eight distinct centered cells occur and Theorem 2.1 makes the entry zero.
A vertex of the six-line component cannot be a vertex of an external
matching: in the former all four points lie on the line, while in the
latter the common point `z` is outside it.  Hence the maximum off-diagonal
degree is exactly six.

The independent incidence script reproduced

```text
15 vertices and degree 6       for an r=6 axis component;
20 vertices and degree 1       per fixed (line,z) matching family.
```

---

## 3. Four-cell Gram support at arity seven

For intersections three and two, every expansion term is killed below
arity seven by a centered symmetric-difference cell.  For intersection
one, the scalar shared-cell part leaves six subcritical cells and vanishes;
the centered part uses the seven-cell union and can survive only if that
union is an axis line.  Disjoint four-sets give eight centered cells and
vanish by Theorem 2.1.

On a fixed seven-point line, a four-set has a neighbor with intersection
one by choosing the common point in the four-set and adjoining all three
points in its complement.  Thus it has exactly four neighbors.  A
four-set lies in at most one axis line.  The resulting component has
thirty-five vertices and degree four.

---

## 4. Scalar and polarized synthesis norms

For a fixed ordered orientation, the diagonal map at a four-set is an
isometry: four distinct persistent cells have product law.  The
operator-valued off-diagonal Gram block is `K_F^*K_G`, hence is a
contraction.  Sections 2--3 show that all other blocks are zero.  The block
Schur test therefore gives

```text
||K_(4,d)||^2 <= 1+6=7          at r=6,
||K_(4,d)||^2 <= 1+4=5          at r=7.              (4.1)
```

The zero-block proofs were made with arbitrary centered payloads, so they
extend from bounded algebraic tensors to the Hilbert tensor fibers by
density.  There is no use of scalar-sign polarization.  Summing the
finitely many ordered orientations can introduce a factor depending on
`4!`, but never a factor depending on `N=r^d`.  This is precisely the
fixed orientation factor recorded later in R-528.  Thus the bound needed
by the address entropy argument is uniform in depth.

---

## 5. Exact quartic Appell--Hoeffding audit

Let

```text
S=N^(-1/2)sum_u X_u,
A_u=X_u^2-sigma^2,
B_u=X_u^3-mu_3.
```

After subtraction of its scalar mean, the fourth Appell polynomial is

```text
R_4(S)=S^4-6sigma^2S^2-4(mu_3/sqrt(N))S+3sigma^4
       -E[S^4-6sigma^2S^2+3sigma^4].                (5.1)
```

The equality-pattern coefficients in R-528 were checked independently:

```text
[2,1,1]: 12,
[2,2]:    6,
[3,1]:    4,
[4]:      1.
```

Replacing squares and cubes by `A_u+sigma^2` and `B_u+mu_3`, respectively,
and combining the scalar pieces with `-6sigma^2S^2` and the Appell linear
correction yields, modulo a scalar,

```text
R_4-R_4^[4]
 =(12/N^2)sum_(i,j,k distinct; j<k)A_iX_jX_k
  +(6/N^2)sum_(i<j)A_iA_j
  +(4/N^2)sum_(i!=j)B_iX_j
  -(24sigma^2/N^2)sum_(i<j)X_iX_j
  +(1/N^2)sum_i
     [X_i^4-Eh^4-6sigma^2A_i-4mu_3X_i].             (5.2)
```

In particular, the coefficient of a fixed pair in the scalar part of the
`[2,1,1]` term is `12sigma^2(N-2)/N^2`; subtracting
`12sigma^2/N` leaves `-24sigma^2/N^2`.  Similarly, the surviving one-cell
`A_i` and `X_i` coefficients are `-6sigma^2/N^2` and
`-4mu_3/N^2`.  This verifies the two coefficients most vulnerable to a
hidden order error.

For the three-cell sum, equal supports give `O(N^3)` support pairs.  At
`r=6`, two disjoint triples can contribute only when their union is an
axis line.  There are `d6^(d-1)=O(dN)` such lines and only a fixed number
of splittings.  Hence

```text
N^-4 O(N^3+dN)=O(N^-1)                              (5.3)
```

for its squared norm.  At `r=7`, the six-cell union is subcritical and the
axis term is absent.  Each two-cell sum has only `O(N^2)` nonzero support
pairs and therefore `L2` norm `O(N^-1)`.  The one-cell line in (5.2) has
orthogonal cell summands and norm `O(N^-3/2)`.  Thus

```text
||R_4-R_4^[4]||_2=O(N^-1/2).                        (5.4)
```

Testing any component supported on two, three, or four distinct cells
against `J_wH_0` uses at most five cells and leaves another centered cell.
It follows exactly that

```text
J_w^*R_4^[>=2]=0.                                   (5.5)
```

All arguments are multilinear and polarize by a finite expansion.  The
reduction to the four-distinct component uses Cauchy--Schwarz across a
proper family of physical roles; the remote role-polynomial norms require
moments of degree at most thirteen.  No degree-fourteen norm is inserted.

---

## 6. Pair-target Hilbert typing

The pair synthesis is an isometry.  The arity-six triple synthesis has
norm at most `sqrt(2)`.  With a physical pair role as target, the completed
cochannels satisfy

```text
||B_(A,a,d)|| <= sqrt(7),
||B_(A,a,d)||_(S_2)^2 <= 7|E_d|,

||B_(B,a,d)|| <= 2,
||B_(B,a,d)||_(S_2)^2 <= 4|E_d|.                    (6.1)
```

Here the Hilbert--Schmidt statement is on the finite address space for
fixed payload assignments.  Polarized payload fibers are handled before
this step and contribute only the fixed orientation constants

```text
sqrt(4!(2!)^5),             sqrt((3!)^2(2!)^4).      (6.2)
```

Even replacing these displayed constants by a coarser finite bound would
not alter an entropy exponent.  The target address rank is `Theta(N^2)`,
so the squared-support threshold is exactly `6^12`.

---

## 7. Repeated-source incidence sectors

The leading distinct-cell forms have fourteen occurrences, and within
each physical role no two occurrences occupy the same source cell.  Thus
a source vertex is incident with each physical role at most once and has
degree at most six.

Let an incidence pattern have `v<14` vertices, of which `t` are incident
with all six roles.  The moment theorem through degree thirteen and the
partition-lattice inversion uniformly bound every centered injective
statistic of order at most thirteen.  If `q<=t` full vertices are
scalarized, the unnormalized bound is

```text
O(N^((v+q)/2)).                                     (7.1)
```

After the physical normalization `N^-7`:

```text
t=0: v<=13,                  exponent <=-1/2;
t=1: v<=1+(14-6)=9,          exponent <=-2;
t=2: v<=2+(14-12)=4,         exponent <=-4.          (7.2)
```

Three full vertices would consume eighteen incidences and are impossible.
Non-full vertex means vanish at the licensed outer-row limit because their
incident physical roles form a proper family.  Uniformity in the bounded
moving line payloads permits that limit after the finite incidence
decomposition.  The desired order-fourteen moment is nowhere used.

---

## 8. Weighted early address bound

The R-525 integer certificate was recomputed directly.  For

```text
w=(1006,1001,1001,1001,1001,1000,1001,
   11252,12378,1001,20208)^T,
```

one has componentwise

```text
M_14 w <= 1902000000 w < 6^12 w.                    (8.1)
```

The threshold slack is

```text
6^12-1902000000=274782336,                           (8.2)
```

and the minimum componentwise slack in the first inequality is

```text
18057500982.                                         (8.3)
```

Giving every refined partition, target-alignment, and matching state the
weight of its coarse profile is legitimate because the sum of refined
successors of each profile is bounded by the corresponding entry of
`M_14`.  Canonical realignment only permutes refined states.  Thus the
weighted estimate controls arbitrary products of the refined transition
matrices and does not make the invalid local trace-norm tensorization
rejected in R-525.

The four-cell synthesis is attached once to the completed depth-`d`
cochannel.  Its factor `sqrt(7)` is not multiplied at each address digit.
This yields the early estimate stated in R-528.

---

## 9. Late exact-kernel target

Let a common suffix partition `pi` have `v=14-q` blocks.  If its
nonsingleton blocks are `B_1,...,B_t`, then

```text
q=sum_j(|B_j|-1),            q+t=sum_j|B_j|.         (9.1)
```

For a fixed nonsingleton block `B_j`, the number of pair-role cuts crossed
by that block is at most `|B_j|`: every counted target role contains at
least one occurrence of `B_j`, and pair roles are disjoint occurrence
sets.  Therefore

```text
sum_a c_a(pi) <= q+t <=2q.                           (9.2)
```

There are five pair roles in profile A and four in profile B.  Averaging
gives a target, chosen once from the fixed partition `pi`, for which

```text
c_a(pi)<=floor(2q/5)        in A,
c_a(pi)<=floor(2q/4)        in B,
c_a(pi)<=q-1.                                      (9.3)
```

The normalized equality digit then has exact trace norm

```text
6^-7 6^((v+c_a)/2)
  =6^(-(q-c_a)/2) <=6^-1/2.                         (9.4)
```

The target may depend on the finitely many fixed suffix partitions because
the same complete-role scalar can be rerooted in any physical pair role.
It is never changed after digit summation begins.  The separator cost six,
the exact-kernel Möbius cost `v!`, and the unrestricted outer digit cost
one are all paid once in the stated places.  Balancing the early and late
estimates gives exponential decay of the complete disjoint sector.

---

## 10. Singleton profiles at total degree fourteen

If all six positive role loads are at most five, R-446 Lemma 3.3 applies
at a singleton role.  Otherwise the unique heavy load is one of
`6,7,8,9`; after subtracting the mandatory singleton in each other role,
the only excess profiles are

```text
m=9: empty;
m=8: (2);
m=7: (3) or (2,2);
m=6: (4), (3,2), or (2,2,2).                        (10.1)
```

Reroot first at a singleton.  The forward response forces one common word
in every remote role.  Equations (5.5) and the quadratic/cubic analogues
show that every non-heavy component supported on at least two cells has
zero projection onto that common word, so the corresponding term is
exactly zero.

Every surviving non-heavy nonlinear role is its one-cell component.  Its
explicit norm coefficient is at most

```text
N^-1/2 for degree two,
N^-1   for degree three,
N^-3/2 for degree four.                              (10.2)
```

After these components are extracted, all five roles remote from the
heavy one are complete-grid one-cell averages.  Rerooting at the heavy
role and using the R-442 adjoint identity supplies

```text
N^((2-6)/2)=N^-2.                                   (10.3)
```

The remaining inner product contains the degree-`m` heavy polynomial and
one additional complete-grid average, hence has total degree at most ten.
It is uniformly bounded by the established moment range through thirteen.
This proves decay of every singleton profile without an `L2` bound of
degree eighteen for the heavy polynomial.

---

## 11. Cumulant closure and the arity-seven endpoint

In the exact order-fourteen one-row cumulant recursion, constant label maps
give

```text
6^(1-14/2) kappa_(14,d)=6^-6 kappa_(14,d).           (11.1)
```

Nonconstant proper-image maps vanish by proper productness.  Every
partition term containing a smaller complete-role block is lower
triangular and tends to zero by the polarized theorem through degree
thirteen.  Section 10 removes every surjective load with a singleton.
After subtracting two from every remaining positive load, the total excess
is two, so the only profiles are

```text
(4,2,2,2,2,2),             (3,3,2,2,2,2).           (11.2)
```

Sections 2--9 remove both profiles in every marked orientation.  Iteration
of the strict contraction in (11.1) gives vanishing of every polarized
fourteenth cumulant.  The moment--cumulant formula and the already known
lower cumulants give joint Gaussian moments through degree fourteen.

At arity seven, the exact raw alphabet check is

```text
647824247077 < 7^14=678223072849.                    (11.3)
```

The repeated-incidence proof uses only moments through degree fifteen, the
late target has at least five available pair roles, and the quartic
remainder has no six-cell axis exception.  Section 3 supplies the only
missing type-A synthesis estimate, `||K_(4,d)||<=sqrt(5)`.  In the
singleton ledger the heavy load is at most ten, so the final inner product
has degree at most eleven, again below fifteen.  The corrected R-526
argument therefore extends the arity-seven range through degree sixteen.

---

## 12. Repair ledger and final circularity audit

The three clarifications requested during the independent audit are now
present in R-528.

1. **Centered slab products and index.**  The proof of Theorem 2.1 now
   records `s_i<=r-2` for every slab, explicitly deduces that every
   within-slab product is centered, and uses `C_(a,d-1)` in the
   distinguished oldest-innermost direction.

2. **Ordered polarization.**  Theorem 3.3 treats the fiber over a fixed
   ordered four-set orientation.  It then states separately that
   symmetrizing over `4!` orientations costs only a fixed payload factor.
   Thus the numerical Schur bound is not silently asserted for an
   unnormalized sum of all orientations.

3. **Scalar centering of the Appell polynomial.**  Equation (4.2) now
   subtracts

   ```text
   E[S^4-6sigma^2S^2+3sigma^4]
   ```

   and explicitly identifies the alternative modulo-scalar convention.

The final quantifier and circularity checks are as follows.

1. The arity, marked physical row, target orientation, and bounded payloads
   are fixed before depth tends to infinity.
2. The low-cardinality theorem is exact at finite depth.
3. The Gram estimate uses only subcritical productness, the exact
   arbitrary-function `r`-cell axis theorem, and the new low-cardinality
   gap.
4. The quartic remainder uses at most the already known degree-thirteen
   role moments.
5. Repeated-source injections have order at most thirteen.
6. The PF certificate is an exact integer inequality and remains valid
   after the required state refinements.
7. The late target is fixed before the suffix digits are summed.
8. The singleton proof bounds a final moment of degree at most ten, not a
   square of the heavy degree-nine polynomial.
9. The cumulant recursion uses degree fourteen only on its left side and
   in the contracted constant-map term; every forcing term is independently
   removed.
10. Every assertion is marked and polarized.  No role symmetry, scalar
    cancellation, or preferred-sign polarization is assumed.

Accordingly R-528 is accepted as a complete proof of its stated finite
higher-moment advances.  It does not assert, and this audit does not infer,
an origin-sensitive positive comparison or an all-orders theorem.
