# Independent hostile audit of R-717

Frozen primary artifacts:

```text
soft_block_cyclic_gap_r717.md
SHA-256 e489b26af098cfe01426eb3d6493337ede6233e916db1d90cb59db96960ed6fa

verify_r717_soft_block_cyclic_gap.py
SHA-256 e5a1438299efca3aadb58a87ade2ed98a61249608889d8796854bc3673174700
```

The primary manifest passed before this audit began.

## Verdict: ACCEPT in the frozen full-block/real-type scope

The strengthened R-717 terminal inequality is correct.  For an arbitrary
finite-dimensional orthogonal representation, the full Frobenius
row-major/column-major discrepancy gives a strict obstruction exactly when
the representation image is nonabelian.  No irreducibility is needed for
that statement.  Absolute real irreducibility,

```text
End_G(R^d)=R I,                                      (0.1)
```

is sufficient and necessary for the particular scalar Schur relation used
to obtain the dimension-only closed formula

```text
E Q_pq(R)Q_pq(C)=d^(-s(s-1)),
Delta_F=2d[1-d^(-s(s-1))].                          (0.2)
```

The earlier candidate with only irreducibility over `R` was false: a
planar cyclic rotation representation has complex commutant and commuting
image.  This was reported during the hostile audit and is repaired in the
frozen primary.  The repair goes further and retains the full Frobenius
norm instead of projecting to one coefficient.  For the `D8`, `r=3`
case this upgrades the valid but weaker floors `1/32,1/192` to

```text
sum_l epsilon_l >=1/8,       max_l epsilon_l>=1/48. (0.3)
```

No remaining falsification was found inside the frozen scope.  The result
is still conditional on one physically licensed synchronized array and
full-block calibration on all its lines.  It does not promote R-710's one
moving scalar response to such a block and is not a proof of multiple
mixing.

---

## 1. The general Frobenius endpoint and its constants

For a line with orthogonal target `T` and remote product `P`, the score
defect has the exact identity

```text
E||T-P||_F^2=2d epsilon_l.                           (1.1)
```

Let `R,C` be the two deterministic ordered products of the same interior
cells.  Telescoping through the common target `M_00`, first down column
zero and through the interior rows, and then across row zero and through
the interior columns, gives

```text
||R-C||_(L2(F))
 <=sqrt(2d) sum_(all 2r lines) sqrt(epsilon_l).      (1.2)
```

There are exactly `r` terms on each route: one outer line and `s=r-1`
inner lines.  Orthogonal multiplication preserves Frobenius norm, so no
dimension or arity factor is missing in either telescoping sum.

For orthogonal `R,C`,

```text
0<=||R-C||_F^2<=4d.                                  (1.3)
```

With the convention `d_TV=sup_A|nu(A)-mu(A)|`, a function in `[0,M]`
satisfies

```text
|E_nu f-E_mu f|<=M d_TV(nu,mu).                     (1.4)
```

This follows from the layer-cake representation; the factor `2M` for a
general signed `[-M,M]` function is not applicable.  A two-point law with
`mu=(1/2,1/2)`, `nu=(1,0)`, and `f=(M,0)` attains (1.4).  Therefore, for

```text
L=max(0,Delta_F-4d delta),                           (1.5)
```

the actual interior has `E||R-C||_F^2>=L`.  Squaring (1.2), applying
Cauchy to exactly `2r` square roots, and then averaging over exactly `2r`
lines gives, without hidden constants,

```text
sum_l sqrt(epsilon_l)>=sqrt(L/(2d)),
sum_l epsilon_l>=L/(4dr),
max_l epsilon_l>=L/(8dr^2).                         (1.6)
```

The two factors `2r` are sharp for a constant defect vector.

Finally, `Delta_F=0` if the image is abelian.  Conversely, if image
elements `X,Y` do not commute, set every interior cell to the identity
except `(1,2)=X` and `(2,1)=Y`.  Row-major order gives `XY` and
column-major order gives `YX`.  This is a positive-probability atom under
finite iid Haar measure for every `s>=2`, so `Delta_F>0`.  Thus the
nonabelian-image characterization in the primary is exact.

---

## 2. Why the real-type Schur identity is valid

Condition (0.1) is exactly what the displayed real coefficient identity
needs.  For fixed column indices `k,m`, twirl the matrix unit:

```text
T_km=E_g rho(g)e_k e_m^T rho(g)^T.                  (2.1)
```

The twirl commutes with `rho(G)`, so (0.1) makes it `c_km I`.  Its trace
is invariant and equals `delta_km`; hence `c_km=delta_km/d`.  Reading the
`(j,l)` entry gives

```text
E rho(g)_jk rho(g)_lm
 =d^(-1)delta_jl delta_km.                           (2.2)
```

Thus `End_G(R^d)=R I` is sufficient for every use of Schur orthogonality
in R-717.  For a finite real representation it is also equivalent to
absolute real irreducibility.  Faithfulness is irrelevant.

The standard `D8` block satisfies (0.1).  Commutation with the quarter
rotation first leaves the two-dimensional span of `I,J`; commutation with
a reflection then kills the `J` coefficient.  The independent checker
also verifies all sixteen entry-pair covariances exactly.

---

## 3. All-arity contraction and the two boundary components

Put `N=s^2`.  Expanding the two `(p,q)` entries introduces index paths
`u_0,...,u_N` and `v_0,...,v_N`.  Integrating cell `(a,i)` imposes

```text
u_(as+i)=v_(is+a),
u_(as+i+1)=v_(is+a+1),                               (3.1)
```

and costs `d^(-1)`.  Eliminating adjacent `u` indices yields

```text
v_k ~ v_(k+s-1),       1<=k<=N-s.                   (3.2)
```

Indeed `k=is+a+1`, with `0<=i<=s-2` and `0<=a<=s-1`, runs through the
entire interval `1,...,N-s`.  Relations at a row break have displacement
`s(s-1)` and are already consequences of (3.2).  Hence the internal
components are precisely the `s-1` residue classes modulo `s-1` in
`{1,...,N-1}`.

The boundaries require separate checking.  The component of `v_0`
contains only `u_0,v_0`, and the component of `v_N` contains only
`u_N,v_N`; neither meets an internal component or the other boundary.
This remains the correct count when `p=q`: both components are assigned
the same fixed numerical value, but neither is summed and no new free
factor appears.

There are therefore `s-1` free index sums, `N` Schur factors, and one
normalization factor `d` from `Q*Q`.  The exact mixed moment is

```text
d * d^(s-1) * d^(-s^2)=d^(-s(s-1)).                 (3.3)
```

The audit checker constructs the full `u/v` union-find graph independently
for every `2<=s<=64`, checks both singleton boundary components, checks
every internal residue class, and recovers exponent `-s(s-1)` without
inserting that exponent into the contraction.

Since each normalized coefficient has variance one, its squared gap is

```text
D_(d,s)=2-2d^(-s(s-1)).                              (3.4)
```

Summing all `d^2` entry gaps and using

```text
sum_(p,q)|Q_pq(R)-Q_pq(C)|^2=d||R-C||_F^2           (3.5)
```

then gives the frozen full formula `Delta_F=dD_(d,s)`.

---

## 4. D8 arithmetic and the legacy scalar projection

For `d=2,s=2`, exact enumeration gives for every `p,q`

```text
E Q_pq(ABCD)Q_pq(ACBD)=1/4,
E|Q_pq(ABCD)-Q_pq(ACBD)|^2=3/2.                     (4.1)
```

The four entry gaps sum, after undoing the `Q=sqrt(2)rho`
normalization, to

```text
Delta_F=3.                                           (4.2)
```

At `r=3,delta=0`, (1.6) becomes

```text
sum_l sqrt(epsilon_l)>=sqrt(3)/2,
sum_l epsilon_l>=1/8,
max_l epsilon_l>=1/48.                               (4.3)
```

Projecting (1.2) to one normalized entry instead is also logically valid,
but loses a factor `d^2` in the last two bounds.  It yields exactly the
earlier requested ledgers

```text
sum_l epsilon_l>=1/32,
max_l epsilon_l>=1/192.                              (4.4)
```

Thus the old constants were not arithmetic errors; they were weaker than
the full-block information already available.  The frozen primary now
uses (4.3).

---

## 5. Hostile tests outside the real-type formula

The exclusions around (0.2) are substantive, not cosmetic.

### Reducible real representation

For `C2`, take `rho=1 direct-sum sign`, so `d=2`.  The normalized first
diagonal coefficient has squared norm `2`, not `1`, while off-diagonal
coefficients vanish.  All matrices commute, so the true cyclic gap is
zero.  Neither the scalar normalization nor (0.2) survives reducibility.

### Complex type and a genuinely non-real coefficient

The planar quarter-rotation representation of `C4` is irreducible over
`R`, but its commutant contains the complex structure `J`.  Exactly,

```text
E rho_11 rho_22=1/2                                  (5.1)
```

instead of zero as (2.2) would demand.  Its image is abelian, hence its
true Frobenius gap is zero.  For the non-real one-dimensional character
`chi(k)=i^k`,

```text
E chi^2=0,             E|chi|^2=1.                  (5.2)
```

This exposes the missing conjugation in any naive complex reuse.  A
separate complex-unitary analogue may use conjugate Schur orthogonality
and absolute squares, but it is not the displayed real theorem.

### Quaternionic type

Let `Q8` act on `H=R^4` by left multiplication.  This representation is
irreducible over `R`: an invariant real subspace would be a left ideal in
the division algebra `H`.  Its commutant contains all right
multiplications and is therefore quaternionic, not scalar.  Exact
four-cell enumeration gives every normalized coefficient

```text
E Q_pq(R)Q_pq(C)=1/4,
E|Q_pq(R)-Q_pq(C)|^2=3/2,
Delta_F=6.                                           (5.3)
```

The real-type dimension formula with `d=4` would instead predict mixed
moment `1/16`, coefficient gap `15/8`, and Frobenius gap `15/2`.
Therefore real irreducibility, even with nonabelian image, does not rescue
(0.2).  The general Frobenius theorem remains valid and simply uses the
true value `Delta_F=6`.

---

## 6. Scalar blindness, properness, and provenance

For the signed-permutation `D8` block, left multiplication by `D_p` fixes
the selected row `p`, so

```text
Q_pq(D_pP)=Q_pq(P)                                   (6.1)
```

pointwise for both columns.  Yet conjugation invariance of trace gives
the normalized full-block score

```text
(1/2)Tr[(D_pP)^T P]=(1/2)Tr(D_p)=0.                 (6.2)
```

For the translated ordered graph

```text
g_0=d_p g_1...g_s,                                   (6.3)
```

deleting `g_0` leaves the free Haar remotes.  If remote role `k` is
deleted, the missing value has the unique noncommutative completion

```text
g_k=(d_p g_1...g_(k-1))^(-1)
     g_0 (g_(k+1)...g_s)^(-1).                       (6.4)
```

Thus every maximal proper-role marginal, and hence every proper-role
marginal, is Haar product.  The checker exhausts every deletion for
`2<=s<=4`, both selected rows, and the same increasing remote orientation.
This confirms that properness and one exact scalar do not imply a full
block.

The terminal proof itself passes the provenance firewall.  Both `R` and
`C` are deterministic readings of one common interior array.  Every row
and column score uses cells from that same array, the two telescoping
routes share `M_00`, and no line completion is independently resampled.
The increasing order on rows produces row-major `R`; the same increasing
order on columns produces column-major `C`.  The independent checker uses
unique cell objects to detect an accidental copied array and verifies all
`2r` target/remote families through `r=8`.

This provenance check does not manufacture the synchronized physical
square from abstract line laws.  It certifies only that, once such a square
and all full-block line scores are licensed, R-717 uses them correctly.

---

## 7. Final scope

The frozen theorem closes the noncommutative full-block terminal branch:

```text
one synchronized square
+ TV-near-iid interior
+ near-unit full-block score on all 2r lines
=> quantitative cyclic contradiction.              (7.1)
```

It does not prove scalar-to-block promotion, response-to-calibration,
origin compatibility, or construction of the common square from separate
line marginals.  Those are exactly the remaining bridges stated by the
primary.  Subject to this explicit conditional scope, R-717 is accepted.
