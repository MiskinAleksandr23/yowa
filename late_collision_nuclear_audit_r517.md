# R-517: independent adversarial audit of the R-516 late-collision nuclear proof

## 0. Verdict

This audit reconstructs R-516 from the physical pair cochannel and does
not use R-511's verdict or its alternative proof.

The result is **certified**.  In particular:

```text
||W_(F_(d,ell,c))||_(S_1)
 <=(2r-1)! sqrt(1-1/r) r^(-(ell-1)/2),               (0.1)

||W_(F_(d,ell,pi))||_(S_1)
 <=r |pi|! r^(-(ell-1)/2),                           (0.2)
```

are correctly normalized and correctly typed.  Equality selectors remain
contractive Schur multipliers when old or newly merged blocks cross the
target cut.  The unrestricted, common, and separating address coordinates
factor as an actual Kronecker product after independent row and column
coordinate permutations.  The final exact-kernel mask removes every loop
and every inter-role overlap before the physical coefficient formula is
used.

Combining the late estimate with R-506 gives

```text
|D_d|<=C_(r,h)sqrt(d+1)exp(-kappa_r d)->0,            (0.3)
```

for the complete disjoint-address term.  R-478 removes the complementary
repeated-address terms, while R-457 gives an `O(r^(-d/2))` one-cell error.
Thus the precise downstream conclusion is

```text
K_d=D_d+o(1)->0.                                     (0.4)
```

The only useful presentational addition to R-516 would be to display
(0.4) explicitly.  Its absence is not a proof gap.

---

## 1. Objects reconstructed independently

Fix

```text
r=s+1>=5,             O=[r] times {0,1},
W_d=[r]^d,             N_d=r^d,
E_d=binom(W_d,2).                                      (1.1)
```

For a nonzero bounded centered real `h`, put

```text
sigma^2=||h||_2^2,       xi=(h tensor h)/sigma^2.     (1.2)
```

In a target orientation `a`, the physical pair-sector compression is one
operator

```text
B_(d,a):ell_2(E_d)->ell_2(E_d)^(tensor(r-1)),
||B_(d,a)||<=1.                                         (1.3)
```

Its scalar entry at a labeled unordered edge tuple is the normalized
chronological coefficient `c_(d,a)(e_0;...;e_(r-1))`.  This follows by
compressing the already formed depth-`d` cochannel with the pair isometry
and the fixed vector `xi`; every map used in the compression is a
contraction.  The unnormalized physical coefficient is

```text
Gamma_d(e_0,...,e_(r-1))=sigma^(2r)c_(d,a)(e_0;...;e_(r-1)).  (1.4)
```

Overlaps between edges belonging to different roles are allowed in
(1.3).  Only a loop inside one role lies outside `E_d`.

---

## 2. Ordered lift and the exact factor `2^(r/2)`

Define

```text
V_d delta_{ {u,v} }
 =2^(-1/2)(delta_(u,v)+delta_(v,u)).                  (2.1)
```

For `u!=v`,

```text
V_d^*delta_(u,v)=2^(-1/2)delta_{ {u,v} }.             (2.2)
```

Consequently

```text
Btilde_(d,a)=V_d^(tensor(r-1))B_(d,a)V_d^*            (2.3)
```

is a contraction from the ordered target-pair space to the ordered remote
pair space.  It vanishes on diagonal target pairs, diagonal remote pairs,
and the antisymmetric subspaces.  If every physical role pair is a
nonloop, then (2.2) contributes once in the target and once in every one
of the `r-1` remote roles, so

```text
<Btilde_(d,a)delta_(phi(a,0),phi(a,1)),
 tensor_(i!=a)delta_(phi(i,0),phi(i,1))>
 =2^(-r/2)c_(d,a)(e(phi)).                            (2.4)
```

For a family `F` of oriented occurrence maps, let

```text
W_F=N_d^(-r)sum_(phi in F)
 |tensor_(i!=a)(phi(i,0),phi(i,1))>
 <(phi(a,0),phi(a,1))|.                               (2.5)
```

The rectangular trace pairing of (2.3) with (2.5) is exactly

```text
N_d^(-r)sum_(phi in F)2^(-r/2)c_(d,a)(e(phi)).        (2.6)
```

Thus

```text
|N_d^(-r)sum_(phi in F)Gamma_d(e(phi))|
 <=2^(r/2)sigma^(2r)||W_F||_(S_1).                   (2.7)
```

There is no missing factor `2^r`.  In the original quadratic expansion,
one unordered edge tuple has `2^r` oriented lifts and coefficient
`(2/N_d)^r`; equivalently its complete oriented coefficient is
`N_d^(-r)`.  Equation (2.4), rather than unordered-to-ordered counting,
is the separate source of the `2^(r/2)` in (2.7).

---

## 3. Exact one-digit masks

Fix a target cut

```text
P_a={(a,0),(a,1)},       O=P_a disjoint-union P_a^c. (3.1)
```

One digit gives `r^2` row assignments and `r^(2r-2)` column assignments.
Every digit matrix carries normalization `r^(-r)` because
`N_d^(-r)=(r^(-r))^d`.

### 3.1 Unrestricted digit

The unrestricted matrix is the rank-one matrix

```text
J_r=r^(-r) 1_(r^2) 1_(r^(2r-2))^T.                  (3.2)
```

Therefore

```text
||J_r||_(S_1)
 =r^(-r)r r^(r-1)=1.                                 (3.3)
```

This proves that all outer address histories can be summed at unit nuclear
cost.  No density or support-entropy restriction is hidden here.

### 3.2 One collision pair remote from the target

Let `c={x,y}` be disjoint from `P_a`.  The condition
`theta(x)=theta(y)` is column-only, so its normalized matrix is rank one.
There are `r^(2r-3)` allowed columns, and hence

```text
||E_(r,c)||_(S_1)
 =r^(-r)r sqrt(r^(2r-3))=r^(-1/2).                  (3.4)
```

The complementary condition `theta(x)!=theta(y)` is also column-only.
It has `r^(2r-2)-r^(2r-3)` allowed columns, giving

```text
||S_(r,c)||_(S_1)=sqrt(1-1/r).                       (3.5)
```

The choice of target is essential.  If `c` crosses the cut, its equality
matrix has trace norm exactly `1`, not `r^(-1/2)`.  This is the simplest
finite near-counterexample to an incorrectly target-free version of
R-516.  R-516 always chooses a role disjoint from `c`, which is possible
for `r>=3`.

### 3.3 Arbitrary equality partition

Let `pi` have

```text
v=|pi|,       q=2r-v,
c_a(pi)=#{pi-blocks crossing P_a|P_a^c}.             (3.6)
```

After separately permuting the occurrence coordinates on the row and
column sides, the equality matrix factors block by block.

- A block lying on only one side contributes an all-ones vector with
  norm `sqrt(r)`.
- A crossing block contributes an `r by r` identity relation with `r`
  singular values equal to one, hence trace norm `r`.

There are `v-c_a(pi)` one-sided blocks and `c_a(pi)` crossing blocks.
Therefore the exact normalized trace norm is

```text
||E_(r,pi)||_(S_1)
 =r^(-r)r^((v-c_a(pi))/2)r^(c_a(pi))
 =r^((v+c_a(pi))/2-r)
 =r^(-(q-c_a(pi))/2).                                (3.7)
```

This also covers a crossing block containing both target occurrences: its
row support is the diagonal `theta(a,0)=theta(a,1)`, but after that row
projection its crossing factor is still the `r by r` equality matrix.

### 3.4 The separator for an arbitrary partition

The next digit must be injective inside each `pi`-block.  Its normalized
matrix has entries in `{0,r^(-r)}`.  Thus

```text
||S_(r,pi)||_(S_2)^2<=r^(2r)r^(-2r)=1.               (3.8)
```

It has only `r^2` rows, so its rank is at most `r^2`.  Hence

```text
||S_(r,pi)||_(S_1)
 <=sqrt(rank) ||S_(r,pi)||_(S_2)<=r.                 (3.9)
```

If a block has size greater than `r`, the matrix is zero.  No exceptional
case is omitted.

---

## 4. Crossing-block Schur multipliers

This is the most delicate point of the proof.

Let `sigma` be any partition of the occurrences and let `L` be any finite
label set, in the application `L=[r]^k`.  Consider the rectangular mask

```text
M_sigma(u,v)=1_(every sigma-block has one common label)             (4.1)
```

in the target-versus-remote flattening.  List the crossing blocks as
`B_1,...,B_c`.  For `lambda=(lambda_1,...,lambda_c) in L^c`, let

- `P_lambda` be the diagonal row projection imposing all row-only
  equalities and label `lambda_j` on the row part of `B_j`;
- `Q_lambda` be the diagonal column projection imposing all column-only
  equalities and label `lambda_j` on the column part of `B_j`.

Different `lambda` give mutually orthogonal `P_lambda`, and also mutually
orthogonal `Q_lambda`.  Entrywise multiplication by (4.1) is therefore

```text
mathsf M_sigma(X)=sum_(lambda in L^c)P_lambda X Q_lambda.            (4.2)
```

This is a rectangular block-diagonal compression, so

```text
||mathsf M_sigma(X)||<=||X||.                         (4.3)
```

The multiplier is real and self-adjoint under trace duality; consequently
it is also contractive on trace class.  This proof includes:

1. multiple old crossing blocks;
2. a crossing block containing both target occurrences;
3. a new quotient merge of crossing and one-sided blocks;
4. a new quotient merge of two old crossing blocks.

No target realignment is needed in any case.

---

## 5. Exact-kernel Moebius filter

On the support `pi<=ker psi`, identify every `pi`-block.  This gives a map

```text
psibar:[v]->[r]^k,       v=|pi|.                     (5.1)
```

The requirement `ker psi=pi` is exactly the injectivity of `psibar`.
Pointwise on all maps `psibar`, partition-lattice inversion gives

```text
1_(ker psibar=hat 0)
 =sum_(rho in Part([v]))
     mu(hat 0,rho)1_(rho<=ker psibar),               (5.2)

|mu(hat 0,rho)|=product_(B in rho)(|B|-1)!.          (5.3)
```

Pulling a fixed `rho` back to the original occurrences produces one
partition `sigma>=pi`.  Section 4 proves that its equality selector has
operator and trace-class Schur norm at most one, including when its blocks
cross the physical cut.  Hence the exact-kernel filter has Schur norm at
most

```text
sum_rho |mu(hat 0,rho)|=v!.                          (5.4)
```

The last identity counts permutations according to their cycle
partitions.  Crucially, the label set in (5.1) is the complete suffix
alphabet `[r]^k`; (4.2) is contractive for every finite label set.  Thus
the cost in (5.4) is independent of suffix length `k`.

---

## 6. Tensor factorization and exact chamber identification

Write a complete occurrence word as

```text
phi(z)=(omega(z),alpha(z),psi(z)),                   (6.1)
```

where `omega` has length `d-ell`, `alpha` is one digit, and `psi` has
length `ell-1`.

Before exactness is imposed, the address condition is coordinatewise:

```text
omega arbitrary,
pi<=ker psi,
alpha|_B injective for every B in pi.                (6.2)
```

After separately regrouping row tensor factors by depth and column tensor
factors by depth, its normalized matrix is exactly

```text
J_r^(tensor(d-ell)) tensor S_(r,pi)
 tensor E_(r,pi)^(tensor(ell-1)).                    (6.3)
```

The regroupings are permutation unitaries on the row and column Hilbert
spaces.  They do not reorder the row limits inside the coefficient matrix.
Trace norm is invariant under these unitaries, and singular values of a
Kronecker product multiply.

Apply the exact-kernel multiplier of Section 5 to the `psi` coordinates.
The result is precisely the family

```text
ker psi=pi,
alpha|_B injective for every B in pi.                (6.4)
```

If two occurrences lie in distinct `pi`-blocks, `psi` already separates
them.  If they lie in the same block, `alpha` separates them.  Therefore
the innermost `ell`-suffix in (6.4) is globally injective.  Conversely,
every complete injective history with first-separation length `ell` has a
unique nontrivial kernel `pi` at length `ell-1` and satisfies (6.4).  Thus
there is neither enlargement nor omission in the final chamber.

For the unique-collision partition, (3.3)--(3.5), (5.4), and (6.3) give
(0.1).  For general `pi`, (3.3), (3.7), (3.9), and (5.4) give

```text
||W_(F_(d,ell,pi))||_(S_1)
 <=r v! r^(-(q-c_a(pi))(ell-1)/2).              (6.5)
```

Once `q-c_a(pi)>=1`, this implies (0.2).

---

## 7. Choice of one physical target

Let `t` be the number of nonsingleton `pi`-blocks.  A nonsingleton block
`B` can cross the cut at only a role which it meets, so it contributes to
`sum_a c_a(pi)` at most `|B|` times.  Hence

```text
sum_a c_a(pi)
 <=sum_(B:|B|>=2)|B|
 =q+t<=2q.                                           (7.1)
```

Some role therefore satisfies

```text
c_a(pi)<=floor(2q/r).                                (7.2)
```

For `r>=5` and `q>=1`, `2q/r<q`; integrality yields

```text
c_a(pi)<=q-1.                                        (7.3)
```

Equations (3.7) and (7.3) give the required per-common-digit factor
`r^(-1/2)`.  The role `a` depends only on the finite partition `pi`, not on
the depth, digit map, or row parameter.  The scalar chronological
coefficient can be rerooted at any physical role, so using this one target
throughout the whole suffix is legal.

If `q=2`, the nonsingleton part is one triple or two pairs and uses at most
four occurrences.  Since `r>=5`, some role is disjoint from all those
occurrences.  For that role `c_a(pi)=0`, the common digit has norm `r^-1`,
and the separator condition is column-only.  Its trace norm is at most one.
This proves the sharper deficit-two estimate without an omitted target
case.

---

## 8. Loops and overlap domains

The domain issue is harmless but must be stated in the correct order.

1. `B_(d,a)` is defined on unordered nonloop edges.  Different role edges
   may overlap.
2. `Btilde_(d,a)` is its ordered lift, extended by zero on diagonal and
   antisymmetric pair coordinates.
3. The enlarged tensor in (6.3), before the exact-kernel filter, can contain
   loops and inter-role overlaps.  It is used only to estimate a trace
   norm; no physical coefficient is assigned to those artificial entries.
4. After the exact-kernel filter and separator are both imposed, the
   innermost `ell`-suffix is injective on all `2r` occurrences.  Hence every
   role pair is a nonloop and different roles have no common endpoint.
5. Only this final matrix is paired with the physical cochannel in (2.7).

Equivalently, the zero extension in step 2 would kill diagonal entries
even if one paired earlier, but R-516 does not need that shortcut.

---

## 9. Chronology

At a finite unfolded stage, a common digit really does give

```text
(U^(A_x+p_u(m))h)(U^(A_y+p_u(m))h)
 =U^(p_u(m))[(U^(A_x)h)(U^(A_y)h)].                  (9.1)
```

It does not turn the later distinct-color sum into two independently
escaping row limits.  R-516 correctly refuses that substitution.

The nuclear proof instead proceeds after the literal depth-`d`
chronological joining and its cochannel `B_(d,a)` have been formed.  The
finite address mask is then paired once against that single completed
operator.  Tensorizing the mask in (6.3) is a coordinate identity in
`[r]^d`; it makes no factorization assertion about `B_(d,a)`.  Therefore:

- no two WOT limits are exchanged;
- no product of WOT limits is taken;
- no separately budgeted contraction is chosen for each outer history;
- the common suffix is the physical same-index suffix, not an independent
  conditional square.

---

## 10. Early/late summation

Let

```text
b_r=r+L_r,
delta_r=log(r^(2r-2)/b_r)>0.                         (10.1)
```

R-506's completed-matrix support estimate at equality-block count `v` is

```text
|D_(d,ell,v)|
 <=C_(r,h,v)sqrt(d+1)
 r^((1-r)d)r^(v ell/2)b_r^((d-ell)/2).               (10.2)
```

For fixed `d,ell`, the worst exponent is `v=2r-1`.  Substitution in
(10.2) gives

```text
C sqrt(d+1)
 exp{-[delta_r d-(delta_r+log r)ell]/2}.              (10.3)
```

There are only finitely many `v` and partitions.  Summing (10.3) over
`ell<=theta d` is a geometric sum dominated by its final term, not a
factor-`d` triangle estimate.  Thus the early part is bounded by

```text
C sqrt(d+1)
 exp{-d[delta_r-(delta_r+log r)theta]/2}.             (10.4)
```

For `ell>theta d`, (0.2), the fixed Bell number of partitions of `O`, and
another geometric sum give

```text
C' r^(-theta d/2).                                   (10.5)
```

The two exponents agree when

```text
theta=delta_r/(delta_r+2log r),
kappa_r=theta log r/2
       =delta_r log r/[2(delta_r+2log r)]>0.          (10.6)
```

This `theta` is strictly below R-506's permitted early threshold
`delta_r/(delta_r+log r)`.  Equations (10.4)--(10.6) prove (0.3).

For `r=5`, `b_5=104005` gives

```text
delta_5=1.32330904558...,
theta_5=0.291337557436...,
kappa_5=0.234444855127...,
exp(-kappa_5)=0.791009852826....                      (10.7)
```

The numerical values in R-516 are correct.

---

## 11. Exact implication for `K_d`

R-457 decomposes

```text
q_d=q_d^(1)+q_d^(2),
q_d^(2)=(2/N_d)sum_(e in E_d)K_e(h tensor h),         (11.1)
```

and proves

```text
K_d=Lambda_d(q_d^(2),...,q_d^(2))+O_(r,h)(N_d^(-1/2)).  (11.2)
```

Expanding the first term in (11.2), then orienting each labeled role edge,
gives exactly

```text
Lambda_d(q_d^(2),...,q_d^(2))
 =N_d^(-r)sum_(phi: every role pair is a nonloop)Gamma_d(e(phi)).
                                                               (11.3)
```

Partition (11.3) by the number of distinct complete source addresses.
R-478 proves that the sum of every sector with fewer than `2r` distinct
addresses tends to zero.  The remaining sector has `2r` distinct
addresses and is precisely `D_d` in (0.3).  Since
`N_d^(-1/2)=r^(-d/2)`, (11.2)--(11.3) yield

```text
K_d=D_d+o(1)->0.                                     (11.4)
```

This closes the quadratic pair-flat coefficient at the stated marked-row
arity.  It does not, by itself, assert low-arity order descent, all-orders
Gaussianity in one hierarchy, or an identification with an independently
resampled conditional square.

---

## 12. Finite-matrix counterexample search

The analytic checks above were supplemented by direct finite matrices.
The searches were designed to falsify, rather than illustrate, the mask
claims.

1. For every partition and every target cut at `r=2,3`, all `639`
   one-digit equality matrices were built explicitly and diagonalized.
   Their trace norms agreed with (3.7); the largest absolute error was
   `1.34e-15`.
2. The corresponding separator matrices all satisfied (3.9).  The largest
   observed ratio `||S_(r,pi)||_1/r` was `0.592593`.
3. On equality selectors containing arbitrary one-sided and crossing
   blocks, `8100` complex Gaussian operator tests were run.  The largest
   observed ratio

   ```text
   ||M_sigma X||/||X||
   ```

   was exactly `1`; none exceeded the contractive bound.
4. For exact suffix-kernel filters at `r=2`, `4800` random complex
   trace-class tests were run.  The largest ratio to the asserted
   factorial bound was below `0.474`.
5. Sixteen complete common-suffix-plus-separator matrices were constructed
   at suffix lengths one and two, including target-only, remote-only, and
   crossing base blocks.  The largest ratio to (6.5) was `0.1875`.
6. For a remote collision pair, the computed equality/separator norms at
   `r=2,3,4` were respectively

   ```text
   r^(-1/2),       sqrt(1-1/r).
   ```

   Moving the pair across the target cut changed the equality norm to
   exactly `1` at every tested `r`.  This deliberately constructed failure
   confirms that the disjoint-target choice is necessary and that R-516
   makes it at the right point.
7. All `115974` nontrivial partitions of the ten-occurrence set at `r=5`
   were enumerated.  Every partition satisfied

   ```text
   min_a c_a(pi)<=floor(2q/5)<=q-1.
   ```

   The minimum observed `q-min_a c_a(pi)` was one, so the exponent in
   (3.7) is sharp.  All `750` deficit-two partitions had a role disjoint
   from their nonsingleton support.

The computations are not substitutes for Sections 2--11, but they found
no finite counterexample and did find the precise bad-target example that
the proof must avoid.

---

## 13. Final checklist

1. **Ordered/unordered lift:** certified, including the factors `2^r`,
   `2^(-r/2)`, and `2^(r/2)`.
2. **Trace pairing:** certified as one rectangular trace duality pairing.
3. **Exact-kernel Moebius mask:** certified with cost `v!` independent of
   depth and suffix length.
4. **Crossing quotient blocks:** certified by the orthogonal-rectangle
   formula (4.2).
5. **Loop and overlap domains:** certified in the order listed in Section
   8; no undefined loop coefficient is used.
6. **Tensor factorization:** certified after row-side and column-side
   permutation unitaries.
7. **Arbitrary target choice:** certified; the target depends only on
   `pi` and remains fixed through the suffix.
8. **Early/late sums:** certified, including the geometric length sums and
   optimized exponent.
9. **Chronology:** certified; the completed physical cochannel is paired
   once and no WOT product is formed.
10. **Endpoint statement:** `D_d->0` and, using the already established
    incidence and one-cell decompositions, precisely `K_d->0`.

Status: completed.  R-516 is independently certified in its stated
`r>=5` marked-PI quadratic scope.
