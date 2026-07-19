# R-532: independent audit of the excess-two endpoint R-526

## Quartic Hoeffding reduction, four-cell Gram support, exact profile
## entropy, collision powers, pair-target nuclear decay, and cumulant closure

## 0. Scope and verdict

This report audits R-526 without using R-528.  The audited assertion is the
following fixed-range statement.

> Let `r>=8` and let `(eta_d)` be a marked proper-product physical
> complete-grid hierarchy of arity `r`.  Assume the already established
> polarized Gaussian moment theorem through total degree `2r+1`.  Then the
> marked complete-role interactions with load profiles
>
> ```text
> A=(4,2,...,2),             B=(3,3,2,...,2)
> ```
>
> tend to zero, and the moment theorem advances through total degree
> `2r+2`.  The same endpoint proof treats the type-B interaction at `r=7`,
> without asserting the complete degree-16 moment theorem there.

The assertion is correct.  Every exponent, support count, target choice,
and moment-range dependency in R-526 survives the audit.  Three local
clarifications have been inserted into R-526:

1. the undefined prefix-length symbol in Section 4 is now explicitly `D`;
2. the depth-dependent payload in the quartic one-cell projection is
   displayed and shown to lie in a fixed finite-dimensional bounded span;
3. the triangular Wick-to-raw-product passage used in the cumulant closure
   is written explicitly.

None changes a hypothesis, exponent, or conclusion.

The finite checks used below are reproducible in
`audit_r526_checks.py`.  They include an exhaustive test of all 203
partitions of six occurrences for the equality-mask trace norm, exact
integer profile enumeration, and a sharp eight-sign parity model for the
four-cell Gram bound.

---

## 1. Quartic Wick-to-distinct-cell reduction

Put `N=r^d`, let `X_u=J_uh`, and normalize

```text
E h=0,                  E h^2=sigma^2.
```

Every calculation in this section involves at most six distinct persistent
cells.  Since `r>=8` in type A, the law on those cells is the product law.
The same observation uses only six-cell productness for the type-B argument
at `r=7`.

### 1.1 Exact one-cell projection of the quartic polynomial

Fix a cell `u`, write `X=X_u`, and put

```text
Y=sum_(v!=u)X_v.
```

Subcritical productness gives

```text
E Y=0,
E Y^2=(N-1)sigma^2,
E Y^3=(N-1)mu_3,
```

where `mu_j=E h^j`.  Conditional expansion of

```text
H_4=S^4-6sigma^2S^2+3sigma^4,
S=N^(-1/2)(X+Y),
```

followed by subtraction of its scalar mean gives the exact one-cell
Hoeffding projection

```text
N^-2[(X^4-mu_4)-6sigma^2(X^2-sigma^2)
      +4(N-1)mu_3X].                                (1.1)
```

This verifies R-526 (1.3a), including the term which is easiest to miss
when `mu_3!=0`.  Summing (1.1) over `u` has `L2` norm `O(N^-1/2)`.

The rate cannot be improved under the stated hypotheses.  Take independent
cell variables with

```text
P(X=2)=1/3,             P(X=-1)=2/3.
```

Then `sigma^2=2` and `mu_3=2`; the last term in (1.1), summed over the
cells, has norm asymptotic to a nonzero constant times `N^-1/2`.
Thus a finite iid countermodel defeats any attempted `o(N^-1/2)`
strengthening but not the claimed estimate.

### 1.2 Higher cell projections

The four-distinct-cell component is

```text
H_4^[4]=24N^-2 sum_(F in binom(W_d,4)) product_(u in F)X_u.       (1.2)
```

After the Gaussian contractions are removed, the three-cell component is
a fixed linear combination of kernels

```text
N^-2 sum_(i,j,k distinct)
        J_i(h^2-sigma^2)J_jhJ_kh.                  (1.3)
```

Every kernel is degenerate in each used cell.  In the square of (1.3), a
cell occurring on only one side kills the inner product.  Hence only
`O(N^3)` support matches remain, and the squared norm is `O(N^-1)`.

The two-cell projection is a fixed linear combination, with normalization
`N^-2`, of pair-degenerate kernels such as

```text
(h_i^2-sigma^2)(h_j^2-sigma^2),
(h_i^3-mu_3)h_j,
h_i(h_j^3-mu_3),
h_ih_j,
```

with the coefficients arranged by the `-6sigma^2S^2` subtraction.  There
are only `O(N^2)` coincident support pairs in its squared norm, so it is
smaller than the three-cell term.  Equation (1.1) handles the one-cell
part.  Therefore

```text
||H_4-H_4^[4]||_2=O(N^-1/2).                       (1.4)
```

The standard quadratic identity gives an `O(N^-1/2)` one-cell remainder.
For the cubic Wick polynomial, the two-cell component has normalization
`N^-3/2` and `O(N^2)` matching supports, while its one-cell component has
normalization `N^-3/2`; hence

```text
||H_3-H_3^[3]||_2=O(N^-1/2).                       (1.5)
```

These calculations use no moment of the desired degree.

### 1.3 Remainder insertion into the complete-role form

Rerooting at the role carrying a remainder gives, by contraction of the
physical cochannel and productness of its remote marginal,

```text
|Delta(R,Z_1,...,Z_(r-1))|
 <=||R||_2 product_i||Z_i||_2.                     (1.6)
```

Every remote `L2` norm requires a moment of degree at most eight, and is
therefore uniformly bounded by the assumed range through `2r+1`.
Equations (1.4)--(1.6) leave precisely the distinct-cell type-A and type-B
forms.  The reduction is noncircular.

Polarization creates no new exponent.  One may either polarize the final
diagonal multilinear identity, or use the universal tensor-valued
syntheses in Section 2 below.  In both descriptions only fixed factorial
constants are introduced.

---

## 2. Pair-target syntheses and the four-cell Gram operator

### 2.1 Pair and triple roles

Two distinct pair monomials have union of at most four cells and possess a
symmetric-difference cell carrying one centered factor.  Their Gram entry
is zero.  Thus the pair synthesis is an isometry.

Two distinct triple monomials have union of at most six cells.  This is
strictly below `r` for `r>=7`, so the triple synthesis is also an
isometry.  This verifies all triple syntheses used both in the main range
and in the isolated `r=7` type-B claim.

### 2.2 Exact K4 support at `r=8`

Let `F` and `G` be distinct four-subsets of the cell set.  If
`|F union G|<8`, a cell of `F triangle G` occurs once, and the Gram entry
vanishes by subcritical productness.  If `|F union G|=8`, then `F` and
`G` are disjoint.  The certified eight-cell axis theorem says that their
Gram entry is zero unless the union is a single coordinate-axis line.

A four-subset lies on at most one coordinate-axis line.  On an eight-point
line it has exactly one disjoint four-subset, its complement.  Therefore
the scalar Gram operator is a direct sum of singleton blocks and blocks

```text
[ 1       rho ]
[ rhobar  1   ],                  |rho|<=1.          (2.1)
```

Its norm is at most two, and hence

```text
||K_(4,d)||<=sqrt(2).                                (2.2)
```

For the polarized statement, choose a canonical ordering of every
four-set and let its fiber be `H_0^(tensor 4)`.  The diagonal map on that
fiber is an isometry.  For a complementary pair `(F,F^c)`, the off-diagonal
operator `K_F^*K_(F^c)` is a contraction, so (2.1) becomes

```text
[ I   R  ]
[ R*  I  ],                       ||R||<=1.          (2.3)
```

Again its norm is at most two.  Symmetrization over the four occurrence
orientations costs only `sqrt(4!)`.

### 2.3 Sharp finite countermodel

Let `epsilon_1,...,epsilon_7` be independent uniform signs and put

```text
epsilon_8=product_(j=1)^7 epsilon_j.                (2.4)
```

The eight signs are seven-wise independent and their total product is one.
For every four-set `F`, the monomials belonging to `F` and `F^c` are
identical.  The Gram spectrum on all 70 four-sets consists of 35 zeros and
35 eigenvalues equal to two.  Thus `sqrt(2)` in (2.2) is attained by a
finite probability model satisfying every subcritical product hypothesis.
It is not legitimate to replace that constant by one.

For `r>=9`, the union of two four-sets has at most eight cells, strictly
below `r`.  Every distinct Gram entry is therefore zero and `K_4` is an
isometry.  A parity model on `r` signs confirms that an `r`-fold
correlation does not create an off-diagonal entry on a union of at most
eight cells.

### 2.4 Pair-target Hilbert--Schmidt budget

In type A, target any of the `r-1` pair roles.  The remote synthesis is one
`K_4` and `r-2` pair isometries, so its norm is at most `sqrt(2)` at
`r=8` and one at `r>=9`.  In type B, target any of the `r-2` pair roles;
the two remote triple syntheses and the remaining pair syntheses are
isometries.

The target domain has dimension

```text
|binom(W_d,2)|=Theta(N^2).
```

Consequently the completed cochannel `B_d` satisfies

```text
||B_d||=O_r(1),               ||B_d||_(S_2)^2=O_r(N^2).          (2.5)
```

The ordered lifts cost the fixed factors displayed in R-526 (2.4).
Thus the squared-support normalization threshold is exactly

```text
N^(n-2),                    n=2r+2,                 (2.6)
```

or `r^(2r)` per depth digit.  An abstract finite model with `B` equal to
an isometry on an `N^2`-dimensional domain saturates the Hilbert--Schmidt
power in (2.5); no smaller domain exponent follows from the stated
operator hypotheses alone.

---

## 3. Repeated complete-source addresses

### 3.1 Canonical injection bound through degree `2r+1`

Let `k<=2r+1`.  Inclusion--exclusion for injective cell maps is a finite
sum over equality partitions.  If such a partition has `p` blocks and
`s` singleton blocks, then its block sizes imply

```text
k>=s+2(p-s)=2p-s.                                  (3.1)
```

After block payloads are split into their means and centered parts, the
largest residual power of `N` occurs when every nonsingleton block is
replaced by its mean.  It is

```text
p-(k+s)/2<=0.                                      (3.2)
```

All remaining centered complete-grid moments have degree at most
`p<=k<=2r+1`, hence are bounded by the assumed moment theorem.
Multilinear Banach--Steinhaus on `(L^infinity_0)^j` makes the bound uniform
over the bounded line payloads which move with the licensed outer-row
parameter.  This proves exactly the canonical injection estimate used in
R-526; it does not use degree `2r+2`.

Both extremal cases in (3.2) occur in finite models: the all-singleton
partition gives ordinary normalized Gaussian-scale moments, and an
all-pair partition can leave all block means nonzero.  Thus the exponent
zero cannot be replaced uniformly by a negative exponent.

### 3.2 Incidence ledger

Let `v<n=2r+2` be the number of complete source vertices, and let `t` be
the number meeting all `r` physical roles.  Within-role distinctness means
that a full vertex consumes exactly one occurrence from each role.

After centering each vertex payload, a scalar mean can survive the outer
proper-product row limit only at a full vertex.  Replacing `q<=t` full
vertices by their means and applying the canonical injection bound to the
others gives the unnormalized estimate

```text
O(N^((v+q)/2)).                                    (3.3)
```

The cases are exhaustive.

* If `t=0`, then `v<=n-1`, and the normalized exponent is at most
  `-1/2`.
* If `t=1`, the remaining `r+2` incidences create at most `r+2` further
  vertices, so `v<=r+3`.  With `q=1`, the exponent is at most

  ```text
  (v+1-n)/2<=(2-r)/2<0.                             (3.4)
  ```

* If `t=2`, only two incidences remain, so `v<=4`.  With `q=2`, the
  exponent is at most

  ```text
  (v+2-n)/2<=2-r<0.                                 (3.5)
  ```

Three full vertices would require `3r>2r+2` incidences.  Hence every
non-disjoint complete-address pattern decays.  A finite abstract moment
functional saturating the canonical bound in (3.3) still leaves the
strict powers (3.4)--(3.5), so there is no hidden equality case.

---

## 4. The eleven active digit profiles

Let a positive digit-fiber profile be written as an unordered integer
partition of `n=2r+2`.

### 4.1 Exhaustiveness

For a surjective digit with no singleton, subtract two from each of its
`r` positive fibers.  The remaining total is two.  This gives precisely

```text
A=(4,2^(r-1)),              B=(3,3,2^(r-2)).        (4.1)
```

For a surjective digit with a heavy fiber, let its size be `r+j`.
The remaining `r-1` positive fibers have excess `3-j` above one.
For `j=0,1,2,3` this gives exactly the seven profiles

```text
(r+3,1^(r-1)),
(r+2,2,1^(r-2)),
(r+1,3,1^(r-2)),
(r+1,2,2,1^(r-3)),
(r,4,1^(r-2)),
(r,3,2,1^(r-3)),
(r,2,2,2,1^(r-4)).                                 (4.2)
```

Two heavy fibers are impossible.  For a proper-image recurrent digit,
the small-fiber lemma requires every positive fiber to have size at least
`r`.  Apart from a constant digit, there can only be two positive fibers,
giving

```text
(r+2,r),                    (r+1,r+1).              (4.3)
```

Equations (4.1)--(4.3) are the claimed eleven profiles.  Direct integer
partition enumeration for every `7<=r<=19` returns no additional profile.

### 4.2 Exact map count

For profile `lambda` with `ell` positive parts and part multiplicities
`m_j`, the number of maps from the `n` labeled occurrences to the `r`
letters is

```text
C_r(lambda)
 =(r)_ell/(product_j m_j!) (2r+2)!/(product_i lambda_i!).         (4.4)
```

The first factor chooses and labels the positive fibers, modulo
permutations of equal part sizes; the second assigns the occurrences.
Independent exact arithmetic reproduces every number in R-526 (4.3):

```text
C_7(A)                         95351256000
C_7(B)                        381405024000
sum seven heavy profiles      171067216320
sum two proper profiles              750750
constant letters                         7
L_7                            647824247077
7^14                           678223072849.         (4.5)
```

### 4.3 Monotonicity of the normalized terms

For each profile family, divide the normalized consecutive ratio by

```text
z_r=(r/(r+1))^(2r).
```

Exact factorial cancellation gives the eleven rational prefactors printed
in R-526 (4.6)--(4.8).  Their maximum for `r>=7` is

```text
p_r=(r+2)(2r+3)/((r-1)(r+1)).                      (4.6)
```

Indeed division of each of the other ten prefactors by `p_r` gives a
positive rational function below one.  For the type-A term this quotient
is `(r-1)/r`; among the potentially least immediate heavy comparisons one
has, for example,

```text
2(r-1)/((r-3)(r+1))<1                 (r>=7).       (4.7)
```

Moreover

```text
p_r'=[-7r^2-16r-7]/(r^2-1)^2<0,                    (4.8)
```

so `p_r<=p_7=51/16`, while

```text
z_r<exp(-2r/(r+1))<=exp(-7/4)<16/51.               (4.9)
```

Thus every one of the eleven normalized summands decreases strictly.
The normalized constant-letter summand has consecutive ratio

```text
(r+1)^(-2)(r/(r+1))^(2r-1)<1.                      (4.10)
```

The base case (4.5) proves

```text
L_r<r^(2r)                    for every r>=7.       (4.11)
```

The audit script verifies every normalized consecutive inequality exactly
through `r=99`; the symbolic argument above proves all `r`.

### 4.4 Abstract support stress

The counting proof deliberately forgets every splitting and axis-line
restriction.  An abstract one-state automaton having a loop for each of
the `L_r` recurrent letters realizes `L_r^D` words of length `D`.  A
single terminal-light letter can add only a factor `O(D)`.  This model
shows that no better exponential base follows merely from the asserted
alphabet membership.  It also confirms that the harmless polynomial
factor cannot affect the strict entropy gap.

---

## 5. Early Hilbert--Schmidt and late nuclear bounds

### 5.1 Early exponent

Suppose the innermost `ell-1` digits have equality partition `pi` with

```text
v=|pi|=n-q<n.
```

Up to an `r,n`-dependent factor, their assignments number at most
`r^(v ell)`, and the outer continuation contributes
`(d+1)L_r^(d-ell)`.  Cauchy--Schwarz against (2.5), together with the
normalization `N^(-n/2)`, gives the squared exponent

```text
(d-ell)log L_r+v ell log r-(n-2)d log r.            (5.1)
```

The `n-2` is forced by the `N^2` target-domain dimension.  Substituting

```text
L_r=r^(n-2)exp(-delta_r)
```

and taking the worst `v=n-1` yields

```text
-delta_r d+(delta_r+log r)ell.                     (5.2)
```

After the square root this is exactly R-526 (5.2).  An abstract
`N^2`-dimensional isometric cochannel and a support mask aligned with its
matrix entries attain the same normalization power, so the threshold is
not an artifact of an avoidable Cauchy--Schwarz loss.

### 5.2 Pair-target crossing inequality

For a pair role `a`, let `c_a(pi)` count blocks meeting the two-point target
set and also the remote side.  If `t` is the number of nonsingleton
blocks, each such block contributes to at most as many pair cuts as the
number of occurrences which it contains.  Hence, summing only over the
pair roles,

```text
sum_a c_a(pi)
 <=sum_(B:|B|>=2)|B|=q+t<=2q.                      (5.3)
```

Type A has `r-1` pair roles and type B has `r-2`.  In the main range there
are at least six candidates, and therefore one satisfies

```text
c_a(pi)<=floor(2q/(r-2))<=q-1.                     (5.4)
```

For type B at `r=7` there are five candidates and the same strict
inequality holds.  The estimate is valid also for `q=1`, where integrality
forces `c_a=0`.  A partition consisting of one pair meeting two distinct
pair roles makes the sum in (5.3) equal to `2q`, so the numerator two
cannot be decreased in general.

### 5.3 Exact one-digit trace norm

Flatten the digit tensor across the chosen pair target.  A partition block
lying wholly on one side contributes an all-ones vector of norm `sqrt(r)`.
A crossing block contributes the `r by r` equality matrix, whose trace
norm is `r`.  Thus the normalized mask constant on all `pi`-blocks has

```text
S1=r^(-n/2)r^((v-c_a)/2)r^(c_a)
  =r^(-(q-c_a)/2)<=r^-1/2.                         (5.5)
```

This formula was checked by direct singular-value decomposition for all
203 partitions of six occurrences over a three-letter alphabet, including
partitions which join the two target occurrences to each other or to the
same remote block.  No exceptional target-only or multiple-crossing block
was found; the tensor factorization proves the formula for arbitrary
`n,r`.

The unrestricted outer digit has trace norm one.  The separating digit
has Hilbert--Schmidt norm at most one and row rank at most `r^2`, hence
trace norm at most `r`.  On the quotient by `pi`, exactness of the suffix
kernel is Möbius inversion on `v` blocks.  Its absolute Schur cost is

```text
sum_rho |mu(hat0,rho)|=v!,                          (5.6)
```

the number of permutations of `v` objects by cycle partition.  Crossing
blocks remain common-label rectangle selectors, so no extra Schur factor
is hidden in (5.6).

Tensorization of the `ell-1` equality digits gives

```text
|D_(d,ell,pi)|<=C_r r v! r^(-(ell-1)/2).            (5.7)
```

The target depends on the fixed partition `pi` but not on a digit within
the chamber.  Pairing is performed once against the completed cochannel;
there is no target realignment or exchange of row limits.

### 5.4 Rate matching

Take

```text
theta=delta_r/(delta_r+2log r).
```

For `ell<=theta d`, (5.2) gives amplitude rate

```text
[delta_r-(delta_r+log r)theta]/2
 =delta_r log r/[2(delta_r+2log r)].                (5.8)
```

For `ell>=theta d`, (5.7) gives the same or better rate

```text
theta log r/2
 =delta_r log r/[2(delta_r+2log r)].                (5.9)
```

Both sums over `ell` are geometric up to the already present
`sqrt(d+1)` factor; the fixed Bell number of partitions is harmless.
This proves the exponential decay asserted in R-526 (5.9).

---

## 6. Singleton and heavy profiles

Assume a positive load profile of total size `2r+2` contains a singleton.
If every load is at most `r-1`, R-446 Lemma 3.3 applies with no change.
Otherwise there is a unique heavy load `h` in

```text
{r,r+1,r+2,r+3}.
```

Subtracting one from each of the other `r-1` loads gives exactly the
remote excess list

```text
h=r:       (4), (3,2), (2,2,2);
h=r+1:     (3), (2,2);
h=r+2:     (2);
h=r+3:     empty.                                  (6.1)
```

There is no missing heavy profile.

### 6.1 Higher-cell components vanish exactly

Take the cell-Hoeffding decomposition of each nonlinear non-heavy role and
reroot at a singleton role.  If a component uses `k>=2` cells, then
`k<=4`.  For a fixed target cell `w`:

* if `w` is absent, testing its conditional projection uses at most
  `k+1<=5<r` cells and leaves a centered singleton factor;
* if `w` is present, at least one of the other `k-1` cell-degenerate
  factors remains centered.

Subcritical productness makes `J_w^*` of the component exactly zero.
The forward cochannel identity is a product of these projections, so any
term containing such a component vanishes, irrespective of the heavy-role
component.  An independent-cell finite model verifies the zero exactly;
more generally it follows from the `<r`-cell marginal alone, so no
abstract probability countermodel can violate it while retaining that
hypothesis.

### 6.2 One-cell components and the adjoint coefficient

The one-cell pieces can be written as

```text
quadratic: gamma_d A_[d]q,       gamma_d=N^-1/2;
cubic:    gamma_d A_[d]q,       gamma_d=N^-1;
quartic:  gamma_d A_[d]q_d,     gamma_d=N^-1/2,      (6.2)
```

where all `q` are bounded and the quartic `q_d` lies in the fixed span of
`h,h^2,h^4,1`.  The explicit formula inserted in R-526 verifies this last
statement even when `mu_3!=0`.  After expanding the finite sums and
extracting the `gamma_d`, every non-heavy role is a singleton average.

Rerooting now at the heavy role makes the remote tensor precisely the
independent-word channel of R-442.  The exact adjoint identity contributes

```text
beta_d=N^((2-r)/2).                                (6.3)
```

The remaining inner product contains at most `h+1<=r+4` complete-grid
average factors.  If `p` is the least even integer at least `r+4`, then

```text
p<=r+5<=2r+1                    (r>=8).             (6.4)
```

The assumed moment theorem bounds every needed `L^p` norm, including the
finite-span moving `q_d`.  Hölder therefore makes the inner product
uniformly bounded.  Every term is `O(beta_d)` and tends to zero; any
one-cell coefficient in (6.2) only improves the rate.

As an adversarial algebraic stress, take finite Hilbert spaces and
contractions satisfying `C_d^*D_d=beta_d A_d`, and align the heavy test
vector with `A_dq`.  The resulting coefficient is exactly a constant
times `beta_d`.  This saturates the adjoint estimate but still converges
to zero.  Thus neither an unrecorded positivity assumption nor a stronger
decay rate is being used.

---

## 7. Cumulant implication

Let `k=2r+2`.  In the one-row label expansion:

1. the `r` constant label maps contribute

   ```text
   r r^(-k/2)kappa_(k,d)=r^-r kappa_(k,d);          (7.1)
   ```

2. a proper nonconstant label map is supported on at least two and fewer
   than `r` roles, whose marginal is a product; its joint cumulant is
   therefore exactly zero;
3. a surjective map is compared with the product of all `r` role
   marginals.

In the moment--cumulant expansion for the third item, every partition term
containing a proper complete-role block has block size at most
`k-1=2r+1`.  Its defect tends to zero by the assumed lower moment range.
This remains true for partitions containing two complete-role blocks;
both are smaller than the full `k`-block.  Thus no unjustified
`k<2r` uniqueness-of-a-full-block argument is being imported here.

For the sole full block, every surjective profile with a singleton tends
to zero by Section 6.  If no singleton occurs, subtracting two from all
`r` positive loads leaves total two, so the profile is exactly A or B.

Sections 1--5 treated Wick polynomials.  A raw within-role product equals
the Wick polynomial of its full role degree plus terms of strictly lower
degree and scalar terms.  Lower-degree complete-role defects vanish by the
moment theorem through `2r+1`, and a scalar role kills the top defect by
proper-product marginals.  Hence the full-block forcing is `o(1)`.

The resulting scalar or polarized cumulant recursion has the form

```text
kappa_(k,d+1)=r^-r kappa_(k,d)+epsilon_d,
epsilon_d->0.                                      (7.2)
```

Since `|r^-r|<1`, elementary iteration gives `kappa_(k,d)->0`.  An
abstract recurrence with arbitrary `epsilon_d->0` confirms that no rate or
summability assumption is needed.  The moment--cumulant formula then
advances every joint Gaussian moment through total degree `2r+2`.

---

## 8. Quantifier, chronology, and circularity audit

1. The arity, marked hierarchy, suffix partition, and bounded payloads are
   fixed before `d->infinity`.
2. Signed physical times have already been encoded in the marked row; no
   time is assumed individually positive, and only pairwise separation is
   used upstream.
3. The canonical-injection and Hölder steps use moments only through
   `2r+1`; degree `2r+2` is never assumed.
4. The K4 estimate uses the certified eight-cell axis dichotomy only at
   `r=8`, and makes no claim at `r<=7` for type A.
5. The early count is a support superset and does not assume cancellation.
6. The late equality masks occur in their chronological Kronecker order.
   The physical cochannel is completed first and paired once.
7. The target may depend on the fixed suffix partition, but there are only
   finitely many targets and no depth-dependent loss.
8. Ordinary exponential convergence is obtained; there is no Cesaro,
   density-one, subsequence, or restricted-configuration replacement.
9. No pairwise-independent-joining classification, spectral simplicity,
   entropy, rank, or quantitative mixing assumption is used.
10. The conclusion is a finite moment-range advance.  It is not promoted
    here to an all-orders or origin-sensitive theorem.

Every audited step other than the type-A `K_4` synthesis remains valid at
`r=7`: six-cell productness suffices for the quartic remainder, the exact
alphabet gap is (4.5), type A still has six pair targets, and the Hölder
exponent is `12<=15`.  Therefore a separately proved depth-uniform physical
`K_4` bound at `r=7` would remove the only R-526 obstruction to the full
degree-16 argument.  This dependency statement does not assume or use such
a bound.

## 9. Registered conclusion

R-526 passes the independent line-by-line, finite-countermodel, support,
quantifier, and circularity audits.  Its type-A and type-B endpoint decay
for every marked physical arity `r>=8`, its isolated type-B decay at
`r=7`, and its degree-`2r+2` cumulant consequence in the main range are
valid under exactly the hypotheses stated there.
