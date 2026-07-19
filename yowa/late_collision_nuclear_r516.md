# R-516: late-collision nuclear decay and closure of the disjoint endpoint

## 0. Scope and outcome

Fix

```text
r=s+1>=5,                 O=[r] times {0,1},
W_d=[r]^d,                N_d=r^d.                    (0.1)
```

R-506 reduces the unresolved quadratic endpoint to histories which first
separate late.  In the dominant chamber, the innermost `ell-1` digits have
exactly one equality pair `c subset O`, hence `2r-1` equality blocks, and
the next digit separates the two occurrences in `c`.

This note closes that entire `v=2r-1` chamber.  The key estimate is

```text
|D_(d,ell,c)|
 <=2^(r/2)(2r-1)! sqrt(1-1/r) ||h||_2^(2r)
      r^(-(ell-1)/2).                                (0.2)
```

Here `D_(d,ell,c)` is the complete signed physical aggregate over all
chronological histories with first-separation pair `c` at length `ell`.
Every outer history is included; there is no `H/A` density restriction.

The proof uses one completed physical depth-`d` pair cochannel.  Reroot at
one physical role whose two occurrences are disjoint from `c`, and lift the
cochannel to ordered occurrence pairs.  In that target-versus-remote
flattening:

```text
one unrestricted digit:             S_1 norm = 1,
one digit constant on c:             S_1 norm = r^(-1/2),
one digit separating c:              S_1 norm = sqrt(1-1/r).   (0.3)
```

These are exact rank-one calculations.  Requiring the lower suffix kernel
to be exactly the one-pair partition costs at most `(2r-1)!` as a Schur
multiplier, by partition-lattice Moebius inversion.  Thus the whole
chronological mask, rather than each history separately, has the nuclear
decay in (0.2).

Combining (0.2) with the early-separation estimate R-506 (5.9) gives a
fully explicit exponential bound.  Put

```text
b_r=r+L_r,
delta_r=log(r^(2r-2)/b_r)>0,
theta_r=delta_r/(delta_r+2log r),
kappa_r=delta_r log r/[2(delta_r+2log r)].           (0.4)
```

Then the complete one-collision sector satisfies

```text
|D_d^(v=2r-1)|
 <=C_(r,h) sqrt(d+1) exp(-kappa_r d).                (0.5)
```

At `r=5`, using `b_5=104005`,

```text
theta_5=0.2913375574...,
kappa_5=0.2344448551...,
exp(-kappa_5)=0.7910098528....                       (0.6)
```

There is no exchange of row limits in this proof.  At a finite graph
stage, the two occurrences with a common tail do carry one common Koopman
translation, but commuting that translation through the later separating
limit would still be an unlicensed WOT product operation.  Nor is the
physical block the mixed deleted conditional square of R-425: that law
uses two independently escaping row indices, while the present block is a
same-index quadratic product.  The aggregate decays before either
identification is needed.

In fact the same argument applies to every noninjective suffix partition.
If `pi` has `v=2r-q` blocks, let `c_a(pi)` count the blocks crossing the
cut at physical role `a`.  Some role satisfies

```text
c_a(pi)<=floor(2q/r)<=q-1.                          (0.7)
```

For that target orientation, the normalized one-digit tensor which is
constant on every `pi`-block has exact trace norm

```text
r^((v+c_a(pi))/2-r)=r^(-(q-c_a(pi))/2)<=r^(-1/2).  (0.8)
```

The one separating digit costs at most `r`, and the exact-kernel filter
costs at most `v!`.  Hence, for every nontrivial `pi`,

```text
|D_(d,ell,pi)|
 <=2^(r/2) r v! ||h||_2^(2r) r^(-(ell-1)/2).       (0.9)
```

For deficit two, a target can be chosen disjoint from the one triple or
the two double blocks, improving the common-digit norm in (0.8) to
`r^(-1)` and giving the sharper bound

```text
|D_(d,ell,pi)|
 <=2^(r/2)(2r-2)! ||h||_2^(2r) r^(-(ell-1)).       (0.10)
```

R-506 supplies decay when `ell` is an early fraction of `d`, while
(0.9) supplies decay when `ell` is late.  Summing all first-separation
partitions proves

```text
D_d->0                                               (0.11)
```

for the complete disjoint `2r`-address endpoint of every marked PI row at
arity `r>=5`.  In particular it applies to the even marked rows `r>=6`
provided by R-425/R-510.  R-478 already removes every non-disjoint
source-address sector, so no quadratic pair sector remains open.

---

## 1. One physical ordered-pair cochannel

Let `E_d=binom(W_d,2)`.  Normalize a nonzero bounded centered real
observable `h` by

```text
sigma^2=||h||_2^2,
xi=(h tensor h)/sigma^2.                             (1.1)
```

For every target orientation `a in [r]`, R-494/R-505 give the scalar pair
cochannel

```text
B_(d,a):ell_2(E_d)->ell_2(E_d)^(tensor(r-1)),
||B_(d,a)||<=1.                                      (1.2)
```

Its entry at an unordered edge tuple is the normalized physical
chronological coefficient

```text
c_(d,a)(e_0;...;e_(r-1)).                            (1.3)
```

All ordered row limits defining depth `d` are already encoded in this one
matrix.  Changing a complete address changes an entry of (1.2); it does
not choose a differently ordered cochannel.

To expose the occurrence coordinates, let

```text
V_d:ell_2(E_d)->ell_2(W_d^2),
V_d delta_{ {u,v} }
 =2^(-1/2)(delta_(u,v)+delta_(v,u)).                 (1.4)
```

This is an isometry onto the symmetric off-diagonal subspace.  Put

```text
Btilde_(d,a)=V_d^(tensor(r-1)) B_(d,a) V_d^*.        (1.5)
```

Extend it by zero on the diagonal and antisymmetric subspaces.  Then

```text
||Btilde_(d,a)||<=1,                                 (1.6)
```

and, for every ordered occurrence map `phi:O->W_d` whose role pairs are
nonloops,

```text
<Btilde_(d,a) delta_(phi(a,0),phi(a,1)),
 tensor_(i!=a)delta_(phi(i,0),phi(i,1))>
 =2^(-r/2)c_(d,a)(e_0;...;e_(r-1)).                 (1.7)
```

Thus for any family `F` of oriented occurrence maps, with normalized mask
matrix

```text
W_F=N_d^(-r) sum_(phi in F)
 |tensor_(i!=a)(phi(i,0),phi(i,1))>
 <(phi(a,0),phi(a,1))|,                              (1.8)
```

trace duality gives

```text
|N_d^(-r)sum_(phi in F)sigma^(2r)c_d(e(phi))|
 <=2^(r/2)sigma^(2r)||W_F||_(S_1).                  (1.9)
```

Equation (1.9) is R-485's exact oriented normalization written in the
ordered lift.  The factor `2^(r/2)` is fixed in `d`; no orientation factor
is hidden in the exponent.

---

## 2. The actual same-source shared-tail formula

At a literal unfolded graph stage, an occurrence `x in O` has time

```text
t_x=p_(role(x))(m_0)
    +sum_(j=1)^d p_(theta_j(x))(m_j).                (2.1)
```

The chronological coefficient is the selected iterated limit of

```text
int product_(x in O) h o T^(t_x) dmu.               (2.2)
```

Suppose two occurrences `x,y` have the same digit `u` on one inner axis.
After every other time has been frozen into `A_x,A_y`, their product is

```text
(U^(A_x+p_u(m))h)(U^(A_y+p_u(m))h)
 =U^(p_u(m))[(U^(A_x)h)(U^(A_y)h)].                 (2.3)
```

Thus the common tail is genuinely one same-source translation of a
quadratic payload.  Formula (2.3) is a finite-monomial identity.

At the separating axis, for fixed bounded payloads `f,g`, the complete
sum over distinct colors has the exact formula

```text
r^(-1)sum_(a!=b)U^(p_a(m))f U^(p_b(m))g
 =[r^(-1/2)sum_a U^(p_a(m))f]
  [r^(-1/2)sum_b U^(p_b(m))g]
  -r^(-1)sum_a U^(p_a(m))(fg).                      (2.4)
```

This is the precise same-index quadratic block.  It is not a product of
two weak limits.  Moving the common translation in (2.3) through the
separating row limit would require continuity of

```text
Q_(i,m)^*Q_(j,m),                                    (2.5)
```

which is exactly the nonlinear WOT operation excluded in R-494/R-505.

By contrast, the mixed deleted star obtained from R-425 has the form

```text
rho_(i,j)=int kappa_(i,z) tensor kappa_(j,z)dmu(z),
rho_(i,j)(F tensor G)=<Q_iF,Q_jG>,                  (2.6)
```

and is realized by two independently escaping rooted rows, first one row
index and then the other.  Replacing (2.5) by (2.6) would exchange the
same-index quadratic limit for an independently resampled limit.  The
physical one-collision chamber therefore is not certified as a
conditional-square cluster of arity `2r-2`.

The useful consequence of (2.3) is instead address-theoretic: at every
common-tail digit, `x` and `y` must receive the same digit.  When the whole
mask is summed, this equality has a strict nuclear cost.

---

## 3. Exact one-digit nuclear norms

Fix a collision pair

```text
c={x,y} subset O.                                    (3.1)
```

Choose a physical role `a` such that

```text
{(a,0),(a,1)} meet c=empty.                          (3.2)
```

This is possible already for `r>=3`.  Flatten one digit at the target
role `a`.  Its row set and column set have cardinalities

```text
|R|=r^2,                 |C|=r^(2r-2).              (3.3)
```

The pair `c` lies wholly on the column side.  Define the three normalized
zero-one matrices

```text
J_r       =r^(-r) 1_(all digit maps),
E_(r,c)   =r^(-r) 1_(theta(x)=theta(y)),
S_(r,c)   =r^(-r) 1_(theta(x)!=theta(y)).            (3.4)
```

Each is rank one in this flattening.  Their exact trace norms are

```text
||J_r||_(S_1)
 =r^(-r)sqrt(r^2)sqrt(r^(2r-2))=1,                 (3.5)

||E_(r,c)||_(S_1)
 =r^(-r)sqrt(r^2)sqrt(r^(2r-3))=r^(-1/2),          (3.6)

||S_(r,c)||_(S_1)
 =r^(-r)sqrt(r^2)
   sqrt(r^(2r-2)-r^(2r-3))
 =sqrt(1-1/r).                                      (3.7)
```

No coefficient estimate, mixing rate, or face identity enters
(3.5)--(3.7).  They are the exact cost of summing the physical digit
labels with the normalization `r^(-r)` inherited from `N_d^(-r)`.

For `k` common-tail digits, one separating digit, and `d-k-1`
unrestricted outer digits, the unfiltered mask is the Kronecker product

```text
J_r^(tensor(d-k-1)) tensor S_(r,c)
 tensor E_(r,c)^(tensor k).                          (3.8)
```

Therefore its exact trace norm is

```text
sqrt(1-1/r) r^(-k/2).                               (3.9)
```

Chronology has not been reordered in (3.8).  It is only the coordinate
factorization of the complete word-address mask paired against the one
already completed matrix (1.5).

---

## 4. Imposing exactly one lower-tail collision

Let

```text
pi_c={{x,y}} union {{z}:z in O minus c}.             (4.1)
```

It has

```text
v=|pi_c|=2r-1                                       (4.2)
```

blocks.  On the support of the common-tail mask, identify `x,y` and view
the lower suffix as a map from the `v` quotient blocks to `[r]^k`.

### Lemma 4.1 (exact-kernel Schur cost)

In any target orientation satisfying (3.2), entrywise multiplication by

```text
1_(ker psi=pi_c)                                     (4.3)
```

on the common-tail support has operator-class and trace-class Schur norm
at most

```text
(2r-1)!.                                             (4.4)
```

#### Proof

On the quotient set of `v` blocks, injectivity has the partition-lattice
identity

```text
1_(ker psibar=hat 0)
 =sum_(rho in Part([v]))
   mu_Part(hat 0,rho) 1_(rho<=ker psibar).           (4.5)
```

For a fixed `rho`, the equality selector on the right has Schur norm one
in the target-versus-remote flattening.  Equalities wholly on one side are
row or column projections.  A block crossing the cut gives a union of
disjoint rectangles indexed by its common suffix label.  Since partition
blocks are disjoint, the complete selector is a direct sum/tensor product
of these contractive idempotents.  This remains true when an equality
block produced on the quotient crosses the cut: on the base equality
support it carries one common label on both sides, and merging it with
further quotient blocks again gives disjoint rectangles indexed by the
enlarged common-label tuple.  No realignment of the target cut occurs.

The partition Moebius coefficient is

```text
|mu_Part(hat 0,rho)|
 =product_(B in rho)(|B|-1)!.                        (4.6)
```

Summing (4.6) over `rho` counts permutations by their cycle partitions,
so

```text
sum_rho |mu_Part(hat 0,rho)|=v!=(2r-1)!.            (4.7)
```

The triangle inequality in (4.5) proves (4.4).  Trace-class boundedness
follows by duality, since these real Schur multipliers are self-adjoint.
QED.

The constant in Lemma 4.1 depends only on `r`, not on `k`, the depth, or
any row parameter.  This is the point at which the exact equality state is
inserted.  Trace norm is not assumed monotone under deleting unwanted
histories.

---

## 5. The common-tail decay lemma

Write every occurrence word uniquely as

```text
phi(z)=(omega(z),alpha(z),psi(z)),                  (5.1)
```

where `omega` has length `d-ell`, `alpha` is one digit, and `psi` has
length `ell-1`.  Define `F_(d,ell,c)` by

```text
omega: arbitrary,
ker psi=pi_c,
alpha(x)!=alpha(y).                                  (5.2)
```

Because `psi` separates every quotient block and `alpha` separates the
only double block, the innermost `ell`-suffix is injective.  Conversely,
every history whose first separating suffix has length `ell` and whose
one collision at length `ell-1` is `c` lies in (5.2).  Thus (5.2) is the
exact chamber, not a support enlargement.

### Theorem 5.1 (late one-collision nuclear decay)

For every `d>=ell>=1` and every collision pair `c`,

```text
||W_(F_(d,ell,c))||_(S_1)
 <=(2r-1)! sqrt(1-1/r) r^(-(ell-1)/2).              (5.3)
```

Consequently its physical signed aggregate satisfies (0.2).

#### Proof

Before the exact-kernel filter is imposed, (5.2) has the tensor mask
(3.8) with `k=ell-1`.  Its trace norm is (3.9).  Apply Lemma 4.1 to the
lower-tail coordinates.  This proves (5.3).

Choose the target role `a` as in (3.2), use the ordered physical cochannel
(1.5), and apply trace duality (1.9).  This gives

```text
|D_(d,ell,c)|
 <=2^(r/2)(2r-1)! sqrt(1-1/r) sigma^(2r)
      r^(-(ell-1)/2),                               (5.4)
```

which is (0.2).  QED.

Three features of Theorem 5.1 are worth isolating.

1. All `r^(2r(d-ell))` outer-prefix digit assignments are summed.  They
   cost exactly one per axis in trace norm; no support-entropy estimate is
   used there.
2. The payload is the actual coefficient field of the one physical
   cochannel.  There is no family of separately budgeted
   history-dependent contractions.
3. The gain is attached to the common physical tail address itself.  The
   Hall isometry stress in R-505 has arbitrary support in the
   `v=2r-1` shell and need not contain a Cartesian run of equality digits;
   it therefore does not contradict (5.4).

---

## 6. Exponential closure of the full `v=2r-1` sector

Let

```text
D_d^(1)=sum_ell sum_(|c|=2)D_(d,ell,c)              (6.1)
```

be the complete first-separation decomposition of the one-collision
chamber.  The terms are disjoint because the kernel at length `ell-1`
has a unique double block.

R-506 (5.9), summed over `ell<=theta d`, gives for every
`0<theta<delta_r/(delta_r+log r)`

```text
|sum_(ell<=theta d)sum_c D_(d,ell,c)|
 <=C_(r,h)sqrt(d+1)
 exp{-d[delta_r-(delta_r+log r)theta]/2}.            (6.2)
```

The sum is geometric in `ell`, so it changes only the constant in the
single-`ell` R-506 estimate.

For the complementary range, Theorem 5.1 and the
`binom(2r,2)` possible collision pairs give

```text
|sum_(ell>theta d)sum_c D_(d,ell,c)|
 <=C'_(r,h) r^(-theta d/2).                         (6.3)
```

Choose

```text
theta=theta_r=delta_r/(delta_r+2log r).              (6.4)
```

Then the exponents in (6.2) and (6.3) agree:

```text
[delta_r-(delta_r+log r)theta_r]/2
 =theta_r log r/2
 =kappa_r.                                           (6.5)
```

Equations (6.2)--(6.5) prove (0.5).  In particular

```text
D_d^(v=2r-1)->0                                      (6.6)
```

exponentially.

---

## 7. Arbitrary late suffix partitions

The one-collision calculation has a partition-theoretic form which is
uniform over every noninjective suffix state.

Let `pi` be a partition of `O` with

```text
v=|pi|<2r,                 q=2r-v>=1.               (7.1)
```

Thus

```text
q=sum_(B in pi)(|B|-1).                              (7.2)
```

For a physical role `a`, let `P_a={(a,0),(a,1)}` and define

```text
c_a(pi)=#{B in pi:B meet P_a!=empty,
                   B meet (O minus P_a)!=empty}.    (7.3)
```

### Lemma 7.1 (a subcritical physical cut)

For `r>=5`, some physical role `a=a(pi)` satisfies

```text
c_a(pi)<=floor(2q/r)<=q-1.                          (7.4)
```

#### Proof

Let `t` be the number of nonsingleton blocks.  Each such block contributes
to `c_a(pi)` only for roles which it meets, so

```text
sum_(a<r)c_a(pi)
 <=sum_(B:|B|>=2)|B|
 =q+t
 <=2q.                                               (7.5)
```

The last inequality uses `t<=q`.  Averaging gives the first inequality in
(7.4).  Since `q>=1` and `r>=5`, `2q/r<q`; integrality gives the second.
QED.

Fix the target orientation `a(pi)` from Lemma 7.1.  Let `E_(r,pi)` be the
normalized one-digit matrix which sums every digit map constant on every
block of `pi`:

```text
E_(r,pi)=r^(-r)1_(pi<=ker theta).                    (7.6)
```

### Lemma 7.2 (exact partition tensor norm)

In the target-versus-remote flattening at `a(pi)`,

```text
||E_(r,pi)||_(S_1)
 =r^((v+c_a(pi))/2-r)
 =r^(-(q-c_a(pi))/2)
 <=r^(-1/2).                                        (7.7)
```

#### Proof

Tensor over the blocks of `pi`.  A block wholly on one side of the cut
contributes an all-ones vector of norm `sqrt(r)`.  A crossing block
contributes the `r by r` equality matrix, whose `r` nonzero singular values
are all one and whose trace norm is `r`.  There are `v-c_a(pi)` blocks of
the first kind and `c_a(pi)` of the second.  After the normalization
`r^(-r)`, the product is

```text
r^(-r) r^((v-c_a(pi))/2) r^(c_a(pi)),               (7.8)
```

which is (7.7).  The final inequality is Lemma 7.1.  QED.

The digit immediately outside the lower suffix must separate every pair
of occurrences which remains in one `pi`-block.  Define its normalized
matrix by

```text
S_(r,pi)=r^(-r)
 1_(theta|_B is injective for every B in pi).        (7.9)
```

This condition is impossible, and the matrix is zero, if some block has
size above `r`.  In every case,

```text
||S_(r,pi)||_(S_2)<=1,
rank S_(r,pi)<=r^2,
||S_(r,pi)||_(S_1)<=r.                              (7.10)
```

Indeed the matrix has at most `r^(2r)` entries, each of modulus `r^(-r)`,
and its row space has dimension `r^2`.  This deliberately crude cost
occurs on only one separating axis.

### Theorem 7.3 (uniform late-partition bound)

Let `F_(d,ell,pi)` be the histories for which the innermost `ell-1`
suffix has equality kernel exactly `pi` and the next digit makes the
`ell`-suffix injective.  Then

```text
||W_(F_(d,ell,pi))||_(S_1)
 <=r v! r^(-(ell-1)/2),                             (7.11)

|D_(d,ell,pi)|
 <=2^(r/2)r v!||h||_2^(2r)r^(-(ell-1)/2).          (7.12)
```

#### Proof

Ignore first the requirement that the lower kernel be exactly `pi`.  The
complete word mask factors as

```text
J_r^(tensor(d-ell)) tensor S_(r,pi)
 tensor E_(r,pi)^(tensor(ell-1)).                   (7.13)
```

Equations (3.5), (7.7), and (7.10) bound its trace norm by
`r r^(-(ell-1)/2)`.

On the support of `pi<=ker psi`, identify every `pi`-block.  Exactness of
the lower kernel is injectivity of the resulting map on `v` quotient
blocks.  The Moebius proof of Lemma 4.1 applies verbatim and gives Schur
norm at most `v!`.  In particular, if a `pi`-block already crosses the
fixed target cut, its common label occurs on both sides; every coarser
quotient equality is still a disjoint common-label rectangle selector of
Schur norm one.  The target orientation remains `a(pi)` throughout the
whole suffix.  This proves (7.11).  Pair it against the single ordered
physical cochannel in that orientation and use (1.9) to obtain (7.12).
QED.

For `q=2`, the nonsingleton blocks are either one triple or two pairs.
They contain at most four occurrences.  Choosing a role disjoint from
those occurrences gives `c_a(pi)=0`, so (7.7) is exactly `r^(-1)`.
The separating mask is column-only and has trace norm at most one.  Hence

```text
||W_(F_(d,ell,pi))||_(S_1)
 <=(2r-2)! r^(-(ell-1)),                            (7.14)
```

which proves the sharper deficit-two estimate (0.10).

---

## 8. Closure of the complete disjoint endpoint

Every injective occurrence history has a unique first-separation length
`ell` and a unique nontrivial suffix partition `pi` one digit earlier.
Let

```text
D_d=sum_(ell=1)^d sum_(pi!=hat 0)D_(d,ell,pi).      (8.1)
```

This is exactly the disjoint `2r`-address endpoint of R-478/R-485.

For a fixed `ell`, R-506 (5.7) is worst when `v=2r-1`.  Since only
finitely many `v` and partitions occur, summing its bound over
`ell<=theta d` gives

```text
|sum_(ell<=theta d)sum_pi D_(d,ell,pi)|
 <=C_(r,h)sqrt(d+1)
 exp{-d[delta_r-(delta_r+log r)theta]/2}.            (8.2)
```

For the complementary range, Theorem 7.3, the finite Bell number of
partitions of `O`, and a geometric sum give

```text
|sum_(ell>theta d)sum_pi D_(d,ell,pi)|
 <=C'_(r,h)r^(-theta d/2).                          (8.3)
```

Take the optimized value

```text
theta=delta_r/(delta_r+2log r).                      (8.4)
```

As in (6.5), both exponential rates equal

```text
kappa_r=delta_r log r/[2(delta_r+2log r)]>0.        (8.5)
```

Therefore

```text
|D_d|<=C''_(r,h)sqrt(d+1)exp(-kappa_r d)->0.        (8.6)
```

The theorem is valid for the R-506 range `r>=5`.  The marked-row reduction
R-425/R-510 needs it only at the even arities `r>=6`.

Finally, R-478 proves that every source-incidence sector with fewer than
`2r` distinct complete addresses tends to zero.  Equation (8.6) treats the
only remaining disjoint sector.  Hence the quadratic pair endpoint is
fully closed for every marked PI row in the stated range.

---

## 9. Quantifier, chronology, and scope audit

1. **One completed limit.**  The proof pairs a finite address mask against
   `B_(d,a)` after the literal depth-`d` chronological joining has been
   formed.  It does not exchange two selected row limits.
2. **Whole-mask summation.**  The outer prefix is unrestricted in
   Theorem 5.1.  No termwise R-478 estimate and no moving-payload
   Hilbert--Schmidt budget is used.
3. **Exact collision state.**  The equality kernel is imposed by Moebius
   inversion with explicit fixed cost `v!<=(2r-1)!`.  No monotonicity of
   trace norm under support restriction is assumed.
4. **Physical normalization.**  Every address digit contributes the exact
   factor `r^(-r)`.  The ordered/unordered conversion is the fixed
   `2^(r/2)` in (1.7)--(1.9).
5. **Choice of target.**  For a general suffix partition the target role is
   chosen once from Lemma 7.1.  It depends on `pi`, but not on a digit map,
   row parameter, or depth.  There are only finitely many `pi`, and each
   rerooted physical cochannel is a contraction.
6. **No conditional-square substitution.**  Equations (2.3)--(2.5) retain
   the same row index.  The independently resampled deleted star (2.6) is
   neither asserted nor needed.
7. **No generic joining obstruction.**  The conclusion is a positive
   decay theorem for the actual chronological address mask.  Abstract
   transverse Markov and Hall stresses from R-505/R-506 lie outside its
   long common-tail tensor support.
8. **Loops.**  The exact lower kernel followed by the separating digit
   makes all `2r` suffix words distinct.  Hence every physical role pair is
   a nonloop before (1.9) is applied.  Diagonal ordered-pair entries may be
   left zero during the intermediate mask estimates.
9. **Partition and length sums.**  The number of partitions is the fixed
   Bell number of `2r`; all Moebius and rerooting costs are independent of
   `d` and `ell`.  The late length sum is geometric.
10. **Scope.**  The original requested one-collision chamber is closed by
    the sharper estimate (5.4).  The partition form of the same proof also
    closes the complete disjoint endpoint, without making any claim beyond
    the marked PI quadratic hierarchy.

Status: completed.  The late `v=2r-1` one-collision chamber is closed by
the exact common-tail nuclear estimate (5.4).  The arbitrary-partition
extension (7.12), combined with R-506, gives the complete disjoint-endpoint
decay (8.6).
