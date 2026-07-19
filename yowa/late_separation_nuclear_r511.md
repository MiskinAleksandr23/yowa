# R-511: nuclear factorization closes the late-separation core

## 0. Scope and conclusion

Fix the physical quadratic pair endpoint of R-457--R-506 at

```text
r=s+1>=5,                 O=[r] times {0,1},
W_d=[r]^d,                N_d=r^d.                    (0.1)
```

R-478 removes every completed pair-incidence sector having fewer than
`2r` distinct occurrence addresses.  Thus the sole remaining coefficient
is the oriented injective-word sum

```text
D_d=N_d^(-r) sum_(phi:O hookrightarrow W_d)c_d(phi). (0.2)
```

R-506 proves exponential decay when a fixed innermost suffix of `phi` is
already injective.  Its unresolved family consists of words whose first
injective suffix has length tending with `d`.  The purpose of this note is
to close that family.

The new input is a finite-dimensional mask estimate, applied only after
all ordered row limits at depth `d` have been formed.  For a partition
`sigma` of the `2r` occurrences, let `E_sigma` be the one-address-axis
zero-one matrix imposing equality on every block of `sigma`.  In every
target orientation,

```text
||E_sigma||_1<=r^r.                                  (0.3)
```

The exact kernel condition on an `ell`-digit suffix is a finite partition-
lattice Moebius sum of the tensor powers `E_sigma^(tensor ell)`.  Hence its
normalized nuclear norm is bounded uniformly in `ell`; this is a direct
bound, not a claim that nuclear norm decreases under Schur restriction.

Fix a first-separation kernel `pi`, its separating letter `alpha`, and put

```text
D=d-ell.                                             (0.4)
```

R-506's small-fiber automaton gives a universal outer language
`L_D(alpha)` containing every nonzero continuation and satisfying

```text
|L_D(alpha)|<=C_r(D+1)^q b_r^D,
b_r=r+L_r<r^(2r-2).                                  (0.5)
```

If `W_(D,alpha)` is its ordered-word mask, rank--Frobenius gives

```text
r^(-rD)||W_(D,alpha)||_1
 <=C_r(D+1)^(q/2) gamma_r^D,
gamma_r=sqrt(b_r)/r^(r-1)<1.                         (0.6)
```

The complete fixed-`(pi,alpha,D)` history mask is a Kronecker product of
the suffix-kernel mask, the one-letter mask of `alpha`, and
`W_(D,alpha)`.  Trace duality against the **one completed physical ordered
pair matrix** therefore gives (0.6), uniformly in the suffix length.  The
sum over `D>=D_0` is a convergent geometric tail.  For the finitely many
`D<D_0`, R-485 Proposition 2.1 applies to each fixed outer word and gives
`O(r^(-kappa_pi ell))`, with `kappa_pi>0`, uniformly in all frozen outer
row parameters.  Letting first `d->infinity` and then `D_0->infinity`
proves

```text
D_d->0.                                              (0.7)
```

No filtered limit is interchanged.  No unfiltered collision estimate is
inserted into a history-dependent sector.  No mask monotonicity is used.
The equality-kernel Moebius identity is finite, and the only operator
pairing is with the single depth-`d` contraction already certified in
R-499/R-501/R-505.

Consequently the R-457 physical pair-flat coefficient tends to zero for
every `r>=5`.  Together with R-457's one-cell reduction and R-478's
colliding-incidence reduction, this proves the previously missing
degree-`2r` physical Gaussian moment step.  This note does not identify
that moment step with a complete all-orders theorem; any use in an arity
induction must retain the hypotheses of the earlier reduction.

---

## 1. The ordered endpoint lift

Let

```text
E_d=binom(W_d,2).                                    (1.1)
```

R-499/R-501 give, in one target orientation, the scalar pair cochannel

```text
B_d:ell_2(E_d)->ell_2(E_d)^(tensor s),
||B_d||<=1.                                          (1.2)
```

Its entry at `(e_0,...,e_s)` is the normalized physical chronological
coefficient with the fixed symmetric payload `h tensor h` in each pair
block.  All ordered row limits are already contained in `B_d`.

For ordered nonloop pairs put

```text
R_d={(u,v) in W_d^2:u!=v}.                           (1.3)
```

The symmetrizing isometry

```text
V_d delta_{ {u,v} }
 =2^(-1/2)(delta_(u,v)+delta_(v,u))                  (1.4)
```

maps `ell_2(E_d)` into `ell_2(W_d^2)`.  Extend its range by zero on loops
and define

```text
B~_d=V_d^(tensor s) B_d V_d^*.                       (1.5)
```

Then

```text
||B~_d||<=1.                                         (1.6)
```

For an oriented occurrence word `phi:O->W_d`, the corresponding entry of
`B~_d` is `2^(-r/2)c_d(phi)` when every role pair is a nonloop, and is zero
when one role pair is a loop.  Therefore, for every zero-one or signed
mask `M` on oriented occurrence words,

```text
|N_d^(-r) sum_phi M(phi)c_d(phi)|
 <=2^(r/2) N_d^(-r)||M||_1.                         (1.7)
```

For an unnormalized base payload, the right side has the additional fixed
factor `||h||_2^(2r)`.  It will be absorbed into constants below.

Equation (1.7) is the only operator estimate used in this note.  In
particular, histories are not assigned separate Hilbert--Schmidt budgets.

---

## 2. Equality masks in an arbitrary target cut

Fix one target role.  Its two occurrences index the matrix row; the other
`2r-2` occurrences index the matrix column.  Let `sigma` be a partition of
`O`.  Define the one-axis equality mask

```text
E_sigma(theta)=1
 iff theta is constant on every block of sigma,
theta:O->[r].                                        (2.1)
```

It is a matrix from `ell_2([r]^2)` to
`ell_2([r]^(2r-2))`.

Classify the blocks of `sigma` relative to the target/remote cut:

```text
a=# target-only blocks,
b=# remote-only blocks,
c=# crossing blocks.                                (2.2)
```

### Lemma 2.1 (exact equality-mask trace norm)

In every target orientation,

```text
||E_sigma||_1=r^((a+b)/2+c)<=r^r.                   (2.3)
```

#### Proof

For one target-only block, its common label gives an all-one vector on an
`r`-point diagonal coordinate subspace; its Euclidean norm is `sqrt(r)`.
The same statement holds for one remote-only block.  A crossing block has
one common label visible on both sides of the cut and gives an embedded
`r` by `r` identity matrix; its nuclear norm is `r`.  Different blocks use
independent labels.  After permuting coordinates and inserting the
diagonal isometries which repeat a block label at all of its occurrences,
`E_sigma` is the tensor product of these vectors and identity matrices.
This proves the equality in (2.3).

Every crossing block consumes at least one target and one remote
occurrence.  Hence

```text
a+c<=2,                 b+c<=2r-2.                  (2.4)
```

Consequently

```text
(a+b)/2+c=(a+c)/2+(b+c)/2<=1+(r-1)=r,              (2.5)
```

which proves the inequality.  QED.

The bound includes all extremal cases.  The discrete partition gives the
unrestricted all-one matrix and has normalized nuclear norm one.  One
equality joining a target occurrence to a remote occurrence again has
normalized nuclear norm one.  If the sole equality pair lies entirely on
one side of the cut, its normalized nuclear norm is `r^(-1/2)`.  Thus the
first collision shell is exactly critical in a crossing cut, as in
R-505, but never supercritical.

---

## 3. Exact equality kernels by finite Moebius inversion

Let `Pi(O)` be the partition lattice ordered by refinement:

```text
rho<=sigma  iff every rho-block is contained in a sigma-block. (3.1)
```

For `k>=0` and `psi:O->W_k`, let `ker psi` be its equality partition.  Fix
`pi in Pi(O)`.  The elementary partition-lattice identity is

```text
1_(ker psi=pi)
 =sum_(sigma:pi<=sigma<=hat 1)
     mu_Pi(pi,sigma) 1_(sigma<=ker psi).             (3.2)
```

The condition `sigma<=ker psi` says that every coordinate digit of `psi`
is constant on every `sigma`-block.  Therefore its ordered-word mask is

```text
E_sigma^(tensor k).                                  (3.3)
```

If `K_(pi,k)` denotes the zero-one mask of the exact kernel `pi`, then

```text
K_(pi,k)=sum_(sigma>=pi)
          mu_Pi(pi,sigma)E_sigma^(tensor k).         (3.4)
```

Nuclear norm is multiplicative under Kronecker products.  Lemma 2.1 gives

```text
r^(-rk)||K_(pi,k)||_1
 <=sum_(sigma>=pi)|mu_Pi(pi,sigma)|
 =:M_pi<infinity.                                    (3.5)
```

The number `M_pi` depends only on `r` and `pi`, not on `k`.

This is the promised direct control of the injective/equality Schur mask.
It does **not** use the false general principle that Schur restriction
decreases nuclear norm.

There is also no loop-typing gap in (3.4).  The matrix `B~_d` in (1.5) is
defined on the full ordered endpoint spaces and is extended by zero on a
completed within-role loop.  Terms on the right of (3.4) may have kernels
strictly coarser than `pi`; they are still legitimate entries of `B~_d`
when the completed role pairs are nonloops, including overlapping edges
between different roles, and are zero otherwise.  Thus (3.4) can be
paired term by term with the one matrix `B~_d`.

---

## 4. The outer separated-tail language as one mask

Number axes from innermost to outermost for this section.  Suppose an
`ell`-digit suffix is injective.  Every further outer digit preserves that
injectivity.  R-506 Theorem 2.1 and Proposition 2.3 then give the support
automaton with states

```text
A,          H_+ or H_0,          P,          terminal light. (4.1)
```

Constants leave the current state unchanged.  The first outer nonconstant
letter has only a fixed `r`-dependent number of choices.  Thereafter the
path count in R-506 Proposition 4.1 gives the following uniform form.

### Lemma 4.1 (outer-language count with fixed boundary letter)

Fix the innermost separating letter `alpha:O->[r]`.  There is a language
`L_D(alpha)` of `D` outer letter maps such that:

1. for every lower suffix which becomes injective at `alpha`, every
   nonzero completed chronological continuation belongs to
   `L_D(alpha)`;
2. for constants `C_r,q_r` independent of `D`, `alpha`, and the lower
   suffix,

   ```text
   |L_D(alpha)|<=C_r(D+1)^q_r b_r^D,                (4.2)
   b_r=r+L_r<r^(2r-2).                              (4.3)
   ```

#### Proof

Use the same coarse automaton as R-506 Proposition 4.1 and ignore the
additional axis-line restriction on the `P` state.  This only enlarges the
language and makes it independent of the lower suffix.  The first outer
nonconstant letter and a possible terminal-light jump cost fixed and
polynomial factors.  Every later active step has at most `L_r`
nonconstant choices and `r` constant choices.  This proves (4.2).  The
strict inequality in (4.3) is R-506 Lemma 4.2.  QED.

Let `W_(D,alpha)` be the zero-one matrix whose entries are the oriented
outer words in `L_D(alpha)`, in the original target-role cut.  It has at
most `r^(2D)` rows, and its squared Frobenius norm is exactly its number of
ones.  Therefore

```text
||W_(D,alpha)||_1
 <=sqrt(rank W_(D,alpha))||W_(D,alpha)||_2
 <=r^D sqrt(C_r)(D+1)^(q_r/2)b_r^(D/2).             (4.4)
```

Put

```text
gamma_r=sqrt(b_r)/r^(r-1)<1.                        (4.5)
```

After the physical address normalization of these `D` axes, (4.4) is

```text
r^(-rD)||W_(D,alpha)||_1
 <=C'_r(D+1)^(q_r/2)gamma_r^D.                      (4.6)
```

This is one trace-norm estimate for the complete outer-language mask.  It
does not assign a Hilbert--Schmidt budget to each history and does not
realign the coefficient matrix from one matching to the next.

---

## 5. First-separation factorization

Let `phi:O hookrightarrow W_d` be an oriented injective history.  Its
first-separation length is

```text
ell(phi)=min{ell: the innermost ell-digit suffix is injective}. (5.1)
```

Put

```text
k=ell-1,                    D=d-ell.                 (5.2)
```

At length `k`, let

```text
pi=ker psi!=hat 0.                                  (5.3)
```

Let `alpha` be the next digit.  Minimal separation says exactly

```text
pi meet ker alpha=hat 0.                            (5.4)
```

In particular every `pi`-block has size at most `r`.  There are only
finitely many admissible pairs `(pi,alpha)`, depending on `r` alone.

Fix one such pair.  Every nonzero outer continuation of an exact-kernel
suffix belongs to `L_D(alpha)` by Lemma 4.1.  Hence the desired completed
sum is unchanged if the outer word is restricted to this universal
language.  Its oriented mask is

```text
M_(pi,alpha;k,D)
 =K_(pi,k) tensor F_alpha tensor W_(D,alpha),        (5.5)
```

up to a permutation of address-axis tensor factors.  Here `F_alpha` is
the one-entry matrix selecting the fixed letter `alpha`, so

```text
||F_alpha||_1=1.                                    (5.6)
```

It is important that (5.5) is an identity of finite masks after fixing
`(pi,alpha)`.  The exact-kernel condition concerns only the inner `k`
digits, the separating-letter condition only the next digit, and the
coarse support language only the outer `D` digits.  They are independent
coordinate constraints and therefore form a Kronecker product.

Pair (3.4) with the single completed matrix `B~_d`.  Some coarser-kernel
terms in the Moebius sum no longer become injective at `alpha`; no support
zero is claimed for them.  They remain inside the fixed mask
`W_(D,alpha)` and are bounded directly by trace duality.  This is why no
filtered use of R-478 or R-485 occurs in the following estimate.

From (1.7), (3.5), (4.6), and (5.6), the normalized aggregate
`D_(d;pi,alpha,D)` satisfies

```text
|D_(d;pi,alpha,D)|
 <=C_(r,h) M_pi r^(-r)
      (D+1)^(q_r/2)gamma_r^D.                       (5.7)
```

The bound is uniform in `d`, `k`, and the actual lower suffix words.

### 5.1 The small-`D` bound

Estimate (5.7) is summable as `D->infinity`, but for fixed `D` it need not
tend to zero as `k->infinity`.  Here the licensed scalar collision theorem
is exactly sufficient.

For fixed `alpha` and `pi`, R-485 Proposition 2.1 gives, after the
normalization of the inner `k` axes,

```text
C_(r,h,alpha,pi) r^(-kappa_pi k),
kappa_pi=r-(|pi|+t_pi)/2>0,                         (5.8)
```

where `t_pi` is the number of `pi`-blocks of size `r`.  The estimate is
uniform in every frozen outer row parameter and in the corresponding
Koopman-translated bounded payloads.  Therefore, for each fixed outer
letter word, one may take all its licensed outer limits after (5.8).

For every fixed `D_0`, only finitely many `D<D_0`, outer words, `alpha`,
and `pi` occur.  Summing (5.8) over them gives

```text
sum_(D<D_0,pi,alpha)|D_(d;pi,alpha,D)|
 <=C_(r,h,D_0) r^(-kappa_* (d-D_0)),                (5.9)

kappa_*=min_(admissible pi)kappa_pi>0.              (5.10)
```

No boundary-letter mask is inserted into R-485: Proposition 2.1 is stated
for each fixed `alpha` and exact `pi`.  No outer-history Hilbert--Schmidt
budget is multiplied into (5.8); the outer collection is finite in (5.9).

---

## 6. Uniform summation over the first-separation length

Let `D_d^late` be the complete disjoint-address sum, decomposed by the
first-separation data `(D,pi,alpha)`.  The decomposition is disjoint before
any estimate.  For an integer `D_0>=1`, split it as

```text
D_d^late
 =sum_(D<D_0,pi,alpha)D_(d;pi,alpha,D)
  +sum_(D>=D_0,pi,alpha)D_(d;pi,alpha,D).            (6.1)
```

The first sum tends to zero as `d->infinity` by (5.9).  Since there are
only finitely many `(pi,alpha)`, (5.7) gives

```text
sup_d |sum_(D>=D_0,pi,alpha)D_(d;pi,alpha,D)|
 <=C_(r,h) sum_(D>=D_0)(D+1)^(q_r/2)gamma_r^D.      (6.2)
```

The right side tends to zero as `D_0->infinity`, because `gamma_r<1`.
Consequently, given `epsilon>0`, first choose `D_0` so that (6.2) is below
`epsilon/2`, and then choose `d` so that (5.9) is below `epsilon/2`.  This
proves

```text
D_d^late->0.                                        (6.3)
```

Every injective history has a first-separation length.  Thus (6.3) covers
the entire disjoint endpoint, including R-506's fixed separated-suffix
sector as a subfamily.  In the notation of (0.2),

```text
D_d->0.                                             (6.4)
```

The order of the two estimates is essential but entirely ordinary:
`D_0` is a deterministic cutoff in a finite sum, not a row-limit
parameter.  All transformation row limits were completed before the trace
pairing in (5.7), while (5.9) uses R-485 in its original licensed inner-to-
outer chronological direction.

---

## 7. Consequence for the R-457 pair-flat coefficient

Recall

```text
q_d=S_d^2-||h||_2^2,
K_d=Delta_(eta_(d+1))(q_d,...,q_d).                 (7.1)
```

R-457 gives the exact one-cell/two-cell decomposition

```text
K_d=Delta_(eta_(d+1))(q_d^(2),...,q_d^(2))
       +O_(r,h)(N_d^(-1/2)).                        (7.2)
```

R-478 makes every incidence sector with fewer than `2r` distinct source
addresses tend to zero.  The remaining `v=2r` sector is, up to the fixed
nonzero orientation and flat-vector normalization recorded in R-457 and
R-501, exactly `D_d`.  Equation (6.4) therefore proves

```text
K_d->0                                              (7.3)
```

for every bounded centered `h` and every target orientation, whenever the
least-order hierarchy has `r>=5`.

Equivalently, R-457's physical pair-flat statement

```text
<CalC_(a,d)z_d,z_d^(tensor(r-1))>->0                (7.4)
```

is established.  By R-457 equations (0.8), (1.5), and its lower-moment
ledger, this removes the sole new `(2,...,2)` forcing family and proves the
physical Gaussian moment theorem at degree `2r`.

What follows from that moment theorem in the global multiple-mixing
argument is governed by the hypotheses of R-438/R-446/R-457.  In
particular, this note neither asserts an unproved arity amplification nor
silently covers the separate `r=3,4` entry cases.

---

## 8. Proper-image letters and the exact cumulant survivor

For completeness, this section tests whether classical cumulant Moebius
identities could have removed the proper-image state of R-506 without the
nuclear argument.  They cannot; they isolate exactly the same balanced
two-transversal state.

Let `lambda` be an `r`-role probability law with product proper role
marginals.  In role `i`, let `X_(i,0),X_(i,1)` be centered, and put

```text
Q_i=X_(i,0)X_(i,1)-E[X_(i,0)X_(i,1)].              (8.1)
```

Every proper family of the `Q_i` is independent.  Hence

```text
E product_i Q_i=kappa_r(Q_0,...,Q_(r-1)).           (8.2)
```

The Leonov--Shiryaev product-cumulant formula, together with proper-role
productness, gives the exact identity

```text
kappa_r(Q_0,...,Q_(r-1))
 =kappa_(2r)(X_(i,epsilon):i<r,epsilon<2)
  +(1/2) sum_(epsilon in {0,1}^r)
       kappa_r(X_(0,epsilon_0),...,X_(r-1,epsilon_(r-1)))
       kappa_r(X_(0,1-epsilon_0),...,X_(r-1,1-epsilon_(r-1))). (8.3)
```

Indeed, a primitive cumulant block meeting between two and `r-1` roles is
zero because those roles have product law.  An indecomposable primitive
partition relative to the role-pair partition therefore has either one
block containing all `2r` variables, or two all-role blocks.  In the
second case both blocks must have size `r` and select complementary
transversals.  These are precisely the terms in (8.3).

At one licensed row, a nonconstant proper-image letter makes the full
`2r`-cumulant in (8.3) zero: its variables split between at least two and
fewer than `r` product slabs.  A two-transversal product in (8.3) can
survive only if each transversal is contained in one slab.  Thus the
letter has exactly two fibers, each of size `r`, and each fiber contains
one occurrence from every role.  This is exactly R-506's balanced
proper-image state `P`.  R-478's `r`-cell source dichotomy then requires
the two tail-address fibers to be coordinate-axis lines, again exactly as
in R-506 Proposition 2.3.

Thus cumulant inversion legally cancels all other proper-image letters at
their own row limit, without swapping two limits, but it does not cancel
`P`.  Moreover the sharp late-separation family may stay entirely in the
all-two state, so removing `P` alone would not close Section 6.

---

## 9. Multiscale entropy audit and why the nuclear step is new

Before (0.3), the best scalar combination has a genuine gap.  Let a first-
separation kernel have

```text
v=|pi|,       t=# full r-blocks,
kappa=r-(v+t)/2.                                    (9.1)
```

R-506's one-matrix Hilbert--Schmidt estimate and R-485's fixed-outer-word
estimate respectively have the exponential forms

```text
H_(d,ell,v)
 =poly(d) r^((1-r)d) r^(v ell/2)b_r^((d-ell)/2),    (9.2)

S_(d,ell,v,t)
 =poly(d) (b_r/r^r)^(d-ell) r^(-kappa ell).         (9.3)
```

For `v<=2r-3`, (9.2) decays for every `ell`.  For `v=2r-2`, the two
bounds can be split at a fixed linear fraction and together close the
whole family.  For `v=2r-1,t=0`, write

```text
a=log r,
h=log b_r,
delta=(2r-2)a-h>0,
A=h-ra.                                             (9.4)
```

Then (9.2) decays only when

```text
ell/d<tau=delta/(delta+a),                           (9.5)
```

whereas (9.3) decays only when

```text
ell/d>sigma=A/(A+a/2)                               (9.6)
```

when `A>0`.  The possible interval `tau<=ell/d<=sigma` is not removed by
partition monotonicity.  A one-pair equality partition can be reached
after two suffix digits and then remain unchanged for arbitrarily many
digits: each later digit assigns arbitrary labels to its `2r-1` blocks.
Thus the exact suffix count has exponential order

```text
(r^(ell-1))_(2r-1) asymp_r r^((2r-1)ell),           (9.7)
```

and there is no hidden multiscale entropy loss.

The trace-norm factorization in Sections 2--6 is strictly different from
multiplying (9.2) and (9.3).  It replaces the suffix support count in
(9.2) by the uniform normalized nuclear bound (3.5), while retaining the
outer square-root language entropy (4.6), all inside one mask paired with
one matrix.  This is why it closes the interval (9.5)--(9.6) without the
filtered estimate prohibited by R-495/R-505.

---

## 10. Quantifier, chronology, and circularity audit

1. All partitions are partitions of the fixed finite occurrence set `O`.
   Their number and all Moebius coefficients depend only on `r`.
2. The target/remote cut is fixed before forming a mask.  Lemma 2.1 holds
   in every target orientation, so no rerooting is performed inside a
   completed trace pairing.
3. The ordered lift (1.5) is one contraction at depth `d`; histories do
   not receive separate contractions or Hilbert--Schmidt budgets.
4. Equality-kernel restriction is handled by the exact identity (3.4),
   not by nuclear-norm monotonicity under a Schur multiplier.
5. Coarser Moebius terms may contain completed loops or overlapping role
   edges.  The ordered contraction is extended by zero on within-role
   loops and already contains overlapping nonloop edges, so every term is
   correctly typed.
6. The outer language is used only after the exact suffix `alpha psi` is
   injective.  For coarser Moebius terms it is merely a fixed mask; no
   automaton support zero is asserted or needed.
7. The small-fiber zeros defining `L_D(alpha)` are ordered identities from
   R-506.  They do not exchange the inner and outer row limits.
8. The large-`D` estimate is taken after all row limits.  The small-`D`
   estimate uses R-485 with fixed outer words and its certified uniformity
   in frozen outer parameters.
9. The split parameter `D_0` is a deterministic cutoff.  The proof first
   controls a convergent numerical tail, then lets `d` tend to infinity in
   finitely many licensed estimates.
10. Negative original times and normalization by a common shift do not
    enter the address-mask calculation.  Invertibility and the earlier
    ordered-grid construction retain them exactly.
11. No quantitative rate of mixing, entropy, rank, spectral, symbolic, or
    algebraic hypothesis is introduced.
12. The conclusion is the R-457 pair-flat vanishing statement for
    `r>=5`.  Lower arities and the final all-orders induction must be
    audited separately.

## 11. Registered status

The late-separation core left by R-506 is closed.  The decisive lemma is
the uniform normalized nuclear bound (3.5) for an exact suffix equality
kernel, combined with the summable outer-language trace norm (4.6).  The
full disjoint endpoint and hence the physical R-457 pair-flat coefficient
tend to zero for every `r>=5`.

Status: completed/registered; independently cross-audited against R-516
in Section 12.

---

## 12. Independent cross-audit of the stronger R-516 estimate

After Sections 1--11 were completed, R-516 supplied a stronger direct
common-tail estimate.  It leaves every outer digit unrestricted, chooses a
target role disjoint from the collision pair, and imposes exactness of the
tail kernel by a bounded Schur multiplier.  The following audit checks the
three points at which that improvement could have failed.

### 12.1 Crossing equality blocks are contractive Schur idempotents

Fix a partition `rho` of the quotient blocks of a suffix kernel.  In the
target/remote matrix cut, first impose all equalities involving only row
coordinates and all equalities involving only column coordinates; these
are left and right diagonal projections.  For every block of `rho` meeting
both sides, record its common complete suffix word.  The remaining support
has the form

```text
disjoint union_z R_z times C_z,                     (12.1)
```

where the row sets `R_z` are pairwise disjoint and the column sets `C_z`
are pairwise disjoint.  Schur multiplication by (12.1) is the block-
diagonal conditional expectation

```text
X |->sum_z P_(R_z) X P_(C_z).                       (12.2)
```

It is contractive on operator norm and, by duality, on trace norm.  Thus
every equality selector in the quotient partition-lattice expansion has
Schur norm one.  Since

```text
sum_(rho in Pi_v)|mu(hat 0,rho)|=v!,                (12.3)
```

the exact-kernel multiplier has trace-class norm at most `v!`, uniformly
in the suffix length.  This verifies R-516 Lemma 4.1; it is a special
equivalence-relation Schur multiplier, not an arbitrary zero-one mask.

### 12.2 Ordered edges and loops

R-516 uses exactly the ordered lift (1.4)--(1.6).  The final mask has an
exact lower kernel `pi` and a separating digit injective on every
`pi`-block.  Hence its complete suffix addresses are all distinct, so in
particular every physical role pair is a nonloop before trace duality is
applied.  During the trace-norm estimate the larger unfiltered equality
mask may contain loops; this is harmless because it is an estimate of the
finite mask itself, while `B~_d` is already extended by zero on loop and
antisymmetric subspaces.  No coefficient is retyped as an entry of a
different cochannel.

### 12.3 Unrestricted outer digits really cost one

In one target cut, the normalized one-digit unrestricted mask is the
rank-one all-one matrix from `r^2` row labels to `r^(2r-2)` column labels.
Its trace norm is

```text
r^(-r)sqrt(r^2)sqrt(r^(2r-2))=1.                   (12.4)
```

Therefore `D` unrestricted outer address digits give the literal
Kronecker factor `J_r^(tensor D)` of trace norm one.  These are address
coordinates in a mask paired against the single already completed
depth-`d` matrix; writing (12.4) does not exchange or multiply weak
operator limits.

If the collision pair is placed wholly on the remote side, one common
tail digit is a column-only selector and has normalized trace norm
`r^(-1/2)`, while the one separating digit has norm
`sqrt(1-r^(-1))`.  Combining these facts with (12.3) proves R-516's
stronger bound

```text
|D_(d,ell,c)|
 <=2^(r/2)(2r-1)!sqrt(1-r^(-1))||h||_2^(2r)
      r^(-(ell-1)/2).                               (12.5)
```

The arbitrary-partition orientation count in R-516 also checks: if
`q=2r-|pi|` and `c_a(pi)` counts crossing blocks in target cut `a`, then

```text
sum_a c_a(pi)<=2q.                                  (12.6)
```

For some `a`, `c_a(pi)<=floor(2q/r)<=q-1`, and Lemma 2.1 gives the exact
normalized common-digit norm

```text
r^(-(q-c_a(pi))/2)<=r^(-1/2).                      (12.7)
```

Thus no flaw was found in R-516.  It is stronger than the two-scale outer-
language argument of Sections 4--6: R-516 directly supplies decay from a
long common suffix, while R-511 supplies an independent closure by
combining a summable outer-language mask with R-485 on bounded outer
length.

Both results close exactly the R-457/R-478 quadratic pair endpoint and
prove `K_d->0` in the marked hierarchy for `r>=5`.  Neither result, by
itself, proves the low-arity amplification or the final all-orders
induction of Rokhlin's conjecture.
