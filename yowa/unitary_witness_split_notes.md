# R-090: unit-modulus witness extensions and complementary block splits

## 0. Verdict

A least failed mixing order can be put in a genuine unit-modulus normal form
after a harmless memoryless extension.  This part of the route is exact.

Let `T` mix at every order below `r>=3` and suppose that fixed bounded
centered witnesses `f_0,...,f_(r-1)` retain a nonzero correlation along a
pairwise-separated `r`-tuple sequence.  Normalize

```text
g_i=f_i/||f_i||_infinity.                              (0.1)
```

On the product of `T` with an independent Bernoulli shift there are fixed
centered observables `u_i` satisfying

```text
|u_i|=1,                 E(u_i | X)=g_i.               (0.2)
```

For real witnesses the `u_i` can be genuine signs.  Distinct orbit sites use
independent fiber coordinates, so the extended `r`-correlation is exactly
the original one divided by `product_i ||f_i||_infinity`.  The product
extension retains every mixing order below `r`.  Thus a hypothetical least
counterexample always has a least counterexample extension with centered
unit-modulus witnesses.

Unit modulus makes a complementary block split Hilbert-normalized.  After
putting one tuple role at time zero, split the roles as

```text
I disjoint_union J={0,...,r-1},       0 in I,           (0.3)
```

and let `a_m` be the conjugate of the `I`-block and `b_m` the `J`-block.
Then

```text
||a_m||_2=||b_m||_2=1,
<a_m,b_m> -> delta!=0.                                  (0.4)
```

For two different rows the common time-zero phase cancels from the
`a`-self-Gram.  If `a=|I|`, the two self-Grams have exactly

```text
2(a-1)        and        2(r-a)                         (0.5)
```

moving sites.  Therefore:

- if `r=2s+1`, the unique balanced choice `a=s+1` leaves `r-1` sites in
  each self-Gram.  Lower-order mixing directly makes both block sequences
  asymptotically orthonormal on collision-free rows;
- if `r=2s`, no split makes both counts smaller than `r`.  With
  `a=s`, the counts are `r-2` and `r`; with `a=s+1` they are reversed.
  The surviving self-Gram is an exact order-`r` correlation.

This parity distinction does not produce a contradiction.  For either
parity the two balanced block sequences are weakly null by lower-order
mixing.  A joint gliding-hump selection therefore gives synthesis maps
`A,B:ell^2->L^2` with

```text
A*A=I+S_A,        B*B=I+S_B,
A*B=delta I+S,                         S_A,S_B,S in S_1. (0.6)
```

After Gram normalization the cross compression remains `delta I+compact`,
a Fredholm operator of index zero.  Bessel bounds, finite Gram
determinants, alternating cycles, and a second independent phase layer all
permit this configuration.  Indeed a Bernoulli shift has centered
unit-modulus fixed observables `A_0,B_0` whose orbit sequences satisfy

```text
<U^(q_m)A_0,U^(q_n)A_0>=1_(m=n),
<U^(q_m)B_0,U^(q_n)B_0>=1_(m=n),
<U^(q_m)A_0,U^(q_n)B_0>=delta 1_(m=n).                 (0.7)
```

For `delta!=0`, rescaling the second sequence even gives a literal pair of
biorthogonal orbit-derived sequences.  A second Haar-parity model realizes
the same block geometry while every proper role marginal is product.

Consequently the unit-modulus reduction and the odd-order self-Gram lemma
are genuine, but the route is blocked at an origin-sensitive step: one
would have to turn the diagonal constant-angle pairing in (0.4) into a
nonzero correlation involving fewer than `r` orbit clusters, or prove a
multiplicative compression identity unavailable in the Bernoulli models.
That step would already eliminate a least failed order.

Throughout,

```text
<v,w>=integral conjugate(v)w dmu,       Uf=f o T.       (0.8)
```

## 1. Least-order input

Assume that an invertible probability-preserving transformation `T` is
mixing of orders `2,...,r-1`, but not of order `r`.  The standard centered
expansion at a least failed order supplies fixed functions

```text
f_i in L^infinity(X),       integral f_i dmu=0,
0< M_i=||f_i||_infinity<infinity,          0<=i<r,       (1.1)
```

and time rows `n(m)=(n_0(m),...,n_(r-1)(m))` such that

```text
D_m=min_(i!=j)|n_i(m)-n_j(m)| ->infinity,               (1.2)

c_m=integral product_(i=0)^(r-1) U^(n_i(m))f_i dmu
       ->c!=0.                                           (1.3)
```

Every `M_i` is positive because otherwise (1.3) vanishes.  Set

```text
g_i=f_i/M_i,          ||g_i||_infinity<=1,
delta=c/product_i M_i.                                  (1.4)
```

Then `0<|delta|<=1`.  Multiplying one witness by a fixed unit scalar makes
`delta` positive real if desired.

A common translation of every time in a row leaves (1.3) unchanged.  After
passing through one of the finitely many order types and permuting the roles
with their witnesses, we may write

```text
0=t_0(m)<t_1(m)<...<t_(r-1)(m),
min_i(t_(i+1)(m)-t_i(m))->infinity.                     (1.5)
```

This does not assume the original times were positive.  It is only a common
row translation followed by a fixed role permutation.

## 2. Exact memoryless phase extension

### 2.1 A unit-circle variable with prescribed conditional mean

For `z` in the closed unit disk put

```text
e(z)=z/|z| if z!=0,             e(0)=1,                 (2.1)

Phi(z,s)= e(z)       if 0<=s<=(1+|z|)/2,
          -e(z)      if (1+|z|)/2<s<=1.                 (2.2)
```

This is measurable and satisfies

```text
|Phi(z,s)|=1,
integral_0^1 Phi(z,s) ds=z.                             (2.3)
```

If `z` is real, `Phi(z,s)` takes values in `{1,-1}`.  Thus the complex
construction is a phase version of the usual conditionally biased
Rademacher sign.

### 2.2 Construction and exact correlation identity

Let

```text
Omega=([0,1]^r)^Z                                      (2.4)
```

with product Lebesgue measure, and let `sigma` be its Bernoulli shift.
Write `omega_(n,i)` for component `i` at coordinate `n`, choosing the shift
orientation so that `omega_(0,i) o sigma^n=omega_(n,i)`.  On

```text
(X_tilde,mu_tilde,S)=(X x Omega, mu x nu, T x sigma)    (2.5)
```

define the fixed observables

```text
u_i(x,omega)=Phi(g_i(x),omega_(0,i)).                   (2.6)
```

They obey

```text
|u_i|=1,
E(u_i | X)=g_i,
integral u_i dmu_tilde=integral g_i dmu=0.              (2.7)
```

More generally, take finitely many distinct marked sites `(q_l,i_l)` and
exponents `epsilon_l` in `{1,-1}`, where exponent `-1` denotes complex
conjugation.  Conditional independence of the Bernoulli coordinates gives

```text
E_Omega product_l (U_tilde^(q_l)u_(i_l))^(epsilon_l)
 =product_l (U^(q_l)g_(i_l))^(epsilon_l).               (2.8)
```

If the same marked site occurs once with each exponent, its two phase
factors cancel exactly before (2.8) is applied.  Role-indexed fiber
coordinates make (2.8) valid even when two different roles happen to use
the same integer time.

Applying (2.8) to one row yields the exact identity

```text
integral product_i U_tilde^(n_i(m))u_i dmu_tilde
 =integral product_i U^(n_i(m))g_i dmu
 =c_m/product_i M_i ->delta!=0.                         (2.9)
```

Thus the new witnesses are fixed, centered, and unit modulus; no limiting
or approximation argument occurs in the lift.

### 2.3 Lower mixing orders are preserved

The extension `S=T x sigma` is mixing of every order below `r`.  For
completeness, first test an order-`k` correlation on finite sums of tensor
cylinders

```text
F_j(x,omega)=a_j(x)b_j(omega).                          (2.10)
```

When the `k` time sites separate, the finite coordinate supports of the
shifted Bernoulli cylinders are eventually disjoint.  Their correlation
then factors exactly.  The base correlation factors by order-`k` mixing of
`T`.  Finite sums and bounded approximation prove the assertion for
arbitrary bounded observables.  Equivalently, this is the standard fact that
the product of two order-`k` mixing transformations is order-`k` mixing;
the Bernoulli shift mixes at every finite order.

Consequently `S` has the same least failed order `r`: all smaller orders
mix, while (2.9) witnesses failure at `r`.

## 3. Collision-free row thinning

It is useful to remove accidental coincidences between different selected
rows.  From (1.5) choose row indices recursively so that

```text
min_i(t_(i+1)(m_k)-t_i(m_k))>=k,
t_1(m_k)>t_(r-1)(m_(k-1))+k.                           (3.1)
```

The second demand is possible because `t_1(m)->infinity`.  After relabeling,
all nonzero times belonging to two distinct selected rows are separated by
a quantity tending to infinity with the smaller row label.  The only time
shared by every row is the normalized anchor `t_0(m)=0`.

This geometric thinning preserves (2.9).  It uses no mixing rate: at each
stage only a finite previous maximum is avoided.  It will let the number of
sites in each cross-row Gram coefficient be read literally.

## 4. Complementary normalized blocks and exact Gram formulas

Choose a nontrivial split

```text
I disjoint_union J={0,...,r-1},
0 in I,             I\{0}!=empty,             J!=empty. (4.1)
```

Put

```text
X_m=product_(i in I) U_tilde^(t_i(m))u_i,
Y_m=product_(j in J) U_tilde^(t_j(m))u_j,

a_m=conjugate(X_m),                 b_m=Y_m.            (4.2)
```

Unit modulus gives exact normalization, and the bad row becomes a diagonal
cross pairing:

```text
||a_m||_2=||b_m||_2=1,
<a_m,b_m>=integral X_mY_m dmu_tilde ->delta.            (4.3)
```

For two distinct collision-free rows `m,n`, integrate out the phase fiber.
The common anchor phase cancels from the first self-Gram:

```text
<a_m,a_n>
 =integral_X
    product_(i in I\{0}) U^(t_i(m))g_i
    product_(i in I\{0}) U^(t_i(n))conjugate(g_i) dmu,  (4.4)

<b_m,b_n>
 =integral_X
    product_(j in J) U^(t_j(m))conjugate(g_j)
    product_(j in J) U^(t_j(n))g_j dmu,                 (4.5)

<a_m,b_n>
 =integral_X
    product_(i in I) U^(t_i(m))g_i
    product_(j in J) U^(t_j(n))g_j dmu.                 (4.6)
```

Formula (4.4), rather than a heuristic use of `|u_0|=1`, is the exact
anchor-cancellation gain.  If rows have additional coincidences for the same
role, each coincident phase/conjugate pair cancels in the same way; (3.1)
removes all such coincidences except the anchor.

The cross coefficient (4.6) has all `r` roles.  At `m=n` it is the original
bad row.  At `m!=n` it is a hybrid `r`-site row, and lower-order mixing does
not control its joint two-index limit.

Each block mean nevertheless tends to zero:

```text
integral a_m dmu_tilde ->0,          integral b_m dmu_tilde ->0, (4.7)
```

because each block is a proper nonempty coalition of pairwise-separated
centered roles.

## 5. Exact odd/even cluster classification

Write

```text
a=|I|,                   |J|=r-a.                      (5.1)
```

On the collision-free thinning, (4.4) and (4.5) contain respectively

```text
N_I=2(a-1),                    N_J=2(r-a)               (5.2)
```

pairwise-separated centered factors.  Lower-order mixing reaches both
self-Grams exactly when

```text
2(a-1)<r,                      2(r-a)<r.                (5.3)
```

### 5.1 Odd order

Let `r=2s+1`.  The unique integer solution of (5.3) is

```text
|I|=s+1,                   |J|=s.                       (5.4)
```

Both counts in (5.2) equal `2s=r-1`.  Therefore mixing of order `r-1`
gives, as distinct selected row indices tend to infinity,

```text
<a_m,a_n>->0,               <b_m,b_n>->0
       as min(m,n)->infinity, m!=n.                     (5.5)
```

Together with the exact unit norms, both sequences are asymptotically
orthonormal.  This is the strongest direct payoff of the fixed-anchor
cancellation.

### 5.2 Even order

Let `r=2s`.  The two inequalities in (5.3) require simultaneously

```text
a<=s                         and                         a>s, (5.6)
```

which is impossible.  The two nearest splits are

| split | `N_I` | `N_J` |
|---|---:|---:|
| `|I|=s`, `|J|=s` | `r-2` | `r` |
| `|I|=s+1`, `|J|=s-1` | `r` | `r-2` |

Thus one family is directly asymptotically orthonormal and the other has an
uncontrolled exact order-`r` self-Gram.  More unbalanced splits only raise
one of the counts.  Unit modulus cancels the one common normalized anchor;
there is no second common tuple site available to cancel in the other
block.

This is a cluster-count obstruction, not evidence that the uncontrolled
self-Gram is nonzero.  The next section shows that it can still be made
small on a recursively chosen subdiagonal.

### 5.3 Separate block origins move the diagonal pairing

There is a tempting but invalid way to claim a second cancellation.  Choose
one role `j_* in J`, put `beta_m=t_(j_*)(m)`, and normalize the second block
at its own anchor:

```text
Yhat_m=U_tilde^(-beta_m)Y_m.                            (5.7)
```

After a further collision-free thinning of the relative offsets, its
self-Gram cancels the fixed `j_*` phase and has only `2(|J|-1)` moving
sites.  In even order, separately anchoring the two balanced blocks
therefore makes both *normalized* self-Grams subcritical.
But the bad row is no longer their fixed diagonal pairing.  The exact
identity is

```text
<a_m,U_tilde^(beta_m)Yhat_m>=<a_m,b_m>=c_m.             (5.8)
```

The paired vector `U_tilde^(beta_m)Yhat_m` is precisely the original
`b_m`, whose cross-row self-Gram has the order-`r` count in (5.2).  Dropping
the moving translate in (5.8) drops the known lower bound.  Thus two
separate origins may make two unpaired families look orthonormal, but one
common origin is forced by the constant-angle/Fredholm formulation.

## 6. Weak-null thinning and the constant-angle Fredholm corner

### Lemma 6.1 (both balanced blocks are weakly null)

Assume

```text
2<=|I|<=r-1,                  1<=|J|<=r-2.              (6.1)
```

Then `a_m->0` and `b_m->0` weakly in `L^2(X_tilde)`.

**Proof.**  Test first against a fixed bounded cylinder `h`.  For `a_m`,
combine `h` and the time-zero factor `conjugate(u_0)` into one fixed
observable.  The other `|I|-1` roles separate, so the correlation has
`|I|<=r-1` clusters and factors by lower-order mixing; a centered moving
role makes the limit zero.  For `b_m`, the fixed test plus the `|J|` moving
roles gives `|J|+1<=r-1` clusters and the same conclusion.  Density of
bounded cylinders in `L^2`, together with the unit norms, completes the
proof.  QED.

The odd split (5.4) and the even balanced split `|I|=|J|=s` satisfy (6.1).
Thus both sequences are weakly null for every `r>=3`, even though the even
self-Gram is not uniformly controlled when both row indices move together.

### Proposition 6.2 (simultaneous trace-class selection)

There is a common subsequence, still denoted by `m`, whose synthesis maps

```text
A e_m=a_m,                       B e_m=b_m               (6.2)
```

satisfy

```text
A*A=I+S_A,              B*B=I+S_B,
A*B=delta I+S_C,             S_A,S_B,S_C in S_1.        (6.3)
```

The trace norms of `S_A,S_B` may be made smaller than any prescribed
positive constant, and the subsequence may retain all geometric demands in
(3.1).

**Proof.**  First pass far enough that the diagonal numbers
`c_m=<a_m,b_m>` converge to `delta`, and choose the new indices so that

```text
sum_m |c_m-delta|<infinity.                             (6.4)
```

At stage `k`, weak nullity of both sequences permits the new original index
to satisfy, for every earlier selected `l<k`,

```text
|<a_l,a_k>|+|<b_l,b_k>|+|<a_l,b_k>|+|<b_l,a_k>|
 <=epsilon 2^(-k-l).                                   (6.5)
```

Only finitely many fixed tests occur at that stage, and the next index can
also obey (3.1).  All off-diagonal entries in the three matrices are now
absolutely summable.  A matrix with summable absolute entries is trace
class, being the absolutely convergent nuclear sum of its matrix units.
The diagonal errors in the cross matrix are summable by (6.4).  Shrinking
`epsilon` gives the final norm assertion.  QED.

Choose the self-Gram errors with operator norm below `1/2` and set

```text
V=A(A*A)^(-1/2),                  W=B(B*B)^(-1/2).       (6.6)
```

Then `V,W` are isometries and trace-class ideal calculus gives

```text
V*W=delta I+K,                         K in S_1.         (6.7)
```

Since `delta!=0`, this cross compression is Fredholm of index zero.  By
starting farther out and making the summable errors small relative to
`|delta|`, it may be made invertible.  Its inverse can manufacture an exact
dual sequence inside the closed span of the `b_m`, but those linear
combinations are no longer literal individual orbit blocks.

The conclusion (6.7) holds in even order as well as odd order.  The even
parity gap says that (6.5) cannot be obtained for all late pairs by simply
applying a lower mixing order to (4.5); the one-index-at-a-time weak-null
selection still obtains it on a subdiagonal.

## 7. Why the Hilbert and phase amplifications do not close

### 7.1 Bessel and determinant ledgers

For exact orthonormal sequences, Bessel says for each fixed `n`

```text
sum_m |<a_m,b_n>|^2<=1.                                (7.1)
```

One diagonal entry of size `|delta|<=1` is fully compatible with this
bound.  It is important that the tested vector `b_n` changes with `n`; one
cannot sum the diagonal entries using Bessel against one fixed vector.

The ideal constant-angle finite Gram matrix is

```text
G_N=[[I_N, delta I_N],[conjugate(delta) I_N,I_N]].      (7.2)
```

Its eigenvalues are `1+|delta|` and `1-|delta|`, each with multiplicity
`N`, and

```text
det G_N=(1-|delta|^2)^N>=0.                            (7.3)
```

At `|delta|=1` the two families coincide up to phase; for
`0<|delta|<1` they span subspaces at a constant nonzero principal angle.
Neither case violates Gram positivity.  Trace-class perturbations in (6.3)
do not change this conclusion.

### 7.2 Fredholm leakage and cycles

Two isometries with constant-angle cross compression may be written in an
abstract Hilbert space as

```text
W=delta V+sqrt(1-|delta|^2) Z,                          (7.4)
```

after a harmless phase convention, where `Z` is an isometry with range
orthogonal to that of `V`.  The missing-range term is then

```text
V*(I-WW*)V=(1-|delta|^2)I.                              (7.5)
```

It is noncompact.  Thus multiplying compressed corners is not the same as
compressing a product, even though all primitive witnesses have modulus
one.  Any Calkin-multiplicativity assertion which deleted (7.5) would be an
additional theorem, not a consequence of `u_i conjugate(u_i)=1`.

Write `C_N=(<a_i,b_j>)_(i,j<=N)`.  Alternating cycle traces are equally
consistent:

```text
Tr((C_N* C_N)^k) approximately N |delta|^(2k).          (7.6)
```

Expanding one off-diagonal cross entry uses the hybrid `r`-site expression
(4.6).  Products of such entries are correlations
on product systems or higher-site correlations on the original system;
they do not become one fixed correlation with fewer than `r` clusters.
The diagonal cycles alone already account for (7.6), so no nonzero
off-diagonal cycle is forced.

There is a related pointwise cycle identity, but it raises rather than
lowers the order.  In the real-sign version put `Q_(mn)=X_mY_n`.  For a
cyclic list `m_(k+1)=m_1`, commutativity gives

```text
product_(j=1)^k Q_(m_j,m_(j+1))
 =product_(j=1)^k X_(m_j)Y_(m_j).                      (7.7)
```

If `k` is even, the common anchor sign cancels and the right side has
`k(r-1)` moving sites; if `k` is odd it also has the one anchor site.  For
every `k>=2` this is at least `2r-2>=r`.  Moreover a determinant contains
products of the scalar integrals `integral Q_(mn)`, not the integral of the
pointwise product in (7.7).  Hence neither version is a lower-order
correlation identity.

### 7.3 A second memoryless phase layer only rescales

Add independent unit phases `zeta_(n,i)` with

```text
E zeta_(n,i)=alpha_i                                   (7.8)
```

and replace `u_i` by `u_i zeta_(0,i)`.  For separated full rows the bad
coefficient becomes

```text
delta'=(product_i alpha_i)delta.                        (7.9)
```

For collision-free distinct rows, the two self-Grams are multiplied by

```text
product_(i in I\{0}) |alpha_i|^2,
product_(j in J) |alpha_j|^2,                          (7.10)
```

respectively; the anchor phase still cancels exactly.  Preserving a nonzero
bad coefficient in (7.9) requires every `alpha_i` to be nonzero, so (7.10)
cannot annihilate the uncontrolled even self-Gram.  Taking one
`alpha_i=0` kills that Gram only by killing the original defect as well.

The same ledger holds if the role phases inside one Bernoulli alphabet are
jointly distributed.  Separated tuple roles use different time coordinates,
so only their one-role means `alpha_i` enter (7.9).  Within-coordinate phase
synergy is never sampled by a separated row.  Allowing the phase means to
depend on the base point merely replaces `g_i` by new fixed functions
`g_i alpha_i(x)` in the same `r`-site formulas; it supplies no order
reduction without an additional defect-specific identity.

One may formally attach a common random phase to the pair `(a_m,b_m)` for
each row label `m`, preserving the diagonal pairing while averaging other
entries.  Such row labels are not values of one fixed memoryless observable
at the separated tuple sites.  Installing them coherently is a new
nonlocal extension with the bad schedule built into it, not a second
Bernoulli phase layer.

## 8. Exact adversarial models

### 8.1 Constant-angle orbit sequences in an all-orders mixing system

Fix any `delta` in the closed unit disk.  Let `Z` be Haar-uniform on the
unit circle and let `R` be an independent unit phase with

```text
E R=delta.                                              (8.1)
```

Such an `R` is supplied by (2.2).  Put

```text
A_0=Z,                       B_0=ZR.                    (8.2)
```

Both are centered and unit modulus, while

```text
<A_0,B_0>=E(conjugate(Z)ZR)=delta.                      (8.3)
```

Take independent copies `(Z_n,R_n)` over `n in Z` and the Bernoulli shift.
For any distinct integers `q_m`, literal orbits of the two fixed observables
satisfy

```text
<U^(q_m)A_0,U^(q_n)A_0>=1_(m=n),
<U^(q_m)B_0,U^(q_n)B_0>=1_(m=n),
<U^(q_m)A_0,U^(q_n)B_0>=delta 1_(m=n).                 (8.4)
```

The ambient transformation is mixing of all orders.  If `delta!=0`, the
fixed observable `B_0/delta` makes the two orbit sequences exactly
biorthogonal.  Thus even literal one-orbit provenance, weak nullity, unit
modulus before rescaling, exact Riesz bounds, and an invertible Fredholm
cross compression coexist.

This model does not claim that `A_0,B_0` are complementary products along a
bad separated `r`-row.  It proves that every argument using only the Hilbert
output (6.7) is exhausted.

### 8.2 A pure `r`-way phase law with all proper marginals product

There is also a role-level algebraic adversary.  At one Bernoulli coordinate
choose independent Haar phases

```text
H_0,...,H_(r-2)                                        (8.5)
```

and an independent unit phase `R` with mean `delta`.  Set

```text
H_(r-1)=R conjugate(product_(i=0)^(r-2) H_i).           (8.6)
```

Then

```text
product_(i=0)^(r-1) H_i=R,
E product_i H_i=delta.                                  (8.7)
```

Every proper subfamily of the `H_i` is a family of independent Haar phases.
Indeed, if the last role is absent this is immediate; if it is present,
at least one omitted independent Haar factor randomizes it independently of
all retained roles.

For any proper split `I,J`, the block variables

```text
A=conjugate(product_(i in I)H_i),
B=product_(j in J)H_j                                  (8.8)
```

are centered unit phases with `<A,B>=delta`.  Put iid copies of the entire
role vector at the coordinates of a Bernoulli shift.  The orbit sequences
of the fixed block observables again have the exact constant-angle Gram
matrix (8.4), while all proper role laws are product.

The roles in this model are components at one Bernoulli coordinate, not one
fixed scalar process sampled at a separated time row.  That deliberately
missing separated-time origin is precisely the information a successful
proof must exploit.  Positivity, unit modulus, all proper marginal laws,
determinants, and orbit-derived block sequences do not encode it.

## 9. Exact scope and reopening condition

The fully established conclusions are:

1. every least failed order has a product Bernoulli extension with fixed
   centered unit-modulus witnesses and the same least failed order;
2. complementary products are exactly normalized, and their self- and
   cross-Grams are given by (4.4)--(4.6);
3. odd `r` has a unique balanced split for which anchor cancellation lowers
   both full two-row self-Grams to order `r-1`;
4. even `r` necessarily leaves one order-`r` self-Gram, but weak-null
   gliding-hump selection still gives the trace-class constant-angle corner
   (6.7) in every parity;
5. Bessel, Fredholm, determinant, cycle, and independent second-phase
   arguments do not turn that corner into a forbidden lower-order
   coefficient.

The phase extension adds Bernoulli entropy, but this causes no logical loss:
the original system is a factor, all lower mixing orders are preserved, and
the bad correlation is copied exactly.  The observables and phase decoder
are fixed once and for all; no row-dependent approximation is used.

This family overlaps R-078 at the trace-class/Fredholm selection and R-080
at the weak-null block duality.  Its new content is the unconditional
memoryless unit-modulus reduction, the anchor-included constant-angle split,
and the exact parity classification (5.2)--(5.6).  Including the anchor in
one block moves the Fredholm scalar to the identity cross corner; the
constant-angle models show why this does not supply the multiplicativity
missing in R-078.

A reopening must prove an identity special to **complementary products of
one separated bad orbit row** which is false for the models in Section 8.
Examples would be a fixed shift or fixed multiplier transferring the
diagonal `delta I` to a nonzero off-diagonal coefficient with fewer than
`r` clusters, or a reducing/multiplicative compression theorem eliminating
the leakage (7.5).  Either conclusion combines with lower-order mixing to
kill the original defect and is therefore theorem-strength.

The unit-modulus split route is blocked at that origin-sensitive step.
