# R-368 — Exterior determinants of a pure-top response and the unchanged-arity barrier

## 0. Outcome

Fix a least possibly failed order

```text
r=s+1>=3
```

and a nonproduct proper-product off-diagonal cluster `lambda`.  Let

```text
C:H=L2_0(mu) -> H^(tensor s)                         (0.1)
```

be one nonzero target-to-complement top cochannel.  This note tests whether
finite exterior powers, determinants, or alternating replicas can turn the
top defect into a positive two-point coefficient controlled by ordinary
mixing.

The exact conclusions are as follows.

1. The exterior construction itself is completely valid.  For every
   `k>=1`,

   ```text
   <wedge^k C(f_1 wedge ... wedge f_k),
          g_1 wedge ... wedge g_k>
     =det(<Cf_a,g_b>)_(a,b),                          (0.2)

   ||wedge^k C(f_1 wedge ... wedge f_k)||^2
     =det(<C^*C f_a,f_b>)_(a,b).                      (0.3)
   ```

   Since `C` intertwines a mixing Koopman representation, every nonzero
   `C` has infinite rank.  Hence fixed bounded `f_1,...,f_k` can be chosen
   so that (0.3) is positive for every finite `k`.
2. This positive determinant is still a zero-parameter Gram energy.  Its
   determinant expansion is a finite sum of products of full order-`r`
   correlations.  With independent source copies it is an order-`r`
   correlation for the product transformation `T^k`.  Replacing those
   copies by one scalar source is not the same identity: a collision-free
   different-row candidate moment has `1+ks` sites after common-anchor
   normalization (or `kr` sites after separately shifting the `k` batches).
   Antisymmetric signs cancel summands, not physical time sites.
3. Andreief gives a positive integral representation, but the two ways of
   supplying replicas have opposite defects.  Independent copies retain
   order `r`.  Conditional replicas sharing one anchor have iid columns,
   and the conditional expectation of every alternating determinant is
   exactly zero for `k>=2`.  Squaring the determinant gives a conditional
   covariance Gram which is already positive for a product channel and no
   longer isolates the response mean.
4. Different graph rows give the exponent table

   ```text
   E_(a,i)=p_i(m_a).                                  (0.4)
   ```

   One off-diagonal row of `T^k` would require

   ```text
   E_(a,i)=b_a+n_i.                                   (0.5)
   ```

   Thus all normalized row shapes must agree across replicas.  An arbitrary
   separated bad sequence need not contain two such rows.  Same-row copies
   do satisfy (0.5), but then the determinant is simply another order-`r`
   statistic for `T^k`.
5. The genuine R-109 hierarchy propagates exterior minors exactly through
   its face embeddings.  Orthogonal face copies can manufacture nonzero
   wedges even from one response direction.  Their finite exponent table is

   ```text
   E_(a,i)=p_a(M)+p_i(m)                              (0.6)
   ```

   at depth two.  After rebasing it has the right algebraic rank-one form,
   but its source copies have the moving graph law
   `(T^(p_a(M))x)_a`, not `mu^k`.  Replacing that law by product against the
   inner moving row exchanges the outer and inner graph limits.
6. Noisy parity gives both sharp endpoint stresses.  At one letter its
   response has rank one, so every nontrivial exterior power vanishes.  In
   the stationary process lift,

   ```text
   C chi_A=rho^|A| chi_A^(tensor s),                  (0.7)
   ```

   so every exterior power is nonzero and its Gram determinant is explicit,
   while every proper role-process family is product.  For an `r by r`
   matrix of independent noisy-parity columns,

   ```text
   E det X=0,
   E |det X|^2=r!,                                    (0.8)
   ```

   independent of `rho`.  Alternation erases the top parameter and its
   positive square measures only the pairwise-product baseline.
7. Hard tensor-code channels have arbitrarily many orthogonal character
   responses and exterior determinant one, while every two-cell marginal
   remains product.  They satisfy the static face/channel identities at all
   depths.  Thus a large nonzero determinant does not imply a lower-order
   spatial factor or coefficient.
8. Every fixed finite determinant chart can occur inside an actual
   all-orders-mixing finite-state Markov system.  The noisy recurrence gives
   an exact translated top check at any one prescribed shape; the finite
   Gibbs/Markov inverse-function construction realizes any sufficiently
   small finite list of determinant word moments.  The system and chart
   change when the determinant table grows.

The first universal mismatch is therefore not a missing determinant
identity: (0.2)--(0.3) are exact.  It is that exteriorization preserves the
number of role blocks.  The only mechanisms which appear to lower it use
conditional replicas, for which the alternating mean is zero, or different
row shapes, for which the product-power exponent table and source law are
wrong.  No limits below are exchanged and no moving basis is inserted into
mixing.

---

## 1. Pure-top response and exterior identities

Let every proper role marginal of `lambda` be the corresponding product.
For bounded centered tests define

```text
<Cf,g_1 tensor ... tensor g_s>
 =int f(x_0) product_(i=1)^s g_i(x_i) dlambda.        (1.1)
```

The range lies in the top Hoeffding sector `H^(tensor s)`.  Diagonal
`T`-invariance gives

```text
CU=U^(tensor s)C.                                    (1.2)
```

Write

```text
P=C^*C.                                              (1.3)
```

Then `P` is a positive contraction commuting with `U`.  Nonproductness of
the pure-top joining means that some orientation has `C!=0`; fix it.

For a Hilbert space `K`, use the normalization

```text
<x_1 wedge ... wedge x_k,
 y_1 wedge ... wedge y_k>
 =det(<x_a,y_b>)_(a,b).                              (1.4)
```

### Proposition 1.1 (exterior response ledger)

For every `k>=1`,

```text
(wedge^k C)(f_1 wedge ... wedge f_k)
 =Cf_1 wedge ... wedge Cf_k,                         (1.5)

(wedge^k C)^*(wedge^k C)=wedge^k(C^*C),              (1.6)

<wedge^k C F,G>=det(<Cf_a,g_b>),                     (1.7)

||wedge^k C F||^2=det(<Pf_a,f_b>)>=0.                (1.8)
```

Moreover `wedge^k C` intertwines `wedge^k U` with
`wedge^k(U^(tensor s))`.

#### Proof

Equations (1.5) and (1.7) are the definition of the exterior functor and
the inner product (1.4).  Applying (1.4) twice gives

```text
<wedge^k C F,wedge^k C F'>
 =det(<C^*C f_a,f'_b>),                              (1.9)
```

which proves (1.6)--(1.8).  Exteriorizing (1.2) proves the intertwining.
QED.

### Lemma 1.2 (a nonzero dynamical response has infinite rank)

If `T` is weakly mixing and `C!=0` satisfies (1.2), then `C` has infinite
rank.  Consequently `wedge^k C!=0` for every finite `k`.

#### Proof

If `C` had finite nonzero rank, then `P=C^*C` would be a nonzero finite-rank
positive operator commuting with `U`.  Its range is a nonzero finite-
dimensional `U`-invariant subspace and hence contains an eigenvector.  This
contradicts weak mixing.  Infinite algebraic rank lets one choose
`f_1,...,f_k` with independent images; bounded vectors may be used by
density and continuity of the Gram determinant.  QED.

Lemma 1.2 is genuine positive information.  It also shows why a one-letter
rank-one stress must be lifted to a process before it can model diagonal
invariance under a mixing action.  Infinite rank, however, is only spectral
multiplicity.  It does not change the role arity in (1.1).

---

## 2. Cauchy--Binet and Andreief

Let `(e_j)` be an orthonormal basis of the closed range space and write

```text
Cf_a=sum_j A_(a,j)e_j.                                (2.1)
```

The Hilbert Cauchy--Binet formula is

```text
det(<Cf_a,Cf_b>)_(a,b)
 =sum_(J:|J|=k)|det(A_(a,j))_(a,j in J)|^2.          (2.2)
```

It follows first for finite expansions from ordinary matrix Cauchy--Binet;
monotone convergence of the nonnegative minor sum gives the general case.
Thus exterior energy is a sum of squares of alternating response
coordinates.  It supplies positivity but no preferred minor and no
physical time alignment.

For a probability `nu` and square-integrable functions
`phi_1,...,phi_k,psi_1,...,psi_k`, Andreief's identity is

```text
int_(Y^k) det(phi_a(y_b))
             conjugate(det(psi_a(y_b))) dnu^k(y)
 =k! det(<phi_a,psi_b>_(L2(nu))).                    (2.3)
```

#### Proof

Expand both determinants.  For permutations `pi,tau`, Fubini factors the
integral into

```text
product_b int phi_(pi(b))(y)
                 conjugate(psi_(tau(b))(y))dnu(y).   (2.4)
```

Put `sigma=tau pi^(-1)` and sum first over `pi`.  Each `sigma` occurs `k!`
times, yielding the determinant on the right.  QED.

Taking `phi_a=psi_a=Cf_a` gives

```text
det(<Pf_a,f_b>)
 =1/k! int |det((Cf_a)(y_b))|^2 d(mu^s)^k(y).        (2.5)
```

Formula (2.5) is an exact positive realization of (1.8).  Its samples
`y_b` are independent points of the **remote product marginal**.  They are
not the shared-anchor conditional replicas generated by the graph
hierarchy.

### 2.1 Conditional replicas annihilate the alternating mean

Disintegrate

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),                     (2.6)
```

and, conditional on `x`, sample `Y^1,...,Y^k` iid from `kappa_x`.  For any
`phi_1,...,phi_k`, conditional Fubini gives

```text
E[det(phi_a(Y^b))_(a,b)|x]
 =det( int phi_a(y)dkappa_x(y) )_(a,b).              (2.7)
```

Every column on the right is the same vector.  Hence

```text
E[det(phi_a(Y^b))|x]=0                 (k>=2).        (2.8)
```

This is the first exact mismatch in the conditional-replica route.  The
shared anchor makes the response means identical across replica columns,
so antisymmetry deletes precisely the common signal one hoped to retain.

Squaring avoids the sign cancellation, but conditional Andreief gives

```text
E[|det(phi_a(Y^b))|^2|x]
 =k! det( int phi_a conjugate(phi_b) dkappa_x )_(a,b). (2.9)
```

The right side is the full conditional second-moment Gram, not the Gram of
the conditional means.  It can be positive when `kappa_x` is constant in
`x`, i.e. when `lambda` is product.  Subtracting the conditional mean would
require knowing the response as a new anchor-dependent observable and does
not restore an unweighted graph statistic.

At finite graph stages the full remote row determines the anchor.  Thus
forming the exact conditional square before taking the graph limit gives
the diagonal source law; taking the graph limit first gives (2.6).  A fixed
finite partition regularizes this as in R-085, but its orbital realization
uses an inverse-frequency matching weight depending on both complete moving
rows.  Determinants do not remove that weight.

---

## 3. What the determinant expansion does to arity

Choose simple remote tensors

```text
h_b=g_(b,1) tensor ... tensor g_(b,s)                 (3.1)
```

and put

```text
M_(a,b)=<Cf_a,h_b>
 =int f_a(x_0) product_(i=1)^s g_(b,i)(x_i) dlambda. (3.2)
```

Then

```text
det M
 =sum_(pi in S_k) sgn(pi)
    product_(a=1)^k
      int f_a(x_0) product_(i=1)^s g_(pi(a),i)(x_i)dlambda.
                                                               (3.3)
```

Realize one product in (3.3) on `lambda^(tensor k)`.  Grouping equal roles
across the independent copies gives

```text
int_(lambda^k)
 [product_a f_a(x_0^a)]
 product_(i=1)^s [product_a g_(pi(a),i)(x_i^a)].      (3.4)
```

This has exactly `r` role blocks, now with alphabet `X^k`.  If
`lambda_m` is the original off-diagonal graph row, (3.4) is the ordinary
order-`r` correlation for `T^(times k)` at the **same** times
`n_0(m),...,n_s(m)`.  Product transformations inherit all already known
orders `<r`; they do not acquire order `r` from them.

The sum over `pi` in (3.3) usually does not factor into one product of
rolewise functions.  Treating it by linearity leaves a finite sum of
order-`r` correlations.  Adding a common random permutation label would
factor the sum only by adjoining shared invariant data, which destroys
mixing.

There is no equality obtained by simply replacing the `k` independent
source copies in (3.4) by one scalar source.  If one nevertheless tries to
encode products of entries using rows `m_1,...,m_k`, the resulting *new*
one-source moment has the physical time set

```text
{n_i(m_a):1<=a<=k, 0<=i<=s}.                          (3.5)
```

With the standard normalization `n_0(m_a)=0`, all anchors in (3.5) coincide,
so collision-free thinning of the remote sites gives `1+ks` sites, not
`kr`.  If each batch is first given an independent base shift, the count is
generically `kr`.  A one-source encoding of the positive square similarly
has `1+2ks` sites with one common anchor, or `2kr` with separately shifted
batches.  These are many-site moments, not the determinant product in
(3.3).  Alternating signs may cancel whole monomials, but they do not
identify two distinct exponents in (3.5).  Cluster count is a property of
the surviving monomial support, not of the coefficient signs.

### 3.1 Exterior two-point coefficients are nonzero only at the wrong place

The exterior representation is a subrepresentation of a finite tensor
power of the Koopman representation and is mixing.  Thus for fixed wedge
vectors `F,G`,

```text
<wedge^k U^n F,G> ->0                 as |n|->infinity. (3.6)
```

The positive number (1.8) is the norm at `n=0`.  The graph construction
does not identify it with (3.6) at an escaping `n`.  This is the exterior
version of R-080's zero-shift Gram barrier: positivity at the identity does
not move energy to a time translation which creates the required matches.

---

## 4. Physical exponent tables

The table audit separates four superficially similar replica schemes.

### 4.1 Independent copies of one row: correct table, unchanged order

On the product system `T^k`, a common off-diagonal role time `n_i(m)` acts
in every component.  The table is

```text
E_(a,i)=n_i(m).                                       (4.1)
```

It has the required additive form `E_(a,i)=b_a+n_i` with `b_a=0`.
Equations (3.3)--(3.4) are therefore physically legitimate with fixed
observables.  Their arity is still `r`, so lower-order mixing gives no
value.

### 4.2 Different rows: the additive-rank-one obstruction

Conditional or Gram replicas selected at row stages `m_1,...,m_k` have

```text
E_(a,i)=p_i(m_a).                                     (4.2)
```

After choosing one reference role `i_*`, this is one off-diagonal row of
`T^k` exactly when there are `n_i` such that

```text
p_i(m_a)-p_(i_*)(m_a)=n_i
       for every a,i.                                (4.3)
```

Equivalently, the exponent table has additive rank one,

```text
p_i(m_a)=b_a+n_i.                                    (4.4)
```

This is the R-272 replica congruence.  Pairwise separation supplies no
repeated affine shape.  For example `p_i(m)=i m^i` has no two late rows
satisfying (4.3) for all roles.

For a *sequence* of such product-system rows, offsets `b_a` absorbed into
component observables must also be fixed in the outer limit.  Normalizing
every scalar row at the reference role makes all `b_a=0`; without that
normalization, allowing `b_a=b_a(q)` would merely hide moving observables.
Thus (4.3), with one fixed normalization, is the relevant condition rather
than a per-stage affine decomposition with moving offsets.

Antisymmetrizing over assignments of rows to replicas does not change any
individual table (4.2); it only attaches signs to finitely many such
tables.  If all `m_a` are set equal to restore (4.4), the columns of every
shared-anchor mean matrix coincide as in (2.7), or one returns to the
unchanged-order product statistic of Section 4.1.

### 4.3 Nested face copies: correct algebra after the wrong source limit

At depth two of the R-109 hierarchy, an inner role `i` in outer face `a`
has time

```text
E_(a,i)=p_a(M)+p_i(m).                                (4.5)
```

For fixed `M,m`, this has the additive form (4.4), with base shift
`b_a=p_a(M)` and common role time `p_i(m)`.  But all source components come
from the one graph vector

```text
(T^(p_a(M))x)_a,                                     (4.6)
```

whose law is not `mu^k` at finite `M`.  If the selected outer family has
size `<r`, sending `M->infinity` makes its law product only after the inner
joining law has been fixed; for size `>=r`, even this product conclusion is
not supplied by the minimal-order hypothesis.  Replacing (4.6) by `mu^k`
while `m` also moves therefore asks for uniform mixing against the entire
inner row, or exchanges the ordered limits (and at exterior degree
`k>=r` it asks for still more).

This is the same-index/Fubini mismatch in a table where the integer
addition itself is perfectly correct.

### 4.4 Scalar Gram copies: arity grows before any matching

For two batches of rows the raw positive Gram term has exponents

```text
p_i(m_a),             p_i(m'_b),                     (4.7)
```

for all roles and replicas.  Cross-row bounded collisions form partial
matchings, as in R-080.  Collision-free thinning leaves all sites distinct.
Only a complete set of literal matches lowers the number of clusters below
the critical order.  A determinant sign cannot manufacture a bounded time
difference.

All four tables use arbitrary signed integers.  A common translation in
each row changes only the `b_a` in (4.4), and finite role reordering handles
interlaced tuples.  No positive-cone or arithmetic-progression assumption
is present.

---

## 5. Exterior propagation in the graph hierarchy

Let `C_d:H_d->H_d^(tensor s)` and let
`J_(d,a):H_(d-1)->H_d` be a complete outer-face embedding.  The genuine
same-row identity is

```text
C_d J_(d,a)=J_(d,a)^(tensor s) C_(d-1).              (5.1)
```

Exteriorization is functorial:

```text
(wedge^k C_d)(wedge^k J_(d,a))
 =wedge^k(J_(d,a)^(tensor s))(wedge^k C_(d-1)).       (5.2)
```

More generally, for distinct faces `a_1,...,a_k`,

```text
wedge^k C_d(
  J_(d,a_1)f_1 wedge ... wedge J_(d,a_k)f_k)

 =J_(d,a_1)^(tensor s)C_(d-1)f_1 wedge ... wedge
  J_(d,a_k)^(tensor s)C_(d-1)f_k.                    (5.3)
```

If the complete faces are pairwise independent, the centered ranges of the
`J_(d,a)` are orthogonal.  The vectors on the right of (5.3) are then
orthogonal for distinct `a_j`, and

```text
||right side of (5.3)||^2
 =product_(j=1)^k ||C_(d-1)f_j||_2^2.                (5.4)
```

Thus the hierarchy can manufacture a nonzero `k`-wedge from one response
direction by placing it in `k` orthogonal faces.  Iterating depths produces
arbitrarily many such copies.

This is exact amplification, not order reduction.  Hilbert dimensions and
the number of cells also grow with depth, so there is no finite-rank upper
bound.  Pulling (5.3) back to one orbit gives the nested table (4.5) and the
ordered-limit obstruction.  R-189's chi-square and entropy amplification
are the scalar-density analogues: information can grow exponentially while
remaining a growing-face classifier rather than a fixed two-point witness.

---

## 6. Mandatory finite stresses

### 6.1 Noisy parity: rank one locally, infinite rank dynamically

On `r` fair signs put

```text
P_rho(x_0,...,x_s)
 =2^(-r)(1+rho product_(i=0)^s x_i),
0<|rho|<1.                                           (6.1)
```

Every proper marginal is product.  On the one-dimensional centered sign
space, with `e(x)=x`,

```text
Ce=rho e^(tensor s),
Pe=rho^2e.                                           (6.2)
```

Thus `rank C=1` and

```text
wedge^k C=0                         (k>=2).           (6.3)
```

This defeats any purely one-letter assertion that a nonzero response must
already give a nontrivial alternating replica.

Now take iid copies of (6.1) at every ordinary time and let the diagonal
shift act.  Each role marginal is the fair Bernoulli shift and every proper
family of whole role processes is independent.  For a nonempty finite
`A subset Z`, let

```text
chi_A(x)=product_(t in A)x_t.                         (6.4)
```

Timewise conditional independence gives the exact process channel

```text
C chi_A=rho^|A| chi_A^(tensor s),
P chi_A=|rho|^(2|A|)chi_A.                           (6.5)
```

For distinct finite sets `A_1,...,A_k`,

```text
det(<P chi_(A_a),chi_(A_b)>)
 =product_(a=1)^k |rho|^(2|A_a|)>0.                 (6.6)
```

This realizes every exterior rank and the full diagonal-invariance
requirement.  It is a diagonally invariant proper-product self-joining of
one Bernoulli shift, but not an off-diagonal graph cluster of that shift,
which mixes of all orders.

There is a second exact determinant calculation.  Let the columns of an
`r by r` sign matrix `X=(X_(i,a))` be independent copies of (6.1).  Then

```text
E det X=0,
E |det X|^2=r!.                                      (6.7)
```

For the first identity, every determinant monomial selects one proper
singleton role from each independent column, so its expectation is zero.
For the second, expand over two permutations `pi,sigma`.  If `pi!=sigma`,
some column contains two distinct roles, whose expectation is zero by the
proper-product marginal.  If `pi=sigma`, every selected sign is squared and
the contribution is one.  There are `r!` diagonal pairs.  The answer is
independent of `rho`; the squared alternating statistic cannot distinguish
the pure-top defect from the product law.

### 6.2 Hard tensor code: maximal minors and zero pair signal

In the hard Haar tensor-parity hierarchy, characters give

```text
C chi_gamma=chi_gamma^(tensor s),
P chi_gamma=chi_gamma                              (6.8)
```

on every nontrivial character response (with harmless parastrophic signs
in other orientations).  Choose `k` orthonormal characters.  Then

```text
det(<P chi_(gamma_a),chi_(gamma_b)>)=1.               (6.9)
```

The hierarchy has product proper slabs, pairwise-independent complete
faces, and the exact face-channel reductions used in (5.1)--(5.4), while
individual distinct cells have product law.  It therefore realizes maximal
exterior determinants with no lower two-cell coefficient.

The model is static/all-depth rather than a same-row cluster of one mixing
`Z`-automorphism.  It shows that exterior rank, face orthogonality, channel
functoriality, and determinant positivity alone cannot produce the missing
two-point witness.

### 6.3 Actual all-orders-mixing finite charts

Fix one finite sign shape

```text
S={0=a_0<a_1<...<a_(r-1)=b}.                          (6.10)
```

The R-227/R-247 noisy recurrence

```text
X_(n+b)=epsilon_n product_(j<r-1)X_(n+a_j),
E epsilon_n=rho,
0<|rho|<1,                                           (6.11)
```

has the uniform law on `b` consecutive signs as stationary state.  Its
finite-state transition matrix is primitive, so the two-sided scalar shift
is invertible and mixing of all orders.  The complete translated check is

```text
product_(a in S)X_(n+a)=epsilon_n,                   (6.12)
```

and the check process is iid.  Thus an arbitrary remote finite shape can
carry an exact soft top coefficient, every translate, and all resulting
finite Gram/determinant matrices inside an actual all-orders-mixing scalar
system.  The shape is fixed after the system is chosen; it is not an
escaping bad sequence in one fixed system.

More generally, let `W_1,...,W_N` be finitely many finite sign words, no two
translation-equivalent.  Around the fair Bernoulli law, the pressure Hessian
of the finite-range potential

```text
sum_j h_j sum_n chi_(W_j+n)                           (6.13)
```

is the identity on the normalized word orbits.  The inverse function
theorem therefore realizes every sufficiently small prescribed list of
their means, together with finitely many prescribed zero lower-word means,
in a strictly positive finite-range one-dimensional Gibbs chain.  Such a
chain is a primitive finite-order Markov shift and mixes of all orders.

Every proposed finite determinant expansion names only finitely many word
orbits and moment constraints, so it has one of these actual mixing finite
charts.  Increasing the exterior degree, row stages, or face depth changes
the word list, interaction range, Markov system, and observable.  No
compactness argument makes that triangular family one fixed graph-origin
system.

---

## 7. Moving bases and unmatched permutations

There are two further tempting repairs, and both have an exact first
failure.

### 7.1 Determinants of weakly convergent rows

Let coalition products `F_m` have a nonzero weak limit `F`, as in R-080.
For fixed tests `h_1,...,h_k` and late row indices `m_1,...,m_k`, form

```text
D=det(<h_a,F_(m_b)>)_(a,b).                           (7.1)
```

As every `m_b->infinity`, all columns converge to the same vector

```text
(<h_a,F>)_(a=1)^k.                                   (7.2)
```

Hence

```text
D->0                              (k>=2).             (7.3)
```

Keeping a nonzero determinant requires choosing `h_a=h_a(m_1,...,m_k)` to
follow the orthogonal residual directions.  That is a moving basis.  A
qualitative mixing limit is not uniform over it.

The Gram determinant of the rows themselves may stay positive because it
also records their orthogonal noise.  It is already positive for iid
centered rows with no common defect.  Cauchy--Binet cannot distinguish that
noise from the response without a fixed finite-rank projection, which
Lemma 1.2 rules out on the nonzero invariant response.

### 7.2 Cancelling unmatched permutations does not delete a role

Suppose a chosen basis makes the response matrix in (3.2) diagonal, so the
determinant cancels every unmatched permutation and retains

```text
product_a M_(a,a).                                    (7.4)
```

Each matched factor `M_(a,a)` is still a full top order-`r` coefficient.
On independent copies (7.4) is one order-`r` coefficient of `T^k`.  Merely
putting the factors on one source changes the statistic; with different
row stages it has `1+ks` sites at a common anchor (or `kr` after separate
base shifts).  Algebraic matching of basis labels is not temporal matching
of exponent sites.

The noisy-parity process (6.5) and hard tensor code (6.8) have exactly such
diagonal character bases.  Their nonzero determinants therefore test the
best possible unmatched-permutation cancellation and still produce no
order drop.

---

## 8. Comparison with the predecessor routes

The exterior calculation sharpens, rather than repeats, the earlier
ledgers.

1. R-080 proves that positive Gram energy can be retained on completely
   collision-free doubled rows.  Here (1.8) is its finite-volume exterior
   analogue, and Sections 3--4 show determinant signs do not create the
   perfect matching missing there.
2. R-085 makes a finite relative square continuous by a bounded matching
   weight.  Conditional Andreief (2.7)--(2.9) shows that antisymmetry either
   kills the shared-anchor mean or retains a weighted/full conditional
   second moment; it does not remove R-085's moving weight.
3. R-123's multiplicative derivative has `2r` physical sites or remains
   order `r` on a product system.  Exterior products have the identical
   arity alternatives, with determinant rather than derivative signs.
4. R-189 amplifies response energy in orthogonal faces.  Equations
   (5.2)--(5.4) give the exact exterior functorial version and the same
   growing-space, moving-classifier boundary.
5. R-227 supplies the positive Gram/Schur ledger and actual primitive
   finite charts.  Exterior Gram determinants are higher principal minors
   of that same moment geometry; Section 6.3 shows finite positivity is not
   the missing cyclic identity.
6. R-247 shows that cumulant antisymmetry/connectedness lacks positivity and
   product Gram expansions keep the critical or larger connected blocks.
   A determinant restores positivity only after taking products of full top
   moments, so it likewise preserves or raises total degree.
7. R-272 identifies the conditional-replica lower-order joining and the
   additive-rank-one exponent condition.  Equations (4.2)--(4.4) show that
   exterior permutations do not repair that exact table.

---

## 9. Exact frontier

### Strongest proved lemma

Every nonzero pure-top response of a mixing system has all finite exterior
powers nonzero.  Their matrix coefficients, Cauchy--Binet minor sums,
Andreief integrals, and face-propagation identities are exactly
(1.5)--(2.5) and (5.1)--(5.4).

### First unresolved statement which would be useful

One would need a theorem which takes one of those positive zero-parameter
minors and produces, with fixed observables, either

```text
a nonzero two-point coefficient at an escaping power,
an off-diagonal row with at most r-1 separated role blocks,
or a product-power replica table satisfying (4.4) with product source law.
                                                               (9.1)
```

No exterior-algebra identity supplies this.  The first alternative would
move Gram energy away from the identity and is the R-080 missing matching
lemma.  The second is a least-order descent.  The third is exactly the
R-272 provenance theorem, including its source-law/Fubini clause.

### Reopen criterion

Reopen the route only with an origin-sensitive identity that changes the
physical exponent support, not merely its coefficient signs, or with a
uniform theorem that replaces the nested graph source (4.6) by `mu^k`
against the fixed determinant statistic before its basis or depth moves.
Another exterior power, larger determinant, Cauchy--Binet expansion, or
conditional replica cannot do this: the explicit stresses saturate all of
those operations.

---

## 10. Quantifier, sign, and circularity audit

1. The initial bad cluster and every matrix entry in (3.2) are ordinary
   limits on fixed bounded tests.  Determinants are finite polynomials, so
   taking their limits is legitimate.
2. Independent product copies use one fixed product transformation and
   fixed product observables.  Their mixing order remains `r`; it is never
   silently promoted from the known orders `<r`.
3. Conditional replicas are disintegrated only after the limiting joining
   is fixed.  They are not called off-diagonal graph copies.
4. Different-row tables (4.2) are not replaced by a common-power table
   unless (4.3) is verified.  The moving source graph in (4.6) is not
   replaced by product while the inner row moves.
5. Every determinant sign acts on basis/replica labels.  No sign cancellation
   is called a collision of integer exponents.
6. Moving Gram bases in Section 7 are explicitly excluded from applications
   of qualitative mixing.
7. Negative and interlaced times are handled by common translation and a
   finite role-order subsequence.  Every table uses integer differences,
   not positivity.
8. Noisy parity, tensor code, primitive recurrence, and finite Gibbs charts
   are stresses for their stated finite/static packages.  None is claimed
   to be a bad separated graph sequence of one fixed scalar system.
9. The arguments and stresses hold for every finite `r>=3`; no arithmetic-
   progression or order-three specialization is used in the conclusion.
10. A nonzero determinant is never identified with a deterministic common
    factor, compact subspace, or lower-order joining without a separately
    proved multiplicative/provenance statement.

**Status.**  Exterior powers provide exact nonzero positive minors and
propagate through the genuine face hierarchy, but they preserve the
critical role arity.  Shared-anchor alternation is exactly zero; positive
squares measure baseline conditional variance; and the only tables which
look lower-order either have different row shapes or the wrong nested
source law.  No twofold coefficient or order descent follows.
