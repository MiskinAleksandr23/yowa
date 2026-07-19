# R-206: finite diagonal sign cubes, moving source functions, and the physical-time ledger

## 0. Scope and verdict

Fix only a hypothetical least bad order `r>=3`, one homogeneous bad-row
sequence for one invertible mixing transformation `T`, and ordinary
twofold mixing.  The proposed finite-dimensional diagonal mechanism does
not follow from these inputs.

There are three different assertions which must not be conflated.

```text
(A) every axis line has the same nonzero bad-row law;

(B) in every coordinate direction, every two distinct complete outer
    faces are independent as full sign tables;

(C) every forward and adjoint R-151 identity holds on the whole finite
    L2 space at every level.                              (0.1)
```

Property (A) survives every cofinal choice of bad rows.  An ordered graph
recursion supplies the R-151 identities associated with that order.  For a
fixed concrete inner table, ordinary mixing of `T` also makes two outer
translates of that table independent.  The problem is that the last two
statements use opposite orders of limits.

Already for a square, write `n` for the inner-row scale and `m` for the
outer-row scale.  The dynamic channel recursion first forms the inner law
and then applies the outer graph row:

```text
lim_(m->infinity) lim_(n->infinity) Law(square_(n,m)). (0.2)
```

Here the `n`-limit is taken first.  After that limit, independence of the
two complete outer faces would require mixing correlations for the
diagonal action on the limiting inner joining `lambda`.  Mixing of `T`
on `(X,mu)` does not imply this.

In contrast, the only direct use of mixing of `T` freezes the concrete
inner table and sends the outer separation to infinity first:

```text
lim_(n->infinity) lim_(m->infinity) Law(outer face pair_(n,m)). (0.3)
```

Nothing in the hypotheses exchanges (0.2) and (0.3).  A finite-stage
diagonal would have to find one common cofinal net satisfying all such
oppositely oriented requirements.  Finite dimensionality says that there
are finitely many matrix coefficients at a fixed sign level; it gives no
uniform mixing estimate for the physical pullbacks of those coefficients,
because those pullbacks move with the inner scale.

The smallest exact quantifier obstruction has two scales and two scalar
defects:

```text
e_1(m,n)=1_(m<=n),       e_2(m,n)=1_(n<=m).           (0.4)
```

For every fixed `n`, `e_1(m,n)->0` as `m->infinity`; for every fixed `m`,
`e_2(m,n)->0` as `n->infinity`.  The table has the required transpose
symmetry, but `max(e_1,e_2)=1` at every pair.  Channel defects may be set
identically to zero in this logical countertable.  Thus even one scalar
test per face and no channel cost do not yield a common diagonal from the
separately quantified estimates.

This is an obstruction to the proposed proof, not a construction of a
mixing transformation which fails multiple mixing.  Producing such a
dynamical counterexample would settle the ambient open problem in the
opposite direction.  The exact conclusion is therefore:

```text
the simultaneous finite-D graph cube is not proved by diagonalization;
its nonexistence is not proved either.                         (0.5)
```

There is nevertheless a sharp conditional amplification ledger.  If a
compatible tower satisfying (A)--(C), pair-face independence, and the
usual product law for every proper innermost-slab family existed, then the
R-189 argument gives, in arity `r`,

```text
chi_(d+1)>=r chi_d,        I_(d+1)>=2I_d.             (0.6)
```

It does not contradict a genuinely dissociated physical schedule.  In
fact pairwise independence of all complete opposite faces forces all
`r^d` physical orbit times at depth `d` to be distinct.  The resulting
entropy capacity grows like `r^d`, whereas the relative-entropy lower
bound grows like `2^d`; since `r>=3`, there is no contradiction.  Exact
row repetitions and bounded row-type schedules fail earlier by literal
time collisions.

---

## 1. The only hypotheses

Let `(X,mu,T)` be an invertible probability-preserving mixing system and
let `G:X->{-1,1}` be centered.  After one common translation and one
subsequence of a least-order bad row, write

```text
p^(m)=(p_0(m),...,p_(r-1)(m)),       p_0(m)=0,
min_(a!=b)|p_a(m)-p_b(m)| -> infinity.               (1.1)
```

Choose a compact model, take the off-diagonal joining cluster on a
countable determining algebra, and relabel the chosen subsequence so that
both the joining and its sign row converge ordinarily:

```text
gamma_m=(T^(p_0(m)),...,T^(p_(r-1)(m)))_*mu ->lambda,
Law_mu((G o T^(p_a(m)))_(a<r)) -> P_rho,
P_rho(x)=2^(-r)(1+rho product_(a<r)x_a),
rho!=0.                                               (1.2)
```

The Fourier form in (1.2) follows from the homogeneous sign reduction and
the product law of every proper subrow.  Its oriented channel is

```text
E_(P_rho)[X_0|X_1,...,X_(r-1)]
 =rho product_(a=1)^(r-1)X_a.                        (1.3)
```

No rate is attached to (1.1)--(1.2).  Ordinary twofold mixing means only

```text
<f,U^n g> -> <f,1><1,g>       for each fixed f,g
and |n|->infinity.                                    (1.4)
```

It is uniform over a fixed finite list of fixed functions.  It is not
uniform over a sequence of finite-dimensional subspaces which moves with
`n`.

All integers in (1.1) may have either sign.  Formula (1.4) is two-sided:
the negative case follows by moving the power to the other factor.  A
common translation can make every time in one finite cube nonnegative and
does not change its law.  It cannot remove a cancellation between two
different sums of row entries.

---

## 2. One physical additive cube

For a depth `D` and row indices

```text
m=(m_1,...,m_D),                                     (2.1)
```

put

```text
tau_i(m)=sum_(q=1)^D p_(i_q)(m_q),
X_i(m)=G o T^(tau_i(m)),       i in [r]^D.            (2.2)
```

This is an actual table of powers of the one transformation `T`; no
abstract extension or independent copy has been inserted.

### Proposition 2.1 (axis laws need no diagonal theorem)

If every `m_q(N)->infinity`, then along any ordinary convergent subsequence
of the depth-`D` table law every axis line has law `P_rho`.

#### Proof

Fix an axis `q` and all other labels.  The line times are

```text
c_N+p_0(m_q(N)),...,c_N+p_(r-1)(m_q(N)),             (2.3)
```

with one common translate `c_N`.  Invariance removes `c_N`, and (1.2)
gives `P_rho`.  There are only finitely many lines at fixed `D`.  QED.

Thus the same nonzero channel (1.3) on every axis is the easy part of the
proposal.  It places no restriction on correlations between complete
faces.

### 2.1 Arbitrary pairwise separation is a separate quantifier

For a finite collection of cells, lower-order mixing may be applied only
when every pair of their physical times separates:

```text
min_(i!=j)|tau_i(m(N))-tau_j(m(N))| -> infinity.      (2.4)
```

Separation inside each individual row (1.1) does not imply (2.4), since
differences from different rows can cancel.  For each fixed `D`, one can
avoid this purely arithmetic issue inside stage `N` by choosing successive
rows so that

```text
min_(a!=b)|p_a(m_q(N))-p_b(m_q(N))|
 >2 diameter{sum_(t<q)p_(i_t)(m_t(N))}+N.            (2.5)
```

The left side tends to infinity along the bad-row sequence, so this
stagewise thinning is available.  Formula (2.5) works with mixed positive
and negative entries.  It gives unique sums whose minimum gap exceeds
`N`, but it gives no mixing theorem for two moving complete blocks.

---

## 3. What ordinary mixing proves for a frozen face

Fix a coordinate `q`, fix all row scales except `m_q`, and let

```text
F_(m_without_q)(x)
 =(G(T^(sum_(t!=q)p_(i_t)(m_t))x))_(i_t,t!=q)        (3.1)
```

be the complete concrete face table.  For `a!=b`, the two `q`-faces are

```text
F_(m_without_q) o T^(p_a(m_q)),
F_(m_without_q) o T^(p_b(m_q)).                      (3.2)
```

The observable in (3.1) takes values in one finite set and is fixed while
`m_q` varies.  Applying (1.4) to the finitely many atom indicators proves

```text
Law(3.2) -> Law(F_(m_without_q)) tensor
            Law(F_(m_without_q))                     (3.3)
```

as `m_q->infinity`.  Equivalently, if `Delta_q(m)` is total-variation
distance from the product of the two face marginals, then

```text
for every fixed m_without_q,
lim_(m_q->infinity) Delta_q(m)=0.                     (3.4)
```

This uses arbitrary signs of `p_a-p_b` only through their absolute value.
It uses no mixing of order higher than two.

The quantifiers in (3.4) are the entire gain.  They do not say

```text
Delta_q(m_1(N),...,m_D(N))->0 simultaneously for all q. (3.5)
```

The thresholds allowed by (3.4) are functions

```text
m_q >= M_q(m_without_q,epsilon).                     (3.6)
```

Solving all `D` inequalities in (3.6) is a cyclic fixed-point problem.
Neither mixing nor finite dimensionality bounds the dependence of `M_q`
on the other scales.

---

## 4. The first failure is already the two-scale directed set

For `D=2`, let `n` be the inner scale and `m` the outer scale.  Denote the
square law by `nu_(n,m)`.

### 4.1 Inner first: the channel order

For fixed `m`, sending `n` to infinity forms the inner bad joining and its
fixed graph translates.  Sending `m` afterwards is the recursive law

```text
eta_2^rec=lim_m lim_n nu_(n,m).                       (4.1)
```

Once the inner limit is taken, the source is the joining
`(X^r,lambda)` with diagonal action `S_1=T^(times r)`.  For all complete
sign-face functions `F,H`, the needed independence is the finite-factor
mixing assertion

```text
<F,S_1^(p_b(m)-p_a(m))H>_(L2(lambda))
 -><F,1><1,H>.                                        (4.2)
```

Mixing of the whole diagonal system would imply (4.2), but the original
assertion that `(X,mu,T)` is mixing does not.  An off-diagonal cluster
joining can lose ergodicity, and even ergodicity of its diagonal action
would not imply these mixing correlations.

There is an exact abstract stress even among pairwise-independent joinings.
For the fair Bernoulli sign shift, let `lambda_hard` be the joining of
three processes obtained from independent `x,y` by setting
`z_t=x_ty_t` at every time, and put

```text
lambda_*=(1/2)mu^3+(1/2)lambda_hard.                  (4.2a)
```

Every two process coordinates under `lambda_*` are independent Bernoulli
shifts, and its time-zero sign law is `P_(1/2)`.  But its diagonal shift
is not ergodic: the invariant event
`z_t=x_ty_t` for all `t` distinguishes the two mutually singular
components.  This joining is not claimed to be the bad-row cluster.  It
shows exactly why mixing of the coordinate system plus pairwise-independent
marginals is insufficient to infer mixing of the joining.

The R-151 proof uses precisely the ordered graph recursion in (4.1): the
source law is formed first, fixed target functions are pulled back along a
later graph row, and their zero-face martingale differences are weakly
null in the already fixed source Hilbert space.

### 4.2 Outer first: the only direct face-mixing order

For fixed `n`, the inner row is one concrete finite vector observable on
`X`.  Therefore (3.3) gives product outer faces after `m->infinity`, and
then

```text
lim_n lim_m Law(outer face pair in nu_(n,m))
 =P_rho tensor P_rho.                                 (4.3)
```

This is the reverse order.  After replacing `m` by a diagonal choice
`m(n)`, the graph pullbacks used in the channel proof are functions of the
moving source table at scale `n`; they are no longer fixed functions in
one already formed `L2(lambda)`.

### 4.3 One common directed set is the missing theorem

The product directed set `N^2` orders `(m,n)` coordinatewise.  Equations
(3.4) give convergence along one coordinate with the other held fixed;
they do not give Moore--Smith convergence on this product directed set.
The exact scalar table

```text
e_1(m,n)=1_(m<=n),
e_2(m,n)=1_(n<=m)                                    (4.4)
```

satisfies both separate-tail statements and the coordinate-transpose
symmetry, but no cofinal map `alpha |->(m(alpha),n(alpha))` makes both
entries tend to zero.  This remains true if every forward and adjoint
channel defect in the table is declared to be exactly zero.

Thus a diagonal proof must establish a new joint estimate particular to
the additive graph tables.  It cannot cite separate convergence or the
number of matrix coefficients.

---

## 5. Why finite sign-level `L2` does not control moving sources

Let

```text
A_d={-1,1}^([r]^d).                                  (5.1)
```

At fixed `d`, every relevant `L2` space has dimension at most
`2^(r^d)`.  Consequently, once the source law, target law, face embeddings,
and physical representatives are fixed, every forward and adjoint R-151
identity is a finite list of matrix-coefficient equalities.  One may use
atom indicators or a Walsh basis; zero atoms can be handled by writing the
equalities as integral pairings on the support.

This observation permits a subsequence for a fixed ordered recursion.  It
does not give the estimate needed for a finite-stage diagonal.  If

```text
Phi_n:X->A_d                                           (5.2)
```

is the moving physical source table, a fixed table function `f:A_d->R`
pulls back to the moving function `f o Phi_n` on `X`.  What would be needed
is uniform decay such as

```text
sup_(f in B_d) |<U^(q_m)(f o Phi_n),g o Phi_n>|
 ->0 along one joint choice of m,n,                    (5.3)
```

where `B_d` is a finite basis.  Twofold mixing gives (5.3) for each fixed
`n`, not uniformly over the moving realization `Phi_n`.

### 5.1 Exact one-dimensional moving-sign stress

Even a one-dimensional moving space is not covered by mixing.  In the
fair Bernoulli shift take the coordinate sign `G` and put

```text
f_n=U^(-n)G.                                          (5.4)
```

For every fixed `k`,

```text
<U^n f_k,G> ->0,                                      (5.5)
```

but on the moving diagonal

```text
<U^n f_n,G>=||G||_2^2=1.                              (5.6)
```

Thus `dim span{f_n}=1` at every stage does not turn pointwise mixing into
uniform mixing of moving sources.  The negative exponent in (5.4) is not
essential to the quantifier issue; it displays the exact cancellation
which a cross-scale separation condition must exclude.

There is also a positive-time stress with no common two-scale diagonal.
In the iid standard-Gaussian Bernoulli shift define the centered sign

```text
F_L=sign(x_1+...+x_(2L)).                             (5.7)
```

For `K,L>=1`, the Gaussian sign formula gives

```text
a(K,L)=E[F_L (F_L o T^K)]
 ={2 over pi}arcsin((1-K/(2L))_+).                    (5.8)
```

For fixed `L`, `a(K,L)=0` once `K>=2L`.  The transposed defect
`a(L,K)` vanishes for fixed `K` once `L>=2K`.  Nevertheless

```text
max{a(K,L),a(L,K)} >=1/3                              (5.9)
```

for every `K,L`: if `K>=L`, the second overlap fraction is at least
`1/2`, and if `L>=K`, the first is.  This is an actual mixing system with
centered sign tests and one scalar test in each direction.  Its block
complexity grows with the scale, so it is not asserted to be the desired
bad-row cube.  It exactly refutes the proposed inference from mixing plus
finite-dimensionality alone; an additional fixed-cardinality additive
theorem would still have to be proved.

### 5.2 Forward and adjoint identities are separate

The forward identity

```text
C_dJ_d=J_d^(tensor(r-1))C_(d-1)                      (5.10)
```

only says that the old-face range is invariant for the cochannel.  Taking
its adjoint gives a compression identity.  The demanded reverse identity

```text
A_dJ_d^(tensor(r-1))=J_dA_(d-1)                      (5.11)
```

also says that the orthogonal complement does not leak back; it is a
reducing assertion.  At a finite sign level both are finite lists, but
both lists contain the moving pullbacks in (5.2).  Proving (5.10) in one
ordered limit does not license (5.11), other face roots, or a different
order of limits.

---

## 6. Exact physical-time count forced by complete-face independence

Let

```text
S_D(m)={tau_i(m):i in [r]^D},       N_D(m)=|S_D(m)|. (6.1)
```

### Proposition 6.1 (independent faces force an injective time map)

Suppose an ordinary sequence of physical depth-`D` cubes converges to a
law in which, in every coordinate direction, every two distinct complete
faces are independent.  Then for all sufficiently late stages

```text
tau_i(m(N))!=tau_j(m(N))       whenever i!=j,          (6.2)
N_D(m(N))=r^D.                                        (6.3)
```

#### Proof

If (6.2) failed infinitely often, finiteness of `[r]^D` would give one
fixed pair `i!=j` with equal physical times along a subsequence.  Choose a
coordinate `q` with `i_q!=j_q`.  The two equal sign variables then lie in
two distinct complete `q`-faces.  Equality is a closed finite-alphabet
relation, so it persists in the limiting law.  But two independent face
tables cannot contain the same centered nonconstant sign: its cross moment
would be both `1` and `0`.  This contradiction proves (6.2), and (6.3)
follows.  QED.

This lemma is stronger than an entropy estimate.  It excludes every
literal repeated row scale.  If coordinates `q` and `t` use the same
normalized row vector, then the cells with swapped labels satisfy

```text
p_a+p_b=p_b+p_a,                                     (6.4)
```

so two opposite faces share a physical sign.  No limiting diagonal can
erase this pointwise collision.

### 6.1 The count without face independence

For comparison, suppose only `L` distinct normalized row vectors are used,
and row type `ell` is repeated `d_ell` times, with

```text
sum_(ell=1)^L d_ell=D.                               (6.5)
```

A physical time is determined by the count vector of the `r` labels in
each type.  Hence

```text
N_D <= product_(ell=1)^L binom(d_ell+r-1,r-1).        (6.6)
```

For fixed `L`, this is polynomial in `D`.  Equality in (6.6) still requires
the absence of further integer additive relations.  Proposition 6.1 says
that the desired complete-face package cannot use this compression at all:
it requires the maximal value `r^D`.

Calling the times a set of bounded rational rank does not change this
ledger: every subset of `Z` already has rational rank one, while
superincreasing integers have exponentially many subset sums.  The relevant
quantity is the sumset cardinality `N_D`, not linear rank over `Q`.

---

## 7. Conditional R-189 amplification

Assume now, only conditionally, that there is a compatible tower
`eta_d` satisfying the whole package through depth `D`, including product
law for every proper innermost-slab family.  Regard `eta_d` as an
`r`-fold joining of its innermost slabs and write

```text
D_d={d eta_d over d eta_(d-1)^r}=1+k_d,
k_d in H_(d-1)^(tensor r),
chi_d=||k_d||_2^2.                                   (7.1)
```

Let the `r` complete newest face embeddings be `J_(d,a)`.  Pair-face
independence makes their centered ranges mutually orthogonal.  The full
forward and adjoint channel identities in every tensor leg force the same
orthogonal decomposition as R-189:

```text
k_(d+1)=sum_(a=0)^(r-1) J_(d,a)^(tensor r)k_d+G_(d+1),
G_(d+1) perpendicular every displayed summand.       (7.2)
```

Therefore

```text
chi_(d+1)=r chi_d+||G_(d+1)||_2^2 >=r chi_d.          (7.3)
```

The base parity law has `chi_1=rho^2`, so

```text
chi_d>=r^(d-1)rho^2.                                 (7.4)
```

For relative entropy put

```text
I_d=D(eta_d||eta_(d-1)^r),
h_d=H(eta_d).                                        (7.5)
```

The slab marginals give

```text
I_d=r h_(d-1)-h_d.                                   (7.6)
```

Projecting the next law and reference law onto any independent pair of
complete outer faces gives, exactly as in R-189,

```text
I_(d+1)>=2I_d.                                       (7.7)
```

For (1.2),

```text
I_1={(1+rho) over2}log(1+rho)
   +{(1-rho) over2}log(1-rho),                       (7.8)
I_d>=2^(d-1)I_1.                                     (7.9)
```

### 7.1 Comparison with physical orbit times

If the depth-`d` table is carried by `N_d` distinct binary orbit times,
then

```text
h_d<=N_d log2,
I_d<=r h_(d-1)<=r N_(d-1)log2.                       (7.10)
```

Combining (7.9)--(7.10) gives the necessary count

```text
N_(d-1)>= {2^(d-1)I_1 over r log2}.                  (7.11)
```

Thus any hypothetical schedule with `N_d=o(2^d)` is eventually
impossible.  In particular, the bounded-row-type count (6.6) conflicts
with an all-depth tower even if one ignores its literal face collisions.

For the actual desired package, however, Proposition 6.1 gives

```text
N_d=r^d.                                             (7.12)
```

Since `r>=3`, the entropy capacity in (7.10) grows faster than the lower
bound `2^d I_1`.  The exact chi-square lower bound (7.4) also has no useful
upper bound from `N_d`: reference atoms may become arbitrarily small.
Consequently R-189 produces no contradiction for a dissociated schedule.

Even if `T` has zero Kolmogorov--Sinai entropy, (7.12) need not contradict
it.  The rows can be chosen superlacunarly, so the `r^d` times have zero
density in intervals; ordinary entropy controls on consecutive Følner
blocks do not bound entropy per point on an arbitrary sparse sequence.

---

## 8. Limit and quantifier ledger

The exact bookkeeping is as follows.

```text
bad-row limit:
  after one subsequence it is ordinary convergence in m;
  every later thinning preserves P_rho.

fixed-block twofold mixing:
  for each fixed physical face function and every |gap|->infinity;
  no rate and no uniformity over moving functions.

arbitrary pairwise-separated tuples:
  require the minimum of all physical time differences to diverge;
  separation inside each row does not prevent cross-row cancellation.

iterated cube limit:
  forms the inner source law before applying a later graph row;
  after the inner limit, face independence concerns the diagonal system.

finite-stage diagonal limit:
  keeps the source concrete so that mixing of T applies;
  then the source functions in the channel proof move with the diagonal.

subsequential compactness:
  supplies a cluster law in a finite probability simplex;
  it does not make unproved defects converge to zero.

negative times:
  are covered by |gap| in mixing and by common translations;
  they neither repair nor cause the order-of-limits gap.              (8.1)
```

A nonprincipal ultrafilter merely chooses one of the directed orders.  It
does not identify the two iterated limits or create a common product-order
limit.

---

## 9. Sharp reopen criterion

The constructive route can be reopened only with a theorem which produces
one common cofinal array of actual integer rows and proves, on that same
array,

```text
max_q Delta_q ->0,
max_(all forward and adjoint R-151 matrix coefficients) defect ->0.   (9.1)
```

The proof must use the special fixed-cardinality additive graph structure;
ordinary mixing plus the phrase `finite dimensional` is ruled out by
Sections 4--5.  Equivalently, it may prove that the relevant diagonal
actions on the successive bad-row joinings are mixing, but that is new
input and not a consequence of mixing of `T`.

The obstruction route can be reopened with a genuine upper bound on
relative information at the `2^d` scale which survives `r^d` dissociated
times, or with a graph-origin invariant unavailable to abstract finite
face towers.  Bounded repetitions and small sumsets are already excluded;
they do not address the superlacunary maximal-time regime.

No conclusion in this note assumes a construction or obstruction from any
other active branch.
