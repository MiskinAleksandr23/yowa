# R-451: depth-order stationarization and the common-clock obstruction

## 0. Scope and outcome

Let `r>=3` be a least failed mixing order for a mixing automorphism `T`.
Thus `T` is mixing of every order below `r`, and after rebasing and passing
to a subsequence there are separated rows

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)| -> infinity
```

whose graph joinings converge to a nonproduct `r`-joining `lambda`, every
proper marginal of which is product.  At depth `d`, applying the same row
in a prescribed order of the `d` scale variables gives an ordinary
unweighted chamber

```text
eta_(d,pi),             pi in Sym(d).
```

The oldest, innermost endpoint of the order is the direction in which the
proper complete-slab law is certified.  The newest, outermost endpoint is
the direction whose face maps have the full forward and adjoint cochannel
recursion.  R-435 shows that these two endpoint clauses cannot simply be
assigned to one axis.  R-438 and R-446 bypass that problem for symmetric
complete-grid polynomial moments, through total degree `r`, but do not
produce a complete block direction with both clauses.

This note tests four possible ways of erasing the endpoint distinction.
The conclusions are exact.

1. **Cartesian products need a common clock.**  For `S=T^(times q)` and
   one integer configuration `n=(n_v)`, the graph law is literally

   ```text
   Delta_n^S=(Delta_n^T)^(tensor q).
   ```

   Hence a Cartesian product of distinct priority chambers is not a graph
   cluster of the diagonal product action along one common row.  Separate
   chamber clocks realize it only as a `Z^q`-action (or as an iterated
   multi-clock limit), not as pure powers of one `Z`-automorphism.

2. **A finite cyclic root does not hide the extra clocks.**  The standard
   cyclic root on `X^q` is mixing and satisfies `S^q=T^(times q)`.  If a
   graph cluster of `S` retains a nonzero proper-top interaction on every
   line of a finite Hamming grid, then all its cell times must have the
   same residue modulo `q`.  The permutation clock is therefore constant
   over the whole connected grid, and the cluster is again a tensor power
   of one `T`-cluster.  Varying residues splits a line among independent
   source coordinates and kills its top interaction.  Thus cyclic
   routing cannot assign different depth orders to different copies.

3. **Følner and two-sided order stationarization remove the endpoints.**
   Under the uniform order on `d` axes, a fixed axis is oldest with
   probability `1/d`, newest with probability `1/d`, and never both when
   `d>=2`.  Every shift-invariant probability measure on total orders of
   `Z` has no least and no greatest element almost surely.  Consequently
   a stationary two-sided priority limit has no global direction on which
   either endpoint-certified clause can be rooted.  Palm-rooting at an
   endpoint conditions on a null event.  A Følner average is convex
   provenance, and selecting an ergodic component does not restore an
   ordinary power-graph cluster.

4. **The symmetric quotient is genuine but directionless.**  All
   priority chambers have the same pushforward to the quotient by depth
   permutations.  This quotient law is a postprocessing of every
   ordinary chamber and contains the uniform complete-grid statistics of
   R-438/R-446.  The quotient map acts on the whole grid, however; it is
   not a coordinatewise factor map of an off-diagonal joining and has no
   labelled slab/face direction.  Reintroducing a direction reintroduces
   the endpoint mark.

The natural skew stationarization obtained by composing a depth shift with
the diagonal `T`-action is a genuine `Z`-automorphism.  Its twofold mixing
is not automatic: on complete-line cylinders it is exactly a grouped
diagonal correlation in a finite higher joining.  This is the same type of
compatibility isolated in R-437.  Thus stationarization transfers, rather
than proves, the missing diagonal-cluster mixing assertion.

Finally, the R-394 tensor-code hierarchy is an exact adversarial endpoint.
It is axis symmetric and has proper slabs and full forward/adjoint
channels in every axis at every depth.  It nevertheless has no common
one-automorphism, same-row realization.  Its Bernoulli temporal lift is
mixing of all orders and has product separated graph clusters.  Therefore
no argument using only finite commutativity, static projectivity,
stationary order symmetry, or extremality inside a symmetric convex set
can supply the missing one-`Z` provenance.

No simultaneous physical block direction and no unrestricted
multiple-mixing conclusion are obtained.

---

## 1. Finite sum grids and the precise provenance classes

For a finite depth-scale tuple `m=(m_1,...,m_d)` and a cell
`w=(w_1,...,w_d) in [r]^d`, put

```text
tau_w(m)=sum_(a=1)^d p_(w_a)(m_a).                    (1.1)
```

The finite graph joining is

```text
Delta_m=Law((T^(tau_w(m))x)_(w in [r]^d)).            (1.2)
```

Permuting the scale variables and applying the same permutation to the
word coordinates gives the literal finite identity

```text
(P_sigma)_*Delta_(m_1,...,m_d)
 =Delta_(m_(sigma^(-1)1),...,m_(sigma^(-1)d)).        (1.3)
```

The chamber `eta_(d,pi)` is obtained by choosing an ordinary diagonal
sequence whose scale growth realizes the iterated order `pi`.  Equation
(1.3) gives

```text
(P_sigma)_*eta_(d,pi)=eta_(d,sigma pi).               (1.4)
```

The following four objects have different provenance and will not be
identified below.

```text
ordinary chamber:
  eta_(d,pi) in C_([r]^d)(T);

uniform priority barycenter:
  bar eta_d=(1/d!)sum_pi eta_(d,pi)
           in K_([r]^d)(T);

Cartesian product with separate clocks:
  tensor_pi eta_(d,pi),
  a cluster for a product-group action with one clock per factor;

marked priority law:
  tilde eta_d=(1/d!)sum_pi delta_pi tensor eta_(d,pi),
  whose priority coordinate is invariant under the diagonal T-action.
                                                               (1.5)
```

Here `C` denotes the unweighted graph-cluster set and `K` its closed
convex graph hull.  Only the first line has the required ordinary
one-clock provenance.  The second is a finite convex average.  The third
uses a higher-rank clock unless all factor configurations coincide.  The
fourth is nonergodic under the diagonal action whenever the priority mark
is nontrivial, and hence is not mixing.

At finite scales the normalized uniform grid sum is

```text
r^(-d/2)sum_w h o T^(tau_w(m))
 =R_(m_d)...R_(m_1)h,
R_m=r^(-1/2)sum_(i<r)U_T^(p_i(m)).                    (1.6)
```

All `R_m` commute.  This is why the axis-invariant statistic in (1.6) has
the physical moment identities of R-438 and R-446.  It does not make the
complete grid law in (1.2) invariant under (1.3) with the cell tests held
fixed.

---

## 2. The common-clock theorem for Cartesian products

Let `V` be any finite coordinate set.  For an integer tuple
`n=(n_v)_(v in V)`, write

```text
Delta_n^T=(x |->(T^(n_v)x)_(v in V))_*mu.             (2.1)
```

### Proposition 2.1 (diagonal products repeat one cluster)

For every `q>=1`, under the regrouping

```text
(X^q)^V isomorphic to (X^V)^q,
```

one has the exact finite identity

```text
Delta_n^(T^(times q))=(Delta_n^T)^(tensor q).         (2.2)
```

Consequently, if graph laws of `T^(times q)` along one sequence of tuples
converge to

```text
rho_1 tensor ... tensor rho_q,
```

then all factor marginals are equal:

```text
rho_1=...=rho_q=rho
```

for one graph cluster `rho` of `T`, and the limit is `rho^(tensor q)`.

#### Proof

The `j`-th source coordinate of `x in X^q` is independent of every other
source coordinate and, at every output cell `v`, is acted on by the same
power `T^(n_v)`.  This proves (2.2) before taking a limit.  If the displayed
product limit exists, its marginal on every source-factor output is the
same weak limit of `Delta_n^T`; hence all `rho_j` coincide.  QED.

### Corollary 2.2 (priority products require independent clocks)

If two chambers `eta_(d,pi)` and `eta_(d,sigma)` are different, their
Cartesian product cannot be obtained as a graph cluster of
`T times T` by applying one common integer tuple to both factors.

It can be obtained from the product-group action of `Z^2`: at output cell
`w`, use the vector time

```text
(tau_w^(pi)(k),tau_w^(sigma)(k)).                     (2.3)
```

This is not a power of one automorphism.  Iterating the two clocks gives
the same change of category.

Replacing the equal factors by powers

```text
T^(c_1) times ... times T^(c_q)                       (2.4)
```

does not select prescribed priority chambers.  It asks for one tuple
`n(k)` such that the multiplier configurations `c_j n(k)` have all the
desired limits simultaneously.  No known consequence of qualitative
mixing supplies that simultaneous-multiplier statement, and multiplying a
sum grid by a scalar does not permute its chronological scale order.

---

## 3. A mixing cyclic root and the residue-routing theorem

The most economical attempt to hide several clocks inside one
automorphism is a finite cyclic root.  Define `S` on `(X^q,mu^q)` by

```text
S(x_0,x_1,...,x_(q-1))
  =(T x_(q-1),x_0,...,x_(q-2)).                       (3.1)
```

Then

```text
S^q=T^(times q).                                      (3.2)
```

Since a nonzero power of a mixing automorphism is mixing and finite
products of mixing automorphisms are mixing, `S^q` is mixing.  It follows
that `S` is mixing.

For `n=qk+c`, `0<=c<q`, the `j`-th output factor of `S^n` has the form

```text
(S^n x)_j=T^(k+epsilon_(j,c))x_(j-c mod q),
epsilon_(j,c) in {0,1}.                               (3.3)
```

Only two features of (3.3) matter: the source factor is determined by
`c=n mod q`, and after fixing `c` all time exponents differ from `k` by a
constant depending only on the output factor.

Let `V=[r]^d`.  Its axis lines form a connected hypergraph.  Say that a
law `zeta` on `(X^q)^V` has a **visible proper-top line** in output factor
`j` if, on every axis line `L`, there are centered bounded functions
`(f_v)_(v in L)` such that

```text
int product_(v in L) f_v(x_(v,j)) d zeta !=0,         (3.4)
```

while every proper subconfiguration of that line has product law.  A
proper-product nonproduct line joining has this property after choosing a
nonzero rectangle coefficient of its Hoeffding-top part.

### Theorem 3.1 (residue routing kills a top line)

Assume `T` is mixing of every order below `r`.  Let integer tuples

```text
(n_v^(m))_(v in V)
```

be pairwise separated, and suppose their `S`-graph laws converge to a law
`zeta` having a visible proper-top line in every output factor.  Then,
after discarding finitely many `m`,

```text
n_v^(m) is congruent to n_u^(m) mod q
for every u,v in V.                                  (3.5)
```

After passage to a further subsequence on which the common residue is
constant, write

```text
n_v^(m)=q k_v^(m)+c.
```

There is one `T`-graph cluster `rho` along `(k_v^(m))` for which

```text
zeta=rho^(tensor q).                                  (3.6)
```

In particular a cyclic root cannot realize a Cartesian product of
distinct priority chambers while retaining their nonzero line defects.

#### Proof

There are finitely many residue patterns on `V`.  If (3.5) fails
infinitely often, pass to a subsequence on which a fixed nonconstant
pattern

```text
c_v=n_v^(m) mod q
```

occurs.  Connectivity gives an axis line `L` on which at least two
residues occur.

Fix an output factor `j`.  Formula (3.3) partitions the variables on `L`
according to their source factors `j-c_v mod q`.  Distinct source factors
are independent under `mu^q`, so the correlation in (3.4) is, at every
finite stage, a product over the nonempty residue classes.

Each residue class is a proper subset of the `r`-cell line.  If it has at
least two cells, pairwise separation of the `n_v^(m)` and equality of
their residues imply separation of the corresponding integers
`k_v^(m)`.  Mixing of `T` at that proper order makes its centered
correlation tend to the product of the means, which is zero.  A singleton
factor is already zero because its test is centered.  Hence the whole
line correlation tends to zero, contradicting (3.4).  Thus every line has
constant residue, and connectedness gives (3.5) on all of `V`.

Fix the common residue `c`.  In (3.3), every output cell in a fixed output
factor now uses one fixed source factor and has exponent
`k_v^(m)+epsilon_(j,c)`.  The added exponent is common to all cells of
that factor, so diagonal invariance removes it.  Different source factors
are independent.  The finite graph law is therefore exactly

```text
(Delta_(k^(m))^T)^(tensor q).
```

Compactness supplies a sublimit `rho`, and the assumed limit plus
Proposition 2.1 gives (3.6).  QED.

### Remark 3.2 (finite permutation clocks)

The same proof applies to

```text
(Sx)_j=T^(a_j)x_(sigma^(-1)j)                         (3.7)
```

on a finite product.  On a cycle `C` of length `ell_C`, the residue
`n mod ell_C` selects the source factor and `S^(ell_C)` applies the same
nonzero total power `T^(sum_(j in C)a_j)` to every coordinate of the
cycle.  Mixing rules out zero cycle totals.  A visible top line forces a
constant residue on the grid for every cycle.  Thus the permutation part
cannot encode different priorities; at most, distinct cycles leave a
simultaneous finite family of scalar-multiplier cluster problems of the
type in (2.4).

---

## 4. Uniform priority: exact endpoint geometry

Let `Pi_d` be uniform on `Sym(d)`.  For an axis `a`, write

```text
I_a={a is the oldest axis of Pi_d},
O_a={a is the newest axis of Pi_d}.                   (4.1)
```

For `d>=2`, elementary counting gives

```text
P(I_a)=P(O_a)=1/d,
P(I_a intersection O_a)=0,                           (4.2)
```

and, for `a!=b`,

```text
P(I_a intersection O_b)=1/[d(d-1)].                  (4.3)
```

In the marked Hilbert space, let

```text
e_(a,-)=1_(I_a),             e_(a,+)=1_(O_a).
```

Then

```text
||e_(a,-)||_2=||e_(a,+)||_2=d^(-1/2),
<e_(a,-),e_(a,+)>=0,                                  (4.4)
```

and the normalized correlation between `e_(a,-)` and `e_(b,+)` for
`a!=b` is

```text
1/(d-1).                                               (4.5)
```

Thus averaging priorities does not put the two endpoint clauses on the
same marked sector.  For the same axis their certified sectors are
orthogonal; switching to a different axis has a coefficient which tends
to zero with depth.  Multiplying by `d` or `d-1` to retain a nonzero
coefficient is not a state-preserving contraction.

This is only an endpoint-mark calculation; it does not claim that every
unmarked cochannel matrix coefficient has the bound (4.5), because the
cell array may itself reveal part of the priority.  R-376 identifies that
posterior information exactly as a Jensen gap.  The point is narrower:
the certified inner and outer statements occupy disjoint components
before any unproved posterior cancellation is invoked.

The marked mixture

```text
tilde eta_d=(1/d!)sum_pi delta_pi tensor eta_(d,pi)   (4.6)
```

retains every chamber identity in its correct flag.  Under the diagonal
`T`-action, `Pi_d` is invariant.  Therefore (4.6) is not ergodic, hence
not mixing, when the mark is nontrivial.  Deleting the mark gives the
unmarked barycenter, but R-376's two-chamber covariance identity shows
that nonlinear product or conditional-independence statements need not
survive that deletion.

---

## 5. Følner averages and stationary total orders

Let `Ord(Z)` be the compact standard Borel space of strict total orders on
`Z`, and let the shift act by translation of the labels.

### Proposition 5.1 (a stationary order has no endpoints)

If `nu` is shift invariant on `Ord(Z)`, then `nu`-almost every order has
neither a least nor a greatest element.

#### Proof

Let `M_k` be the event that `k` is the least element.  The events `M_k`
are pairwise disjoint, and shift invariance gives them a common
probability `p`.  For every `N`,

```text
(2N+1)p=nu(union_(|k|<=N)M_k)<=1,
```

so `p=0`.  The event that some least element exists is the countable union
of the `M_k` and has measure zero.  The argument for a greatest element is
identical.  QED.

The proposition applies to every ergodic component of `nu`, not only to
the original stationary measure.  It also applies to the exchangeable
random order obtained from iid continuous priorities.  Every finite
restriction of that order is uniform on `Sym(d)`, but globally it has no
endpoint.

Consider a finite interval of `d` depth positions with its oldest and
newest boundary flags, and average its translates over a Følner interval.
Only two translates per position can put a prescribed depth at a boundary;
the boundary density is at most `2/d`.  Any stationary weak limit
therefore loses the endpoint mark exactly as in Proposition 5.1.  Rooting
the limiting order at its least or greatest element is not a Palm
construction with positive intensity: the conditioning event has
probability zero.

There is also a provenance loss before stationarity.  A Følner average of
ordinary graph laws is a convex average in the graph hull.  It need not be
an ordinary graph cluster.  Passing to an extreme invariant component of
the stationary average gives an extreme point of a different convex set;
it neither restores the original unweighted cluster tag nor guarantees
the nonlinear proper-block marginal identities.

---

## 6. The two-sided inverse limit and its two natural actions

The uniform marked chambers are projectively consistent: restricting a
uniform order to a smaller finite set is again uniform, and the chamber
face maps restrict the order.  One may therefore form a standard
two-sided marked inverse limit on the countable cell set

```text
I_fin={w in [r]^Z: w_q=0 for all but finitely many q}. (6.1)
```

Use an iid-priority order `Theta` on `Z`; conditional on every finite
axis set `F`, give the corresponding finite grid the chamber law indexed
by `Theta|F`.  Kolmogorov consistency gives a marked law `nu_infty`.
Its unmarked finite marginals are precisely the priority barycenters.

There are two immediate candidate dynamics.

### 6.1 Diagonal original-time action

Apply `T` to every cell and leave `Theta` fixed.  The order is a
nonconstant invariant factor, so the marked system is not ergodic.  After
deleting the mark, one has only the convex barycenter laws; no ordinary
same-row realization has been created.

### 6.2 Pure depth shift

Shift the depth coordinate of every finite-support word and shift
`Theta`.  The all-zero word is fixed.  Hence its cell variable

```text
X_0,            0=(...,0,0,0,...),                    (6.2)
```

is invariant under the pure depth shift.  Unless the base probability
space is trivial, this action is not ergodic and therefore not mixing.

One can remove this immediate invariant by composing the depth shift with
the diagonal `T`-action.  That construction is genuine but exposes the
old compatibility problem rather than solving it.

---

## 7. Skew stationarization and the grouped diagonal criterion

Let `sigma` be the depth shift and `D` the diagonal action of `T` on the
unmarked inverse-limit array.  Assume the unmarked law is invariant under
both and put

```text
S=D sigma=sigma D.                                    (7.1)
```

Then `S` is an invertible measure-preserving `Z`-action.  For bounded
cylinder functions `F,G`, supported on finite sets of depth axes `A,B`,
one has the exact identity

```text
<F,U_S^nG>
 =int F(X_A) G(D^n X_(B+n)) dnu_infty.                (7.2)
```

For large `|n|`, the axis sets `A` and `B+n` are disjoint.  Axis symmetry
can then identify their joint static law with one fixed finite
priority-barycenter law.  It does not remove `D^n` in (7.2).  Thus mixing
of `S` is equivalent, by cylinder density, to factorization of all the
grouped diagonal correlations in (7.2).

Already complete-line cylinders isolate the issue.  Let `L_a` extract the
`r` cells on depth axis `a`, and let

```text
kappa=(L_0,L_1)_*nu_infty.                            (7.3)
```

Every nonzero pair of depth axes has the same two-line law by symmetry.
For bounded `H,K` on `X^r`, (7.2) gives, after relabelling the distant
axis,

```text
int H(L_0) K(L_n after D^n)dnu_infty
 =int H(z) K((T^(times r))^n z') d kappa(z,z').       (7.4)
```

Twofold mixing of `T` controls (7.4) only when `H,K` are one-cell tests or
when the joint law has an independently proved product decomposition.  It
does not control arbitrary complete-line tests.  Requiring (7.4) to tend
to

```text
lambda(H)lambda(K)                                    (7.5)
```

is a diagonal-cluster mixing assertion of exactly the type in R-437's
rectangular normal form.  If the diagonal line system has a nonconstant
invariant top-sector function represented in `kappa`, (7.4) fails
immediately.

Consequently the statement

```text
the skew-stationarized S is mixing
```

is not a free consequence of stationarity, the finite commuting sum-grid,
or twofold mixing of `T`.  Establishing it for every cylinder in (7.2)
would supply the missing complete-block compatibility theorem.  Assuming
it in order to return a physical direction is circular.

---

## 8. The common symmetric quotient

Let

```text
Q_d:X^([r]^d)->X^([r]^d)/Sym(d)                       (8.1)
```

be the measurable quotient by depth-axis permutations.  From (1.4),

```text
(Q_d)_*eta_(d,pi)=:nu_d                               (8.2)
```

is independent of `pi`.  Thus `nu_d` is the same postprocessed law of
every ordinary chamber.  Every axis-invariant bounded grid statistic has
the same law in all orders.  In particular the uniform complete-grid
polynomials of R-438/R-446 lie in this quotient algebra.

This is the canonical automatic order erasure supplied by finite
commutativity and chamber covariance.  It is not the desired symmetric
self-joining for two reasons.

1. `Q_d` acts on the entire `r^d`-cell output.  It is not of the form
   `q^(times [r]^d)` for a factor map `q:X->Y`, so (8.2) is not an
   off-diagonal self-joining of a factor transformation with the old cell
   directions retained.
2. The quotient has no labelled axis.  A complete slab family and a face
   embedding require choosing one axis.  Marking an axis together with
   whether it is oldest or newest reconstructs the endpoint events of
   Section 4.  A value-dependent selector from the cell array is not a
   fixed power-row coordinate map and its posterior can carry the R-376
   Jensen defect.

Hence (8.2) rigorously explains why symmetric scalar statistics survive
the orientation audit, while arbitrary complete-face tests do not.

---

## 9. Extreme symmetric selection does not restore origin

Let `K_d` be a compact convex graph hull invariant under `Sym(d)`.  Its
fixed-point set

```text
K_d^sym={rho in K_d: P_sigma*rho=rho for all sigma}  (9.1)
```

is nonempty and compact convex.  Choosing an extreme point of `K_d^sym`
does not make it extreme in `K_d`.  The elementary exact model is

```text
K=[-1,1],       sigma(x)=-x,
K^sym={0}.                                             (9.2)
```

The unique point `0` is extreme in the fixed set and is the barycenter of
the two extreme points of `K`.  Thus Milman's inclusion of extreme graph-
hull points in the unweighted cluster set cannot be applied to an extreme
point of the symmetric slice.

Nor does symmetry alone preserve the nonlinear endpoint identities.  The
R-376 two-chamber law gives an explicit finite stress.  For fair signs and
`0<t<1`, put

```text
P_theta(a,b,c)=1/8(1+t theta ac)(1-t theta bc),
theta in {+1,-1}.                                     (9.3)
```

In each marked chamber, `A` and `B` are conditionally independent given
`C`.  The symmetric barycenter is

```text
bar P(a,b,c)=1/8(1-t^2ab),                            (9.4)
```

and satisfies

```text
Cov_(bar P)(A,B|C)=-t^2.                              (9.5)
```

Thus even exact chamberwise conditional independence can be destroyed by
deleting the symmetric mark.  This stress is not asserted to have one-`T`
origin; it invalidates only the convex/extreme-selection inference.

Even if a symmetric point of the unweighted cluster set were found, one
would still have to prove that its fixed labelled direction has both the
proper complete-block law and the reducing forward/adjoint recursion.
R-376 shows that axis symmetry and unweighted provenance are separate
requirements from those nonlinear identities.

---

## 10. The all-depth static stress

R-394 provides, for every `r>=3`, the finite-group hierarchy

```text
V_d=W_r^(tensor d),
W_r={u in F_2^r:sum_i u_i=0}.                         (10.1)
```

Haar measure on `V_d`, with independent rational cell noise, has all of
the following properties simultaneously:

```text
axis and label symmetry;
proper complete-slab productness in every axis;
all projective face laws;
conditional-iid stars;
full forward and adjoint face-channel identities in every axis;
zero cross-face operators and all finite static Gram positivity;
a nonzero visible pure-top line coefficient.          (10.2)
```

This is strictly stronger static compatibility than a successful
depth-order symmetrization would seek.  It supplies no automorphisms
`S_d` and no common marked integer row for which

```text
eta_(d+1)
 =lim_m(id,S_d^(p_1(m)),...,S_d^(p_(r-1)(m)))_*eta_d. (10.3)
```

The natural Bernoulli temporal lift of `eta_d` is mixing of all orders and
its separated graph clusters are product, not `eta_(d+1)`.  Therefore
(10.2) is an exact stress against every argument which tries to infer
(10.3) from static stationarity, symmetry, positive moment tables,
endpoint averaging, or finite commuting diagrams.

Together with Theorem 3.1, this separates the two natural escape routes:

* finite clock routing preserves genuine one-`Z` provenance but collapses
  all priorities to one common chamber;
* static/order symmetrization can make all directions compatible, but
  loses the common one-automorphism marked-row realization.

---

## 11. Quantifier and category audit

1. Every chamber used in Sections 1 and 8 is first obtained by an ordinary
   pairwise-separated integer tuple.  The priority barycenter is formed
   only afterward and is never called an ordinary cluster.
2. Proposition 2.1 is a finite identity.  It uses one common integer
   tuple in all Cartesian factors.  Independent chamber tuples are
   explicitly classified as a higher-rank action.
3. The cyclic root in Section 3 is one fixed invertible mixing
   automorphism.  Negative times satisfy the same residue/source formula
   by using `S^(-1)`; no positive-time chamber is assumed.
4. Theorem 3.1 uses mixing below `r` only on proper subsets of an `r`-cell
   line.  This is licensed after choosing a least failed order.  It never
   assumes order-`r` mixing.
5. Residues are stabilized only after passing to a subsequence of a finite
   pattern set.  Since a claimed graph limit persists on every
   subsequence, a nonconstant pattern would contradict its nonzero line
   coefficient.
6. Proposition 5.1 concerns every stationary total-order law, including
   each ergodic component.  It does not identify Cesaro convergence with
   ordinary convergence.
7. The inverse limit uses the countable finite-support cell set (6.1), so
   standardness is retained.  The pure depth shift has the explicit
   invariant root variable; no nonseparable boundary is invoked.
8. The skew action `D sigma` is not declared mixing.  Equation (7.2) is
   its exact cylinder criterion and (7.4) displays the first grouped
   diagonal test.
9. The quotient in Section 8 preserves only axis-invariant whole-grid
   observables.  It is not promoted to a coordinatewise dynamical factor
   or a labelled joining direction.
10. The extreme-point example and (9.3)--(9.5) test convex selection only.
    They are not claimed to be off-diagonal limits.
11. The R-394 hierarchy is used precisely as a static stress.  Its missing
    common automorphism is retained explicitly, and its Bernoulli lift is
    not misidentified with the desired hierarchy.

**Status.**  Completed common-clock, cyclic-routing, endpoint-dilution,
stationary-order, inverse-limit, skew-shift, symmetric-quotient, and
extreme-selection audits.  The strongest new physical statement is the
cyclic-root routing theorem: a connected grid carrying nonzero proper-top
line interactions forces the finite permutation clock to be constant and
hence yields only a tensor power of one chamber.  No depth
stationarization considered here supplies one genuine off-diagonal block
direction with both inner properness and outer forward/adjoint recursion.
