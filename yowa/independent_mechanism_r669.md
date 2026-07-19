# R-669: paraproduct collisions and singular convex graph tangents

## Scope and checkpoint verdict

Fix `r>=3` and a mixing probability automorphism `T`.  This checkpoint tests
one operation only: expand a least-order correlation by the common maximal
level in one fixed finite-algebra martingale filtration.  It is independent
of real stability, spectral polymeasures, junction-tree gluing, Stein common
shifts, tensor rematching, inducing, toric minors, and regeneration.

The exact new identity is the maximal-level paraproduct formula (2.2) and its
quantified collision bound (2.4).  Its immediate energy-escape consequence
must **not** be counted as a new compactness theorem: it meets the already
registered R-362/R-597 moving-innovation obstruction.  Shifting the same
filtration along `T` gives the exact averaged ledger (4.3), but does not give
tightness.  Section 5 records a literal Bernoulli cycle on which a collision
of size one is merely transported to a later level for every filtration
shift.  Thus this WIP checkpoint calls for a pivot after registering only the
paraproduct identity and the shifted-filtration no-go.  Sections 7--10 make
that pivot to radial convex tangents of the proper-marginal transportation
fibre and their incompatibility with invariant absolutely continuous
perturbations of a genuine graph joining.

## 1. Least failed order and arbitrary signed times

Assume orders below `r` mix and order `r` fails.  Event witnesses and
centering give fixed real functions

```text
f_i=1_(A_i)-mu(A_i),       int f_i dmu=0,       |f_i|<=1,
```

and a subsequence of pairwise-separated signed rows on which

```text
int product_i U^(n_i^(m)) f_i dmu -> rho != 0.                 (1.1)
```

Indeed, after expanding the centered indicators, every proper nonconstant
role term tends to zero by the corresponding lower mixing order; a
subsequence then fixes a nonzero limit of the remaining top term.

Pass to one chronological permutation, translate all times by the earliest
one, and relabel the readers.  Then

```text
t_0^(m)=0<t_1^(m)<...<t_(r-1)^(m),
min_(i<j)(t_j^(m)-t_i^(m))->infinity.                          (1.2)
```

This uses invariance only; negative and interlaced input times have not been
discarded.  Put `X_i^(m)=U^(t_i^(m))f_i`.

## 2. Exact maximal-level paraproduct identity

Choose once and for all finite sigma-algebras

```text
F_0={empty,X} subset F_1 subset F_2 subset ...,
sigma(union_k F_k)=B modulo null sets.                         (2.1)
```

Write `E_k=E(.|F_k)` and `D_k=E_k-E_(k-1)`.  For arbitrary centered
bounded `X_0,...,X_(r-1)` and every finite `K`, expansion by the largest
martingale level gives the exact identity

```text
int product_i E_K X_i dmu
 =sum_(k=1)^K sum_(S subset [r], |S|>=2)
    int [product_(i in S) D_k X_i]
        [product_(j notin S) E_(k-1)X_j] dmu.                 (2.2)
```

Indeed, group the ordinary expansion by its maximal level `k` and by the set
`S` of roles attaining that level.  If `S={i}`, every other factor is
`F_(k-1)`-measurable, and conditioning `D_kX_i` on `F_(k-1)` makes that term
zero.  This proves (2.2), including the possibly multi-role martingale shell.

If `|X_i|<=1`, choose any pair in `S`, use Cauchy--Schwarz for that pair,
`|D_kX|<=2`, and `|E_(k-1)X|<=1`.  Thus

```text
|term(k,S)|
 <=2^(|S|-2) sum_({i,j} subset S) ||D_kX_i||_2||D_kX_j||_2.  (2.3)
```

For each fixed pair `{i,j}` the sum of its coefficients is

```text
sum_(S superset {i,j}) 2^(|S|-2)=3^(r-2).
```

Consequently

```text
|int product_i E_KX_i dmu|
 <=3^(r-2) sum_(k=1)^K sum_(i<j)
       ||D_kX_i||_2 ||D_kX_j||_2.                            (2.4)
```

Letting `K->infinity` is legitimate separately for each fixed tuple of
functions: `E_KX_i->X_i` in `L2`, the products converge in `L1` by a
telescoping bound, and the right side has a finite monotone limit by
Cauchy--Schwarz and martingale Parseval.  No row-uniform `K` is asserted.

## 3. What the bad row forces, and the moving-K quantifier

For every fixed `k` and every moving role `i>=1`, mixing against the finitely
many atoms of `F_k` gives

```text
||E_k U^(t_i^(m))f_i||_2 -> 0,
||D_k U^(t_i^(m))f_i||_2 -> 0.                               (3.1)
```

Thus every fixed finite collection of the terms in (2.2) vanishes on the
row.  On the other hand, for all large `m`, (1.1) and the infinite version
of (2.4) imply

```text
sum_(k>=1) sum_(i<j)
 ||D_kX_i^(m)||_2 ||D_kX_j^(m)||_2
 >= |rho|/[2*3^(r-2)].                                      (3.2)
```

For a finite formulation, first fix `m` and only then choose `K_m` so that
`sum_i ||X_i^(m)-E_(K_m)X_i^(m)||_2<|rho|/4`; (2.4) then gives a comparable
lower bound through level `K_m`.  In general `K_m->infinity`.  Choosing `K`
before `m` would reverse the quantifiers and is invalid.

This is a maximal-scale **collision** statement, sharper in form than raw
single-role energy escape, but it supplies no tight level and no fixed
lower-order reader.

## 4. Shifting the same filtration

For `a in Z`, use the translate

```text
F_k^(a)=U^a F_k,       D_k^(a)=U^a D_k U^(-a).                (4.1)
```

Then, exactly,

```text
||D_k^(a) U^t f||_2=||D_k U^(t-a)f||_2.                      (4.2)
```

The scalar correlation is independent of the filtration.  Applying (2.4)
for every `a` and averaging over any nonempty finite `A subset Z` yields

```text
|int product_i X_i dmu|
 <= 3^(r-2)/|A| sum_(a in A) sum_(k>=1) sum_(i<j)
    ||D_k U^(t_i-a)f_i||_2 ||D_k U^(t_j-a)f_j||_2.           (4.3)
```

Equation (4.3) is the exact shifted-filtration mass ledger.  Qualitative
mixing kills each fixed `(a,k)` or each fixed `k` after a suitable finite
average, but it gives no interchange of the infinite `k` sum with the row
or shift average.

## 5. Exact finite Bernoulli no-go for shifted tightness

Let `(Z_v)_(v in Z)` be iid fair signs and let `T` be the Bernoulli shift.
Choose distinct integer vertices `v_0,...,v_(r-1)` and put

```text
X_i=Z_(v_i) Z_(v_(i+1 mod r)).                                (5.1)
```

Every proper product of the `X_i` has mean zero, while

```text
product_i X_i=1.                                             (5.2)
```

Take `F_0` trivial and
`F_k=sigma(Z_v: |v|<=k-1)`.  For its translate centered at `a`, a vertex
appears at level `1+|v-a|`.  Select a farthest cycle vertex.  Both incident
edge variables have their nonzero martingale jump at the final shell (ties
only add more simultaneous roles).  Hence the right side of (4.3) retains
collision load at least one for every `a`; averaging shifts only transports
the collision in `k`.

For any one prescribed physical time tuple, define the fixed role reader by
pulling (5.1) back through its assigned time.  This realizes the complete
proper-product/top-parity table inside an all-orders-mixing Bernoulli
automorphism.  The readers depend on that frozen tuple.  Combining
infinitely many disjoint circuits into one bounded fixed reader forces a
summable/square-summable lane budget, so this construction does not make a
persistent nondecaying row.

## 6. WIP verdict and required pivot

The maximal-level identity (2.2), constant `3^(r-2)`, signed-time ledger,
and shifted-filtration formula are exact.  There is no new tightness lemma
beyond R-362/R-597: (5.1)--(5.2) defeats the proposed shift averaging at
every finite catalogue.  A continuation of R-669 must therefore pivot to an
operation that couples different escaping levels by a one-`T` identity,
rather than rename the escape as compactness.

## 7. Pivot: radial tangents in the proper-marginal fibre

This section abandons filtrations.  The arbitrary signed row enters only
through the cluster table obtained after the sorting/rerooting ledger in
Section 1; none of the convex claims assumes that the original times were
positive.  Let `A_i` be finite alphabets, let
`q=product_i p_i` have full support, and let `V_top` be the vector space of
real arrays `h` whose marginal on every proper set of roles is zero.  The
affine fibre of probability tables having exactly the proper marginals of
`q` is

```text
(q+V_top) intersect {p(a)>=0 for every a}.                    (7.1)
```

For `0!=h in V_top`, consider its radial line `p_lambda=q+lambda h`.  Its
maximal positive parameter is exactly

```text
lambda_+(h)=min_(a:h(a)<0) q(a)/[-h(a)].                      (7.2)
```

The set in (7.2) is nonempty because `sum_a h(a)=0`.  For
`0<=lambda<=lambda_+`, `p_lambda` is a probability table with every proper
marginal equal to that of `q`; at `lambda_+` at least one cell is zero.  This
is a radial boundary point, not a claim that every such point is exposed or
extreme.

For the fair binary pure-top line the formula is especially transparent:

```text
p_lambda(x)=2^(-r)[1+lambda*kappa product_i x_i],
lambda_+=1/|kappa|.                                          (7.3)
```

Thus every nonzero soft pure-top table has an exact linear hardening to a
parity face without changing any proper marginal.  No likelihood powers,
replicas, stability, or toric minor are used in (7.1)--(7.3).

At a least failed row, take fixed finite partitions of the event witnesses
and pass to the limiting table `p`.  Lower-order mixing says exactly that
`p=q+h` with `h in V_top`; no finite prelimit table `p_m` is asserted to
have exact product proper marginals.  Formula (7.2) applies to the limiting
direction.  In particular, it is not silently applied to an approximate
finite table.

The binary fibre is one-dimensional, but the operation is not a disguised
binary parity argument.  If every alphabet has size `d_i`, then
`dim(V_top)=product_i(d_i-1)`: tensor products of centered one-role contrast
bases form a basis.  The checker verifies two independent radial directions
in the eight-dimensional ternary three-role fibre, including their exact
boundary parameters and all proper marginals.

## 8. The invariant graph tangent cone is exactly zero

For an integer tuple `n=(n_0,...,n_(r-1))`, write

```text
Phi_n(x)=(T^(n_0)x,...,T^(n_(r-1))x),
J_n=(Phi_n)_*mu.                                              (8.1)
```

Because one coordinate of `Phi_n` is invertible, `Phi_n` is a measurable
isomorphism from `(X,mu,T)` onto the graph system
`(X^r,J_n,T^times r)`.  Mixing implies ergodicity.  Consequently:

### Proposition 8.1 (zero invariant absolutely continuous tangent)

If a finite signed measure `sigma` satisfies

```text
sigma << J_n,        (T^times r)_*sigma=sigma,
sigma(X^r)=0,                                               (8.2)
```

then `sigma=0`.

Indeed `d sigma/dJ_n` pulls back under `Phi_n` to an invariant `L1(mu)`
function.  Ergodicity makes it constant, and zero total mass makes that
constant zero.  Equivalently, every invariant probability measure
absolutely continuous with respect to `J_n` is `J_n` itself.

This is the convex-geometric provenance constraint.  The abstract
proper-marginal fibre has the nonzero radial tangents (7.1), whereas every
finite genuine graph joining has no nonzero invariant absolutely continuous
tangent at all.  Tangent cones therefore need not pass to a weak graph
limit.

## 9. Exact cost of trying to repair a frozen radial tilt

Let `w>=0` be a bounded density on `X`, `int w dmu=1`.  Reweighting the
source and pushing it through `Phi_n` gives

```text
(Phi_n)_*(w mu).                                             (9.1)
```

For a finite tuple table, choosing `w` constant on tuple cells implements a
target table `p'` only when `p'<<p_n`; explicitly the cell weight is
`p'(a)/p_n(a)` on cells with positive `p_n(a)`.  If `p_n` has a zero cell,
no ratio is defined there and no domination or radial hardening is claimed.
Even in the full-support case, Proposition 8.1 says that a nonconstant tilt
cannot be diagonally invariant under the original `T`.

The canonical attempt to repair invariance is the Følner density

```text
w_N=N^(-1)sum_(a=0)^(N-1) U^a w.                             (9.2)
```

It obeys the exact boundary estimate

```text
||Uw_N-w_N||_1
 =N^(-1)||U^Nw-w||_1 <=2/N.                                 (9.3)
```

For the frozen row observable `F_n=product_i U^(n_i)f_i`, however, its gain
is exactly

```text
int F_n(w_N-1)dmu
 =N^(-1)sum_(a=0)^(N-1)
   [int F_n U^a w dmu-int F_n dmu].                          (9.4)
```

For each fixed `n` and bounded `w`, twofold mixing of the two fixed block
readers, or the mean ergodic theorem, makes (9.4) tend to zero as
`N->infinity`.  Hence exact invariance permits no radial gain, while
asymptotic invariance obtained by a long average dilutes every fixed gain.
On a moving bad row both `F_(n^(m))` and its cell density `w_m` move, so
qualitative mixing gives no uniform threshold in `(m,N)`.  The order of
limits proved here is `m` fixed, then `N->infinity`; reversing it would be a
uniform moving-reader assertion of theorem strength, and is not used.

## 10. Finite realization versus persistent provenance

The binary line (7.3) is realized at every one frozen time tuple inside a
Bernoulli automorphism.  Take independent fair vertex signs on an `r`-cycle
and an independent sign `B` with `E B=kappa`; put

```text
X_0=B Z_(v_0)Z_(v_1),
X_i=Z_(v_i)Z_(v_(i+1 mod r)),        1<=i<r.                 (10.1)
```

Every proper product moment is zero and `product_iX_i=B`, so the law is
exactly (7.3) at `lambda=1`.  Pulling each `X_i` back through its prescribed
physical time makes fixed readers for that frozen catalogue.  Moving to
`lambda_+` merely changes the one auxiliary bias and remains a finite
Bernoulli realization.

This does not contradict Proposition 8.1.  Changing the Bernoulli bias
changes the ambient invariant law; it is not an invariant density
perturbation of one fixed graph joining.  Nor does (10.1) produce one fixed
reader catalogue with a nondecaying infinite separated row.  Disjoint-lane
superposition pays a boundedness or square-summability budget, while reuse
of one lane gives only its finite quotient configurations.

A fixed independent full-support output noise would make zero cells
positive, but it does not license the missing reweighting.  More precisely,
choose once, independently of the row, strictly positive finite stochastic
matrices `K_i` which have full column rank.  Every proper marginal is then
carried to the corresponding product output marginal, while the top signed
direction is sent linearly to `(tensor_i K_i)h`.  The tensor channel is
injective, so a nonzero chosen finite interaction remains nonzero, and
strict positivity gives a full-support output law.  On the binary line a
fixed BSC with nonzero sign responses `beta_i` sends `kappa` exactly to
`kappa product_i beta_i`; this identity is checked.  None of this makes a
radial endpoint of the noisy table into an invariant perturbation of the
original graph joining.
This channel calculation is only a fixed product-extension stress test; it
does not claim that auxiliary noise is present in the original `T`.

The convex operation therefore gives a new audit of the first gap: abstract
proper-independent fibres can be radially hardened exactly, but one-`T`
graph provenance forbids the corresponding local invariant tangent.
Følner symmetrization has the exact tradeoff (9.3)--(9.4).  Closing the gap
would require a singular, origin-compatible deformation retaining a fixed
amount of radial gain while becoming invariant; no such deformation is
assumed or renamed as a joining lemma.

## 11. Second pivot: the exact singular decomposition

There is nevertheless a useful theorem about such singular directions.  It
does not construct the desired deformation.

### Proposition 11.1 (singular mass of an invariant deformation)

Let `J` be an ergodic invariant probability measure for a measurable
invertible map `S`, and let `eta` be any other `S`-invariant probability
measure.  Then there are a unique `alpha in [0,1]` and, when `alpha<1`, an
invariant probability `eta_perp` singular to `J` such that

```text
eta=alpha J+(1-alpha)eta_perp.                              (11.1)
```

If `eta` and `J` obey the same collection of linear marginal constraints,
then `eta_perp` obeys them too.  For every real `F` with `|F|<=1`,

```text
|eta(F)-J(F)|<=(1-alpha)*2.                                 (11.2)
```

Thus a correlation change of size `delta` costs singular mass at least
`delta/2`.

**Proof.**  Take the Lebesgue decomposition of `eta` relative to `J`.
Invariance of both measures and uniqueness of the decomposition make its
absolutely continuous and singular parts invariant.  The density of the
absolutely continuous part is therefore an invariant `L1(J)` function, so
ergodicity makes it the constant `alpha`.  Normalize the singular part.
Linear marginal constraints pass through (11.1), and (11.2) is immediate.
QED.

For `J=J_n`, Proposition 11.1 strengthens Proposition 8.1 in the only
possible direction: every exact invariant deformation splits into the old
graph plus a genuinely singular joining.  It is explicitly an
absolute-continuity/singular-decomposition statement, not a classification
of singular self-joinings.

## 12. Pairwise singular graph roots and a catalogue budget

Two graph joinings `J_n,J_m` are mutually singular whenever their difference
vectors are not equal up to a common translation.  Indeed choose `i,j` with

```text
n_j-n_i != m_j-m_i.                                        (12.1)
```

An element in the intersection of the two graph supports would give a point
fixed by the nonzero power
`T^((n_j-n_i)-(m_j-m_i))`.  A mixing automorphism is aperiodic unless the
space is the trivial one-point system, which cannot carry a bad row; hence
that intersection has measure zero for either graph law.

It follows that if `(J_(n^s))_s` are distinct normalized graph roots and one
invariant probability `eta` has decompositions

```text
eta=alpha_s J_(n^s)+(1-alpha_s)eta_(s,perp),                 (12.2)
```

then

```text
sum_s alpha_s<=1.                                           (12.3)
```

This is just countable additivity on disjoint carrier sets, but it is a
fixed-system provenance budget: no one invariant deformation can retain a
uniform positive absolutely continuous fraction of infinitely many
different graph roots.  It says nothing against a deformation which is
purely singular relative to every root.

## 13. Exact finite deformation with a singular component

The linear obstruction is already sharp on a two-shape finite catalogue.  On a Bernoulli
shift use two independent coordinate lanes.  For two normalized shapes

```text
n^0=(0,10,30),             n^1=(0,50,90),                   (13.1)
```

put a minimal three-edge Walsh cycle in lane `s`, pulled back through the
three times of `n^s`.  Choose the address vertices generically so that the
lane-`s` cycle cancels only at shape `n^s` within this two-shape catalogue.
Let the role reader be the sum of its two lane monomials with coefficients

```text
alpha_(*,0)=(1/4,1/4,1/4),
alpha_(*,1)=(1/2,1/4,1/4).                                 (13.2)
```

Every reader has supremum norm at most one.  Walsh orthogonality gives, for
every proper nonempty role set, zero moment at both shapes, while the two
top moments are exactly

```text
c(n^0)=1/64,                 c(n^1)=1/32.                   (13.3)
```

The checker uses explicit integer addresses and verifies every lane subset,
every mixed-lane term, both top coefficients, and the supremum budgets.
The graph laws `J_(n^0)` and `J_(n^1)` are mutually singular by (12.1), so

```text
eta_theta=(1-theta)J_(n^0)+theta J_(n^1)                    (13.4)
```

is an exact invariant deformation with a singular component.  The selected
coefficient of `eta_theta` is `(1-theta)/64+theta/32`, while all selected
proper moments stay zero.  Relative to `J_(n^0)`, its absolutely continuous
mass is exactly `1-theta` and its singular component is `theta J_(n^1)`;
symmetrically,
relative to `J_(n^1)` its absolutely continuous mass is `theta` and its
singular component is `(1-theta)J_(n^0)`.

This is deliberately finite.  A finite Walsh compiler can prepare any
finite list of such singular directions by fresh lanes.  Infinite fixed
readers must pay their coefficient/supremum budget, and (12.3) prevents a
common invariant measure from retaining uniformly positive, or more
generally nonsummable, graph-root mass across distinct shapes.  It does not
forbid positive mass at every root: for pairwise singular roots the measure
`eta=sum_(s>=1)2^(-s)J_(n^s)` has exactly those positive summable AC masses.
A persistent purely singular deformation remains outside
both arguments.  The proved result is therefore the zero AC tangent,
quantified singular-mass lemma, and finite sharpness construction—not an
equivalent product-joining assertion.

## 14. Frozen verdict and gap classification

The two proved operations have different status.

1. The maximal-level paraproduct identity (2.2) and constant `3^(r-2)` are
   exact, but their collision escape is in the R-362/R-597 innovation
   family.  The shifted-filtration ledger adds no tightness theorem.
2. The convex pivot proves the radial boundary formula, the zero invariant
   AC tangent of every graph root, the Følner tradeoff, the quantified
   singular decomposition, and the packing budget `sum_s alpha_s<=1`.
   The packing bound is only linear.  It gives no contradiction because a
   candidate invariant measure may be singular to every graph root, so all
   `alpha_s` may be zero.

The Bernoulli cycle, binary/ternary transportation fibres, finite cyclic
Følner ledger, noisy channel, and two-shape Walsh compiler are the exact
tests.  No persistent singular deformation has been constructed, and no
existence or compactness of one is assumed.  The first unproved assertion is
whether one fixed mixing scalar automorphism supplies any additional
compatibility among the purely singular parts arising from its whole
off-diagonal graph sequence.  This question is not resolved here and is not
presented as a lemma equivalent to the conjecture.
