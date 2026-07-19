# R-215: cyclic-root synchronization of the complete partite hypergraph

## 0. Exact outcome

Fix `r>=3`.  Suppose that along a sequence `m->infinity`

```
lambda_m=(T^(n_0(m)),...,T^(n_(r-1)(m)))_*mu -> lambda,
min_(i!=j)|n_i(m)-n_j(m)| -> infinity,                    (0.1)
```

and that every proper marginal of `lambda` is product.  Let centered real
`f_i`, `|f_i|<=1`, satisfy

```
rho_m = integral product_(i<r) f_i(T^(n_i(m))x) dmu(x)
      -> rho != 0.                                          (0.2)
```

For every fixed `q>=2` this note constructs:

* one finite product probability space `X^N`;
* one invertible mixing automorphism `S_q` of that space, with a positive
  power equal to the diagonal Cartesian power of `T`;
* one fixed observable `F_(i,q)` for each role `i<r`; and
* integer orbit times `k_(i,a)(m)`, `a in [q]`,

such that the `rq` variables

```
F_(i,q) o S_q^(k_(i,a)(m))                                (0.3)
```

converge jointly to a separately exchangeable, pairwise independent
`r`-partite array `(Z_(i,a))`.  Every one of its `q^r` transversal
`r`-tuples has the same centered top moment

```
E product_(i<r)(Z_(i,a_i)-1) = epsilon^r rho.              (0.4)
```

For every transversal, all physical time differences in (0.3) tend to
infinity.  The formulas work without normalizing the `n_i(m)` and when
some or all of them are negative.

Thus the simultaneous one-orbit requirement in R-214 can be met after
replacing full vertex exchangeability by separate role exchangeability.
That replacement loses nothing at the bounded endpoint: a separately
exchangeable pairwise-independent bounded array has transversal top moment
at most `1/q`.  What remains missing is exactly a bound on the local vertex
observables uniform in `q`; the explicit `F_(i,q)` below have exponentially
growing norm and exhibit the same mass-escape boundary as R-214.

## 1. Difference codes

Put

```
M_i=(2q)^i,
c_(i,a)=1+a M_i,                    i<r, 0<=a<q,
C=1+(q-1)(2q)^(r-1),
H=2C+1.                                                   (1.1)
```

All codes lie in `{1,...,C}`.  Their rolewise nonzero difference sets are
disjoint.  Precisely, if

```
M_i(a-b)=M_j(c-d),  i!=j,  |a-b|,|c-d|<=q-1,              (1.2)
```

then both sides are zero.  Indeed, for `j>i`, a nonzero equality would give

```
|a-b|=(2q)^(j-i)|c-d| >= 2q,
```

contrary to `|a-b|<=q-1`.  Also every difference has absolute value less
than `H/2`.  Consequently congruence modulo `H` between differences from
two distinct roles implies equality as integers, and hence both
differences are zero.

This elementary code is the collision-free ingredient.  It replaces the
overdetermined demand that one global scalar label make every uncoloured
`r`-set an affine copy of the bad row.

For the smallest nontrivial test `r=3,q=2`, the role code sets are

```
{1,2}, {1,5}, {1,17},   H=35,
```

with nonzero differences `{+-1}`, `{+-4}`, `{+-16}`.  Direct substitution
in (3.5) shows that an edge cycle has its unique three-way collision at the
transversal carrying that edge's three labels.

## 2. One mixing cyclic root

Let

```
E=[q]^r,             Omega=X^(E x Z/HZ),
nu=mu^(E x Z/HZ).                                      (2.1)
```

Write a point as `x=(x_(e,s))`.  Define `S_q` independently on every
`e`-cycle by

```
(S_q x)_(e,s) = x_(e,s+1),             0<=s<H-1,
(S_q x)_(e,H-1) = T x_(e,0).                             (2.2)
```

It is an invertible measure-preserving automorphism and

```
S_q^H = T^(Cartesian (H q^r)),                           (2.3)
```

the diagonal Cartesian power of `T` on all coordinates.  Since a finite
Cartesian power of a mixing automorphism is mixing, the right side of
(2.3) is mixing.  This implies that `S_q` is mixing.  Explicitly, write any
integer sequence `ell->+infinity` as `ell=H d+s`,
`0<=s<H`.  Along a fixed residue class,

```
integral A (B o S_q^ell) dnu
 = integral A ((B o S_q^s) o (S_q^H)^d) dnu
 -> integral A dnu integral B dnu.                       (2.4)
```

There are only `H` residue classes.  The same calculation for
`ell->-infinity`, or invertibility, gives two-sided mixing.

For every integer `k` one has the exact coordinate formula, using Euclidean
division,

```
(S_q^k x)_(e,s)
 = T^( floor((s+k)/H) ) x_(e,[s+k]_H).                    (2.5)
```

Thus (2.5), including negative `k`, is not an asymptotic tower formula.

## 3. Fixed role observables and arbitrary signed bad times

Fix `0<epsilon<1` and put

```
p_(i,e)=H-c_(i,e_i),
F_(i,q)(x)=product_(e in E)
             (1+epsilon f_i(x_(e,p_(i,e)))),              (3.1)
k_(i,a)(m)=H(n_i(m)-1)+c_(i,a).                           (3.2)
```

The system and the observables in (3.1) depend on `q`, but not on `m`.
For `Delta_i=c_(i,a)-c_(i,e_i)`, equations (2.5)--(3.2) give

```
(S_q^(k_(i,a)(m))x)_(e,p_(i,e))
 = T^(n_i(m)+floor(Delta_i/H)) x_(e,[Delta_i]_H).          (3.3)
```

In particular, if `a=e_i`, then `Delta_i=0` and the factor is exactly

```
T^(n_i(m)) x_(e,0).                                      (3.4)
```

No sign condition on `n_i(m)` was used.

### Collision lemma

Fix a full query `(a_0,...,a_(r-1))`.  In the cycle indexed by `e`, the
role-`i` factor in (0.3) uses position

```
[M_i(a_i-e_i)]_H.                                        (3.5)
```

Two distinct roles use the same position if and only if both positions are
zero, equivalently

```
a_i=e_i and a_j=e_j.                                     (3.6)
```

This is exactly (1.2), together with the `H/2` bound.  Within one role,
two distinct vertex labels also give distinct positions.  Therefore, in
the complete joint array of all `rq` variables, the cycle `e` has the
following exact structure:

* the `r` distinguished vertices `(i,e_i)` meet at coordinate `(e,0)` and
  see the graph row `(T^(n_i(m))x_(e,0))_(i<r)`;
* every other vertex factor uses its own coordinate, distinct from `(e,0)`
  and from all other such factors.

The latter coordinates are independent `mu` variables.  The extra exponent
in (3.3) is either `n_i(m)` or `n_i(m)-1`, but invariance of `mu` makes its
one-coordinate law independent of that choice.

## 4. The limiting complete partite package

Different `e`-cycles are independent.  The collision lemma says that the
joint law at stage `m` is a finite product in which, for each `e`, exactly
one distinguished `r`-tuple has law `lambda_m`, and every nuisance factor
is an independent one-coordinate `mu` variable.  Hence (0.1) gives ordinary
joint convergence of all `rq` displayed scalar variables.  The limit can
be described as follows: for each `e in [q]^r`, take independently

* one `lambda`-sample `(x_(e,i))_(i<r)`, used at vertex `(i,e_i)`; and
* independent private `mu`-samples for every vertex `(i,a)` with `a!=e_i`.

At vertex `(i,a)`, multiply all its factors
`1+epsilon f_i(.)` over `e in E`.  Call the result `Z_(i,a)`.

Independent permutations of the `q` labels in each role merely permute the
edge set `[q]^r` and its private variables.  The limit array is therefore
separately exchangeable.  It is pairwise independent: two vertices in the
same role always use distinct coordinates, while vertices in distinct
roles can share only distinguished coordinates of a `lambda`-sample, whose
two-coordinate marginal is product.

More generally, fix `I subset [r]` and labels `(a_i)_(i in I)`.  In an edge
cycle `e`, the only nonprivate shared factor is the role set

```
J_e={i in I:e_i=a_i}.                                    (4.1)
```

If `I` is proper, so is every `J_e`; centering and the product proper
marginal of `lambda` make the expectation of that edge factor equal to
one.  If `I=[r]`, exactly the edge `e=(a_0,...,a_(r-1))` has `J_e=[r]`.
It follows that for every one of the `q^r` transversals,

```
E product_(i in I) Z_(i,a_i) = 1,                    I proper [r],
E product_(i<r) Z_(i,a_i) = 1+epsilon^r rho.               (4.2)
```

Inclusion-exclusion gives (0.4).  Thus the defect is not confined to a
matched diagonal of the label array: it occurs on all `q^r` independently
rematched transversals.

The physical times for such a transversal obey

```
k_(i,a_i)(m)-k_(j,a_j)(m)
 = H(n_i(m)-n_j(m))+c_(i,a_i)-c_(j,a_j).                  (4.3)
```

Hence every pairwise difference tends to infinity in absolute value.
Times within one role have fixed differences, but they are used only as
auxiliary replicas and their independence is exact from disjoint Cartesian
coordinates; no mixing assertion is applied to those pairs.

## 5. The separately exchangeable bounded endpoint

The full vertex symmetry of R-214 is unnecessary.

### Proposition 5.1

Let `(Y_(i,a):i<r,a<q)` be separately exchangeable under independent
permutations of the `q` labels in every role.  Assume distinct vertex
variables are pairwise independent.  Let

```
H_(i,a)=h_i(Y_(i,a)),   E H_(i,a)=0,   |H_(i,a)|<=M_i.      (5.1)
```

Then the common transversal moment satisfies

```
|E product_(i<r) H_(i,a_i)| <= (product_(i<r) M_i)/q.      (5.2)
```

#### Proof

Set `R_i=sum_(a<q)H_(i,a)` and denote the common transversal moment by
`gamma`.  Separate exchangeability gives

```
q^r gamma=E product_(i<r)R_i.                             (5.3)
```

Pair independence within each role and centering give

```
E R_i^2=q E H_(i,0)^2 <= q M_i^2.                        (5.4)
```

Cauchy--Schwarz on `R_0,R_1` and the deterministic bounds
`|R_i|<=qM_i` for `i>=2` yield

```
q^r |gamma|
 <= (E R_0^2 E R_1^2)^(1/2) product_(2<=i<r)||R_i||_infty
 <= q^(r-1) product_(i<r)M_i.                             (5.5)
```

Divide by `q^r`.  QED.

## 6. Why this is not yet a contradiction

The functions used in the synchronized package are bounded for each fixed
`q`, but not uniformly:

```
0<F_(i,q)<=(1+epsilon)^(q^r),
|Z_(i,a)-1|<=B_q:=max(1,(1+epsilon)^(q^r)-1).              (6.1)
```

Applying (5.2) to the centered `Z` variables only gives

```
|epsilon^r rho| <= B_q^r/q,                               (6.2)
```

which is vacuous.  The original `f_i` are uniformly bounded, but a single
copy of `f_i` selects only one edge coordinate.  It retains the bad moment
on one designated transversal and loses separate exchangeability across
all `q^r` transversals.  Multiplying over every edge restores the uniform
transversal defect and necessarily creates the growing local state in
(6.1).

There is also an exact coalition-local stress against a tempting majority
decoder.  In the noisy-parity law

```
P(G=g,X_1=x_1,...,X_(r-1)=x_(r-1))
 = 2^(-r)(1+rho g product_(1<=i<r)x_i),                   (6.3)
```

every proper subset of the remote roles is product and independent of
`G`.  For independent edge copies, if a vertex receives from each edge
only a proper subset of that edge's remote roles, its entire incident
input sigma-field is independent of `G`, by factorization edge by edge.
Consequently `E(G D)=0` for every bounded decoder `D` measurable at that
vertex.  The signal `E(G product_i X_i)=rho` appears only after all matched
remote roles of one edge are co-located, or after a cross-vertex operation
matches them by their edge label.  Thus a BSC-majority construction does
not furnish the missing vertex-local bounded decoder.

Thus R-215 removes the one-orbit synchronization gap, in a role-coloured
form already sufficient for the `1/q` contraction.  It does not supply the
remaining uniformly bounded local decoder, and it does not exchange a
`q`-limit with the graph-row limit: `q` is fixed first, the ordinary
`m->infinity` limit is taken, and only the exact finite inequality (5.2)
would subsequently be used as `q->infinity`.

Within this route the missing uniform decoder is theorem-strength: if it
retained a nonzero fraction of (0.4), Proposition 5.1 would immediately
exclude the assumed least-order bad row.  It is false for the displayed
generic likelihood package without an additional off-diagonal-origin
identity, by (6.1) and the mass-escape computation of R-214.

## 7. Scope audit

* `S_q`, its underlying finite product, and `F_(i,q)` may depend on `q`;
  none depends on the row stage `m`.
* All `q^r` transversal choices retain the same defect.  The construction
  is not restricted to a matched-label diagonal.
* Every transversal has pairwise-separated physical orbit times by (4.3).
  Same-role auxiliary times need not separate because their coordinate
  sigma-algebras are disjoint exactly.
* Formula (2.5) proves the construction for arbitrary signed times and for
  both directions of mixing.
* The automorphism is one fixed mixing cyclic root on a finite Cartesian
  product for each `q`; all variables are literal powers of that one
  automorphism, not independently chosen commuting coordinate maps.
* No claim of a uniform decoder, a uniform `L^p` bound, or a complete proof
  is made.  The surviving requirement is the bounded-decoding requirement
  of R-214 alone.
