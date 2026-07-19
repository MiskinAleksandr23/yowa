# R-373 — Typed response circuits, parastrophe schedules, and the role-address lock

## 0. Scope and outcome

Let `r=s+1>=3` be a least possibly failed order.  Use a normalized bad
row

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)| -> infinity,                (0.1)
```

and a proper-product cluster joining `lambda`.  Let `B_i` be the
threshold-minimal response factors of R-207, represented by
`pi_i:X->Z_i`.  R-292 gives

```text
join_(j!=i) B_j=A                                      (i<r)           (0.2)
```

and hence same-point internal divisions

```text
pi_i(x)=F_i((pi_j(x))_(j!=i))             mu-a.s.    (0.3)
```

The compressed external line joining need not have any division.  This
round tests whether deliberately changing target orientations and
parastrophes from one ordered graph depth to the next can nevertheless
externalize (0.3).

There are six exact conclusions.

1. A legitimate permutation of a physical graph row permutes its cell
   address and its response-factor type **together**.  On an axis line the
   underlying incidence set is always

   ```text
   {(physical position j, factor type j):j<r}.         (0.4)
   ```

   A line-by-line or depth-by-depth schedule of coordinate permutations
   merely reorders this set.  It never puts `B_i` at a cell originally in
   role `j!=i`.  The latter operation is a type recoloring, not a
   parastrophe of the graph joining.
2. Consequently the finite typed closure theorem of R-321 is unchanged
   even if every physical line is presented in a separately chosen order
   and every target parastrophe is used.  Starting with all factor
   components on the open core `{0,...,s-1}^d`, the exact closure is

   ```text
   full states on the open core,
   plus pi_s at cells with exactly one s-coordinate.  (0.5)
   ```

   In particular no factor component at a cell with two or more terminal
   coordinates is obtained.  This is proved below directly from the
   scheduled exponent table.  It already grants hard external divisions;
   the actual soft line has fewer pointwise rules.
3. The four-atom typed soft model of R-292 detects both possible illegal
   steps exactly.  For its external density

   ```text
   1+rho a(x_0)b(x_1)c(x_2),       0<|rho|<1,         (0.6)
   ```

   one has

   ```text
   E(a(X_0)|X_1,X_2)=rho b(X_1)c(X_2),
   E Var(a(X_0)|X_1,X_2)=1-rho^2.                    (0.7)
   ```

   Thus even the complete remote full states do not determine the target
   response factor.  Every finite conditionally-iid replica schedule still
   has strictly positive posterior error.  Moreover, independently
   recoloring the three fixed physical cells by a nontrivial role
   permutation changes the top moment from `rho` to zero.  Honest
   coordinate permutation leaves it equal to `rho`.
4. Ordered conditional-expectation contractions do produce fixed response
   functions **after** the corresponding inner limit.  At a physical
   finite stage, however, the contracted coalition remains a function of
   several moving cell times.  For every finite scheduled grid one can
   choose the nested scales so that all distinct cell times are separated
   by an arbitrarily large amount.  A block containing two such cells
   cannot be one translate of a fixed finite-mask observable.  Hence no
   finite parastrophe/cylinder/product schedule turns an `r`-cell top
   interaction into a fixed lower-order separated power correlation.
5. Putting two axes at one common scale is genuinely different from the
   ordered construction; it cannot be obtained by changing the order of
   presentation.  At common scale the pair-sum resonance classes are
   matchings, and every translated star still meets exactly `r` different
   classes.  Lower-order mixing therefore stops one block short.  Shared
   cells expose different typed factors, not one common factor value.
6. The nonmedial order-six Latin table passes every hard line,
   parastrophe, shared-middle evaluation, and seven-line circuit used by a
   finite scheduled argument, while the missing second evaluation fails
   with probability `16/81`.  It does **not** have the one-`T` graph
   origin.  Conversely, the finite-prefix theorem of R-307 gives literal
   same-`T` exponent grids, inside all-orders-mixing systems, arbitrarily
   close to any fixed strict-soft scheduled diagram; the system and
   placement may change with the requested prefix.  These two checks
   isolate exactly what neither stress supplies: one fixed transformation,
   one fixed factor placement, and ordinary-limit coherence through
   unboundedly many depths or a same-scale diagonal.

The sharp no-go is therefore finite.  A successful continuation must use
an infinite/common-scale statement which is not a finite composition of
parastrophes and ordered conditional expectations.  In particular it must
prove either uniform posterior hardening for the **one-line** channel, a
fixed-test diagonal-versus-iterated limit theorem, or a fixed-offset
compactness statement for the moving coalition.  None follows from
(0.2)--(0.3) or from a finite schedule.

All exponent arguments below use absolute differences.  Negative,
interlaced, and arbitrarily signed rows are retained.

---

## 1. The internal circuit and the external channel

Pass to the threshold-minimal factor `A` and write

```text
lambda_m=(x |-> (T^(p_i(m))x)_(i<r))_*mu -> lambda.  (1.1)
```

Every proper coordinate marginal of `lambda` is product.  For role `i`,
let

```text
Q_iG(x)=E_lambda(G(X_(-i))|X_i=x)                    (1.2)
```

and let `B_i` be the completed factor generated by the range of `Q_i`.
Choose standard factor maps

```text
pi_i:(X,A,mu)->(Z_i,beta_i).                         (1.3)
```

The compressed internal and external laws are

```text
kappa=(pi_0,...,pi_s)_*mu,
eta=(pi_0,...,pi_s)_*lambda.                         (1.4)
```

R-292 gives Borel maps `F_i` satisfying (0.3) under `kappa`.  Disintegrate
the external law in orientation `i` as

```text
eta(dz_i,dz_(-i))
 =beta_i(dz_i)K_i(z_i,dz_(-i)).                     (1.5)
```

For bounded `G` on the remote typed roles,

```text
Q_i(G o pi_(-i))=K_iG o pi_i.                       (1.6)
```

The exact rebased graph identity is the following.  Put

```text
Delta_(j|i)(m)=p_j(m)-p_i(m),
Y_i^m=x,       Y_j^m=T^(Delta_(j|i)(m))x.            (1.7)
```

Then for every fixed bounded `h` on `X` and every bounded remote product
`G=product_(j!=i)g_j`,

```text
lim_m int h(x)G((pi_j(Y_j^m))_(j!=i))dmu(x)
 =int h(x)K_iG(pi_i(x))dmu(x).                      (1.8)
```

Equation (1.8) is the conditional-expectation rule licensed in an ordered
graph construction.  It is not the pointwise identity

```text
pi_i(x)=D((pi_j(Y_j^m))_(j!=i)),                    (1.9)
```

nor does it put `K_iG` in the multiplicative domain of the line channel.
The internal equation (0.3) instead reads

```text
pi_i(x)=F_i((pi_j(x))_(j!=i));                      (1.10)
```

all inputs in (1.10) have the same exponent.  Confusing (1.8) with
(1.10) is precisely the proposed externalization.

---

## 2. Exact scheduled cell and exponent tables

Fix a finite depth `d` and row stages `m_1,...,m_d`.  A physical cell has
address

```text
u=(u_1,...,u_d) in [r]^d
```

and carries the complete source state

```text
X_u=T^(tau_u)x,
tau_u=sum_(a=1)^d p_(u_a)(m_a).                     (2.1)
```

This loses no rerooting freedom.  If axis `a` is rebased at role `t_a`,
replace its summand by `p_(u_a)(m_a)-p_(t_a)(m_a)`.  The second term is
independent of the cell address, so the whole grid is changed by one
common translation.  Every incidence pair and every cell-time difference
below is unchanged.  A different target may likewise be chosen when a
particular line is tested; that is a change of variables, not a type
recoloring.

For an axis `a`, fix the other coordinates `v=u_(-a)` and put

```text
C_(a,v)=sum_(b!=a)p_(u_b)(m_b).                     (2.2)
```

The underlying typed axis row is exactly

```text
L_(a,v)=
 ((tau_(v,a,j), pi_j(X_(v,a,j))))_(j<r)
 =((C_(a,v)+p_j(m_a),pi_j(T^(C_(a,v)+p_j(m_a))x)))_(j<r).
                                                               (2.3)
```

Here `(v,a,j)` denotes insertion of `j` in coordinate `a`.

### Lemma 2.1 (role-address lock)

Let `sigma in S_r` be any coordinate permutation chosen for the particular
line `(a,v)`.  The permuted presentation of (2.3) is

```text
((C_(a,v)+p_(sigma(k))(m_a),
  pi_(sigma(k))(X_(v,a,sigma(k)))))_(k<r).           (2.4)
```

Thus a coordinate permutation preserves the incidence pairs

```text
{((v,a,j),j):j<r}.                                  (2.5)
```

The tuple

```text
(pi_(sigma(k))(X_(v,a,k)))_(k<r)                    (2.6)
```

is a different, type-recolored line and is not obtained from (2.3) by a
coordinate permutation, a common translation, or a parastrophe.

#### Proof

A coordinate permutation sends entry `k` of the new presentation to old
entry `sigma(k)`.  Both its exponent and its factor map therefore acquire
the same index `sigma(k)`, which is (2.4).  A parastrophe merely chooses
which one of these already designated entries is solved for.  It does not
replace the factor map attached to a fixed old entry.  Formula (2.6)
changes only the second index and hence is not a reindexing of the tuple.
QED.

Lemma 2.1 is line-local.  Therefore `sigma` may depend arbitrarily on the
axis, the parallel-line address, the depth, and all earlier scheduling
choices; the conclusion remains (2.5).

### 2.1 Ordered limits

Take the scale limits only in their declared nested order.  At the moment
axis `a` is sent to infinity, all tests and all earlier scale values are
fixed.  After rebasing at any chosen target entry, (1.8) applies.  A
coordinate permutation changes only the order in which the same terms are
written.  No equality between two different nestings and no convex average
over their orders is used.

For a rooted tree of line insertions, write `R_e` for the response passed
from a gate `e` to its parent.  If `e` has target role `i_e` and remote
subresponses `R_(e,j)`, the ordered conditional-expectation recursion is

```text
R_e(z_(i_e))
 =K_(i_e)(tensor_(j!=i_e) R_(e,j))(z_(i_e)).         (2.7)
```

Equation (2.7) is exact after the children limits have been taken.  At a
finite physical stage, the tensor on its right is still evaluated on the
different cells of an axis line.  A scheduled parastrophe changes the
chosen `i_e`, but it does not turn those cells into one cell.

Random-priority symmetrization from R-361 does not enlarge this calculus.
The lock (2.5) holds separately in every order chamber.  Averaging the
chambers is a convex mixture after the nested limits, not one ordinary
graph insertion; conditional-expectation channels and multiplicative
domains do not average into a pointwise division.  We therefore neither
average schedules nor identify two different ordered laws.

---

## 3. Finite closure is invariant under every legitimate schedule

To give the schedule every possible advantage, assume temporarily that
the external line `eta` is a hard full-division relation.  This assumption
is stronger than the actual soft setting.

Use the open core

```text
O_d={0,...,s-1}^d.                                  (3.1)
```

Initially reveal every component at every open cell:

```text
C_0={(u,k):u in O_d, k<r}.                          (3.2)
```

Close under the two rules:

```text
external line:
  if (u^(a<-j),j) is known for all j!=k,
  infer (u^(a<-k),k);                               (3.3)

internal circuit:
  if (u,j) is known for all j!=k,
  infer (u,k).                                      (3.4)
```

Every coordinate ordering and every external parastrophe on every
parallel line is already included in (3.3), by Lemma 2.1.

### Theorem 3.1 (schedule-invariant finite closure)

For every `r=s+1>=3` and every finite `d`, the least closure of (3.2) under
(3.3)--(3.4) is

```text
C_d=C_0 union
 { (u,s): exactly one coordinate of u equals s }.   (3.5)
```

In particular, for `d>=2`, no component of the far cell is known:

```text
((s,...,s),k) notin C_d                   (k<r).     (3.6)
```

#### Proof

Every element on the right of (3.5) is derivable.  If the unique terminal
coordinate of `u` is axis `a`, apply (3.3) on that axis with target `s`;
all premises lie in the open core.

Let `D` denote the right side of (3.5), and put

```text
q(u)=|{a:u_a=s}|.                                   (3.7)
```

We show that `D` is closed.  Consider an external inference along axis
`a`.

* If the target position is `s`, its premises have `q(u)-1` terminal
  coordinates.  All of them lie in `D` only when `q(u)-1=0`; the inferred
  value is then exactly the second family in (3.5).  If `q(u)-1=1`, each
  premise cell has only its type-`s` component known, whereas the premises
  demand the `r-1>=2` distinct types `j!=s`; they cannot all be present.
  For more terminal coordinates none is present.
* If the target position is `k<s`, the premise at position `s` has one
  more terminal coordinate.  It belongs to `D` only when the target cell
  is already in the open core, in which case the conclusion was already
  known.

At a one-terminal cell `D` contains only one component.  Since an internal
inference needs the other `r-1>=2` components, (3.4) adds nothing.  At a
cell with at least two terminal coordinates it contains no component.
Thus `D` is closed.  It contains the initial set and every one of its extra
elements was derived, proving (3.5).  QED.

Theorem 3.1 is a formal no-go for every finite schedule of honest role
permutations and parastrophes.  Allowing the illegal recoloring (2.6) would
change the inference rules and can close some small arrays, but Section 4
shows that the recolored rule is false even in the sharp four-atom model.

---

## 4. The four-atom strict-soft stress

Let

```text
X=F_2^2,       x=(u,v),       mu=uniform,
a(x)=(-1)^u,   b(x)=(-1)^v,   c(x)=a(x)b(x).         (4.1)
```

The internal factor maps are

```text
B_0=sigma(a),       B_1=sigma(b),       B_2=sigma(c). (4.2)
```

Any two join to the full four-atom algebra, and under the internal law

```text
a(x)b(x)c(x)=1.                                     (4.3)
```

For `0<|rho|<1`, define the external law by

```text
d eta_rho/d(mu^3)
 =1+rho a(x_0)b(x_1)c(x_2).                         (4.4)
```

It has product proper marginals and exactly the typed response factors in
(4.2).

### Proposition 4.1 (one sample and every finite bouquet remain soft)

Under `eta_rho`,

```text
E(a(X_0)|X_1,X_2)=rho b(X_1)c(X_2),                 (4.5)
E Var(a(X_0)|X_1,X_2)=1-rho^2>0.                    (4.6)
```

For `N` conditionally iid remote replicas over `A=a(X_0)`, put

```text
Z_t=b(X_1^t)c(X_2^t).                               (4.7)
```

Then

```text
P(Z_t=z|A=a)=1/2(1+rho a z),                        (4.8)

E(A|Z_1=z_1,...,Z_N=z_N)
 = [product_t(1+rho z_t)-product_t(1-rho z_t)]
   /[product_t(1+rho z_t)+product_t(1-rho z_t)].    (4.9)
```

The modulus in (4.9) is strictly below one for every finite `N` and every
observation.  In fact the posterior probability of either target sign is
at least

```text
e_N=[1+((1+|rho|)/(1-|rho|))^N]^(-1)>0.             (4.10)
```

Consequently no finite ordered bouquet, even after arbitrary internal
XOR parastrophes at its cells, determines the root response factor.

#### Proof

Conditioning (4.4) on the two remote full states gives (4.5).  Squaring
the conditional mean gives `rho^2`, proving (4.6).  The product sign in
(4.7) is fair and its likelihood is (4.8).  Bayes' formula gives (4.9),
and the largest possible likelihood ratio is the `N`th power in (4.10).
Internal parastrophes are deterministic changes of the two-bit name at
one already sampled cell; they do not create an additional external
sample or remove the strict positivity of either likelihood.  QED.

The same conclusion holds for the complete mixed-orientation hierarchy of
R-292, not just for one bouquet.  Under its finite law

```text
kappa(dz_0,dz_1,dz_2)
 product_(i=0)^2 product_(t=1)^(N_i)
 K_i(z_i,dy^(i,t)),                                  (4.10a)
```

every conditional kernel in (4.10a) has density between
`1-|rho|` and `1+|rho|` relative to its remote product marginal.  If
`N=sum_i N_i`, conditional laws of all the displayed replicas for any two
of the four possible internal root states are therefore equivalent, with
likelihood ratio bounded between

```text
((1-|rho|)/(1+|rho|))^N
and ((1+|rho|)/(1-|rho|))^N.                         (4.10b)
```

Hence no nonconstant function of the internal root tuple is measurable
from any finite collection of replicas in arbitrary target orientations.
Applying any same-cell internal division to a replica is only a measurable
postprocessing of an already observed full state and preserves this
equivalence.

The corresponding response equations are

```text
K_0(b tensor c)=rho a,
K_1(a tensor c)=rho b,
K_2(a tensor b)=rho c.                              (4.11)
```

Thus a correctly typed external response crossing contributes a strict
factor `rho`; a same-cell internal character multiplication contributes
factor one.  A finite response tree can approximate a root by accumulating
many samples, but no finite number puts the root character in a
multiplicative domain.

### Proposition 4.2 (illegal recoloring is detected exactly)

Let `chi_0=a`, `chi_1=b`, `chi_2=c`.  For a permutation `sigma in S_3`,

```text
int product_(j=0)^2 chi_(sigma(j))(x_j)d eta_rho
 =rho product_(j=0)^2 <chi_(sigma(j)),chi_j>_(L2(mu))
 =rho 1_{sigma=id}.                                 (4.12)
```

On the other hand the honestly permuted presentation satisfies

```text
int product_(k=0)^2 chi_(sigma(k))(x_(sigma(k)))d eta_rho
 =rho.                                              (4.13)
```

#### Proof

Expand the density (4.4).  The product-law term has zero mean.  The
interaction term factors coordinatewise, and the three nontrivial
characters of `F_2^2` are orthonormal, giving (4.12).  Formula (4.13) is
the original product with its factors reordered.  QED.

This is the promised stress of the role-address lock: a nontrivial
recoloring of fixed physical cells destroys the very defect the schedule
was supposed to transport.

### 4.1 Finite same-`T` check

The static law (4.4) is not asserted to be an off-diagonal cluster of a
mixing automorphism.  There is nevertheless a sharp finite-origin check.
Fix a finite scheduled depth, finitely many orientations and conditional
replicas, a finite list of named partitions, a separation threshold `L`,
and `epsilon>0`.  Encode (4.3) as a deterministic same-site name relation.
The cyclic microstate/varying-conjugate theorem used in R-307 supplies an
invertible all-orders-mixing automorphism `T_epsilon`, one finite name, and
literal integer powers such that

```text
X_u=T_epsilon^(tau_u)X,
tau_u=sum_a p_(u_a)(m_a)                             (4.14)
```

for every named cell, all additive identities in (4.14) are exact, all
distinct named times are more than `L` apart, the internal name identity
is exact, and the requested finite laws are within `epsilon` in total
variation of the strict-soft diagram.

For a fixed schedule the Bayes gap (4.10) is positive and Bayes risk on a
finite alphabet is Lipschitz under total variation.  Taking `epsilon`
small preserves a positive posterior error.  Hence no conclusion obtained
from a uniform finite estimate in the named atom probabilities and the
exact additive address identities can force a deterministic decoder.

This is not a multiple-mixing counterexample: `T_epsilon`, the conjugating
placement, and the long powers may change with the finite request.  The
only unchecked datum is simultaneous coherence of all requests inside one
fixed `T` and one fixed factor algebra.

---

## 5. Why finite contraction does not give a lower-order power row

The first contraction already displays the problem.  In the four-atom
model set

```text
W_m=b(T^(p_1(m))x)c(T^(p_2(m))x).                   (5.1)
```

Then the external cluster has

```text
lim_m int a(T^(p_0(m))x)W_m(x)dmu(x)=rho.           (5.2)
```

Although the internal division is `a=bc`, its two inputs in (5.1) are at
different times.  There is no licensed replacement of `W_m` by
`a o T^(q(m))`.  Equation (5.2) is the original three-cell correlation,
not a twofold correlation with a fixed second observable.

The same fact has an exact finite-depth exponent form.

### Lemma 5.1 (fixed-mask grouping criterion)

Let `S` be a finite set of distinct scheduled cell addresses.  Suppose a
monomial/cylinder expression on the cells in one block `S_0 subset S` is
one translate of a fixed finite-mask observable.  Then, after matching its
fixed mask, every pair `u,v in S_0` satisfies

```text
tau_u-tau_v
 =sum_a[p_(u_a)(m_a)-p_(v_a)(m_a)] =d_(u,v),        (5.3)
```

where `d_(u,v)` is independent of the chosen graph stages.

Conversely, fixed relations (5.3) are the exponent condition needed to
package those named cylinder coordinates into one fixed translated block.

#### Proof

A translate of a fixed cylinder with mask offsets `(d_l)` is sampled at
times `q+d_l`.  Differences of any two sampled times are therefore the
fixed differences `d_l-d_l'`.  This proves necessity.  If (5.3) holds,
choose one cell as anchor and use the fixed relative offsets to define the
block observable, proving the converse at the exponent level.  QED.

### Proposition 5.2 (finite ordered schedules cannot reduce the number of
active cells)

For every finite scheduled depth and every `L>0`, the stages can be chosen
in the prescribed nested cofinal order so that

```text
|tau_u-tau_v|>L                         (u!=v).       (5.4)
```

Taking `L->infinity` along a diagonal, no block satisfying (5.3) contains
two distinct cells.  Therefore a fixed lower-order power row cannot be
obtained by grouping an `r`-cell top interaction through any finite
collection of cell-local parastrophes or fixed cylinder recodings.  The
same conclusion applies to the finite product/root recodings of R-292
because their named exponent tables are fixed finite masks.

#### Proof

Choose the axes successively.  After the first `a-1` scales have been
fixed, let `R_(a-1)` be the diameter of their partial-sum set.  Since the
minimum within-row gap tends to infinity, choose `m_a` so that

```text
min_(i!=j)|p_i(m_a)-p_j(m_a)|>2R_(a-1)+L.           (5.5)
```

Two cells differing in their newest coordinate then differ by more than
`L`; if that coordinate agrees, cancel it and use induction.  The choices
can be made in any declared cofinal nesting order.  This is insensitive to
the signs of the row entries.  Formula (5.4) contradicts (5.3) for every
two-cell block once `L>|d_(u,v)|`.  Lemma 2.1 shows that role permutations
do not alter the exponent set.  QED.

For the parity stress, a nonzero top moment uses the designated nontrivial
character at every original line cell.  Same-cell identities may rewrite
that character in terms of the other two characters at the **same** time,
but they cannot delete the cell support.  On a Bernoulli two-bit shift,
different finite character masks are orthogonal, so an alleged fixed
cylinder equality is equivalent to the offset matching in Lemma 5.1.

Proposition 5.2 is deliberately a finite-schedule theorem.  An arbitrary
nonlinear dependent extension could manufacture a new higher-order
remainder; R-363 shows that proving such an extension mixing while
retaining a fixed lower-order defect is already an order-reduction problem,
not a consequence of the graph circuit.  An infinite `L2` limit of moving
masks is also not covered: Bessel orthogonality forces its individual
escaping coefficients to vanish unless a new norm-compactness or uniform
decoder theorem is proved.

---

## 6. Common scale is a different operation, and still remains typed

Set two row occurrences at the same scale and write

```text
q_(ij)(m)=p_i(m)+p_j(m).                             (6.1)
```

The equality `q_(ij)=q_(ji)` is a genuine same-scale collision.  It is not
present in an ordered grid with independent scale variables and cannot be
created by a coordinate permutation or by exchanging the notation for two
nested limits.

At a cluster of the common-scale array, star `j`, ordered by the free
endpoint `i`, has exactly the original external line law:

```text
(pi_i(X_({i,j})))_(i<r) ~ eta.                      (6.2)
```

At the shared cell `{i,j}`, star `j` reads `pi_i`, whereas star `i` reads
`pi_j`.  The same-point circuit may recover all remaining factor
components if enough of them are exposed, but it never asserts

```text
pi_i(X_({i,j}))=pi_j(X_({i,j})).                    (6.3)
```

After the simultaneous resonance extraction of R-335, bounded-difference
classes of the pair sums are matchings.  In particular the `r` cells in
every star belong to `r` different classes.  A class is one fixed graph
block and any collection of fewer than `r` classes is product by the
already known lower mixing orders.  The star is a transversal of exactly
`r` classes, so the argument stops at its original bad law.

For example, with `p_i(m)=im`, the collision classes are the antidiagonal
matchings `i+j=constant`; every star still crosses `r` different
antidiagonals.  With generic base-three slopes all classes are singletons.
Thus abundant collisions and no collisions give the same arity ledger.

Repeated common-scale layers may contain additional diagonal information,
but it is not an ordered finite parastrophe schedule.  What would be new is
a fixed-test consequence of using the same scale parameter before taking
the limit, uniformly through unboundedly many layers.  The all-depth
nonmedial count-simplex stress of R-335 shows that support relations,
same-cell divisions, pairwise independence on layers, and path
commutativity alone do not provide that consequence.

---

## 7. Nonmedial Latin audit and the exact three-scale staircase

At the hard endpoint a finite schedule can make genuine section
compositions, but it still need not make them stationary or medial.  Let
`Q={0,...,5}` and let `S_a` be the row permutations of

```text
0 4 5 3 1 2
1 2 3 4 5 0
2 0 1 5 3 4
3 1 2 0 4 5
4 5 0 1 2 3
5 3 4 2 0 1.                                      (7.1)
```

The graph law `(x,a,S_a(x))` is proper-product and has all eighteen
parastrophes, but the operation is nonmedial.

In the three-scale ordered grid audited in R-343, the literal staircase is

```text
020--120--220,
200--210--220,
200--201--202.                                     (7.2)
```

For scales `(m_1,m_2,m_3)`, its complete address ledger is

```text
cell   typed value   exponent
020    u=pi_0        p_0(m_1)+p_2(m_2)+p_0(m_3)
120    c=pi_1        p_1(m_1)+p_2(m_2)+p_0(m_3)
220    z=pi_2        p_2(m_1)+p_2(m_2)+p_0(m_3)
200    v=pi_0        p_2(m_1)+p_0(m_2)+p_0(m_3)
210    b=pi_1        p_2(m_1)+p_1(m_2)+p_0(m_3)
201    a=pi_1        p_2(m_1)+p_0(m_2)+p_1(m_3)
202    w=pi_2        p_2(m_1)+p_0(m_2)+p_2(m_3).    (7.3)
```

The three hard line equations are

```text
z=S_c(u),       z=S_b(v),       w=S_a(v),            (7.4)
```

and hence

```text
w=S_a S_b^(-1) S_c(u).                              (7.5)
```

This is one evaluation, not equality of random section maps.  Honest role
permutations only reorder the three entries on one of the displayed
lines.  Moving, say, the parameter `c` to a different fixed cell would be
the illegal recoloring of Lemma 2.1.

The exact independent two-probe test uses independent `a,b,c,x,u` and the
seven lines

```text
(c,x,z_x), (b,v_x,z_x), (a,v_x,w_x),
(c,u,z_u), (b,v_u,z_u), (a,v_u,w_u),
(d,x,w_x),                                            (7.6)
```

where `d` is the unique section through `(x,w_x)`.  All seven line laws,
all shared variables, and all divisions hold for (7.1).  The proposed
eighth line

```text
(d,u,w_u)                                             (7.7)
```

fails with probability

```text
P{S_d(u)!=S_a S_b^(-1)S_c(u)}=16/81.                 (7.8)
```

Thus finite parastrophe algebra does not turn (7.5) into stationarity.
The finite-depth closure theorem already grants every axis line and every
parastrophe, including possible reuse of one parameter cell at several
incident axes; it still supplies no acyclic derivation of the missing
second probe from an iid open core.

### 7.1 Same-`T` provenance check

The Latin circuit (7.6), the typed quasigroup squares of R-321, and the
all-depth count-simplex field of R-335 are static or invariant joining
models.  They do **not** satisfy the stronger assertion that all their
cells, through every requested scale, have the form

```text
X_u=T^(sum_a p_(u_a)(m_a))x                          (7.9)
```

for one fixed `T`, one source point, and one fixed set of factor maps.
They therefore refute deductions from the finite line/parastrophe axioms,
but not a new theorem which genuinely uses (7.9).

The strict-soft finite-prefix realizations in Section 4 satisfy (7.9) and
all named additive identities literally, but only approximate each fixed
finite law and may change `T` or its conjugating placement with the prefix.
Together the two stresses leave exactly one escape route: an argument
which uses constant-`T`, constant-factor coherence over an unbounded
family and is discontinuous with respect to every finite-prefix
approximation.  Calling that coherence “graph origin” does not prove it;
one needs an explicit uniform norm, martingale, compactness, or diagonal
identity.

---

## 8. Exact frontier: what infinite coherence would have to add

The finite analysis isolates three materially different possible new
inputs.

1. **One-line posterior hardening.**  For some nontrivial factor
   `D subset B_i`, prove

   ```text
   D(X_i) subset sigma(X_(-i))            under eta, (8.1)
   ```

   not merely recoverability from infinitely many conditional replicas.
   Equivalently, prove a nonconstant multiplicative-domain element for the
   target-to-coalition channel.  The internal maps `F_i` and every finite
   tree recursion (2.7) do not do this.
2. **A fixed-test common-scale theorem.**  Prove that a same-scale
   collision aligns two role factors or gives a second independent
   evaluation while retaining one ordinary subsequence.  This must be an
   identity for fixed observables; applying moving inverse powers or
   exchanging two weak limits is insufficient.
3. **Moving-shape compactness.**  Prove that a coalition such as (5.1) has
   a nonzero strongly convergent translate, or is uniformly approximable
   by translates of one fixed observable, with an estimate independent of
   the separated tuple.  Weak response convergence alone gives neither.

Any of these would be genuinely stronger than the finite parastrophe
package.  The first would reach the R-288 full-Latin/medial endpoint if it
were obtained compatibly in every orientation.  The second or third might
produce a lower-order contradiction.  No one of them is silently assumed
here.

---

## 9. Quantifier and circularity audit

1. A common translation normalized `p_0=0`; all later statements depend
   only on differences and remain valid for negative times.
2. Coordinate permutations are allowed separately on every line.  Lemma
   2.1 proves why this does not permit independent type recoloring.
3. Every weak limit is taken in its declared nested order.  No two ordered
   graph laws are identified and no priority average is used.
4. Theorem 3.1 grants hard external divisions, which are stronger than the
   actual soft hypothesis.  It therefore cannot be accused of using the
   soft line as though it were hard.
5. Equations (4.5)--(4.10) use the remote **full states**, not merely a
   restricted observable algebra.  Their posterior gap is exact.
6. The finite-prefix same-`T` models are used only to refute robust finite
   estimates.  They are not presented as one coherent off-diagonal bad
   sequence.
7. Proposition 5.2 concerns finite graph/cylinder/product compilers.  It
   does not claim that every imaginable dependent extension is a finite
   mask.
8. Common scale is audited separately; it is not inferred by diagonalizing
   an iterated limit.  Every star retains `r` resonance blocks.
9. The nonmedial table is a stress for finite parastrophe consequences,
   not a counterexample with one-`T` graph origin.
10. No pairwise-independent joining is assumed product, and no convergence
    in Cesaro mean, density, or along a Ramsey family replaces the ordinary
    separated limit.

---

## 10. Registry ledger

### Proposed mechanism

Schedule different coordinate orders, target parastrophes, and internal
factor divisions at successive ordered graph depths so that the typed
same-point circuit closes on an external line or compiles the defect into
a fixed lower-order power correlation.

### Strongest rigorously proved lemmas

The role-address lock (Lemma 2.1), the schedule-invariant finite closure
(Theorem 3.1), the exact strict-soft posterior gap (Proposition 4.1), the
recoloring Fourier test (Proposition 4.2), and the fixed-mask exponent
obstruction (Lemma 5.1 and Proposition 5.2).

### Exact unresolved step

Extract from one fixed transformation and one fixed response-factor
placement, coherently over unbounded ordered depths or a common-scale
diagonal, either a nonconstant one-line deterministic common factor or a
strongly compact fixed translate of the moving coalition.

### Strength classification

This is not supplied by any finite graph identity.  A one-line
multiplicative-domain theorem in all orientations would close through the
R-288 compact-group endpoint; a fixed lower-order compiler would directly
give order descent.  Without a new uniform/common-scale mechanism, either
assertion is of the decisive theorem strength for the selected bad row.

### Concrete tests

The `F_2^2` strict-soft typed density, its finite conditional bouquets and
literal same-`T` finite-prefix approximants; the order-six nonmedial Latin
table and seven-line circuit; the typed quasigroup square; common-scale
matching resonance patterns; and the nonmedial all-depth count-simplex
field.

### Adversarial objections remaining

Finite-prefix stresses do not keep one constant `T`; static Latin stresses
do not have graph origin; an unbounded same-sequence decoder might have a
uniform property invisible at every fixed depth; and a common-scale
diagonal might carry a new fixed-test identity not present in ordered
iterated limits.  Those are precisely the only routes not eliminated by
the finite schedule theorem.

Status: completed finite parastrophe-schedule no-go and exact
infinite/common-scale frontier; no externalization claimed.
