# R-268: physical complete-slab defects, joint WAP, and the diagonal action of a graph cluster

## 0. Result of the audit

Let

```text
G=Z^r/Z(1,...,1)
```

be the root-configuration group and let

```text
Gamma_g=(T^(g_0),...,T^(g_(r-1)))_*mu.                 (0.1)
```

There is an exact obstruction to the joint-WAP hypothesis proposed in
R-265.  It already occurs for two rows and for the literal total-variation
dependence of two complete physical faces.

> **Physical slab obstruction.**  Suppose `g_m` is root-proper,
> `Gamma_(g_m)->lambda`, and the diagonal action
>
> ```text
> S=T times ... times T on (X^r,lambda)                 (0.2)
> ```
>
> is not mixing.  Then there are one finite measurable partition `alpha`
> of `X` and a root-proper sequence of outer rows `q_j in G` for which the
> complete-face defect `Delta_alpha(g,q)` of the actual additive square
>
> ```text
> tau_(a,b)=g_a+q_b                                    (0.3)
> ```
>
> has unequal Grothendieck iterated limits:
>
> ```text
> lim_m lim_j Delta_alpha(g_m,q_j)=0,
> lim_j lim_m Delta_alpha(g_m,q_j)=delta>0.             (0.4)
> ```
>
> Consequently `Delta_alpha` is not in `WAP(G times G)`.  This is not an
> abstract order table: every entry in (0.4) is a conditional projection
> of a finite table of powers of the one fixed `T`, and `lambda` has the
> assumed off-diagonal origin.  A diagonal choice can moreover make all
> `r^2` physical times in (0.3) pairwise separated while retaining a
> defect bounded away from zero.

At a least failed order, a bounded-difference partition calculation shows
that every non-root-proper graph cluster is a product of fixed graph
blocks, hence its diagonal action is mixing.  Thus the obstruction above
is localized exactly at a genuine root-proper order-`r` cluster, not at a
collision or at a lower-order configuration.

It follows that the joint-WAP assertion needed in R-265 would first have
to prove the following new origin theorem:

```text
every root-proper order-r graph cluster has mixing diagonal action.  (0.5)
```

Twofold mixing, all proper product marginals, and the Furstenberg--Zimmer
decomposition do not prove (0.5).  In the relatively weak-mixing part FZ
gives only Cesaro/density-one decay and permits a sparse nonmixing
subsequence.  A relatively compact module can also carry the nondecaying
coefficient, while relative compactness by itself does not decide global
mixing.  Exact properly-independent compact and relatively-weak-mixing
joining models below realize both failures; they lack only the graph-cluster
origin.

The converse is not asserted: even if every individual graph-cluster
diagonal action were mixing, this would not give the uniform cross-cluster
compactness required for joint WAP.  Thus the R-265 common-scale theorem is
correct as a conditional WAP theorem, but joint WAP of the physical face
defects is not a consequence of the currently available least-order
joining facts.

All limits below are ordinary subsequential limits.  No Cesaro
convergence, density-one replacement, or rate of mixing is used.

---

## 1. The literal depth-two face defect

Fix a finite measurable partition `alpha` of `X`.  For `g in G` define the
finite face name

```text
Y_g(x)=(alpha(T^(g_a)x))_(a<r).                         (1.1)
```

For an outer row `q`, choose the faces with labels `0` and `1` and put

```text
k(q)=q_1-q_0,

Delta_alpha(g,q)
 =TV(Law_mu(Y_g(x),Y_g(T^(k(q))x)),
     Law_mu(Y_g) tensor Law_mu(Y_g)).                   (1.2)
```

This is exactly the two-complete-face defect of the physical square
(0.3).  The unused entries of `q` do not enter this particular projection.
They can therefore be chosen later to make the whole outer row
root-proper.  Formula (1.2) is a bounded function on the discrete group
`G times G`; absolute values and maxima cause no measurability issue,
since it is the total variation of two laws on one fixed finite set.

For every fixed `g`, `Y_g` is one fixed finite-valued observable on `X`.
Ordinary twofold mixing gives

```text
Delta_alpha(g,q_j)->0 whenever |k(q_j)|->infinity.      (1.3)
```

There is no uniformity in `g` in (1.3).

If `Gamma_(g_m)->lambda`, then for every fixed integer `k`, finite-table
convergence gives

```text
Delta_alpha(g_m,q)->d_(lambda,alpha)(k),                (1.4)

d_(lambda,alpha)(k)
 =TV(Law_lambda(A(y),A(S^k y)),
     Law_lambda(A) tensor Law_lambda(A)),
A(y)=(alpha(y_a))_(a<r),
```

whenever `k(q)=k`.  This is a finite sum of rectangle probabilities, so
(1.4) is literal weak convergence of joinings; disintegrations are not
being passed to a limit.

---

## 2. Nonmixing of the cluster gives a Grothendieck half-matrix

### Theorem 2.1 (physical non-WAP theorem)

Assume `T` is mixing, `g_m` is root-proper,
`Gamma_(g_m)->lambda`, and `(X^r,lambda,S)` is not mixing.  Then the
conclusions (0.4) hold for a finite `alpha` and root-proper `q_j`.

#### Proof

Nonmixing of `S` gives measurable `A,B subset X^r`, `epsilon>0`, and
integers `k_j` with `|k_j|->infinity` such that, after taking a subsequence,

```text
|lambda(A intersect S^(-k_j)B)-lambda(A)lambda(B)|
 >epsilon.                                             (2.1)
```

Finite unions of measurable rectangles are dense in the probability
algebra of `X^r`.  Approximate `A,B` closely enough by such unions and let
`alpha` be the common finite partition generated by all their coordinate
sets.  The covariance changes by at most the sum of the symmetric-
difference errors.  Thus, after reducing `epsilon`, the two `alpha^r`
face names under `lambda` are not asymptotically independent:

```text
d_(lambda,alpha)(k_j)>epsilon/2.                        (2.2)
```

Pass to a further subsequence so that the bounded numbers in (2.2)
converge to `delta>=epsilon/2`.

Choose representatives

```text
q_(j,0)=0, q_(j,1)=k_j,
q_(j,a)=a M_j, 2<=a<r,                                 (2.3)
```

where, for definiteness, `M_j=3(|k_j|+j)`.  Every pairwise difference in (2.3) tends to
infinity in absolute value, so `q_j` is root-proper.  For fixed `m`,
(1.3) gives

```text
lim_j Delta_alpha(g_m,q_j)=0.                          (2.4)
```

For fixed `j`, (1.4) gives

```text
lim_m Delta_alpha(g_m,q_j)
 =d_(lambda,alpha)(k_j).                               (2.5)
```

Equations (2.2)--(2.5) are exactly (0.4).

To invoke Grothendieck's criterion on the group itself, take

```text
x_m=(g_m,0),                 y_j=(0,q_j) in G times G. (2.6)
```

Then `Delta_alpha(x_m+y_j)=Delta_alpha(g_m,q_j)`.  Both iterated limits
exist and are unequal, so `Delta_alpha notin WAP(G times G)`.  QED.

### 2.1 The same bad-row sequence when its gaps detect nonmixing

If for some labels `a!=b` of the chosen bad rows

```text
limsup_j d_(lambda,alpha)(g_(j,b)-g_(j,a))>0,           (2.7)
```

then one may take `q_j=g_j` after relabeling the two faces.  Thus (2.7)
gives non-WAP already on the Cartesian square of the original homogeneous
bad-row sequence.  General nonmixing of `S` gives arbitrary `k_j` and hence
the full-group conclusion of Theorem 2.1, but need not give (2.7).

### 2.2 A fully separated bad diagonal

The iterated-limit proof is stronger than a formal WAP obstruction.  For
each `j`, first choose `m(j)` so late that

```text
Delta_alpha(g_(m(j)),q_j)>delta/2                       (2.8)
```

and the minimum gap of `g_(m(j))` is much larger than `|k_j|+j`.
More precisely, require it to exceed `10rM_j`, which is possible by root
properness.  Keep the entries (2.3), whose diameter is at most `rM_j` and
whose minimum gap tends to infinity.  Then for distinct cells

```text
(g_a+q_b)-(g_c+q_d)=(g_a-g_c)+(q_b-q_d).               (2.9)
```

If `a!=c`, the first term dominates the second; if `a=c`, root-properness
of `q_j` applies.  Hence all `r^2` times are pairwise separated with
minimum gap tending to infinity, while (2.8) retains a fixed complete-face
defect.  No collision is responsible for (0.4).

---

## 3. Bounded-difference partitions localize the obstruction

Assume now that `r` is a least possibly failed order, so `T` is mixing of
every order below `r`.  Let `h_m in G`.  After thinning, every difference
`h_(m,a)-h_(m,b)` is either fixed or escapes in absolute value.  Let
`P_h` be the partition of `[r]` into the bounded-difference blocks.

### Lemma 3.1

If `P_h` has `s<r` blocks, every cluster of `Gamma_(h_m)` is a product of
`s` fixed graph-block joinings.  Its diagonal action is mixing.

#### Proof

Within each block `C`, rebase at one label.  All remaining offsets in `C`
are eventually fixed.  For a rectangle test, multiply the functions in
that block into one fixed observable `F_C`.  Representatives of distinct
blocks are pairwise separated.  Mixing of order `s` gives

```text
int product_(C in P_h) U^(t_C(m))F_C dmu
 ->product_(C in P_h)int F_C dmu.                      (3.1)
```

Thus the limiting joining is the product over the blocks of their fixed
off-diagonal graph laws.  Each graph block is measurably a copy of
`(X,mu,T)`, and its diagonal action is `T`.  The diagonal action on the
product is therefore a finite Cartesian power of `T`, which is mixing by
ordinary twofold mixing.  Rectangle density proves the assertion.  QED.

The discrete partition has `s=r` blocks and is exactly root properness.
Consequently a nonmixing diagonal graph cluster at a least failed order
can arise only from a genuine root-proper sequence.  Theorem 2.1 is not
using a bounded-difference degeneration hidden inside a nominally large
grid.

### Corollary 3.2 (necessary origin theorem for joint WAP)

If every physical two-complete-face defect (1.2), for every finite
partition, belongs to `WAP(G times G)`, then the diagonal action of every
root-proper graph cluster is mixing.

Indeed, Theorem 2.1 is the contrapositive.  Lemma 3.1 shows that all other
graph clusters already have mixing diagonal action from the induction
hypothesis.

This necessary condition is substantially stronger than saying that a
root-proper cluster has all proper marginals product.  It asks ordinary
strong mixing of a new joining system, uniformly enough to survive its
off-diagonal approximation.

---

## 4. What grouping a slab as one fixed observable really proves

For fixed `g`, (1.1) is one finite-valued observable, and (1.3) is a
legitimate use of twofold mixing.  After `g_m->lambda`, the same statement
would have to be made in the Hilbert space `L^2(lambda)`:

```text
<F,S^k H>_(L2(lambda))-><F,1><1,H>.                    (4.1)
```

This is precisely mixing of the diagonal action, not mixing of the
coordinate transformation on `(X,mu)`.  The two orders are

```text
lim_m lim_|k|->infinity covariance_mu(F_(g_m),U^kH_(g_m))=0,

lim_|k|->infinity lim_m covariance_mu(F_(g_m),U^kH_(g_m))
 =lim_|k|->infinity covariance_lambda(F,S^kH).          (4.2)
```

Theorem 2.1 says exactly that a nonzero second line is a Grothendieck
double-limit obstruction.  Calling the complete slab one fixed observable
is valid only before the other row is sent to its graph-cluster limit.

At depth `d`, the identical issue recurs with the complete `(d-1)`-row
face law in place of `lambda`.  Joint WAP sufficient for all orientations
would in particular force strong mixing of every diagonal action arising
as a cluster of every such lower-dimensional physical face system.  The
arity of those systems grows as `r^(d-1)`; the least-order hypothesis does
not supply those mixing statements.

Even (0.5) for each individual order-`r` cluster is not a proved converse
to joint WAP.  A family of mixing systems can have mixing times escaping
to infinity, and mixing is not closed under weak convergence.  A
same-index pair `(g_j,k_j)` can therefore retain a covariance even though
every fixed cluster tested at fixed `k` is mixing.  Full joint WAP is the
cross-cluster compactness which rules out this moving-rate phenomenon; it
cannot be recovered from pointwise diagonal mixing by a compactness
argument.

---

## 5. Furstenberg--Zimmer audit

Let `lambda` be an ergodic root-proper cluster at a least failed order.
(If it is nonergodic, its diagonal action is already nonmixing and Theorem
2.1 applies; selecting an ergodic component would lose the graph-origin
tag.)  Delete one coordinate and write

```text
pi:(X^r,lambda,S)->(X^(r-1),mu^(r-1),T^(times r-1)).    (5.1)
```

The base is mixing.  Furstenberg--Zimmer supplies a maximal relatively
compact intermediate factor `Z_c` and a relatively weak-mixing extension
above it.  On `L^2(lambda)` there is an invariant orthogonal decomposition

```text
L^2(lambda)=L^2(Z_c) direct_sum H_rw.                   (5.2)
```

For centered `F,H`, cross terms between the two invariant summands vanish,
so

```text
<F,S^kH>=<F_c,S^kH_c>+<F_rw,S^kH_rw>.                  (5.3)
```

If (4.1) fails, pass to a subsequence on which both bounded summands in
(5.3) converge.  At least one summand has a nonzero limit and Theorem 2.1
applies to the original finite-partition approximation of `F,H`.

The FZ labels do not eliminate either possibility.

* On `H_rw`, relative weak mixing gives the standard Cesaro-square
  estimate for conditional correlations and hence scalar correlation
  decay on a density-one set of integers.  It does not give ordinary
  decay on every sequence.  The `k_j` in Theorem 2.1 may lie wholly in the
  exceptional density-zero set.
* A finite-rank relative compact module gives the moving cocycle sections
  of R-258, Proposition 4.1.  Its scalar correlation can decay because its
  coefficients move in the mixing base, or it can have a nondecaying
  subsequence.  Relative compactness alone therefore neither proves nor
  disproves (4.1).  If the compact summand is nondecaying, Theorem 2.1
  records it directly as a physical face non-WAP matrix.
* The FZ theorem is a tower, not a dichotomy saying that the whole
  extension is either compact or relatively weak mixing.  Applying it to
  an ergodic component also loses the unweighted graph-cluster tag, as in
  R-258.

Thus the compact/RWM split reorganizes a possible nonmixing coefficient;
it does not supply the ordinary, all-`k` diagonal mixing required before
the R-265 joint-WAP theorem can be invoked.

---

## 6. Exact properly-independent stress models for both FZ locations

These examples are invariant joinings of copies of one mixing marginal
system.  They are not asserted to be root-proper graph clusters.  They
show that all proper product marginals plus either FZ label do not prove
(0.5); Theorem 2.1 identifies graph origin as the only remaining possible
source of such a theorem.

### 6.1 A compact/nonergodic top mode

Let `T` be the fair Bernoulli sign shift.  Let `lambda_hard` be the joining
of three copies obtained from independent Bernoulli processes `x,y` by

```text
z_t=x_t y_t,
```

and put

```text
lambda_*=(1/2)mu^3+(1/2)lambda_hard.                   (6.1)
```

Every proper marginal is product.  The two components in (6.1) are
mutually singular invariant measures, so the diagonal action is not
ergodic.  More concretely, for

```text
F(x,y,z)=x_0 y_0 z_0
```

and every nonzero `k`,

```text
E_(lambda_*)F=1/2,
E_(lambda_*)F(F o S^k)=1/2,
Cov_(lambda_*)(F,F o S^k)=1/4.                         (6.2)
```

Thus the failure is visible in the time-zero sign partition itself.  The
joining cannot be a root-proper cluster of this Bernoulli `T`, since that
system is mixing of all orders.

Replacing the hard component by the irrational-rotation noise pad of
R-258 Section 8.1 gives an ergodic relatively compact top secret with all
proper process marginals product and a nonmixing diagonal action.  It too
lacks graph-cluster provenance.

### 6.2 A relatively weak-mixing but nonmixing top mode

Let `N=(N_t)` be a stationary binary process which is weakly mixing but
not mixing.  For example, take the signs of a stationary Gaussian process
with continuous non-Rajchman spectral measure.  Let
`Y_1,...,Y_(r-1)` be independent fair Bernoulli sign processes,
independent of `N`, and put

```text
X_t=N_t product_(a=1)^(r-1)Y_(a,t).                    (6.3)
```

Every proper family among `X,Y_1,...,Y_(r-1)` is a product family of fair
Bernoulli shifts: if `X` is retained and one pad is omitted, that omitted
process is a processwise one-time pad.  The full joining system is
isomorphic to

```text
(Y_1,...,Y_(r-1),N),                                   (6.4)
```

because `N=X product_a Y_a`.  It is weakly mixing but not mixing.  Over
the complete coalition `(Y_1,...,Y_(r-1))`, the extension is the product
extension by `N` and is relatively weak mixing.  Its nonmixing sequence
lies in the sparse exceptional set not controlled by the relative
weak-mixing Cesaro theorem.

If `N` is replaced by a mixing zero-entropy process, the same construction
is relatively mixing and the full joining is mixing, as in R-258 Section
8.3.  Hence relative weak mixing permits both outcomes and cannot decide
the joint-WAP question.

---

## 7. Quantifier and circularity audit

1. The root rows in Theorem 2.1 may contain arbitrary signed entries.
   Only absolute gaps and the signed correlation sequence `k_j` are used.
2. The finite partition is fixed before either iterated limit.  Approximation
   of `A,B` is uniform in `k` because measure preservation keeps symmetric-
   difference errors unchanged.
3. The two limits in (0.4) are ordinary limits after subsequence selection.
   Grothendieck's criterion allows exactly this selection and requires no
   diagonal limit.
4. Total variation, rather than one signed covariance, is used.  Passing
   to a subsequence makes its reverse iterated limit a positive
   `delta`; taking an absolute value does not hide cancellation.
5. Lemma 3.1 uses order `s<r` mixing only.  It does not apply an
   order-`r` conclusion to the root-proper case.
6. The fully separated diagonal in Section 2.2 verifies that no collision,
   arithmetic progression, or negative-time normalization causes the
   defect.
7. The properly-independent examples in Section 6 are stress tests only.
   Claiming that either is a graph cluster would be circular and, for the
   Bernoulli marginal, false.

The strongest surviving statement of this route is therefore Theorem 2.1
plus Lemma 3.1: a failure of diagonal mixing in any genuine least-order
off-diagonal cluster produces a literal physical joint-WAP failure, while
all bounded-difference clusters are harmless.  To reopen the R-265 route
one must prove an origin-sensitive all-sequence diagonal-mixing and
cross-cluster compactness theorem, not merely invoke FZ, pairwise
independence, or separate face mixing.
