# R-281: exchangeability of the recursive Hamming hierarchy does not give exchangeability of its cells

## 0. Scope and outcome

Fix a least failed order `r>=3`.  Thus a separated off-diagonal limit

```text
lambda=lim_m Law_mu((T^(p_i(m))x)_(i in [r]))
```

is not `mu^r`, whereas every proper marginal of `lambda` is the
corresponding product.  Let `(eta_d,S_d)` be the ordered, same-sequence
Hamming hierarchy of R-109:

```text
eta_0=mu,
eta_(d+1)=lim_m (Gamma_m^(d))_*eta_d,
Gamma_m^(d)z=(S_d^(p_i(m))z)_(i in [r]).             (0.1)
```

This note tests whether the entire hierarchy can be symmetrized or Ramsey
extended to an infinite exchangeable or spreadable family of **individual
copies of the base probability algebra**, while retaining `lambda` as a
fixed `r`-marginal.

The exact conclusions are as follows.

1. Such a whole-copy extension, if obtained, would immediately give the
   desired contradiction.  For a standard probability algebra, an
   exchangeable or spreadable sequence of copies with product two-copy
   marginals is an iid sequence.  This is proved below simultaneously for
   every fixed event of the base algebra, not merely for one scalar coding.
2. The obstruction is already finite and quantitative.  An
   `S_N`-exchangeable law with product pair marginals has every fixed
   centered `r`-fold coefficient `O_r(1/N)`.  Therefore even mutually
   incompatible finite extensions cannot retain a fixed nonzero defect as
   `N` tends to infinity.
3. There is an exact, coherent finite-permutation construction which makes
   the **axes** of the R-109 hierarchy exchangeable.  It averages over the
   order in which the nested limits were taken.  Every marked axis line
   still has law `lambda`, and every two distinct cells have law `mu^2`.
   This is an exchangeable Hamming array, not an exchangeable sequence of
   cells.  Its root arms are exchangeable `(r-1)`-cell blocks; de Finetti
   permits a nonconstant full-block directing law.
4. The averaging in item 3 does not retain (0.1).  The graph recursion
   inserts the new axis at one extremal position in the nested order,
   whereas a uniform exchangeable order inserts it at each of the `d+1`
   ranks with probability `1/(d+1)`.  Equality would require a new
   interchange identity for the nested weak limits.
5. Even axis exchangeability, projectivity, product proper slabs in every
   direction, and conditional-iid root arms do not imply cell
   exchangeability.  The hard tensor-code hierarchy
   `W^(tensor d)` gives an explicit all-depth countermodel.  In that model
   a fixed scalar line coefficient equals `a^r!=0`, but after uniform
   permutation of the `N=r^d` cells its value is exactly

   ```text
   a^r d r^(d-1)/binom(r^d,r),                        (0.2)
   ```

   which tends to zero.  Every finite marginal of the fully
   vertex-symmetrized laws tends to product.

Thus the same-sequence hierarchy supplies incidence-exchangeability of
blocks and axes, but not permutation-coherent spreading of one bad line
over arbitrary cell `r`-sets.  The precise missing axiom is stated in
Section 8.  All observables below are fixed observables of the base cell
space; none depends on a scale, a selected tuple, or a moving role.

## 1. Three inequivalent meanings of exchangeability

Let `(A,mu)` be the separable probability algebra of `(X,B,mu)`, and let
`C` be another probability algebra.

### 1.1 Exchangeability of whole copies

A family of measure-preserving Boolean embeddings

```text
alpha_j:A->C,               j in N,                  (1.1)
```

is **whole-copy exchangeable** if, for every `k`, every distinct
`j_1,...,j_k`, every permutation `sigma in S_k`, and every fixed
`A_1,...,A_k in A`,

```text
nu(intersection_(l=1)^k alpha_(j_l)(A_l))
 =nu(intersection_(l=1)^k alpha_(j_(sigma(l)))(A_l)). (1.2)
```

It is **whole-copy spreadable** if the joint moments in (1.2) are
unchanged under every increasing injection of the index set.  These
definitions quantify over one fixed countable dense algebra and then over
its metric completion.  They are stronger than exchangeability of one
chosen observable.

### 1.2 Row exchangeability

In a rooted Hamming star, put

```text
B_j=(X_(j,1),...,X_(j,r-1)) in X^(r-1).              (1.3)
```

Exchangeability of `(B_j)` permutes complete petals.  It does not permit
permuting `X_(j,b)` independently of the other entries of its petal.  Even
if every pair of individual cells is independent, the blocks `B_j` and
`B_k` need not be independent: their joint law tests as many as
`2(r-1)` cells.

### 1.3 Axis and cell exchangeability

At depth `d`, cells are indexed by `[r]^d`.  The Hamming symmetry group is

```text
G_d=(S_r)^d semidirect S_d.                           (1.4)
```

It permutes coordinate labels and axes and preserves axis lines.  Full
cell exchangeability would be invariance under `S_(r^d)`.  The latter
group forgets the Hamming incidence relation.  In particular,

```text
axis exchangeability  does not imply  cell exchangeability.             (1.5)
```

This is not a distinction of notation: Section 7 gives an exact model in
which the left side of (1.5) holds at every depth and the right side fails
by a fixed line moment.

## 2. Whole-copy spreadability plus pair independence is iid

### Theorem 2.1

Let `(alpha_j)_(j>=1)` be a whole-copy spreadable family as in (1.1).  If

```text
nu(alpha_i(A) intersection alpha_j(B))=mu(A)mu(B)
                  for i!=j and A,B in A,             (2.1)
```

then, for every `k`, distinct `j_1,...,j_k`, and `A_1,...,A_k in A`,

```text
nu(intersection_l alpha_(j_l)(A_l))=product_l mu(A_l). (2.2)
```

The same conclusion holds if spreadability is replaced by
exchangeability.

#### Proof

Take a finite measurable partition

```text
P={P_1,...,P_q} subset A.                            (2.3)
```

For each `j`, define the `[q]`-valued random variable `Y_j^P` by

```text
{Y_j^P=a}=alpha_j(P_a).                              (2.4)
```

The sequence `(Y_j^P)` is spreadable.  The classical
Ryll--Nardzewski theorem makes every spreadable standard-Borel-valued
sequence exchangeable.  De Finetti therefore supplies a random vector
`Theta^P=(Theta_1,...,Theta_q)` in the probability simplex such that,
conditionally on `Theta^P`, the variables in (2.4) are iid with law
`Theta^P`.

For every `a`, (2.1) gives

```text
E Theta_a=mu(P_a),
E Theta_a^2=P(Y_1^P=a,Y_2^P=a)=mu(P_a)^2.            (2.5)
```

Hence `Var(Theta_a)=0` for every `a`, so
`Theta^P=(mu(P_a))_a` almost surely.  Thus the copies of every finite
partition are iid.

Choose a countable Boolean algebra dense in the separable probability
algebra `A` and apply the preceding argument to its finite refinements.
Equation (2.2) follows on that algebra.  If `A_l'` approximates `A_l`, the
uniform telescoping estimate

```text
|nu(intersection_l alpha_(j_l)(A_l))
 -nu(intersection_l alpha_(j_l)(A_l'))|
 <=sum_l mu(A_l triangle A_l')                       (2.6)
```

extends (2.2) to the completion.  QED.

### Corollary 2.2

If `lambda` is a nonproduct `r`-joining with pair marginals `mu^2`, there
is no whole-copy exchangeable or spreadable sequence whose first `r`
copies have law `lambda`.

If `lambda` is not invariant under `S_r`, the contradiction already
occurs from exchangeability of the first `r` copies.  This orientation
issue is not the substantive obstruction.  Given a finite partition on
which `p=lambda_P` differs from `u=mu_P^r`, two independent copies and a
role average give

```text
q=1/r! sum_(sigma in S_r) sigma_*(p tensor p).        (2.7)
```

The law `q` on paired cells is symmetric, every proper marginal is
product, and `q` is nonproduct.  Indeed, with `delta=p-u`, project onto the
tensor subspace which is centered separately in every coordinate of the
first copy and in every coordinate of the second copy.  The resulting
component is

```text
1/r! sum_sigma delta^sigma tensor delta^sigma,        (2.8)
```

a nonzero positive Gram operator.  Thus permutation cancellation can be
removed without introducing a moving test.

## 3. The finite obstruction and the Ramsey audit

### Theorem 3.1 (finite vertex-spread bound)

Let `N>=r`, let `rho_N` be an `S_N`-exchangeable law on `X^N`, and suppose
every two distinct coordinates have law `mu^2`.  For fixed centered
functions `f_1,...,f_r` with `||f_j||_infinity<=1`, put

```text
c_N=E_(rho_N) product_(j=1)^r f_j(X_j),
a_(N,r)=(N)_r/N^r.                                   (3.1)
```

Then

```text
a_(N,r)|c_N| <= 1-a_(N,r)+1/N.                       (3.2)
```

In particular, if `N>=r(r-1)`, then

```text
|c_N| <= [r(r-1)+2]/N.                               (3.3)
```

#### Proof

Let `I_1,...,I_r` be iid uniform indices in `[N]`, independent of the
coordinates, and put

```text
L_N(f)=N^(-1)sum_(i=1)^N f(X_i).                     (3.4)
```

The indices are all distinct with probability `a_(N,r)`.  Conditional on
that event, exchangeability makes the selected ordered tuple have the
same law as `(X_1,...,X_r)`.  On the collision event the product is bounded
by one.  Hence

```text
E product_j L_N(f_j)=a_(N,r)c_N+R,
|R|<=1-a_(N,r).                                      (3.5)
```

Centering and the pair-product hypothesis give

```text
E L_N(f)^2=mu(f^2)/N<=1/N.                           (3.6)
```

Cauchy--Schwarz in the first two factors of (3.5), and the bound
`||L_N(f_j)||_infinity<=1` in the others, give

```text
|E product_j L_N(f_j)|<=1/N.                         (3.7)
```

This proves (3.2).  Since
`1-a_(N,r)<=binom(r,2)/N` and `a_(N,r)>=1/2` for
`N>=r(r-1)`, (3.3) follows.  QED.

### Corollary 3.2 (approximate homogeneous bad cliques are bounded)

Suppose `X_1,...,X_N` have product pair marginals and, for every ordered
tuple of distinct indices `(i_1,...,i_r)`,

```text
|E product_j f_j(X_(i_j))-c|<=epsilon.               (3.8)
```

Average the law over `S_N`.  The averaged law still has product pair
marginals, and its coefficient differs from `c` by at most `epsilon`.
Consequently

```text
|c|<=epsilon+[1-a_(N,r)+1/N]/a_(N,r).                (3.9)
```

For fixed `c!=0` and `epsilon<|c|/2`, (3.9) bounds `N` in terms of `r`
and `c`.

This is the precise Ramsey boundary.  Coloring `r`-subsets by a finite
quantization of their fixed moment and applying Ramsey can produce large
homogeneous sets, but arbitrarily large homogeneous sets cannot have the
fixed bad color.  A diagonal Ramsey construction may therefore produce a
spreadable limit only by losing the distinguished bad `r`-set.  If it
retained that set as the generic `r`-law, Theorem 2.1 or the finite bound
(3.9) would already give the contradiction.

Notice that (3.9) requires uniformity over all `r`-tuples in the selected
set.  Knowing one bad line, or all translates of one bad line, gives no
such uniformity.

## 4. What the ordered same-sequence hierarchy actually supplies

Write the axes from outermost to innermost.  The R-109 origin theorem gives
the following exact facts at depth `d`.

1. Every cell has law `mu` and every axis line has law `lambda`.
2. Every coordinate face has the lower ordered law obtained by deleting
   that axis.
3. Every proper family of complete slabs in the distinguished innermost
   direction has product law.
4. The next outermost direction is adjoined by the graph limit (0.1).

Every two distinct cells have law `mu^2`.  Indeed, for
`v!=w in [r]^d`, restrict to the face obtained by fixing every coordinate
strictly after the last axis on which `v` and `w` differ.  In that face the
last differing axis is innermost.  The two cells lie in two distinct
members of a proper family of slabs, and `r>=3`, so the proper-slab law
gives `mu^2`.

The hierarchy is projective over **ordered axes**.  This is a Hamming-array
consistency statement.  It does not say that an arbitrary injection of a
set of cells into a larger Hamming cube preserves the law.  The licensed
maps are ordered face embeddings and Hamming relabelings; they preserve
the incidence predicate

```text
L(v_1,...,v_r) = "the cells form one complete axis line".       (4.1)
```

The bad joining is attached precisely to the predicate (4.1).

## 5. Exact symmetrization of the axes

This section records the strongest legitimate finite-permutation
construction.

For a finite axis set `I` and a total order `prec` on `I`, let
`eta_(I,prec)` be the relabeling of the ordered law `eta_|I|` to
`X^([r]^I)`.  If `J subset I`, let

```text
R_(I,J):X^([r]^I)->X^([r]^J)                         (5.1)
```

be restriction to a fixed coordinate face on the axes in `I\J`.  Face
consistency says

```text
(R_(I,J))_*eta_(I,prec)=eta_(J,prec|J).              (5.2)
```

Define

```text
bar_eta_I=1/|I|! sum_(prec) eta_(I,prec),             (5.3)
```

where the sum is over all total orders of `I`.

### Proposition 5.1

The family `(bar_eta_I)` is projectively consistent and invariant under
every finite permutation of the axes.  It therefore has an infinite
axis-exchangeable projective limit.  Every axis line of that limit has law
`lambda`, and every two distinct cells have law `mu^2`.

#### Proof

Axis invariance is immediate from the uniform average.  Under restriction
from `I` to `J`, every total order of `J` has exactly

```text
|I|!/|J|!
```

extensions to a total order of `I`.  Equations (5.2)--(5.3) therefore give

```text
(R_(I,J))_*bar_eta_I=bar_eta_J.                      (5.4)
```

Kolmogorov extension applies because the cell spaces are standard.  Axis
lines and pair laws are unchanged by an axis relabeling, so Section 4
gives the last assertions.  QED.

### 5.1 Why the dynamic recursion is lost

The construction can be coupled to a uniform random total order of the
axes: conditional on the order, the array has the corresponding ordered
law.  At finite depth, (0.1) inserts the new axis only at the outermost
rank.  Therefore

```text
cluster_p(bar_eta_d)
 =1/d! sum_(prec on [d]) eta_([d] union {new}, new outermost prec),
                                                               (5.5)
```

whereas `bar_eta_(d+1)` averages over all `(d+1)!` orders and places the
new axis at every possible rank.  Formula (5.5) equals `bar_eta_(d+1)`
only after an additional identity equating the relevant order-chamber
laws, or at least their rank averages.  Such an identity is an exchange of
nested weak limits and is not contained in (0.1).

There is also an endpoint formulation.  The proper complete-slab law
directly certified by the ordered recursion belongs to the innermost axis.
In a uniform order
on `d` axes, a fixed axis is innermost with probability `1/d`.  In the
projective infinite exchangeable random order, there is almost surely no
innermost axis: if a maximum existed, exchangeability would give the same
probability that it equals `j` for every `j`, and countable additivity
forces all these probabilities to be zero.  Thus the certified
product-slab endpoint moves to infinity under axis symmetrization.  This
does not assert that some additional, presently unproved slab independence
could not hold in another direction.

Marking the innermost axis retains its product-slab law, but then the law
is only exchangeable among the unmarked axes.  Removing the mark is exactly
the limit-interchange step, not a harmless relabeling.

## 6. Root arms: de Finetti applies to blocks and leaves a top tail

Let `o` be the all-zero root cell of the infinite axis-exchangeable array,
and for each axis `j` put

```text
B_j=(X_(o with coordinate j replaced by b))_(1<=b<=r-1)
       in X^(r-1).                                   (6.1)
```

Axis exchangeability makes `(B_j)` an exchangeable sequence of blocks,
and each marked line `(X_o,B_j)` has law `lambda`.  De Finetti gives a
random probability measure `Theta` on `X^(r-1)` such that, conditionally
on `Theta`, the arms are iid with law `Theta`.  Conditioning first on the
invariant root and then using de Finetti gives the marked disintegration

```text
lambda(dx,db)=integral kappa_theta(dx) theta(db) dtau(theta),   (6.2)
```

where `tau=Law(Theta)` and `kappa_theta` is the conditional law of the root
given `Theta`.

Pair independence of individual cells forces every one-coordinate
marginal of `Theta` to equal `mu` almost surely.  For a bounded `f` and a
role `b`,

```text
E Theta_b(f)=mu(f),
E Theta_b(f)^2=E f(B_1^b)f(B_2^b)=mu(f)^2.           (6.3)
```

It does not force

```text
Theta=mu^(r-1).                                      (6.4)
```

Indeed, (6.4) would follow from pair independence of the **whole blocks**
`B_1,B_2`, but that is a `2(r-1)`-cell assertion rather than a two-cell
assertion.

Choose fixed centered witnesses `f_0,...,f_(r-1)` for the bad joining and
put

```text
g(b_1,...,b_(r-1))=product_(i=1)^(r-1) f_i(b_i).    (6.5)
```

Then, with `b(theta)=integral f_0 d kappa_theta`,

```text
c=integral product_i f_i d lambda
 =E[b(Theta) Theta(g)] !=0.                          (6.6)
```

Thus the bad coefficient proves that the block directing tail is
nontrivial; it does not contradict block exchangeability.  A de Finetti
argument closes only after proving the additional full-arm square identity

```text
E Theta(g)^2=(integral g dmu^(r-1))^2                (6.7)
```

on a determining family of block tests.  Formula (6.7) is not a consequence
of (6.3).

Flattening the arms into one sequence preserves the partition into
`(r-1)`-tuples, hence only block exchangeability.  Uniformly forgetting the
partition makes a complete bad line a vanishing fraction of all
`r`-subsets.  Marking the partition retains the defect but changes the
language and prevents application of Theorem 2.1 to unmarked cells.

## 7. An all-depth axis-exchangeable stress and exact vertex dilution

Fix `0<|a|<1`.  Let

```text
A=F_2,
W={u in A^[r]:sum_i u_i=0},
V_d=W^(tensor d) subset A^([r]^d).                   (7.1)
```

Choose `K^(d)` Haar-uniform on `V_d`, and independently choose iid signs
`Z_v` with `E Z_v=a`.  A cell is

```text
X_v=(K_v,Z_v),
mu=Haar_(F_2) tensor Law(Z_v),                        (7.2)
```

and `eta_d^tc` is the law of the full array.

The tensor construction is projective and invariant under every
permutation of axes and of the `r` labels in each axis.  Every proper
family of complete slabs is a product family in every direction.  At the
root, the arms in distinct directions are iid conditional on the hard
root bit.  Every line has hard law Haar on `W` and independent cell noises.

The fixed cell observable

```text
f(k,z)=(-1)^k z                                      (7.3)
```

is centered, has norm one, and satisfies on every line

```text
E product_(v in line) f(X_v)=a^r.                    (7.4)
```

Thus the model retains one fixed soft scalar coefficient strictly between
zero and one at every depth.

### Lemma 7.1 (minimum dual words are exactly the lines)

For `d>=1`, every nonzero word in `V_d^perp` has Hamming weight at least
`r`, and its weight is exactly `r` if and only if it is the indicator of
one coordinate line.

#### Proof

For `d=1`, `W^perp` is spanned by the all-one word, so the claim is clear.
Assume it at depth `d-1`.  Write a word `h in V_d^perp` as `r` slabs

```text
h=(h_0,...,h_(r-1)).                                 (7.5)
```

Since `V_d=W tensor V_(d-1)`, orthogonality says precisely

```text
h_i+h_j in V_(d-1)^perp       for every i,j.         (7.6)
```

If one slab is zero, every nonzero slab belongs to
`V_(d-1)^perp` and therefore has weight at least `r`.  Equality in total
weight can occur only for one nonzero slab, which by induction is a lower
coordinate line.

If no slab is zero, there are `r` nonzero slabs, so the total weight is at
least `r`.  Equality forces every slab to be a unit vector.  Two distinct
unit vectors have sum of weight two, which cannot be a nonzero member of
`V_(d-1)^perp` because `r>=3`.  Hence all unit vectors occupy the same
position, and `h` is the line in the newly displayed direction.  QED.

### Proposition 7.2 (exact full-cell symmetrization)

Put `N=r^d` and average `eta_d^tc` under all `N!` permutations of its
cells.  Call the resulting law `rho_d`.  Then its pair marginals are
`mu^2`, and

```text
E_(rho_d) product_(j=1)^r f(X_j)
 =a^r [d r^(d-1)]/binom(r^d,r).                      (7.7)
```

Consequently the coefficient tends to zero.  In fact, for every fixed
`k`, the first `k` coordinates of `rho_d` converge to `mu^k`.

#### Proof

For a set `S` of cells, Haar orthogonality gives

```text
E (-1)^(sum_(v in S)K_v)
 =1_(1_S in V_d^perp).                               (7.8)
```

The independent noises contribute `a^|S|`.  By Lemma 7.1, for `|S|=r`
the moment is `a^r` exactly on coordinate lines and is zero otherwise.
There are `d r^(d-1)` coordinate lines, proving (7.7).  The same minimum
distance statement for sets of size two gives the product pair marginal.

For the last assertion, take an arbitrary subsequence in `d` and then a
diagonal subsequence on which every fixed finite marginal of `rho_d`
converges.  The limiting consistent family is an infinite exchangeable
law with pair marginal `mu^2`.  Theorem 2.1 makes it `mu^N`.  Since every
subsequential limit is the same, the original finite marginals converge
to product.  QED.

### 7.1 The root-arm tail is explicit

In this model, conditional on the hard root bit `K_o=k`, the hard parts of
different arms are iid and uniform subject to

```text
sum_(b=1)^(r-1) K_(j,b)=k.                           (7.9)
```

All exposed noises remain iid.  Hence the directing law in Section 6 is
`Theta=theta_(K_o)`.  It has every one-coordinate marginal `mu`, but it is
not `mu^(r-1)`.  With the fixed test

```text
g((k_b,z_b)_b)=product_b (-1)^(k_b)z_b,              (7.10)
```

one has

```text
theta_k(g)=(-1)^k a^(r-1),
E[f(X_o)|K_o=k]=(-1)^k a,                            (7.11)
```

and (6.6) is exactly `a^r`.  Thus the full-block directing tail, pairwise
independent cells, axis exchangeability, and a fixed nonzero line defect
coexist at all depths.

The model is also dynamically realizable level by level: take the
Bernoulli shift on iid temporal copies of the depth-`d` array.  This shift
is mixing and has `eta_d^tc` as its one-time cell joining.  Along a
separated marked row, however, complete depth-`d` arrays become independent,
so its cluster is `(eta_d^tc)^r`, not `eta_(d+1)^tc`.  Thus this is an exact
stress for every origin-free exchangeability assertion, but it is not a
counterexample to the same-sequence graph identity (0.1).

## 8. The missing consistency axioms

The preceding calculations isolate two distinct missing statements.

### 8.1 Order erasure

To make the axis symmetrization preserve the graph recursion, one needs
compatibility of (0.1) with insertion of the new scale at every rank of the
nested limit order.  A sufficient form is equality of the laws obtained
by every finite permutation of the nested weak limits.  This is stronger
than ordered face consistency and is not supplied by Ramsey covariance.
Even if proved, order erasure would give only axis exchangeability; the
tensor-code model shows that this is not yet cell exchangeability.

### 8.2 Incidence erasure, or vertex spread

For a fixed nonzero centered witness `c`, a finite vertex-spread statement
would provide, for arbitrarily large `N`, individually indexed copies
`alpha_(N,1),...,alpha_(N,N)` such that

```text
(i)  every pair is product;
(ii) their law is approximately invariant under all S_N permutations;
(iii) every role-assigned r-tuple has the same fixed coefficient c+o(1).
                                                               (8.1)
```

Equivalently, after exact symmetrization, the bad line would remain a
nonvanishing generic `r`-marginal.  Theorem 3.1 shows that (8.1) is
incompatible with `c!=0` for unbounded `N`.  Therefore deriving (8.1) from
the same-sequence origin would itself close the least-order contradiction.

R-109 supplies instead

```text
one fixed bad coefficient on every marked Hamming line,
Hamming-face projectivity,
and one oriented same-sequence graph recursion.      (8.2)
```

The maps in (8.2) preserve the line-incidence predicate.  They never send
one vertex of a line independently to a generic cell.  The number of
certified bad lines among `N=r^d` cells is only `d r^(d-1)`, and Section 7
shows that this sparsity can be exact rather than merely a counting defect.

At the rooted-block level, an alternative sufficient axiom is the
full-arm square identity (6.7), or pair independence of complete arms.
It would make the de Finetti directing law deterministic.  This is not a
pair-cell statement and cannot be inferred from least-order mixing.

## 9. Adversarial and quantifier audit

1. **Fixed observables.**  The witnesses `f_j` in Sections 2--3 are fixed
   elements of the base algebra.  The tensor stress uses the same fixed
   `f(k,z)=(-1)^kz` at every cell and every depth.
2. **Rows versus cells.**  De Finetti for `(B_j)` concerns values in
   `X^(r-1)`.  It does not make the `r-1` entries of different blocks an
   exchangeable sequence of individual copies.
3. **Axes versus cells.**  Proposition 5.1 is exact axis exchangeability.
   It does not claim invariance under `S_(r^d)`.
4. **Spreadability.**  Ryll--Nardzewski applies to an ordinary sequence of
   standard-Borel values or whole probability-algebra copies.  An
   incidence-indexed Hamming array is a relational array, not such a
   sequence.
5. **Ramsey retention.**  Ramsey supplies an unspecified homogeneous
   color.  Corollary 3.2 proves that a fixed nonzero bad color cannot be
   homogeneous on arbitrarily large pair-independent vertex sets.
6. **Permutation cancellation.**  If `lambda` is nonsymmetric, (2.7)--(2.8)
   gives a lossless symmetric paired witness.  The failure is not caused
   by an unfortunate orientation of the original coefficient.
7. **Dynamic origin.**  The tensor model and its Bernoulli lift are used
   only to falsify implications which have forgotten (0.1).  They are not
   asserted to be off-diagonal limits of one mixing transformation with
   the recursive law prescribed by R-109.
8. **All measurable sets.**  Theorem 2.1 passes from finite partitions to
   the complete sigma algebra by the uniform symmetric-difference estimate
   (2.6).

## 10. Registry summary

- **Mechanism tested:** symmetrize or Ramsey-spread the exact R-109
  same-sequence hierarchy and apply de Finetti to pair-independent copies.
- **Strongest proved statements:** Theorem 2.1 (whole-copy spreadability
  plus pair independence is iid), Theorem 3.1 (explicit finite
  vertex-extendibility bound), Proposition 5.1 (coherent exact
  axis-symmetrization), and Proposition 7.2 (exact line-defect dilution in
  an all-depth tensor hierarchy).
- **Exact unresolved step:** derive cell-level vertex spread, or the
  full-arm square identity, from the same-sequence graph recursion while
  retaining a fixed bad coefficient.  Axis-order symmetrization alone loses
  the graph recursion and, even if repaired, remains insufficient.
- **Strength of the gap:** vertex spread with a retained nonzero coefficient
  is a contradiction by Theorem 3.1 and hence is theorem-strength for the
  least-order problem.  Order erasure is weaker but not sufficient by
  itself.
- **Concrete tests:** the genuine ordered R-109 hierarchy; the all-depth
  `W^(tensor d)` parity hierarchy; its levelwise Bernoulli shift; the
  rooted secret-sharing directing law `theta_(K_o)`; and the lossless
  paired square for nonsymmetric defects.
- **Remaining adversarial objection:** no proved identity from off-diagonal
  origin erases Hamming incidence or turns a fixed complete-arm test into a
  pair-cell test.  Any proposed promotion must exhibit this identity on
  fixed observables and preserve the ordinary same-sequence graph limit,
  rather than average over moving roles or nested-limit orders.
