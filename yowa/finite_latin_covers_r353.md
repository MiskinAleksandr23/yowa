# R-353 — Finite Latin covers of proper-product tensors: the exact three-role theorem, resolvable-design boundary, and origin ledger

## 0. Scope and outcome

Let `r>=3`, let `A_i` be finite alphabets, and let `p` be a rational
probability on `product_(i<r) A_i`.  Write `alpha_i` for its one-coordinate
marginals and assume that every proper marginal of `p` is the corresponding
product marginal.  This note asks when there are equally sized finite sets
`X_i`, coordinate maps `pi_i:X_i->A_i`, and a full Latin relation

```text
R subset product_(i<r) X_i                               (0.1)
```

whose uniform law projects to `p`.  Full Latin means that deleting any one
coordinate maps `R` bijectively onto the product of the other `r-1` sets.
Equivalently, any `r-1` fine coordinates determine the last one.

The conclusions are the following.

1. There is an exact integer-detachment characterization at every proposed
   blow-up order `N`.  It is a finite zero-one feasibility problem, and a
   cover at one order gives covers at all integer multiples of that order.
2. For `r=3`, the marginal balance equations are sufficient at every
   arithmetically admissible `N`.  A self-contained proof uses only the
   one-factorization of a regular bipartite multigraph, itself proved from
   Hall's theorem.  Thus every rational pairwise-independent triple has a
   finite Latin-square cover.
3. For `r>=4`, the corresponding last step is a resolvable multipartite
   design problem.  At `r=4` one must factor a tripartite 3-graph of constant
   pair-degree into Latin-square graphs.  Constant pair-degree does not imply
   such a factorization.  In higher arity the factors are index-one
   transversal designs of strength `r-2`.  No general higher-dimensional
   amalgamation or design theorem is asserted here.
4. A rational full-support noisy-parity law has an explicit affine-group
   cover in every arity.  Full support by itself, however, is not used to
   claim a general design theorem.
5. The standard `4 times 4 times 4` line-stochastic tensor whose support
   contains no Latin square is not an obstruction to correlated blow-up.
   It is the quotient of an explicitly displayed Latin square of order `8`.
   Viewed as a deterministic four-role secret, it has no output-only
   refinement at order `4`, but an explicit family of eight Latin squares
   gives a full four-role quasigroup cover at order `8`.
6. Correlated Latin extensions, independent coordinatewise stochastic lifts,
   and downward local factors are different operations.  Independent local
   lifting cannot harden a soft law.  A static correlated cover has no
   automatic off-diagonal origin.  Common dynamical factors and actual rows
   of one fixed extension do preserve ordinary graph origin.

The note is finite and combinatorial until Section 8.  In particular, no
dynamical realization is used to prove a finite cover.

---

## 1. Exact finite formulation

Delete zero-mass letters from each `A_i`, so every `alpha_i(a)` is positive.
A full Latin relation forces all fine alphabets to have the same cardinality.
Indeed, fix the other `r-2` coordinates.  The allowed pairs in coordinates
`i,j` form the graph of a bijection `X_i->X_j`.

Fix a common order `N`.  If a cover exists, necessarily

```text
f_i(a)=N alpha_i(a) in Z_(>0),
t(a_0,...,a_(r-1))=N^(r-1) p(a_0,...,a_(r-1)) in Z_(>=0). (1.1)
```

The proper-product hypothesis becomes the integer balance system

```text
sum_(a_i) t(a_0,...,a_(r-1))
   = product_(j!=i) f_j(a_j)             for every i and a_(-i). (1.2)
```

Call `N` **admissible** if (1.1) holds.  Rationality guarantees at least one
admissible `N`.

Choose canonical disjoint sets `X_(i,a)` of sizes `f_i(a)`, put

```text
X_i = disjoint_union_(a in A_i) X_(i,a),
pi_i(x)=a for x in X_(i,a),                              (1.3)
```

and introduce zero-one variables `z_x`, `x in product_i X_i`.

### Proposition 1.1 (exact fixed-order characterization)

The tensor `p` has a Latin cover of order `N` if and only if the following
finite system has a zero-one solution:

```text
sum_(x_i in X_i) z_(x_0,...,x_(r-1))=1
       for every i and every fixed x_(-i),               (1.4)

sum_(x_i in X_(i,a_i), all i) z_x=t(a_0,...,a_(r-1))
       for every coarse tuple a.                         (1.5)
```

#### Proof

For a cover take `z` to be the incidence function of `R`.  Full Latinness is
exactly (1.4), and the block counts are (1.5).  Conversely, the support of a
zero-one solution of (1.4) is a full Latin relation.  Its uniform measure
assigns the coarse block `a` mass

```text
t(a)/N^(r-1)=p(a),                                       (1.6)
```

by (1.5).  `square`

Thus (1.2) is the complete linear balance condition, while integrality of the
zero-one detachment (1.4)--(1.5) is the exact combinatorial issue.

### Proposition 1.2 (multiplicative permanence)

If `p` has a cover of order `N`, then it has a cover of order `kN` for every
integer `k>=1`.

#### Proof

Let `G` be a group of order `k`.  Replace `X_i` by `X_i times G` and put

```text
R'={((x_i,g_i))_(i<r):(x_i)_(i<r) in R and sum_i g_i=0}. (1.7)
```

Use additive notation; no commutativity is needed if a fixed ordered product
is used instead.  Any `r-1` pairs `(x_i,g_i)` determine the missing `x_i` by
`R` and the missing `g_i` by (1.7).  Hence `R'` is full Latin.  Each old edge
has `k^(r-1)` lifts, so its coarse block count is multiplied by
`k^(r-1)`, exactly as required at order `kN`.  `square`

---

## 2. The only factorization lemma needed for three roles

### Lemma 2.1 (regular bipartite one-factorization)

Every finite `d`-regular bipartite multigraph with `d>=1` is the edge-disjoint
union of `d` perfect matchings.

#### Proof

Let the sides be `U,V`.  Regularity gives `|U|=|V|`.  For `S subset U`, the
`d|S|` incident edges all end in `N(S)`, which has total degree
`d|N(S)|`.  Hence `|S|<=|N(S)|`.  Hall's theorem gives a perfect matching.
Remove it; the remaining graph is `(d-1)`-regular.  Induct on `d`.  Parallel
edges cause no change in the argument.  `square`

The following proof is a finite version of outline-Latin amalgamation, but it
is included in full so that no design theorem is imported.

### Theorem 2.2 (every finite rational triple has a Latin cover)

Let `A,B,C` be finite.  Suppose positive integer weights `f,g,h` have common
total `N`, and nonnegative integers `t_(abc)` satisfy

```text
sum_c t_(abc)=f_a g_b,
sum_b t_(abc)=f_a h_c,
sum_a t_(abc)=g_b h_c.                                  (2.1)
```

Then there are sets `X,Y,Z` of size `N`, maps

```text
pi_A:X->A,  pi_B:Y->B,  pi_C:Z->C                       (2.2)
```

with fibre sizes `f,g,h`, and a Latin square `L:X times Y->Z` such that

```text
#{(x,y):pi_A(x)=a, pi_B(y)=b, pi_C(L(x,y))=c}=t_(abc).  (2.3)
```

#### Proof

**First split the `A`-vertices.**  Fix `a`.  Form a bipartite multigraph on
`B,C` with `t_(abc)` parallel edges between `b,c`.  Its degrees are
`f_a g_b` at `b` and `f_a h_c` at `c`.  Split each `b` into `g_b` clones by
distributing its incident edges into groups of `f_a`; independently split
each `c` into `h_c` clones in the same way.  Every original edge now has one
clone endpoint on each side, and the resulting bipartite multigraph is
`f_a`-regular on `N+N` vertices.  By Lemma 2.1, color its edges with `f_a`
perfect matchings.  Let the colors be the elements of a set `X_a`.

After projection back to `B,C`, the matching colored `x in X_a` has degree
`g_b` at each `b` and degree `h_c` at each `c`.  If `m_(xbc)` is its edge
multiplicity, then

```text
sum_c m_(xbc)=g_b,       sum_b m_(xbc)=h_c,
sum_(x in X_a) m_(xbc)=t_(abc).                         (2.4)
```

Put `X=disjoint_union_a X_a`.

**Now split the `B`-vertices.**  Fix `b`.  Form the bipartite multigraph on
`X,C` having `m_(xbc)` edges between `x,c`.  Every `x` has degree `g_b`, and
`c` has degree

```text
sum_x m_(xbc)=sum_a t_(abc)=g_b h_c.                    (2.5)
```

Split `c` into `h_c` clones of degree `g_b`.  The result is a
`g_b`-regular bipartite multigraph with `N` vertices on each side.  Factor it
into `g_b` perfect matchings and label them by a set `Y_b`.  Put
`Y=disjoint_union_b Y_b`.

For every `(x,y) in X times Y`, its matching contains exactly one edge at
`x`; let `M(x,y)` be the coarse endpoint `c` of that edge.  Equation (2.4)
shows that every row of `M` contains `h_c` copies of `c`, while the clone
count in the second factorization shows the same for every column.  Thus, for
each `c`, the cells labeled `c` form an `h_c`-regular bipartite graph on
`X,Y`.

**Finally split the `C`-symbols.**  Factor that graph into `h_c` perfect
matchings and label them by a set `Z_c`.  In a cell `(x,y)` replace its coarse
label `c` by the label of the matching containing that cell.  With
`Z=disjoint_union_c Z_c`, the resulting array `L:X times Y->Z` contains every
fine symbol exactly once in each row and column, hence is Latin.  No edge was
discarded, so (2.3) follows from the last identity in (2.4).  `square`

### Corollary 2.3 (rational pairwise-independent triples)

Every rational pairwise-independent probability on three finite alphabets is
the coordinatewise quotient of a uniform finite Latin-square graph.
Moreover, Theorem 2.2 works at every admissible order `N`, not merely after an
unspecified further enlargement.

#### Proof

Use `f_a=N alpha_a`, `g_b=N beta_b`, `h_c=N gamma_c`, and
`t_(abc)=N^2p_(abc)`.  Pairwise independence is exactly (2.1), and (2.3)
divided by `N^2` gives the required law.  `square`

---

## 3. Three operations which must not be identified

Let `q` be the uniform law of a fine full Latin relation and suppose
`p=(product_i pi_i)_*q`.

### 3.1 Correlated Latin extension

This is the situation just described.  The downward maps `pi_i` are local
and deterministic, but after disintegrating `q` over the complete coarse
tuple `a`, the fine labels usually have a correlated law

```text
q(dx_0,...,dx_(r-1) | a_0,...,a_(r-1)).                 (3.1)
```

That posterior correlation is the resource which lets a deterministic fine
graph project to a soft coarse conditional kernel.

### 3.2 Coordinatewise stochastic lift

A faithful independent local lift instead first samples `A~p` and then uses
kernels supported on the corresponding fibres:

```text
tilde p(dx_0,...,dx_(r-1))
 =sum_a p(a) product_i K_i(a_i,dx_i),
K_i(a_i,pi_i^(-1){a_i})=1.                              (3.2)
```

This construction does not contain the correlation in (3.1).

### Proposition 3.1 (independent local lifting cannot harden)

If the law (3.2) is a full Latin graph law, then every coarse coordinate
`A_i` was already a measurable function of `A_(-i)`, for every `i`, and every
kernel `K_i(a_i,.)` is Dirac for every positive-mass `a_i`.  Thus a genuinely
soft law has no nontrivial coordinatewise stochastic Latin lift.

#### Proof

Full Latinness makes `X_i` a function of `X_(-i)`, and hence makes
`A_i=pi_i(X_i)` a function of `X_(-i)`.  Under (3.2), conditional on
`A_(-i)`, the variable `X_(-i)` is generated using only the kernels in the
other roles and is conditionally independent of `A_i`.  A random variable
which is both measurable with respect to `X_(-i)` and conditionally
independent of `X_(-i)` over `A_(-i)` is measurable with respect to
`A_(-i)`: for each coarse letter, its conditional indicator equals its own
conditional probability and is therefore zero or one.  Thus `A_i` is a
function of `A_(-i)`.

Conditional on the full coarse tuple and on `X_(-i)`, independence in (3.2)
leaves the conditional law of `X_i` equal to `K_i(A_i,.)`.  The same
conditional law is Dirac because `X_i` is determined by `X_(-i)`.  Hence the
kernel is Dirac.  Positive one-coordinate marginals remove any unused
letters.  Repeat for every `i`.  `square`

### 3.3 Downward local factors

A local factor applies a deterministic map separately to each already
existing coordinate.  It discards information; it is not an inverse to
(3.1) and does not construct fine labels.  A local factor of a fine Latin
graph can be soft, as Corollary 2.3 shows.  Conversely, a factor of a soft
law may become hard only by coarsening the target law, not by producing the
prescribed correlated extension.

---

## 4. An explicit full-support cover: noisy parity in every arity

For `theta in Q`, `|theta|<=1`, define on `F_2^r`

```text
p_theta(a_0,...,a_(r-1))
 =2^(-r)(1+theta (-1)^(sum_i a_i)).                     (4.1)
```

Every proper marginal is uniform product; the law has full support exactly
when `|theta|<1`.

### Proposition 4.1 (affine cover of rational noisy parity)

For every rational `theta` in `[-1,1]` and every `r>=3`, the tensor (4.1)
has a finite full Latin cover.

#### Proof

Choose a finite cyclic group `H` and a map `q:H->F_2` such that

```text
|H|^(-1) sum_(h in H) (-1)^(q(h))=theta.                (4.2)
```

For example, if `theta=a/b`, take `|H|=2b`, with `b+a` zeros and `b-a`
ones.  Put `G=F_2 times H`.  Take `X_0,...,X_(r-2)` independently uniform
in `G` and set

```text
X_(r-1)=-sum_(i<r-1) X_i.                               (4.3)
```

The zero-sum relation in `G^r` is full Latin.  Writing `X_i=(B_i,U_i)`, set

```text
pi_i(B_i,U_i)=B_i                    for i<r-1,
pi_(r-1)(B_(r-1),U_(r-1))
   =B_(r-1)+q(U_(r-1)).                                 (4.4)
```

All maps have equal fibres.  Since `sum_i B_i=0`, the parity of the coarse
tuple is `q(U_(r-1))`.  The variable `U_(r-1)` is uniform in `H` and is
independent of the first `r-1` coarse bits.  Equations (4.2)--(4.4) therefore
give exactly (4.1).  `square`

When `|theta|<1`, Proposition 3.1 shows that this extension is necessarily
correlated after conditioning on the coarse tuple; it is not an independent
coordinatewise stochastic lift.

---

## 5. The `4 times 4 times 4` non-Latin tensor

Let `A_(xyz)` be the indicator that `z` belongs to the displayed set:

```text
             y=0    y=1    y=2    y=3
x=0          {0,2}  {1,3}  {2,3}  {0,1}
x=1          {2,3}  {0,2}  {0,1}  {1,3}
x=2          {0,1}  {1,3}  {0,2}  {2,3}
x=3          {1,3}  {0,2}  {1,3}  {0,2}.               (5.1)
```

Every axis line of `A` has sum `2`, so

```text
p_(xyz)=A_(xyz)/32                                      (5.2)
```

is pairwise independent with uniform marginals.

There is no order-four Latin square supported in `A=1`.  Indeed, the only
supported permutation rows for `x=0,1,2` are respectively

```text
0321, 2130;       2013, 3201;       0123, 1302.         (5.3)
```

Columnwise distinctness between the first two rows leaves only

```text
(0321,2013) or (2130,3201),                              (5.4)
```

and neither possible third row is columnwise distinct from either pair.
Consequently `A/2` is not a convex combination of order-four Latin
incidence tensors: any positive summand would have support contained in
`A=1`.

This same tensor nevertheless has a correlated Latin cover of order `8`.
Group fine rows, columns, and symbols in consecutive pairs and use the Latin
square

```text
5 1 7 3 6 4 2 0
1 5 3 7 4 6 0 2
7 4 5 1 2 0 6 3
4 7 1 5 0 2 3 6
3 0 6 2 5 1 7 4
0 3 2 6 1 5 4 7
6 2 4 0 7 3 5 1
2 6 0 4 3 7 1 5.                                      (5.5)
```

Every row and column in (5.5) is a permutation.  Direct block counting gives

```text
#{(u,v): floor(u/2)=x, floor(v/2)=y,
          floor(L(u,v)/2)=z}=2 A_(xyz).                 (5.6)
```

The uniform graph law has `64` cells, so (5.6) projects exactly to (5.2).
Thus failure of a same-alphabet Latin refinement or convex decomposition is
not failure of a correlated blow-up.

---

## 6. The same tensor as a four-role stress

Let `U,V,W` be independent uniform letters in `{0,1,2,3}` and put
`D=A_(UVW)`.  Its four-role law is

```text
hat p(x,y,z,d)=4^(-3) 1_{d=A_(xyz)}.                    (6.1)
```

The line balances in (5.1) say that `D` is fair and independent of every
pair of shares.  Together with independence of `U,V,W`, this proves that
every proper marginal of (6.1) is product.

There is no output-only order-four Latin refinement of (6.1).  Such a
refinement would be a ternary quasigroup `F:{0,1,2,3}^3->{0,1,2,3}` and a
balanced output map to `{0,1}`.  Each of the two fine symbols over `1` would
have a Latin-square graph contained in `A=1`, contradicting (5.3)--(5.4).

Simultaneous input blow-up changes the answer.  The following is an explicit
order-eight certificate.  Each line below is one row, with the eight digits
giving the entries in columns `0,...,7`:

```text
L0: 51736420  15374602  74512063  47150236
    30625174  03261547  62407351  26043715

L1: 40627531  04265713  65403172  56041327
    21734065  12370456  73516240  37152604

L2: 04265713  40627531  56041327  65403172
    12370456  21734065  37152604  73516240

L3: 15374602  51736420  47150236  74512063
    03261547  30625174  26043715  62407351.             (6.2)
```

Each `L_j` is a Latin square.  More precisely, writing `S_(xy)` for the set
in cell `(x,y)` of (5.1), the certificate satisfies

```text
{L_j(u,v):0<=j<4}
 ={2z+epsilon:z in S_(floor(u/2),floor(v/2)),
                 epsilon in {0,1}}.                    (6.3)
```

Let

```text
tau(2z+epsilon)=2(3-z)+epsilon                          (6.4)
```

and set `L_(j+4)=tau o L_j` for `0<=j<4`.  The permutation `z|->3-z`
sends every set displayed in (5.1) to its complement.  Hence (6.3) implies
that, for every cell `(u,v)`,

```text
{L_j(u,v):0<=j<8}={0,1,...,7}.                          (6.5)
```

Define `F:{0,...,7}^3->{0,...,7}` by

```text
F(u,v,w)=the unique j such that w=L_j(u,v).             (6.6)
```

Equation (6.5) gives uniqueness in the output direction.  For fixed `j`,
Latinness of `L_j` gives uniqueness in the `u`- and `v`-directions, and
`w=L_j(u,v)` gives uniqueness in the `w`-direction.  Thus the graph of `F`
is a full four-way Latin relation.

Use `floor(u/2),floor(v/2),floor(w/2)` as the first three coarse maps and

```text
pi_3(j)=1 if j<4, and pi_3(j)=0 if j>=4.                (6.7)
```

Equations (6.3)--(6.4) give `pi_3(F(u,v,w))=A` of the three coarse inputs.
Every coarse input triple has `2^3=8` fine lifts among the `8^3` graph
points, so the quotient law is exactly (6.1).

This certificate proves two separate facts: the output-only obstruction is
real, and it is not stable under arbitrary simultaneous coordinate blow-up.

---

## 7. What replaces bipartite factorization for `r>=4`

Fix an output coordinate, say `r-1`, and fine sets of order `N`.  Regard

```text
K=product_(i<r-1) X_i                                   (7.1)
```

as the edge set of the complete `(r-1)`-partite `(r-1)`-uniform hypergraph.
A full Latin relation is equivalently a coloring

```text
c:K->X_(r-1).                                           (7.2)
```

For a fine output `v`, the color class `D_v=c^(-1){v}` has the property that
every choice of `r-2` input coordinates extends to exactly one member of
`D_v`.  Thus `D_v` is an index-one transversal design of strength `r-2`
(equivalently an orthogonal array of strength `r-2` and index one).  The
`N` classes `D_v` form a large set partitioning `K`.

For a coarse output letter `d`, put

```text
H_d=union_(v in X_((r-1),d)) D_v.                       (7.3)
```

Then every transversal `(r-2)`-face has degree `f_(r-1)(d)` in `H_d`, the
`H_d` partition `K`, and their coarse input-block counts are the prescribed
numbers `t(a_0,...,a_(r-2),d)`.

### Proposition 7.1 (resolvable-design characterization)

At a fixed admissible `N`, a cover exists if and only if there are hypergraphs
`H_d` satisfying the preceding partition and block-count conditions such
that every `H_d` decomposes into `f_(r-1)(d)` edge-disjoint index-one
transversal designs of strength `r-2`.

#### Proof

A cover gives the decomposition (7.2)--(7.3).  Conversely, label all factors
over `d` by the fine output fibre `X_((r-1),d)` and color each edge of `K` by
the unique factor containing it.  The factor property recovers a missing
input coordinate; the partition recovers the output.  The block counts give
(1.5).  `square`

For `r=3`, `K` is bipartite, the `D_v` are perfect matchings, and each `H_d`
is a regular bipartite graph.  Lemma 2.1 is exactly the needed resolution.

For `r=4`, `K` is a complete tripartite 3-graph, every `H_d` has constant
degree on each cross-pair, and its factors `D_v` are Latin-square graphs.
The support `A=1` in (5.1) has pair-degree `2` but contains no Latin-square
graph, so pair-regularity alone does not imply resolution.  Section 6 also
shows why that failure at one scale is not an obstruction at every blow-up.

For `r>=5`, a factor must cover every transversal `(r-2)`-face once, not just
every pair.  The problem is a resolvable high-strength multipartite design
problem together with exact prescribed block counts.  Ordinary divisibility,
one-design existence, or a perfect-matching statement is not by itself the
large-set assertion in Proposition 7.1.

No asymptotic design theorem is used here.  In particular, this note does not
claim that every full-support rational proper-product tensor is coverable for
`r>=4`: applying a dense design theorem would require an exact statement that
simultaneously handles the prescribed partition, exact block counts,
resolution into a large set, and any zero cells.  The proven positive
higher-arity cases here are the affine noisy-parity family and the explicit
four-role tensor of Section 6.  For a general tensor, Proposition 1.1 or 7.1
is the exact remaining finite question.

---

## 8. Ordinary off-diagonal graph origin

Let `(X,mu,T)` be an invertible mixing `Z`-system and

```text
Delta_n=(x |->(T^(n_0)x,...,T^(n_(r-1))x))_*mu.         (8.1)
```

Suppose along pairwise separating tuples `n(m)` one has
`Delta_(n(m))->lambda`.  The following operations have different provenance
behavior.

### 8.1 Operations which preserve ordinary origin

1. **A common dynamical factor.**  If `Phi:(X,T)->(Y,S)` is equivariant,
   then

   ```text
   (Phi^r)_*Delta_n=Delta_n^S.                           (8.2)
   ```

   Hence the coordinatewise image of the limit is an off-diagonal cluster
   of the factor.  A single finite observable has this interpretation through
   its equivariant name map into a shift process.
2. **Actual rows in one fixed extension.**  If
   `rho:(tilde X,tilde T)->(X,T)` is a fixed extension, every physical row
   `(tilde T^(n_i)tilde x)_i` has ordinary graph origin on `tilde X`.
   Selecting a subsequential limit preserves cluster origin by definition.
3. **Independent Bernoulli extension, but only as a soft lift.**  For
   `tilde T=T times B` with `B` Bernoulli, separated rows converge to

   ```text
   lambda times beta^r.                                 (8.3)
   ```

   This is a genuine cluster of the fixed extension and is a coordinatewise
   stochastic lift.  Proposition 3.1 says it cannot make a soft coordinate
   deterministic.
4. **A fixed equivariant measured Latin operation.**  If
   `Q(Tx,Ty)=TQ(x,y)` and `Q_*mu^2=mu`, apply `Q` coordinatewise to two
   independent copies of (8.1).  With `w=Q(x,y)`, the result is exactly
   `(T^(n_i)w)_i`, hence again `Delta_n`.

### 8.2 Operations which do not preserve origin without extra data

1. **Static correlated Latin cover.**  The finite construction supplies a
   law over `lambda`; it supplies neither one fixed extension `tilde T` nor
   fine observables whose physical power rows converge to that law.
2. **Diagonal invariance alone.**  Even an invariant Latin extension need not
   be an off-diagonal cluster of one common extension.  Invariance is weaker
   than the existence of the approximating graph rows in item 8.1(2).
3. **Role-dependent local maps.**  A tuple
   `(phi_i(T^(n_i)x))_i` retains a typed one-source description, but unless
   the `phi_i` arise from one common equivariant factor (or from absorbable
   fixed time offsets), it is not an ordinary same-system off-diagonal row.
4. **A post-limit choice of correlated fibres.**  Disintegrating a static
   joining and choosing a desired correlated conditional law after taking
   the limit does not construct those fibres along the prelimit orbits.

Mixing does not turn any operation in 8.2 into one in 8.1.  The missing datum
is a single fixed dynamical extension and convergence of its actual physical
rows.  Conversely, the independent extension in (8.3) preserves provenance
precisely because it is built before the limit, but its local fibre product
is precisely why it cannot realize the correlated Latin posterior.

---

## 9. Exact ledger

```text
rational proper-product tensor
  + admissible N
  + zero-one detachment (1.4)--(1.5)
      <=> correlated finite Latin cover of order N;       (9.1)

r=3 balance equations
      => detachment by three bipartite factorizations;    (9.2)

r>=4 balance equations
      => outline hypergraph only,
      not an asserted resolvable large-set theorem;       (9.3)

correlated Latin cover
      != independent coordinatewise stochastic lift
      != dynamical off-diagonal realization.             (9.4)
```

The first purely finite statement left unresolved **by this note** is whether
every rational proper-product tensor is coverable for `r>=4`, or, failing
that, to exhibit a tensor which violates Proposition 1.1 for every admissible
blow-up order.
The `4^3` support obstruction does neither: Sections 5--6 give explicit
order-eight covers.  The first unresolved dynamical statement is stronger:
even a positive finite answer would still have to be realized by physical
rows of one fixed mixing extension before it could inherit ordinary
off-diagonal graph origin.
