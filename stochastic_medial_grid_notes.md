# R-104: stochastic medial grids, compatible noise, and tensor-code extensions

## 0. Scope and verdict

Let `q>=3` be a least failed order and put `s=q-1`.  Start after the
homogeneous sign and process-joining reductions.  Thus a sequence of
separated `q`-fold graph joinings converges to a joining `lambda` with all
proper process marginals product, and at time zero its sign law is

```text
P_rho(x_0,...,x_s)
 =2^(-q)(1+rho product_(i=0)^s x_i),       rho!=0.      (0.1)
```

R-099 proved the honest two-scale sum-grid theorem: an iterated limit of
the cells at the sum times has law `lambda` on every row and every column
and has an iid `s by s` corner.  This note determines what the same argument
gives in every fixed dimension, separates deterministic mediality from
stochastic mediality, and tests whether infinite extendibility or a
de Finetti replication removes the soft parameter `rho`.

The conclusions are these.

1. For every fixed `d`, an ordered iterated sum-grid limit on `[q]^d` has
   law `lambda` on every axis line and product law on its interior
   `[s]^d`.  The limits for all finite `d` may be extracted projectively
   consistently.  No exchange of two weak limits is used.
2. In the binary pure-synergy class the conditional kernel is uniquely

   ```text
   K_rho(y|x_1,...,x_s)
      =1/2(1+rho y product_i x_i).                     (0.2)
   ```

   It is a stochastic medial kernel for every `rho`: independent two-level
   composition has effective noise coefficient `rho^(s+1)`.  Therefore
   even genuine Markov mediality does not force `rho=0` or deterministic
   noise.
3. More strongly, for every `rho in [-1,1]` there is one projectively
   consistent family of sign laws on `[q]^d`, for all finite `d`, such
   that the interior `[s]^d` is iid fair, every axis line has law (0.1),
   and every family of fewer than `q` pairwise disjoint axis-line vectors
   has the product of its canonical laws.  All row/column/higher
   interchange identities hold pointwise.  The construction is

   ```text
   X_v=Z_v K_v,                                        (0.3)
   ```

   where `Z_v` are independent biased signs and `K` is Haar measure on the
   tensor parity code `W^(tensor d)`,

   ```text
   W={a in F_2^q: sum_i a_i=0}.                        (0.4)
   ```

   It is an all-dimensional noisy-plaquette adversary, not merely a
   separate finite completion with a positivity radius shrinking in `d`.
4. Replication and de Finetti identify the compatible noise field or a
   directing selector; they do not make copies of the line kernel
   conditionally independent at different nodes.  Replacing shared noise
   by fresh independent Markov noise is an additional identity, not a
   consequence of the sum grids.
5. The adversary retains no verified one-orbit provenance.  Its grid
   coordinates are abstract tensor directions, not internal powers of one
   mixing automorphism applied to one fixed diagonal observable.  The
   obvious completion imposing the same exact parity rule on every
   translated window becomes periodic and exposes a two-point coefficient.
   Hence the precise untested input is the marked additive orbit together
   with all its overlapping translates, not any finite or projective grid
   identity proved here.

The all-dimensional construction rules out a promotion based only on
finite stochastic interchange, proper-line independence, separate
exchangeability, or infinite cubical extendibility.  It does not provide a
counterexample to the `Z`-automorphism conjecture.

Throughout, products of signs may equivalently be read as sums in `F_2`.

---

## 1. Least-order process setup

Normalize every time row by a common shift and write

```text
p(m)=(p_0(m),...,p_s(m)),       p_0(m)=0,              (1.1)
min_(i!=j)|p_i(m)-p_j(m)| -> infinity.                 (1.2)
```

After passing to a subsequence on a countable determining algebra,

```text
lambda_m=Law((T^(p_i(m))x)_(i=0)^s) ->lambda.          (1.3)
```

At a least failed order,

```text
(pi_I)_*lambda=mu^I       for every proper I.          (1.4)
```

After the homogeneous sign reduction, let `G:X->{+-1}` be the fixed fair
sign and let `nu` be its whole-name law.  Under the induced process joining
write the role processes as `X^0,...,X^s` and define the error process

```text
N_t=product_(i=0)^s X^i_t.                             (1.5)
```

Every proper family of the `X^i` has law `nu^I`, while

```text
E N_0=rho!=0.                                         (1.6)
```

For the Laurent row polynomial

```text
a_m(u)=sum_(i=0)^s u^(p_i(m)),                         (1.7)
```

put

```text
(Phi_m z)_t=product_(i=0)^s z_(t+p_i(m)).             (1.8)
```

Then `Phi_m(G-name)` converges in process law to `N`.  The finite identity

```text
Phi_m Phi_l=Phi_l Phi_m                               (1.9)
```

is simply `a_m a_l=a_l a_m`.  Equation (1.9) is an
identity of finite cellular maps.  It does not by itself allow two weak
limits to be exchanged.

Negative times cause no change: (1.7) is Laurent, common translations are
monomials, and all sums below are integer sums.

---

## 2. The exact one-hierarchy stochastic interchange coupling

For `m,l` form the process-valued `q by q` array

```text
Z_ij^(m,l)=T^(p_i(m)+p_j(l))x.                         (2.1)
```

Fix `m` and first let `l->infinity`.  Grouping a cylinder rectangle by
the `j` index freezes the whole `m`-block in each grouped observable.
Ordinary convergence (1.3), with no moving-observable estimate, gives the
law

```text
(Z_ij)=(T^(p_i(m))Y_j),       (Y_0,...,Y_s)~lambda.   (2.2)
```

Then take a cluster point as `m->infinity`.  R-099's exact ledger gives:

```text
every row has law lambda,
every column has law lambda,
the upper-left [s] by [s] corner has law mu^(s^2).     (2.3)
```

At the sign-process level, in the first limit the row and column syndromes
are

```text
R_i=product_j Z_ij=(Phi_l G) shifted by p_i(m),
C_j=product_i Z_ij=(Phi_m G) shifted by p_j(l),
product_i R_i=product_j C_j=product_(i,j)Z_ij.         (2.4)
```

The last equality is pointwise and is the stochastic remnant of
`Phi_m Phi_l=Phi_l Phi_m`.  In the final law, each line separately has the
process joining `lambda` and the open corner is iid.  What is *not* proved
is that conditional noises used by different line completions are fresh
independent samples of one Markov kernel.

The reverse iterated limit is the transpose of a corresponding cluster
law; it is not identified with the first law.  The line identities in
(2.3) are obtained inside one honest hierarchy and do not need that
identification.  A diagonal assertion with `m=l` is neither stated nor
used.

### 2.1 Why this is stronger than an arbitrary joining

An abstract proper-product joining need not admit a square with the same
joining on every row and column and an iid open corner.  In the deterministic
graph sector, (2.3) forces the medial law.  Thus (2.3) is genuine
one-orbit information.  The question in this note is whether its stochastic
version forces the conditional noise to disappear.  Sections 4--7 answer
that question negatively at the level of all grid identities.

---

## 3. Higher ordered sum grids

For fixed `d>=1` and row indices `m_1,...,m_d`, define

```text
Z_(i_1,...,i_d)^(m_1,...,m_d)
 =T^(sum_(a=1)^d p_(i_a)(m_a))x,       i_a in [q].    (3.1)
```

Take the limits in a fixed order, one index at a time, using subsequential
cluster extraction only after each legitimate inner limit.

### Theorem 3.1 (finite-dimensional iterated sum grid)

For every fixed `d`, there is an ordered iterated cluster law `eta^(d)` on
`X^([q]^d)` such that

1. every axis line has law `lambda`;
2. the interior block `[s]^d` has law `mu^(s^d)`.

The family may be extracted so that restriction to the slice
`i_d=0` sends `eta^(d)` to `eta^(d-1)`.

#### Proof

The proof is by induction on `d`.  The case `d=1` is (1.3), and `d=2` is
the sum-grid theorem.

For the inner limit in the last coordinate, group every cylinder test by
`i_d`.  The bracketed observable contains only the fixed earlier scales.
Equation (1.3) replaces the common source by

```text
(Y_0,...,Y_s)~lambda,                                 (3.2)
```

and the remaining `(d-1)`-grid in slice `i_d` is formed from `Y_i`.
An axis line parallel to the last direction is a common diagonal translate
of (3.2), hence has law `lambda`.  An axis line in any earlier direction
uses one fixed marginal `Y_i~mu` and converges to `lambda` when its own
scale is sent to infinity.

For the interior, the slice bases

```text
Y_0,...,Y_(s-1)                                       (3.3)
```

are independent with law `mu` by the proper marginal of `lambda`.  By the
induction hypothesis, the interior in each of these `s` slices is
`mu^(s^(d-1))`; independence of the bases makes the `s` slice interiors
independent.  This gives `mu^(s^d)`.

At every finite stage, the slice with `i_d=0` is literally the
`(d-1)`-grid because `p_0(m_d)=0`.  Compactness and a countable diagonal
extraction over `d` therefore give the stated projective consistency.  No
limit is interchanged.  QED.

### 3.2 Exact scope of the theorem

The theorem gives all axis-line laws and the iid interior, not a product
law for the complete collection of boundary lines.  For a graph joining,
the boundary is determined by the interior and hence all bracketings agree.
For a soft joining, the boundary contains a compatible random noise field.
The theorem supplies no conditional independence statement for that field.

The construction below deliberately satisfies a stronger assertion: every
family of fewer than `q` disjoint axis-line vectors is independent.  It
therefore remains an adversary even if additional legitimate lower-order
block-mixing consequences are appended to Theorem 3.1.

---

## 4. Binary stochastic medial kernels

### Proposition 4.1 (classification of the binary pure-synergy kernel)

Let `(X_1,...,X_s,Y)` be signs and suppose every proper subfamily is iid
fair.  Then for one unique `rho in [-1,1]`,

```text
P(X=x,Y=y)=2^(-q)(1+rho y product_i x_i),              (4.1)
```

and

```text
K_rho(y|x)=1/2(1+rho y product_i x_i).                (4.2)
```

Equivalently,

```text
Y=N product_i X_i,                                    (4.3)
```

where the inputs are iid fair and `N` is an independent sign with
`E N=rho`.

#### Proof

Fourier inversion on `{+-1}^q` leaves only the empty coefficient and the
full character, because every nonempty proper character has expectation
zero.  This gives (4.1).  Under the bijection
`n=y product_i x_i`, (4.1) factors as the uniform input law times
`P(N=n)=(1+rho n)/2`, proving (4.3).  QED.

### Proposition 4.2 (all binary noisy parities are Markov medial)

Use fresh independent kernel noise at every node.  On an `s by s` input
matrix `(x_ij)`, row-then-column composition gives

```text
Y_row=N_0 product_(i=1)^s
               (N_i product_(j=1)^s x_ij)
     =(product_(a=0)^s N_a) product_(i,j)x_ij.         (4.4)
```

Column-then-row composition has the same conditional law.  Thus

```text
K_rho o K_rho^(tensor s)
```

is transpose invariant and is again noisy parity, with coefficient

```text
rho^(s+1)=rho^q.                                      (4.5)
```

At depth `k`, the coefficient under independent tree composition is

```text
rho^(1+s+...+s^(k-1)).                                (4.6)
```

For `|rho|<1` this tends to zero.  This attenuation is not a contradiction:
the depth-`k` core-to-root channel is a new high-arity channel, not the
original one-line kernel.  The sum-grid theorem does not assert an
idempotence equation `K_rho=K_(rho^q)`.

More importantly, a weak grid limit need not use fresh independent noises
at its different line completions.  It may couple them so that the two
constructions of a shared boundary cell agree.  Independent Markov
composition and a compatible stochastic filling are different operations.

---

## 5. Affine stochastic medial kernels on finite groups

The binary calculation is part of a broad nonrigid family.  Let `G` be a
finite abelian group, let `phi_1,...,phi_s` be endomorphisms, let `c in G`,
and let `beta` be any probability on `G`.  Define

```text
K_beta(y|x_1,...,x_s)
 =beta(y-c-sum_i phi_i x_i).                          (5.1)
```

### Proposition 5.1 (affine-noise interchange)

If the `phi_i` commute, (5.1) is a stochastic medial kernel.  Its two-level
effective noise law is

```text
beta * (phi_1)_*beta * ... * (phi_s)_*beta,            (5.2)
```

and its leaf coefficient is `sum_(i,j)phi_i phi_j x_ij`, independent of
whether rows or columns are evaluated first.

Conversely, within the affine family, if the two composite kernels agree
for every deterministic leaf matrix, then for every character `chi` for
which

```text
A_chi=betahat(chi) product_i betahat(chi o phi_i)
```

is nonzero,

```text
chi o phi_i phi_j=chi o phi_j phi_i       for all i,j. (5.3)
```

In particular, if the active characters separate points, the endomorphisms
commute.

#### Proof

With independent noises `E_0,...,E_s`, row-first evaluation is

```text
c+sum_i phi_i c+E_0+sum_i phi_i E_i
  +sum_(i,j)phi_i phi_j x_ij.                         (5.4)
```

Column-first evaluation replaces `phi_i phi_j` by `phi_j phi_i`.  On an
abelian group the noise convolution and the constant are the same in both
orders.  Commutativity proves sufficiency.

Taking the conditional Fourier transform at `chi`, equality for all leaf
values and `A_chi!=0` forces equality of every leaf character.  Vary one
`x_ij` at a time to obtain (5.3).  QED.

This is a classification only inside the affine-noise family.  Arbitrary
finite stochastic medial kernels are much broader.  Even deterministic
medial quasigroups require cancellativity/Latin hypotheses for the
Toyoda--Bruck--Evans affine classification.

### 5.2 Erasure and nonquasigroup tests

Let `G_perp=G union {perp}`, with `perp` absorbing, and use abelian addition
on `G` when no input is `perp`.  This commutative semigroup operation is
medial.  A kernel which independently erases its output with probability
`epsilon` is also medial: a two-level output is nonerased exactly when all
`s+1` node noises succeed and no leaf is erased, and then both orders return
the same abelian sum.  Thus stochastic mediality alone does not supply a
quasigroup, a division map, or a hypergroup with an identity.

No unit is forced by the off-diagonal problem: substituting repeated inputs
or a constant into an almost-everywhere medial identity uses collision
configurations outside the separated-time hypothesis.  Hence hypergroup
classification cannot be invoked without new identities.

---

## 6. The tensor parity code

We now construct the all-dimensional soft adversary.

Let

```text
V=F_2^q,
epsilon(a)=sum_(i=1)^q a_i,
W=ker epsilon.                                        (6.1)
```

Identify `V^(tensor d)` with bit arrays on `[q]^d`.  Contraction by
`epsilon` in coordinate `j` takes the parity along every axis-`j` line.

### Lemma 6.1 (all-even-line code)

The arrays whose parity is even on every axis line are exactly

```text
K_d=W^(tensor d).                                     (6.2)
```

In particular,

```text
dim K_d=(q-1)^d=s^d.                                  (6.3)
```

Restriction to the interior `[s]^d` is a linear isomorphism

```text
K_d -> F_2^([s]^d).                                   (6.4)
```

#### Proof

Choose `e in V` with `epsilon(e)=1`, so `V=W direct_sum F_2 e`.  The tensor
decomposition is indexed by the set of factors in which `e` occurs.
Contraction in factor `j` kills the summands with `W` there and maps the
summands with `e` there into distinct direct summands.  Vanishing of every
contraction therefore leaves only `W^(tensor d)`.

Restriction `W->F_2^s` to any `s=q-1` coordinates is an isomorphism: the
last coordinate is the sum of the first `s`.  Tensoring this statement
gives (6.4).  QED.

Thus Haar measure on `K_d` can be sampled by iid fair bits on `[s]^d`, with
all boundary cells completed uniquely to make every line parity even.

### Lemma 6.2 (disjoint-line interpolation)

Let `L_1,...,L_k` be pairwise disjoint axis lines in `[q]^d`, possibly in
different directions, with `k<q`.  The restriction map

```text
K_d -> W^L_1 direct_sum ... direct_sum W^L_k          (6.5)
```

is onto.  Hence Haar measure on `K_d` restricts to the product of `k`
independent uniform even-parity line laws.

#### Proof

Fix a target line `L_a`, of direction `j_a`, and a prescribed
`w_a in W` on it.  For every other line `L_b`, choose a conflict coordinate
`ell(a,b)` as follows.

* If the lines are parallel, their fixed coordinate tuples differ in some
  `ell!=j_a`.
* If their directions differ, disjointness implies that their fixed
  coordinates differ in some
  `ell` outside the two varying directions; otherwise the two lines would
  intersect.

For each `ell!=j_a`, choose `g_(a,ell) in W` which is `1` at the fixed
`ell`-coordinate of `L_a` and is `0` at the fixed coordinates of every
`L_b` assigned to `ell`.  There are at most

```text
1+(k-1)<=q-1                                          (6.6)
```

prescribed coordinate values.  The projection of `W` to any at most
`q-1` coordinates is onto, so such `g_(a,ell)` exists.

The pure tensor

```text
F_a(x)=w_a(x_(j_a)) product_(ell!=j_a)
                         g_(a,ell)(x_ell)              (6.7)
```

lies in `W^(tensor d)`, restricts to `w_a` on `L_a`, and vanishes on every
other selected line.  Summing the `F_a` gives arbitrary prescribed data on
all selected lines.  Surjectivity sends uniform Haar measure to uniform
Haar measure, proving the last assertion.  QED.

The same interpolation, with target points instead of lines, shows:

### Corollary 6.3

The restriction of Haar `K_d` to any fewer than `q` individual cells is
iid fair.

#### Proof

For one selected point `v_a` and a prescribed bit there, assign every other
selected point `v_b` to a coordinate in which it differs from `v_a`.  In
each tensor factor choose an element of `W` which is `1` at the coordinate
of `v_a` and `0` at the assigned coordinates of the other points.  At most
`q-1` values are prescribed in a factor, so the same interpolation used in
Lemma 6.2 is possible.  The resulting pure tensor is `1` at `v_a` and zero
at all other selected points.  Summing these point selectors proves that
the restriction map is onto; Haar pushforward is therefore uniform.  QED.

---

## 7. A projectively consistent all-dimensional soft grid

Fix `rho in [-1,1]` and set

```text
theta=|rho|^(1/q).                                    (7.1)
```

Choose a deterministic sign array `sigma^(d)` on `[q]^d` whose product on
every axis line is `sgn(rho)`.

* For `rho>=0`, take `sigma=+1`.
* For `rho<0` and odd `q`, take `sigma=-1` everywhere.
* For `rho<0` and even `q`, choose

  ```text
  a_1,...,a_q in {+-1},       product_i a_i=-1,
  sigma_(i_1,...,i_d)=product_(j=1)^d a_(i_j).         (7.2)
  ```

  Since `q` is even, every fixed-coordinate contribution occurs to the
  `q`th power, and every line product is `product_i a_i=-1`.

Let `(Z_v)` be independent signs with

```text
E Z_v=theta sigma_v.                                  (7.3)
```

Independently sample `K^(d)` uniformly from the sign version of `K_d`, so
every axis-line product of `K` is `+1`.  Put

```text
X_v=Z_v K_v.                                          (7.4)
```

Equivalently write `Z_v=sigma_v B_v`, where the `B_v` are iid signs of
mean `theta`, and put `H=sigma K`.  Then `H` is uniform on the affine space
of arrays whose every line parity is `sgn(rho)`, and

```text
X_v=B_v H_v.                                          (7.4a)
```

This description shows that the law is independent of the chosen affine
representative `sigma`; in particular it is invariant under coordinate-axis
permutations and under independent permutations of the `q` labels on each
axis.

### Theorem 7.1 (all-dimensional stochastic medial completion)

For every finite `d`, the law of `(X_v)_(v in [q]^d)` has the following
properties.

1. Every axis-line vector has law `P_rho` from (0.1).
2. Every family of `k<q` pairwise disjoint axis-line vectors has law
   `P_rho^(tensor k)`.
3. Every set of fewer than `q` cells is iid fair.
4. The interior `[s]^d` is iid fair and is independent of the complete
   compatible field of axis-line syndromes.
5. The product identities between every two decompositions of a subgrid
   into axis lines hold pointwise.
6. The laws are projectively consistent under a fixed-coordinate slice as
   `d` varies.

#### Proof

For an axis line `L`,

```text
product_(v in L)X_v=product_(v in L)Z_v,              (7.5)
```

because the `K` parity is `+1`.  Therefore

```text
E product_(v in L)X_v
 =theta^q product_(v in L)sigma_v=rho.                (7.6)
```

For disjoint lines, the syndromes in (7.5) use disjoint families of the
independent `Z_v`; hence they are independent signs of mean `rho`.

Conditional on the entire `Z` field, Lemma 6.2 says that the selected
`K`-line vectors are independent and uniform with even parity.  Multiplying
by the fixed `Z` vectors makes them independent uniform vectors in the
parity cosets specified by (7.5).  After integrating the independent
syndromes, their law is `P_rho^(tensor k)`.  This proves 1 and 2.

Corollary 6.3 gives 3.  By Lemma 6.1, `K` restricted to `[s]^d` is iid fair;
conditional on `Z`, multiplication by `Z` preserves that uniform law.
Thus the `X` interior is uniform even conditionally on `Z`, proving its
independence from every syndrome and proving 4.  Item 5 is an identity for
one actual cell array.

For consistency, embed `[q]^d` as a slice of `[q]^(d+1)`.  Evaluation at a
fixed coordinate is a nonzero map `W->F_2`, so

```text
W^(tensor(d+1)) -> W^(tensor d)                       (7.7)
```

is onto and sends Haar measure to Haar measure.  Choose the slice coordinate
so that `a_i=+1` in (7.2); the deterministic signs and the independent
`Z` laws also restrict consistently.  For odd `q`, the constant sign choice
is automatically consistent.  This proves 6.  QED.

### 7.2 The latent-syndrome sampler

The theorem has an equivalent boundary-completion description.

1. Generate the compatible line syndromes by taking the line products of
   the independent biased cell field `Z`.
2. Independently sample the fair core `[s]^d`.
3. Complete the boundary uniquely using those syndromes.

Thus the stochastic freedom is a compatible *field* of line noises, not
one independent noise per use of a Markov operation.  The field passes all
Koszul/interchange equations because it is itself the boundary of `Z`.

For `d=2`, the row- and column-noise vectors each consist of iid signs of
mean `rho`; their total products agree because both equal the total product
of `Z`.  This may also be viewed as a coupling of two iid noise vectors over
their common total-product factor.  It is the stochastic analogue of a
medial square and includes the conclusions of the soft square in R-099.

### 7.3 Process lift

Take independent copies of the complete construction at every `t in Z`.
Every cell is then a fair Bernoulli process, the diagonal time shift is
Bernoulli, every proper family of disjoint line *processes* has the product
canonical noisy-parity joining, and all interchange identities hold at
every time.  Hence temporal stationarity, process-valued proper marginals,
and even diagonal Bernoullicity do not remove the compatible noise field.

This process lift is still not an off-diagonal joining of powers of one
cell process.

### 7.4 Small exact checks

For `q=3,d=2`, an even-line matrix is determined by its upper-left
`2 by 2` block:

```text
a  b  a+b
c  d  c+d
a+c  b+d  a+b+c+d                                  (7.8)
```

in `F_2`.  Thus any two rows or any two columns are independent uniform
even-parity vectors, while the third is their sum.  Multiplication by the
biased field gives two independent `P_rho` rows or columns, exactly the
largest proper family at order three.

For `q=4` and negative `rho`, take an affine sign representative with one
negative label in (7.2).  Every four-cell line has negative representative
parity, while the Haar difference code and all restriction ranks are
unchanged.  This checks explicitly that the signed construction is not
using an odd-order shortcut.

### 7.5 An exact non-`Z` action counterexample

The projective family has a natural group interpretation.  Put

```text
Gamma=direct_sum_(n>=1) Z/qZ,
Gamma_d=(Z/qZ)^d.                                    (7.9)
```

Identify `[q]^d` with `Gamma_d`.  Axis lines are cosets of the coordinate
cyclic subgroups.  The laws of Theorem 7.1 are translation invariant on
every `Gamma_d` and consistent under `Gamma_d subset Gamma_(d+1)`.
Kolmogorov extension therefore gives a standard stationary sign field
`(X_g)_(g in Gamma)` and a probability-preserving shift action of `Gamma`.

### Proposition 7.2

For `rho!=0`, this `Gamma`-action is mixing of every order `k<q` but is not
mixing of order `q`.

#### Proof

Fix `k<q`, finite cylinder supports, and translating elements
`g_1(m),...,g_k(m)` whose pairwise differences leave every finite subset of
`Gamma`.  Put all unshifted supports in `Gamma_N`.  For large `m`, the
projections of the `g_i(m)` to the complementary finite-coordinate group
are distinct; otherwise one pairwise difference would lie in the fixed
finite group `Gamma_N`.

After enlarging to a finite `Gamma_M` containing those projections, reorder
the tensor factors as

```text
K_M=K_N tensor W^(tensor(M-N)).                       (7.10)
```

By the point interpolation of Corollary 6.3, evaluation of the second
factor at the `k<q` distinct complementary points maps onto `F_2^k`.
Consequently restriction of Haar `K_M` to the corresponding `k` complete
`Gamma_N` slices is the product of `k` Haar slice laws.  The affine coset
version has the same product property, and the biased field `B` has
independent slices.  Thus the `k` translated cylinder blocks are exactly
independent for all sufficiently large `m`.  Cylinder approximation proves
mixing of order `k`.

For failure at order `q`, let `e_n` be the generator of the `n`th cyclic
coordinate and use

```text
0,e_n,2e_n,...,(q-1)e_n.                              (7.11)
```

All pairwise differences escape as `n->infinity`, while these points form
one axis line and

```text
E product_(a=0)^(q-1) X_(a e_n)=rho                  (7.12)
```

for every `n`.  Each coordinate is fair, so the product prediction is zero.
QED.

This is a complete counterexample for the countable group `Gamma`, not for
`Z`.  It shows that the tensor adversary can carry stationarity, one common
source, one fixed coordinate observable, and genuine lower-order mixing.
What it does not carry is the cyclic geometry in which every marked
direction is a power of one infinite-order generator.

---

## 8. Replication, de Finetti, and Aldous--Hoover tests

### 8.1 Independent replication adds no identity

Take iid copies of the entire `d`-grid.  The sequence of grids is
exchangeable, and its de Finetti directing measure is the fixed law from
Theorem 7.1.  Tensor powers improve statistical estimation of the line
kernel but do not change `rho` and do not impose a new equation inside one
grid.

### 8.2 Shared directing noise is not fresh node noise

Alternatively, hold a compatible syndrome field fixed and sample iid Haar
cores conditionally on it.  De Finetti then recovers the syndrome field as
the directing variable.  It does not prove that the variable is constant.
Lower-order mixing controls fewer than `q` orbit clusters, not two complete
high-arity grids with all their boundary variables, so independence of the
replicas required to kill the directing field is not available.

For a scalar selector `H`, the distinction is already numerical.  Reusing
`H` at `s+1` nodes gives a coefficient

```text
E H^(s+1),                                             (8.1)
```

whereas fresh iid selectors give

```text
(E H)^(s+1).                                          (8.2)
```

These need not agree.  Passing from (8.1) to (8.2) is exactly the missing
conditional-independence assertion.

### 8.3 A simpler global-selector audit

There is also a simpler, weaker all-dimensional model.  With probability
`|rho|`, take the uniform affine code in which every axis-line parity is
`sgn(rho)`; otherwise take the completely uniform cube.  Every individual
line has law `P_rho`, its proper subcoordinates are fair, the interior is
iid, and the family is projectively consistent.  A tail of disjoint line
parities reveals the global branch.

This model fails the stronger proper-line-family consequence:

```text
E(chi_L chi_L')=|rho|             (L,L' disjoint),    (8.3)
```

rather than `rho^2`.  It is therefore only an audit of linewise identities.
Theorem 7.1 is the required stronger replacement: it gives exact product
laws for every fewer-than-`q` disjoint line family and retains a
subset-indexed compatible noise field rather than one global bit.

### 8.4 Pair-latent arrays

The separately exchangeable field

```text
Y_ij=A_i B_j                                           (8.4)
```

with fair independent row and column latents has pairwise independent
cells but deterministic rectangle parity.  Adding iid cell noise gives
nonzero four-cycle coefficients.  Such Aldous--Hoover models show why
cellwise exchangeability and pair independence do not imply iid arrays.
They generally fail the full proper-line-vector laws.

Theorem 7.1 passes those stronger laws.  Its Haar tensor code supplies the
higher subset latents allowed by an array representation.  Thus invoking
de Finetti for one index, while ignoring the remaining array indices, loses
exactly the compatible noise object.

---

## 9. Stress tests

### 9.1 Noisy XOR

On the process group `{+-1}^Z`, take independent Haar Bernoulli pad
processes `A_1,...,A_s` and an arbitrary independent stationary noise
process `N`, and put

```text
A_(s+1)=N product_(i=1)^s A_i.                        (9.1)
```

Every proper process marginal is Haar product.  If `N` is iid biased, the
whole joining is Bernoulli and nonproduct.  If `N` is constant or compact,
the full-tuple secret is compact while remaining invisible to every proper
role family.  Since the process group is abelian, independent convolution
composition is medial for every noise law.  This model passes stochastic
kernel identities but has no separated one-orbit origin in the Bernoulli
shift, which is mixing of all orders.

### 9.2 Nonabelian ordered product

For a finite nonabelian group, the deterministic operation

```text
F(x_1,...,x_s)=x_1...x_s                              (9.2)
```

is Latin but not medial.  For `s=2`, row-first and column-first give

```text
(ab)(cd)=abcd,             (ac)(bd)=acbd,             (9.3)
```

which differ when `b` and `c` do not commute.  Setting unused inputs to the
identity gives the same test for larger `s`.

Nevertheless, on iid Haar inputs both outputs have Haar law.  Therefore
equality in distribution under one fixed input law is weaker than equality
of Markov kernels on all deterministic inputs.  The honest sum-grid graph
identity of R-099 excludes this operation only in the deterministic graph
sector; a soft distributional argument cannot silently import that
pointwise conclusion.

### 9.3 Ledrappier and noisy plaquettes

The Haar `Z^2` field satisfying

```text
x_(i,j)+x_(i+1,j)+x_(i,j+1)=0                        (9.4)
```

has pairwise independent cells and exact higher dependence, but adjacent
rows are deterministically related.  It therefore fails strong parallel
line-family independence and is only an adversary to cellwise arguments.

Theorem 7.1 is a closer finite-grid analogue: its Haar factor is a tensor
parity/plaquette code, the independent `Z` field makes every line syndrome
soft, and Lemma 6.2 proves the full proper-line-family laws.  It is therefore
the relevant grid countermodel after the Ledrappier test has become too
weak.

### 9.4 Erasure

The absorbing-erasure example of Section 5 is stochastic medial but not
Latin and may have a deterministic compact absorbing state.  It rules out
any inference from mediality directly to quasigroup division or to a
group-valued noise variable without verifying full-support cancellativity.

---

## 10. The one-orbit provenance audit

Theorem 7.1 satisfies more finite and projective grid identities than have
been derived from the iterated sum construction.  Proposition 7.2 even
makes all cells translates of one fixed observable under one action which
mixes through order `q-1`.  Its missing property is therefore not another
row/column marginal or an abstract one-orbit action.  It is the *cyclic*
marked origin

```text
X_(i_1,...,i_d)
 =U^(sum_a alpha_(a,i_a)) D                            (10.1)
```

inside one probability-algebra ultrapower, where every `alpha_(a,i)` is an
internal integer exponent of one fixed mixing automorphism and `D` belongs
to the one distinguished diagonal algebra.  Finite-stage grids are
singular graphs over one common source.  The tensor-code construction uses
the independent torsion directions of `direct_sum Z/qZ`; it has no such
verified internal cyclic graph approximation with the distinguished
observable represented by one constant copy.

The mixed-radix tower realization from R-103 sharpens this distinction.
Finite-rank pieces of the `Gamma` action (and, after diagonalization, its
separable generated factor) can be represented by internal powers of one
fixed Bernoulli generator on a *moving* copy of the probability algebra in
an ultrapower.  The tensor defect then uses moving representatives.  The
original conjecture instead names the constant diagonal copy and fixed
standard observables.  Thus even abstract internal-power realizability does
not repair the missing constant-representative tag.

### 10.1 Why the obvious stationary completion fails

Try to impose the exact `K`-parity rule on every translate of one fixed
length-`q` window along an infinite coordinate axis:

```text
product_(a=0)^(q-1) K_(n+a)=1       for every n.      (10.2)
```

Dividing the equations at `n` and `n+1` gives

```text
K_n=K_(n+q).                                          (10.3)
```

Thus the Haar gauge becomes `q`-periodic.  If it is multiplied by iid signs
of nonzero mean `theta`, then

```text
E X_n X_(n+kq)=theta^2                                (10.4)
```

for every nonzero `k`, contradicting twofold mixing.  This is the same
finite-LFSR phase exposed by exact translated parity constraints.

The finite cubes avoid (10.3) because they prescribe one marked line in
each abstract direction, not all overlapping translates of that line.
The original off-diagonal problem does carry all ordinary time translates
and all additive overlaps of its marked hyperexponents.  Exploiting those
overlaps in the *soft* regime without inserting a uniform mixing rate is
the remaining origin-sensitive problem.

### 10.2 Strength of the missing assertion

It would suffice to prove that every compatible soft grid arising from
(10.1) either

1. has fresh-node conditional noise, together with a self-similarity
   identity that feeds the attenuated channel back to the original line;
2. has a translated overlap which exposes a nonzero coefficient on fewer
   than `q` orbit clusters; or
3. makes its compatible syndrome field descend to a nontrivial factor of
   the original mixing system on which a fixed remote two-point
   coefficient survives.

None of these assertions follows from the finite grids, projective
extendibility, Markov mediality, or exchangeability.  Theorem 7.1 is an
exact countermodel to those implications.  Establishing one of the three
assertions from the internal graph origin would be an order-reduction
theorem, not a compactness formality.

---

## 11. Arbitrary order, signs, and convergence audit

* The construction works for every `q>=3`; no step is special to triples.
  The operation arity is `s=q-1`, while the parity-check/grid-line length is
  `q`.
* Every `rho in [-1,1]` is covered.  Formula (7.2) handles the only apparent
  sign obstruction, namely negative `rho` with even `q`.
* Original negative times are retained.  Only common row translations and
  integer sums are used.
* Theorem 3.1 uses ordered ordinary limits.  It asserts neither a Cesaro
  limit nor convergence on a common diagonal of scale indices.
* All finite-grid statements concern full vector marginals, so arbitrary
  predicates on a line are controlled, not only parity moments.
* Projective extraction is across a countable list of fixed finite
  dimensions.  It does not supply uniform mixing over moving block
  observables.
* The process adversaries are standard Bernoulli systems in the diagonal
  time coordinate.  Their failure is exactly the missing identification of
  grid coordinates with powers of one fixed transformation, not a
  measurability or completion defect.

---

## 12. Registry diagnosis

The strongest surviving new lemma is Theorem 3.1: one-orbit sum grids give
all finite-dimensional axis-line laws and iid interiors by honest ordered
limits.  In the deterministic Latin sector this yields the medial
classification already used in R-099.

The soft stochastic upgrade is false even after strengthening the input to
all finite dimensions, projective consistency, every proper disjoint-line
product law, iid interiors, pointwise interchange, separate exchangeability,
and diagonal-time Bernoullicity.  The exact countermodel is `X=ZK` from
Theorem 7.1.

Reopen this family only with a new identity proved from the internal
one-generator graph tag or from overlapping marked translates.  Do not
reopen it by assuming fresh independent kernel noise, an idempotent Markov
composition, a hypergroup unit, or the triviality of a de Finetti directing
field.
