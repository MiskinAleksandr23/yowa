# R-240: multi-anchor DLR consistency and the cyclic-Hamming gap

## 0. Outcome

Let `r>=3`, let `lambda` be a nonproduct joining on `X^[r]`, and assume
that every proper role marginal is the corresponding product of `mu`.
For every anchor role `a`, disintegrate

```text
lambda(dx_a,dx_(-a))=mu(dx_a) kappa_(x_a)^[a](dx_(-a)). (0.1)
```

R-235 proves that the complete axis arms through any cell of every ordered
sum grid are conditionally independent over that cell, with the kernels in
(0.1).  This note tests whether using all anchor roles simultaneously,
gluing stars at adjacent cells, and passing to every depth forces the joining
to be product or to contain a deterministic compact/Latin factor.

It does not, at the level of the identities presently available.

1. All rerooted kernels are the ordinary Bayesian parastrophes of the same
   joining.  There is an exact compatible kernel for every nonempty proper
   anchor set.  The reverse-channel and anchor-change identities are just
   the chain rule for these kernels.  They supply no cocycle multiplication
   or norm-one sector.
2. Two adjacent stars glue canonically only on their one shared complete
   line.  Bayes' rule makes the two descriptions of that line agree.  The
   coupling of their other arms is a full two-dimensional face datum and is
   not determined by either star law.  Multiplying the two star kernels is
   an extra Bethe/DLR assumption, not a consequence of R-235.
3. The most favorable zero-entropy/Pinsker argument has a precise missing
   hypothesis.  For two roles `a!=b`, the only literal remote output common
   to both rerootings is the proper coalition

   ```text
   X_([r]\{a,b}).                                      (0.2)
   ```

   It is independent of each anchor.  The informative output for anchor
   `a` contains `X_b`, while the informative output for anchor `b` contains
   `X_a`.  Thus simultaneous stars do not produce one nondegenerate
   memoryless output whose Pinsker algebra could be identified with both
   independent anchor factors.
4. There is an explicit infinite projectively consistent soft adversary to
   every purely DLR/multi-anchor inference.  Put an arbitrary joining
   `lambda` on the hyperedges of an infinite incidence hypertree.  Rerooted
   Bayes kernels generate a global tree law in which all incident hyperedge
   arms are conditionally independent at every vertex.  For the process
   noisy-parity joining with `0<|rho|<1`, the diagonal system is Bernoulli,
   every kernel is full support, no one-edge coalition determines its
   anchor, and the response factor is mixing rather than compact.  Infinite
   bouquets nevertheless recover the anchor, exactly as in R-235.
5. The tree is not a commuting Hamming grid.  The canonical product-factor
   noisy-parity Gibbs law already fails the R-235 star moment on one
   `r by r` row/column plane.  If its edge activity is `t`, then

   ```text
   rho=(t+t^(2r-1))/(1+t^(2r)),
   E(E_row E_column)=(t^2+t^(2r-2))/(1+t^(2r)),       (0.3)
   E(E_row E_column)-rho^2
    =t^(2r-2)(1-t^2)^2/(1+t^(2r))^2.                 (0.4)
   ```

   The defect is strictly positive at every soft nonzero parameter.  The
   R-228 square repairs this loop nonlocally, so (0.4) is not a rigidity
   theorem; it identifies exactly what a tree construction fails to solve.
6. R-239 now gives a stronger infinite repair: an iid selector marks each
   Hamming direction hard or free, and conditional Haar measure imposes
   parity on all lines in each hard direction.  This produces one fixed-soft,
   full-support, projectively consistent field with the R-235 star at every
   cell and every static Hamming identity.  It fails the required proper-slab
   law exactly: two parallel old-direction syndromes in different slabs have
   moment `|rho|`, while product slabs require `rho^2`.
7. Finite Hamming-cube mass transport does not amplify the shared line.
   An equal-weight depth-`d` decoder gives that line weight `1/d`, hence a
   shared pair weight `1/d^2`; summing over the `O(d)` adjacent centers still
   gives only `O(1/d)`.  Translating one bouquet aligns `d-1` arms but moves
   its center by the same escaping translation, giving equivariance rather
   than invariance.
8. All-depth zero-face projectivity recovers the response kernel of each
   persistent cell from its new-axis tail.  It does not put the inverse
   limits rooted at different anchor roles on one space with commuting
   remote-face maps.  R-235's exact cross-operator defect shows those maps
   disagree maximally already on the base centered space.
9. The binary line-syndrome circuit attack has an exact nested-order
   ceiling.  The hereditary families whose joint independence follows by
   recursively using only stars and proper distinguished slabs never
   contain all but one line of a minimal parity circuit.  The six-line
   row/column cycle already needs all three slabs after a deletion.  Thus a
   circuit proof requires a genuinely new joint-independence identity, not
   another application of the two existing product rules.

Accordingly this route yields neither a full rigidity theorem nor a soft
one-`Z` adversary.  The infinite hypertree settles the abstract DLR question
negatively.  R-239 settles fixed-parameter all-depth static Hamming bouquets
negatively, but exposes its failure of proper slabs.  R-104/R-140 pass the
proper-slab-style tensor package and static projectivity but fail the
conditional-iid star.  No construction in this audit combines the star law,
all proper slabs and channel reductions, the same-sequence graph recursion
at every depth, and one fixed mixing `Z`-automorphism.  Producing such a
construction would be a counterexample to the original multiple-mixing
problem, while proving it impossible requires a new cyclic-origin identity
not contained in the multi-anchor DLR ledger.

---

## 1. The complete family of anchor kernels

Write `I=[r]={0,...,r-1}`.  For every nonempty proper `A subset I`, choose
a regular conditional probability

```text
lambda(dx_I)=mu^A(dx_A) kappa_(x_A)^[A](dx_(I\A)).    (1.1)
```

Only finitely many kernels are involved, so their conull domains may be
intersected and all chain rules below may be imposed simultaneously.

### Proposition 1.1 (Bayesian anchor tower)

If

```text
empty != A subset B proper I,                         (1.2)
```

then, after the common conull modification,

```text
kappa_(x_A)^[A](dx_(B\A),dx_(I\B))
 =mu^(B\A)(dx_(B\A))
    kappa_(x_B)^[B](dx_(I\B)).                       (1.3)
```

Moreover, for every proper `J subset I\A`,

```text
(pi_J)_*kappa_(x_A)^[A]=mu^J                         (1.4)
```

for `mu^A`-almost every `x_A`.

#### Proof

The `B`-marginal of `lambda` is `mu^B`, so conditional on `x_A` the
coordinates in `B\A` have law `mu^(B\A)`.  Conditional on the resulting
`x_B`, the remaining coordinates have the kernel in (1.1).  The ordinary
chain rule for regular conditional probabilities gives (1.3).  Taking
`B=A union J`, or disintegrating the proper marginal on `A union J`, gives
(1.4).  QED.

For two roles `a!=b`, (1.3) reads

```text
kappa_x^[a](dz_b,dz_R)
 =mu(dz_b) kappa_(x,z_b)^[{a,b}](dz_R),
R=I\{a,b}.                                            (1.5)
```

The corresponding formula rooted at `b` uses the same two-anchor kernel.
Equivalently, after restoring the coordinate order,

```text
mu(dx_a)kappa_(x_a)^[a](dx_(-a))
 =mu(dx_b)kappa_(x_b)^[b](dx_(-b))
 =lambda(dx_I).                                       (1.6)
```

Equations (1.3)--(1.6) are the exact simultaneous-anchor consistency
relations.  They are strong enough to construct every tree-shaped diagram,
but they contain no equality between two different ways of closing a
Hamming square.

### 1.1 Absolutely continuous form

If

```text
lambda(dx_I)=L(x_I)mu^r(dx_I),                        (1.7)
```

then every proper marginal of `L` is one and

```text
kappa_(x_A)^[A](dy)=L(x_A,y)mu^(I\A)(dy).             (1.8)
```

For anchor roles `a_1,...,a_N`, the finite bouquet law from R-235 is

```text
mu(dx) product_(q=1)^N
 [L_(a_q)(x,y^q)mu^(r-1)(dy^q)].                     (1.9)
```

Here `L_a(x,y)=L(z_I)`, with `z_a=x` and the coordinates of `y` inserted
in increasing order on `I\{a}`.  Thus no symmetry of `lambda` is being
assumed in (1.9).

Its reverse posterior kernel for the center is

```text
Pi(dx | y^1,...,y^N)
 ={product_q L_(a_q)(x,y^q) mu(dx)
   over
   int product_q L_(a_q)(z,y^q)dmu(z)},              (1.10)
```

where the denominator is positive.  Formula (1.10) is a genuine finite
Bayes kernel.  In the singular case the reverse kernel still exists by
disintegration of the star law, but there need not be a common likelihood
or a pointwise product formula.

### 1.2 Conditional-expectation channels

For one anchor put

```text
C_a F(x)=int F(y)dkappa_x^[a](y),
C_a^*h(y)=E_lambda[h(X_a)|X_(-a)=y],
P_a=C_aC_a^*.                                         (1.11)
```

Then `P_a` is a positive self-adjoint Markov contraction on `L2(mu)`.
Inside `L2(lambda)`, the same round trip is the product of the orthogonal
conditional-expectation projections onto

```text
sigma(X_a) and sigma(X_(-a)).                         (1.12)
```

The alternating-projection theorem gives

```text
P_a^n -> E(.|sigma(X_a) intersection sigma(X_(-a)))
                                                       strongly. (1.13)
```

Thus a nondecaying infinite round trip detects deterministic common data;
a finite nonzero reverse cycle does not.  Compositions based at several
roles are merely longer products of conditional-expectation projections.
There is no chain-rule identity turning such a product into an isometry.

---

## 2. Exact noisy parity in every anchor orientation

Let the one-cell alphabet be `{+-1}` with fair law and put

```text
lambda_rho(x_0,...,x_(r-1))
 =2^(-r)(1+rho product_i x_i),       -1<=rho<=1.       (2.1)
```

For every proper anchor set `A`, (1.1) is explicit:

```text
kappa_(x_A)^[A](y)
 =2^(-|I\A|)
   [1+rho (product_(i in A)x_i)(product_(j notin A)y_j)]. (2.2)
```

In particular,

```text
kappa_x^[a](y)=2^(-(r-1))[1+rho x product_(i!=a)y_i]. (2.3)
```

Let

```text
E=product_i X_i,
S_a=product_(i!=a)X_i.                                (2.4)
```

The change of variables in (2.1) shows that `E` is a sign of mean `rho`
which is independent of every proper role family, and

```text
S_a=X_a E.                                            (2.5)
```

Thus the full remote coalition contains a BSC observation of its anchor.
It also contains `r-2` independent pads.  On the centered sign `e(x)=x`
and the remote top character `chi_(-a)(y)=product_(i!=a)y_i`,

```text
C_a chi_(-a)=rho e,
C_a^*e=rho chi_(-a),
P_a e=rho^2e.                                         (2.6)
```

For `0<|rho|<1`, every finite reverse cycle is nonzero but repeated cycles
decay.  Every conditional atom in (2.2) is positive, so no role is a
measurable function of one complementary coalition.  At `|rho|=1`, the
last role is the signed product of the others and one obtains the Latin/XOR
endpoint.  The endpoint conclusion comes from norm saturation, not from
the existence of all parastrophes.

The same calculation also separates deterministic from compact.  Take the
iid process lift on `{+-1}^Z`: at every ordinary time use (2.1), independently
over time, and let the diagonal transformation be the bilateral shift.  At
the hard endpoint the role operation is pointwise Latin, but the resulting
factor may be the Bernoulli shift, not a compact system.  Compactness at a
hard endpoint requires additional cyclic/algebraic structure; it is not a
DLR consequence.

---

## 3. What two adjacent stars actually share

In a depth-`d` sum grid write a cell as `c=(c_1,...,c_d)`.  R-235 gives

```text
Law(X_c,(Y^(q,c))_(q<=d))
 =mu(dx) product_(q=1)^d kappa_x^[c_q](dy^q).         (3.1)
```

Let `c'` differ from `c` only in coordinate `q`, with roles

```text
a=c_q,       b=c'_q.                                  (3.2)
```

The two centers lie on one common axis line.  The `q`-arm descriptions in
the two stars are the two rerootings of that same line, and (1.6) proves
their exact agreement.  This is the whole local anchor-change theorem.

For every `t!=q`, the `t`-arm through `c` and the `t`-arm through `c'` are
parallel disjoint lines in the corresponding two-dimensional plane.  Their
joint coupling is not present in either factor on the right side of (3.1).
It belongs to the full plane marginal of `eta_d`.  In particular, the
following tempting law is not inherited:

```text
Law(other arms at c, other arms at c' | shared line)
 =product of the two one-star conditional laws.       (3.3)
```

Equation (3.3) is true in an incidence hypertree.  A Hamming plane reconnects
the branches through its corner cells, so it is an additional global Markov
assumption there.

### 3.1 The common-output/Pinsker test

There is a sharp theorem available if one really has a common memoryless
output.  Suppose `A` and `B` are independent nontrivial zero-entropy
finite-alphabet processes and one process `O`, in the same coupling, is a
nondegenerate full-column-rank memoryless output of each.  Suppose the usual
independent channel noises are present.  Universal recovery gives

```text
F_A subset F_O,          F_B subset F_O.              (3.4)
```

The exact memoryless-channel Pinsker identity gives

```text
Pi_O=F_O intersection Pi_A=F_A,
Pi_O=F_O intersection Pi_B=F_B.                       (3.5)
```

Hence `F_A=F_B`.  Independence makes their completed intersection trivial,
contradicting nontriviality.  This would be a valid rigidity argument.

Multi-anchor stars fail its input before any entropy estimate is needed.
For `a!=b`, put

```text
Z=X_(I\{a,b}).                                        (3.6)
```

The marginals on `{a} union (I\{a,b})` and on
`{b} union (I\{a,b})` are proper.  Therefore

```text
Law(Z|X_a)=mu^(r-2)=Law(Z|X_b).                       (3.7)
```

So `Z` is the only literal remote coalition common to both rerootings, and
its two channels are constant.  The informative outputs are

```text
X_(-a)=(X_b,Z),             X_(-b)=(X_a,Z).           (3.8)
```

They are not the same output: each contains the other proposed source.
Taking the whole shared line as `O` merely includes both sources visibly;
its Pinsker algebra may contain their join and (3.5) is inapplicable.

There are three further failures in the grid setting.

1. Conditional iid in (3.1) is across the **axis/replica index**, conditional
   on one whole `T`-state.  It does not say that `kappa_x^[a]` is a
   coordinatewise memoryless channel in ordinary time.
2. The unshifted bouquets at adjacent centers share only their one complete
   line.  After the two centers are deleted, the common part on that line is
   exactly the uninformative proper coalition in (3.6).
3. Translating one bouquet by the center gap aligns `d-1` arms, but also
   translates its source center.  The resulting identity is
   `D(T^h x)=R^hD(x)`, not one output channel fed by two independent fixed
   sources.

Even the sitewise noisy-parity process, where each syndrome in (2.5) really
is a temporal BSC output, has two different syndromes `S_a` and `S_b`.
Their common noise `E` is recovered only after multiplying by the respective
anchor.  No common remote output with positive channel rank appears.

### 3.2 One common iid arm array would be rigid

There is an even more direct version of the proposed argument.  After any
claimed identification of the two arm spaces with one standard space `W`,
suppose that one **same** bilateral array `(Y_n)_(n in Z)` satisfied

```text
Law((Y_n)_n | X_a)=K_(X_a)^[a] tensor_Z,
Law((Y_n)_n | X_b)=K_(X_b)^[b] tensor_Z.              (3.9)
```

Assume, as holds for two distinct roles of `lambda`, that
`Law(X_a,X_b)=mu^2`.

### Lemma 3.1 (uniqueness of a common arm base)

Under (3.9),

```text
K_(X_a)^[a]=K_(X_b)^[b]                              almost surely. (3.10)
```

The common random measure in (3.10) is constant.  Consequently (3.9) is
impossible if both response maps are nonconstant.

#### Proof

The empirical measures of the exchangeable array converge almost surely to
its unique de Finetti directing measure.  The first representation in (3.9)
identifies it with `K_(X_a)^[a]`; the second identifies it with
`K_(X_b)^[b]`, proving (3.10).  The common value is measurable with respect
to each of the independent sigma-algebras `sigma(X_a)` and `sigma(X_b)`.
Their completed intersection is trivial, so it is constant.  QED.

For the native kernels, nonproductness of `lambda` makes every map
`x->kappa_x^[a]` nonconstant.  Thus if overlapping sum-grid stars really
identified their entire infinite arm arrays, Lemma 3.1 would already give a
contradiction; no compactness theorem would be needed.

The dynamical formulation says the same thing.  On the two-sided star
extension define

```text
widehat T_a(x,(y_n)_n)
 =(Tx,((T^(times r-1))y_(n+1))_n).                    (3.11)
```

Equivariance of `kappa^[a]` makes (3.11) measure preserving, and it is a
relative Bernoulli extension of the anchor system.  After zero-entropy
localization, its relative-Bernoulli/Pinsker base is the anchor algebra; the
arm array alone has exchangeable tail `sigma(kappa_(X_a)^[a])`.  A single
array having both anchor representations would therefore identify the two
response bases, and in the injective or exact memoryless-recovery case the
two full anchor factors.

The hypothesis (3.9) is exactly what the grid does **not** provide.

* Unshifted adjacent stars share one line, not a positive fraction of an
  infinite arm array.
* Translating finite bouquets aligns `d-1` arms while translating `X_a` to
  the other center; it gives two descriptions over the same moved base, not
  two independent bases.
* Passing to infinite arrays rooted at roles `a` and `b` uses different
  projective anchor chains.  Identifying them would require the two remote
  face extensions whose norm discrepancy is (7.4).

Thus de Finetti/Pinsker uniqueness supplies a clean conditional rigidity
lemma and face coherence supplies the exact reason its premise is absent.

---

## 4. An infinite soft multi-anchor DLR adversary

The Bayesian identities admit a universal tree realization.

Let `H` be a countable `r`-uniform incidence hypertree: its bipartite graph
of variable vertices and hyperedge vertices is a tree, every hyperedge has
degree `r`, and every variable vertex has countably many incident
hyperedges.  Give the incidences of each hyperedge the roles in `I`.

### Proposition 4.1 (hypertree extension of every joining)

There is a probability law on `(X_v)_(v in V(H))` such that

1. every hyperedge, in its role order, has law `lambda`;
2. conditional on `X_v=x`, the remote tuples in all hyperedges incident to
   `v` are independent, and the tuple in an edge where `v` has role `a`
   has law `kappa_x^[a]`;
3. the law is projectively consistent under every finite rooted-subtree
   exhaustion.

#### Proof

Choose a variable root and orient the incidence tree away from it.  Give the
root law `mu`.  When an oriented hyperedge is first reached through its
parent variable `v`, suppose `v` has role `a`.  Conditional on `X_v=x`, draw
the other `r-1` variables by `kappa_x^[a]`.  Perform these draws independently
at distinct forward hyperedges and continue recursively.

Every newly exposed edge has law `lambda` by (0.1).  Finite rooted subtrees
give a consistent family, hence Kolmogorov extension supplies the infinite
law.  At the root, item 2 is the construction.  At a nonroot vertex, Bayes'
identity (1.6) reroots the parent edge at that vertex; tree separation makes
the parent branch independent of all forward branches conditional on the
vertex state.  This proves item 2 everywhere.  QED.

When (1.7) holds, a finite rooted factor subtree has the familiar density

```text
product_(e in E_F)L((x_v)_(v in e))                   (4.1)
```

relative to the product vertex law.  Leaf integration normalizes (4.1)
because every one-anchor kernel is a probability.  For `k` incident edges,
the genuine single-site DLR posterior is

```text
Pi_v(dx | (y_e)_(e contains v))
 ={product_e L_(a_e)(x,y_e)mu(dx)
   over int product_e L_(a_e)(z,y_e)dmu(z)}.          (4.2)
```

For noisy parity, with `s_e` the product of the remote signs in edge `e`,

```text
Pi_v(X_v=x | s_1,...,s_k)
 ={product_(j<=k)(1+rho x s_j)
   over sum_(epsilon=+-1)product_(j<=k)(1+rho epsilon s_j)}. (4.3)
```

For infinitely many incident edges and `rho!=0`, (4.3) concentrates at the
true center.  This is empirical hardening, not a one-edge deterministic
division.

### 4.1 Process-valued full-support stress

Use the iid temporal lift of (2.1): every variable state is a fair Bernoulli
process, and at each ordinary time every hyperedge has the noisy-parity law.
The diagonal time shift on the entire tree field is Bernoulli and hence
mixing.  Every proper family of role processes on one edge is product.

For `0<|rho|<1`:

* the conditional law of any one role process given the other `r-1` role
  processes is a product of nondegenerate bit channels, so there is no
  one-edge deterministic or Latin decoder;
* the one-site full-support bipartite channel has trivial deterministic
  common part, and its iid process extension has no hidden compact common
  factor;
* the response map is injective, because for every ordinary time `n`,

  ```text
  int product_(i!=a)y_i(n) dkappa_x^[a](y)=rho x_n.   (4.4)
  ```

  Thus the response factor is the Bernoulli anchor itself, a mixing
  positive-entropy factor rather than a compact factor;
* infinitely many incident hyperedges recover that response, and hence the
  anchor process, by the conditional strong law.

This model satisfies every anchor orientation, every reverse-channel
identity, every finite and infinite star law, and genuine global DLR
consistency.  It proves that those properties do not imply product,
deterministic division, or compactness.  Its missing feature is geometric:
the incidence graph has no commuting Hamming squares.

### 4.2 Breadth recovery versus descendant broadcasting

Two different tree limits must also be separated.  Put `s=r-1` and iterate
one noisy-parity edge down a rooted `s`-ary descendant tree.  If

```text
N_k=1+s+...+s^(k-1),                                  (4.5)
```

then summing the internal signs gives the exact root--generation-`k` law

```text
2^(-(1+s^k))
 [1+rho^(N_k) x_root product_(|v|=k)x_v].             (4.6)
```

Thus descendant broadcasting attenuates every fixed soft signal
superexponentially when `|rho|<1`.  Rerooting the edges uses the same Bayes
kernels and does not reverse that attenuation.  At `|rho|=1`, the parity is
deterministic and the Latin endpoint survives.

The infinite bouquet in Proposition 4.1 takes a different limit: it uses
infinitely many **siblings** at depth one.  Their independent noisy
syndromes recover the center by averaging.  Confusing breadth recovery with
descendant reconstruction produces a false norm-one conclusion.  In
general standard spaces even a norm-one channel with no norm-attaining
vector can have a nonzero descendant tail without deterministic common
data, so tree broadcasting supplies no missing compactness theorem beyond
the finite-state endpoint calculation.

The distinction also corrects terminology.  R-235 proves the generative
star marginal (3.1).  It does not prove that a sum-grid law is a Markov
random field whose conditional distribution given the entire exterior is
(4.2).  The hypertree has that property because its branches do not
reconnect.

---

## 5. The first Hamming loop and the Bethe defect

The most natural attempt to put the tree law on a plane fails explicitly.
On an `r by r` sign array let

```text
R_i=product_j X_(ij),          C_j=product_i X_(ij).   (5.1)
```

For `|t|<1`, define the positive product-factor law

```text
dP_t/dmu_product
 =Z_t^(-1) product_(i<r)(1+tR_i) product_(j<r)(1+tC_j). (5.2)
```

### Proposition 5.1 (exact loop correction)

Under (5.2),

```text
Z_t=1+t^(2r),                                         (5.3)
E R_0=(t+t^(2r-1))/(1+t^(2r)),                        (5.4)
E(R_0C_0)=(t^2+t^(2r-2))/(1+t^(2r)).                 (5.5)
```

Consequently, with `rho=E R_0`,

```text
E(R_0C_0)-rho^2
 =t^(2r-2)(1-t^2)^2/(1+t^(2r))^2.                    (5.6)
```

#### Proof

Expand (5.2).  Choose a set `A` of row factors and a set `B` of column
factors.  Its product has nonzero fair expectation exactly when every cell
has even exponent:

```text
1_A(i)+1_B(j)=0 mod 2        for every i,j.           (5.7)
```

The only solutions are `A=B=empty` and `A=B=[r]`, proving (5.3).
After inserting `R_0`, the two surviving selections are the singleton row
factor and the complement of that factor in the full `2r`-line cycle.  This
gives (5.4).  Inserting `R_0C_0` similarly leaves the selected pair and its
complement, proving (5.5).  Direct subtraction gives (5.6).  QED.

If the crossing row and column were conditionally independent over their
shared cell with noisy-parity line parameter `rho`, their line syndromes
would have moment `rho^2`.  Formula (5.6) is strictly positive for

```text
0<|t|<1.                                               (5.8)
```

Thus the canonical local Gibbs/Bethe completion fails the R-235 star law at
the first cycle.  At `t=0` it is product; at `|t|=1` it reaches a hard
parity boundary.

This calculation is not a universal endpoint theorem.  For `r=3`, the
full-support R-228 syndrome square couples the six row/column syndromes
nonlocally and makes every crossing row and column conditionally independent
over its cell at fixed `0<|rho|<1/3`.  R-234 extends this to every prescribed
finite bouquet dimension at sufficiently small nonzero `rho`.  Those laws
cancel the loop term in (5.6) by correlations outside the product-factor
ansatz.

The exact lesson is therefore two-sided:

```text
tree DLR consistency is too weak for rigidity;
Hamming cycles require extra couplings not determined by kappa.        (5.9)
```

### 5.1 The R-239 all-depth Hamming repair

R-239 supplies the infinite completion which the Bethe law misses.  For
binary three-cell lines, independently mark each coordinate direction
active with probability

```text
p=|rho|.                                               (5.10)
```

Conditional on the active direction set, take Haar measure on the affine
tensor space in which every line parallel to an active direction has parity
`sgn(rho)` and the other directions are unconstrained.  Restriction of this
space to one Hamming star has no relations beyond the active incident-line
equations.  Mixing the hard and free alternatives therefore gives, at every
cell,

```text
P(Y_q=y,Z_q=z | X=x)=1/4(1+rho xyz),                  (5.11)
```

independently over all directions `q`.

The same direction selectors and tensor spaces restrict consistently as
the dimension grows.  Hence this is one fixed-`rho` infinite projective
field, not a sequence of shrinking finite approximations.  It has every
line law `P_rho`, pairwise independent cells, full finite-volume support for
`|rho|<1`, Hamming translation invariance, and every pointwise line-parity
cycle identity.  Thus adding all static Hamming loops and projectivity to
the multi-anchor stars still gives no endpoint rigidity.

Its failure is equally explicit.  Let `L_0,L_1` be parallel old-direction
lines in two different complete slabs.  Their syndromes reuse the same
direction selector, so

```text
E[chi_(L_0)chi_(L_1)]=p=|rho|.                        (5.12)
```

If the two complete slabs had product law, the moment would be

```text
E chi_(L_0) E chi_(L_1)=rho^2=p^2.                   (5.13)
```

Therefore R-239 fails the first proper-complete-slab identity for every
`0<p<1`.  The soft tensor/Frobenius model has the complementary defect: it
passes the proper-slab package but gives the wrong crossing-star moment.
The unresolved conjunction is not bouquet projectivity but bouquet
projectivity **together with** all ordered slab and channel reductions.

---

## 6. Finite Hamming-cube mass transport

Suppose, for this section, that a binary law on `[r]^d` has the noisy-parity
line law and the R-235 star law at every cell.  Let

```text
S_(v,q)=product of the r-1 noncentral signs
          on the q-th line through v,                 (6.1)
M_v=d^(-1)sum_(q=1)^d S_(v,q).                        (6.2)
```

The anchor role does not matter for noisy parity.  Conditional on `X_v`,
the `S_(v,q)` are iid with mean `rho X_v`, so

```text
E(|M_v-rho X_v|^2)=(1-rho^2)/d.                      (6.3)
```

Averaging (6.3) over all `r^d` vertices gives the same right side.  This is
a useful global decoder statement, but the incidence identity

```text
sum_v sum_(L contains v) a(v,L)
 =sum_L sum_(v in L)a(v,L)                            (6.4)
```

does not change the normalization.  Every vertex has `d` incident lines,
every line has `r` centers, and each decoder assigns one line weight `1/d`.

If adjacent vertices `v,w` lie on `L`, their unshifted decoders have only
that one common line pair among `d^2` pairs.  For the syndrome statistic,

```text
S_(v,L)S_(w,L)=X_vX_w,                                (6.5)
```

because the other `r-2` cells cancel.  The pair marginal on a line is
product, so (6.5) even has expectation zero.  For a general arm test the
common contribution can retain a full-line moment, but its coefficient is
still `1/d^2`.  There are `d(r-1)` adjacent vertices per vertex, hence the
total shared-line mass after an edge sum is only `O(1/d)`.

Weighted hardening gives the same obstruction.  For

```text
M_v=sum_q w_q psi(Y^(q,v)),       sum_q w_q=1,         (6.6)
```

one has

```text
E(|M_v-g(X_v)|^2|X_v)
 =Var_(kappa_(X_v))(psi) sum_q |w_q|^2.               (6.7)
```

Unless one arm already determines the response, convergence forces
`max_q|w_q|->0`.  The sole unshifted common arm therefore has vanishing
weight.

After translating the first bouquet by the adjacent center gap, `d-1`
arms align.  The centers align under the same translation.  At finite
orbit stage this yields

```text
U^h M_v approximately M_w,
U^h X_v=X_w,                                          (6.8)
```

and in the limit it yields response equivariance.  It does not compare two
independent anchor roles at one fixed center.

### 6.1 Why amenability does not improve the count

The finite groups `[r]^d` form a Folner sequence in
`direct_sum_N Z/rZ` for every fixed finite set of generators.  The decoder
in (6.2), however, averages over the **growing** family of all first `d`
directions.  Amenability controls translation by each fixed group element;
it does not give uniform control over a new direction chosen with `d`, nor
does it turn the `1/d^2` shared-line mass into a positive-density overlap.

For an actual `Z`-automorphism, the directions are not even independent
group generators: each is a new large integer row of the same cyclic action.
Replacing them by the locally finite group directions discards precisely
the one-generator provenance which remains unresolved.

### 6.2 Syndrome circuits and the distinguished-slab ceiling

There is a tempting purely combinatorial endpoint argument in the binary
`r=3` cube.  Write `chi_L` for the product of the three cell signs on an
axis line `L`.  A set `F` of distinct lines is an `F_2` circuit when every
cell belongs to an even number of its lines, equivalently

```text
product_(L in F) chi_L=1.                             (6.9)
```

If `F\{L_0}` were jointly independent and every line had mean `rho`, then
`chi_(L_0)=product_(L in F\{L_0})chi_L` would give

```text
rho=rho^(|F|-1).                                      (6.10)
```

Thus any such circuit with at least four lines would force `rho=0` or a
hard endpoint.  The issue is joint independence, not the cycle identity.

Here is the maximal class supplied by the two *direct recursive product
rules*, with no exchange of nesting order.  Let `P_d` be the least
hereditary class of line families in `[3]^d` with these constructors.

1. Every family of distinct lines incident to one cell is in `P_d`.
2. Regard the last coordinate as the distinguished newest direction.  A
   family containing no last-direction line is in `P_d` if it is supported
   in at most two of the three complete last-coordinate slabs and, after
   identifying each occupied slab with `[3]^(d-1)`, its subfamily there is
   in `P_(d-1)`.

The first rule is exact: conditional on the center, the remote arm products
are iid with mean `rho` times the center, so the **full** line products are
iid with mean `rho`, and their conditional law no longer depends on the
center.  The second rule is exact under the proper-complete-slab identity:
any two of the three newest slabs have product law.  Induction therefore
proves that every family in `P_d` has product-biased syndromes.

This proof system cannot expose a parity circuit.

### Proposition 6.1 (no peelable deletion of a line circuit)

If `F` is a minimal nonempty `F_2` circuit of distinct axis lines in
`[3]^d` and `L_0` belongs to `F`, then `F\{L_0}` is not in `P_d`.

#### Proof

Put `G=F\{L_0}`.  The xor of the incidence vectors of the lines in `G` is
the incidence vector of `L_0`.

If `G` enters `P_d` by the star rule, at least two of its lines are needed.
Their xor contains remote cells in at least two coordinate directions and
cannot be one axis line.  One line would have to duplicate `L_0`, contrary
to distinctness.

Otherwise `G` enters by the distinguished-slab rule.  If `L_0` is parallel
to the newest direction, its incidence vector has one cell in each of all
three slabs, whereas `G` is supported in at most two; this is impossible.
If `L_0` is an old-direction line, it lies in one slab, say `j_0`.  In every
other occupied slab the lines of `G` xor to zero.  Such a nonempty family
would be a proper subcircuit of `F`, contradicting minimality.  Hence all of
`G` lies in slab `j_0`, and the claim follows by induction in that slab.
For `d=1` there is only one distinct axis line and no circuit.  QED.

Any nonminimal proposed circuit reduces either to a smaller deterministic
circuit already contained in the purported independent family, or to the
minimal case of Proposition 6.1.  Hence the natural `K-1`-independent
syndrome attack cannot be proved by recursively applying only the star and
proper-slab product rules.

For example, the familiar six-line relation in a `3 by 3` plane,

```text
product_(three rows)chi_L=product_(three columns)chi_L, (6.11)
```

uses all three slabs in either orientation after one line is deleted.  In
higher dimension the equality of the products of all lines in two parallel
classes has `2*3^(d-1)` lines and the same obstruction.  R-228 is a concrete
soft warning at the first level: its six syndromes obey (6.11), while the
star and available parallel-slab pairs are independent, but the five-line
deletion is not jointly product.

The phrase “maximal class” here is deliberately syntactic.  `P_d` is the
full hereditary closure of the two certified constructors.  General
conditional-independence semigraphoid consequences might enlarge it, but
no such consequence is presently known; proving one that reaches a circuit
would itself be the missing rigidity theorem.  In particular, one may not
rotate the distinguished-slab recursion independently at successive
levels.  R-235 supplies proper slabs in the one nested order selected by
the row construction.  Reversing two limits or combining separately
obtained orders is precisely the forbidden Fubini step audited in Section
9.

---

## 7. All depths and the failure of simultaneous rerooting

Fix the zero-role projective system

```text
eta_(d+1) -> eta_d                                   (7.1)
```

obtained by restricting the newest coordinate to role zero.  In its inverse
limit, a persistent cell is an eventually-zero role word.  Through any such
cell, every sufficiently new axis has anchor role zero.  R-235 therefore
gives countably many conditionally iid `kappa^[0]` arms and

```text
empirical arm law -> kappa_(X_v)^[0]                 almost surely. (7.2)
```

Thus the response factor of every persistent cell is a genuine remote-tail
factor.  If the response map is injective, as in process noisy parity, the
tail recovers the whole cell.  A mixing system can have a nontrivial mixing
remote tail; recovery alone does not make it compact or invariant.

To obtain infinitely many `a`-anchored arms at one persistent cell, one
instead uses the projective chain which fixes role `a` at every new level.
The different anchor chains are individually legitimate.  They are not
canonically the same inverse-limit system.  Attempting to transport a
remote face through the zero-face inverse limit gives the two words

```text
J_(k+2,a)J_(k+1,0)h,
J_(k+2,0)J_(k+1,a)h.                                  (7.3)
```

R-235 computes their exact squared distance as

```text
2 <h,[I-R_(0a)^[k]R_(a0)^[k]]h>.                     (7.4)
```

On the base centered space, twofold mixing gives `R_(0a)^[0]=0`, so (7.4)
is `2||h||^2`.  The two putative commuting extensions are maximally
different.  Consequently one may not put every anchor tail on the zero-face
inverse limit and then apply a simultaneous DLR or mass-transport theorem
to them.

The same defect appears in the finite exponent identity

```text
(p_b-p_a)(m)+(p_c-p_b)(m)=p_c(m)-p_a(m).              (7.5)
```

After passage to weak limits, the product of the first two cross operators
uses independently nested scales, while the right side uses one same-index
diagonal.  Therefore (7.5) does not imply

```text
R_(ab)R_(bc)=R_(ac).                                  (7.6)
```

An anchor cycle at finite times telescopes to zero translation.  Its limit
is either a tautological equivariance cycle or an illegal exchange between
the same-index and independent-scale limits, not a compact holonomy.

---

## 8. Separation of the available adversaries

The relevant examples pass complementary, not identical, packages.

| model | fixed soft parameter at all depths | every-cell conditional-iid stars | commuting/projective Hamming grids | one fixed cyclic graph recursion |
|---|---:|---:|---:|---:|
| R-228 square / R-234 finite cubes | no | yes at the constructed finite depth | yes at that depth | only a depth-dependent finite-window realization |
| R-187 finite recursive corrections | no | not supplied as a full bouquet law | yes through prescribed finite depth | no |
| R-104/R-140 tensor or Frobenius code | yes | no | yes | no |
| R-239 direction-selector Haar field | yes | yes | yes | no: already fails proper complete slabs |
| noisy-parity incidence hypertree | yes | yes, at every vertex and depth | no Hamming cycles | no |
| exposed-hard-coordinate tower | not genuinely soft | yes | yes | no soft counterexample |
| hypothetical R-235 bad-row tower | yes | yes | yes, in the ordered sense | yes |

For the R-104 soft tensor law, if its line coefficient is `rho`, two
crossing arm syndromes have moment

```text
|rho|^(2-2/r)                                         (8.1)
```

up to the harmless affine sign convention, while conditional independence
on a binary center requires `rho^2`.  Thus its impressive all-dimensional
projectivity is not an adversary to the new star identity.

Conversely, the hypertree realizes exactly the kernels and every star but
has deliberately unfolded every Hamming cycle.  R-228 proves that one cycle
can be repaired softly, and R-234 proves that any prescribed finite bouquet
can be repaired at a sufficiently small parameter.  Neither gives a fixed
nonzero parameter through all depths.  R-239 does give one fixed soft
parameter through every static Hamming depth, but (5.12)--(5.13) show that
it fails the proper-slab package before the graph recursion is imposed.  The
shrinking finite realizations cannot be diagonalized into one fixed system,
and the fixed static realization cannot be promoted by ignoring its slab
defect.

This comparison also separates an arbitrary static soft tensor law from an
ordered one-orbit tower.  Static projective consistency describes the
marginals of already existing arrays.  Dynamic origin additionally requires

```text
eta_(d+1)=lim_m
 (Id,S_d^(p_1(m)),...,S_d^(p_(r-1)(m)))_*eta_d        (8.2)
```

for the same row sequence and every `d`.  None of the soft infinite stress
models above satisfies (8.2).

---

## 9. Signed labels, Fubini, and quantifier audit

1. Rerooting at role `a` replaces `p_i(m)` by
   `p_i(m)-p_a(m)`.  All formulas use differences and common translations,
   so negative and interlaced time labels cause no change.
2. The star law evaluates every chosen nested order separately.  At each
   step the tests involving earlier scales are frozen.  Its order
   independence is an output of repeated disintegration, not a Fubini
   theorem for the whole grid.
3. The union of two adjacent stars contains two-dimensional corners.  A
   limit in one direction then leaves tests depending on the other
   direction.  Reversing the two limits or imposing (3.3) is not licensed by
   the one-star proof.
4. All same-time anchor identities such as (7.5) hold before limiting.
   Products of their WOT limits represent independent scales, not the
   same-index diagonal.  This distinction remains for signed labels.
5. Projective consistency first fixes a depth and then passes to a cluster
   law.  It supplies no mixing modulus uniform in depth and no diagonal
   choice in which a growing bouquet is a fixed observable during the final
   use of twofold mixing.
6. The hypertree law is one infinite Kolmogorov projective family at a fixed
   soft parameter; it is not a collection of finite approximations.  Its
   failure is exactly the absence of Hamming commutation.
7. The R-228 and R-234 laws are genuine full-support probability laws, so
   they rule out finite positivity and finite anchor-cycle arguments.  They
   are not promoted here to an all-depth family.
8. The common-output Pinsker argument in Section 3.1 is valid only for one
   literal temporal memoryless output in one joint coupling.  Replica-axis
   conditional independence and a one-letter sign projection do not imply
   that hypothesis.

---

## 10. Exact frontier

Multi-anchor consistency has now been exhausted at three distinct levels.

* **One line:** all anchors fit into the Bayesian tower (1.3).  Soft noisy
  parity passes every reverse identity and has no deterministic sector.
* **All tree overlaps:** Proposition 4.1 gives a global infinite DLR law for
  every joining.  The process noisy-parity instance is mixing, full support,
  soft, and noncompact while its infinite stars recover their centers.
* **Hamming overlaps:** R-228/R-234 show that nonlocal loop corrections can
  preserve soft stars and all adjacent-anchor changes at every prescribed
  finite depth.  R-239 supplies one fixed soft projective law through all
  static Hamming depths, but violates proper complete-slab independence.

What remains is not another local consistency condition.  It is the
intersection of four global clauses:

```text
fixed nonzero soft response,
all-depth Hamming/projective compatibility,
same-sequence ordered graph recursion,
one fixed mixing Z-generator.                          (10.1)
```

The common-output/Pinsker route would close the problem if two independent
anchor factors fed one nondegenerate memoryless boundary.  Proper-coalition
privacy proves that the only literal common boundary has zero channel rank,
and bouquet alignment moves the anchor.  The DLR route would close the
problem if the sum-grid law had the global tree Markov property, but the
Hamming loop computation and the R-228 repair show that property is neither
forced nor harmless.  Mass transport loses the only common arm, and the
different anchor inverse limits cannot be glued because of (7.4).

A continuation must therefore prove a new identity from (8.2) which couples
two different centers through a positive fraction of their arms **without**
moving the centers together, or show that the nonlocal loop corrections
needed at all depths necessarily create a fixed deterministic quotient in
the original cyclic system.  Either statement is substantially stronger
than multi-anchor Bayes consistency, reverse channels, finite Hamming
positivity, or abstract projectivity.

Status: completed obstruction audit.  No product/compact/Latin rigidity is
deduced, and no one-`Z` soft adversary is claimed.
