# R-053 — dependent typed likelihood networks and fractional Tanner cuts

## 0. Conclusion

This note closes the dependent-row loophole of R-049 for the natural
syndrome **Hamming-likelihood** network class on a fully coordinate-
dissociated tail.  The conclusion is a no-go theorem, and it is stronger
than a scalar coset-distance estimate.

For every finite dependent network of translated typed rows, project each
row to the endpoint type and one auxiliary type.  If the two endpoint
vertices have graph distance `ell`, there is a probability distribution on
separating cuts for which every individual row is crossed with probability
at most `1/ell`.  This value is exact, by finite minimax and max-flow/min-cut.
Using independent cuts in the fixed product coordinates produces a single
endpoint assignment whose average Hamming rejection is bounded by

```text
P(Bin(d,1/ell)>t).                                      (0.1)
```

This holds with arbitrary row dependence, arbitrary Tanner expansion,
arbitrary repetitions, and arbitrary negative Laurent translations.

After a standard superlacunary thinning of any pairwise-separated tuple
sequence and choosing an extreme time-coordinate as endpoint type, two
different auxiliary projections cannot both have an endpoint path of
length two.  Since both endpoints lie in the same side of every projected
bipartite graph, one projection is therefore disconnected or has
`ell>=4`.

The canonical noisy-parity bias can be attenuated, in one fixed product
system, so that its error rate `p` lies strictly between `1/4` and `1/2`.
For every Hamming likelihood threshold and every fixed `d`, stochastic
monotonicity then gives

```text
P(Bin(d,1/ell)>t) <= P(Bin(d,1/4)>t)
                  < P(Bin(d,p)>t).                     (0.2)
```

The right side is exactly the limiting one-row rejection probability.
Thus the deterministic endpoint soundness is never larger than the local
error which it was supposed to amplify.  In particular the transfer
inequality of R-049 cannot yield a two-point contradiction.

The proof applies to arbitrary dependent collections of rows; it does not
insert a support-minimal independent certificate.  Four-edge
commutator/Koszul paths sit exactly at the `1/4` boundary.  The sharp
exception is a dense supply of length-two complementary rows.  Full
coordinate dissociation excludes it.  Without that exclusion it really can
have Hamming soundness `1/2`.

The theorem does not cover fiber-sensitive predicates which distinguish
points inside a fixed syndrome fiber.  Likelihood ratios for the canonical
source are syndrome measurable, so such predicates obtain no additional
one-row statistical power, but their syndrome symmetrization need not
preserve pointwise network soundness.  That is a different, still
theorem-strength compatibility problem.

---

## 1. Canonical source and harmless attenuation

At a least failed order `r`, necessarily `r>=3`, R-049 produces fixed
unbiased signs whose limiting row law is

```text
P(s_0,...,s_(r-1))
 = 2^(-r)(1+c_0 product_i s_i),       c_0 in (0,1].     (1.1)
```

This may be obtained directly by the fixed Walsh-sign reduction on the
original system, or by the fixed signal/private-randomizer product
construction.  Taking `d` independent fixed Cartesian copies and writing
signs additively in `G=F_2^d`, every row has syndrome

```text
Z=X_0+...+X_(r-1),
Z_1,...,Z_d iid Bernoulli(p_0),
p_0=(1-c_0)/2.                                          (1.2)
```

There is no loss in decreasing the bias.  In one further fixed Cartesian
factor multiply, say, the type-zero sign by a fixed independent sign of
mean `alpha in (0,1)`.  Every proper Fourier coefficient remains zero and
the full coefficient becomes

```text
c=alpha c_0.                                            (1.3)
```

Choose `alpha` once so that

```text
0<c<1/2,                 p=(1-c)/2 in (1/4,1/2).        (1.4)
```

Only one observation of the attenuating factor occurs in a row, so this is
an exact one-row calculation and assumes no time-independence inside a
single dynamical copy.  The product system and `p` are fixed before any
endpoint lag moves.

A syndrome likelihood test for (1.2) against the uniform syndrome law is a
lower Hamming ball.  We allow a row-dependent threshold:

```text
R_e(z)=1{wt(z)>t_e},              0<=t_e<d.              (1.5)
```

Its limiting local rejection probability is

```text
epsilon_e=P(Bin(d,p)>t_e).                              (1.6)
```

The same argument below covers a randomized boundary layer or any rejection
profile which is nondecreasing in Hamming weight.

---

## 2. Typed Laurent networks

Fix normalized typed shapes

```text
v_m=sum_(i=0)^(r-1) u^(n_i(m)) e_i.                    (2.1)
```

A finite network is an arbitrary multiset `E` of translated rows

```text
a_e=u^(q_e)v_(m_e)
   =sum_i e_(i,q_e+n_i(m_e)).                           (2.2)
```

Translations and the exponents may be negative.  Its variables are

```text
x_(i,s) in G,
z_e(x)=sum_i x_(i,q_e+n_i(m_e)) in G.                   (2.3)
```

No independence, rank, bounded degree, or bounded number of shapes is
assumed.  Equal rows remain separate weighted constraints.

Choose two endpoint variables of type zero,

```text
s=(0,A),       t=(0,B),       N=B-A !=0.                (2.4)
```

For a nonempty fixed endpoint event `L subset G x G`, define its Hamming
soundness by

```text
eta_L(E)=min_(x:(x_s,x_t) in L)
             (1/|E|) sum_(e in E) R_e(z_e(x)).          (2.5)
```

If a proposed pointwise decoder uses

```text
1_L(x_s,x_t)
 <= (eta |E|)^(-1) sum_e R_e(z_e(x)),                   (2.6)
```

then necessarily `eta<=eta_L(E)`.  A positive-measure event of two
independent fixed finite-alphabet endpoint observables is nonempty, so it is
enough to treat every specified pair `(g,h) in G x G`.

For an auxiliary type `j!=0`, project every full row to the edge

```text
(0,q_e+n_0(m_e)) -- (j,q_e+n_j(m_e)).                  (2.7)
```

This gives a finite bipartite multigraph `H_j`.  Add `s,t` as isolated
vertices if necessary and let

```text
ell_j=dist_(H_j)(s,t) in {2,4,6,...} union {infinity}.  (2.8)
```

The following exact cut theorem is the main point.  It uses the entire
dependent network at once rather than selecting an independent row basis.

---

## 3. Exact fractional Tanner-cut theorem

### Theorem 3.1 (fractional separating cuts)

Let `H=(V,E)` be any finite undirected multigraph with distinct vertices
`s,t`.  Let `C_(s,t)` be the set of Boolean labelings

```text
y:V->F_2,             y(s)+y(t)=1,
```

and write `chi_e(y)=y(u)+y(v)` for `e=uv`.  Then

```text
min_(pi probability on C_(s,t))
       max_(e in E) E_pi chi_e
 = 1/dist_H(s,t),                                       (3.1)
```

with `1/infinity=0`.

#### Proof

If `s,t` are disconnected, label their two components differently and all
other components arbitrarily.  No edge is crossed, proving (3.1).

Assume their unweighted distance is `ell<infinity`.  Finite minimax gives

```text
rho := min_pi max_e E_pi chi_e
 = max_(w_e>=0, sum_e w_e=1)
       min_(y in C_(s,t)) sum_e w_e chi_e(y).            (3.2)
```

The inner minimum is the weighted `s-t` min-cut.  By max-flow/min-cut it is
the maximum flow value `F_w` for edge capacities `w`.  Delete flow cycles
and decompose a maximum flow into simple `s-t` paths.  Every path has at
least `ell` edges, hence

```text
ell F_w <= sum_e |flow(e)| <= sum_e w_e=1.              (3.3)
```

Thus `rho<=1/ell`.

For the reverse inequality, fix one shortest path and give each of its
`ell` chosen edge copies weight `1/ell`, with every other edge weight zero.
Every separating cut crosses at least one chosen path edge.  Its capacity is
therefore at least `1/ell`.  Substitution in (3.2) proves equality. `square`

Parallel copies cause no exception: a vertex cut crosses all copies of the
same underlying edge, and the lower-bound weighting may select one copy on
the fixed shortest path.

The theorem is a fractional, rowwise statement.  A scalar min-cut only
provides one small total support.  Theorem 3.1 instead supplies a distribution
of logical assignments with a uniform marginal bound for **every** row,
which is precisely what a nonlinear Hamming threshold sees after parallel
sampling.

---

## 4. Fixed-dimensional nonlinear selector

### Theorem 4.1 (Hamming selector for an arbitrary dependent network)

In the typed network of Section 2, fix an auxiliary type `j` and put
`ell=ell_j`.  For every endpoint pair `(g,h) in G x G`, there is a full
assignment `x` with `x_s=g,x_t=h` such that

```text
(1/|E|) sum_e 1{wt(z_e(x))>t_e}
 <= (1/|E|) sum_e P(Bin(d,1/ell)>t_e).                  (4.1)
```

The convention for `ell=infinity` makes the right side zero.

#### Proof

Take the cut distribution `pi` from Theorem 3.1, orient every cut so that
`y(s)=0,y(t)=1`, and let

```text
w=g+h in G.                                             (4.2)
```

For every product coordinate `k` with `w_k=1`, independently sample a cut
labeling `y_k`.  In that coordinate set

```text
x_(0,v,k)=g_k+y_k(v),
x_(j,v,k)=g_k+y_k(v),
x_(i,v,k)=0                 (i notin {0,j}).             (4.3)
```

For `w_k=0`, use the same formula with `y_k=0`.  Then the type-zero endpoint
values are exactly `g,h`.  In every full row the two copies of the base bit
`g_k` cancel, all unselected types are zero, and

```text
z_(e,k)=chi_e(y_k).                                     (4.4)
```

For a fixed row, its syndrome weight is consequently
`Bin(wt(w),p_e)` with `p_e<=1/ell`; it is stochastically dominated by
`Bin(d,1/ell)`.  Averaging first over the independent cuts and then over
rows proves that the expected rejection fraction is at most the right side
of (4.1).  Some deterministic choice of the cuts attains this bound.
`square`

The construction uses all row incidences of types `0,j`; shared vertices
and arbitrary cycles are automatically respected.  It does not pretend
that row errors are independent.  Independence is used only between the
fixed Cartesian product coordinates chosen in the deterministic
probabilistic method.

### Corollary 4.2 (comparison with a noisier local source)

If `1/ell<=q<p<1/2`, then for every family of Hamming likelihood thresholds,

```text
eta_L(E)
 <= (1/|E|)sum_e P(Bin(d,q)>t_e)
 <= (1/|E|)sum_e P(Bin(d,p)>t_e).                       (4.5)
```

The last quantity is exactly the average local rejection under the
canonical noisy-parity law of error `p`.  The same statement follows from
stochastic ordering for every nondecreasing rejection profile.

Consequently a first-moment transfer needs the impossible strict inequality

```text
average local rejection < eta_L(E) P_product(L)
                         <= eta_L(E).                   (4.6)
```

This is why (4.1) is materially stronger than the coordinatewise scalar
distance bounds of R-044 and R-048.

---

## 5. Cross-coordinate Sidon thinning

Put

```text
D_j(m)=n_j(m)-n_0(m).                                   (5.1)
```

For two distinct auxiliary types `j,k`, call a shape family
`(0;j,k)` cross-Sidon when

```text
D_j(a)-D_j(b)=D_k(c)-D_k(d) !=0                         (5.2)
```

has no solution with `a!=b` and `c!=d`.

### Lemma 5.1 (length-two exclusion)

If the family is `(0;j,k)` cross-Sidon, then for every finite translated
row network and every nonzero endpoint gap `N`, at least one of
`ell_j,ell_k` is either infinity or at least four.

#### Proof

A length-two path in `H_j` has two rows sharing their type-`j` vertex.  If
their shape labels are `a,b`, direct subtraction of their translated
coordinates gives

```text
N=D_j(a)-D_j(b).                                        (5.3)
```

The labels are different because `N!=0`.  Simultaneous length-two paths in
`H_j,H_k` therefore give (5.2).  If a projected path exists, its length is
even because both endpoints lie in the type-zero side. `square`

The required cross-Sidon property is not an extra dynamical hypothesis.  It
is available after the standard adversarial thinning used to test an
arbitrary separated tuple sequence, with an extreme time-coordinate chosen
as type zero.

### Lemma 5.2 (superlacunary thinning)

Let

```text
(n_0(m),...,n_(r-1)(m))
```

be any pairwise-separated sequence.  After a common translation, a fixed
permutation, and a subsequence, one may arrange

```text
0=n_0(s)<n_1(s)<...<n_(r-1)(s),                         (5.4)
g_s:=min_(i<j)(n_j(s)-n_i(s))
     > 8 sum_(q<s) R_q,
R_q:=max_i n_i(q).                                      (5.5)
```

On this subsequence the family is `(0;j,k)` cross-Sidon for every distinct
`j,k>=1`.

#### Proof

There are finitely many coordinate orderings, so first pass to one fixed
ordering and translate its minimum time to zero.  Pairwise separation gives
`g_m->infinity`.  Having chosen finitely many indices, choose the next one
so that its `g` exceeds eight times the sum of the preceding finite `R`'s.
This proves (5.4)-(5.5).

Suppose (5.2) holds and let `s` be the largest subsequence index among
`a,b,c,d`.  Because `a!=b,c!=d`, this largest index occurs at most twice.
If it occurs once, its term has absolute value at least `g_s`, while the
sum of all earlier terms has absolute value below `g_s/2`.  If it occurs
twice with the same algebraic sign, both normalized gaps are positive and
their sum is at least `2g_s`.  If it occurs twice with opposite signs, the
two tagged coordinates are distinct, so their difference is a within-tuple
gap of absolute value at least `g_s`.  Again the earlier terms cannot
cancel it.  This contradiction proves cross-Sidonicity. `square`

All normalizations are legitimate for the original quantifiers.  A common
translation changes no pairwise differences, the fixed permutation is
chosen on a subsequence, and a further subsequence preserves a nonproduct
limiting correlation.  Negative original times disappear only by a common
relabeling; arbitrary negative network translations remain allowed.

For a fixed typing whose endpoint type is not extreme, Lemma 5.2 need not
hold.  For example the middle coordinate of a symmetric progression has
auxiliary gaps `L_m` and `-L_m`, whose difference sets coincide after
reversal.  A fully coordinate-dissociated typed tail excludes this
phenomenon by definition.  For an arbitrary separated sequence the lemma
always supplies at least the extreme-coordinate version needed above.

---

## 6. Dependent Hamming-network no-go theorem

### Theorem 6.1

Let `r>=3` and let a typed shape tail be `(0;j,k)` cross-Sidon for two
auxiliary types.  Start with any nonzero canonical parity bias and attenuate
it once as in (1.3)-(1.4), so its fixed error rate satisfies `p>1/4`.

For every finite multiset of translated tail rows, every fixed product
dimension `d`, every family of syndrome Hamming-likelihood thresholds, every
nonzero endpoint gap, and every nonempty event of the two type-zero endpoint
labels,

```text
eta_L(E) <= (1/|E|) sum_e epsilon_e.                    (6.1)
```

Thus no such dependent network can satisfy the strict error-versus-
soundness inequality required by R-049's transfer lemma.

#### Proof

By Lemma 5.1, choose a projection with `ell=infinity` or `ell>=4`.  Hence
`1/ell<=1/4<p`.  Apply Corollary 4.2 to any endpoint atom contained in `L`.
This gives (6.1). `square`

The theorem is uniform in the number of shapes, the number of translations,
the row rank and nullity, vertex degrees, Tanner expansion, and endpoint
gap.  In particular, making the network size grow much faster than the
superlacunary scales does not open a loophole.

---

## 7. Adversarial tests

### 7.1 Fully dependent Tanner expanders

The proof never deletes cycles or asks for a low-degree endpoint.  Even if
the chosen projection has linear min-cut and is an expander, Theorem 3.1
provides a distribution of cuts with rowwise crossing probability
`1/ell`.  High connectivity creates many paths; it does not shorten every
path below four.  The vector assignment is therefore valid for arbitrary
dependent-row Tanner codes.

### 7.2 Four-edge commutator and Koszul paths

The sharp Sidon construction of R-044 consists of one possible two-edge
path and many four-edge commutator paths.  In a projection without the
exceptional two-edge path, `ell=4`.  Choosing one of the four path layers
uniformly crosses each edge with probability exactly `1/4`; thus the
constant in Theorem 6.1 is sharp.  Pluecker and Koszul syzygies create
additional cycles but cannot beat the exact fractional-cut value without
creating a length-two endpoint path.

### 7.3 Long Smith presentations and convolutional codes

No bound on the Laurent presentation cost is used.  A long Smith or Bezout
certificate may give a highly redundant convolutional code and a large
scalar coset distance.  The product-coordinate selector still gives the
lower-noise syndrome profile (4.1).  Hence long presentation cost cannot
turn a Hamming likelihood predicate into endpoint soundness larger than its
own one-row error.

### 7.4 Repetitions

Literal repetitions are parallel edge copies.  The same cut crosses all of
them, and Theorem 3.1 already optimizes the maximum probability of every
copy.  Repetition therefore cannot create concentration or evade (6.1).

### 7.5 Negative Laurent exponents

Only coordinate equalities enter the projection graph.  Multiplying a
finite Laurent template by a monomial, or translating it by a negative
integer, merely relabels graph vertices.  Distances, cut distributions, and
all Hamming bounds are unchanged.

### 7.6 Sharp length-two exception

Suppose rows occur in complementary pairs `a,a+b`, where `b` is the endpoint
binomial.  For endpoint difference `1^d`, their syndromes are `z` and
`z+1^d`.  If `t<d/2`, the two Hamming balls are disjoint, so every pair has
at least one rejected row.  Taking `z=0` shows exact relative soundness
`1/2`.  In the Tanner projection this is a length-two path, whose exact
fractional value is also `1/2`.

Dense translated complementary pairs are realized by the non-dissociated
construction in R-044.  Therefore neither the cross-Sidon hypothesis nor
the `1/4` boundary can simply be removed.  Conversely, if such full typed
complementary rows actually occurred arbitrarily far out in one bad
off-diagonal sequence, their two-row network would already produce the
forbidden fixed-endpoint correlation.  They are a positive special
geometry, not a general amplification mechanism.

### 7.7 Fixed endpoints and arbitrary positive events

The assignment (4.3) realizes every prescribed pair `(g,h)`, not merely a
moving decoder output or the all-ones difference.  Thus the endpoint event
and its observables remain fixed while the lag separates.  No endpoint
dimension grows with the network.

---

## 8. Fiber-sensitive and list-recovery boundary

Under the canonical noisy-XOR law, conditional on the syndrome `z`, the
first `r-1` site labels are uniform both under the defective law and under
the product law.  The one-row likelihood ratio is therefore a function of
`z` alone.  Neyman-Pearson likelihood tests, including randomized boundary
layers and row-dependent likelihood levels, are exactly the monotone
syndrome profiles covered above.

A deterministic predicate may nevertheless reject different points inside
one syndrome fiber.  Replacing it by its conditional acceptance profile
preserves both one-row probabilities but need not preserve a pointwise CSP
implication such as (2.6).  The kernel gauge transformations which are
transitive on one isolated row need not act transitively on all row fibers
of a dependent network.  Thus a list-recovery or fiber-rigidity construction
could in principle encode compatibility which is invisible to the
syndrome.

This limitation is real and sharply located.  It is not a failure of the
fractional Tanner argument: (4.4) gives complete control of every syndrome
Hamming likelihood predicate.  Extending it to arbitrary fiber-sensitive
relations would require a new global gauge-symmetrization theorem for
translated off-diagonal rows.  Such a theorem is not supplied by the
one-row noisy-parity law, and asserting it is equivalent in strength to the
remaining redundant nonlinear-code compatibility problem.

## 9. Registry diagnosis

The dependent-row Hamming-likelihood route is blocked, not merely
uncompleted: after cross-coordinate dissociation its best possible endpoint
soundness is bounded by the same local error it is meant to amplify.
Reopen this family only with one of the following genuinely different
inputs:

1. a fiber-sensitive predicate together with a proved global compatibility
   identity peculiar to off-diagonal rows;
2. a dense length-two typed complementary geometry actually derived from
   every arbitrary bad tuple sequence; or
3. a non-Hamming statistical test whose rejection event is not monotone
   under the exact Bernoulli syndrome ordering, together with a new
   pointwise decoder proof.

The first surviving gap is no longer dependent syndrome rows, Tanner
expansion, convolutional coding, Koszul cycles, or long Smith cost.  It is
the global standardization of fiber-sensitive compatibility, which is
theorem-strength relative to the original conjecture.
