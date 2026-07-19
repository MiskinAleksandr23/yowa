# R-275 — Recurrence of a root-proper graph cluster, invariant support,
# and the null amplification ideal

## 0. Outcome

Fix a least possibly failed order `r>=3`, put

```text
G=Z^r/Z(1,...,1),
```

and let `X_gr` be the complete labelled graphical WAP hull of R-250.  Write
`z` for its all-product fixed point.  Suppose a root-proper sequence has
Ellis limit `p` and

```text
lambda=p Delta !=z,             p^2=c_z.                 (0.1)
```

This branch asked whether recurrence or invariant support of `lambda` can
turn (0.1) into a contradiction.  There is a sharp answer.

1. R-250's root-proper annihilation on the pure-top stratum strengthens to
   **all escape directions**.  If `eta` has every proper marginal product,
   then

   ```text
   B_g eta ->Pi                 as g->infinity in G.      (0.2)
   ```

   Pairwise separation of the entries of `g` is not needed.

2. Hence the root-translation orbit closure of every nonproduct pure-top
   joining is exactly the one-point compactification of the discrete group
   `G`, with `Pi` as the point at infinity.  In particular `lambda` has no
   escaping return, no nonzero stabilizer, no recurrent/minimal root
   subflow, and no Bohr-recurrent fixed-height defect.

3. The full graph hull has only one invariant probability:

   ```text
   M_G(X_gr)={delta_z}.                                  (0.3)
   ```

   Indeed invariance under `G` extends to every WAP Ellis map, hence to
   `p`; (0.1) then gives `M=p_*^2M=delta_z`.

4. Consequently every closed bad neighborhood separated from `z` has
   upper Banach density zero along **every** graph orbit, uniformly over
   translates and starting points.  More generally every Reiter average
   assigns asymptotically zero mass to it.  Thus positive upper Banach
   density, piecewise syndeticity, invariant support, or a nonzero
   reversible/JdLG component would each be a sufficient contradiction,
   but a hypothetical off-diagonal bad cluster forces the opposite.

5. Finite products, inverse/parastrophe conjugates, tensor powers, finite
   convex blocks, and uniform limits cannot amplify the sparse row into a
   positive-density row.  They stay in the closed null ideal of the WAP
   orbit algebra.  Nor can countably many tensor replicas help while the
   observables remain fixed: cylinder approximation has an error uniform
   in every moving time tuple.

6. For a fixed detector `phi` of the bad cluster,

   ```text
   lim_m phi(v_m+h)=phi_lambda(h),
   phi_lambda in c_0(G).                                (0.4)
   ```

   Therefore only finitely many fixed translates of the bad row retain
   any prescribed positive threshold.  Return-time differences satisfy

   ```text
   lim_n lim_m phi(v_m-v_n)=0.                          (0.5)
   ```

The superlacunary WAP marker of R-250 attains all these conclusions and all
currently available full-hull identities; it lacks only common cyclic
spatialization by one `T`.  An iid noisy-parity joining shows that even a
genuine pure-top self-joining of one Bernoulli `T` can have precisely the
one-point-compactification orbit; it is not a graph cluster.  Riesz-product
spikes do not pass the test `p* p=c_z`.  Slowly mixing Gaussian shifts have
the genuine same-`T` graph origin and arbitrarily slow quantitative decay,
but are mixing of all orders and have no nonproduct `lambda`.

Thus an actual recurrence/support proof would first need a discontinuous
or nonuniform amplification peculiar to the graph-to-boundary passage.
Every continuous construction from finitely or countably many fixed
replicas provably erases, rather than amplifies, invariant mass.

---

## 1. Setup and conventions

For a diagonally invariant `r`-fold self-joining `eta` and
`g=[(g_0,...,g_(r-1))] in G`, put

```text
B_g eta=(T^(g_0) x ... x T^(g_(r-1)))_*eta.            (1.1)
```

This is independent of the representative because `eta` is diagonally
invariant.  Let

```text
P_r={eta: eta_A=mu^A for every proper A subsetneq [r]}.
                                                               (1.2)
```

At a least failed order every root-proper graph cluster belongs to `P_r`.
R-250 constructs a compact WAP `G`-flow `X_gr`, including inversion and
all coordinate parastrophes as finitely many labels, and proves that every
root-proper Ellis remainder `p` satisfies

```text
pX_gr subset P_r,              p^2=p* p=c_z.           (1.3)
```

All arguments below apply componentwise to the finite labels.  To avoid
irrelevant completion issues one may work in the countably generated
invariant probability algebra determined by the alleged bad sets.  Then
the joining compacta are metrizable.  The Ellis-semigroup arguments are
stated for nets and do not rely on sequential compactness.

---

## 2. Every escaping translate of a pure-top joining is product

### Theorem 2.1 (full-escape annihilation)

Assume `T` is twofold mixing.  For every `eta in P_r`,

```text
B_g eta ->Pi                  as g leaves finite sets in G.     (2.1)
```

This holds for arbitrary signed configurations and does not require the
coordinates of `g` to be pairwise separated.

#### Proof

It is enough to prove convergence along an arbitrary sequence
`g^(m)->infinity`.  Normalize representatives by `g_0^(m)=0`.  Passing to
a subsequence, split the coordinate set into nonempty sets `C,D` such that

```text
0 in C,
g_i^(m)=c_i                         for i in C,
|g_i^(m)|->infinity                 for i in D.         (2.2)
```

Indeed every bounded integer coordinate can be stabilized, every unbounded
coordinate can be thinned to escape in absolute value, and `D` is nonempty
because the classes `g^(m)` leave finite sets.  Both `C` and `D` are proper
subsets of `[r]`.  Thus the two corresponding marginals of `eta` are
`mu^C` and `mu^D`.

The coupling `eta` defines the contraction

```text
K_eta^(C,D):L^2(mu^D)->L^2(mu^C),
K_eta F=E_eta(F(x_D)|x_C).                              (2.3)
```

For bounded `f_i`, put

```text
F_C=tensor_(i in C) U^(c_i)f_i,
F_D^(m)=tensor_(i in D) U^(g_i^(m))f_i.                 (2.4)
```

For every elementary tensor `H_D=tensor_(i in D)h_i`, product structure of
`mu^D` and twofold mixing give

```text
<H_D,F_D^(m)>
 =product_(i in D)<h_i,U^(g_i^(m))f_i>
 -><H_D,1> product_(i in D)mu(f_i).                    (2.5)
```

Uniform boundedness and density of elementary tensors show that

```text
F_D^(m) -> [product_(i in D)mu(f_i)]1
```

weakly in `L^2(mu^D)`.  Apply the bounded operator (2.3) and test against
`F_C`.  Since `K_eta 1=1` and the `C`-marginal is `mu^C`,

```text
int product_i U^(g_i^(m))f_i(x_i) deta
 ->product_(i in D)mu(f_i) int F_C dmu^C
 =product_i mu(f_i).                                   (2.6)
```

Rectangle density proves `B_(g^(m))eta->Pi`.  Every subsequence has a
subsequence of the form (2.2), with the same limit, so the original
sequence converges.  The argument treats `+infinity` and `-infinity`
identically.  QED.

### Corollary 2.2 (one-point compactification)

If `eta in P_r` and `eta!=Pi`, then its stabilizer in `G` is trivial and

```text
closure{B_g eta:g in G}={B_g eta:g in G} union {Pi}    (2.7)
```

is equivariantly homeomorphic to the Alexandroff one-point compactification
`G union {infinity}`.

#### Proof

If `B_h eta=eta` for nonzero `h`, then `nh->infinity` in the torsion-free
group `G` while `B_(nh)eta=eta`; Theorem 2.1 gives `eta=Pi`, a
contradiction.  Hence the orbit map is injective.  Theorem 2.1 says exactly
that it extends continuously by `infinity|->Pi`.  The extension is a
continuous bijection from a compact space to the Hausdorff orbit closure,
and is therefore a homeomorphism.  QED.

In particular a nonproduct `eta in P_r` is not root-recurrent.  Its orbit
closure has the unique minimal set `{Pi}`, and `eta` is isolated relative
to its own orbit closure.  Thus the often proposed statement

```text
"the bad boundary joining is recurrent under root translations"
```

would already imply `eta=Pi`; it is not a consequence waiting to be
combined with (1.3), but a false property of every hypothetical nonproduct
pure-top boundary point.

---

## 3. The only invariant measure on the full graph hull

The next lemma handles the fact that an Ellis limit can be obtained by a
net rather than a sequence.

### Lemma 3.1 (an invariant measure is invariant under the WAP Ellis semigroup)

Let a group `G` act on a compact WAP flow `Y`.  If `M` is a `G`-invariant
Borel probability and `q in E(Y)`, then

```text
q_*M=M.                                                  (3.1)
```

#### Proof

Choose a net `g_j` converging pointwise to `q`.  For `F in C(Y)`, the orbit
`{F o g:g in G}` is relatively weakly compact in `C(Y)`.  On its weak
compact closure, the weak topology and pointwise topology agree: the
identity from the weakly compact space to its pointwise image is a
continuous bijection onto a Hausdorff space.  Therefore

```text
F o g_j ->F o q                  weakly in C(Y).        (3.2)
```

Integration against `M` and `G`-invariance give

```text
int F o q dM=lim_j int F o g_j dM=int F dM.
```

Continuous functions determine measures, proving (3.1).  QED.

### Theorem 3.2 (unique invariant support)

Under (1.3),

```text
M_G(X_gr)={delta_z}.                                    (3.3)
```

The same conclusion holds on every finite diagonal product of the labelled
graph hull and on every continuous equivariant factor of such a product.

#### Proof

For an invariant `M`, Lemma 3.1 and (1.3) give

```text
M=p_*M=(p^2)_*M=(c_z)_*M=delta_z.                       (3.4)
```

On `X_gr^k`, the same net defining `p` gives the coordinatewise Ellis map
`p^xk`; its square is the constant map to `z^k`.  Repeat (3.4).  Pushforward
gives the factor statement.  QED.

Every compact minimal `G`-subflow carries an invariant probability because
`G` is amenable.  Theorem 3.2 therefore gives another proof that the only
minimal subflow is `{z}`.  More importantly, `lambda` is not in the support
of **any** invariant probability on the graph hull.  Poincare recurrence
cannot be applied to a neighborhood of `lambda`: all invariant measures
give that neighborhood mass zero.

---

## 4. Banach-density and Reiter criteria which would close the argument

For a finite nonempty `F subset G`, write

```text
A_F H(x)=|F|^(-1)sum_(g in F) H(gx).                   (4.1)
```

### Theorem 4.1 (uniform escape of every Folner average)

Let `(F_n)` be any Folner sequence in `G`.  For every `H in C(X_gr)`,

```text
sup_(x in X_gr,h in G)
 | |F_n|^(-1)sum_(g in F_n)H((g+h)x)-H(z) | ->0.       (4.2)
```

#### Proof

If (4.2) failed, choose `x_n,h_n` witnessing a fixed error and take a weak
cluster of the empirical measures

```text
M_n=|F_n|^(-1)sum_(g in F_n)delta_((g+h_n)x_n).        (4.3)
```

The Folner property makes every cluster point `G`-invariant.  Theorem 3.2
makes it `delta_z`, contradicting the chosen error.  QED.

Let `C subset X_gr` be closed and `z notin C`.  Choose `H in C(X_gr)` with
`1_C<=H<=1` and `H(z)=0`.  Theorem 4.1 yields

```text
sup_(x,h) |{g in F_n:(g+h)x in C}|/|F_n| ->0.          (4.4)
```

Thus, for every `x`, the return set

```text
N(x,C)={g:gx in C}                                    (4.5)
```

has upper Banach density zero.  In particular it is neither syndetic nor
piecewise syndetic.

The same statement has a weight-free formulation.  A sequence of
probability measures `nu_n` on `G` is Reiter if

```text
||h*nu_n-nu_n||_1->0             for every fixed h in G. (4.6)
```

Every cluster of

```text
sum_g nu_n(g)delta_(gx_n)                              (4.7)
```

is invariant, even when `x_n` varies.  Hence (4.7) converges to `delta_z`
and

```text
sup_x nu_n{g:gx in C}->0.                              (4.8)
```

This includes translated Folner averages, Cesaro/Abel schemes which are
Reiter, and asymptotically invariant convex blocks.

### Exact sufficient recurrence/support criteria

For the hypothetical `lambda!=z`, each of the following would contradict
Theorem 3.2 or 4.1 and hence finish the least-order step:

1. `lambda` belongs to the support of a `G`-invariant probability on
   `X_gr`;
2. one closed neighborhood `C` of `lambda`, disjoint from `z`, has
   positive upper Banach density along the graph orbit of `Delta`;
3. the corresponding return set is piecewise syndetic (in particular,
   syndetic);
4. one centered detector of `lambda` has nonzero mass under the invariant
   mean, or a nonzero reversible/almost-periodic JdLG component;
5. an asymptotically invariant family of weights retains a fixed positive
   mass on graph stages in `C`.

None is forced by off-diagonal origin.  Conditional on the existence of a
bad graph cluster, (4.4) proves that its graph-stage neighborhoods have
zero upper Banach density.  Thus ordinary Poincare recurrence and invariant
support do not merely fail to have been proved; the actual graph hull gives
them zero mass.

---

## 5. The centered orbit algebra is a closed null ideal

Fix `x in X_gr`.  For `H in C(X_gr)` with `H(z)=0`, define

```text
phi_H(g)=H(gx).                                         (5.1)
```

The function is WAP.  Let `m` be the invariant mean on `WAP(G)`.  Theorem
3.2, or equivalently Theorem 4.1, gives

```text
m(|phi_H|)=m(|phi_H|^2)=0.                              (5.2)
```

Consequently these centered orbit functions form a uniformly closed,
translation- and conjugation-invariant ideal:

```text
m(|a phi+b psi|)=0,
m(|phi theta|)=0                   for theta bounded,  (5.3)
```

and uniform limits retain (5.2).  In the JdLG decomposition their
reversible/almost-periodic component is zero; they are flight/null
functions.  A nonzero value at a sparse cluster is fully compatible with
(5.2).

In particular the nonnegative finite-partition defects used in R-257 do
not gain mass from their sign.  Each such defect is a continuous
nonnegative `H` with `H(z)=0`, so its invariant mean is exactly zero and
every fixed positive level set has upper Banach density zero.  A maximum
principle would need an additional exact range/capacity identity; Poincare
recurrence supplies none.

This ideal statement gives a precise amplification audit.

### 5.1 Finite products, conjugates, and tensor powers

Any fixed finite collection of translates, inverse labels, parastrophes,
products, absolute values, partition defects, or tensor replicas is a
continuous detector on a finite diagonal product or continuous factor of
the labelled graph hull.  Theorem 3.2 and (5.2) apply there.  Therefore its
fixed positive level sets still have upper Banach density zero.

In particular, if a correlation `c(g)` is bad on a sparse row, passing to
`T^xk` and the tensor observables replaces it by `c(g)^k`; it does not
create new parameter values.  Finite sums of translated detectors can
thicken the row by only finitely many translates, and a finite union of
zero-upper-Banach-density sets again has zero upper Banach density.

### 5.2 Convex blocks

For a probability `a` of finite or countable support, convolution gives

```text
psi(g)=sum_h a(h)phi(g+h).                              (5.4)
```

By positivity of the invariant mean,

```text
m(|psi|)<=sum_h a(h)m(|phi(.+h)|)=0.                   (5.5)
```

Thus every fixed convex block remains null.  A uniform limit of such
blocks remains null.  If the weights become Reiter, Section 4 says the
corresponding joining barycenters converge to product.  Retaining the bad
cluster requires weights which are not asymptotically invariant; selecting
an extreme graph stage then simply recovers another transient point.

### 5.3 Countably many fixed tensor replicas

Let `S=T^N` on the countable product probability space.  A cylinder
observable depending on the first `k` copies has an `r`-correlation which
is a continuous detector of the finite tensor graph hull and hence is
null by Section 5.1.

For arbitrary bounded `F_0,...,F_(r-1)` on the countable product, choose
bounded cylinders `F_i^(k)` converging in `L^r`.  Holder and invariance give
the uniform telescoping estimate

```text
sup_(g_0,...,g_(r-1))
 |int product_i S^(g_i)F_i-int product_i S^(g_i)F_i^(k)|
 <=sum_j ||F_j-F_j^(k)||_r
       product_(i!=j) max(||F_i||_r,||F_i^(k)||_r).     (5.6)
```

The product-of-means term has the same uniform approximation.  Hence the
fixed correlation defect of the countable-replica observables is a uniform
limit of null functions and is null.  For every fixed positive threshold
its bad set has upper Banach density zero.

This rules out an infinite replica amplification with one fixed observable.
Any scheme assigning a new block to each translate must either let the
block's coefficient tend to zero, or use a nonuniform tail operation not
approximable by fixed cylinders.  The latter changes the observable with
the scale and is outside the required quantifiers.

### 5.4 Hash involutions are not root recurrence

The measure-preserving hash maps of R-267/R-269 have the form

```text
S_l x=T^(a_(l,J_l(x)))x,                               (5.7)
```

where the selected displacement depends on the observed coalition.  Even
when `S_l` is an exact far full-group involution, it is not one root
translation `A_g`, does not define a continuous equivariant selfmap of
`X_gr`, and gives no invariant measure charging `lambda`.  Averaging its
coefficient partition under conjugation is a Reiter operation and erases
the selector to product; taking the joining limit first retains the
reverse square.  These are the two unequal limits audited in R-269 and
R-278.  Thus hash recurrence can evade Theorem 4.1 only by the same
stage-dependent discontinuity which prevents it from being a fixed-power
off-diagonal row.

---

## 6. Exact translate and difference calculations

Let `v_m` be the selected root-proper row, let

```text
A_(v_m)->p,             lambda=p Delta,
```

and take `H in C(X_gr)` with `H(z)=0`.  Put

```text
phi(g)=H(A_g Delta),
phi_lambda(h)=H(A_h lambda).                           (6.1)
```

For each fixed `h`, continuity of `A_h` gives

```text
lim_m phi(v_m+h)=phi_lambda(h).                        (6.2)
```

By Theorem 2.1,

```text
phi_lambda in c_0(G).                                  (6.3)
```

Thus for every `epsilon>0` there is a finite `K_epsilon subset G` such
that

```text
limsup_m |phi(v_m+h)|<epsilon
                 for every h outside K_epsilon.       (6.4)
```

The convergence index in (6.4) can depend on `h`; no false uniformity is
asserted.  Nevertheless (6.4) proves that a single bad cluster supplies no
infinite fixed-height translate family, Bohr neighborhood, or syndetic
translate-intersection pattern for the same detector.

For differences, first fix `n` and use (6.2) with `h=-v_n`:

```text
lim_m phi(v_m-v_n)=phi_lambda(-v_n).                   (6.5)
```

Since `v_n->infinity` in `G`, (6.3) yields

```text
lim_n lim_m phi(v_m-v_n)=0.                            (6.6)
```

The reverse iterated limit is also zero after using the inverse labelled
cluster and then Theorem 2.1.  The synchronized diagonal `m=n` is the
identity graph point and is not interchangeable with either iterated
limit.  A diagonal choice `m=m(n)` may evade (6.6) because no uniform rate
is available; this is precisely the WAP diagonal barrier, not a recurrent
rectangle of bad differences.

Products with conjugates or tensor powers only multiply or finitely combine
the functions in (6.2)--(6.6), so Section 5 keeps them null.  Hence no
finite algebraic amplification of one bad sequence produces the positive
Banach-density mass required in Section 4.

---

## 7. Mandatory models

### 7.1 Superlacunary WAP marker: exact saturation of the recurrence ledger

Use R-250's signed Weyl-symmetric set

```text
S={+-M_k wv:k>=1,w in W},          M_k=2^(2^k),        (7.1)
```

and the three-layer hull

```text
Y={R_g a:g in G} union {R_g e_0:g in G} union {0}.     (7.2)
```

Along the marked sequence the Ellis map satisfies

```text
P a=e_0,             P e_0=0,             P^2=c_0.    (7.3)
```

The orbit closure of `e_0` is exactly the one-point compactification of
`G`; the only invariant probability on `Y` is `delta_0`; every marked
return set has upper Banach density zero.  The graph-to-singleton marked
set `S` is translation-finite and superlacunary, so it has no
piecewise-syndetic or recurrent thickening.

R-250 embeds this hull affinely into genuine fixed-marginal `r`-fold
couplings, with every boundary law in `P_r`, and replaces the marked orbit
by mutually singular deterministic multigraph joinings.  Inversion,
parastrophes, positivity, all set correlations, and (7.3) remain literal.
The missing property is exactly

```text
Gamma_g=(Id,T^(g_1),...,T^(g_(r-1)))_*mu
```

for powers of one common `T` at every `g`.  Thus the marker is not a
counterexample to multiple mixing, but it refutes every recurrence or
positive-density conclusion based only on the proved full-hull identities.

### 7.2 A genuine same-`T` pure-top transient joining

Let `T` be the fair Bernoulli shift.  At each time choose
`(Y_0,...,Y_(r-1)) in {+-1}^r` with law

```text
P(Y=y)=2^(-r)(1+rho product_i y_i),       0<|rho|<1,   (7.4)
```

independently over time.  Each role process has marginal `(X,mu,T)`, every
proper family of role processes is independent, and the resulting joining
`eta_rho` is nonproduct and belongs to `P_r`.  The common diagonal action
is the genuine Bernoulli shift, and `B_g` is induced by coordinate powers
of this one fixed `T`.

For the time-zero signs,

```text
int product_i Y_i(g_i) deta_rho
 =rho 1_(g_0=...=g_(r-1)).                              (7.5)
```

Thus on `G` its top coefficient is exactly `rho delta_0`; the whole orbit
closure has the one-point geometry of Corollary 2.2.  This model proves
that common-`T` spatiality on the **pure-top layer** does not force
recurrence.  It is not an off-diagonal graph cluster of the Bernoulli
marginal: Bernoulli shifts are mixing of all orders, so every root-proper
graph limit is product.  The absent datum is the singular graph-to-boundary
passage `Delta->eta_rho`.

### 7.3 Riesz-product spikes fail the full Ellis identity

For dissociated `v_j` and a symmetric Riesz product with

```text
sigma_hat(v_j)=alpha,
sigma_hat(v_i+v_j)=alpha^2,             0<alpha<1,     (7.6)
```

the generator level set is sparse and positive definite.  If `q` is an
ultrafilter along the generators, however, the two-stage value is

```text
(q+q) sigma_hat=alpha^2!=0.                            (7.7)
```

It therefore fails the literal graph-hull law `p^2=p* p=c_z`.  This is the
Hilbert positivity obstruction: a genuine coefficient cannot carry a
nonzero self-adjoint square-zero operator.  Riesz spikes test quantitative
coboundary or positive-definite claims, but they are not a model of the
complete graphical identities.

### 7.4 Arbitrarily slow mixing Gaussian spectra

Given any prescribed `epsilon(n)->0`, choose integers `n_k` so large that
`epsilon(n_k)<2^(-k-3)` and put on the circle

```text
w(t)=1+sum_(k>=1)2^(-k-1) cos(n_k t).                  (7.8)
```

The density is bounded below by a positive constant, so its Fourier
measure is absolutely continuous and Rajchman, while

```text
|w_hat(n_k)|=2^(-k-2)>epsilon(n_k).                    (7.9)
```

The stationary Gaussian shift with this spectral density is mixing.  Wick's
formula makes it mixing of all orders: for pairwise-separated times every
cross-covariance tends to zero, and every Gaussian moment factors.  It has
the exact one-fixed-`T` graph origin and can violate any proposed universal
rate, but its root-proper graph clusters are all product.  Nonlinear finite
partition observables are handled by Gaussian chaos approximation and
still converge without a rate.

This separates two issues sharply.  Slow decay prevents a quantitative
uniform amplification, but supplies no recurrent nonproduct cluster;
superlacunary markers supply the cluster geometry, but not the common
graph origin.

---

## 8. Quantifier audit and route status

* Theorem 2.1 treats every `r>=3`, arbitrary signed root configurations,
  and every way of escaping compact subsets of `G`; it is stronger than
  pairwise separation.
* The upper-Banach conclusion ranges over every Folner sequence, every
  translate, and every starting point.  It is ordinary uniform averaging,
  not a density-one substitute for the desired multiple-mixing limit.
* The countable-product argument keeps the observables fixed before the
  time tuple moves, and its approximation error is uniform in all times.
* Equations (6.2)--(6.6) do not exchange a same-index diagonal with two
  independent limits.  No convergence rate is assumed.
* The marker, noisy-parity joining, Riesz product, and Gaussian system are
  stress tests only.  None is asserted to be a counterexample to multiple
  mixing.

The strongest surviving lemma is the complete transience/unique-support
theorem (2.1)--(4.8).  It classifies all recurrence-based sufficient
criteria and proves that continuous fixed-observable amplification cannot
supply them.  The exact unresolved step would be a graph-origin operation
which converts one strongly sparse boundary hit into recurrent mass while
not being a continuous factor, a Reiter/convex average, a finite or
countable fixed tensor construction, or a moving selector.  Supplying such
an operation with the full pairwise-separation quantifiers would be new
theorem-strength progress; it is not furnished by Poincare recurrence,
JdLG, WAP, positivity, or the existing hash involutions.
